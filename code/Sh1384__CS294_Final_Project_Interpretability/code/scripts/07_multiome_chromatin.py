"""Multiome aim, stages B(1-3) + D (CPU): chromatin-derived per-nucleus annotations of the Katko multiome,
computed from the ATAC modality only, plus the ATAC gene-activity time-course signatures.

B1  gene activity (peaks over gene body + 2 kb upstream, from atac.obsm['gene_activity']) -> per-nucleus
    normalisation to 1e4 -> log1p
B2  TF target-accessibility score for every CollecTRI TF with >= --min_targets positive (weight > 0) targets
    among the gene-activity genes: mean log gene activity of the targets minus the mean of control genes
    matched on mean gene activity (scsteer.metrics.score_genesets, 25 bins, <= 50 controls per bin)
B3  the same score for the D.load_programs() gene sets
    (for reference only, the identical scores are also computed from the paired snRNA expression)
D   data/processed/independent/katko_atac_geneactivity_{15h,5h,2.5h}_vs_0h.csv

Layer independent. Writes results/multiome/chromatin/.
"""
import argparse
import json
import os

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem
from scipy import stats

from scsteer import data as D
from scsteer.metrics import score_genesets

p = argparse.ArgumentParser()
p.add_argument("--min_targets", type=int, default=15)
p.add_argument("--root", default="results")
a = p.parse_args()
out = f"{a.root}/multiome/chromatin"
os.makedirs(out, exist_ok=True)

f = h5py.File(D.PROCESSED / "multiome_tcell_atac.h5ad", "r")
obs = read_elem(f["obs"])
GA = read_elem(f["obsm/gene_activity"]).tocsr().astype(np.float32)
ga_genes = [g.decode() if isinstance(g, bytes) else str(g) for g in np.asarray(read_elem(f["uns/gene_activity_genes"]))]
f.close()
print("gene activity", GA.shape, "nnz/cell", GA.nnz / GA.shape[0], flush=True)
spike = obs["putative_resting_spikein"].astype(bool).values
tp = obs["timepoint"].astype(str).values
donor = obs["donor"].astype(str).values


def bh(pv):
    pv = np.asarray(pv, float)
    q = np.full(len(pv), np.nan)
    ok = np.isfinite(pv)
    x = pv[ok]
    o = np.argsort(x)
    r = x[o] * len(x) / (np.arange(len(x)) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    qq = np.empty(len(x))
    qq[o] = np.minimum(r, 1)
    q[ok] = qq
    return q


# ------------------------------------------------------------------ D: ATAC gene-activity signatures
donors = sorted(np.unique(donor))
tps = ["0h", "2.5h", "5h", "15h"]
assert set(tps) == set(np.unique(tp)), np.unique(tp)
pb, ncell = {}, {}
for t in tps:
    for d in donors:
        m = (tp == t) & (donor == d) & ~spike
        s = np.asarray(GA[m].sum(0)).ravel().astype(np.float64)
        pb[t, d] = np.log2(s / s.sum() * 1e6 + 1)
        ncell[t, d] = int(m.sum())
sig_summary = {}
for t in tps[1:]:
    lfc = np.stack([pb[t, d] - pb["0h", d] for d in donors])  # [donors, genes]
    with np.errstate(invalid="ignore", divide="ignore"):
        pv = stats.ttest_1samp(lfc, 0.0, axis=0).pvalue if len(donors) >= 3 else np.full(lfc.shape[1], np.nan)
    df = pd.DataFrame(dict(
        gene=ga_genes, logFC=lfc.mean(0), padj=bh(pv),
        source=f"Katko2026_GSE282266_snATAC_gene_activity_{t}_vs_0h_allCD4_no_putative_spikein",
        pval=pv, logFC_sd_across_donors=lfc.std(0, ddof=1), n_donors=len(donors),
        mean_log2cpm_resting=np.mean([pb["0h", d] for d in donors], 0),
        mean_log2cpm_activated=np.mean([pb[t, d] for d in donors], 0)))
    fn = D.INDEPENDENT / f"katko_atac_geneactivity_{t}_vs_0h.csv"
    df.to_csv(fn, index=False)
    sig_summary[t] = dict(file=str(fn), n_genes=len(df), n_padj05=int((df.padj < 0.05).sum()),
                          n_up_padj05=int(((df.padj < 0.05) & (df.logFC > 0)).sum()),
                          nuclei={d: [ncell["0h", d], ncell[t, d]] for d in donors},
                          markers={g: float(df.set_index("gene").logFC.get(g, np.nan))
                                   for g in ["IL2RA", "CD69", "IL2", "TNFRSF9", "TNFRSF4", "NR4A1", "EGR1", "MYC",
                                             "KLF2", "TCF7", "IL7R", "SELL"]})
    # agreement with the snRNA signature of the same nuclei (cross-modal, same experiment)
    try:
        long = pd.read_csv(D.INDEPENDENT / "katko2026_timecourse_act_vs_rest_long.csv.gz")
        r = long[(long.timepoint.astype(str).str.startswith(t)) & (long.cell_type.astype(str).str.contains("all"))
                 & (long.excluded_putative_spikein.astype(str).isin(["True", "1", "true"]))]
        mm = df.merge(r[["gene", "logFC", "padj"]], on="gene", suffixes=("_atac", "_rna"))
        sig_summary[t]["rna_atac_spearman_all"] = [float(stats.spearmanr(mm.logFC_atac, mm.logFC_rna)[0]), len(mm)]
        ms = mm[mm.padj_rna < 0.05]
        sig_summary[t]["rna_atac_spearman_rna_padj05"] = [float(stats.spearmanr(ms.logFC_atac, ms.logFC_rna)[0]), len(ms)]
        sig_summary[t]["sign_agree_rna_padj05_abs1"] = [
            float((np.sign(ms.logFC_atac) == np.sign(ms.logFC_rna))[ms.logFC_rna.abs() > 1].mean()),
            int((ms.logFC_rna.abs() > 1).sum())]
    except Exception as e:  # noqa
        sig_summary[t]["rna_compare_error"] = repr(e)
    print(t, sig_summary[t], flush=True)
json.dump(sig_summary, open(f"{out}/signature_summary.json", "w"), indent=1)

# ------------------------------------------------------------------ B1: normalised log gene activity
lib = np.asarray(GA.sum(1)).ravel()
logGA = sp.diags(1e4 / np.maximum(lib, 1)).dot(GA).tocsr()
logGA.data = np.log1p(logGA.data)
sp.save_npz(f"{out}/log_gene_activity.npz", logGA.astype(np.float32))
json.dump(ga_genes, open(f"{out}/ga_genes.json", "w"))
det = np.asarray((GA > 0).mean(0)).ravel()

# ------------------------------------------------------------------ B2/B3: regulon and program scores
net = D.load_collectri()
gset = set(np.array(ga_genes)[det > 0])
tf_sets, rows = {}, []
for tf, g in net.groupby("source"):
    pos = sorted(set(g.loc[g.weight > 0, "target"]) & gset)
    rows.append(dict(tf=tf, n_pos_total=int((g.weight > 0).sum()), n_pos_in_ga=len(pos), used=len(pos) >= a.min_targets))
    if len(pos) >= a.min_targets:
        tf_sets[tf] = pos
pd.DataFrame(rows).to_csv(f"{out}/tf_set_sizes.csv", index=False)
programs = D.load_programs()
print("TF regulons scored:", len(tf_sets), "of", len(rows), flush=True)


def scores(logX, genes, sets):
    sc = score_genesets(logX.tocsc(), list(genes), sets)
    return list(sc), np.stack([sc[k] for k in sc], 1).astype(np.float32)


tf_names, TF = scores(logGA, ga_genes, tf_sets)
pg_names, PG = scores(logGA, ga_genes, programs)
np.save(f"{out}/tf_atac.npy", TF)
np.save(f"{out}/prog_atac.npy", PG)
json.dump(tf_names, open(f"{out}/tf_names.json", "w"))
json.dump(pg_names, open(f"{out}/prog_names.json", "w"))
del GA

# ------------------------------------------------------------------ reference: same scores from the paired snRNA
import anndata as ad_

rna = ad_.read_h5ad(D.PROCESSED / "multiome_tcell_rna.h5ad")
assert (rna.obs_names == obs.index).all()
X = rna.X.tocsr().astype(np.float32)
rlib = np.asarray(X.sum(1)).ravel()
X = sp.diags(1e4 / np.maximum(rlib, 1)).dot(X).tocsr()
X.data = np.log1p(X.data)
rgenes = list(rna.var_names)
n1, TFr = scores(X, rgenes, {k: v for k, v in tf_sets.items()})
n2, PGr = scores(X, rgenes, programs)
np.save(f"{out}/tf_rna.npy", TFr)
np.save(f"{out}/prog_rna.npy", PGr)
json.dump(n1, open(f"{out}/tf_rna_names.json", "w"))
json.dump(n2, open(f"{out}/prog_rna_names.json", "w"))

cov = pd.DataFrame(dict(obs_name=obs.index.values, timepoint=tp, donor=donor, spikein=spike,
                        log_ga_counts=np.log10(lib + 1), log_atac_peak_counts=np.log10(obs["n_peak_counts"].values + 1),
                        log_rna_counts=np.log10(rlib + 1), rna_n_genes=np.asarray((X > 0).sum(1)).ravel()))
cov.to_parquet(f"{out}/cov.parquet")

# sanity: do the ATAC scores move with stimulation at all? (per-score AUROC 0h vs 15h, non-spike nuclei)
from scsteer.metrics import auroc_features

m = ((tp == "0h") | (tp == "15h")) & ~spike
y = tp[m] == "15h"
san = pd.DataFrame(dict(name=tf_names + pg_names, kind=["tf"] * len(tf_names) + ["program"] * len(pg_names),
                        auroc_atac_15h_vs_0h=np.r_[auroc_features(TF[m], y), auroc_features(PG[m], y)]))
rn = pd.DataFrame(dict(name=n1 + n2, auroc_rna_15h_vs_0h=np.r_[auroc_features(TFr[m], y), auroc_features(PGr[m], y)],
                       kind=["tf"] * len(n1) + ["program"] * len(n2)))
san = san.merge(rn, on=["name", "kind"], how="left")
# per-nucleus agreement of the ATAC and RNA version of the same score, within timepoint x donor strata
strata = pd.factorize(pd.Series(tp) + "_" + pd.Series(donor))[0]


def within_rho(u, v, ok):
    num, n = 0.0, 0
    for s in np.unique(strata[ok]):
        mm = ok & (strata == s)
        num += stats.spearmanr(u[mm], v[mm])[0] * mm.sum()
        n += mm.sum()
    return num / n


i1 = {k: i for i, k in enumerate(n1)}
i2 = {k: i for i, k in enumerate(n2)}
ok = ~spike
san["rho_within_atac_vs_rna"] = [
    within_rho(TF[:, j], TFr[:, i1[k]], ok) if k in i1 else np.nan for j, k in enumerate(tf_names)] + [
    within_rho(PG[:, j], PGr[:, i2[k]], ok) if k in i2 else np.nan for j, k in enumerate(pg_names)]
san.to_csv(f"{out}/score_sanity.csv", index=False)
print(san.sort_values("auroc_atac_15h_vs_0h").to_string(max_rows=40), flush=True)
print("DONE", out, flush=True)
