"""ChIP-seq reference, step A4 (CPU): Katko multiome -- ATAC accessibility of ChIP-seq target sets vs feature activity.

Uses outputs that already exist for scGPT layer 7: results/multiome/L7 (per-nucleus feature activity, 24,000 nuclei)
and results/multiome/chromatin (log-normalised ATAC gene activity). Each ChIP-seq target set is scored exactly like
the CollecTRI regulon-accessibility scores of 07_multiome_chromatin.py (scsteer.metrics.score_genesets on log gene
activity over all nuclei: mean of the targets minus mean of activity-matched control genes) and linked to feature
activity like 07_multiome_link.py (within timepoint x donor strata; BH over features x TFs; max-T permutation).
For side-by-side reading the CollecTRI regulon-accessibility score of the same TFs is linked too (kind `collectri`).
Extra null: 256 isotropic random directions applied to the stored mean token residual (exactly the per-nucleus
activity of a linear dictionary). Writes results/chipseq/multiome_katko_L<layer>/.
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp

import multiome_linklib as ML
from scsteer import data as D
from scsteer.metrics import score_genesets

p = argparse.ArgumentParser()
p.add_argument("--layer", type=int, default=7)
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--n_perm", type=int, default=200)
p.add_argument("--root", default="results")
p.add_argument("--out_tag", default=None, help="reads results/multiome/<out_tag>_L<layer>, writes results/chipseq/<out_tag>/"
               "multiome_katko_L<layer>; default: the original scGPT paths for --run tcell_scgpt, <run> for any other run")
a = p.parse_args()
otag = a.out_tag if a.out_tag is not None else ("" if a.run == "tcell_scgpt" else a.run)
src = f"{a.root}/multiome/" + (f"{otag}_" if otag else "") + f"L{a.layer}"
chrom = f"{a.root}/multiome/chromatin"
ddir = f"{a.root}/dicts/{a.run}/L{a.layer}_token"
out = f"{a.root}/chipseq/" + (f"{otag}/" if otag else "") + f"multiome_katko_L{a.layer}"
os.makedirs(out, exist_ok=True)

obs = pd.read_parquet(f"{src}/obs.parquet")
ai = obs["adata_idx"].values
cov = pd.read_parquet(f"{chrom}/cov.parquet")
assert (cov["obs_name"].values[ai] == obs["obs_name"].values).all()
N = len(obs)
strata = pd.factorize(obs["timepoint"].astype(str) + "_" + obs["donor"].astype(str))[0]
tp = obs["timepoint"].astype(str).values

logGA = sp.load_npz(f"{chrom}/log_gene_activity.npz").tocsc()
ga_genes = json.load(open(f"{chrom}/ga_genes.json"))
det = np.asarray((logGA > 0).mean(0)).ravel()
gset = set(np.array(ga_genes)[det > 0])
sets, cmeta = D.load_chipseq_targets(with_meta=True)
csets = {k: sorted(set(v) & gset) for k, v in sets.items()}
sc = score_genesets(logGA, ga_genes, csets)
tfs = list(sc)
grp = {k: cmeta["tfs"][k]["group"] for k in tfs}
Bc = np.stack([sc[k] for k in tfs], 1)[ai].astype(np.float32)
tf_names = json.load(open(f"{chrom}/tf_names.json"))
same = [t for t in tfs if t in tf_names]
Br = np.load(f"{chrom}/tf_atac.npy")[ai][:, [tf_names.index(t) for t in same]].astype(np.float32)
B = np.concatenate([Bc, Br], 1)
kind = np.array(["chip"] * len(tfs) + ["collectri"] * len(same))
names_ = np.array(tfs + same)
C = np.stack([cov["log_rna_counts"].values[ai], cov["log_atac_peak_counts"].values[ai]], 1).astype(np.float32)
SC = ML.Scores(B, kind, names_, strata, C, ML.make_perms(strata, a.n_perm))
print("nuclei", N, "strata", SC.S, "ChIP sets:", {k: len(v) for k, v in csets.items()}, flush=True)

# sanity: do the ChIP accessibility scores move with stimulation? AUROC 15h vs 0h; agreement with the regulon score
from scsteer.metrics import auroc_features

m = (tp == "0h") | (tp == "15h")
san = pd.DataFrame(dict(tf=tfs, group=[grp[t] for t in tfs], n_genes=[len(csets[t]) for t in tfs],
                        auroc_atac_15h_vs_0h=auroc_features(Bc[m], tp[m] == "15h")))
san["rho_within_vs_collectri_regulon_score"] = [
    float((SC.Bw[:, i] * SC.Bw[:, len(tfs) + same.index(t)]).mean()) if t in same else np.nan for i, t in enumerate(tfs)]
san.to_csv(f"{out}/score_sanity.csv", index=False)
print(san.round(3).to_string(index=False), flush=True)

selection = json.load(open(f"{ddir}/selection.json"))
dnames = ["pca", "ica"] + [f"sae_s{i}" for i in range(5)] + ["diffmeans", "probe", "random", "random_cov", "random256"]
summ, top, feats = [], [], []
for name in dnames:
    if name == "random256":
        cr = np.load(f"{src}/cell_resid.npy")  # d_model = 512 for scGPT (same draws as before)
        W = np.random.default_rng(100).standard_normal((256, cr.shape[1])).astype(np.float32)
        A = cr @ (W / np.linalg.norm(W, axis=1, keepdims=True)).T
    else:
        A = np.load(f"{src}/act_{name}.npy")
    alive = ((A != 0).mean(0) > 1e-3) & (A.std(0) > 0)
    fidx = np.where(alive)[0]
    L = SC.link(A[:, fidx])
    row = dict(dict=name, K=A.shape[1], n_alive=len(fidx))
    row.update(SC.method_row(L))
    summ.append(row)
    c = kind == "chip"
    fs = pd.DataFrame(dict(dict=name, feature=fidx, chip_max_abs_rho_within=np.abs(L["Rw"][:, c]).max(1),
                           chip_best=np.array(tfs)[np.abs(L["Rw"][:, c]).argmax(1)], chip_n_sig=(L["Qw"][:, c] < 0.05).sum(1),
                           chip_n_sig_adj=(L["Qwa"][:, c] < 0.05).sum(1), chip_p_maxT=L["pmax"]["chip"]))
    feats.append(fs)
    pos = {f: i for i, f in enumerate(fidx)}
    for rank, t in enumerate(selection.get(name, {}).get("top", [])):
        if t["feature"] not in pos:
            continue
        i, sg = pos[t["feature"]], t["sign"]
        for j in range(len(names_)):
            top.append(dict(dict=name, rank=rank, feature=t["feature"], sign=sg, kind=kind[j], tf=names_[j], group=grp[names_[j]],
                            rho_signed=float(L["R"][i, j] * sg), rho_within_signed=float(L["Rw"][i, j] * sg),
                            rho_within_adj_signed=float(L["Rwa"][i, j] * sg), q=float(L["Qw"][i, j]), q_adj=float(L["Qwa"][i, j])))
    print(f"{name}: alive {len(fidx)} chip frac_sig {row['chip_frac_sig']:.3f} (adj {row['chip_frac_sig_adj']:.3f}) maxT p<.05 "
          f"{row['chip_frac_maxT_p05']:.3f} median max|rho_w| {row['chip_maxrho_median']:.3f} null95 {row['chip_null95_max_abs_rho']:.3f} "
          f"median n TFs linked {row['chip_n_linked_median']}", flush=True)
pd.DataFrame(summ).to_csv(f"{out}/method_summary.csv", index=False)
pd.concat(feats).to_parquet(f"{out}/features.parquet")
top = pd.DataFrame(top)
top.to_csv(f"{out}/top_feature_links.csv", index=False)
t1 = top[(top["rank"] == 0) & (top.kind == "chip")]
pd.set_option("display.width", 300)
print("\ntop-1 activation feature per dictionary: sign-adjusted within-stratum rho with ChIP target-set accessibility")
print(t1.pivot(index="dict", columns="tf", values="rho_within_signed")[tfs].round(3).to_string())
print("\npooled (across timepoints) rho, top-1 features")
print(t1.pivot(index="dict", columns="tf", values="rho_signed")[tfs].round(3).to_string())
g = top[(top.kind == "chip") & (top["rank"] < 10)].copy()
g["fam"] = g["dict"].str.replace(r"_s\d", "", regex=True)
print("\ntop-10 activation features: mean sign-adjusted within rho by TF group")
print(g.groupby(["fam", "group"])["rho_within_signed"].agg(["mean", "median", lambda x: (x > 0).mean()]).round(3).to_string())
print("DONE", flush=True)
