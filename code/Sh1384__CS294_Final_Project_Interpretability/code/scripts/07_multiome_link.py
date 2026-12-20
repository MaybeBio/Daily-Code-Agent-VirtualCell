"""Multiome aim, stage C (CPU): link RNA-derived feature activity (scGPT dictionaries fitted on Cano-Gamez, applied
to the Katko snRNA) to ATAC-derived scores of the same nuclei.

For every dictionary feature x every chromatin score (CollecTRI regulon accessibility `tf`, program accessibility
`program`, and chromVAR-style motif deviation z `motif` if stage B4 ran):
  rho             Spearman across all nuclei (pooled)
  rho_within      Spearman within timepoint x donor strata (ranks taken inside each of the 16 strata, standardised,
                  then pooled = stratum-size-weighted mean of the within-stratum Spearman correlations)
  rho_within_adj  as rho_within, additionally partialling out (within-stratum ranks of) RNA depth and ATAC depth
  p_within / q_within (+ _adj)  two-sided t-test of the partial correlation (df = N - n_strata - 1 [- 2]),
                  Benjamini-Hochberg over all alive features x scores of one dictionary and one score kind
  p_maxT          per feature: permutation p of max_score |rho_within| -- ATAC rows are shuffled inside strata
                  (breaks the RNA-ATAC pairing of nuclei, keeps strata and the correlation between scores)
Also: transfer of the activation association to Katko (AUROC 0 h vs later timepoints, time course), agreement of
RNA-based (Cano-Gamez, features.parquet) and ATAC-based program profiles, gene-level gene-activity check.
Writes results/multiome/L<layer>/{links/<dict>.parquet, features/<dict>.parquet, method_summary.csv,
top_feature_links.csv, top_feature_timecourse.csv, top_feature_top_tfs.csv, link_meta.json}.
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

from scsteer.metrics import auroc_features

p = argparse.ArgumentParser()
p.add_argument("--layer", type=int, default=7)
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--n_perm", type=int, default=200)
p.add_argument("--root", default="results")
p.add_argument("--threads", type=int, default=16)
p.add_argument("--out_tag", default=None, help="output dir = results/multiome/<out_tag>_L<layer>; default: "
               "L<layer> for --run tcell_scgpt (original scGPT paths), <run>_L<layer> for any other run")
a = p.parse_args()
os.environ.setdefault("OMP_NUM_THREADS", str(a.threads))
tag = a.out_tag if a.out_tag is not None else ("" if a.run == "tcell_scgpt" else a.run)
pre = f"{tag}_" if tag else ""
src = f"{a.root}/multiome/{pre}L{a.layer}"
chrom = f"{a.root}/multiome/chromatin"
ddir = f"{a.root}/dicts/{a.run}/L{a.layer}_token"
os.makedirs(f"{src}/links", exist_ok=True)
os.makedirs(f"{src}/features", exist_ok=True)

FOCUS = ["NFKB1", "RELA", "REL", "NFKB", "NFATC1", "NFATC2", "JUN", "FOS", "JUNB", "AP1", "BATF", "IRF4", "MYC",
         "STAT5A", "STAT5B", "EGR1", "EGR2", "EGR3", "NR4A1", "FOXO1", "KLF2", "TCF7", "LEF1"]
ACT_TF = ["NFKB1", "RELA", "REL", "NFKB", "NFATC1", "NFATC2", "JUN", "FOS", "JUNB", "AP1", "BATF", "IRF4", "MYC",
          "STAT5A", "STAT5B", "EGR1", "EGR2", "EGR3", "NR4A1"]
REST_TF = ["FOXO1", "KLF2", "TCF7", "LEF1"]

obs = pd.read_parquet(f"{src}/obs.parquet")
N = len(obs)
ai = obs["adata_idx"].values
cov = pd.read_parquet(f"{chrom}/cov.parquet")
assert (cov["obs_name"].values[ai] == obs["obs_name"].values).all()
tp = obs["timepoint"].astype(str).values
donor = obs["donor"].astype(str).values
strata = pd.factorize(pd.Series(tp) + "_" + pd.Series(donor))[0]
S = strata.max() + 1
print("nuclei", N, "strata", S, flush=True)

# ------------------------------------------------------------------ chromatin scores
tf_names = json.load(open(f"{chrom}/tf_names.json"))
pg_names = json.load(open(f"{chrom}/prog_names.json"))
blocks = [("tf", tf_names, np.load(f"{chrom}/tf_atac.npy")[ai]), ("program", pg_names, np.load(f"{chrom}/prog_atac.npy")[ai])]
have_motif = os.path.exists(f"{chrom}/motif_z.npy")
if have_motif:
    mo = pd.read_csv(f"{chrom}/motif_meta.csv")
    assert json.load(open(f"{chrom}/motif_obs_names.json")) == list(obs["obs_name"].values)
    blocks.append(("motif", list(mo["tf"].str.upper() + "|" + mo["motif_id"]), np.load(f"{chrom}/motif_z.npy")))
kind = np.concatenate([[k] * len(n) for k, n, _ in blocks])
sname = np.concatenate([n for _, n, _ in blocks])
B = np.concatenate([m for _, _, m in blocks], 1).astype(np.float32)
# RNA versions of the same regulon / program scores (reference, same nuclei)
rn = json.load(open(f"{chrom}/tf_rna_names.json")) + json.load(open(f"{chrom}/prog_rna_names.json"))
rk = ["tf"] * len(json.load(open(f"{chrom}/tf_rna_names.json"))) + ["program"] * len(json.load(open(f"{chrom}/prog_rna_names.json")))
Br = np.concatenate([np.load(f"{chrom}/tf_rna.npy")[ai], np.load(f"{chrom}/prog_rna.npy")[ai]], 1).astype(np.float32)
rmap = {(k, n): i for i, (k, n) in enumerate(zip(rk, rn))}
rcol = np.array([rmap.get((k, n), -1) for k, n in zip(kind, sname)])
C = np.stack([cov["log_rna_counts"].values[ai], cov["log_atac_peak_counts"].values[ai]], 1).astype(np.float32)


def rankz(M):
    r = stats.rankdata(M, axis=0).astype(np.float32)
    r -= r.mean(0)
    sd = r.std(0)
    return r / np.where(sd > 0, sd, np.inf)


def rankz_within(M):
    out = np.zeros(M.shape, np.float32)
    for s in range(S):
        m = strata == s
        out[m] = rankz(M[m])
    return out


def resid(M, Cw):
    R = M - Cw @ np.linalg.lstsq(Cw, M, rcond=None)[0]
    sd = R.std(0)
    return R / np.where(sd > 1e-6, sd, np.inf)


def bh(pv):
    pv = np.asarray(pv, float).ravel()
    o = np.argsort(pv)
    r = pv[o] * len(pv) / (np.arange(len(pv)) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    q = np.empty(len(pv))
    q[o] = np.minimum(r, 1)
    return q


def pval(r, df):
    r = np.clip(r, -0.999999, 0.999999)
    return 2 * stats.t.sf(np.abs(r) * np.sqrt(df / (1 - r * r)), df)


Bp, Bw = rankz(B), rankz_within(B)
Cw = rankz_within(C)
Bwa = resid(Bw, Cw)
Brw = rankz_within(Br)
print("scores:", {k: int((kind == k).sum()) for k in np.unique(kind)}, flush=True)
# how much do depth covariates explain the chromatin scores within strata?
depth_r = pd.DataFrame(dict(kind=kind, name=sname, r_rna_depth=(Bw.T @ Cw[:, 0]) / N, r_atac_depth=(Bw.T @ Cw[:, 1]) / N))
depth_r.to_csv(f"{src}/score_depth_correlation.csv", index=False)

# permutations of nuclei inside strata (shared across dictionaries)
rng = np.random.default_rng(0)
perms = []
for _ in range(a.n_perm):
    pm = np.arange(N)
    for s in range(S):
        m = np.where(strata == s)[0]
        pm[m] = rng.permutation(m)
    perms.append(pm)

# gene-level gene activity (B1) for the gene-level check of the top features
logGA = sp.load_npz(f"{chrom}/log_gene_activity.npz")[ai]
ga_genes = np.array(json.load(open(f"{chrom}/ga_genes.json")))
gdet = np.asarray((logGA > 0).mean(0)).ravel()
gk = gdet >= 0.05
GAw = rankz_within(logGA[:, gk].toarray())
GAw = resid(GAw, Cw[:, 1:2])  # gene-level: remove ATAC depth (single genes are depth dominated)
ga_sel = ga_genes[gk]
print("gene activity genes used for the gene-level check:", gk.sum(), flush=True)

selection = json.load(open(f"{ddir}/selection.json"))
names = [n for n in ["pca", "ica"] + [f"sae_s{i}" for i in range(5)] + ["diffmeans", "probe", "random", "random_cov"]
         if os.path.exists(f"{src}/act_{n}.npy")]
tps = ["0h", "2.5h", "5h", "15h"]
later = tps[1:]
donors = sorted(np.unique(donor))
summ, toplinks, toptime, toptfs = [], [], [], []
kinds = [k for k, _, _ in blocks]
t0 = time.time()
for name in names:
    A = np.load(f"{src}/act_{name}.npy")
    K = A.shape[1]
    fp = pd.read_parquet(f"{ddir}/{name}.features.parquet").set_index("feature")
    nz = (A != 0).mean(0)
    alive = (nz > 1e-3) & (A.std(0) > 0)
    fidx = np.where(alive)[0]
    Aa = A[:, fidx]
    Ap, Aw = rankz(Aa), rankz_within(Aa)
    Awa = resid(Aw, Cw)
    R = (Ap.T @ Bp) / N
    Rw = (Aw.T @ Bw) / N
    Rwa = (Awa.T @ Bwa) / N
    Rrna = np.full(Rw.shape, np.nan, np.float32)
    ok = rcol >= 0
    Rrna[:, ok] = ((Aw.T @ Brw) / N)[:, rcol[ok]]
    Pw, Pwa = pval(Rw, N - S - 1), pval(Rwa, N - S - 3)
    Qw, Qwa = np.ones_like(Pw), np.ones_like(Pw)
    for k in kinds:
        c = kind == k
        Qw[:, c] = bh(Pw[:, c]).reshape(len(fidx), -1)
        Qwa[:, c] = bh(Pwa[:, c]).reshape(len(fidx), -1)
    # permutation max-T per feature and kind
    obsmax = {k: np.abs(Rw[:, kind == k]).max(1) for k in kinds}
    ge = {k: np.zeros(len(fidx)) for k in kinds}
    nullq = {k: [] for k in kinds}
    for pm in perms:
        Rn = np.abs((Aw.T @ Bw[pm]) / N)
        for k in kinds:
            mx = Rn[:, kind == k].max(1)
            ge[k] += mx >= obsmax[k]
            nullq[k].append(mx)
    pmax = {k: (1 + ge[k]) / (1 + a.n_perm) for k in kinds}
    null95 = {k: float(np.quantile(np.concatenate(nullq[k]), 0.95)) for k in kinds}

    # tidy link table
    ff, jj = np.meshgrid(fidx, np.arange(len(sname)), indexing="ij")
    tidy = pd.DataFrame(dict(dict=name, feature=ff.ravel().astype(np.int32), kind=pd.Categorical(kind[jj.ravel()]),
                             name=pd.Categorical(sname[jj.ravel()]), rho=R.ravel().astype(np.float32),
                             rho_within=Rw.ravel().astype(np.float32), rho_within_adj=Rwa.ravel().astype(np.float32),
                             p_within=Pw.ravel(), q=Qw.ravel(), q_adj=Qwa.ravel(),
                             rho_within_rna_score=Rrna.ravel()))
    tidy.to_parquet(f"{src}/links/{name}.parquet")

    # per-feature summary
    fs = pd.DataFrame(dict(feature=fidx, frac_nonzero=nz[fidx]))
    for c in ["sign", "auroc_train", "auroc_val", "alive", "best_set", "best_prog_within", "top_genes"]:
        if c in fp.columns:
            fs[f"cg_{c}"] = fp.loc[fidx, c].values
    for k in kinds:
        c = np.where(kind == k)[0]
        for tag, RR, QQ in (("", Rw, Qw), ("_adj", Rwa, Qwa)):
            ab = np.abs(RR[:, c])
            fs[f"{k}_max_abs_rho_within{tag}"] = ab.max(1)
            fs[f"{k}_best{tag}"] = sname[c][ab.argmax(1)]
            fs[f"{k}_best_rho_within{tag}"] = RR[:, c][np.arange(len(fidx)), ab.argmax(1)]
            fs[f"{k}_n_sig{tag}"] = (QQ[:, c] < 0.05).sum(1)
            fs[f"{k}_n_sig_r10{tag}"] = ((QQ[:, c] < 0.05) & (ab >= 0.1)).sum(1)
        fs[f"{k}_n_tested"] = len(c)
        fs[f"{k}_p_maxT"] = pmax[k]
        fs[f"{k}_q_maxT"] = bh(pmax[k])
    y0 = tp == "0h"
    for t in later:
        m = y0 | (tp == t)
        fs[f"auroc_{t}_vs_0h"] = auroc_features(Aa[m], tp[m] == t)
    # C4: program-profile agreement RNA (Cano-Gamez) vs ATAC (Katko)
    pc = np.where(kind == "program")[0]
    pn = [n for n in sname[pc] if f"rho_{n}" in fp.columns]
    pj = np.array([np.where((kind == "program") & (sname == n))[0][0] for n in pn])
    cg = fp.loc[fidx, [f"rho_{n}" for n in pn]].values.astype(float)
    cgw = fp.loc[fidx, [f"rhoW_{n}" for n in pn]].values.astype(float)


    def profile_corr(U, V):
        """row-wise Spearman over programs; returns (diag, median of off-diagonal per row)"""
        good = np.isfinite(U).all(1) & np.isfinite(V).all(1) & (U.std(1) > 0) & (V.std(1) > 0)
        d, o = np.full(len(U), np.nan), np.full(len(U), np.nan)
        if good.sum() == 0:
            return d, o
        zu = stats.zscore(stats.rankdata(U[good], axis=1), axis=1)
        zv = stats.zscore(stats.rankdata(V[good], axis=1), axis=1)
        M = zu @ zv.T / U.shape[1]
        d[good] = np.diag(M)
        if good.sum() > 1:
            Mo = M.copy()
            np.fill_diagonal(Mo, np.nan)
            o[good] = np.nanmedian(Mo, 1)
        return d, o


    fs["prof_cgRNA_vs_ATAC_pooled"], fs["prof_null_pooled"] = profile_corr(cg, R[:, pj])
    fs["prof_cgRNA_vs_ATAC_within"], fs["prof_null_within"] = profile_corr(cgw, Rw[:, pj])
    fs["prof_cgRNA_vs_katkoRNA_within"], _ = profile_corr(cgw, Rrna[:, pj])
    fs["prof_katkoRNA_vs_ATAC_within"], fs["prof_null_katko_within"] = profile_corr(Rrna[:, pj], Rw[:, pj])
    fs.to_parquet(f"{src}/features/{name}.parquet")

    # per-method summary (C2, C4)
    row = dict(dict=name, K=K, n_alive_katko=len(fidx), n_programs_profile=len(pn))
    for k in kinds:
        for tag in ("", "_adj"):
            mx = fs[f"{k}_max_abs_rho_within{tag}"]
            ns = fs[f"{k}_n_sig{tag}"]
            row.update({
                f"{k}_frac_sig{tag}": float((ns > 0).mean()),
                f"{k}_frac_sig_r10{tag}": float((fs[f"{k}_n_sig_r10{tag}"] > 0).mean()),
                f"{k}_maxrho_q25{tag}": float(mx.quantile(.25)), f"{k}_maxrho_median{tag}": float(mx.median()),
                f"{k}_maxrho_q75{tag}": float(mx.quantile(.75)), f"{k}_maxrho_max{tag}": float(mx.max()),
                f"{k}_n_linked_median{tag}": float(ns[ns > 0].median()) if (ns > 0).any() else np.nan,
                f"{k}_frac_scores_linked_median{tag}": float((ns[ns > 0] / fs[f"{k}_n_tested"][ns > 0]).median()) if (ns > 0).any() else np.nan,
                f"{k}_n_linked_r10_median{tag}": float(fs[f"{k}_n_sig_r10{tag}"][fs[f"{k}_n_sig_r10{tag}"] > 0].median())
                if (fs[f"{k}_n_sig_r10{tag}"] > 0).any() else np.nan})
        row[f"{k}_frac_maxT_p05"] = float((fs[f"{k}_p_maxT"] < 0.05).mean())
        row[f"{k}_frac_maxT_q05"] = float((fs[f"{k}_q_maxT"] < 0.05).mean())
        row[f"{k}_null95_max_abs_rho"] = null95[k]
        row[f"{k}_n_tested"] = int((kind == k).sum())
    for c in ["prof_cgRNA_vs_ATAC_pooled", "prof_null_pooled", "prof_cgRNA_vs_ATAC_within", "prof_null_within",
              "prof_cgRNA_vs_katkoRNA_within", "prof_katkoRNA_vs_ATAC_within", "prof_null_katko_within"]:
        row[f"{c}_median"] = float(fs[c].median())
    for tag in ("pooled", "within"):
        d = fs[f"prof_cgRNA_vs_ATAC_{tag}"].dropna()
        row[f"prof_{tag}_frac_pos"] = float((d > 0).mean()) if len(d) else np.nan
        row[f"prof_{tag}_wilcoxon_p"] = float(stats.wilcoxon(d).pvalue) if len(d) >= 10 else np.nan
        row[f"prof_{tag}_n"] = int(len(d))
    summ.append(row)

    # top activation features (C1, C3)
    pos = {f: i for i, f in enumerate(fidx)}
    for rank, t in enumerate(selection[name]["top"]):
        f, sg = t["feature"], t["sign"]
        if f not in pos:
            toptime.append(dict(dict=name, rank=rank, feature=f, sign=sg, auroc_train_cg=t["auroc_train"], dead_in_katko=True))
            continue
        i = pos[f]
        x = A[:, f] * sg  # oriented towards "activated" as defined on Cano-Gamez
        rec = dict(dict=name, rank=rank, feature=f, sign=sg, auroc_train_cg=t["auroc_train"], dead_in_katko=False,
                   frac_nonzero=float(nz[f]))
        mu0, sd0 = x[y0].mean(), x[y0].std() + 1e-9
        for tt in tps:
            rec[f"z_{tt}"] = float((x[tp == tt].mean() - mu0) / sd0)
            for d in donors:
                m = (tp == tt) & (donor == d)
                rec[f"z_{tt}_{d}"] = float((x[m].mean() - x[y0 & (donor == d)].mean()) / sd0)
        for tt in later:
            m = y0 | (tp == tt)
            rec[f"auroc_{tt}"] = float(auroc_features(x[m][:, None], tp[m] == tt)[0])
            per = [float(auroc_features(x[m & (donor == d)][:, None], tp[m & (donor == d)] == tt)[0]) for d in donors]
            rec[f"auroc_{tt}_donor_min"], rec[f"auroc_{tt}_donor_max"] = min(per), max(per)
        zs = [rec[f"z_{tt}"] for tt in tps]
        rec["monotonic_up"] = bool(all(np.diff(zs) > 0))
        rec["monotonic_down"] = bool(all(np.diff(zs) < 0))
        rec["monotonic_up_all_donors"] = bool(all(all(np.diff([rec[f"z_{tt}_{d}"] for tt in tps]) > 0) for d in donors))
        # gene-level check: where do the feature's top RNA-loading genes (Cano-Gamez) rank by ATAC gene activity?
        gr = (Awa[:, i] @ GAw) / N * sg
        pct = stats.rankdata(gr) / len(gr)
        tg = [g for g in str(fp.loc[f, "top_genes"]).split(",") if g in set(ga_sel)] if "top_genes" in fp.columns else []
        gi = {g: j for j, g in enumerate(ga_sel)}
        rec["ga_top_genes"] = ",".join(ga_sel[np.argsort(-gr)[:15]])
        rec["ga_bottom_genes"] = ",".join(ga_sel[np.argsort(gr)[:15]])
        rec["cg_top_genes"] = str(fp.loc[f, "top_genes"]) if "top_genes" in fp.columns else ""
        rec["cg_top_genes_n_in_ga"] = len(tg)
        rec["cg_top_genes_mean_ga_pct"] = float(np.mean([pct[gi[g]] for g in tg])) if tg else np.nan
        toptime.append(rec)
        for k in kinds:
            c = np.where(kind == k)[0]
            o = np.argsort(-Rw[i, c] * sg)
            toptfs.append(dict(dict=name, rank=rank, feature=f, sign=sg, kind=k,
                               top_pos="; ".join(f"{sname[c][j]} ({Rw[i, c][j] * sg:+.3f})" for j in o[:8]),
                               top_neg="; ".join(f"{sname[c][j]} ({Rw[i, c][j] * sg:+.3f})" for j in o[::-1][:8]),
                               n_sig=int((Qw[i, c] < 0.05).sum()), n_sig_adj=int((Qwa[i, c] < 0.05).sum()),
                               n_tested=len(c), p_maxT=float(pmax[k][i])))
            # rank of each focus TF among all scores of this kind (sign-adjusted; 1 = most positive)
            rk_ = stats.rankdata(-Rw[i, c] * sg)
            for j, nm in enumerate(sname[c]):
                base = nm.split("|")[0]
                parts = set(base.split("::"))
                if parts & set(FOCUS):
                    toplinks.append(dict(dict=name, rank=rank, feature=f, sign=sg, kind=k, name=nm,
                                         group="activation" if parts & set(ACT_TF) else "resting",
                                         rho_signed=float(R[i, c[j]] * sg), rho_within_signed=float(Rw[i, c[j]] * sg),
                                         rho_within_adj_signed=float(Rwa[i, c[j]] * sg), q=float(Qw[i, c[j]]),
                                         q_adj=float(Qwa[i, c[j]]),
                                         rho_within_rna_score_signed=float(Rrna[i, c[j]] * sg),
                                         rank_among_kind=int(rk_[j]), n_kind=len(c)))
    print(f"{name}: K={K} alive={len(fidx)} tf frac_sig={row['tf_frac_sig']:.3f} (adj {row['tf_frac_sig_adj']:.3f}) "
          f"maxT p<.05 {row['tf_frac_maxT_p05']:.3f} median max|rho_w|={row['tf_maxrho_median']:.3f} "
          f"null95={null95['tf']:.3f}  {time.time() - t0:.0f}s", flush=True)

pd.DataFrame(summ).to_csv(f"{src}/method_summary.csv", index=False)
pd.DataFrame(toplinks).to_csv(f"{src}/top_feature_links.csv", index=False)
pd.DataFrame(toptime).to_csv(f"{src}/top_feature_timecourse.csv", index=False)
pd.DataFrame(toptfs).to_csv(f"{src}/top_feature_top_tfs.csv", index=False)
json.dump(dict(layer=a.layer, n_nuclei=int(N), n_strata=int(S), n_perm=a.n_perm, kinds={k: int((kind == k).sum()) for k in kinds},
               have_motif=bool(have_motif), nuclei_per_stratum=pd.crosstab(tp, donor).to_dict()),
          open(f"{src}/link_meta.json", "w"), indent=1)
print("DONE", flush=True)
