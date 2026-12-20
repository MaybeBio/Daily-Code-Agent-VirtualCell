"""External-validation analyses, four-donor (Cano-Gamez, run tcell_scgpt) vs 106-donor (Soskic 2022, run soskic5d_scgpt)
dictionaries and directions, side by side (light CPU; reads only existing tables).

Reads
  CRISPR    results/report/<run>_L<layer>_schmidt_perturbseq{,_similarity_by_target}.csv   (11_external_validation.py)
            four-donor layers 5 / 7 are not part of the original report outputs: read from --scratch_report
            (default results/report/fourdonor_crispr_L5_L7/)
  ChIP-seq  results/chipseq/[<run>/]{annot_*.csv, steer_*.csv, multiome_katko_L7/}          (13_chipseq_*.py)
  Katko     results/multiome/{L7, soskic5d_scgpt_L7}/                                       (07_multiome_{link,checks}.py)
  10x PBMC  results/multiome/pbmc10x_<run>_L7/                                              (07_multiome_pbmc10x_link.py)
Writes results/report/soskic5d_external_validation_summary.csv (analysis, metric, four_donor, soskic106, note).
    PYTHONPATH=src python scripts/16_soskic_external_summary.py
"""
import argparse
import json
import os
import re

import numpy as np
import pandas as pd
from scipy import stats

from scsteer import data as D

p = argparse.ArgumentParser()
p.add_argument("--root", default="results")
p.add_argument("--scratch_report", default="results/report/fourdonor_crispr_L5_L7",
               help="directory with tcell_scgpt_L{5,7}_schmidt_* (four-donor layers 5 / 7; 11_external_validation.py --run tcell_scgpt --layer 5|7 with --root pointing at a copy of results/ whose report/ is this directory)")
a = p.parse_args()
R = a.root
A, B = "tcell_scgpt", "soskic5d_scgpt"
SAE = [f"sae_s{i}" for i in range(5)]
rows = []


def add(analysis, metric, v4, v106, note=""):
    rows.append(dict(analysis=analysis, metric=metric, four_donor=v4, soskic106=v106, note=note))


def rng(x, nd=2):
    x = np.asarray(list(x), float)
    x = x[np.isfinite(x)]
    if not len(x):
        return np.nan
    lo, hi = f"{x.min():.{nd}f}", f"{x.max():.{nd}f}"
    return f"{lo} to {hi}" if lo != hi else round(float(x.mean()), nd)


# ------------------------------------------------------------------ 1. CRISPR (Schmidt 2022)
screens = {c: D.load_schmidt_screen(c, "crispra").drop_duplicates("gene").set_index("gene")["lfc"] for c in ("il2", "ifng", "tnfa")}
CYT = dict(il2="IL-2", ifng="IFN-g", tnfa="TNF-a")


def label(name):
    if ":" not in name:
        return name
    d, k = name.split(":", 1)
    return "random" if d.startswith("random") else f"{d.split('_s')[0]}:{k}"


def crispr(run, L):
    f = f"{R}/report/{run}_L{L}_schmidt_perturbseq_similarity_by_target.csv"
    if not os.path.exists(f) and a.scratch_report:
        f = f"{a.scratch_report}/{run}_L{L}_schmidt_perturbseq_similarity_by_target.csv"
    if not os.path.exists(f):
        return None
    S = pd.read_csv(f, index_col=0)
    out = {}
    for col in S.columns:
        for c, s in screens.items():
            s2 = s.reindex(S.index).dropna()
            r, pv = stats.spearmanr(S.loc[s2.index, col], s2)
            out.setdefault((label(col), c), []).append((r, pv, len(s2)))
        out.setdefault((label(col), "mean_sim"), []).append((S[col].mean(), np.nan, len(S)))
    return out


def cfmt(v, with_p=True):
    if v is None:
        return np.nan
    r = np.array([x[0] for x in v])
    if len(v) == 1:
        return f"{r[0]:.2f} (p={v[0][1]:.3g})" if with_p and np.isfinite(v[0][1]) else round(float(r[0]), 3)
    return f"{r.mean():.2f} [{r.min():.2f}, {r.max():.2f}; {int(sum(x[1] < 0.05 and x[0] > 0 for x in v))}/{len(v)} pos. p<0.05]" if with_p \
        else round(float(r.mean()), 3)


ORDER = ["MEASURED (test donor)", "diffmeans", "pca:combo10", "ica:combo10", "sae:combo10", "pca:top1", "ica:top1", "sae:top1", "probe", "random"]
for L in (5, 7, 9):
    c4, c106 = crispr(A, L), crispr(B, L)
    for m in ORDER:
        for c in ("il2", "ifng", "tnfa"):
            n = (c106 or c4)[(m, c)][0][2]
            add("CRISPR", f"L{L} {m}: Spearman(similarity, {CYT[c]} CRISPRa screen lfc)", cfmt(c4 and c4[(m, c)]), cfmt(c106 and c106[(m, c)]),
                f"n={n} Perturb-seq targets; multi-direction rows: mean [min, max; n positive with p<0.05] over SAE seeds / random draws")
        add("CRISPR", f"L{L} {m}: mean similarity to the 71 Perturb-seq signatures", cfmt(c4 and c4[(m, "mean_sim")], False),
            cfmt(c106 and c106[(m, "mean_sim")], False), "Spearman over panel genes, mean over targets (and seeds / draws)")
    for run, col in ((A, 0), (B, 1)):
        f = f"{R}/report/{run}_L{L}_schmidt_screens.csv"
        if not os.path.exists(f) and a.scratch_report:
            f = f"{a.scratch_report}/{run}_L{L}_schmidt_screens.csv"
        if os.path.exists(f):
            h = pd.read_csv(f, index_col=0)
            for m in ("MEASURED (test donor)", "diffmeans", "random"):
                for k in ("crispra", "crispri"):
                    v = rng(h.loc[m, [c for c in h.columns if c.startswith("auroc_posreg") and c.endswith(k)]])
                    key = ("CRISPR", f"L{L} {m}: AUROC steering up-regulates {k} positive regulators (range over cytokines)")
                    hit = [r for r in rows if (r["analysis"], r["metric"]) == key]
                    if hit:
                        hit[0]["soskic106" if col else "four_donor"] = v
                    else:
                        add(*key, v if not col else np.nan, v if col else np.nan, "screen hits FDR<0.05; 0.5 = no relation")

# ------------------------------------------------------------------ 2. ChIP-seq
cd = {A: f"{R}/chipseq", B: f"{R}/chipseq/{B}"}
if all(os.path.exists(f"{d}/annot_method_summary.csv") for d in cd.values()):
    ms = {r: pd.read_csv(f"{d}/annot_method_summary.csv").set_index(["layer", "dict"]) for r, d in cd.items()}
    vs = {r: pd.read_csv(f"{d}/annot_vs_steering.csv").set_index(["layer", "dict"]) for r, d in cd.items()}
    bt = {r: pd.read_csv(f"{d}/annot_top_by_tf.csv") for r, d in cd.items()}
    for L in (5, 7, 9):
        for nm, ds in (("PCA", ["pca"]), ("ICA", ["ica"]), ("SAE (5 seeds)", SAE), ("random fitted 16", ["random"]), ("random_cov fitted 16", ["random_cov"]),
                       ("random x256 iso", ["random256"]), ("random x256 cov", ["random_cov256"])):
            add("ChIP A2", f"L{L} {nm}: fraction of alive features with >=1 ChIP TF (q<0.05, activated side)",
                *[rng(ms[r].loc[[(L, d) for d in ds], "frac_linked_up"]) for r in (A, B)], "hypergeometric, BH over features x 19 TFs")
            add("ChIP A2", f"L{L} {nm}: fraction of alive features linked to a control TF (activated side)",
                *[rng(ms[r].loc[[(L, d) for d in ds], "frac_control_tf_up"], 3) for r in (A, B)], "CTCF / REST / GATA1 / HNF4A")
        for fam in ("pca", "ica", "sae", "random", "random_cov", "random256", "random_cov256"):
            for side, tfs in (("up", ["MYC", "RELA", "STAT5B", "JUN", "FOS", "JUNB", "BATF", "NFATC1", "NFATC2", "IRF4"]), ("dn", ["TCF7", "BATF", "FOXO1", "LEF1"])):
                for tf in tfs:
                    v = [float(b[(b.layer == L) & (b.family == fam) & (b.tf == tf)][f"frac_sig_{side}"].iloc[0]) for b in (bt[A], bt[B])]
                    add("ChIP A2", f"L{L} {fam}: top-10 activation features enriched for {tf} targets, {'activated' if side == 'up' else 'resting'} side (fraction)",
                        round(v[0], 2), round(v[1], 2), "q<0.05; 10 features per dictionary (SAE: 50 over 5 seeds)")
            v = [float(b[(b.layer == L) & (b.family == fam) & (b.group == "control")][["frac_sig_up", "frac_sig_dn"]].max().max()) for b in (bt[A], bt[B])]
            add("ChIP A2", f"L{L} {fam}: top-10 activation features enriched for any control TF, either side (max fraction)", round(v[0], 2), round(v[1], 2), "")
        for d in ("pca", "ica", "sae_s0"):
            v = []
            for r in (A, B):
                x = vs[r].loc[(L, d)] if (L, d) in vs[r].index else None
                v.append(np.nan if x is None else f"{x.rho_chip_best:.2f} (p={x.p_chip_best:.2f}, n={int(x.n)})")
            add("ChIP A2", f"L{L} {d}: Spearman(best ChIP enrichment, steering E) over tier-2 features", *v, "two-sided Spearman test, uncorrected")
            v = []
            for r in (A, B):
                x = vs[r].loc[(L, d)] if (L, d) in vs[r].index else None
                v.append(np.nan if x is None else f"{x.rho_auroc:.2f} (p={x.p_auroc:.2f})")
            add("ChIP A2", f"L{L} {d}: Spearman(feature AUROC, steering E), same rows (for comparison)", *v, "")

    sm = {r: pd.read_csv(f"{d}/steer_vs_measured.csv").set_index(["layer", "method"]) for r, d in cd.items()}
    z = {r: {L: pd.read_csv(f"{d}/steer_z_L{L}.csv", index_col=0) for L in (5, 7, 9)} for r, d in cd.items()}
    act = ["RELA", "NFKB1", "JUN", "FOS", "JUNB", "BATF", "NFATC1", "NFATC2", "MYC", "STAT5A", "STAT5B", "IRF4"]
    ctl = ["CTCF", "REST", "GATA1", "HNF4A"]
    m = {r: z[r][9].loc["measured"] for r in (A, B)}
    add("ChIP A3", "measured act.-rest. change: activation TF sets with z>2 (of 12)", *[int((m[r][act] > 2).sum()) for r in (A, B)], "held-out donors; mean of two folds")
    add("ChIP A3", "measured: largest activation-set z (TF)", *[f"{m[r][act].max():.1f} ({m[r][act].idxmax()})" for r in (A, B)], "")
    add("ChIP A3", "measured: mean z of the 12 activation sets", *[round(float(m[r][act].mean()), 2) for r in (A, B)], "")
    for tf in ("TCF7", "LEF1", "FOXO1"):
        add("ChIP A3", f"measured: {tf} targets z", *[round(float(m[r][tf]), 1) for r in (A, B)], "resting factor")
    add("ChIP A3", "measured: max |z| of the 4 control sets", *[round(float(m[r][ctl].abs().max()), 1) for r in (A, B)], "")
    for L in (5, 7, 9):
        for mth in ("decoder_real", "diffmeans", "pca:combo10", "ica:combo10", "sae:combo10", "pca:top1", "ica:top1", "sae:top1", "probe", "random"):
            x = [sm[r].loc[(L, mth)] for r in (A, B)]
            add("ChIP A3", f"L{L} {mth}: Spearman(steered z, measured z) over 19 TF sets", *[f"{v.spearman_vs_measured:.2f} (p={v.spearman_p:.2f})" for v in x], "n=19")
            add("ChIP A3", f"L{L} {mth}: activation TF sets with z>2 (of 12)", *[int(v.n_activation_z_gt2) for v in x], "")
            add("ChIP A3", f"L{L} {mth}: mean |z| of 4 control sets", *[round(float(v.mean_abs_z_control), 2) for v in x], "")
        for mth in ("decoder_real", "diffmeans", "pca:combo10", "ica:combo10", "sae:combo10", "random"):
            for tf in ("RELA", "NFKB1", "NFATC2", "MYC", "TCF7"):
                add("ChIP A3", f"L{L} {mth}: {tf} targets z", *[round(float(z[r][L].loc[mth, tf]), 1) for r in (A, B)], "")

    kd = {r: f"{d}/multiome_katko_L7" for r, d in cd.items()}
    if all(os.path.exists(f"{d}/method_summary.csv") for d in kd.values()):
        km = {r: pd.read_csv(f"{d}/method_summary.csv").set_index("dict") for r, d in kd.items()}
        kt = {r: pd.read_csv(f"{d}/top_feature_links.csv") for r, d in kd.items()}
        for nm, ds in (("PCA", ["pca"]), ("ICA", ["ica"]), ("SAE (5 seeds)", SAE), ("random fitted 16", ["random"]), ("random_cov fitted 16", ["random_cov"]), ("random x256", ["random256"])):
            for c, lab, nd in (("chip_frac_sig", "fraction of features with >=1 significant ChIP-accessibility link (BH q<0.05)", 2),
                               ("chip_frac_maxT_p05", "fraction passing max-T permutation p<0.05", 2),
                               ("chip_maxrho_median", "median max |rho within|", 3), ("chip_n_linked_median", "median number of TFs linked (of 19)", 1)):
                add("ChIP A4 (Katko)", f"L7 {nm}: {lab}", *[rng(km[r].loc[ds, c], nd) for r in (A, B)], "24,000 nuclei, 16 strata; null95 max|rho| = "
                    + "/".join(f"{km[r].loc['pca', 'chip_null95_max_abs_rho']:.3f}" for r in (A, B)))
        for d in ("diffmeans", "pca", "ica", "random", "random_cov"):
            for tf in ("BATF", "NFATC2", "JUNB", "MYC", "TCF7", "CTCF"):
                v = [float(t[(t["dict"] == d) & (t["rank"] == 0) & (t.kind == "chip") & (t.tf == tf)].rho_within_signed.iloc[0]) for t in (kt[A], kt[B])]
                add("ChIP A4 (Katko)", f"L7 {d} top-1 feature: sign-adjusted within-stratum rho with {tf} ChIP-target accessibility", round(v[0], 3), round(v[1], 3), "")
        for tf in ("BATF", "NFATC2", "JUNB", "MYC", "TCF7", "CTCF"):
            v = [rng(t[(t["dict"].isin(SAE)) & (t["rank"] == 0) & (t.kind == "chip") & (t.tf == tf)].rho_within_signed, 2) for t in (kt[A], kt[B])]
            add("ChIP A4 (Katko)", f"L7 SAE top-1 features (5 seeds): rho with {tf} ChIP-target accessibility", *v, "")
        g = {}
        for r in (A, B):
            t = kt[r][(kt[r].kind == "chip") & (kt[r]["rank"] < 10)].copy()
            t["fam"] = t["dict"].str.replace(r"_s\d", "", regex=True)
            g[r] = t.groupby(["fam", "group"])["rho_within_signed"].mean()
        for fam in ("diffmeans", "pca", "ica", "sae", "random", "random_cov"):
            add("ChIP A4 (Katko)", f"L7 {fam} top-10 features: mean sign-adjusted rho, activation / resting / control TFs",
                *["%.3f / %.3f / %.3f" % tuple(g[r][(fam, k)] for k in ("activation", "resting", "control")) for r in (A, B)], "")

# ------------------------------------------------------------------ 3a. Katko multiome
AP1 = re.compile(r"FOS|JUN|BATF|BACH|NFE2|MAF[^A-Z]?|BNC2|ATF3", re.I)  # as 07_multiome_checks.py
ORD = ["pca", "ica"] + SAE + ["diffmeans", "probe", "random", "random_cov"]
kdir = {A: f"{R}/multiome/L7", B: f"{R}/multiome/{B}_L7"}


def katko(src, run):
    ms = pd.read_csv(f"{src}/method_summary.csv").set_index("dict")
    tt = pd.read_csv(f"{src}/top_feature_timecourse.csv")
    dv = pd.read_csv(f"{src}/check_annotation_diversity.csv").set_index("dict")
    bt = pd.read_csv(f"{src}/check_by_timepoint.csv")
    bt = bt[bt.score.str.startswith("motif BATF")].set_index("dict")
    t0 = tt[tt["rank"] == 0].set_index("dict")
    c1 = {}
    for name in ORD:
        t = t0.loc[name]
        if bool(t["dead_in_katko"]):
            c1[name] = None
            continue
        lk = pd.read_parquet(f"{src}/links/{name}.parquet", columns=["feature", "kind", "name", "rho_within", "q"])
        lk = lk[(lk.feature == int(t["feature"])) & (lk.kind.astype(str) == "motif")].copy()
        lk["name"] = lk["name"].astype(str)
        lk["s"] = lk["rho_within"] * int(t["sign"])
        lk = lk.sort_values("s", ascending=False).reset_index(drop=True)
        isap = lk.name.str.split("|").str[0].str.contains(AP1)
        x = lk[lk.name == "BATF|MA1634.2"].iloc[0]
        get = lambda pat: float(lk[lk.name.str.split("|").str[0] == pat].s.max()) if (lk.name.str.split("|").str[0] == pat).any() else np.nan
        c1[name] = dict(top=lk.name[0], top_rho=float(lk.s[0]), top_is_ap1=bool(isap[0]), ap1_rank=int(np.where(isap)[0][0]) + 1, batf=float(x.s), batf_q=float(x.q),
                        myc=get("MYC"), nfkb1=get("NFKB1"), foxo1=float(lk[lk.name == "FOXO1::ELK3|MA1955.2"].s.iloc[0]) if (lk.name == "FOXO1::ELK3|MA1955.2").any() else np.nan,
                        bottom=f"{lk.name.iloc[-1]} ({lk.s.iloc[-1]:+.2f})", n=len(lk), feature=int(t["feature"]), sign=int(t["sign"]))
    return dict(ms=ms, tt=tt, t0=t0, dv=dv, bt=bt, c1=c1, meta=json.load(open(f"{src}/link_meta.json")))


if all(os.path.exists(f"{d}/check_annotation_diversity.csv") for d in kdir.values()):
    K = {r: katko(d, r) for r, d in kdir.items()}
    live = {r: [n for n in ORD if K[r]["c1"][n]] for r in K}
    add("Katko multiome", "nuclei / strata", *[f"{K[r]['meta']['n_nuclei']} / {K[r]['meta']['n_strata']}" for r in K], "same nuclei for both runs")
    add("Katko multiome", "top activation features (of 11 dictionaries) whose strongest positive motif is an AP-1-site motif",
        *[f"{sum(K[r]['c1'][n]['top_is_ap1'] for n in live[r])} of {len(live[r])}" for r in K], "AP-1 family regex of 07_multiome_checks.py; 793 motifs")
    add("Katko multiome", "… learned dictionaries only (PCA, ICA, 5 SAE seeds; of 7)",
        *[f"{sum(K[r]['c1'][n]['top_is_ap1'] for n in live[r] if n in ['pca', 'ica'] + SAE)} of {sum(n in ['pca', 'ica'] + SAE for n in live[r])}" for r in K], "")
    add("Katko multiome", "top features: sign-adjusted rho_within with the BATF (AP-1) motif, range over the 11 dictionaries",
        *[rng([K[r]["c1"][n]["batf"] for n in live[r]]) for r in K], "sign = feature sign on the training dataset")
    add("Katko multiome", "top features with a significantly NEGATIVE BATF-motif link (q<0.05), of 11",
        *[f"{sum(K[r]['c1'][n]['batf'] < 0 and K[r]['c1'][n]['batf_q'] < 0.05 for n in live[r])} of {len(live[r])}" for r in K], "")
    for n in ORD:
        f = lambda r: np.nan if not K[r]["c1"][n] else (f"f{K[r]['c1'][n]['feature']} ({'+' if K[r]['c1'][n]['sign'] > 0 else '-'}): top {K[r]['c1'][n]['top']} "
                                                       f"{K[r]['c1'][n]['top_rho']:+.2f}; BATF {K[r]['c1'][n]['batf']:+.2f}; MYC {K[r]['c1'][n]['myc']:+.2f}; "
                                                       f"NFKB1 {K[r]['c1'][n]['nfkb1']:+.2f}; FOXO1::ELK3 {K[r]['c1'][n]['foxo1']:+.2f}; best AP-1 rank {K[r]['c1'][n]['ap1_rank']}")
        add("Katko multiome", f"{n} top feature: strongest positive motif and focus motifs (sign-adjusted rho_within)", f(A), f(B), "")
        add("Katko multiome", f"{n} top feature: within-donor rho with BATF motif at 0h / 2.5h / 5h / 15h",
            *[" / ".join(f"{K[r]['bt'].loc[n, f'rho_{t}']:+.2f}" for t in ("0h", "2.5h", "5h", "15h")) for r in K], "n = 6,000 nuclei per timepoint")
        add("Katko multiome", f"{n} top feature: transfer AUROC 15h vs 0h [donor range]",
            *[f"{K[r]['t0'].loc[n, 'auroc_15h']:.2f} [{K[r]['t0'].loc[n, 'auroc_15h_donor_min']:.2f}, {K[r]['t0'].loc[n, 'auroc_15h_donor_max']:.2f}]" for r in K],
            "sign-adjusted; 6,000 vs 6,000 nuclei")
    add("Katko multiome", "SAE top features (5 seeds): transfer AUROC 15h vs 0h, range", *[rng(K[r]["t0"].loc[SAE, "auroc_15h"]) for r in K], "")
    for nm, ds in (("PCA", ["pca"]), ("ICA", ["ica"]), ("SAE (5 seeds)", SAE), ("random", ["random"]), ("random_cov", ["random_cov"])):
        for k, kn in (("motif", "motif"), ("tf", "regulon")):
            for c, lab, nd in ((f"{k}_frac_sig", f"fraction of features with >=1 significant {kn} link (BH q<0.05)", 2),
                               (f"{k}_frac_maxT_q05", f"fraction passing {kn} max-T permutation (BH q<0.05)", 2),
                               (f"{k}_maxrho_median", f"median max |rho within| with {kn}s", 3),
                               (f"{k}_frac_scores_linked_median", f"median share of all {kn}s linked per feature", 2)):
                add("Katko multiome", f"{nm}: {lab}", *[rng(K[r]["ms"].loc[ds, c], nd) for r in K],
                    f"null95 max|rho| = " + "/".join(f"{K[r]['ms'].loc['pca', k + '_null95_max_abs_rho']:.3f}" for r in K))
        add("Katko multiome", f"{nm}: share of features whose best motif is an AP-1-site motif", *[rng(K[r]["dv"].loc[ds, "frac_best_motif_AP1site"]) for r in K], "")
        g = lambda r: K[r]["tt"][(~K[r]["tt"]["dead_in_katko"].astype(bool)) & K[r]["tt"]["dict"].isin(ds)].groupby("dict")["auroc_15h"]
        add("Katko multiome", f"{nm}: selected top-10 features, median AUROC 15h vs 0h (fraction > 0.5)",
            *[f"{rng(g(r).median())} ({rng(g(r).apply(lambda s: (s > .5).mean()))})" for r in K], "sign-adjusted")
    for n in ("diffmeans", "probe"):
        for k in ("motif", "tf"):
            add("Katko multiome", f"{n}: max |rho within| with {k}s", *[round(float(K[r]["ms"].loc[n, f"{k}_maxrho_median"]), 3) for r in K], "single direction")

# ------------------------------------------------------------------ 3b. 10x PBMC multiome
pdir = {A: f"{R}/multiome/pbmc10x_{A}_L7", B: f"{R}/multiome/pbmc10x_{B}_L7"}
if all(os.path.exists(f"{d}/lineage_features.csv") for d in pdir.values()):
    pm = {r: pd.read_csv(f"{d}/method_summary.csv").set_index("dict") for r, d in pdir.items()}
    lf = {r: pd.read_csv(f"{d}/lineage_features.csv") for r, d in pdir.items()}
    add("10x PBMC multiome", "cells / cell-type strata", *[f"{json.load(open(f'{d}/link_meta.json'))['n_cells']} / {json.load(open(f'{d}/link_meta.json'))['n_strata']}" for d in pdir.values()], "")
    FAMS = (("PCA", ["pca"]), ("ICA", ["ica"]), ("SAE (5 seeds)", SAE), ("random fitted 16", ["random"]), ("random_cov fitted 16", ["random_cov"]),
            ("random x256 iso", ["random256"]), ("random x256 cell-cov", ["random_cellcov256"]))
    for lin in ("Monocyte", "T", "B", "NK"):
        for nm, ds in FAMS:
            x = [l[(l.lineage == lin) & l["dict"].isin(ds)] for l in (lf[A], lf[B])]
            add("10x PBMC multiome", f"{lin} lineage feature, {nm}: best one-vs-rest RNA AUROC", *[round(float(np.maximum(v.auroc, 1 - v.auroc).mean()), 3) for v in x], "SAE: mean of 5 seeds")
            add("10x PBMC multiome", f"{lin} lineage feature, {nm}: pooled rho with own lineage-TF accessibility", *[rng(v.rho_pooled_own_linTF) for v in x],
                dict(Monocyte="SPI1/CEBPA/CEBPB", T="TCF7/LEF1/GATA3", B="PAX5/EBF1", NK="TBX21/EOMES")[lin] + " composite")
            add("10x PBMC multiome", f"{lin} lineage feature, {nm}: own lineage is best-matching composite (fraction)", *[round(float(v.own_is_best.mean()), 2) for v in x], "")
            add("10x PBMC multiome", f"{lin} lineage feature, {nm}: rho within cell type (n positive with q<0.05 / n)",
                *[f"{rng(v.rho_within_celltype, 3)} ({int(((v.rho_within_celltype > 0) & (v.q_within < 0.05)).sum())}/{len(v)})" for v in x], "")
    for nm, ds in FAMS:
        for k in ("lineage", "tf", "chip", "program"):
            for c, lab, nd in ((f"{k}_frac_sig", "fraction of features with >=1 BH-significant within-cell-type link", 2), (f"{k}_frac_maxT_p05", "fraction with max-T permutation p<0.05", 2),
                               (f"{k}_maxrho_median", "median max |rho within|", 3)):
                add("10x PBMC multiome", f"{nm}, {k} scores: {lab}", *[rng(pm[r].loc[ds, c], nd) for r in (A, B)],
                    "null95 max|rho| = " + "/".join(f"{pm[r].loc['pca', k + '_null95_max_abs_rho']:.3f}" for r in (A, B)))

df = pd.DataFrame(rows)
out = f"{R}/report/soskic5d_external_validation_summary.csv"
df.to_csv(out, index=False)
pd.set_option("display.width", 320, "display.max_rows", 2000, "display.max_colwidth", 130)
print(df.drop(columns="note").to_string(index=False))
print("wrote", out, df.shape, "analyses:", df.analysis.value_counts().to_dict())
