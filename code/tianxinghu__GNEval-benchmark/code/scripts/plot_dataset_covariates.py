#!/usr/bin/env python
"""Test whether dataset covariates shift the metrics."""
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, rankdata, spearmanr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "scripts"))
import plot_go_boxplots as B

FIGDIR = os.path.join(HERE, "paper", "figures")
def out_paths(topk):
    """Per-arm CSV names."""
    pre = "topk_" if topk else ""
    return (os.path.join(HERE, "results", f"{pre}dataset_covariate_tests.csv"),
            os.path.join(HERE, "results", f"{pre}dataset_covariate_values.csv"))

METHODS = ["GenePT+cos", "gene2vec+cos", "UCE_ESM+cos",
           "scGPT+cos", "scGPT_ctx+cos", "scGPT_attn+raw",
           "scFoundation+cos", "scFoundation_ctx+cos", "scFoundation_attn+raw",
           "Geneformer+cos", "Geneformer_ctx+cos", "Geneformer_attn+raw",
           "GeneCompass+cos", "GeneCompass_ctx+cos", "GeneCompass_attn+raw",
           "RegFormer+cos", "RegFormer_ctx+cos",
           "scPRINT_ctx+cos", "scPRINT_attn+raw", "CSCORE_stat+raw"]

ANNOT = {
    "adamson":                     dict(label="Adamson",        tissue="blood",  system="line",    lineage="myeloid-line", species="human", pert="CRISPRi"),
    "norman":                      dict(label="Norman",         tissue="blood",  system="line",    lineage="myeloid-line", species="human", pert="CRISPRa"),
    "replogle_k562_essential":     dict(label="Replogle K562",  tissue="blood",  system="line",    lineage="myeloid-line", species="human", pert="CRISPRi"),
    "MOLM-13":                     dict(label="MOLM-13",        tissue="blood",  system="line",    lineage="myeloid-line", species="human", pert="CRISPRko"),
    "Schmidt2022_CRISPRa_Perturbseq": dict(label="Schmidt T",   tissue="blood",  system="primary", lineage="lymphoid",     species="human", pert="CRISPRa"),
    "GWCD4i":                      dict(label="GWCD4i",         tissue="blood",  system="primary", lineage="lymphoid",     species="human", pert="CRISPRi"),
    "TianKampmann2019_day7neuron": dict(label="TK day7neuron",  tissue="brain",  system="ipsc",    lineage="neuron",       species="human", pert="CRISPRi"),
    "Tian2020":                    dict(label="Tian2020 i",     tissue="brain",  system="ipsc",    lineage="neuron",       species="human", pert="CRISPRi"),
    "Tian2020_CRISPRa":            dict(label="Tian2020 a",     tissue="brain",  system="ipsc",    lineage="neuron",       species="human", pert="CRISPRa"),
    "Li2025_neuron_iAssembloid":   dict(label="Li2025",         tissue="brain",  system="ipsc",    lineage="neuron",       species="human", pert="CRISPRi"),
    "Drager2021_neuron":           dict(label="Drager microglia", tissue="brain", system="ipsc",   lineage="glia",         species="human", pert="CRISPRi"),
    "Leng2021_neuron":             dict(label="Leng astrocyte", tissue="brain",  system="ipsc",    lineage="glia",         species="human", pert="CRISPRi"),
    "WholeBrain_ExcitatoryNeuron": dict(label="WholeBrain exc.", tissue="brain", system="primary", lineage="neuron",       species="mouse", pert="CRISPR?"),
    "SARS-CoV-2":                  dict(label="SARS-CoV-2",     tissue="lung",   system="line",    lineage="epithelial",   species="human", pert="CRISPRi"),
    "replogle_rpe1_essential":     dict(label="Replogle RPE1",  tissue="eye",    system="line",    lineage="epithelial",   species="human", pert="CRISPRi"),
    "endothelial":                 dict(label="Endothelial",    tissue="vessel", system="primary", lineage="endothelial",  species="human", pert="CRISPRi"),
    "TianKampmann2019_iPSC":       dict(label="TK iPSC",        tissue="ipsc",   system="ipsc",    lineage="stem",         species="human", pert="CRISPRi"),
}

ANNOT = {k: v for k, v in ANNOT.items() if k in set(B.DATASETS)}

SPLITS = [
    ("tissue", "Tissue: brain vs blood",
     lambda a: a["tissue"] == "brain", "brain",
     lambda a: a["tissue"] == "blood", "blood"),
    ("system", "System: cancer line vs primary/iPSC",
     lambda a: a["system"] == "line", "line",
     lambda a: a["system"] in ("primary", "ipsc"), "prim/iPSC"),
    ("lineage", "Cell type: neuron vs glia (brain only)",
     lambda a: a["lineage"] == "neuron", "neuron",
     lambda a: a["lineage"] == "glia", "glia"),
    ("pert", "Perturbation: CRISPRi vs CRISPRa",
     lambda a: a["pert"] == "CRISPRi", "CRISPRi",
     lambda a: a["pert"] == "CRISPRa", "CRISPRa"),
]

SINGLETONS = {"lung (n=1)": ["SARS-CoV-2"], "mouse (n=1)": ["WholeBrain_ExcitatoryNeuron"]}

MATCHED_IA = [("Tian2020 (one lab, one library, GSE152988)",
               ["Tian2020"], ["Tian2020_CRISPRa"]),
              ("K562 (same cell line, different labs)",
               ["adamson", "replogle_k562_essential"], ["norman"])]

GO_ORDER = list(B.SELECTED_GO_ORDER)
PERT_ORDER = list(B.SELECTED_PERT_ORDER)
FAM_LABEL = {"go": "GO reference, Jaccard > 0.1", "go03": "GO reference, Jaccard > 0.3",
             "pert": "Perturb-seq evidence"}
SHORT = {"go_or": "Fisher OR", "go_auroc": "AUROC", "go_auprc": "AUPRC",
         "de_or": "DE Fisher OR", "de_auroc": "DE AUROC",
         "enrich_sig_rate": "DE-overlap sig."}

C_A, C_B = B.C_RAW, B.C_GAUSS
INK, MUTED, GRID = B.INK, B.INK_MUTED, B.GRID


def set_arm(topk):
    B.TOPK = topk
    B.RESULTS = os.path.join(HERE, "results", "topk" if topk else "")
    B.SWEEP_COL = "top_k" if topk else "target_density"
    B.METHODS = METHODS
    B.BASELINE = "CSCORE+raw"


def metrics_of(family):
    if family == "pert":
        return [(k, B.SELECTED_PERT[k]) for k in PERT_ORDER]
    if family == "go03":
        return [(k, B.SELECTED_GO03[k]) for k in GO_ORDER]
    return [(k, B.SELECTED_GO[k]) for k in GO_ORDER]


COVARIATES = ["log10_cells", "n_regulators", "log10_de_density"]


def sig_de_edges(dataset):
    """Significant sceptre DE edges: BH-FDR < 0.05 within each regulator and |log2FC| > 0.25."""
    from statsmodels.stats.multitest import multipletests
    path = os.path.join(HERE, "data", dataset, "sceptre_de.csv")
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path)
    n = 0
    for _, g in df.groupby("regulator"):
        ok = g["p_value"].notna()
        if not ok.any():
            continue
        fdr = multipletests(g.loc[ok, "p_value"], method="fdr_bh")[1]
        n += int(((fdr < 0.05) & (g.loc[ok, "log_2_fold_change"].abs() > 0.25)).sum())
    return n


def scale_covariates():
    """Per-dataset size and DE-ground-truth density, for the confound check."""
    reg =(pd.read_csv(os.path.join(HERE, "results",
                                    "supported_regulators_summary.csv"))
           .groupby("dataset")["reg_tested"].median())
    rows = []
    for ds in ANNOT:
        md = json.load(open(os.path.join(
            HERE, "data", ds, "sceptre_input", "metadata.json")))
        de = sig_de_edges(ds)
        # tested pairs = tested regulators x response universe
        pairs = reg.get(ds, np.nan) * md["n_responses"]
        rows.append(dict(dataset=ds, n_cells=md["n_cells"],
                         n_regulators=md["n_regulators"],
                         reg_tested=reg.get(ds, np.nan), de_edges=de,
                         de_density=(de / pairs) if pairs else np.nan))
    d = pd.DataFrame(rows).set_index("dataset")
    d["log10_cells"] = np.log10(d["n_cells"])
    # a genuine zero (Li2025) floors just below the smallest non-zero density
    d["log10_de_density"] = np.log10(d["de_density"].clip(lower=1e-6))
    return d


def cliffs_delta(x, y):
    """P(x > y) - P(x < y); +1 means every x beats every y."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    gt = sum((xi > y).sum() for xi in x)
    lt = sum((xi < y).sum() for xi in x)
    return (gt - lt) / (len(x) * len(y))


def bh(p):
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    v = p[ok]
    if not len(v):
        return q
    order = np.argsort(v)
    ranked = v[order] * len(v) / (np.arange(len(v)) + 1)
    out = np.empty(len(v))
    out[order] = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1.0)
    q[ok] = out
    return q


def dataset_values(family, arm_topk):
    """metric -> Series over datasets (mean across the 20 methods)."""
    set_arm(arm_topk)
    out = {}
    for key, cfg in metrics_of(family):
        wide = B.load(cfg)                       # datasets x methods
        out[key] = wide[METHODS].mean(axis=1, skipna=True)
    return pd.DataFrame(out)


def run_tests(vals, scale):
    """One row per (split, metric): U test, Cliff's delta, and the scale check."""
    rows = []
    for skey, slabel, pa, na, pb, nb in SPLITS:
        A = [d for d, a in ANNOT.items() if pa(a)]
        Bg = [d for d, a in ANNOT.items() if pb(a)]
        for metric in vals.columns:
            x = vals.loc[vals.index.intersection(A), metric].dropna()
            y = vals.loc[vals.index.intersection(Bg), metric].dropna()
            p = delta = np.nan
            if len(x) >= 2 and len(y) >= 2:
                p = float(mannwhitneyu(x, y, alternative="two-sided").pvalue)
                delta = cliffs_delta(x, y)
            v = vals[metric].dropna()
            row = dict(
                split=skey, split_label=slabel, metric=metric,
                group_a=na, n_a=len(x), median_a=x.median() if len(x) else np.nan,
                group_b=nb, n_b=len(y), median_b=y.median() if len(y) else np.nan,
                p_mannwhitney=p, cliffs_delta=delta)
            worst = ""
            for cov in COVARIATES:
                r = spearmanr(scale.loc[v.index, cov], v)
                cx = scale.loc[vals.index.intersection(A), cov]
                cy = scale.loc[vals.index.intersection(Bg), cov]
                d_cov = (cliffs_delta(cx, cy)
                         if len(cx) >= 2 and len(cy) >= 2 else np.nan)
                row[f"rho_{cov}"] = r.correlation
                row[f"p_{cov}"] = r.pvalue
                row[f"delta_{cov}"] = d_cov
                if (np.isfinite(delta) and np.isfinite(d_cov)
                        and abs(d_cov) >= abs(delta) - 1e-9
                        and abs(r.correlation) >= 0.7 and not worst):
                    worst = cov
            row["confounded_by"] = worst
            rows.append(row)
    df = pd.DataFrame(rows)
    df["q_bh"] = bh(df["p_mannwhitney"].values)
    return df


def residual_tests(vals, scale):
    """Each split, re-tested after the DE-density confound is regressed out."""
    rows = []
    for metric in vals.columns:
        v = vals[metric].dropna()
        cov = scale.loc[v.index, "log10_de_density"]
        yr, xr = rankdata(v), rankdata(cov)
        res = pd.Series(yr - np.polyval(np.polyfit(xr, yr, 1), xr), index=v.index)
        for skey, slabel, pa, na, pb, nb in SPLITS:
            x = res[[d for d in res.index if pa(ANNOT[d])]]
            y = res[[d for d in res.index if pb(ANNOT[d])]]
            p = (float(mannwhitneyu(x, y, alternative="two-sided").pvalue)
                 if len(x) >= 2 and len(y) >= 2 else np.nan)
            rows.append(dict(split=skey, split_label=slabel, metric=metric,
                             group_a=na, n_a=len(x), median_res_a=x.median(),
                             group_b=nb, n_b=len(y), median_res_b=y.median(),
                             p_residual=p,
                             cliffs_delta_residual=(cliffs_delta(x, y)
                                                    if len(x) >= 2 and len(y) >= 2
                                                    else np.nan)))
    df = pd.DataFrame(rows)
    df["q_bh_residual"] = bh(df["p_residual"].values)
    return df


def matched_pairs(vals):
    """The controlled CRISPRi/a contrasts, as raw numbers rather than a test."""
    rows = []
    for label, i_sets, a_sets in MATCHED_IA:
        for metric in vals.columns:
            xi = vals.loc[vals.index.intersection(i_sets), metric]
            xa = vals.loc[vals.index.intersection(a_sets), metric]
            rows.append(dict(contrast=label, metric=metric,
                             crispri=float(xi.mean()), crispra=float(xa.mean()),
                             diff_a_minus_i=float(xa.mean() - xi.mean())))
    return pd.DataFrame(rows)


def draw(family, vals, tests, arm_name, out_png):
    metrics = [k for k, _ in metrics_of(family)]
    fig, axes = plt.subplots(len(SPLITS), len(metrics),
                             figsize=(2.35 * len(metrics), 2.3 * len(SPLITS)),
                             squeeze=False)
    for i, (skey, slabel, pa, na, pb, nb) in enumerate(SPLITS):
        A = [d for d, a in ANNOT.items() if pa(a)]
        Bg = [d for d, a in ANNOT.items() if pb(a)]
        for j, metric in enumerate(metrics):
            ax = axes[i][j]
            ax.set_axisbelow(True)
            ax.yaxis.grid(True, color=GRID, lw=0.7)
            x = vals.loc[vals.index.intersection(A), metric].dropna()
            y = vals.loc[vals.index.intersection(Bg), metric].dropna()
            for pos, v, c in ((0, x, C_A), (1, y, C_B)):
                if not len(v):
                    continue
                ax.scatter(np.full(len(v), pos) + np.random.RandomState(0)
                           .uniform(-.09, .09, len(v)), v, s=16, color=c,
                           alpha=.85, lw=0, zorder=3)
                ax.hlines(v.median(), pos - .28, pos + .28, color=c, lw=2.2, zorder=4)
            # the two singleton groups, as open marks on the same scale
            for k, (sl, dss) in enumerate(SINGLETONS.items()):
                for ds in dss:
                    if ds in vals.index and np.isfinite(vals.loc[ds, metric]):
                        ax.scatter([2 + k * 0.0], [vals.loc[ds, metric]], s=26,
                                   facecolor="none", edgecolor=INK, lw=1.1,
                                   marker="D" if k else "o", zorder=5)
            r = tests[(tests.split == skey) & (tests.metric == metric)]
            if len(r):
                r = r.iloc[0]
                star = "*" if np.isfinite(r.q_bh) and r.q_bh < 0.05 else ""
                txt = ("n/a" if not np.isfinite(r.p_mannwhitney)
                       else f"p={r.p_mannwhitney:.2f}  $\\delta$={r.cliffs_delta:+.2f}{star}")
                ax.set_title(txt, fontsize=6.5, color=INK if star else MUTED, pad=3)
            ax.set_xlim(-0.6, 2.6)
            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels([na, nb, "n=1"], fontsize=6.0, color=MUTED)
            ax.tick_params(axis="y", labelsize=6.5, colors=MUTED)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            if j == 0:
                ax.set_ylabel(slabel.split(":")[0], fontsize=7.5, color=INK)
            if i == 0:
                ax.text(0.5, 1.30, SHORT[metric], transform=ax.transAxes,
                        ha="center", fontsize=8, color=INK)
    fig.suptitle(f"{FAM_LABEL[family]} · {arm_name}\n"
                 f"does the dataset's biology move the metric?  (unit = dataset, n = 17)",
                 fontsize=9.5, y=0.997)
    fig.text(0.5, 0.006, "point = one dataset (mean over 20 methods) · bar = group "
             "median · open marks = the n=1 groups (\u25cb lung, \u25c7 mouse) · "
             "* = BH q < 0.05", ha="center", fontsize=7, color=MUTED)
    fig.tight_layout(rect=(0, 0.025, 1, 0.945))
    fig.savefig(out_png, dpi=200)
    plt.close(fig)
    print(f"wrote {out_png}")


def main():
    topk = "--topk" in sys.argv
    arm_name = "top-K sweep" if topk else "density sweep"
    prefix = "topk_" if topk else ""
    OUTCSV, VALCSV = out_paths(topk)
    scale = scale_covariates()
    all_tests, all_vals, all_matched, all_resid = [], [], [], []
    for family in ("go", "go03", "pert"):
        vals = dataset_values(family, topk)
        tests = run_tests(vals, scale)
        tests.insert(0, "family", family)
        tests.insert(0, "arm", arm_name)
        draw(family, vals, tests, arm_name,
             os.path.join(FIGDIR, f"{prefix}covariate_split_{family}.png"))
        r = residual_tests(vals, scale)
        r.insert(0, "family", family)
        r.insert(0, "arm", arm_name)
        all_resid.append(r)
        m = matched_pairs(vals)
        m.insert(0, "family", family)
        m.insert(0, "arm", arm_name)
        v = vals.copy()
        v.insert(0, "family", family)
        v.insert(0, "arm", arm_name)
        all_tests.append(tests)
        all_vals.append(v)
        all_matched.append(m)

    tests = pd.concat(all_tests, ignore_index=True)
    tests.to_csv(OUTCSV, index=False)
    vals = pd.concat(all_vals)
    ann = pd.DataFrame(ANNOT).T
    vals = vals.join(ann).join(scale)
    vals.to_csv(VALCSV)
    pd.concat(all_matched, ignore_index=True).to_csv(
        OUTCSV.replace(".csv", "_matched.csv"), index=False)
    resid = pd.concat(all_resid, ignore_index=True)
    resid.to_csv(OUTCSV.replace(".csv", "_residual.csv"), index=False)
    print(f"wrote {OUTCSV}\nwrote {VALCSV}")

    sig = tests[(tests.q_bh < 0.05)]
    print(f"\n{len(sig)} of {len(tests)} (split x metric) cells at BH q < 0.05")
    if len(sig):
        print(sig[["family", "split", "metric", "n_a", "n_b", "median_a", "median_b",
                   "cliffs_delta", "p_mannwhitney", "q_bh", "confounded_by"]]
              .to_string(index=False))
    print("\n=== after regressing out log10(DE density): which splits survive? ===")
    print(resid[resid.family == "pert"][
        ["split", "metric", "median_res_a", "median_res_b",
         "cliffs_delta_residual", "p_residual", "q_bh_residual"]].to_string(index=False))
    print("\n=== covariate -> metric, across all 17 datasets (Spearman) ===")
    print(tests.drop_duplicates(["family", "metric"])[
        ["family", "metric"] + [f"rho_{c}" for c in COVARIATES]
        + [f"p_{c}" for c in COVARIATES]].to_string(index=False))


if __name__ == "__main__":
    main()
