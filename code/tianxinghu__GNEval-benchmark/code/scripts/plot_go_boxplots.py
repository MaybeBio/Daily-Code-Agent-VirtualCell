#!/usr/bin/env python
"""Box plots of each validation metric per method across datasets."""
import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import method_labels as M                                      # noqa: E402
TOPK = "--topk" in sys.argv
SUBSAMPLE_TAG = None
RESULTS = os.path.join(HERE, "results", "topk" if TOPK else "")
SWEEP_COL = "top_k" if TOPK else "target_density"
FIGDIR = os.path.join(HERE, "paper", "figures")

METHODS = ["GenePT", "gene2vec", "UCE_ESM",
           "scGPT", "scFoundation", "Geneformer"]
BASELINE = "CSCORE"
DISPLAY = {"CSCORE": "CS-CORE", "CSCORE+raw": "CS-CORE (raw)",
           "CSCORE_cos+cos": "CS-CORE (cosine)",
           "CSCORE_stat+raw": "CS-CORE (stat)", "CSCORE_p+raw": "CS-CORE (p)"}

DATASETS = ["adamson", "endothelial", "GWCD4i", "Li2025_neuron_iAssembloid",
            "MOLM-13", "norman", "replogle_k562_essential", "replogle_rpe1_essential",
            "SARS-CoV-2", "Schmidt2022_CRISPRa_Perturbseq", "TianKampmann2019_iPSC",
            "TianKampmann2019_day7neuron",
            "Drager2021_neuron", "Leng2021_neuron", "Tian2020", "Tian2020_CRISPRa",
            "WholeBrain_ExcitatoryNeuron"]

CONTEXTUAL_EXTRA = {"scGPT": ["scGPT_ctx+cos", "scGPT_attn+raw"],
                    "Geneformer": ["Geneformer_ctx+cos", "Geneformer_attn+raw"],
                    "scFoundation": ["scFoundation_ctx+cos", "scFoundation_attn+raw"],
                    "GeneCompass": ["GeneCompass_ctx+cos", "GeneCompass_attn+raw"],
                    "RegFormer": ["RegFormer_ctx+cos"],
                    "scPRINT": ["scPRINT_ctx+cos", "scPRINT_attn+raw"]}
NO_STATIC = {"scPRINT"}
EMB_ORDER_COEXP = ["GenePT", "gene2vec", "UCE_ESM",
                   "scGPT", "scFoundation", "Geneformer", "GeneCompass",
                   "RegFormer", "scPRINT"]
METHODS_CSCORE_COS = ["CSCORE_cos+cos", "CSCORE_stat+raw", "CSCORE_p+raw"]
METHODS_CELLORACLE = ["CellOracle+raw"]
METHODS_COEXP = [m for e in EMB_ORDER_COEXP
                 for m in ((() if e in NO_STATIC else (f"{e}+cos",))
                           + tuple(CONTEXTUAL_EXTRA.get(e, [])))] \
                + METHODS_CSCORE_COS + METHODS_CELLORACLE
BASELINE_COEXP = "CSCORE+raw"
EXCLUDE_DATASETS = {"Li2025_neuron_iAssembloid", "TianKampmann2019_iPSC",
                    "TianKampmann2019_day7neuron"}
DATASETS = [d for d in DATASETS if d not in EXCLUDE_DATASETS]
DATASETS_COEXP = DATASETS      # both arms cover the same panel

# method -> result-tree dir holding it (the UCE dir holds the UCE_ESM embedding).
METHOD_DIR = {"GenePT": "GenePT", "scGPT": "scGPT", "gene2vec": "gene2vec",
              "scFoundation": "scFoundation", "Geneformer": "Geneformer",
              "UCE_ESM": "UCE", "CSCORE": "CSCORE", "CSCORE_cos": "CSCORE_cos",
              "CSCORE_stat": "CSCORE_stat", "CSCORE_p": "CSCORE_p",
              # contextual trees are named after the method itself
              "scGPT_ctx": "scGPT_ctx", "scGPT_attn": "scGPT_attn",
              "Geneformer_ctx": "Geneformer_ctx",
              "Geneformer_attn": "Geneformer_attn",
              "scFoundation_ctx": "scFoundation_ctx",
              "scFoundation_attn": "scFoundation_attn",
              "GeneCompass_ctx": "GeneCompass_ctx",
              "GeneCompass_attn": "GeneCompass_attn",
              "GeneCompass": "GeneCompass",
              "RegFormer": "RegFormer", "RegFormer_ctx": "RegFormer_ctx",
              "scPRINT_ctx": "scPRINT_ctx", "scPRINT_attn": "scPRINT_attn",
              "CellOracle": "CellOracle"}

C_RAW = "#2a78d6"
C_GAUSS = "#eb6834"
C_PC1 = "#1baf7a"
C_BASE = "#52514e"
INK = "#0b0b0b"
INK_MUTED = "#52514e"
GRID = "#e3e2de"


def colour_of(method):
    if method.startswith("CSCORE"):
        return C_BASE
    if method.endswith("+cos_pc1"):
        return C_PC1
    if method.endswith(("+gauss", "+cos_gauss")):
        return C_GAUSS
    return C_RAW


CONFIGS = {
    "go_auroc": dict(
        source="summary", col="go_auroc", out="go_auroc_box",
        label="GO AUROC", ref=0.5, ref_label="random (0.5)", fmt="%.3f",
        note="Figure 1 as a distribution"),
    "go_auroc_p": dict(
        source="summary", col="go_auroc_p", out="go_auroc_p_box", neglog10=True,
        label="AUROC significance  $-\\log_{10}p$", ref=1.3, ref_label="$p=0.05$",
        symlog=True, fmt="%.1f", note="Figure 2 as a distribution"),
    "go_auprc": dict(
        source="summary", col="go_auprc", out="go_auprc_box",
        label="GO AUPRC", ref=None, fmt="%.3f",
        note="Figure 3 as a distribution; the baseline GO-pair rate differs per dataset"),
    "go_precision": dict(
        source="summary", col="go_precision_all_edges", out="go_precision_box",
        label="GO precision (all edges)", ref=None, fmt="%.3f",
        note="Figure 4 as a distribution; the baseline GO-pair rate differs per dataset"),
    "go_or": dict(
        source="perk", col="go_evaluation_per_k.csv", check="go_fisher_p_all_edges",
        out="go_or_box", label="Fisher odds ratio (all edges)", ref=1.0,
        ref_label="no enrichment (1.0)", fmt="%.2f",
        note="Table 4 as a distribution"),
    "go_fisher": dict(
        source="summary", col="go_fisher_p_all_edges", out="go_fisher_box",
        neglog10=True, label="Fisher enrichment  $-\\log_{10}p$", ref=1.3,
        ref_label="$p=0.05$", symlog=True, fmt="%.1f",
        note="Table 5 as a distribution; $-\\log_{10}p$ capped at 300 (underflow)"),
}

MIN_REG = 10
PERT = {
    "support_rate": dict(
        source="summary", col="support_rate", min_reg=MIN_REG, out="support_rate_box",
        label="Regulator support rate", ref=None, fmt="%.3f",
        note="support-rate heatmap as a distribution; regulators with $\\geq 1$ "
             "supported edge"),
    "edge_support_rate": dict(
        source="edge_summary", col="mean_edge_support_rate", min_reg=MIN_REG,
        out="edge_support_rate_box", label="Mean per-regulator edge support rate",
        ref=None, fmt="%.3f",
        note="edge-support heatmap as a distribution; fraction of a regulator's edges "
             "that are DE-supported"),
    "enrich_sig_rate": dict(
        source="summary", col="enrich_sig_rate", min_reg=MIN_REG,
        out="enrich_sig_rate_box", label="Significant-overlap fraction", ref=None,
        fmt="%.3f",
        note="significant-overlap heatmap as a distribution; per-regulator Fisher "
             "test on the edge set"),
}

# Jaccard > 0.3 counterparts: same panels off the go03_* columns / files.
GO03 = {
    "go_auroc": dict(col="go03_auroc", out="go03_auroc_box"),
    "go_auroc_p": dict(col="go03_auroc_p", out="go03_auroc_p_box"),
    "go_auprc": dict(col="go03_auprc", out="go03_auprc_box"),
    "go_precision": dict(col="go03_precision_all_edges", out="go03_precision_box"),
    "go_or": dict(col="go_evaluation_go03_per_k.csv", check="go03_fisher_p_all_edges",
                  out="go03_or_box"),
    "go_fisher": dict(col="go03_fisher_p_all_edges", out="go03_fisher_box"),
}


def summary_table(min_reg=None):
    """One row per (dataset, method, target_density); GO metrics are DE-independent."""
    d = pd.read_csv(os.path.join(RESULTS, "supported_regulators_summary.csv"))
    d = d[d["de_test"] == "sceptre"]
    if min_reg is not None:
        d = d[d["reg_tested"] >= min_reg]
    return d.copy()


def fixed_universe_table(min_positives=None):
    """The fixed-universe re-scoring (scripts/fixed_universe_eval.py)."""
    d = pd.read_csv(os.path.join(RESULTS, "fixed_universe_summary.csv"))
    d = d[~d["missing_run"].astype(bool)]
    if min_positives is not None:
        d = d[d["n_positive_in_edges"] >= min_positives]
    return d.copy()


def edge_support_table(min_reg):
    """Edge-support table, with `source` renamed to `method`."""
    d = pd.read_csv(os.path.join(RESULTS, "edge_support_rate_summary.csv"))
    d = d[(d["de_test"] == "sceptre") & (d["n_regulators_testable"] >= min_reg)]
    return d.rename(columns={"source": "method"}).copy()


def run_dir(method, dataset, density, lam):
    """The result dir for one run, picked by the lam the summary recorded."""
    SUFFIX_DIR = [("+cos_pc1", "coexpression_pc1"),
                  ("+cos_gauss", "coexpression_gauss"),
                  ("+cos", "coexpression"),
                  ("+raw", "coexpression"),
                  ("+gauss", "gaussianized")]
    base, sub = method, None
    for suf, d in SUFFIX_DIR:
        if method.endswith(suf):
            base, sub = method[: -len(suf)], d
            break
    src = METHOD_DIR.get(base)
    if src is None:
        return None
    parts = [HERE, src, "results1"]
    if sub:
        parts.append(sub)
    if SUBSAMPLE_TAG:
        parts.append(SUBSAMPLE_TAG)
    dens = (f"topk_{int(density)}" if TOPK else
            "density_" + ("%g" % density).replace(".", "_"))
    cands = glob.glob(os.path.join(*parts, dataset, dens, "best_lam_*"))
    targets = (float(lam), round(float(lam), 4))
    best, err = None, np.inf
    for c in cands:
        m = re.match(r"best_lam_(.+)$", os.path.basename(c))
        try:
            v = float(m.group(1).replace("_", "."))
        except (AttributeError, ValueError):
            continue
        e = min(abs(v - t) for t in targets)
        if e < err:
            best, err = c, e
    return best if err < 1e-6 else None


def collect_perk(cfg, rows):
    """all-edges odds ratio per summary row, verified against the summary's Fisher p."""
    vals, missing, mismatched = [], 0, 0
    for _, r in rows.iterrows():
        d = run_dir(r["method"], r["dataset"], r[SWEEP_COL], r["lam"])
        path = os.path.join(d, cfg["col"]) if d else None
        if not path or not os.path.exists(path):
            vals.append(np.nan)
            missing += 1
            continue
        df = pd.read_csv(path)
        if df.empty:
            vals.append(np.nan)
            missing += 1
            continue
        row = df.loc[df["K"].idxmax()]              # all-edges row = largest K
        ref = r.get(cfg["check"])
        got = row.get("fisher_p_value")
        if pd.notna(ref) and pd.notna(got) and not np.isclose(
                np.log10(max(float(ref), 1e-300)), np.log10(max(float(got), 1e-300)),
                rtol=0, atol=1e-3):
            vals.append(np.nan)
            mismatched += 1
            continue
        vals.append(float(row["fisher_odds_ratio"]))
    if missing or mismatched:
        print(f"  [{cfg['col']}] {missing} run(s) missing, "
              f"{mismatched} rejected on Fisher-p mismatch")
    return np.asarray(vals, dtype=float)


TOPK_FLOOR = 5000


def restrict_topk_ladder(d):
    """Drop the top-K rungs a method should not be averaged over."""
    if not TOPK or SWEEP_COL not in d.columns:
        return d
    k = pd.to_numeric(d[SWEEP_COL], errors="coerce")
    kmax = k.groupby([d["dataset"], d["method"]]).transform("max")
    return d[np.where(kmax > TOPK_FLOOR, k >= TOPK_FLOOR, k == kmax)]


def load(cfg):
    """-> DataFrame indexed by dataset, columns = methods, averaged over densities."""
    if cfg["source"] == "edge_summary":
        d = edge_support_table(cfg["min_reg"])
    elif cfg["source"] == "fixed":
        d = fixed_universe_table(cfg.get("min_positives"))
    else:
        d = summary_table(cfg.get("min_reg"))
    if cfg["source"] in ("summary", "edge_summary", "fixed"):
        v = pd.to_numeric(d[cfg["col"]], errors="coerce")
        if cfg.get("neglog10"):
            v = -np.log10(v.clip(lower=1e-300))
    else:
        v = pd.Series(collect_perk(cfg, d), index=d.index)
    d = d.assign(_v=v).dropna(subset=["_v"])
    d = restrict_topk_ladder(d)
    wide = d.groupby(["dataset", "method"])["_v"].mean().unstack()
    return wide.reindex(index=DATASETS, columns=METHODS + [BASELINE])


def draw(ax, wide, cfg, compact=False):
    methods = METHODS + [BASELINE]
    cols = [wide[m].dropna().values for m in methods]
    pos = np.arange(len(methods))

    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_xlim(-0.7, len(methods) - 0.3)

    if cfg.get("ref") is not None:
        ax.axhline(cfg["ref"], color=INK_MUTED, lw=1.0, ls=(0, (4, 3)), zorder=1)

    bp = ax.boxplot([c for c in cols], positions=pos, widths=0.62, showfliers=False,
                    patch_artist=True, medianprops=dict(lw=1.8),
                    whiskerprops=dict(lw=1.0), capprops=dict(lw=1.0))
    for i, m in enumerate(methods):
        c = colour_of(m)
        bp["boxes"][i].set(facecolor=c, alpha=0.16, edgecolor=c, lw=1.4)
        bp["medians"][i].set_color(c)
        for k in ("whiskers", "caps"):
            for art in bp[k][2 * i:2 * i + 2]:
                art.set_color(c)

    rng = np.random.default_rng(0)                  # reproducible jitter
    for i, vals in enumerate(cols):
        if not len(vals):
            continue
        x = i + rng.uniform(-0.17, 0.17, len(vals))
        ax.scatter(x, vals, s=11 if compact else 17, color=INK_MUTED, alpha=0.55,
                   linewidths=0.6, edgecolors="white", zorder=3)

    if cfg.get("symlog"):
        ax.set_yscale("symlog", linthresh=1.0, linscale=0.5)
        ax.set_yticks([0, 1, 10, 100])
        ax.set_yticklabels(["0", "1", "10", "100"])

    backing = dict(facecolor="white", alpha=0.8, edgecolor="none",
                   boxstyle="square,pad=0.15")
    if not compact and cfg.get("ref") is not None:
        ax.annotate(cfg["ref_label"], xy=(len(methods) - 0.55, cfg["ref"]),
                    xytext=(0, 3), textcoords="offset points", ha="right",
                    va="bottom", fontsize=7.5, color=INK_MUTED, bbox=backing)

    ax.set_xticks(pos)
    ax.set_xticklabels([DISPLAY.get(m, M.reading(m)) for m in methods], rotation=35, ha="right",
                       fontsize=8 if compact else 9, color=INK)
    ax.set_ylabel(cfg["label"], fontsize=8.5 if compact else 10, color=INK)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK_MUTED, length=3)

    # one selective label per box: the median, the statistic the box is about.
    if not compact:
        top = ax.get_ylim()[1]
        for i, vals in enumerate(cols):
            if len(vals):
                ax.text(i, top, cfg["fmt"] % np.median(vals), ha="center", va="bottom",
                        fontsize=7.5, color=INK_MUTED)


def legend_handles(wide):
    n_emb = int(wide[METHODS].notna().sum(axis=1).gt(0).sum())
    n_cs = int(wide[BASELINE].notna().sum())
    handles = [
        Patch(facecolor=C_RAW, alpha=0.16, edgecolor=C_RAW, lw=1.4,
              label="raw embedding"),
    ]
    # Only advertise colours that actually appear in this figure.
    if any(m.endswith("+cos_pc1") for m in METHODS):
        handles.append(Patch(facecolor=C_PC1, alpha=0.16, edgecolor=C_PC1, lw=1.4,
                             label="PC1-residualized (+cos\\_pc1)".replace("\\", "")))
    if any(m.endswith(("+gauss", "+cos_gauss")) for m in METHODS):
        handles.append(Patch(facecolor=C_GAUSS, alpha=0.16, edgecolor=C_GAUSS, lw=1.4,
                             label="quantile-gaussianized"))
    return handles + [
        Line2D([], [], ls="", marker="o", ms=4.5, color=INK_MUTED, alpha=0.55,
               label=f"one dataset ({n_emb} total)"),
        Patch(facecolor=C_BASE, alpha=0.16, edgecolor=C_BASE, lw=1.4,
              label=f"CS-CORE: expression baseline, {n_cs} datasets"),
    ]


SUBTITLE = ("box = spread across datasets, each averaged over edge counts "
            "5k / 10k / 20k" if TOPK else
            "box = spread across datasets, each averaged over densities "
            "0.05 / 0.10 / 0.15")


def one(cfg):
    wide = load(cfg)
    fig, ax = plt.subplots(figsize=(9.6, 4.9), layout="constrained")
    draw(ax, wide, cfg)
    ax.set_title(f"{cfg['label']} by embedding source", fontsize=12, color=INK,
                 loc="left", pad=28)
    ax.annotate(f"{cfg['note']} · {SUBTITLE}", xy=(0, 1), xycoords="axes fraction",
                xytext=(0, 11), textcoords="offset points", fontsize=8.5,
                color=INK_MUTED)
    fig.legend(handles=legend_handles(wide), loc="outside lower center", ncol=4,
               frameon=False, fontsize=8.5, labelcolor=INK_MUTED)
    out = os.path.join(FIGDIR, cfg["out"] + ".png")
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved ->", os.path.relpath(out, HERE))
    return wide


def overview(cfgs, out_name):
    ncol = min(3, len(cfgs))
    nrow = int(np.ceil(len(cfgs) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(17 / 3 * ncol, 4.5 * nrow),
                             layout="constrained", squeeze=False)
    axes = axes.ravel()
    wide = None
    for ax in axes[len(cfgs):]:
        ax.axis("off")
    for ax, cfg in zip(axes, cfgs.values()):
        wide = load(cfg)
        draw(ax, wide, cfg, compact=True)
        ax.set_title(cfg["label"], fontsize=10, color=INK, loc="left")
    fig.legend(handles=legend_handles(wide), loc="outside lower center", ncol=4,
               frameon=False, fontsize=9.5, labelcolor=INK_MUTED)
    out = os.path.join(FIGDIR, out_name + ".png")
    fig.savefig(out, dpi=170, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved ->", os.path.relpath(out, HERE))


def main():
    global METHODS, BASELINE, DATASETS
    ap = argparse.ArgumentParser()
    ap.add_argument("metric", nargs="?", choices=sorted(set(CONFIGS) | set(PERT)))
    ap.add_argument("--go03", action="store_true",
                    help="build the stricter Jaccard > 0.3 counterparts")
    ap.add_argument("--pert", action="store_true",
                    help="build the perturb-seq (sceptre DE) panels instead of the GO "
                         "ones: support rate, edge support rate, significant overlap")
    ap.add_argument("--topk", action="store_true",
                    help="plot the fixed-edge-count sweep (results/topk/) instead of "
                         "the density sweep; figures get a topk_ filename prefix")
    ap.add_argument("--coexp", action="store_true",
                    help="plot the coexpression arm (<src>+cos / CSCORE+raw) instead "
                         "of the glasso arm; figures get a cos_ filename prefix")
    a = ap.parse_args()
    if a.pert and a.go03:
        ap.error("--go03 applies to the GO panels only")

    prefix = "topk_" if a.topk else ""
    if a.coexp:
        METHODS, BASELINE, DATASETS = METHODS_COEXP, BASELINE_COEXP, DATASETS_COEXP
        prefix += "cos_"

    cfgs = {k: dict(v) for k, v in (PERT if a.pert else CONFIGS).items()}
    if a.go03:
        for k, over in GO03.items():
            cfgs[k].update(over)
            cfgs[k]["label"] += "  (Jaccard $>0.3$)"
    if prefix:
        for cfg in cfgs.values():
            cfg["out"] = prefix + cfg["out"]

    if a.metric:
        if a.metric not in cfgs:
            ap.error(f"{a.metric!r} is not one of the "
                     f"{'perturb-seq' if a.pert else 'GO'} panels: {sorted(cfgs)}")
        one(cfgs[a.metric])
        return
    for cfg in cfgs.values():
        one(cfg)
    name = ("pert_box_overview" if a.pert else
            "go03_box_overview" if a.go03 else "go_box_overview")
    overview(cfgs, prefix + name)


if __name__ == "__main__":
    main()

MIN_POSITIVES = 10

SELECTED_GO = {
    "go_or": dict(source="fixed", col="go_or", out="sel_go_or",
                  label="Fisher odds ratio", ref=1.0, ref_label="no enrichment (1.0)",
                  fmt="%.2f", note="fixed response universe, not the method's vocabulary"),
    "go_auroc": dict(CONFIGS["go_auroc"]),
    "go_auprc": dict(CONFIGS["go_auprc"]),
}
SELECTED_GO03 = {
    "go_or": dict(SELECTED_GO["go_or"], col="go03_or", out="sel_go03_or"),
    "go_auroc": {**CONFIGS["go_auroc"], **GO03["go_auroc"]},
    "go_auprc": {**CONFIGS["go_auprc"], **GO03["go_auprc"]},
}
SELECTED_PERT = {
    "de_or": dict(source="fixed", col="de_fisher_or", min_positives=MIN_POSITIVES,
                  out="sel_de_or", label="DE Fisher odds ratio", ref=1.0,
                  ref_label="no enrichment (1.0)", fmt="%.2f",
                  note="DE table as a reference edge set, on the testable subgraph"),
    "de_auroc": dict(source="fixed", col="de_auroc", min_positives=MIN_POSITIVES,
                     out="sel_de_auroc", label="DE AUROC", ref=0.5,
                     ref_label="random (0.5)", fmt="%.3f",
                     note="ranking of DE pairs inside the selected edge set"),
    "enrich_sig_rate": dict(PERT["enrich_sig_rate"]),
}
SELECTED_GO_ORDER = ["go_or", "go_auroc", "go_auprc"]
SELECTED_PERT_ORDER = ["de_or", "de_auroc", "enrich_sig_rate"]
