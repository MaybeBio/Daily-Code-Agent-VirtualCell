"""Step 26. Time courses for the factors that come out of the NV-Rep ranking, in the layout of the
earlier candidate figures.

What it draws
  One panel per transcription factor. The red line with markers is the target type, the grey dashed
  line is the average of the other vulnerable types, and the blue dotted line is the average of the
  two resilient types C33 and C43. Seven timepoints from control to 2 wk.

  Reading a panel takes one rule. A factor matters for this type only if the red line separates
  from both of the others. A red line that tracks the grey one is a response of vulnerable types in
  general, and a red line that starts far below the others and then catches up is a low baseline,
  not an induction.

Where the factors come from
  By default the ranking written by step 24, which is the NV-Rep multi-component score computed
  among transcription factors. Pass --genes to name them yourself, or --source panelE to take the
  strongest regulons from step 25 instead.

Outputs (results/26_timecourse/)
    t1_timecourse_<type>       the panels, one figure per target type
    timecourse_values.csv      every line in the figures, so the numbers can be checked

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 26_timecourse_from_ranking.py
    python 26_timecourse_from_ranking.py --n 6 --direction both
    python 26_timecourse_from_ranking.py --genes Atf3 Sox11 Pax6
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.lines import Line2D

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--types", nargs="+", default=["28_FmidiOFF", "36_Novel"])
ap.add_argument("--genes", nargs="*", default=None, help="name the factors instead of ranking them")
ap.add_argument("--source", default="step24", choices=["step24", "panelE", "step23"],
                help="where the factors come from when --genes is not given")
ap.add_argument("--n", type=int, default=5, help="factors per direction")
ap.add_argument("--direction", default="susceptibility",
                choices=["susceptibility", "resilience", "both"])
ap.add_argument("--layout", default="target", choices=["target", "groups", "target3"],
                help="target draws one figure per susceptible type, that type against the "
                     "resilient types. groups compares the low-survival third with the high "
                     "survival third. target3 is the older three line version")
ap.add_argument("--cols", type=int, default=5, help="panels per row in the groups layout")
ap.add_argument("--font-scale", type=float, default=1.45,
                help="multiplies every font size, with the panels widened a little to match, so "
                     "the figure stays legible when placed beside others")
A = ap.parse_args()
FS = A.font_scale


def fs(x):
    return round(x * FS, 1)


ROOT = Path(A.root)
PROC = ROOT / "data" / "processed"
S23 = ROOT / "results" / "23_association_scan"
S24 = ROOT / "results" / "24_tf_ranking_nvrep"
S25 = ROOT / "results" / "25_panels_BE_tf"
OUT = ROOT / "results" / "26_timecourse"
OUT.mkdir(parents=True, exist_ok=True)
TPS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
RES_TYPES = ["33_M1", "43_AlphaONS"]
# The palette of the NV-Rep network figure. The other vulnerable types are drawn in a light red
# rather than grey, so the red family always means vulnerable and blue always means resilient.
RED, BLUE, INK = "#C62828", "#1F5FA8", "#222222"
VUL_LIGHT, RES_LIGHT, GREY = "#DFA0A0", "#A8C4E0", "#9E9E9E"


def require_arial():
    have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        for fn in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
            p = _P.FONT_DIR / fn
            if p.exists():
                font_manager.fontManager.addfont(str(p))
        have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        raise RuntimeError("Arial font not found. Figures must use Arial; install Arial and re-run.")


require_arial()
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"], "font.weight": "bold",
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "pdf.fonttype": 42,
                     "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)",
                           (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem}")


# ---------------------------------------------------------------- 1. data
print("[1] reading the pseudobulk written by step 17")
mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
have_tp = [t for t in TPS if t in set(mean_df.columns.get_level_values(1))]

# Step 17 also wrote bootstrap replicates of every type and timepoint. They are what gives a
# single RGC type a spread, since one type on its own has no spread across types.
BOOT = None
bz_path = PROC / "pseudobulk_bootstrap.npz"
if bz_path.exists():
    bz = np.load(bz_path, allow_pickle=True)
    BOOT = {"M": bz["matrix"].astype(np.float32),
            "genes": pd.Index([str(g) for g in bz["genes"]]),
            "meta": pd.read_csv(PROC / "pseudobulk_bootstrap_meta.csv")}
    print(f"    {BOOT['M'].shape[0]:,} bootstrap replicates available for the bands")

lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20].sort_values()
order = list(surv.index)
third = max(1, len(order) // 3)
low_types = order[:third]
print(f"    {len(order)} types, {len(have_tp)} timepoints, "
      f"{len(low_types)} types in the vulnerable third")

# ---------------------------------------------------------------- 2. which factors
if A.genes:
    genes_sus, genes_res = list(A.genes), []
else:
    if A.source == "step24":
        f = S24 / "tf_ranking_combined.csv"
        if not f.exists():
            raise SystemExit(f"{f} not found; run 24_tf_ranking_nvrep.py or pass --genes")
        r = pd.read_csv(f)
        genes_sus = list(r.nlargest(A.n, "combined_tf_score").gene)
        genes_res = list(r.nsmallest(A.n, "combined_tf_score").gene)
    elif A.source == "panelE":
        f = S25 / "panel_E_regulon_coefficients.csv"
        if not f.exists():
            raise SystemExit(f"{f} not found; run 25_panels_BE_tf.py or pass --genes")
        r = pd.read_csv(f)
        genes_sus = list(r.nlargest(A.n, "coefficient").concept_name)
        genes_res = list(r.nsmallest(A.n, "coefficient").concept_name)
    else:
        f = S23 / "association_all_TFs.csv"
        if not f.exists():
            raise SystemExit(f"{f} not found; run 23_association_scan.py or pass --genes")
        r = pd.read_csv(f).dropna(subset=["rho_baseline"])
        genes_sus = list(r.nsmallest(A.n, "rho_baseline").TF)     # high where cells die
        genes_res = list(r.nlargest(A.n, "rho_baseline").TF)

if A.layout in ("groups", "target") and not A.genes and A.direction == "susceptibility":
    # The two row layout shows both ends, which is what makes the comparison readable.
    genes = genes_sus[:A.n] + genes_res[:A.n]
elif A.direction == "susceptibility":
    genes = genes_sus
elif A.direction == "resilience":
    genes = genes_res
else:
    half = max(1, A.n // 2)
    genes = genes_sus[:half] + genes_res[:half]
genes = [g for g in dict.fromkeys(genes) if g in mean_df.index]
missing = [g for g in (A.genes or []) if g not in mean_df.index]
if missing:
    print(f"    [!] not found in the data and skipped: {', '.join(missing)}")
if not genes:
    raise SystemExit("none of the requested factors is present in the pseudobulk table")
print(f"[2] {len(genes)} factors: {', '.join(genes)}")


# ---------------------------------------------------------------- 3. the figures
TP_LABEL = {"control": "Ctrl", "12h": "12 h", "1d": "1 d", "2d": "2 d", "4d": "4 d",
            "1w": "1 wk", "2w": "2 wk"}
xlab = [TP_LABEL.get(p, p) for p in have_tp]
high_types = order[-third:]


def per_type(gene, types):
    """One row per type, one column per timepoint, so a spread across types can be drawn."""
    tt = [t for t in types if (t, "control") in mean_df.columns]
    return np.array([[mean_df[(t, p)].get(gene, np.nan) for p in have_tp] for t in tt], float)


def replicates(gene, types):
    """Every bootstrap replicate of these types, one row per replicate, one column per timepoint.
    Falls back to the per-type means when step 17 wrote no replicates."""
    if BOOT is None or gene not in BOOT["genes"]:
        return per_type(gene, types)
    j = BOOT["genes"].get_loc(gene)
    m = BOOT["meta"]
    out = []
    for p in have_tp:
        sel = m.index[(m["type"].isin(types)) & (m["timepoint"] == p)]
        out.append(BOOT["M"][sel.to_numpy(), j] if len(sel) else np.array([np.nan]))
    width = max(len(v) for v in out)
    return np.array([np.pad(v.astype(float), (0, width - len(v)), constant_values=np.nan)
                     for v in out]).T


def band(ax, M, color, label):
    """Mean across types with the standard error of that mean as a shaded band. The unit is the
    RGC type, not the cell, which is what makes the band an honest statement about types."""
    m = np.nanmean(M, 0)
    n = np.sum(~np.isnan(M), 0)
    se = np.nanstd(M, 0, ddof=1) / np.sqrt(np.maximum(n, 1))
    x = np.arange(len(have_tp))
    ax.fill_between(x, m - se, m + se, color=color, alpha=0.18, lw=0, zorder=2)
    ax.plot(x, m, color=color, lw=1.8, marker="o", ms=3.6, zorder=3, label=label)
    return m, se


rows = []
if A.layout == "target":
    # One figure per susceptible type. The red line is that type and the blue line is the two
    # resilient types, so the comparison is the one the experiment will test, rather than an
    # average over a third of the atlas.
    sus_set = set(genes_sus) if not A.genes else set()
    for tname in A.types:
        if (tname, "control") not in mean_df.columns:
            print(f"    [!] {tname} not in the data, skipped")
            continue
        n = len(genes)
        ncol = min(A.cols, n)
        nrow = int(np.ceil(n / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(2.55 * ncol + 0.8 + 0.5 * (FS - 1), 2.75 * nrow + 0.7 + 0.6 * (FS - 1)),
                                 squeeze=False)
        short = "C" + tname.split("_")[0]
        for k, g in enumerate(genes):
            ax = axes[k // ncol][k % ncol]
            mt, st = band(ax, replicates(g, [tname]), RED, short)
            mr, sr = band(ax, replicates(g, RES_TYPES), BLUE, "Resilient (C33, C43)")
            ax.set_title(g, fontsize=fs(11), style="italic",
                         color=(RED if (not sus_set or g in sus_set) else BLUE))
            ax.set_xticks(range(len(have_tp)), xlab, rotation=90, fontsize=fs(8))
            ax.tick_params(axis="y", labelsize=fs(8))
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            for p, a, b, c, d in zip(have_tp, mt, st, mr, sr):
                rows.append({"target_type": tname, "TF": g, "timepoint": p, "target_mean": a,
                             "target_sem": b, "resilient_mean": c, "resilient_sem": d})
        for k in range(n, nrow * ncol):
            axes[k // ncol][k % ncol].axis("off")
        handles = [Line2D([], [], color=RED, lw=1.8, marker="o", ms=3.6, label=short),
                   Line2D([], [], color=BLUE, lw=1.8, marker="o", ms=3.6,
                          label="Resilient (C33, C43)")]
        fig.legend(handles=handles, frameon=False, fontsize=fs(9.5), ncol=2, loc="upper center",
                   bbox_to_anchor=(0.5, 1.02))
        fig.supylabel("Expression (log-normalised)", fontsize=fs(10))
        fig.tight_layout(rect=[0.02, 0, 1, 0.96])
        save(fig, f"t1_timecourse_{tname}")
elif A.layout == "groups":
    # One panel per factor. The two lines are the third of the types that die and the third that
    # survive, so the figure says whether a factor separates the two groups and when.
    n = len(genes)
    ncol = min(A.cols, n)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.55 * ncol + 0.8 + 0.5 * (FS - 1), 2.75 * nrow + 0.7 + 0.6 * (FS - 1)),
                             squeeze=False)
    sus_set = set(genes_sus) if not A.genes else set()
    for k, g in enumerate(genes):
        ax = axes[k // ncol][k % ncol]
        ml, sl = band(ax, per_type(g, low_types), RED, "Low-survival types")
        mh, sh = band(ax, per_type(g, high_types), BLUE, "High-survival types")
        ax.set_title(g, fontsize=fs(11), style="italic",
                     color=(RED if (not sus_set or g in sus_set) else BLUE))
        ax.set_xticks(range(len(have_tp)), xlab, rotation=90, fontsize=fs(8))
        ax.tick_params(axis="y", labelsize=fs(8))
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for p, a, b, c, d in zip(have_tp, ml, sl, mh, sh):
            rows.append({"TF": g, "timepoint": p, "low_survival_mean": a, "low_survival_sem": b,
                         "high_survival_mean": c, "high_survival_sem": d})
    for k in range(n, nrow * ncol):
        axes[k // ncol][k % ncol].axis("off")
    handles = [Line2D([], [], color=RED, lw=1.8, marker="o", ms=3.6, label="Low-survival types"),
               Line2D([], [], color=BLUE, lw=1.8, marker="o", ms=3.6, label="High-survival types")]
    fig.legend(handles=handles, frameon=False, fontsize=fs(9.5), ncol=2, loc="upper center",
               bbox_to_anchor=(0.5, 1.02))
    fig.supylabel("Expression (log-normalised)", fontsize=fs(10))
    fig.tight_layout(rect=[0.02, 0, 1, 0.96])
    save(fig, "t1_timecourse_groups")
else:
    for tname in A.types:
        if (tname, "control") not in mean_df.columns:
            print(f"    [!] {tname} not in the data, skipped")
            continue
        others = [t for t in low_types if t != tname]
        res_t = [t for t in RES_TYPES if t != tname]
        n = len(genes)
        fig, axes = plt.subplots(1, n, figsize=(2.05 * n + 2.2 + 1.0 * (FS - 1), 3.1 + 0.9 * (FS - 1)))
        axes = np.atleast_1d(axes)
        for ax, g in zip(axes, genes):
            y_t = np.nanmean(per_type(g, [tname]), 0)
            y_o = np.nanmean(per_type(g, others), 0)
            y_r = np.nanmean(per_type(g, res_t), 0)
            ax.plot(range(len(have_tp)), y_o, color=VUL_LIGHT, lw=1.8, ls="--", zorder=2)
            ax.plot(range(len(have_tp)), y_r, color=BLUE, lw=1.6, ls=":", zorder=3)
            ax.plot(range(len(have_tp)), y_t, color=RED, lw=2.4, marker="o", ms=4.5, zorder=4)
            ax.set_title(g, fontsize=fs(12), style="italic")
            ax.set_xticks(range(len(have_tp)), xlab, rotation=90, fontsize=fs(8.5))
            ax.tick_params(axis="y", labelsize=fs(8))
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            for p, a, b, c in zip(have_tp, y_t, y_o, y_r):
                rows.append({"target_type": tname, "TF": g, "timepoint": p, "target": a,
                             "other_vulnerable": b, "resilient": c})
        axes[0].set_ylabel("Expression (log-normalised)", fontsize=fs(10))
        handles = [Line2D([], [], color=RED, lw=2.4, marker="o", ms=4.5,
                          label="C" + tname.split("_")[0]),
                   Line2D([], [], color=VUL_LIGHT, lw=1.8, ls="--", label="other vulnerable types"),
                   Line2D([], [], color=BLUE, lw=1.6, ls=":", label="resilient (C33, C43)")]
        axes[-1].legend(handles=handles, frameon=False, fontsize=fs(8.5), loc="upper left",
                        bbox_to_anchor=(1.04, 1.0))
        fig.suptitle(f"Top-ranked transcription factors in {tname}", fontsize=fs(13), y=1.02)
        fig.tight_layout()
        save(fig, f"t3_timecourse_{tname}")

pd.DataFrame(rows).round(4).to_csv(OUT / "timecourse_values.csv", index=False)
print(f"[3] done. {OUT}")
if A.layout in ("groups", "target"):
    print("    a factor separates the two groups only where the shaded bands do not overlap.")
    print("    Separation already present at Ctrl means the difference precedes the injury.")
else:
    print("    a factor matters for this type only if the red line separates from both the light")
    print("    red and the blue one. Red tracking light red is a general vulnerable-type response.")
