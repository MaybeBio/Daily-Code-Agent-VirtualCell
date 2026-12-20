"""Step 24. The NV-Rep multi-component ranking of panels B to E, restricted to transcription
factors.

What this is
  The handoff folder already contains a ranking of 2,000 highly variable genes built from four
  components, namely the sparse gated decoder weight, the in-silico perturbation effect, the
  association with the NV-Rep vulnerability axis, and the stability of the gene across bootstrap
  resamples. Each component is turned into a rank scaled to the range -1 to +1, and the combined
  score is their average. That is the formula the notebook asserts, and this script reproduces it
  exactly.

  The only change here is the gene universe. The four component scores are recomputed into ranks
  among transcription factors alone, so a factor is compared with other factors rather than with
  Gapdh and the ion channels. Nothing is retrained and no score is recalculated, which is why this
  takes seconds and stays faithful to the original pipeline.

Why renormalising matters
  In the full ranking a factor sits in the middle simply because structural and metabolic genes
  dominate both ends. Ranking within the factors puts the spread back where it is informative, and
  the direction of each factor is unchanged because the sign of each component is preserved.

Outputs (results/24_tf_ranking_nvrep/)
    tf_ranking_combined.csv    every transcription factor with the four components, renormalised
                               among factors, the combined score, its rank and its direction
    panel_C_TF                 the top five in each direction, in the layout of panel C
    panel_D_TF                 their expression across C28, C33, C36 and C43, as in panel D
    panel_C_TF_scores.csv      the plotted values

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 24_tf_ranking_nvrep.py --handoff ../03_gene_ranking
    python 24_tf_ranking_nvrep.py --handoff ... --top 8
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import re
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from scipy import sparse

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--handoff", default=str(_P.HANDOFF),
                help="the folder holding RGC_43283633.h5ad and nvrep_rgc_outputs")
ap.add_argument("--tf-list", default="", help="a transcription factor list; by default the one "
                                              "step 14 used is taken from results")
ap.add_argument("--top", type=int, default=5, help="factors shown per direction")
ap.add_argument("--rank-by", default="nvrep", choices=["nvrep", "types"],
                help="nvrep keeps the four component score, which is computed on the four Fig 6 "
                     "types. types re-ranks the same factors by their correlation with survival "
                     "across all 43 types, which is the statistic that validated in step 29")
ap.add_argument("--axis", default="induction", choices=["induction", "baseline"],
                help="with --rank-by types, whether to rank on the injury response or on the "
                     "uninjured level")
ap.add_argument("--font-scale", type=float, default=1.45,
                help="multiplies every font size in panels C and D, and the figure is enlarged to "
                     "match, so the panels stay legible when placed beside other figures")
ap.add_argument("--genes", nargs="*", default=None,
                help="show exactly these factors instead of the top ones, the sign of the score "
                     "still deciding which side each sits on")
A = ap.parse_args()

FS = A.font_scale          # every font size below is written as fs(x)


def fs(x):
    return round(x * FS, 1)


ROOT, HAND = Path(A.root), Path(A.handoff)
OUT = ROOT / "results" / "24_tf_ranking_nvrep"
OUT.mkdir(parents=True, exist_ok=True)
RANK = HAND / "nvrep_rgc_outputs" / "multi_component_gene_ranking_primary" / \
    "ranking_05_combined_primary_score.csv"
H5 = HAND / "RGC_43283633.h5ad"
COMPONENTS = ["decoder_score", "perturbation_score", "axis_association_score", "stability_score"]
# The palette of the NV-Rep network figure, so every panel of the figure matches.
VUL, RES, INK, GREY = "#C62828", "#1F5FA8", "#222222", "#9E9E9E"
VUL_LIGHT, RES_LIGHT = "#DFA0A0", "#A8C4E0"
CLUSTERS = ["43_AlphaONS", "33_M1", "36_Novel", "28_FmidiOFF"]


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
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "axes.grid": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42})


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


# ---------------------------------------------------------------- 1. inputs
if not RANK.exists():
    raise SystemExit(f"{RANK} not found. Point --handoff at the extracted handoff folder.")
df = pd.read_csv(RANK)
print(f"[1] {len(df):,} genes in the original ranking")

tf_file = Path(A.tf_list) if A.tf_list else ROOT / "results" / "14_injury_tfs_strict" / "tf_list_used.csv"
if not tf_file.exists():
    raise SystemExit(f"{tf_file} not found. Run 14_injury_tfs_strict.py, or pass --tf-list.")
tl = pd.read_csv(tf_file) if tf_file.suffix.lower() in (".csv",) else \
    pd.read_csv(tf_file, sep=None, engine="python", header=None, names=["symbol"])
tf_col = "symbol" if "symbol" in tl.columns else ("Symbol" if "Symbol" in tl.columns else tl.columns[0])
tf_set = {str(s).strip() for s in tl[tf_col] if str(s).strip()}
print(f"    {len(tf_set):,} transcription factors in {tf_file.name}")

# The original formula, verified against the notebook. Each component becomes a rank scaled to
# -1 to +1, and the combined score is the plain average of the four.
def combine(frame):
    norm = [2 * (frame[c].fillna(0).rank(method="average") - 1) / (len(frame) - 1) - 1
            for c in COMPONENTS]
    out = frame.copy()
    for c, v in zip(COMPONENTS, norm):
        out[f"{c}_tf_normalized"] = v.to_numpy()
    out["combined_tf_score"] = pd.concat(norm, axis=1).mean(axis=1).to_numpy()
    return out


check = combine(df)
assert np.allclose(check["combined_tf_score"], df["combined_primary_score"], atol=1e-10), \
    "the formula does not reproduce the original combined score; the ranking file may have changed"
print("    formula reproduces the published combined score exactly")

tf = df[df.gene.isin(tf_set)].copy()
if len(tf) < 20:
    raise SystemExit(f"only {len(tf)} transcription factors are among the 2,000 variable genes; "
                     "check that the list uses mouse symbols")
tf = combine(tf)
tf["combined_tf_rank_desc"] = tf["combined_tf_score"].rank(ascending=False).astype(int)
tf["direction"] = np.where(tf["combined_tf_score"] > 0, "susceptibility_associated",
                           "resilience_associated")
tf = tf.sort_values("combined_tf_score", ascending=False)
keep = ["gene", "combined_tf_score", "combined_tf_rank_desc", "direction"] + \
    [f"{c}_tf_normalized" for c in COMPONENTS] + COMPONENTS + \
    ["axis_association_pvalue", "combined_primary_score", "combined_primary_rank_desc"]
tf[[c for c in keep if c in tf.columns]].round(5).to_csv(OUT / "tf_ranking_combined.csv", index=False)
print(f"[2] {len(tf):,} of the 2,000 variable genes are transcription factors")
print(f"    {(tf.direction == 'susceptibility_associated').sum()} susceptibility associated, "
      f"{(tf.direction == 'resilience_associated').sum()} resilience associated")

# ---------------------------------------------------------------- 3b. optional re-ranking
# The four component score is computed on four types, which is why several of its top factors did
# not reproduce on the full atlas. Ranking the same factors by the 43 type statistic keeps the
# figure identical and puts the validated ones on it.
SCORE = "combined_tf_score"
if A.rank_by == "types":
    PROC = ROOT / "data" / "processed"
    mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
    mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
    lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
    lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
    cnt = pd.crosstab(lab["type"], lab["timepoint"])
    share = cnt / cnt.sum(0)
    surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
    yv_ = np.log2(surv.clip(lower=0.02))
    early = [t for t in ("12h", "1d", "2d") if t in set(mean_df.columns.get_level_values(1))]
    use_ = [t for t in yv_.index if (t, "control") in mean_df.columns]
    ctrl_ = mean_df.loc[:, [(t, "control") for t in use_]].set_axis(use_, axis=1)
    early_ = sum(mean_df.loc[:, [(t, p) for t in use_]].set_axis(use_, axis=1) for p in early) \
        / len(early)
    src_ = ctrl_ if A.axis == "baseline" else np.log2((early_ + 0.05) / (ctrl_ + 0.05))
    R_ = pd.DataFrame(np.nan_to_num(src_.to_numpy(float))).rank(axis=1).to_numpy()
    ry_ = pd.Series(yv_.reindex(use_).to_numpy()).rank().to_numpy()
    R_ = R_ - R_.mean(1, keepdims=True)
    ry_ = ry_ - ry_.mean()
    den_ = np.sqrt((R_ ** 2).sum(1) * (ry_ ** 2).sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        rho_ = pd.Series((R_ @ ry_) / np.where(den_ > 0, den_, np.nan), index=src_.index)
    # A negative correlation means higher where cells die, so the sign is flipped to keep the
    # susceptibility side positive, exactly as the four component score has it.
    tf["types_score"] = -tf["gene"].map(rho_)
    before = len(tf)
    tf = tf[tf["types_score"].notna()]
    SCORE = "types_score"
    print(f"[2b] re-ranked by the {A.axis} correlation across {len(use_)} types, "
          f"{len(tf)} of {before} factors measurable")

if A.genes:
    pick = tf[tf.gene.isin(A.genes)]
    missing = [g for g in A.genes if g not in set(pick.gene)]
    if missing:
        print(f"    [!] not among the ranked transcription factors and skipped: "
              f"{', '.join(missing)}")
    vul = pick[pick[SCORE] >= 0].sort_values(SCORE, ascending=False)
    res = pick[pick[SCORE] < 0].sort_values(SCORE)
else:
    vul = tf.nlargest(A.top, SCORE)
    res = tf.nsmallest(A.top, SCORE)
print("\n[3] result")
print("    susceptibility associated  " + ", ".join(
    f"{r.gene} ({getattr(r, SCORE):+.2f})" for r in vul.itertuples()))
print("    resilience associated      " + ", ".join(
    f"{r.gene} ({getattr(r, SCORE):+.2f})" for r in res.itertuples()))
print(f"\n    One sentence. Applying the NV-Rep multi-component ranking to the {len(tf)} "
      f"transcription factors among the 2,000 variable genes, "
      f"{', '.join(vul.gene.head(3))} rank highest on the susceptibility side and "
      f"{', '.join(res.gene.head(3))} on the resilience side.")

# ---------------------------------------------------------------- 4. panel C
# Reading order. The susceptibility block sits on top with the longest bar first and the bars
# shortening downwards, and the resilience block sits below it with its longest bar at the very
# bottom, so each block is read outwards from the zero line. barh puts row 0 at the bottom, so the
# frame is built bottom upwards.
plot_df = pd.concat([res.sort_values(SCORE), vul.sort_values(SCORE)], ignore_index=True)
colors = [RES if v < 0 else VUL for v in plot_df[SCORE]]
fig, ax = plt.subplots(figsize=(4.5 + 2.4 * (FS - 1),
                                0.3 * len(plot_df) + 1.2 + 0.5 * (FS - 1)), dpi=300)
ax.barh(plot_df["gene"], plot_df[SCORE], color=colors, edgecolor="white", linewidth=0.6)
ax.axvline(0, color=INK, linewidth=0.8)
TITLE = ("Combined primary ranking,\ntranscription factors only" if SCORE == "combined_tf_score"
         else "Ranked by survival correlation across all 43 RGC types,\ntranscription factors only")
fig.suptitle(TITLE if FS > 1.15 else TITLE.replace("\n", " "),
             fontsize=fs(12), fontweight="bold", y=0.995)
XLAB = ("Combined primary score\n(ranked among transcription factors)" if SCORE ==
        "combined_tf_score" else
        f"Correlation with survival across all 43 types\n({A.axis}, sign flipped)")
ax.set_xlabel(XLAB if FS > 1.15 else XLAB.replace("\n", " "), fontsize=fs(8.5),
              fontweight="bold")
ax.tick_params(axis="both", labelsize=fs(8))
ax.spines[["top", "right"]].set_visible(False)
ax.set_ylim(-0.6, len(plot_df) - 0.15)
ax.text(0.76, 1.02, "Susceptibility-associated", transform=ax.transAxes, ha="center",
        va="bottom", fontsize=fs(7.2), fontweight="bold", color=VUL)
ax.text(0.24, 1.02, "Resilience-associated", transform=ax.transAxes, ha="center",
        va="bottom", fontsize=fs(7.2), fontweight="bold", color=RES)
fig.subplots_adjust(left=min(0.20 + 0.06 * (FS - 1), 0.34), right=0.98,
                    top=0.78 - 0.04 * (FS - 1), bottom=min(0.18 + 0.10 * (FS - 1), 0.34))
plot_df.round(5).to_csv(OUT / "panel_C_TF_scores.csv", index=False)
save(fig, "panel_C_TF")

# ---------------------------------------------------------------- 5. panel D
if not H5.exists():
    print(f"[!] {H5.name} not found, panel D skipped")
else:
    a = ad.read_h5ad(H5)
    gene_order = list(vul.gene) + list(res.gene)
    present = [g for g in gene_order if g in a.var_names]
    X = a[:, present].X
    X = X.toarray() if sparse.issparse(X) else np.asarray(X)
    cl = a.obs["cell_cluster"].astype(str).to_numpy()
    order = [c for c in CLUSTERS if c in set(cl)]
    rows = []
    for c in order:
        m = cl == c
        for j, g in enumerate(present):
            v = X[m, j]
            rows.append({"cluster_label": c, "gene": g, "mean_expression": float(v.mean()),
                         # The matrix is scaled, so a count of positive cells is not a detection
                         # rate. This is the share of cells of the type above the gene's own
                         # average across all cells, which is what the dot size encodes.
                         "pct_above_gene_average": float(100 * (v > X[:, j].mean()).mean())})
    dd = pd.DataFrame(rows)
    dd["scaled_mean"] = dd.groupby("gene")["mean_expression"].transform(
        lambda s: (s - s.mean()) / (s.std(ddof=0) + 1e-9)).clip(-1.5, 1.5)

    # The axis is read as one scale. The far left is the most susceptibility associated factor and
    # the far right the most resilience associated one, so the score decreases monotonically from
    # left to right and the two blocks meet at the middle, where a divider is drawn.
    score_of = dict(zip(tf.gene, tf[SCORE]))
    vul_present = sorted([g for g in vul.gene if g in present], key=lambda g: -score_of[g])
    res_present = sorted([g for g in res.gene if g in present], key=lambda g: -score_of[g])
    present = vul_present + res_present
    split_at = len(vul_present) - 0.5
    dd["x"] = dd.gene.map({g: i for i, g in enumerate(present)})
    dd["y"] = dd.cluster_label.map({c: i for i, c in enumerate(order)})
    fig, ax = plt.subplots(figsize=(0.52 * len(present) + 1.4 + 1.4 * (FS - 1),
                                    3.6 + 0.9 * (FS - 1)), dpi=300)
    DOT = 1.0 + 0.6 * (FS - 1)      # dots grow a little so they are not dwarfed by the type
    sc = ax.scatter(dd.x, dd.y, s=(14 + 155 * dd.pct_above_gene_average / 100) * DOT, c=dd.scaled_mean,
                    cmap="RdBu_r", vmin=-1.5, vmax=1.5, edgecolor="#555555", linewidth=0.4)
    ax.set_title("Top-ranked transcription factors across RGC types", fontsize=fs(11),
                 pad=30 * FS)
    ax.text(0.24, 1.10, "Susceptibility-associated", transform=ax.transAxes, ha="center",
            color=VUL, fontsize=fs(8))
    ax.text(0.76, 1.10, "Resilience-associated", transform=ax.transAxes, ha="center",
            color=RES, fontsize=fs(8))
    ax.axvline(split_at, color="#9E9E9E", lw=0.9, ls="--", zorder=0)
    ax.annotate("", xy=(len(present) - 0.75, -0.55 - 0.25 * FS),
                xytext=(-0.45, -0.55 - 0.25 * FS),
                arrowprops=dict(arrowstyle="-|>", color="#9E9E9E", lw=0.9))
    ax.text(-0.45, -0.72 - 0.25 * FS, "more susceptible", fontsize=fs(7), color=VUL,
            ha="left", va="bottom")
    ax.text(len(present) - 0.75, -0.72 - 0.25 * FS, "more resilient", fontsize=fs(7),
            color=RES, ha="right", va="bottom")
    ax.set_xticks(range(len(present)), present, rotation=45, ha="right", fontsize=fs(8))
    ax.set_yticks(range(len(order)), ["C" + c.split("_")[0] for c in order], fontsize=fs(10))
    ax.set_xlim(-0.6, len(present) - 0.4)
    ax.set_ylim(len(order) - 0.4, -0.75 - 0.55 * FS)
    ax.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(left=min(0.09 + 0.03 * (FS - 1), 0.18),
                        right=0.80 - 0.06 * (FS - 1), top=0.76,
                        bottom=min(0.27 + 0.10 * (FS - 1), 0.42))
    cax = fig.add_axes([0.82 - 0.06 * (FS - 1), min(0.27 + 0.10 * (FS - 1), 0.42),
                        0.022, 0.49])
    cbar = fig.colorbar(sc, cax=cax)
    cbar.set_label("Scaled mean expression", fontsize=fs(8))
    cbar.ax.tick_params(labelsize=fs(7))
    for pct in (25, 50, 75):
        ax.scatter([], [], s=(14 + 155 * pct / 100) * DOT, c="white", edgecolor="#555555",
                   linewidth=0.4,
                   label=f"{pct}%")
    ax.legend(title="% above gene average", frameon=False, loc="upper left",
              bbox_to_anchor=(1.03, 0.0), fontsize=fs(6), title_fontsize=fs(6),
              labelspacing=0.6 * FS)
    dd.round(4).to_csv(OUT / "panel_D_TF_values.csv", index=False)
    save(fig, "panel_D_TF")

print(f"\n[6] done. {OUT}")
