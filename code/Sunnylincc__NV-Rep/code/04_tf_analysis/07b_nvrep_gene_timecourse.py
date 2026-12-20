"""Step 7b. Expression of NV-Rep genes after optic nerve crush (same layout as panel f).

Figure 1  g_timecourse_fig6_genes        the 10 genes of Fig. 6 panel c
                                         (top 5 susceptibility + top 5 resilience genes)
Figure 2  g_timecourse_network_genes     the NV-Rep genes connected to candidate TFs in
                                         panel e (read from e_network_edges.csv, if present)

For each gene: mean log-normalised expression per RGC type per timepoint, then the mean
+/- s.e.m. across the lowest and the highest third of types ranked by survival (the same
groups as panel f). A type is used at a timepoint only if it has >= 5 cells there.

Usage:
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 07b_nvrep_gene_timecourse.py
Optional: edit GENES_EXTRA below to draw any other genes (third figure).
"""
import _paths as _P  # shared folders, see _paths.py
import re
import warnings
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib import font_manager
from scipy import sparse

warnings.filterwarnings("ignore")

ROOT = _P.ROOT
DATA = ROOT / "data"
PROC = DATA / "processed"
OUT = ROOT / "results" / "07_fig7"
OUT.mkdir(parents=True, exist_ok=True)
FIG6_RANKING = _P.RANKING_CSV
GENES_EXTRA = []          # e.g. ["Spp1", "Opn4"]; drawn as a third figure if not empty
N_TOP = 5                 # genes per direction, as in Fig. 6 panel c
TIMEPOINTS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
TP_LABEL = ["Ctrl", "12 h", "1 d", "2 d", "4 d", "1 wk", "2 wk"]
MIN_CELLS, MIN_CELLS_TP = 20, 5
RED, BLUE = "#C62828", "#1F5FA8"


# ---------------------------------------------------------------- Arial only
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
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"],
                     "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold",
                     "pdf.fonttype": 42, "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)", (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem} (fonts: {', '.join(sorted(f.decode() for f in fonts))})")


# ---------------------------------------------------------------- gene lists
rk = pd.read_csv(FIG6_RANKING)
vul = list(rk[rk.combined_direction == "vulnerability_driving"].nlargest(N_TOP, "combined_primary_score").gene)
res_g = list(rk[rk.combined_direction == "resilience_associated"].nsmallest(N_TOP, "combined_primary_score").gene)
gene_dir = {g: "sus" for g in rk[rk.combined_direction == "vulnerability_driving"].gene}
gene_dir.update({g: "res" for g in rk[rk.combined_direction == "resilience_associated"].gene})
sets = {"g_timecourse_fig6_genes": (vul + res_g, "NV-Rep genes of Fig. 6c")}
edges_f = OUT / "e_network_edges.csv"
if edges_f.exists():
    tg = pd.read_csv(edges_f)["target"].unique().tolist()
    tg = [g for g in vul + res_g if g in tg] + [g for g in tg if g not in vul + res_g]
    tg = sorted(tg, key=lambda g: (gene_dir.get(g, "res") != "sus", g))
    sets["g_timecourse_network_genes"] = (tg[:20], "NV-Rep genes regulated by candidate TFs (panel e)")
if GENES_EXTRA:
    sets["g_timecourse_extra_genes"] = (list(GENES_EXTRA), "Selected genes")
all_genes = sorted({g for gs, _ in sets.values() for g in gs})
print(f"[1] genes: {', '.join(all_genes)}")

# ---------------------------------------------------------------- survival thirds
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= MIN_CELLS].sort_values()
type_order = list(surv.index)
third = len(type_order) // 3
low_t, high_t = type_order[:third], type_order[-third:]
labels = lab.set_index("cell")["type"]

# ---------------------------------------------------------------- expression per type x timepoint
rows = []
for f in sorted((DATA / "h5ad").glob("GSE137398_ONCRGCs_*.h5ad")):
    x = ad.read_h5ad(f)
    tp = str(x.obs["timepoint"].iloc[0])
    x.obs["type"] = labels.reindex(x.obs_names).values
    x = x[x.obs["type"].isin(type_order)].copy()
    if not sparse.issparse(x.X):
        x.X = sparse.csr_matrix(x.X)
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    g = [gg for gg in all_genes if gg in x.var_names]
    E = x[:, g].X
    E = pd.DataFrame(E.toarray() if sparse.issparse(E) else np.asarray(E), columns=g)
    E["type"] = x.obs["type"].astype(str).to_numpy()
    m = E.groupby("type").mean()
    m["n_cells"] = E.groupby("type").size()
    m["timepoint"] = tp
    rows.append(m.reset_index())
    print(f"    {tp:8s} {x.n_obs:6,d} cells")
tt = pd.concat(rows).set_index(["timepoint", "type"])
tt = tt[tt["n_cells"] >= MIN_CELLS_TP]
tt.to_csv(OUT / "g_timecourse_gene_type_means.csv")
missing = [g for g in all_genes if g not in tt.columns]
if missing:
    print(f"    not found in the data (skipped): {', '.join(missing)}")


# ---------------------------------------------------------------- figures
def draw(genes, stem, title):
    genes = [g for g in genes if g in tt.columns]
    if not genes:
        return
    ncol = 5 if len(genes) == 10 else 4
    nrow = int(np.ceil(len(genes) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(2.2 * ncol, 2.3 * nrow + 1.4), sharex=True)
    axs = np.atleast_1d(axs).ravel()
    for ax, gname in zip(axs, genes):
        for grp, col, lbl in [(low_t, RED, "Low-survival types"), (high_t, BLUE, "High-survival types")]:
            mu, se = [], []
            for tp in TIMEPOINTS:
                v = tt.loc[tp][gname].reindex(grp).dropna() if tp in tt.index.get_level_values(0) else pd.Series(dtype=float)
                mu.append(v.mean() if len(v) else np.nan)
                se.append(v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan)
            mu, se = np.array(mu), np.array(se)
            ax.plot(range(len(TIMEPOINTS)), mu, color=col, lw=1.4, marker="o", ms=2.5, label=lbl)
            ax.fill_between(range(len(TIMEPOINTS)), mu - se, mu + se, color=col, alpha=0.18, lw=0)
        ax.set_title(gname, fontsize=8, color=RED if gene_dir.get(gname) == "sus" else BLUE if gene_dir.get(gname) == "res" else "#222222")
        ax.tick_params(labelsize=6)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xticks(range(len(TIMEPOINTS)), TP_LABEL, rotation=90, fontsize=6)
    for ax in axs[len(genes):]:
        ax.axis("off")
    for ax_ in axs[:len(genes)]:                   # time labels on every panel
        ax_.tick_params(axis="x", labelbottom=True)
    H = fig.get_figheight()
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.75 / H, top=1 - 1.25 / H, wspace=0.45, hspace=0.85)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, 1 - 0.62 / H), ncol=2, frameon=False, fontsize=7)
    fig.supylabel("Expression (log-normalised)", fontsize=8, x=0.01)
    fig.suptitle(f"{title}: expression after optic nerve crush\n"
                 f"(lowest vs highest third of {len(type_order)} types by survival)", fontsize=9, y=1 - 0.05 / H)
    save(fig, stem)


for stem, (genes, title) in sets.items():
    draw(genes, stem, title)
print(f"\nFigures in {OUT}")
