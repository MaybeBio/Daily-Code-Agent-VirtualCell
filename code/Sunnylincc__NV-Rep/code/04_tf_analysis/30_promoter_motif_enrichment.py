"""Step 30. Promoter motif enrichment at baseline. Is vulnerability already written in the
sequence that the types' genes are controlled by?

Why this is a different kind of evidence
  Every analysis in this project so far reads the same RNA matrix. Motif enrichment reads DNA.
  The question it answers is whether the genes that are higher in the vulnerable types before any
  injury share binding sites for particular transcription factors. If they do, those factors are
  candidates for setting the vulnerable state in advance, and the evidence does not come from
  their own expression, which is what makes it worth having.

  This also answers the obvious objection to the Pax6 result. If Pax6 only marks cell identity,
  nothing follows about regulation. If the genes that separate vulnerable from resilient types are
  enriched for Pax6 motifs in their promoters, that is a regulatory statement.

Where the motifs come from
  CellOracle ships a mouse promoter base GRN, a matrix saying which transcription factor motif is
  present in the promoter of each gene, built by scanning mm10 promoters with gimmemotifs. It is
  the same matrix step 9 used as its base network, so nothing new is downloaded and no genome
  file is needed. With --base-grn a saved copy or a different matrix can be used instead.

How the gene sets are defined
  For every gene, the uninjured level is correlated with 2-week survival across the 43 types. The
  genes most negatively correlated are higher in the types that die, the most positively
  correlated are higher in the types that survive. Each set is tested against the background of
  all genes that are expressed in RGCs and present in the motif matrix, with a hypergeometric
  test and Benjamini-Hochberg correction.

  The background matters. Testing against every gene in the genome would call every motif enriched
  simply because the foreground is made of expressed neuronal genes.

Outputs (results/30_motif_enrichment/)
    motif_enrichment_vulnerable.csv   factors enriched in the promoters of vulnerable-high genes
    motif_enrichment_resilient.csv    the same for resilient-high genes
    gene_sets.csv                     the foreground genes, so the test can be checked
    m1_bubble                         the bubble plot, both directions side by side

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 30_promoter_motif_enrichment.py
    python 30_promoter_motif_enrichment.py --n-genes 800 --fdr 0.10

CellOracle must be importable. On Windows that normally means running this inside WSL, as step 9
did, or passing --base-grn with a copy of the matrix saved from there.
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--base-grn", default="", help="a saved promoter base GRN; otherwise CellOracle "
                                               "is asked for it and the copy is cached")
ap.add_argument("--n-genes", type=int, default=500, help="genes per direction in the foreground")
ap.add_argument("--fdr", type=float, default=0.05)
ap.add_argument("--min-pct", type=float, default=0.05, help="a gene must be this widely detected")
ap.add_argument("--top", type=int, default=15, help="factors drawn per direction")
A = ap.parse_args()

ROOT = Path(A.root)
PROC = ROOT / "data" / "processed"
CACHE = ROOT / "data" / "celloracle_mouse_promoter_base_GRN.csv.gz"
OUT = ROOT / "results" / "30_motif_enrichment"
OUT.mkdir(parents=True, exist_ok=True)
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"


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


# ---------------------------------------------------------------- 1. the motif matrix
print("[1] promoter motif matrix")
src = Path(A.base_grn) if A.base_grn else (CACHE if CACHE.exists() else None)
if src is not None and src.exists():
    base = pd.read_csv(src)
    print(f"    read {src.name}")
else:
    try:
        import celloracle as co
    except ImportError:
        raise SystemExit("CellOracle is not importable here. Run this inside the environment that "
                         "step 9 used, or pass --base-grn with a saved copy of the matrix.")
    base = co.data.load_mouse_promoter_base_GRN()
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    base.to_csv(CACHE, index=False)
    print(f"    fetched from CellOracle and cached as {CACHE.name}")

gene_col = "gene_short_name" if "gene_short_name" in base.columns else base.columns[1]
drop = {c for c in base.columns if c.lower() in ("peak_id", "gene_short_name", "index")}
tf_cols = [c for c in base.columns if c not in drop]
base = base.groupby(gene_col)[tf_cols].max()          # a gene may have several promoters
base = base.loc[:, base.sum(0) > 0]
print(f"    {base.shape[0]:,} genes, {base.shape[1]:,} transcription factor motifs")

# ---------------------------------------------------------------- 2. the gene sets
print("[2] ranking genes by their uninjured level against survival")
mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
pct_df = pd.read_csv(PROC / "pseudobulk_pct.csv.gz", index_col=0, header=[0, 1])
pct_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in pct_df.columns])
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
y = np.log2(surv.clip(lower=0.02))
use = [t for t in y.index if (t, "control") in mean_df.columns]
ctrl = mean_df.loc[:, [(t, "control") for t in use]]
ctrl.columns = use
yv = y.reindex(use).to_numpy()

expressed = pct_df.max(axis=1) >= A.min_pct
ctrl = ctrl[expressed.reindex(ctrl.index).fillna(False)]
R = ctrl.rank(axis=1).to_numpy()
ry = pd.Series(yv).rank().to_numpy()
R = R - R.mean(1, keepdims=True)
ry = ry - ry.mean()
den = np.sqrt((R ** 2).sum(1) * (ry ** 2).sum())
with np.errstate(divide="ignore", invalid="ignore"):
    rho = pd.Series((R @ ry) / np.where(den > 0, den, np.nan), index=ctrl.index).dropna()

universe = [g for g in rho.index if g in base.index]
rho_u = rho.reindex(universe)
print(f"    {len(rho_u):,} expressed genes also present in the motif matrix, which is the "
      f"background")
sets = {"vulnerable_high": list(rho_u.nsmallest(A.n_genes).index),
        "resilient_high": list(rho_u.nlargest(A.n_genes).index)}
pd.DataFrame([{"direction": k, "gene": g, "rho_baseline_vs_survival": float(rho_u[g])}
              for k, v in sets.items() for g in v]).round(4).to_csv(OUT / "gene_sets.csv",
                                                                   index=False)

# ---------------------------------------------------------------- 3. enrichment
B = base.loc[universe]
N = len(universe)
hits_all = B.sum(0)
results = {}
for name, genes in sets.items():
    k_hits = B.loc[genes].sum(0)
    n = len(genes)
    rows = []
    for tf in B.columns:
        K = int(hits_all[tf])
        k = int(k_hits[tf])
        if K == 0:
            continue
        # The chance of seeing k or more of this motif in a set of n genes drawn from N.
        p = float(hypergeom.sf(k - 1, N, K, n))
        exp = n * K / N
        rows.append({"TF": tf, "n_foreground_with_motif": k, "n_expected": exp,
                     "fold_enrichment": (k / exp) if exp > 0 else np.nan,
                     "n_background_with_motif": K, "p": p})
    d = pd.DataFrame(rows)
    d["fdr"] = multipletests(d["p"], method="fdr_bh")[1]
    d = d.sort_values("p")
    d.round(5).to_csv(OUT / f"motif_enrichment_{name.split('_')[0]}.csv", index=False)
    results[name] = d
    sig = d[d.fdr < A.fdr]
    print(f"    {name}: {len(sig)} motifs enriched at FDR < {A.fdr}")
    if len(sig):
        print("      " + ", ".join(f"{r.TF} ({r.fold_enrichment:.2f}x, FDR {r.fdr:.1e})"
                                   for r in sig.head(8).itertuples()))

# ---------------------------------------------------------------- 4. the bubble plot
fig, axes = plt.subplots(1, 2, figsize=(11.2, 0.30 * A.top + 2.0), sharex=False)
fig.subplots_adjust(wspace=0.55)
for ax, (name, col, title) in zip(axes, [
        ("vulnerable_high", RED, "Genes higher in the types that die"),
        ("resilient_high", BLUE, "Genes higher in the types that survive")]):
    d = results[name].head(A.top).iloc[::-1]
    size = 30 + 170 * (d.n_foreground_with_motif / max(d.n_foreground_with_motif.max(), 1))
    nl = -np.log10(d.fdr.clip(lower=1e-300))
    sc = ax.scatter(d.fold_enrichment, range(len(d)), s=size, c=nl, cmap="viridis_r",
                    edgecolor=INK, lw=0.5, zorder=3)
    ax.axvline(1, color=GREY, lw=0.8, ls="--")
    ax.set_yticks(range(len(d)), d.TF, fontsize=8, style="italic")
    ax.set_xlabel("fold enrichment over background", fontsize=8.5)
    ax.set_title(title, fontsize=10, color=col)
    ax.tick_params(axis="x", labelsize=8)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    cb = fig.colorbar(sc, ax=ax, fraction=0.030, pad=0.04)
    cb.set_label("-log10 FDR", fontsize=7.5)
    cb.ax.tick_params(labelsize=7)
fig.suptitle(f"Promoter motif enrichment at baseline, {A.n_genes} genes per direction",
             fontsize=11.5, y=1.0)
fig.text(0.01, -0.03, "dot size: number of foreground genes carrying the motif", fontsize=7.5,
         color=GREY)
fig.tight_layout(w_pad=4.0)
save(fig, "m1_bubble")

print(f"\n[5] done. {OUT}")
print("    a motif enriched here is a regulatory statement about the vulnerable state before")
print("    injury, and it does not depend on the factor's own expression.")
