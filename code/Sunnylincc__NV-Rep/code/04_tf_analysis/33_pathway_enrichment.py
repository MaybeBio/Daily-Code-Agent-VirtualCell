"""Step 33. Pathway enrichment on the survival ranking. What kind of biology separates the types
that die from the types that live?

The question this answers, and why it is not the same as the TF work
  Every transcription factor result so far names individual factors. A pathway analysis names the
  processes those factors sit in, which is what a reader needs in order to believe a mechanism. If
  the genes that are high in vulnerable types before injury turn out to be, say, oxidative
  phosphorylation and protein folding, that is a statement about what kind of cell is fragile. If
  they turn out to be nothing coherent, that is worth knowing too, and better found now.

Why GSEA rather than a list of top genes
  Taking the top 500 genes and asking what they are enriched for throws away the ranking and
  depends on where the cutoff is put. GSEA walks down the whole ranking of all expressed genes and
  asks whether the members of a pathway sit higher or lower than chance, so no cutoff is chosen and
  a pathway can score through many small consistent shifts. The over representation version is run
  as well, on the top and bottom genes, because the two answering the same thing is reassurance.

The two rankings, the same two as everywhere else in this project
  baseline    every gene ranked by the correlation of its uninjured level with survival. A negative
              score means the gene is higher in the types that die.
  induction   every gene ranked by the correlation of its early injury response with survival.

Reading the sign, which is the easiest thing to get backwards
  NES below zero means the pathway sits at the vulnerable end of the ranking, so it is higher in
  the types that die. NES above zero means it is higher in the types that survive. The figures say
  this in words so it does not have to be remembered.

Outputs (results/33_pathway_enrichment/)
    gsea_<direction>.csv        every pathway with NES, P and FDR
    ora_<direction>.csv         the over representation check on the top and bottom genes
    leading_edge_<direction>.csv  the genes driving the top pathways, which is what to look at next
    p1_gsea_<direction>         the figure, both ends of the ranking side by side

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 33_pathway_enrichment.py
    python 33_pathway_enrichment.py --libraries GO_Biological_Process_2023 MSigDB_Hallmark_2020
    python 33_pathway_enrichment.py --direction baseline --top 20

Needs internet the first time, to fetch the gene set libraries, which are then cached in
data/gene_sets. If gseapy is missing:  pip install gseapy
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import json
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--libraries", nargs="+",
                default=["GO_Biological_Process_2023", "MSigDB_Hallmark_2020", "Reactome_2022"])
ap.add_argument("--direction", default="both", choices=["both", "baseline", "induction"])
ap.add_argument("--min-pct", type=float, default=0.05, help="a gene must be this widely detected")
ap.add_argument("--exclude-pattern", default="",
                help="a regular expression for gene symbols to leave out of the ranking entirely. "
                     "Use ^(Rps|Rpl|Mrps|Mrpl) to drop the ribosomal protein genes, which track "
                     "cell size and sequencing depth and can carry a translation signal on their "
                     "own")
ap.add_argument("--min-size", type=int, default=15)
ap.add_argument("--max-size", type=int, default=500)
ap.add_argument("--n-ora", type=int, default=500, help="genes per end for the over representation "
                                                       "check")
ap.add_argument("--permutations", type=int, default=1000)
ap.add_argument("--top", type=int, default=12, help="pathways drawn per end")
ap.add_argument("--threads", type=int, default=4)
A = ap.parse_args()

ROOT = Path(A.root)
PROC = ROOT / "data" / "processed"
SETS = ROOT / "data" / "gene_sets"
OUT = ROOT / "results" / "33_pathway_enrichment"
SETS.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)
EARLY = ["12h", "1d", "2d"]
EPS = 0.05
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"


def require_arial():
    have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        for d in (_P.FONT_DIR, Path("/mnt/c/Windows/Fonts")):
            for fn in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
                if (d / fn).exists():
                    font_manager.fontManager.addfont(str(d / fn))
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


def wrap(s, n=46):
    s = re.sub(r"\s*\(GO:\d+\)$", "", str(s)).replace("_", " ")
    if len(s) <= n:
        return s
    cut = s.rfind(" ", 0, n)
    return s[:cut] + "\n" + s[cut + 1:][:n] if cut > 0 else s[:n]


# ---------------------------------------------------------------- 1. the rankings
print("[1] ranking every expressed gene against survival")
mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
pct_df = pd.read_csv(PROC / "pseudobulk_pct.csv.gz", index_col=0, header=[0, 1])
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
y = np.log2(surv.clip(lower=0.02))
have_early = [t for t in EARLY if t in set(mean_df.columns.get_level_values(1))]
use = [t for t in y.index if (t, "control") in mean_df.columns]
yv = y.reindex(use).to_numpy()
ctrl = mean_df.loc[:, [(t, "control") for t in use]].set_axis(use, axis=1)
early = sum(mean_df.loc[:, [(t, p) for t in use]].set_axis(use, axis=1) for p in have_early) \
    / len(have_early)
ind = np.log2((early + EPS) / (ctrl + EPS))

keep = pct_df.max(axis=1) >= A.min_pct
if A.exclude_pattern:
    bad = keep.index.to_series().str.match(A.exclude_pattern, case=True).fillna(False)
    print(f"    {int((keep & bad).sum()):,} genes matching {A.exclude_pattern} are excluded from "
          f"the ranking")
    keep = keep & ~bad
ctrl, ind = ctrl[keep.reindex(ctrl.index).fillna(False)], ind[keep.reindex(ind.index).fillna(False)]
print(f"    {len(use)} types, {ctrl.shape[0]:,} genes detected in at least {A.min_pct:.0%} of cells "
      f"somewhere")


def fast_spearman(M, yy):
    R = pd.DataFrame(M).rank(axis=1).to_numpy()
    ry = pd.Series(yy).rank().to_numpy()
    R = R - R.mean(1, keepdims=True)
    ry = ry - ry.mean()
    den = np.sqrt((R ** 2).sum(1) * (ry ** 2).sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        return (R @ ry) / np.where(den > 0, den, np.nan)


rank = {"baseline": pd.Series(fast_spearman(ctrl.to_numpy(float), yv), index=ctrl.index).dropna(),
        "induction": pd.Series(fast_spearman(np.nan_to_num(ind.to_numpy(float)), yv),
                               index=ind.index).dropna()}

# ---------------------------------------------------------------- 2. the gene sets
print("[2] gene set libraries")
import gseapy as gp

gene_sets = {}
for lib in A.libraries:
    cache = SETS / f"{lib}.mouse.json"
    if cache.exists():
        d = json.loads(cache.read_text())
        print(f"    {lib}: {len(d):,} sets, from cache")
    else:
        try:
            d = gp.get_library(name=lib, organism="Mouse")
        except Exception as e:
            print(f"    [!] {lib} could not be fetched ({type(e).__name__}), skipped")
            continue
        cache.write_text(json.dumps(d))
        print(f"    {lib}: {len(d):,} sets, downloaded and cached")
    gene_sets.update({f"{k}": v for k, v in d.items()})
if not gene_sets:
    raise SystemExit("no gene set library could be loaded. Check the internet connection, or pass "
                     "--libraries with a name that works.")
print(f"    {len(gene_sets):,} sets in total")

# ---------------------------------------------------------------- 3. GSEA and ORA
DIRS = ["baseline", "induction"] if A.direction == "both" else [A.direction]
for d in DIRS:
    print(f"[3] {d}: GSEA on {len(rank[d]):,} ranked genes, {A.permutations:,} permutations")
    rnk = rank[d].sort_values(ascending=False).rename("score").to_frame()
    pre = gp.prerank(rnk=rnk, gene_sets=gene_sets, min_size=A.min_size, max_size=A.max_size,
                     permutation_num=A.permutations, threads=A.threads, seed=0, no_plot=True,
                     outdir=None, verbose=False)
    res = pre.res2d.copy()
    for c in ("NES", "ES", "NOM p-val", "FDR q-val"):
        if c in res.columns:
            res[c] = pd.to_numeric(res[c], errors="coerce")
    res = res.sort_values("NES")
    res.to_csv(OUT / f"gsea_{d}.csv", index=False)

    sig = res[res["FDR q-val"] < 0.25]
    print(f"    {len(sig)} pathways at FDR < 0.25, of {len(res)} tested")
    for side, sub in (("higher in the types that die", sig.head(5)),
                      ("higher in the types that survive", sig.tail(5).iloc[::-1])):
        if len(sub):
            print(f"      {side}")
            for _, r in sub.iterrows():
                print(f"        {str(r['Term'])[:56]:56s} NES {r['NES']:+.2f}, "
                      f"FDR {r['FDR q-val']:.3f}")

    # The leading edge is the part of the pathway that actually sits at the end of the ranking, and
    # it is the list worth looking at by eye.
    le_col = next((c for c in res.columns if "lead" in c.lower()), None)
    if le_col:
        rows = []
        for _, r in pd.concat([res.head(A.top), res.tail(A.top)]).iterrows():
            for g in str(r[le_col]).split(";"):
                if g and g != "nan":
                    rows.append({"Term": r["Term"], "NES": r["NES"], "gene": g,
                                 "rho": float(rank[d].get(g, np.nan))})
        if rows:
            pd.DataFrame(rows).round(4).to_csv(OUT / f"leading_edge_{d}.csv", index=False)

    # Over representation on the two ends, as the cutoff based check.
    ends = {"vulnerable_high": list(rank[d].nsmallest(A.n_ora).index),
            "resilient_high": list(rank[d].nlargest(A.n_ora).index)}
    ora_all = []
    for name, genes in ends.items():
        try:
            e = gp.enrich(gene_list=genes, gene_sets=gene_sets,
                          background=list(rank[d].index), outdir=None, verbose=False)
            t = e.results.copy()
            t.insert(0, "end", name)
            ora_all.append(t)
        except Exception as ex:
            print(f"    [!] over representation failed for {name} ({type(ex).__name__})")
    if ora_all:
        pd.concat(ora_all).to_csv(OUT / f"ora_{d}.csv", index=False)

    # ------------------------------------------------------------ figure
    lo = res.head(A.top).iloc[::-1]
    hi = res.tail(A.top)
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 0.36 * A.top + 2.0))
    for ax, sub, col, title in ((axes[0], lo, RED, "Higher in the types that die"),
                                (axes[1], hi, BLUE, "Higher in the types that survive")):
        sub = sub.copy()
        fdr = pd.to_numeric(sub["FDR q-val"], errors="coerce").fillna(1.0)
        sz = 40 + 150 * (1 - fdr.clip(0, 1))
        ax.scatter(sub["NES"], range(len(sub)), s=sz, color=col, edgecolor=INK, lw=0.6, zorder=3)
        for i, q in enumerate(fdr):
            if q < 0.25:
                ax.text(sub["NES"].iloc[i], i + 0.28, f"FDR {q:.2f}", fontsize=6.5, color=GREY,
                        ha="center")
        ax.axvline(0, color=INK, lw=0.8)
        ax.set_yticks(range(len(sub)), [wrap(t) for t in sub["Term"]], fontsize=7.5)
        ax.set_xlabel("normalised enrichment score", fontsize=8.5)
        ax.set_title(title, fontsize=10.5, color=col)
        ax.tick_params(axis="x", labelsize=8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.suptitle(("Uninjured level" if d == "baseline" else "Injury induction")
                 + f" against survival, pathway enrichment across the {len(use)} RGC types",
                 fontsize=12, y=1.0)
    fig.text(0.01, -0.02, "dot size grows as FDR falls. GSEA walks the whole ranking, so no cutoff "
                          "was chosen.", fontsize=8, color=GREY)
    fig.tight_layout(w_pad=3.0)
    save(fig, f"p1_gsea_{d}")

print(f"\n[4] done. {OUT}")
print("    read the sign carefully. A negative NES means the pathway sits at the vulnerable end,")
print("    so it is higher in the types that die.")
