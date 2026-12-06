"""
Deck figures for the FINAL v6.5 list -> out/v6.5/figures/*.png (generated from make_figures.py) (300 dpi, white background, 16:9-friendly).
Nothing here changes the ranking. Run after `rank` and `validate_v6.py`.

Colour use (validated with the dataviz palette checker): categorical slots in fixed order
blue / orange / aqua; one-hue blue ramp for magnitude; blue-grey-red for signed values.
Identity is never carried by colour alone: every series is also directly labelled.
"""
import sys
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch

import target_pipeline_v6_5  # noqa: F401  (points the pipeline at out/v6.5)
import target_pipeline_v6 as p
import target_pipeline_v6_4 as v4

p.W = v4.W

OUT = p.OUT
FIG = OUT / "figures"
FIG.mkdir(exist_ok=True)
INK, INK2, GRID, SURF = "#191919", "#666666", "#e6e6e6", "#ffffff"
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"
GREY = "#b8b8b8"
SEQ = LinearSegmentedColormap.from_list("seq", ["#f4f8fe", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
DIV = LinearSegmentedColormap.from_list("div", ["#1b64be", "#84b9f3", "#efefef", "#f29a9a", "#dc3c3d"])
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GREY,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 13, "axes.titleweight": "bold", "axes.titlelocation": "left", "figure.facecolor": SURF,
    "axes.facecolor": SURF, "savefig.facecolor": SURF, "axes.grid": False, "legend.frameon": False,
})
SHORT = {"Fibroblasts": "Fibroblasts", "Macrophages CD163-lo": "Mac CD163-lo", "Macrophages CD163-hi": "Mac CD163-hi",
         "Macrophages ITGA4+": "Mac ITGA4+", "Macrophages CCL3/4+ CXCL9/10+": "Mac CCL3/4+\nCXCL9/10+",
         "Monocytes S100A8/9+": "Mono S100A8/9+", "Monocytes SOD2+": "Mono SOD2+", p.POOLED: "Myeloid (pooled)"}
LINEAGE = lambda l: "Fibroblasts" if l == "Fibroblasts" else ("Monocytes" if l.startswith("Mono") else "Macrophages")
LCOL = {"Macrophages": BLUE, "Fibroblasts": ORANGE, "Monocytes": AQUA}


def save(fig, name, sub=None):
    if sub:
        fig.canvas.draw()
        bb = fig.get_tightbbox(fig.canvas.get_renderer())  # inches; place the caption under everything drawn
        fig.text(max(bb.x0 / fig.get_figwidth(), 0.0), bb.y0 / fig.get_figheight() - 0.03, sub, fontsize=8.5, color=INK2, ha="left", va="top")
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("  wrote", name)


def gridy(ax):
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


c = pd.read_csv(OUT / "ranking_details.csv").set_index("gene")
_final = pd.read_csv(OUT / "final_top100.csv")
c["rank"] = _final.set_index("gene")["rank"].reindex(c.index)
top = c.loc[_final["gene"]]
main = pd.read_csv(OUT / "de_main_by_label.csv")
which = set(sys.argv[1:])
want = lambda n: not which or n in which

# ------------------------------------------------------------------------------------ 1 pipeline schematic
if want("pipeline"):
    fig, ax = plt.subplots(figsize=(16.5, 4.9))
    fig.subplots_adjust(left=0.01, right=0.99)
    ax.axis("off")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 34)
    gs = pd.read_csv(OUT / "gene_scores.csv")
    boxes = [
        (1, "1  Focus cells", "Fibroblasts,\nmacrophages, monocytes\n69,005 cells\n343 donors", GREY),
        (17.5, "2  Disease signal", f"Pseudobulk DE per donor\n+ pooled myeloid\ncontrast\n{int(gs.eligible.sum()):,} genes up", BLUE),
        (34, "3  Upstream drivers", "Cytokine-response\nfootprints + ligand-\nreceptor inference:\nligand, receptor, kinase", BLUE),
        (50.5, "4  Causal evidence", "Fine-mapped GWAS\n(IBD, CD, UC),\nrare variants,\nmouse knockouts", ORANGE),
        (67, "5  Foundation models", "Knockouts in Geneformer\n+ TranscriptFormer;\nGeneformer gene-\nembedding proximity", AQUA),
        (83.5, "6  Rank", "51 genetic anchors +\n49 disease-state genes;\nweighted evidence\norders all 100", INK),
    ]
    for x, title, body, col in boxes:
        ax.add_patch(FancyBboxPatch((x, 9), 15, 18, boxstyle="round,pad=0.3,rounding_size=1.2", fc=SURF, ec=col, lw=2))
        ax.text(x + 7.5, 24.4, title, ha="center", va="center", fontsize=10.5, fontweight="bold", color=INK)
        ax.text(x + 7.5, 15.6, body, ha="center", va="center", fontsize=9.2, color=INK2, linespacing=1.4)
    for x in [16.3, 32.8, 49.3, 65.8, 82.3]:
        ax.annotate("", xy=(x + 1.0, 18), xytext=(x - 0.1, 18), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=1.4))
    ax.text(1, 31.5, "From single-cell atlas to ranked targets", fontsize=15, fontweight="bold")
    ax.text(1, 4.2, "Filters applied throughout: junk-gene categories removed; target must be detected in >= 5% of a focus cell type "
                    "(or be a ligand those cells sense);\ndisease-state genes must be tractable. No list of known IBD drug targets is used as an input.",
            fontsize=9.3, color=INK2, va="center", linespacing=1.4)
    save(fig, "01_pipeline")

# ------------------------------------------------------------------------------------ 2 UMAP
ref = OUT / "ref" / "gf-12L-104M-i4096.npy"
if want("umap") and ref.exists():
    import scanpy as sc

    cache = OUT / "ref" / "umap_gf.csv"
    obs = ad.read_h5ad(OUT / "base.h5ad", backed="r").obs[["label", "condition"]].astype(str)
    if cache.exists():
        U = pd.read_csv(cache, index_col=0)
    else:
        E = np.load(ref)
        E = E / np.linalg.norm(E, axis=1, keepdims=True)
        a = ad.AnnData(E.astype(np.float32))
        sc.pp.pca(a, n_comps=40)
        sc.pp.neighbors(a, n_neighbors=20, transformer="sklearn")
        sc.tl.umap(a, min_dist=0.35, random_state=0)
        U = pd.DataFrame(a.obsm["X_umap"], index=obs.index, columns=["u1", "u2"])
        U.to_csv(cache)
    U = U.join(obs)
    U["lineage"] = U["label"].map(LINEAGE)
    rs = np.random.default_rng(0).permutation(len(U))
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.2))
    ax = axes[0]
    ax.scatter(U.u1.values[rs], U.u2.values[rs], c=U.lineage.map(LCOL).values[rs], s=1.2, lw=0, alpha=0.55, rasterized=True)
    pos = {lab: [gdf.u1.median(), gdf.u2.median()] for lab, gdf in U.groupby("label")}
    span = U.u2.max() - U.u2.min()
    for _ in range(60):  # push apart labels that would overlap
        for a_ in pos:
            for b_ in pos:
                if a_ < b_ and abs(pos[a_][0] - pos[b_][0]) < 0.22 * (U.u1.max() - U.u1.min()) and abs(pos[a_][1] - pos[b_][1]) < 0.075 * span:
                    d_ = 0.01 * span * (1 if pos[a_][1] >= pos[b_][1] else -1)
                    pos[a_][1] += d_; pos[b_][1] -= d_
    for lab, (x_, y_) in pos.items():
        ax.text(x_, y_, SHORT[lab].replace("\n", " "), fontsize=9, fontweight="bold", ha="center", va="center",
                bbox=dict(fc="white", ec="none", alpha=0.8, pad=1.2))
    ax.set_title("Focus cells in Geneformer embedding space")
    for i, (k, v) in enumerate(LCOL.items()):
        ax.text(0.02 + 0.3 * i, -0.03, f"● {k}", transform=ax.transAxes, color=INK, fontsize=10, va="top")
        ax.text(0.02 + 0.3 * i, -0.03, "●", transform=ax.transAxes, color=v, fontsize=10, va="top")
    ax = axes[1]
    cc = np.where(U.condition.values == "CD_inflamed", ORANGE, BLUE)
    ax.scatter(U.u1.values[rs], U.u2.values[rs], c=cc[rs], s=1.2, lw=0, alpha=0.5, rasterized=True)
    ax.set_title("Same cells by condition")
    for i, (k, v) in enumerate([("Healthy", BLUE), ("Crohn's, inflamed", ORANGE)]):
        n = int((U.condition == ("Healthy" if i == 0 else "CD_inflamed")).sum())
        ax.text(0.02 + 0.42 * i, -0.03, f"● {k} ({n:,} cells)", transform=ax.transAxes, color=INK, fontsize=10, va="top")
        ax.text(0.02 + 0.42 * i, -0.03, "●", transform=ax.transAxes, color=v, fontsize=10, va="top")
    for ax in axes:
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
    save(fig, "02_umap_geneformer", "55,491 healthy and inflamed cells embedded with Geneformer (gf-12L-104M); UMAP of the 768-dimensional cell embeddings.")

# ------------------------------------------------------------------------------------ 3 state expansion
if want("states"):
    o = ad.read_h5ad(OUT / "focus.h5ad", backed="r").obs[["label", "condition", "individual_id"]].astype(str)
    cnt = o[o.condition != "CD_uninflamed"].groupby(["label", "condition"]).size().unstack().reindex(p.FOCUS)
    don = o[o.condition != "CD_uninflamed"].groupby(["label", "condition"]).individual_id.nunique().unstack().reindex(p.FOCUS)
    per = (cnt / don)
    fig, ax = plt.subplots(figsize=(11.5, 5))
    x = np.arange(len(per))
    ax.bar(x - 0.2, per["Healthy"], 0.36, color=BLUE)
    ax.bar(x + 0.2, per["CD_inflamed"], 0.36, color=ORANGE)
    for i in range(len(per)):
        ax.text(x[i] - 0.2, per["Healthy"].iloc[i] + 2, f"{per['Healthy'].iloc[i]:.0f}", ha="center", fontsize=9, color=INK2)
        ax.text(x[i] + 0.2, per["CD_inflamed"].iloc[i] + 2, f"{per['CD_inflamed'].iloc[i]:.0f}", ha="center", fontsize=9, color=INK2)
    ax.set_xticks(x)
    ax.set_xticklabels([SHORT[l] for l in per.index], fontsize=9.5)
    ax.set_ylabel("cells per donor (mean)")
    gridy(ax)
    ax.set_title("Inflammatory monocyte and macrophage states barely exist in healthy tissue")
    ax.text(0.99, 0.95, "■ Healthy", transform=ax.transAxes, ha="right", fontsize=10, color=INK)
    ax.text(0.99, 0.95, "■" + " " * 13, transform=ax.transAxes, ha="right", fontsize=10, color=BLUE)
    ax.text(0.99, 0.89, "■ Crohn's, inflamed", transform=ax.transAxes, ha="right", fontsize=10, color=INK)
    ax.text(0.99, 0.89, "■" + " " * 30, transform=ax.transAxes, ha="right", fontsize=10, color=ORANGE)
    save(fig, "03_state_expansion", "Their defining genes change by state expansion, not within a state - which is why a pooled myeloid contrast per donor was added.")

# ------------------------------------------------------------------------------------ 4 volcano
if want("volcano"):
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.6), sharey=False)
    for ax, lab in zip(axes, [p.POOLED, "Fibroblasts"]):
        d = main[main.label == lab].copy()
        d["y"] = -np.log10(d.padj.clip(lower=1e-60))
        sig = d.sig_up
        ax.scatter(d.log2FoldChange[~sig], d.y[~sig], s=3, c=GREY, lw=0, alpha=0.5, rasterized=True)
        ax.scatter(d.log2FoldChange[sig], d.y[sig], s=4, c="#84b9f3", lw=0, alpha=0.7, rasterized=True)
        intop = d[d.gene.isin(top.index) & sig].sort_values("y", ascending=False)
        ax.scatter(intop.log2FoldChange, intop.y, s=16, c=BLUE, lw=0.6, ec="white")
        placed, yr = [], d.y.max()
        for _, r in intop.sort_values("score", ascending=False).iterrows():  # label greedily, skipping crowded spots
            if len(placed) >= 12:
                break
            if all(abs(r.log2FoldChange - a) > 1.3 or abs(r.y - b_) > 0.045 * yr for a, b_ in placed):
                placed.append((r.log2FoldChange, r.y))
                ax.annotate(r.gene, (r.log2FoldChange, r.y), xytext=(5, 3), textcoords="offset points", fontsize=8.5, color=INK)
        ax.axvline(0, color=GREY, lw=0.8)
        ax.set_xlim(-6, 8)
        ax.set_xlabel("log2 fold change, inflamed vs healthy")
        ax.set_ylabel("-log10 adjusted p")
        ax.set_title(f"{SHORT[lab]}: {int(sig.sum()):,} genes up")
        gridy(ax)
    save(fig, "04_volcano", "Pseudobulk per donor (pydeseq2, sex + cohort). Dark blue = genes in the final top 100; light blue = other significant genes.")

# ------------------------------------------------------------------------------------ 5 cytokine activity
if want("cytokines"):
    S = pd.read_csv(OUT / "cytokine_activity_score.csv", index_col=0)
    keep = S.max().sort_values(ascending=False).head(18).index
    order = [l for l in p.FOCUS + [p.POOLED] if l in S.index]
    H = S.loc[order, keep]
    fig, ax = plt.subplots(figsize=(13, 4.6))
    im = ax.imshow(H.values, cmap=SEQ, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(keep))); ax.set_xticklabels(keep, rotation=40, ha="right")
    ax.set_yticks(range(len(order))); ax.set_yticklabels([SHORT[l].replace("\n", " ") for l in order])
    for i in range(H.shape[0]):
        for j in range(H.shape[1]):
            v = H.values[i, j]
            if v >= 0.5:
                ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=8, color="white" if v > 0.6 else INK)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks(np.arange(-0.5, len(keep)), minor=True); ax.set_yticks(np.arange(-0.5, len(order)), minor=True)
    ax.grid(which="minor", color="white", lw=2); ax.tick_params(which="minor", length=0)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02); cb.set_label("response-signature score", color=INK2); cb.outline.set_visible(False)
    ax.set_title("Which signals are these cells responding to? (cytokine-response footprints)")
    save(fig, "05_cytokine_activity", "CytoSig signatures scored on each cell type's inflamed-vs-healthy profile. An active response nominates the ligand, its receptor on that cell type and the kinase downstream.")

# ------------------------------------------------------------------------------------ 6 interactions
if want("cci"):
    lr = pd.read_csv(OUT / "cci_interactions.csv").head(400)
    lr["pair"] = lr.ligand_complex.str.replace("_", "+") + " → " + lr.receptor_complex.str.replace("_", "+")
    lr["dir"] = np.where(lr.source == "Fibroblasts", "fibroblast → myeloid", "myeloid → fibroblast")
    d = lr.sort_values("interaction_stat", ascending=False).drop_duplicates("pair").head(16).iloc[::-1]
    fig, ax = plt.subplots(figsize=(10.5, 6))
    col = np.where(d["dir"] == "myeloid → fibroblast", BLUE, ORANGE)
    ax.barh(range(len(d)), d.interaction_stat, color=col, height=0.62)
    ax.set_yticks(range(len(d))); ax.set_yticklabels(d.pair)
    for i, (v, s) in enumerate(zip(d.interaction_stat, d["dir"])):
        ax.text(v + 0.08, i, s, va="center", fontsize=8.5, color=INK2)
    ax.set_xlabel("interaction score (mean disease change of ligand and receptor)")
    ax.xaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_xlim(0, d.interaction_stat.max() * 1.25)
    ax.set_title("Myeloid-fibroblast cross-talk gained in inflamed tissue")
    save(fig, "06_cell_cell_interactions", "LIANA+ consensus ligand-receptor pairs; both partners expressed in >= 10% of sender / receiver cells; at least one arm significantly up.")

# ------------------------------------------------------------------------------------ 7 in-silico perturbation
pairs = OUT / "isp_pairs.csv"
if want("isp") and pairs.exists():
    r = pd.read_csv(pairs, keep_default_na=False, na_values=[""])
    rel = pd.read_csv(OUT / "isp_reliability.csv", index_col=0)
    models = list(rel.index)
    NAME = {"gf-12L-104M-i4096": "Geneformer", "tf_sapiens": "TranscriptFormer"}
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.9), gridspec_kw=dict(width_ratios=[1.15, 1, 0.85]))
    ax = axes[0]
    bins = np.linspace(-8, 14, 56)
    m0 = models[0]
    d = r[r.model == m0]
    ax.hist(d[d.kind == "background"].z.clip(-8, 14), bins=bins, density=True, color=GREY, alpha=0.9)
    ax.hist(d[d.kind == "cand"].z.clip(-8, 14), bins=bins, density=True, histtype="step", color=BLUE, lw=2)
    ax.axvline(1.645, color=INK2, lw=0.8, ls=(0, (3, 3)))
    fc, fb = (d[d.kind == "cand"].z > 1.645).mean(), (d[d.kind == "background"].z > 1.645).mean()
    ax.text(0.97, 0.93, f"candidate genes\n{fc:.0%} move cells toward healthy", transform=ax.transAxes, ha="right", va="top", fontsize=9.5, color=BLUE, fontweight="bold")
    ax.text(0.97, 0.72, f"random genes\n{fb:.0%}", transform=ax.transAxes, ha="right", va="top", fontsize=9.5, color=INK2)
    ax.set_xlabel("knockout shift toward healthy (z vs random-gene knockouts)")
    ax.set_ylabel("density"); ax.set_yticks([])
    ax.set_title(f"Knockouts vs random genes ({NAME.get(m0, m0)})")
    ax = axes[1]
    cnd = d[d.kind == "cand"]
    ax.scatter(cnd.zA.clip(-10, 20), cnd.zB.clip(-10, 20), s=5, c=BLUE, alpha=0.35, lw=0, rasterized=True)
    ax.plot([-10, 20], [-10, 20], color=GREY, lw=0.8)
    ax.set_xlabel("z, first half of the cells"); ax.set_ylabel("z, second half of the cells")
    ax.set_title(f"Reproducible: split-half r = {rel.loc[m0, 'split_half']:.2f}")
    ax = axes[2]
    old = {"Geneformer": 0.24, "TranscriptFormer": 0.48}
    labs = [NAME.get(m, m) for m in models]
    x = np.arange(len(labs))
    ax.bar(x - 0.19, [old.get(l, np.nan) for l in labs], 0.34, color=GREY)
    ax.bar(x + 0.19, rel.split_half.values, 0.34, color=BLUE)
    for i, l in enumerate(labs):
        if l in old:
            ax.text(i - 0.19, old[l] + 0.02, f"{old[l]:.2f}", ha="center", fontsize=9, color=INK2)
        ax.text(i + 0.19, rel.split_half.values[i] + 0.02, f"{rel.split_half.values[i]:.2f}", ha="center", fontsize=9, color=INK)
    ax.set_xticks(x); ax.set_xticklabels(labs)
    ax.set_ylim(0, 1.08); ax.set_ylabel("split-half reliability"); gridy(ax)
    ax.set_title("Before vs after redesign")
    ax.text(0.02, 0.95, "■ 60 cells per knockout", transform=ax.transAxes, fontsize=8.8, color=INK2)
    ax.text(0.02, 0.88, "■ up to 300 expressing cells", transform=ax.transAxes, fontsize=8.8, color=BLUE)
    save(fig, "07_in_silico_perturbation", "Each gene deleted in up to 300 inflamed cells that express it; cells re-embedded; movement measured along the inflamed-to-healthy axis and compared with deletions of random genes of matched expression.")

# ------------------------------------------------------------------------------------ 8 evidence matrix
if want("evidence"):
    comps = [("genetics", "Human\ngenetics"), ("reg_score", "Upstream\ndriver"), ("drug", "Drugg-\nability"),
             ("fm", "Model\nproximity"), ("pert", "In-silico\nknockout"), ("de_pct", "Differential\nexpression"), ("cci", "Cell-cell\nsignal")]
    n = 40
    t = top.head(n)
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 8.2))
    for ax, sl in zip(axes, [slice(0, n // 2), slice(n // 2, n)]):
        tt = t.iloc[sl]
        H = tt[[k for k, _ in comps]].values
        im = ax.imshow(H, cmap=SEQ, vmin=0, vmax=1, aspect="auto")
        ax.set_xticks(range(len(comps))); ax.set_xticklabels([v for _, v in comps], fontsize=9)
        ax.xaxis.tick_top()
        ax.set_yticks(range(len(tt))); ax.set_yticklabels([f"{int(r)}  {g}" for g, r in zip(tt.index, tt["rank"])], fontsize=10)
        for i in range(H.shape[0]):
            for j in range(H.shape[1]):
                ax.text(j, i, f"{H[i, j]:.2f}", ha="center", va="center", fontsize=7.5, color="white" if H[i, j] > 0.6 else INK2)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_xticks(np.arange(-0.5, len(comps)), minor=True); ax.set_yticks(np.arange(-0.5, len(tt)), minor=True)
        ax.grid(which="minor", color="white", lw=2); ax.tick_params(which="minor", length=0); ax.tick_params(length=0)
    fig.suptitle("Why each target is on the list: evidence for the top 40", x=0.01, ha="left", fontsize=14, fontweight="bold", y=1.0)
    save(fig, "08_evidence_matrix", "Each cell is the 0-1 score of one evidence type. Weights: " + ", ".join(f"{dict(comps)[k].replace(chr(10), ' ').replace('- ', '')} {v:.2f}" for k, v in sorted(p.W.items(), key=lambda kv: -kv[1])))

# ------------------------------------------------------------------------------------ 9 benchmark recovery
bo = OUT / "validation" / "benchmark_overlap.csv"
if want("benchmark") and bo.exists():
    tab = pd.read_csv(bo, index_col=0)
    rows = ["random 100 (expected)", "differential-expression baseline (top 100 by DE score)", "first submission",
            "v6.2.2", "data-only (no genetics, no clinical precedent)", "v6.5 final"]
    rows = [x for x in rows if x in tab.index]
    nice = {"random 100 (expected)": "Random", "differential-expression baseline (top 100 by DE score)": "DE baseline",
            "first submission": "First submission", "v6.2.2": "Earlier v6 list",
            "data-only (no genetics, no clinical precedent)": "No genetics /\nno clinical precedent", "v6.5 final": "Final list"}
    cols = [("clinical ph2+", "have a phase 2+ IBD drug"), ("OT file top100", "are in the Open Targets IBD top 100")]
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), gridspec_kw=dict(width_ratios=[1, 1, 1.15]))
    for ax, (k, title) in zip(axes[:2], cols):
        v = tab.loc[rows, k].values
        colr = [GREY] * (len(rows) - 2) + ["#84b9f3", BLUE]
        ax.barh(range(len(rows)), v, color=colr, height=0.62)
        ax.set_yticks(range(len(rows))); ax.set_yticklabels([nice[x] for x in rows] if ax is axes[0] else [])
        for i, x in enumerate(v):
            ax.text(x + 0.4, i, f"{x:g}", va="center", fontsize=10, color=INK)
        ax.set_xlim(0, max(v) * 1.18); ax.xaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
        ax.set_title(f"Of each list of 100, genes that\n{title}", fontsize=12)
    cur = pd.read_csv(OUT / "validation" / "enrichment_curve.csv")
    ax = axes[2]
    for name, col, lw in [("random", GREY, 1.5), ("DE baseline", INK2, 1.8), ("data-only", "#84b9f3", 2), ("v6 final", BLUE, 2.4)]:
        ax.plot(cur["rank"][:200], cur[name][:200], color=col, lw=lw)
        ax.text(203, cur[name].iloc[199], {"random": "random", "DE baseline": "DE baseline", "data-only": "no genetics", "v6 final": "final list"}[name],
                va="center", fontsize=9.5, color=INK)
    ax.axvline(100, color=GREY, lw=0.8, ls=(0, (3, 3)))
    ax.set_xlim(0, 245); ax.set_xlabel("rank"); ax.set_ylabel("reference genes recovered"); gridy(ax)
    ax.set_title("Recovery by rank", fontsize=12)
    save(fig, "09_benchmark_recovery", "Reference sets are used only to evaluate, never as an input. Random = expectation for 100 genes drawn from the gated candidates.")

# ------------------------------------------------------------------------------------ 10 known vs novel
kn = OUT / "validation" / "top100_known_vs_novel.csv"
if want("portfolio") and kn.exists():
    k = pd.read_csv(kn, index_col=0)
    order = ["IBD drug in phase 3 or approved", "IBD drug in phase 1-2", "established IBD genetics, no IBD drug yet",
             "drugged in another disease (repurposing candidate)", "novel for IBD"]
    short = ["IBD drug, phase 3 / approved", "IBD drug, phase 1-2", "IBD genetics, no IBD drug yet", "Drugged elsewhere: repurposing", "Novel for IBD"]
    cnt = k.ibd_status.value_counts().reindex(order).fillna(0).astype(int)
    fig, ax = plt.subplots(figsize=(13.5, 5.6))
    ramp = ["#0e3d7e", "#1b64be", "#338ced", "#84b9f3", ORANGE]
    ax.barh(range(len(order))[::-1], cnt.values, color=ramp, height=0.6)
    ax.set_yticks(range(len(order))[::-1]); ax.set_yticklabels(short, fontsize=10.5)
    for i, (o_, v) in enumerate(zip(order, cnt.values)):
        y = len(order) - 1 - i
        genes = list(k.index[k.ibd_status == o_])
        txt = ", ".join(genes[:9]) + (f"  +{len(genes) - 9} more" if len(genes) > 9 else "")
        ax.text(v + 0.6, y, f"{v}", va="center", fontsize=11, fontweight="bold")
        ax.text(v + 3.2, y, txt, va="center", fontsize=8.6, color=INK2)
    ax.set_xlim(0, max(cnt.values) + 46); ax.set_xlabel("genes in the top 100")
    ax.xaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_title("A portfolio, not a rediscovery list: validated, de-risked and new targets")
    save(fig, "10_portfolio_known_vs_novel", "Status assigned after ranking from Open Targets clinical and association data; it was not an input to the score.")

# ------------------------------------------------------------------------------------ 11 example target
if want("example"):
    de = pd.read_csv(OUT / "pseudobulk_de_all.csv")
    S = pd.read_csv(OUT / "cytokine_activity_score.csv", index_col=0)
    osm, osmr = c.loc["OSM"], c.loc["OSMR"]
    fig, ax = plt.subplots(figsize=(13.5, 4.8))
    fig.subplots_adjust(left=0.01, right=0.99)
    ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 30)
    ax.text(0, 28, f"Example target: OSMR (rank {int(osmr['rank'])}) - the oncostatin-M axis from macrophages to fibroblasts", fontsize=14, fontweight="bold")
    tiles = [("Ligand rises", f"{2 ** osm.lfc:.0f}x", "OSM in inflamed\nmyeloid cells"),
             ("Receptor rises", f"{2 ** osmr.lfc:.1f}x", "OSMR in fibroblasts,\nreplicated in 2 cohorts"),
             ("Cells respond", f"{S.loc['Fibroblasts', 'OSM']:.2f}", "OSM response score\nin fibroblasts (max 1)"),
             ("Human genetics", f"{osmr.gwas_ibd:.2f}", "fine-mapped IBD\nrisk locus score"),
             ("Druggable", osmr.modality.split("/")[0], f"{osmr.tract_basis.lower()}\nprecedent")]
    if pd.notna(osmr.get("isp_z")):
        tiles.append(("In-silico knockout", f"z = {osmr.isp_z:.1f}", "moves fibroblasts\ntoward healthy"))
    w = 100 / len(tiles)
    for i, (h, big, sub) in enumerate(tiles):
        x = i * w
        ax.add_patch(FancyBboxPatch((x + 0.6, 3), w - 1.6, 20, boxstyle="round,pad=0.2,rounding_size=1", fc="#f4f8fe", ec="none"))
        ax.text(x + w / 2, 20, h, ha="center", fontsize=10.5, color=INK2)
        ax.text(x + w / 2, 13.5, big, ha="center", va="center", fontsize=22 if len(big) < 8 else 15, fontweight="bold", color=INK)
        ax.text(x + w / 2, 6.6, sub, ha="center", va="center", fontsize=9.3, color=INK2, linespacing=1.35)
    save(fig, "11_example_target_OSMR", "Independent corroboration (not an input): high oncostatin M predicts anti-TNF non-response (West et al. 2017).")
# ------------------------------------------------------------------------------------ 12 structure (presentation only)
sd = OUT / "validation" / "structure_druggability.csv"
kn2 = OUT / "validation" / "top100_known_vs_novel.csv"
if want("structure") and sd.exists() and kn2.exists():
    st = pd.read_csv(sd).dropna(subset=["plddt_mean"]).set_index("gene")
    k = pd.read_csv(kn2, index_col=0)
    st = st[st.index.isin(top.index)].join(k[["ibd_status"]]).join(top[["modality", "rank"]])
    fig, ax = plt.subplots(figsize=(11.5, 6.2))
    sm = st["modality"].eq("small molecule")
    ax.scatter(st.plddt_mean[~sm], st.best_pocket_druggability[~sm], s=34, c=GREY, lw=0.8, ec="white")
    ax.scatter(st.plddt_mean[sm], st.best_pocket_druggability[sm], s=44, c=BLUE, lw=0.8, ec="white")
    ax.axhline(0.5, color=INK2, lw=0.8, ls=(0, (3, 3)))
    ax.text(st.plddt_mean.min(), 0.52, "fpocket druggability > 0.5: a ligandable pocket", fontsize=9, color=INK2)
    lab = st[(st.best_pocket_druggability >= 0.8) | sm].sort_values("best_pocket_druggability", ascending=False).head(22)
    for g_, r_ in lab.iterrows():
        ax.annotate(g_, (r_.plddt_mean, r_.best_pocket_druggability), xytext=(4, 3), textcoords="offset points", fontsize=8.5, color=INK)
    ax.set_xlabel("AlphaFold model confidence (mean pLDDT)")
    ax.set_ylabel("best pocket druggability (confident residues only)")
    ax.set_ylim(-0.03, 1.08); gridy(ax)
    n_ok = int((st.best_pocket_druggability >= 0.5).sum())
    ax.set_title(f"Structural check: {n_ok} of {len(st)} top-100 proteins have a confidently modelled ligandable pocket")
    ax.text(0.0, -0.13, "\u25cf small-molecule route in our ranking", transform=ax.transAxes, fontsize=9.5, color=INK, va="top")
    ax.text(0.0, -0.13, "\u25cf", transform=ax.transAxes, fontsize=9.5, color=BLUE, va="top")
    ax.text(0.36, -0.13, "\u25cf antibody / biologic route (a pocket is not required)", transform=ax.transAxes, fontsize=9.5, color=INK, va="top")
    ax.text(0.36, -0.13, "\u25cf", transform=ax.transAxes, fontsize=9.5, color=GREY, va="top")
    save(fig, "12_structure_druggability", "Presentation-only analysis, not an input to the ranking. Public AlphaFold models; pockets from fpocket, kept only where >= 80% of pocket residues have pLDDT >= 70.")
# ------------------------------------------------------------------------------------ 13 choosing the balance
wg = OUT / "validation" / "anchor_tradeoff.csv"
if want("balance") and wg.exists():
    r = pd.read_csv(wg)
    fig, ax = plt.subplots(figsize=(10.5, 5.2))
    ax.plot(r.anchor, r["OT file top100"], color=BLUE, lw=2.4, marker="o", ms=5)
    ax.plot(r.anchor, r["clinical ph2+"], color=ORANGE, lw=2.4, marker="o", ms=5)
    ax.text(r.anchor.iloc[-1] + 0.005, r["OT file top100"].iloc[-1], "in the Open Targets\nIBD top 100", va="center", fontsize=9.5)
    ax.text(r.anchor.iloc[-1] + 0.005, r["clinical ph2+"].iloc[-1], "with a phase 2+\nIBD drug", va="center", fontsize=9.5)
    ax.axvline(0.80, color=INK2, lw=0.9, ls=(0, (3, 3)))
    ax.text(0.803, ax.get_ylim()[1] * 0.97, "chosen: 0.80", fontsize=9.5, color=INK2, va="top")
    ax.set_xlabel("genetic-evidence threshold for admission as a genetic anchor")
    ax.set_ylabel("genes of the top 100")
    ax.set_xlim(r.anchor.min() - 0.01, r.anchor.max() + 0.06); gridy(ax)
    ax.set_title("Choosing the balance: more genetic anchors pull in association-type targets,\nmore disease-state places pull in clinically drugged ones")
    save(fig, "13_choosing_the_balance", "One global threshold was set on this trade-off; the reference sets never enter any gene's score.")
print("figures in", FIG)
