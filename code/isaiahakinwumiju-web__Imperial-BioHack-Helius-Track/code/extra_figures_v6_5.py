"""
Presentation-only analyses for the final v6.5 list (nothing here changes the ranking).
Figures go to out/v6.5/figures/ (14_... onward) in the same style as make_figures_v6_5.py.

  python extra_figures_v6_5.py funnel | de_vs_final | modules | ablation | circuit | osmr
"""
import sys
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import target_pipeline_v6_5  # noqa: F401  (points the pipeline at out/v6.5)
import target_pipeline_v6 as p
import target_pipeline_v6_4 as v4

OUT = Path("out/v6.5")
FIG = OUT / "figures"
INK, INK2, GRID, SURF = "#191919", "#666666", "#e6e6e6", "#ffffff"
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"
GREY, LIGHT = "#b8b8b8", "#84b9f3"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GREY,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 13, "axes.titleweight": "bold", "axes.titlelocation": "left", "figure.facecolor": SURF,
    "axes.facecolor": SURF, "savefig.facecolor": SURF, "axes.grid": False, "legend.frameon": False,
})


def save(fig, name, sub=None):
    if sub:
        fig.canvas.draw()
        bb = fig.get_tightbbox(fig.canvas.get_renderer())
        fig.text(max(bb.x0 / fig.get_figwidth(), 0.0), bb.y0 / fig.get_figheight() - 0.03, sub, fontsize=8.5, color=INK2, ha="left", va="top")
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("  wrote", FIG / f"{name}.png")


def final_table():
    top, c = v4.build(anchor=0.80)
    return top, c


# ============================================================================================ 1 funnel
def funnel():
    var = pd.Index(ad.read_h5ad(p.OUT / "focus.h5ad", backed="r").var_names)
    flags, junk = p.v3.junk_flags(var)
    kept = set(pd.read_csv(p.OUT / "kept_genes.csv")["gene"])
    gs = pd.read_csv(p.OUT / "gene_scores.csv").set_index("gene")
    top, c = final_table()
    pool = c[c["expression_ok"] & ((c["drug"] >= p.MIN_DRUG) | (c["genetics"] >= 0.80))]
    ko = set(pd.read_csv(OUT / "isp_gene_scores.csv")["gene"])
    # exclusive junk breakdown: each gene counted under the first category it matches
    cat = flags.loc[junk.values].idxmax(axis=1).value_counts()
    steps = [
        ("Genes measured in the atlas", len(var)),
        ("After removing junk categories", int((~junk).sum())),
        ("Detected in focus cells\n(>= 1% and >= 20 cells of a cell type)", len(kept)),
        ("Enough counts across donors\nfor differential expression", len(gs)),
        ("With disease evidence\n(DE, upstream driver, genetics or signalling)", len(c)),
        ("Pass the expression filter\n(focus-cell RNA, not contamination)", int(c["expression_ok"].sum())),
        ("Eligible: tractable, or top-tier genetics", len(pool)),
        ("Knocked out in both foundation models", len(set(pool.index) & ko)),
        ("Final list", len(top)),
    ]
    print("Selection funnel (v6.5):")
    for s, n in steps:
        print(f"  {n:>7,}  {s.replace(chr(10), ' ')}")
    print("\nJunk removed by category (each gene counted once):")
    for k, n in cat.items():
        print(f"  {n:>6,}  {k}")
    print(f"  {int(junk.sum()):>6,}  total junk")
    print(f"\nLow detection in focus cells removed: {int((~junk).sum()) - len(kept):,}")
    print(f"Final 100 knocked out in both models: {int(top['isp_tested'].sum())} (the other {100 - int(top['isp_tested'].sum())} are ligands the focus cells sense but do not express: "
          f"{', '.join(top.index[~top['isp_tested'].astype(bool)])})")

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(15.5, 6.6), gridspec_kw=dict(width_ratios=[2.3, 1]))
    n = np.array([v for _, v in steps], float)
    y = np.arange(len(steps))[::-1]
    cols = [GREY] * 4 + [BLUE] * 4 + [ORANGE]
    ax.barh(y, np.log10(n), color=cols, height=0.66)
    for yi, (s, v) in zip(y, steps):
        ax.text(np.log10(v) + 0.04, yi, f"{v:,}", va="center", fontsize=11, fontweight="bold")
    ax.set_yticks(y); ax.set_yticklabels([s for s, _ in steps], fontsize=9.6)
    ax.set_xticks(np.log10([100, 1000, 10000])); ax.set_xticklabels(["100", "1,000", "10,000"])
    ax.set_xlim(1.6, np.log10(n.max()) + 0.55)
    ax.xaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_xlabel("genes (log scale)")
    ax.set_title("From 33,538 measured genes to 100 ranked targets")
    top_cat = cat.head(8)[::-1]
    ax2.barh(range(len(top_cat)), top_cat.values, color=GREY, height=0.62)
    for i, v in enumerate(top_cat.values):
        ax2.text(v + top_cat.max() * 0.02, i, f"{v:,}", va="center", fontsize=9.5)
    ax2.set_yticks(range(len(top_cat))); ax2.set_yticklabels(top_cat.index, fontsize=9.6)
    ax2.set_xlim(0, top_cat.max() * 1.25); ax2.xaxis.grid(True, color=GRID, lw=0.8); ax2.set_axisbelow(True)
    ax2.set_title(f"Junk removed: {int(junk.sum()):,} genes", fontsize=12)
    ax2.set_xlabel("genes")
    fig.tight_layout(w_pad=3)
    save(fig, "14_funnel", "Grey: data-quality filters. Blue: evidence and target-quality filters. Orange: final list. "
                           "Junk categories are counted once each (first match).")


# ============================================================================================ 2 DE list vs final
def de_vs_final():
    import target_pipeline_v6_3 as q
    s1 = pd.read_csv(Path.home() / "Desktop" / "BioHack_submission_1.csv")["gene"].tolist()
    fin = pd.read_csv(OUT / "final_top100.csv")["gene"].tolist()
    t = pd.read_csv(p.v3.OT_TSV, sep="\t", na_values=["No data"], low_memory=False).groupby("symbol").max(numeric_only=True)
    ot = t["globalScore"].fillna(0)
    R = q.reference_sets()
    clin = pd.read_csv(p.DATA / "ot_clinical_targets.csv", index_col=0)
    gen = p.load_genetics(pd.Index(sorted(set(s1) | set(fin))))["genetics"]
    both = [g for g in fin if g in set(s1)]
    print(f"Overlap: {len(both)} gene(s): {', '.join(both) or 'none'}")
    print(f"Only in first submission ({len(set(s1) - set(fin))}):", ", ".join(g for g in s1 if g not in set(fin)))
    print(f"Only in final list ({len(set(fin) - set(s1))}):", ", ".join(g for g in fin if g not in set(s1)))
    metrics = [
        ("Any Open Targets IBD association (score > 0)", lambda L: sum(ot.get(g, 0) > 0 for g in L)),
        ("In the Open Targets IBD top 100", lambda L: len(set(L) & R["OT file top100"])),
        ("IBD drug in phase 2 or later", lambda L: len(set(L) & R["clinical ph2+"])),
        ("Approved IBD drug target", lambda L: len(set(L) & set(clin.index[clin.lvl >= 4]))),
    ]
    M = pd.DataFrame({"first submission (DE signature)": [f(s1) for _, f in metrics], "final list (v6.5)": [f(fin) for _, f in metrics]},
                     index=[m for m, _ in metrics])
    print("\n" + M.to_string())
    side = pd.DataFrame({"rank": range(1, 21), "first submission": s1[:20], "final list": fin[:20]})
    print("\n" + side.to_string(index=False))

    fig = plt.figure(figsize=(15, 6.4))
    ax = fig.add_axes([0.25, 0.12, 0.36, 0.74])
    y = np.arange(len(M))[::-1]
    h = 0.36
    ax.barh(y + h / 2, M.iloc[:, 0], height=h, color=GREY)
    ax.barh(y - h / 2, M.iloc[:, 1], height=h, color=BLUE)
    for yi, (a, b) in zip(y, M.values):
        ax.text(a + 1, yi + h / 2, f"{a}", va="center", fontsize=9.5, color=INK2)
        ax.text(b + 1, yi - h / 2, f"{b}", va="center", fontsize=9.5, color=INK, fontweight="bold")
    ax.set_yticks(y); ax.set_yticklabels(M.index, fontsize=10)
    ax.set_xlim(0, 112); ax.xaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_xlabel("genes of the 100")
    ax.set_title("Same atlas, different question: what each list contains")
    ax.text(0.52, 0.16, "\u25a0", transform=ax.transAxes, color=GREY, fontsize=12)
    ax.text(0.56, 0.16, "first submission (DE signature)", transform=ax.transAxes, fontsize=10)
    ax.text(0.52, 0.09, "\u25a0", transform=ax.transAxes, color=BLUE, fontsize=12)
    ax.text(0.56, 0.09, "final list (v6.5)", transform=ax.transAxes, fontsize=10)
    tx = fig.add_axes([0.66, 0.06, 0.33, 0.86]); tx.axis("off"); tx.set_xlim(0, 1); tx.set_ylim(0, 22)
    tx.text(0.0, 21.3, "Top 20 of each list", fontsize=13, fontweight="bold")
    tx.text(0.10, 20.2, "first submission", fontsize=10, color=INK2); tx.text(0.58, 20.2, "final list", fontsize=10, color=INK2)
    for i in range(20):
        yy = 19 - i
        a, b = s1[i], fin[i]
        tx.text(0.0, yy, f"{i + 1}", fontsize=9.5, color=INK2, ha="left")
        tx.text(0.10, yy, a + ("  \u25cf" if ot.get(a, 0) > 0.1 else ""), fontsize=10, color=INK2)
        tx.text(0.58, yy, b + ("  \u25cf" if ot.get(b, 0) > 0.1 else ""), fontsize=10, color=INK, fontweight="bold")
    tx.text(0.0, -0.6, "\u25cf = Open Targets IBD association score > 0.1", fontsize=8.8, color=INK2)
    save(fig, "15_de_vs_final", f"Overlap between the two lists: {len(both)} genes. Open Targets association scores and IBD clinical stage are annotations applied after ranking; "
                                  "only Open Targets genetic-evidence and tractability columns were inputs.")


# ============================================================================================ 3 module coverage
# One module per gene, assigned by hand from the gene's best-known role in IBD (presentation only; editable).
MODULES = {
    "Cytokine signalling": "IL2RA JAK2 OSMR IFNGR2 CD40 IL1R1 IL27 CSF2RB TNFRSF1A IL18RAP PTPRC IL18R1 IL6R TNF TNFSF15 IFNG JAK3 IL6ST IL2RG RASGRP1 KSR1 SH2B3",
    "IL-23/Th17": "IL12B TYK2 IL21 IL23R CCL20 IL21R IL23A",
    "Innate sensing and autophagy": "NOD2 SYK RIPK1 MAP3K8 FCGR2A PRKCB FCGR2B PTPN22 SNX20 IFIH1 GPR65 SP140 NFKB1 TLR4 BIRC3 NFKBIA LITAF BANK1 CARD9 TRIM22 IRF5 PLCG2 IRF8 CIITA",
    "Leukocyte trafficking": "CXCR2 CCL2 ITGA4 CD6 CXCR1 CCRL2 ITGAL CCR1 CD226 ITGB2 CCR5",
    "Fibrosis and ECM": "PLAU TGFB1 ITGAV MMP9 FOSL2 PDGFB SMAD3 SMURF1 NKX2-3",
    "Barrier and repair": "EGFR PTGER4 ADAM17 GPR35 TSPAN14 SATB2",
    "Resolution and metabolism": "IL10 IL10RA IL10RB IL1R2 CD274 PTPN2 ADCY7 SLC22A4 LILRB3 BCL2L11 FAS GALC DLD SLC39A11 LACC1 BACH2 CDKAL1 NDFIP1 IAH1 JAZF1 ZBTB38",
}


def modules():
    top, c = final_table()
    fin = list(top.index)
    assign = {g: m for m, gs in MODULES.items() for g in gs.split()}
    missing = [g for g in fin if g not in assign]
    extra = [g for g in assign if g not in set(fin)]
    dup = [g for m, gs in MODULES.items() for g in gs.split()]
    assert not missing and not extra and len(dup) == len(set(dup)) == 100, (missing, extra)
    lin = np.where(~top["eligible"].astype(bool), "not changed in focus cells (genetics / ligand)",
                   np.where(top["best_label"] == "Fibroblasts", "fibroblast-led", "myeloid-led"))
    tab = pd.DataFrame({"gene": fin, "rank": top["rank"].values, "module": [assign[g] for g in fin], "driven_by": lin})
    tab.to_csv(OUT / "validation" / "module_assignment.csv", index=False)
    order = list(MODULES)
    print("Module coverage of the final 100 (one module per gene):")
    for m in order:
        gs = tab[tab.module == m].sort_values("rank")
        flag = "   <-- fewer than 5 genes" if len(gs) < 5 else ""
        print(f"  {len(gs):>3}  {m}{flag}\n       {', '.join(gs.gene)}")
    ct = tab.groupby(["module", "driven_by"]).size().unstack(fill_value=0).reindex(order)
    print("\nBy the cell type that drives each gene:\n" + ct.to_string())

    fig, ax = plt.subplots(figsize=(15, 6.2))
    parts = [("myeloid-led", BLUE), ("fibroblast-led", ORANGE), ("not changed in focus cells (genetics / ligand)", GREY)]
    y = np.arange(len(order))[::-1]
    left = np.zeros(len(order))
    for k, col in parts:
        v = ct[k].values if k in ct else np.zeros(len(order))
        ax.barh(y, v, left=left, color=col, height=0.62, edgecolor=SURF, linewidth=2)
        left += v
    for yi, m in zip(y, order):
        gs = tab[tab.module == m].sort_values("rank").gene.tolist()
        txt = ", ".join(gs[:10]) + (f"  +{len(gs) - 10} more" if len(gs) > 10 else "")
        ax.text(left[order.index(m)] + 0.5, yi, f"{len(gs)}", va="center", fontsize=11, fontweight="bold")
        ax.text(left[order.index(m)] + 2.0, yi, txt, va="center", fontsize=8.8, color=INK2)
    ax.set_yticks(y); ax.set_yticklabels(order, fontsize=10.5)
    ax.set_xlim(0, 60); ax.set_xlabel("genes in the top 100")
    ax.xaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_title("Coverage of IBD biology: all seven mechanism modules are represented")
    for i, (k, col) in enumerate(parts):
        ax.text(0.40 + [0, 0.13, 0.28][i], -0.14, "\u25a0", transform=ax.transAxes, color=col, fontsize=12)
        ax.text(0.42 + [0, 0.13, 0.28][i], -0.14, k, transform=ax.transAxes, fontsize=9.5)
    save(fig, "16_modules", "Each gene assigned by hand to one module from its best-known role in IBD (presentation only; table in validation/module_assignment.csv). "
                            "Colour: the focus cell type in which the gene rises.")


# ============================================================================================ 4 ablation / no priors
def ablation():
    import target_pipeline_v6_3 as q
    from scipy.stats import hypergeom
    top, c = final_table()
    W = v4.W
    blind = c["tract"].where(~c["clinical_precedent"].fillna(False).astype(bool), 0.6) * (1 - p.v3.SAFETY_HIT * c["safety_penalty"])
    pool = c[c["passes_gate"]].index
    def ranked(w, cols):
        s = sum(w[k] * cols[k] for k in w) / sum(w.values())
        return list(s[pool].sort_values(ascending=False, kind="stable").index[:100])
    data = {"de_pct": c.de_pct, "reg_score": c.reg_score, "cci": c.cci, "pert": c.pert}
    wd = {k: W[k] for k in data}
    L = {
        "(a) Data only": ranked({**wd, "drug": W["drug"]}, {**data, "drug": blind}),
        "(b) + GWAS fine-mapping": ranked({**wd, "drug": W["drug"], "gen": W["genetics"]}, {**data, "drug": blind, "gen": c.gwas}),
        "(c) + all Open Targets inputs": ranked({**wd, "drug": W["drug"], "gen": W["genetics"]}, {**data, "drug": c.drug, "gen": c.genetics}),
        "(d) Full pipeline (v6.5)": list(top.index),
    }
    R = q.reference_sets()
    rng = np.random.default_rng(0)
    refs = {}
    for name, key in [("Clinical-stage IBD targets (phase 2+)", "clinical ph2+"), ("Open Targets IBD top 100", "OT file top100")]:
        genes = sorted(R[key]); perm = rng.permutation(len(genes))
        refs[name] = {"held-out half": {genes[i] for i in perm[len(genes) // 2:]}, "full set": set(genes)}
    rows = []
    for ln, lst in L.items():
        for rn, d in refs.items():
            for part, ref in d.items():
                rows.append({"list": ln, "reference": rn, "part": part, "recovered": len(set(lst) & ref), "reference size": len(ref),
                             "random expectation": round(100 * len(ref & set(pool)) / len(pool), 1)})
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "validation" / "ablation.csv", index=False)
    piv = T.pivot_table(index="list", columns=["reference", "part"], values="recovered").reindex(list(L))
    print("Recovery in the top 100 (held-out half = random half of each reference set, seed 0):\n" + piv.to_string())
    exp = T.drop_duplicates(["reference", "part"]).set_index(["reference", "part"])["random expectation"]
    print("\nRandom expectation (100 genes drawn from the same eligible pool):\n" + exp.to_string())
    for rn in refs:
        ref = refs[rn]["held-out half"]; K = len(ref & set(pool)); k = len(set(L["(a) Data only"]) & ref)
        print(f"  (a) data only vs chance, {rn}, held-out half: {k} vs {100 * K / len(pool):.1f} expected, p = {hypergeom.sf(k - 1, len(pool), K, 100):.1e}")
    print("\nGenes shared with the final list:", {k: len(set(v) & set(L['(d) Full pipeline (v6.5)'])) for k, v in L.items()})
    print("Clinical-stage targets (held-out half) found by (a):", ", ".join(g for g in L["(a) Data only"] if g in refs["Clinical-stage IBD targets (phase 2+)"]["held-out half"]))

    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.4))
    cols = [LIGHT, "#338ced", "#1b64be", BLUE]
    names = ["Data only", "+ GWAS\nfine-mapping", "+ all Open\nTargets inputs", "Full pipeline\n(v6.5)"]
    for ax, rn in zip(axes, refs):
        v = [T[(T.list == ln) & (T.reference == rn) & (T.part == "held-out half")].recovered.iloc[0] for ln in L]
        e = exp[(rn, "held-out half")]
        ax.bar(range(4), v, color=["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"], width=0.62)
        for i, x in enumerate(v):
            ax.text(i, x + max(v) * 0.02, f"{x}", ha="center", fontsize=11, fontweight="bold")
        ax.axhline(e, color=INK2, lw=1, ls=(0, (3, 3)))
        ax.text(3.42, e + max(v) * 0.015, f"chance {e:.1f}", va="bottom", fontsize=9, color=INK2)
        ax.set_xticks(range(4)); ax.set_xticklabels(names, fontsize=9.8)
        ax.set_xlim(-0.5, 3.9); ax.set_ylim(0, max(v) * 1.15); gridy_(ax)
        n = len(refs[rn]["held-out half"])
        ax.set_title(f"{rn}\n(held-out half, {n} genes)", fontsize=12)
        ax.set_ylabel("recovered in the top 100")
    fig.suptitle("Is it just priors? Recovery as each kind of prior is added", x=0.01, ha="left", fontsize=14, fontweight="bold")
    fig.tight_layout(w_pad=3)
    save(fig, "17_ablation", "Data only = differential expression, upstream drivers, cell-cell signalling, knockouts and structural tractability with drug precedent hidden. "
                             "Reference genes never enter any score.\nOpen Targets association scores include GWAS, so gains there from adding genetics are partly circular; "
                             "the clinical-stage panel is the cleaner test.")


def gridy_(ax):
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


# ============================================================================================ 5 ligand-receptor circuit
SHORTL = {"Macrophages CD163-lo": "Mac CD163-lo", "Macrophages CD163-hi": "Mac CD163-hi", "Macrophages ITGA4+": "Mac ITGA4+",
          "Macrophages CCL3/4+ CXCL9/10+": "Mac CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+": "Mono S100A8/9+", "Monocytes SOD2+": "Mono SOD2+"}


def circuit(n_pairs=15):
    from matplotlib.patches import FancyArrowPatch
    top, c = final_table()
    rank = top["rank"].to_dict()
    d = pd.read_csv(OUT / "cci_interactions.csv")
    d["to_fib"] = d["target"] == "Fibroblasts"
    d["myeloid_label"] = np.where(d["to_fib"], d["source"], d["target"])
    inl = lambda cx: any(x in rank for x in str(cx).split("_"))
    d = d[(d["source"] == "Fibroblasts") ^ (d["target"] == "Fibroblasts")]
    d = d[d["ligand_complex"].map(inl) | d["receptor_complex"].map(inl)]
    d = d.sort_values("interaction_stat", ascending=False).drop_duplicates(["ligand_complex", "receptor_complex", "to_fib"]).head(n_pairs)
    show = lambda cx: " / ".join(f"{x} (#{rank[x]})" if x in rank else x for x in str(cx).split("_"))
    print(f"Top {len(d)} myeloid-fibroblast ligand-receptor pairs with a partner in the final 100 (one row per pair; best myeloid state):")
    for _, r in d.iterrows():
        arrow = "macrophage/monocyte -> fibroblast" if r.to_fib else "fibroblast -> macrophage/monocyte"
        print(f"  {r.interaction_stat:5.2f}  {show(r.ligand_complex):28s} -> {show(r.receptor_complex):30s} {arrow:36s} [{r.myeloid_label}]  "
              f"ligand log2FC {r.ligand_log2FoldChange:+.2f}, receptor log2FC {r.receptor_log2FoldChange:+.2f}")
    d.to_csv(OUT / "validation" / "circuit_pairs.csv", index=False)
    # node lists: myeloid-side genes on the left, fibroblast-side on the right
    left, right = [], []
    for _, r in d.iterrows():
        mg, fg = (r.ligand_complex, r.receptor_complex) if r.to_fib else (r.receptor_complex, r.ligand_complex)
        if mg not in left:
            left.append(mg)
        if fg not in right:
            right.append(fg)
    # order both columns to reduce crossings (barycentre heuristic, a few sweeps)
    edges = [((r.ligand_complex, r.receptor_complex) if r.to_fib else (r.receptor_complex, r.ligand_complex)) for _, r in d.iterrows()]
    for _ in range(6):
        pos_l = {g: i for i, g in enumerate(left)}
        right.sort(key=lambda g: np.mean([pos_l[m] for m, f in edges if f == g]))
        pos_r = {g: i for i, g in enumerate(right)}
        left.sort(key=lambda g: np.mean([pos_r[f] for m, f in edges if m == g]))
    H = max(len(left), len(right))
    ypos = lambda lst, i: H - 1 - i * (H - 1) / max(len(lst) - 1, 1)
    yl = {g: ypos(left, i) for i, g in enumerate(left)}
    yr = {g: ypos(right, i) for i, g in enumerate(right)}
    fig, ax = plt.subplots(figsize=(13.5, 8.6))
    ax.axis("off"); ax.set_xlim(-0.55, 1.55); ax.set_ylim(-1.3, H + 0.6)
    smin, smax = d.interaction_stat.min(), d.interaction_stat.max()
    for _, r in d.iterrows():
        mg, fg = (r.ligand_complex, r.receptor_complex) if r.to_fib else (r.receptor_complex, r.ligand_complex)
        lw = 1.2 + 5.5 * (r.interaction_stat - smin) / max(smax - smin, 1e-9)
        p0, p1 = ((0.06, yl[mg]), (0.94, yr[fg])) if r.to_fib else ((0.94, yr[fg]), (0.06, yl[mg]))
        ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>,head_length=7,head_width=4", mutation_scale=1.6, lw=lw,
                                     color=BLUE if r.to_fib else ORANGE, alpha=0.85, connectionstyle="arc3,rad=0.06", shrinkA=2, shrinkB=2))
    def label(x, y, cx, ha):
        parts = str(cx).split("_")
        txt = " / ".join(parts)
        inr = [x_ for x_ in parts if x_ in rank]
        ax.text(x, y, txt, ha=ha, va="center", fontsize=11, fontweight="bold" if inr else "normal", color=INK)
        if inr:
            ax.text(x, y - 0.33, "  ".join(f"#{rank[x_]}" for x_ in inr), ha=ha, va="center", fontsize=8.5, color=INK2)
    for g, y in yl.items():
        ax.plot(0.04, y, "o", ms=7, color=BLUE); label(0.0, y, g, "right")
    for g, y in yr.items():
        ax.plot(0.96, y, "o", ms=7, color=ORANGE); label(1.0, y, g, "left")
    ax.text(0.04, H + 0.25, "Macrophages and monocytes", ha="right", fontsize=12.5, fontweight="bold", color=BLUE)
    ax.text(0.96, H + 0.25, "Fibroblasts", ha="left", fontsize=12.5, fontweight="bold", color=ORANGE)
    ax.text(-0.55, -0.95, "\u2192 blue: myeloid signal to fibroblasts     \u2190 orange: fibroblast signal to myeloid cells     "
            "line width: interaction score     bold: in the final 100 (#rank)", fontsize=9.5, color=INK2)
    fig.suptitle("The macrophage-fibroblast circuit in inflamed Crohn's ileum", x=0.01, ha="left", fontsize=14, fontweight="bold")
    save(fig, "18_circuit", "LIANA+ consensus ligand-receptor pairs between myeloid states and fibroblasts, scored on inflamed-vs-healthy change; "
                            f"top {len(d)} pairs with at least one partner in the final 100. Complexes shown as subunit / subunit.")


# ============================================================================================ 6 OSMR structure (presentation only)
def osmr():
    import json
    from matplotlib.patches import FancyBboxPatch
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
    pdb = Path("data/structures/AF-Q99650-F1-model_v6.pdb")
    ca = [(int(l[22:26]), float(l[30:38]), float(l[38:46]), float(l[46:54]), float(l[60:66]))
          for l in pdb.read_text().splitlines() if l.startswith("ATOM") and l[12:16].strip() == "CA"]
    A = pd.DataFrame(ca, columns=["res", "x", "y", "z", "plddt"]).set_index("res")
    u = json.load(open("data/structures/OSMR_uniprot.json"))
    feats = [(f["type"], f["location"]["start"]["value"], f["location"]["end"]["value"]) for f in u["features"] if f["type"] == "Domain"]
    st = pd.read_csv(OUT / "validation" / "structure_druggability.csv").set_index("gene").loc["OSMR"]
    ev = pd.read_csv(OUT / "final_top100_evidence.csv").set_index("gene").loc["OSMR"]
    AF = [(90, "#0053D6", "very high (> 90)"), (70, "#65CBF3", "confident (70-90)"), (50, "#FFDB13", "low (50-70)"), (-1, "#FF7D45", "very low (< 50)")]
    colour = lambda v: next(col for t, col, _ in AF if v > t)
    ext, cyt = A.loc[28:740], A.loc[762:979]
    print(f"OSMR AlphaFold model: {len(A)} residues, mean pLDDT {A.plddt.mean():.1f}; extracellular 28-740 mean {ext.plddt.mean():.1f} "
          f"({(ext.plddt >= 70).mean():.0%} confident); cytoplasmic 762-979 mean {cyt.plddt.mean():.1f}; "
          f"best confident small-molecule pocket (fpocket) {st.best_pocket_druggability:.2f}")

    fig = plt.figure(figsize=(15, 7.2))
    ax = fig.add_axes([-0.04, 0.08, 0.58, 0.9], projection="3d")
    P = A[["x", "y", "z"]].values
    P = P - P.mean(0)
    _, _, Vt = np.linalg.svd(P, full_matrices=False)
    P = P @ Vt.T
    seg = np.stack([P[:-1], P[1:]], axis=1)
    ax.add_collection3d(Line3DCollection(seg, colors=[colour(v) for v in A.plddt.values[1:]], linewidths=2.0))
    lim = np.quantile(np.abs(P), 0.985) * 0.8
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim)
    ax.view_init(elev=14, azim=-58); ax.set_axis_off()
    fig.text(0.02, 0.95, "OSMR (oncostatin-M receptor beta): AlphaFold model and tractability", fontsize=14, fontweight="bold")
    fig.text(0.02, 0.10, "model confidence (pLDDT)", fontsize=9, color=INK2)
    for i, (t, col, lab) in enumerate(AF):
        fig.text(0.02 + i * 0.115, 0.065, "\u25a0", color=col, fontsize=13)
        fig.text(0.036 + i * 0.115, 0.066, lab, fontsize=9, color=INK)

    bx = fig.add_axes([0.54, 0.6, 0.44, 0.28]); bx.axis("off"); bx.set_xlim(-10, 1000); bx.set_ylim(0, 10)
    bx.text(-10, 9.4, "Domain map (UniProt Q99650, 979 residues)", fontsize=12, fontweight="bold")
    from matplotlib.patches import Rectangle
    def box(a, b, y, h, fc):
        bx.add_patch(Rectangle((a, y), b - a, h, fc=fc, ec="none"))
    box(1, 979, 4.6, 0.8, GRID)
    box(28, 740, 4.2, 1.6, "#cce3fd")
    for _, a, b in feats:
        box(a + 2, b - 2, 4.0, 2.0, BLUE)
        bx.text((a + b) / 2, 5.0, "FN-III", ha="center", va="center", fontsize=7.5, color="white", fontweight="bold")
    box(741, 761, 3.5, 3.0, INK)
    box(1, 27, 4.6, 0.8, GREY)
    bx.text(384, 7.3, "extracellular, residues 28-740: antibody-accessible", ha="center", fontsize=9.5, color=INK)
    bx.text(751, 7.3, "membrane", ha="center", fontsize=9, color=INK2)
    bx.text(870, 2.4, "cytoplasmic 762-979", ha="center", fontsize=9, color=INK2)
    bx.text(14, 2.4, "signal", ha="center", fontsize=8.5, color=INK2)

    cx = fig.add_axes([0.54, 0.08, 0.44, 0.48]); cx.axis("off"); cx.set_xlim(0, 1); cx.set_ylim(0, 1)
    rows = [("Model confidence", f"mean pLDDT {A.plddt.mean():.0f}: extracellular {ext.plddt.mean():.0f}, cytoplasmic tail {cyt.plddt.mean():.0f}"),
            ("Small-molecule pocket", f"none confidently modelled (best fpocket score {st.best_pocket_druggability:.2f} of 1)"),
            ("Best route", "antibody blocking the extracellular domain"),
            ("Clinical precedent", f"{str(ev.tract_basis).lower()}: an antibody to this target exists"),
            ("In-silico knockout", f"moves inflamed fibroblasts toward healthy (z = {ev.isp_z:.1f}, both models)"),
            ("Position in final list", f"rank {int(ev['rank'])} of 100")]
    for i, (k, v) in enumerate(rows):
        y = 0.93 - i * 0.16
        cx.text(0.0, y, k, fontsize=10.5, fontweight="bold", color=INK, va="top")
        cx.text(0.38, y, v, fontsize=10, color=INK2, va="top")
    save(fig, "19_OSMR_structure", "Presentation only (not a ranking input). Public AlphaFold model AF-Q99650-F1 (v6), coloured by AlphaFold confidence; "
                                   "domain boundaries from UniProt; pocket search with fpocket on confidently modelled residues.")


if __name__ == "__main__":
    for a in sys.argv[1:] or ["funnel"]:
        globals()[a]()
