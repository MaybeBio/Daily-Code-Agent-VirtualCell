"""Set-overlap Venn diagrams over the edges pert_val.py already wrote to disk."""

import argparse
import functools
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib_venn import venn3, venn3_circles
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(HERE)
sys.path.insert(0, PROJECT_ROOT)

from GNEval import EMBEDDING_SOURCES  # noqa: E402

DATA_DIR = os.path.join(PROJECT_ROOT, "data")
PARTIALS_DIR = os.path.join(PROJECT_ROOT, "summary_partials")
FIG_DIR = os.path.join(PROJECT_ROOT, "paper", "figures", "edge_venn")
RESULTS_DIR = os.path.join(PROJECT_ROOT, "results")
CSCORE_RESULTS = os.path.join(PROJECT_ROOT, "CSCORE", "results1")

RESULTS_BY_METHOD = {s["name"]: s["results_dir"] for s in EMBEDDING_SOURCES}
RESULTS_BY_METHOD["CSCORE"] = CSCORE_RESULTS

ARMS = {
    "glasso": dict(subdir=None, suffix="", cs_subdir=None, cs_suffix="",
                   edges="glasso edges", cs_edges="CS-CORE glasso edges",
                   label="graphical lasso"),
    "cos": dict(subdir="coexpression", suffix="+cos",
                cs_subdir="coexpression", cs_suffix="+raw",
                edges="cosine edges (raw embedding)",
                cs_edges="CS-CORE co-expression edges", label="cosine, raw embedding"),
    "cos_pc1": dict(subdir="coexpression_pc1", suffix="+cos_pc1",
                    cs_subdir="coexpression", cs_suffix="+raw",
                    edges="cosine edges (PC1-residualized)",
                    cs_edges="CS-CORE co-expression edges",
                    label="cosine, PC1-residualized"),
    "cos_gauss": dict(subdir="coexpression_gauss", suffix="+cos_gauss",
                      cs_subdir="coexpression", cs_suffix="+raw",
                      edges="cosine edges (PC1-residualized, gaussianized)",
                      cs_edges="CS-CORE co-expression edges",
                      label="cosine, gaussianized"),
}

# categorical slots 1/2/3 of the reference palette (blue / orange / aqua)
COLORS = ("#2a78d6", "#eb6834", "#1baf7a")

FDR_THRESH = 0.05
LOGFC_THRESH = 0.25


# ── locating the saved edge lists ────────────────────────────────────────────

def _lam_from_partials(dataset, method, density, topk=None):
    """The lam pert_val.py selected on its most recent run, from summary_partials/<dataset>*.csv."""
    rows = []
    for path in glob.glob(os.path.join(PARTIALS_DIR, f"{dataset}*.csv")):
        try:
            df = pd.read_csv(path)
        except Exception:
            continue
        if topk is not None:
            if {"dataset", "method", "top_k", "lam"} <= set(df.columns):
                rows.append(df[(df["dataset"].astype(str) == dataset)
                               & (df["method"].astype(str) == method)
                               & (pd.to_numeric(df["top_k"], errors="coerce") == topk)])
        elif {"dataset", "method", "target_density", "lam"} <= set(df.columns):
            rows.append(df[(df["dataset"].astype(str) == dataset)
                           & (df["method"].astype(str) == method)
                           & (np.isclose(df["target_density"], density))])
    if not rows:
        return None
    hit = pd.concat(rows)
    if hit.empty:
        return None
    return float(hit["lam"].iloc[0])


def find_edges_csv(dataset, method, density, arm="glasso", topk=None):
    """Path to all_edges.csv for (dataset, method, target density), or None."""
    base = RESULTS_BY_METHOD.get(method.replace("+gauss", ""))
    if base is None:
        raise SystemExit(f"unknown method {method!r}; "
                         f"known: {sorted(RESULTS_BY_METHOD)}")
    spec = ARMS[arm]
    is_cs = method == "CSCORE"
    subdir = spec["cs_subdir"] if is_cs else spec["subdir"]
    if method.endswith("+gauss"):       # the glasso arm's gaussianized ablation
        base = os.path.join(base, "gaussianized")
    if subdir:
        base = os.path.join(base, subdir)
    sweep = (f"topk_{topk}" if topk is not None
             else f"density_{str(density).replace('.', '_')}")
    dens_dir = os.path.join(base, dataset, sweep)

    lam = _lam_from_partials(
        dataset, method + (spec["cs_suffix"] if is_cs else spec["suffix"]), density,
        topk=topk)
    if lam is not None:
        for name in (str(lam), str(round(lam, 4)), "%.4f" % lam):
            cand = os.path.join(dens_dir, f"best_lam_{name.replace('.', '_')}",
                                "all_edges.csv")
            if os.path.exists(cand):
                return cand
    cands = glob.glob(os.path.join(dens_dir, "best_lam_*", "all_edges.csv"))
    if not cands:
        return None
    return max(cands, key=os.path.getmtime)


# ── the four edge sets ───────────────────────────────────────────────────────

def load_inferred(path, ranked=False):
    """(unordered gene pairs, genes) from an all_edges.csv."""
    df = pd.read_csv(path, usecols=["gene1", "gene2"])
    g1 = df["gene1"].astype(str).to_numpy()
    g2 = df["gene2"].astype(str).to_numpy()
    stacked = np.sort(np.stack([g1, g2], axis=1), axis=1)
    genes = set(g1) | set(g2)
    if ranked:
        seen, out = set(), []
        for a, b in map(tuple, stacked):
            if a != b and (a, b) not in seen:
                seen.add((a, b))
                out.append((a, b))
        return out, genes
    pairs = set(map(tuple, stacked))
    pairs.discard(())
    return {p for p in pairs if p[0] != p[1]}, genes


@functools.lru_cache(maxsize=None)
def method_coverage(dataset, method, arm="glasso"):
    """HVG genes `method` can represent, independent of density."""
    hvg = load_hvg_universe(dataset)
    src = next((s for s in EMBEDDING_SOURCES if s["name"] == method), None)
    if src is not None:
        from GNEval import load_embedding
        cov = frozenset(load_embedding(src))
        return cov & hvg if hvg is not None else cov
    best = frozenset()
    for d in (0.05, 0.1, 0.15):
        path = find_edges_csv(dataset, method, d, arm)
        if path is None:
            continue
        genes = frozenset(load_inferred(path)[1])
        if hvg is not None:
            genes &= hvg
        if len(genes) > len(best):
            best = genes
    return best


@functools.lru_cache(maxsize=None)
def load_go_pairs(dataset, go_file):
    path = os.path.join(DATA_DIR, dataset, go_file)
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path, usecols=["source", "target"])
    s = df["source"].astype(str).to_numpy()
    t = df["target"].astype(str).to_numpy()
    pairs = set(map(tuple, np.sort(np.stack([s, t], axis=1), axis=1)))
    return {p for p in pairs if p[0] != p[1]}


@functools.lru_cache(maxsize=None)
def load_de_pairs(dataset, fdr_thresh=FDR_THRESH, logfc_thresh=LOGFC_THRESH):
    """(significant DE pairs, all tested pairs) as unordered gene pairs."""
    path = os.path.join(DATA_DIR, dataset, "sceptre_de.csv")
    if not os.path.exists(path):
        return None, None
    de = pd.read_csv(path).dropna(subset=["p_value"])
    de["regulator"] = de["regulator"].astype(str)
    de["gene"] = de["gene"].astype(str)
    de = de[de["regulator"] != de["gene"]]
    de["fdr"] = de.groupby("regulator")["p_value"].transform(
        lambda p: multipletests(p.values, method="fdr_bh")[1])

    r = de["regulator"].to_numpy()
    g = de["gene"].to_numpy()
    keys = list(map(tuple, np.sort(np.stack([r, g], axis=1), axis=1)))
    sig = ((de["fdr"] < fdr_thresh) & (de["log_2_fold_change"].abs() > logfc_thresh)).to_numpy()
    tested = set(keys)
    sig_pairs = {k for k, s in zip(keys, sig) if s}
    return sig_pairs, tested


# ── overlap statistics ───────────────────────────────────────────────────────

def venn_counts(A, B, C):
    """venn3 subset order: (Aonly, Bonly, AB, Conly, AC, BC, ABC)."""
    ABC = A & B & C
    return (len(A - B - C), len(B - A - C), len((A & B) - C), len(C - A - B),
            len((A & C) - B), len((B & C) - A), len(ABC))


def pair_enrichment(pred, ref, n_universe_pairs):
    """Fold enrichment and one-sided Fisher p for `pred` hitting `ref`."""
    a = len(pred & ref)
    b = len(pred) - a
    c = len(ref) - a
    d = n_universe_pairs - a - b - c
    if min(a + b, a + c) == 0 or d < 0:
        return np.nan, np.nan
    expected = len(pred) * len(ref) / n_universe_pairs
    orat, p = fisher_exact([[a, b], [c, d]], alternative="greater")
    return (a / expected if expected else np.nan), p


# ── the per-cell set computation ─────────────────────────────────────────────

@functools.lru_cache(maxsize=None)
def load_hvg_universe(dataset):
    """The HVG gene universe pert_val.py ran on (sceptre_input/response_ids.txt)."""
    path = os.path.join(DATA_DIR, dataset, "sceptre_input", "response_ids.txt")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return frozenset(ln.strip() for ln in f if ln.strip())


def compute_cell(dataset, source, density, go_file, de_scope, common_sources=None,
                 arm="glasso", topk=None):
    """The two Venn triples for one (dataset, source, density), or None if the saved edge lists are missing."""
    emb_csv = find_edges_csv(dataset, source, density, arm, topk=topk)
    cs_csv = find_edges_csv(dataset, "CSCORE", density, arm, topk=topk)
    if emb_csv is None or cs_csv is None:
        missing = "embedding" if emb_csv is None else "CS-CORE"
        print(f"  [{dataset} / {source} / d={density}] no {missing} all_edges.csv; skipped.")
        return None

    if common_sources is not None:
        universe = load_hvg_universe(dataset)
        if universe is None:
            print(f"  [{dataset}] --common-space needs response_ids.txt; skipped.")
            return None
        for m in common_sources:
            universe = universe & method_coverage(dataset, m, arm)
        universe = frozenset(universe)
        n_pairs_universe = len(universe) * (len(universe) - 1) // 2

        def inside_ranked(path):
            ranked, genes = load_inferred(path, ranked=True)
            return [p for p in ranked if p[0] in universe and p[1] in universe], genes

        emb_ranked, emb_genes = inside_ranked(emb_csv)
        cs_ranked, cs_genes = inside_ranked(cs_csv)
        nominal = topk if topk is not None else round(density * n_pairs_universe)
        k = max(1, min(nominal, len(emb_ranked), len(cs_ranked)))
        emb_pairs, cs_pairs = set(emb_ranked[:k]), set(cs_ranked[:k])
        hvg_universe = True
    else:
        emb_pairs, emb_genes = load_inferred(emb_csv)
        cs_pairs, cs_genes = load_inferred(cs_csv)
        universe = load_hvg_universe(dataset)
        hvg_universe = universe is not None
    if universe is None:
        # no exported HVG list: fall back to what the two edge lists cover
        universe = frozenset(emb_genes | cs_genes)
        print(f"  [{dataset}] no response_ids.txt; universe falls back to the "
              f"{len(universe):,} genes present in the edge lists.")
    n_pairs_universe = len(universe) * (len(universe) - 1) // 2

    def keep(pairs):
        return {p for p in pairs if p[0] in universe and p[1] in universe}

    emb_pairs, cs_pairs = keep(emb_pairs), keep(cs_pairs)

    go_pairs = load_go_pairs(dataset, go_file)
    go_pairs = keep(go_pairs) if go_pairs is not None else None

    de_sig, de_tested = load_de_pairs(dataset)
    if de_sig is not None:
        de_sig, de_tested = keep(de_sig), keep(de_tested)
        if de_scope == "testable":
            emb_de, cs_de = emb_pairs & de_tested, cs_pairs & de_tested
            n_pairs_de = len(de_tested)
        else:
            emb_de, cs_de = emb_pairs, cs_pairs
            n_pairs_de = n_pairs_universe
    else:
        emb_de = cs_de = None
        n_pairs_de = 0

    return {
        "dataset": dataset, "source": source, "density": density, "arm": arm,
        "n_genes": len(universe), "hvg_universe": hvg_universe,
        "n_genes_emb": len(emb_genes & universe),
        "n_genes_cs": len(cs_genes & universe),
        "n_pairs_universe": n_pairs_universe, "n_pairs_de": n_pairs_de,
        "go": None if go_pairs is None else (emb_pairs, cs_pairs, go_pairs),
        "de": None if de_sig is None else (emb_de, cs_de, de_sig),
        "n_go_global": 0 if go_pairs is None else len(load_go_pairs(dataset, go_file)),
        "n_de_global": 0 if de_sig is None else len(load_de_pairs(dataset)[0]),
    }


def cell_stats(cell, panel):
    """Long-form overlap rows for the summary CSV."""
    sets = cell[panel]
    if sets is None:
        return []
    emb, cs, ref = sets
    n_univ = cell["n_pairs_universe"] if panel == "go" else cell["n_pairs_de"]
    counts = venn_counts(emb, cs, ref)
    rows = []
    for name, pred in (("embedding", emb), ("cscore", cs)):
        fold, p = pair_enrichment(pred, ref, n_univ)
        rows.append({"panel": panel, "set": name, "n_edges": len(pred),
                     "n_reference": len(ref), "overlap": len(pred & ref),
                     "jaccard": len(pred & ref) / len(pred | ref) if (pred | ref) else np.nan,
                     "fold_enrichment": fold, "fisher_p": p})
    rows.append({"panel": panel, "set": "triple", "n_edges": np.nan,
                 "n_reference": len(ref), "overlap": counts[6],
                 "jaccard": np.nan, "fold_enrichment": np.nan, "fisher_p": np.nan})
    rows.append({"panel": panel, "set": "embedding_and_cscore", "n_edges": np.nan,
                 "n_reference": len(ref), "overlap": len(emb & cs),
                 "jaccard": len(emb & cs) / len(emb | cs) if (emb | cs) else np.nan,
                 "fold_enrichment": np.nan, "fisher_p": np.nan})
    for r in rows:
        r.update(dataset=cell["dataset"], source=cell["source"], arm=cell["arm"],
                 target_density=cell["density"], n_genes=cell["n_genes"],
                 n_pairs_space=n_univ)
    return rows


# ── rendering ────────────────────────────────────────────────────────────────

def draw_venn(ax, sets, title):
    counts = venn_counts(*sets)
    if sum(counts) == 0:
        ax.text(0.5, 0.5, "no pairs", ha="center", va="center",
                fontsize=8, color="#6b6b6b", transform=ax.transAxes)
        ax.set_title(title, fontsize=7.5, color="#1f1f1f")
        ax.axis("off")
        return counts

    v = venn3(subsets=counts, set_labels=(None, None, None),
              set_colors=COLORS, alpha=0.45, ax=ax)
    venn3_circles(subsets=counts, ax=ax, linewidth=0.6, color="#9a9a9a")
    for region in ("100", "010", "110", "001", "101", "011", "111"):
        lbl = v.get_label_by_id(region)
        if lbl is None:
            continue
        n = int(lbl.get_text())
        lbl.set_text(f"{n:,}")
        lbl.set_fontsize(7 if region in ("100", "010", "001") else 6.5)
        lbl.set_color("#1f1f1f")
    ax.set_title(title, fontsize=7.5, color="#1f1f1f")
    return counts


def render_grid(cells, panel, ref_label, density, go_file, de_scope, out_png, topk=None,
                dpi=200, arm="glasso", part=None):
    """One figure: a grid of Venn cells, one per (dataset, source)."""
    cells = [c for c in cells if c[panel] is not None]
    if not cells:
        print(f"  nothing to draw for panel {panel!r}.")
        return
    sources = sorted({c["source"] for c in cells},
                     key=lambda s: [x["name"] for x in EMBEDDING_SOURCES].index(s))
    datasets = sorted({c["dataset"] for c in cells})
    multi_source = len(sources) > 1

    if multi_source:
        nrow, ncol = len(datasets), len(sources)
        index = {(c["dataset"], c["source"]): c for c in cells}
        order = [index.get((d, s)) for d in datasets for s in sources]
    else:
        ncol = min(4, len(datasets))
        nrow = int(np.ceil(len(datasets) / ncol))
        order = sorted(cells, key=lambda c: c["dataset"]) + [None] * (nrow * ncol - len(cells))

    head_in = 1.9
    fig_h = 3.2 * nrow + head_in
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.5 * ncol, fig_h))
    axes = np.atleast_1d(axes).ravel()
    fig.subplots_adjust(top=1 - head_in / fig_h, hspace=0.45, wspace=0.1,
                        left=0.02, right=0.98, bottom=0.02)

    for ax, cell in zip(axes, order):
        if cell is None:
            ax.axis("off")
            continue
        n_space = cell["n_pairs_universe"] if panel == "go" else cell["n_pairs_de"]
        title = cell["dataset"] if not multi_source else f"{cell['dataset']}\n{cell['source']}"
        title += (f"\n{cell['n_genes']:,} HVG, {n_space:,} pairs in space"
                  f"\ncovered: {cell['n_genes_emb']:,} / CS-CORE {cell['n_genes_cs']:,}")
        if not cell[panel][2]:
            kind = "significant DE" if panel == "de" else "GO"
            n_global = cell["n_de_global" if panel == "de" else "n_go_global"]
            title += (f"\n({n_global:,} {kind} pairs, none inside\nthe universe)"
                      if n_global else f"\n(no {kind} pairs at all)")
        draw_venn(ax, cell[panel], title)

    emb_name = sources[0] if not multi_source else "embedding"
    spec = ARMS[arm]
    handles = [plt.matplotlib.patches.Patch(facecolor=c, alpha=0.45,
                                            edgecolor="#9a9a9a", label=l)
               for c, l in zip(COLORS, (f"{emb_name} {spec['edges']}",
                                        spec["cs_edges"], ref_label))]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
               fontsize=10, bbox_to_anchor=(0.5, 1 - 0.95 / fig_h))

    scope = ("edges restricted to the pairs sceptre tested" if panel == "de"
             and de_scope == "testable" else "all gene pairs in the universe")
    univ_lbl = ("universe = the dataset's HVG list (the genes sceptre ran on)"
                if all(c["hvg_universe"] for c in cells)
                else "universe = per-dataset HVG list, or the edge lists' genes where it is missing")
    fig.suptitle(
        f"Inferred edges vs {ref_label} — {spec['label']} arm, "
        + (f"fixed edge count K={topk:,}" if topk is not None
           else f"target density {density}")
        + (f", GO ref {go_file}" if panel == "go" else "")
        + (f"  (part {part[0]} of {part[1]})" if part else "")
        + f"\n{scope}; {univ_lbl}",
        fontsize=12, y=1 - 0.12 / fig_h, va="top")
    os.makedirs(os.path.dirname(out_png), exist_ok=True)
    fig.savefig(out_png, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out_png}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default="all",
                    help="dataset name, comma list, or 'all'")
    ap.add_argument("--source", default="all",
                    help="embedding method, comma list, or 'all' (one grid column each)")
    ap.add_argument("--density", type=float, default=0.1, choices=[0.05, 0.1, 0.15])
    ap.add_argument("--top-k", type=int, default=None, choices=[5000, 10000, 20000],
                    help="read the fixed-edge-count sweep (topk_<K>/ dirs, "
                         "*_topk partials) instead of the density sweep; "
                         "--density is ignored")
    ap.add_argument("--go-file", default="go.csv",
                    help="GO reference under data/<dataset>/ (go.csv | go_j03.csv)")
    ap.add_argument("--de-scope", default="testable", choices=["testable", "all"],
                    help="'testable' restricts the DE figure to pairs sceptre actually tested")
    ap.add_argument("--dpi", type=int, default=200)
    ap.add_argument("--outdir", default=FIG_DIR)
    ap.add_argument("--common-space", action="store_true",
                    help="restrict every method to the genes ALL of them cover and "
                         "give each the same edge count, so circle sizes are not "
                         "driven by coverage. Figures/CSV get a _common suffix.")
    ap.add_argument("--arm", default="glasso", choices=sorted(ARMS),
                    help="which inference arm's edge lists to read (default glasso); "
                         "the cosine rungs get an _<arm> filename suffix")
    ap.add_argument("--split", type=int, default=0, metavar="N",
                    help="render N dataset rows per figure (…_part1, …_part2), so a "
                         "15-dataset grid fits on printable pages; 0 = one figure")
    args = ap.parse_args()

    all_sources = [s["name"] for s in EMBEDDING_SOURCES]
    sources = all_sources if args.source == "all" else args.source.split(",")
    common_sources = tuple(sources) + ("CSCORE",) if args.common_space else None
    if args.dataset == "all":
        cs_root = os.path.join(CSCORE_RESULTS, ARMS[args.arm]["cs_subdir"] or "")
        datasets = sorted({os.path.basename(p)
                           for p in glob.glob(os.path.join(cs_root, "*"))
                           if os.path.isdir(p)
                           and not os.path.basename(p).startswith("coexpression")})
    else:
        datasets = args.dataset.split(",")

    cells, rows = [], []
    for ds in datasets:
        for src in sources:
            cell = compute_cell(ds, src, args.density, args.go_file, args.de_scope,
                                common_sources=common_sources, arm=args.arm,
                                topk=args.top_k)
            if cell is None:
                continue
            cells.append(cell)
            rows += cell_stats(cell, "go") + cell_stats(cell, "de")

    if not cells:
        raise SystemExit("no (dataset, source) pair had saved edge lists.")

    sweep_tag = (f"k{args.top_k}" if args.top_k is not None
                 else "d" + str(args.density).replace(".", "_"))
    tag = "" if args.go_file == "go.csv" else "_" + args.go_file.replace(".csv", "")
    common = "_common" if args.common_space else ""
    # ...and never overwrite the glasso arm's outputs with a cosine rung's.
    common += "" if args.arm == "glasso" else f"_{args.arm}"
    tag += common
    src_tag = "all" if args.source == "all" else "-".join(sources)

    drawn = sorted({c["dataset"] for c in cells})
    n = args.split if args.split > 0 else len(drawn)
    chunks = [drawn[i:i + n] for i in range(0, len(drawn), n)]
    for k, chunk in enumerate(chunks, 1):
        part = None if len(chunks) == 1 else (k, len(chunks))
        suffix = "" if part is None else f"_part{k}"
        sub = [c for c in cells if c["dataset"] in set(chunk)]
        render_grid(sub, "go", "GO reference pairs", args.density, args.go_file,
                    args.de_scope,
                    os.path.join(args.outdir,
                                 f"edge_venn_go_{src_tag}_{sweep_tag}{tag}{suffix}.png"),
                    dpi=args.dpi, arm=args.arm, part=part, topk=args.top_k)
        render_grid(sub, "de", "perturb-seq DE pairs", args.density, args.go_file,
                    args.de_scope,
                    os.path.join(args.outdir,
                                 f"edge_venn_de_{src_tag}_{sweep_tag}{common}{suffix}.png"),
                    dpi=args.dpi, arm=args.arm, part=part, topk=args.top_k)

    summary = pd.DataFrame(rows)[
        ["dataset", "source", "arm", "target_density", "panel", "set", "n_genes",
         "n_pairs_space", "n_edges", "n_reference", "overlap", "jaccard",
         "fold_enrichment", "fisher_p"]]
    os.makedirs(RESULTS_DIR, exist_ok=True)
    out_csv = os.path.join(RESULTS_DIR, f"edge_venn_overlap_{src_tag}_{sweep_tag}{tag}.csv")
    summary.to_csv(out_csv, index=False)
    print(f"wrote {out_csv}  ({len(summary)} rows)")


if __name__ == "__main__":
    main()
