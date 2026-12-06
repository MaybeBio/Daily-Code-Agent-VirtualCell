#!/usr/bin/env python
"""Tabulate gene-universe size and realized edge count per method and density."""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)                      # GNEval
sys.path.insert(0, os.path.join(HERE, "scripts"))
from plot_go_boxplots import METHOD_DIR, METHODS, METHODS_COEXP  # same axis/order

GLASSO = "--glasso" in sys.argv
TOPK = "--topk" in sys.argv
PARTIALS = os.path.join(HERE, "summary_partials")
OUTDIR = os.path.join(HERE, "results", "topk" if TOPK else "")
SWEEP_COL = "top_k" if TOPK else "target_density"

SUFFIX_DIR = [("+cos_pc1", "coexpression_pc1"), ("+cos_gauss", "coexpression_gauss"),
              ("+cos", "coexpression"), ("+raw", "coexpression"),
              ("+gauss", "gaussianized")]

DATA_DIR = os.path.join(HERE, "data")
SUBSAMPLE_DIR = "subsample_1000"
CONTEXTUAL_FILE = {"scGPT": "scgpt", "Geneformer": "geneformer",
                   "scFoundation": "scfoundation", "GeneCompass": "genecompass"}
_universe_cache = {}


def hvg_universe(dataset):
    p = os.path.join(DATA_DIR, dataset, "sceptre_input", "response_ids.txt")
    if not os.path.exists(p):
        return None
    return frozenset(ln.strip() for ln in open(p) if ln.strip())


def method_universe(dataset, method, n_edges_by_density):
    """Genes `method` can represent inside the dataset's HVG list."""
    key = (dataset, method)
    if key in _universe_cache:
        return _universe_cache[key]
    hvg = hvg_universe(dataset)
    base = method.split("+")[0]
    n = None

    if base.endswith(("_ctx", "_attn")):
        model, kind = base.rsplit("_", 1)
        fname = f"{CONTEXTUAL_FILE.get(model, model.lower())}_" + \
                ("hidden_states" if kind == "ctx" else "attention") + ".npz"
        path = os.path.join(DATA_DIR, dataset, SUBSAMPLE_DIR, fname)
        if os.path.exists(path):
            z = np.load(path)
            genes = [str(g) for g in (z["gene_symbols"] if "gene_symbols" in z.files
                                      else z["genes"])]
            obs = (np.asarray(z["observed"]) if "observed" in z.files
                   else np.ones(len(genes), bool))
            cov = {g for g, o in zip(genes, obs) if o}
            n = len(cov & hvg if hvg else cov)
    elif not base.startswith("CSCORE"):
        from GNEval.embeddings import EMBEDDING_SOURCES
        from GNEval import load_embedding
        src = next((s for s in EMBEDDING_SOURCES if s["name"] == base), None)
        if src is not None:
            cov = frozenset(load_embedding(src))
            n = len(cov & hvg if hvg else cov)

    if n is None:                     # CS-CORE family: invert K = round(d*C(p,2))
        for d, k in sorted(n_edges_by_density.items()):
            if d and k:
                n = int(round((1 + np.sqrt(1 + 8 * k / d)) / 2))
                break
    _universe_cache[key] = n
    return n


def run_dir(method, dataset, sweep_val, lam):
    """The result dir for one run, picked by the lam the summary recorded."""
    base, sub = method, None
    for suf, d in SUFFIX_DIR:
        if method.endswith(suf):
            base, sub = method[: -len(suf)], d
            break
    src = METHOD_DIR.get(base)
    if src is None:
        return None
    parts = [HERE, src, "results1"] + ([sub] if sub else [])
    sweep = (f"topk_{int(sweep_val)}" if TOPK
             else "density_" + ("%g" % sweep_val).replace(".", "_"))
    cands = glob.glob(os.path.join(*parts, dataset, sweep, "best_lam_*"))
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


def main():
    methods = METHODS if GLASSO else METHODS_COEXP
    rows = []
    for path in glob.glob(os.path.join(PARTIALS, "*.csv")):
        try:
            df = pd.read_csv(path)
        except Exception:
            continue
        if SWEEP_COL not in df.columns or "lam" not in df.columns:
            continue
        if TOPK:
            df = df[df["top_k"].notna()]
        else:
            df = df[df["top_k"].isna()] if "top_k" in df.columns else df
        for _, r in df.iterrows():
            if r["method"] not in methods:
                continue
            d = run_dir(r["method"], r["dataset"], r[SWEEP_COL], r["lam"])
            if d is None:
                continue
            csv = os.path.join(d, "all_edges.csv")
            if not os.path.exists(csv):
                continue
            edges = pd.read_csv(csv, usecols=[0, 1])
            n_genes = len(set(edges.iloc[:, 0]) | set(edges.iloc[:, 1]))
            rows.append({"dataset": r["dataset"], "method": r["method"],
                         SWEEP_COL: r[SWEEP_COL], "n_edges": len(edges),
                         "n_footprint": n_genes,
                         "target_density": r.get("target_density", np.nan)})

    if not rows:
        raise SystemExit("no runs resolved — check the partials and result trees")
    long = (pd.DataFrame(rows)
            .drop_duplicates(subset=["dataset", "method", SWEEP_COL], keep="last")
            .sort_values(["dataset", SWEEP_COL, "method"]))

    by_pair = {k: dict(zip(g["target_density"], g["n_edges"]))
               for k, g in long.groupby(["dataset", "method"])}
    long["n_universe"] = [
        method_universe(d, m, by_pair.get((d, m), {}))
        for d, m in zip(long["dataset"], long["method"])]
    long = long[["dataset", "method", SWEEP_COL, "n_universe", "n_edges",
                 "n_footprint"]]
    os.makedirs(OUTDIR, exist_ok=True)
    tag = "_glasso" if GLASSO else ""
    out_long = os.path.join(OUTDIR, f"edge_counts{tag}.csv")
    long.to_csv(out_long, index=False)

    order = [m for m in methods if m in set(long.method)]

    def stat(col, how):
        return (long.pivot_table(index="method", columns=SWEEP_COL, values=col,
                                 aggfunc=how).reindex(order))

    wide = pd.DataFrame(index=order)
    wide["n_datasets"] = long.groupby("method")["dataset"].nunique().reindex(order)
    for how in ("median", "min", "max"):
        wide[f"gene_universe_{how}"] = (
            long.groupby("method")["n_universe"].agg(how).reindex(order))
    for how in ("median", "min", "max"):
        s = stat("n_edges", how)
        for c in s.columns:
            wide[f"edges@{c:g}_{how}"] = s[c]
    out_piv = os.path.join(OUTDIR, f"edge_counts_by_method{tag}.csv")
    wide.to_csv(out_piv)

    def fmt(med, lo, hi):
        return (pd.Series(["—"] * len(med), index=med.index) if med.isna().all()
                else med.combine(lo, lambda m, l: m).astype(object).where(med.isna(), [
                    f"{m:,.0f} [{l:,.0f}–{h:,.0f}]" if pd.notna(m) else "—"
                    for m, l, h in zip(med, lo, hi)]))

    show = pd.DataFrame(index=order)
    show["n_ds"] = wide["n_datasets"]
    show["gene universe"] = fmt(wide["gene_universe_median"],
                                wide["gene_universe_min"], wide["gene_universe_max"])
    med, lo, hi = stat("n_edges", "median"), stat("n_edges", "min"), stat("n_edges", "max")
    for c in med.columns:
        show[f"edges @ {c:g}"] = fmt(med[c], lo[c], hi[c])

    label = "top_k" if TOPK else "target density"
    arm = "glasso" if GLASSO else "coexpression"
    print(f"\n=== Gene universe and realized edge count per method "
          f"({arm} arm; {label} columns) ===")
    print("cells are median [min–max] across datasets; gene universe = "
          "|method vocab ∩ dataset HVG list|, the p the density is computed on")
    print(show.to_string())

    fmed, flo, fhi = (stat("n_footprint", "median"), stat("n_footprint", "min"),
                      stat("n_footprint", "max"))
    foot = pd.DataFrame(index=order)
    for c in fmed.columns:
        foot[f"@ {c:g}"] = fmt(fmed[c], flo[c], fhi[c])
    print(f"\n=== Genes carrying >=1 edge (footprint), median [min–max] ===")
    print(foot.to_string())

    if not TOPK and "edges@0.1_median" in wide.columns:
        col = wide["edges@0.1_median"].dropna()
        u = wide["gene_universe_median"].dropna()
        print(f"\nAt density 0.10 the edge count spans {col.max() / col.min():.1f}x "
              f"({col.idxmax()} {col.max():,.0f} vs {col.idxmin()} {col.min():,.0f}), "
              f"tracking a {u.max() / u.min():.1f}x spread in gene universe "
              f"({u.idxmax()} {u.max():,.0f} vs {u.idxmin()} {u.min():,.0f} genes).")
    print(f"\nSaved -> {os.path.relpath(out_long, HERE)}, "
          f"{os.path.relpath(out_piv, HERE)}")


if __name__ == "__main__":
    main()
