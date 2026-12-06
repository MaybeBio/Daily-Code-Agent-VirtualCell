#!/usr/bin/env python
"""Re-score existing runs against GO and DE on one fixed gene universe."""
import argparse
import math
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "scripts"))

from GNEval.go_eval import load_go_csv, evaluate_edges_with_go
from GNEval.de_eval import (load_de_reference, evaluate_edges_with_de,
                           ensure_pair_column)
import plot_go_boxplots as B

TOP_K_LIST = [50, 100, 200, 500, 1000, 2000]
# (column prefix, file) -- the same two references pert_val's GO_REFS carries
GO_REFS = [("go", "go.csv"), ("go03", "go_j03.csv")]
MIN_POSITIVES = 10          # printed-summary floor only; the CSV keeps every row


def set_arm(topk, subsample=None):
    """Point the shared helpers at one arm."""
    B.TOPK = topk
    B.SUBSAMPLE_TAG = subsample or None
    B.RESULTS = os.path.join(HERE, "results", "topk" if topk else "", subsample or "")
    B.SWEEP_COL = "top_k" if topk else "target_density"


def universe_of(dataset):
    """The response universe the run used -- the same list pert_val fed the GRN."""
    path = os.path.join(HERE, "data", dataset, "sceptre_input", "response_ids.txt")
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return [ln.strip() for ln in fh if ln.strip()]


def methodspace_go_or(run_dir_path, suffix=""):
    """The all-edges Fisher OR this run already published, on its OWN gene space."""
    path = os.path.join(run_dir_path, f"go_evaluation{suffix}_per_k.csv")
    if not os.path.exists(path):
        return np.nan
    df = pd.read_csv(path)
    if df.empty:
        return np.nan
    return float(df.loc[df["K"].idxmax(), "fisher_odds_ratio"])


def genes_covered(run_dir_path):
    """Number of input genes for a run, from its stored GO table."""
    path = os.path.join(run_dir_path, "go_evaluation_per_k.csv")
    if not os.path.exists(path):
        return np.nan
    df = pd.read_csv(path)
    df = df[(df["overlap"] > 0) & (df["recall@K"] > 0) & (df["fisher_odds_ratio"] > 0)]
    ests = []
    for _, r in df.iterrows():
        a, K, odds = r["overlap"], r["K"], r["fisher_odds_ratio"]
        b, c = K - a, a / r["recall@K"] - a
        if b <= 0 or c <= 0:
            continue
        ests.append((1 + math.sqrt(1 + 8 * (odds * b * c / a + K + c))) / 2)
    return float(np.median(ests)) if ests else np.nan


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--topk", action="store_true")
    ap.add_argument("--datasets", default="", help="comma-separated subset")
    ap.add_argument("--subsample", default="",
                    help="score a subsample ladder rung instead of the main arm "
                         "(e.g. ctrl1000); reads results/[topk/]<tag>/")
    args = ap.parse_args()

    set_arm(args.topk, args.subsample)
    out = os.path.join(B.RESULTS, "fixed_universe_summary.csv")
    os.makedirs(B.RESULTS, exist_ok=True)

    d = B.summary_table()
    d = d[d["de_test"] == "sceptre"]
    wanted = [x.strip() for x in args.datasets.split(",") if x.strip()]
    if wanted:
        d = d[d["dataset"].isin(wanted)]
    sweep = B.SWEEP_COL
    print(f"{len(d)} runs to score ({d['dataset'].nunique()} datasets, "
          f"{d['method'].nunique()} methods, arm={'top-K' if args.topk else 'density'})")

    rows, t0 = [], time.time()
    for dataset, block in d.groupby("dataset"):
        genes = universe_of(dataset)
        if genes is None:
            print(f"  [{dataset}] no response_ids.txt; skipped")
            continue
        de_csv = os.path.join(HERE, "data", dataset, "sceptre_de.csv")
        de_pairs, regulators, n_testable = load_de_reference(de_csv, genes)
        if de_pairs is None:
            print(f"  [{dataset}] no sceptre_de.csv; skipped")
            continue
        go_refs = {}
        for prefix, fname in GO_REFS:
            gp = os.path.join(HERE, "data", dataset, fname)
            if os.path.exists(gp):
                go_refs[prefix] = load_go_csv(gp)[1]
        print(f"  [{dataset}] |G|={len(genes)} |R|={len(regulators)} "
              f"DE pairs={len(de_pairs):,} testable pairs={n_testable:,} "
              f"({n_testable / (len(genes) * (len(genes) - 1) / 2):.1%} of all)"
              f"  GO refs: {sorted(go_refs)}", flush=True)

        for _, r in block.iterrows():
            rd = B.run_dir(r["method"], dataset, r[sweep], r["lam"])
            path = os.path.join(rd, "all_edges.csv") if rd else None
            base = {"dataset": dataset, "method": r["method"], "de_test": "sceptre",
                    sweep: r[sweep], "lam": r["lam"],
                    "n_de_pairs": len(de_pairs), "n_testable_pairs": n_testable,
                    "n_regulators_ref": len(regulators)}
            if not path or not os.path.exists(path):
                rows.append({**base, "missing_run": True})
                continue
            edges = pd.read_csv(path)
            res = evaluate_edges_with_de(edges, de_pairs, regulators, n_testable,
                                         genes, top_k_list=TOP_K_LIST)
            a = res["all_edges_results"]

            go_edges = ensure_pair_column(edges)
            go_cols = {}
            for prefix, go_pairs in go_refs.items():
                tk = [k for k in TOP_K_LIST if k <= len(go_edges)]
                g = evaluate_edges_with_go(all_edges=go_edges, go_pairs=go_pairs,
                                           gene_names=genes, top_k_list=tk)
                ga = g["all_edges_results"]
                go_cols.update({
                    f"{prefix}_or": ga["fisher_odds_ratio"],
                    f"{prefix}_fisher_p": ga["fisher_p_value"],
                    f"{prefix}_precision_all_edges": ga["precision@K"],
                    f"{prefix}_auroc": g["auroc"], f"{prefix}_auroc_p": g["auroc_p_value"],
                    f"{prefix}_auprc": g["auprc"],
                    f"{prefix}_auprc_fold": g["auprc_fold_over_random"],
                    f"{prefix}_overlap": ga["overlap"],
                    f"{prefix}_n_ref_pairs": g["total_go_pairs_in_universe"],
                })
            # what the deck published for this cell, on the METHOD's own gene space
            go_cols["go_or_methodspace"] = methodspace_go_or(rd)
            go_cols["go03_or_methodspace"] = methodspace_go_or(rd, "_go03")

            rows.append({
                **go_cols,
                **base, "missing_run": False,
                "n_edges": len(edges), "n_edges_testable": res["n_edges_testable"],
                "n_positive_in_edges": res["n_positive_in_edges"],
                "de_auroc": res["auroc"], "de_auroc_p": res["auroc_p_value"],
                "de_auprc": res["auprc"], "de_auprc_fold": res["auprc_fold_over_random"],
                "de_baseline_auprc": res["baseline_auprc"],
                "de_precision_all_edges": a["precision@K"],
                "de_recall_all_edges": a["recall@K"],
                "de_fisher_or": a["fisher_odds_ratio"],
                "de_fisher_p": a["fisher_p_value"],
                "n_genes_covered": genes_covered(rd),
                "n_genes_universe": len(genes),
            })

    df = pd.DataFrame(rows)
    df.to_csv(out, index=False)
    print(f"\nwrote {out}  ({len(df)} rows, {time.time() - t0:.0f}s)")

    miss = int(df.get("missing_run", pd.Series(dtype=bool)).sum())
    if miss:
        print(f"{miss} run(s) had no all_edges.csv and are recorded with missing_run=True")
    ok = df[(~df.get("missing_run", False).astype(bool))
            & (df["n_positive_in_edges"] >= MIN_POSITIVES)]
    print(f"{len(ok)} of {len(df)} rows clear the >= {MIN_POSITIVES}-positive floor")
    if len(ok):
        print("\nper-dataset medians over methods (rows clearing the floor):")
        print(ok.groupby("dataset")[["de_auroc", "de_fisher_or", "de_precision_all_edges",
                                     "n_positive_in_edges"]]
              .median().round(3).to_string())
    have = df[df.get("go_or_methodspace", pd.Series(dtype=float)).notna()
              & df.get("go_or", pd.Series(dtype=float)).notna()]
    if len(have):
        ratio = have["go_or_methodspace"] / have["go_or"]
        print(f"\nGO odds ratio, method gene space vs fixed universe "
              f"({len(have)} cells): median {ratio.median():.2f}x, "
              f"range {ratio.min():.2f}-{ratio.max():.2f}x")


if __name__ == "__main__":
    main()
