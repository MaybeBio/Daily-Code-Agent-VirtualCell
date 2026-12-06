#!/usr/bin/env python
"""Per-regulator edge support rate, averaged per dataset."""
import glob
import os
import re

import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOPK = "--topk" in sys.argv
SWEEP_GLOB = "topk_*" if TOPK else "density_*"
OUTDIR = os.path.join(HERE, "results", "topk" if TOPK else "")
os.makedirs(OUTDIR, exist_ok=True)
PAT = os.path.join(HERE, "*", "results1", "*", SWEEP_GLOB, "best_lam_*", "*",
                   "perturb_validation.csv")
VARIANT_SUFFIX = {"gaussianized": "+gauss", "coexpression": "+cos",
                  "coexpression_pc1": "+cos_pc1", "coexpression_gauss": "+cos_gauss"}
PAT_VARIANT = os.path.join(HERE, "*", "results1", "*", "*", SWEEP_GLOB,
                           "best_lam_*", "*", "perturb_validation.csv")

DIR2METHOD = {"UCE": "UCE_ESM"}

RAW_SCORE_SOURCES = {"CSCORE", "CSCORE_stat", "CSCORE_p", "scGPT_attn",
                     "Geneformer_attn", "scFoundation_attn", "GeneCompass_attn",
                     "scPRINT_attn", "CellOracle"}


def _discover():
    """Yield (path, source, dataset, de_test, target_density) for every result directory."""
    for p in glob.glob(PAT):
        rel = os.path.relpath(p, HERE).split(os.sep)
        if rel[2] in VARIANT_SUFFIX:      # handled by PAT_VARIANT below
            continue
        srcdir, _, dataset, dens, _lam, de_test = rel[:6]
        source = DIR2METHOD.get(srcdir, srcdir)
        yield p, source, dataset, de_test, (float(dens.replace("topk_", "")) if TOPK else
              float(dens.replace("density_", "").replace("_", ".")))
    for p in glob.glob(PAT_VARIANT):
        rel = os.path.relpath(p, HERE).split(os.sep)
        srcdir, _, variant, dataset, dens, _lam, de_test = rel[:7]
        if variant not in VARIANT_SUFFIX:   # a dataset dir at flat depth, matched by PAT
            continue
        base = DIR2METHOD.get(srcdir, srcdir)
        if variant == "coexpression" and base in RAW_SCORE_SOURCES:
            source = base + "+raw"
        else:
            source = base + VARIANT_SUFFIX[variant]
        yield p, source, dataset, de_test, (float(dens.replace("topk_", "")) if TOPK else
              float(dens.replace("density_", "").replace("_", ".")))


def main():
    rows = []
    for p, source, dataset, de_test, td in _discover():
        try:
            df = pd.read_csv(p)
        except pd.errors.EmptyDataError:
            print(f"skipping empty {p} (no testable regulators)")
            continue
        sr = pd.to_numeric(df["support_rate"], errors="coerce")  # NaN when no testable edge
        rows.append({
            "dataset": dataset,
            "source": source,
            "de_test": de_test,
            "target_density": td,
            "mean_edge_support_rate": float(sr.mean()),          # over regulators w/ testable edges
            "n_regulators_testable": int(sr.notna().sum()),
            "n_regulators_total": int(len(sr)),
        })

    summary = (pd.DataFrame(rows)
               .sort_values(["dataset", "de_test", "target_density", "source"])
               .reset_index(drop=True))
    out_long = os.path.join(OUTDIR, "edge_support_rate_summary.csv")
    summary.to_csv(out_long, index=False)
    print(f"Aggregated {len(summary)} (dataset x source x de_test x density) rows.")
    print(summary.to_string(index=False))
    print(f"\nSaved long table -> {out_long}")

    piv = summary.pivot_table(
        index=["dataset", "de_test", "target_density"],
        columns="source", values="mean_edge_support_rate")
    out_piv = os.path.join(OUTDIR, "comparison_mean_edge_support_rate.csv")
    piv.to_csv(out_piv)
    print("\n=== mean_edge_support_rate  (method x dataset/de_test/density) ===")
    print(piv.to_string())
    print(f"Saved -> {out_piv}")


if __name__ == "__main__":
    main()
