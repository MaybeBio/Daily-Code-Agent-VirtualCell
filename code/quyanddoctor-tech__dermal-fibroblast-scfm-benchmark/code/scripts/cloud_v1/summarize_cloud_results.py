#!/usr/bin/env python3
"""
Aggregate all completed cloud fine-tuning / scVI summaries under --outputs_root
into a clean comparison table (CSV + Markdown).
"""

from __future__ import annotations

import argparse
import glob
import json
import os

import pandas as pd

from common_gse163973 import FOLDS_6


def main():
    p = argparse.ArgumentParser(description="Summarize cloud 6-fold benchmark results")
    p.add_argument("--outputs_root", default="outputs", help="Root outputs directory containing summary_*.json")
    args = p.parse_args()

    jsons = sorted(glob.glob(os.path.join(args.outputs_root, "**", "summary_*.json"), recursive=True))
    if not jsons:
        print(f"No summary_*.json found under {args.outputs_root}")
        return

    rows = []
    for jp in jsons:
        with open(jp, "r", encoding="utf-8") as f:
            s = json.load(f)
        fold_map = {r["fold"]: r["macro_f1"] for r in s["per_fold"]}
        rec = {
            "method": s["method"],
            "mean_macro_f1": s["mean_fold_macro_f1"],
            "std_macro_f1": s["std_fold_macro_f1"],
            "pooled_oof_macro_f1": s["pooled_oof_metrics"]["macro_f1"],
            "mean_bal_acc": s["mean_fold_balanced_acc"],
            "mean_acc": s["mean_fold_accuracy"],
            "total_time_s": s["total_wall_seconds"],
            "peak_vram_gb": s["max_peak_vram_gb"],
        }
        for fl in FOLDS_6:
            rec[fl] = fold_map.get(fl, None)
        rows.append(rec)

    df = pd.DataFrame(rows).sort_values("mean_macro_f1", ascending=False).reset_index(drop=True)
    out_csv = os.path.join(args.outputs_root, "cloud_benchmark_summary.csv")
    out_md = os.path.join(args.outputs_root, "cloud_benchmark_summary.md")
    df.to_csv(out_csv, index=False)

    md_lines = [
        "# GSE163973 8-Class 6-Fold LODO Cloud Benchmark Summary",
        "",
        df.to_markdown(index=False) if hasattr(df, "to_markdown") else df.to_string(index=False),
        "",
    ]
    with open(out_md, "w", encoding="utf-8") as f:
        f.write("\n".join(md_lines))

    print("\n=== CLOUD BENCHMARK SUMMARY ===")
    print(df.to_string(index=False))
    print(f"\nSaved: {out_csv}")
    print(f"Saved: {out_md}")


if __name__ == "__main__":
    main()
