"""Seed-mean table of scored cell-eval2 runs: every member plus the unclamped mse ratio.

    python -m src.tabulate_ce2 LINE BASE_TAG TAG [TAG ...]

TAGs are the run stems without the seed suffix (e.g. le30_cis2 for
data/proc/ce2/jurkat_run_le30_cis2_e1{1,2,3}). Deltas are against BASE_TAG.
"""
import sys
import glob
import numpy as np
import pandas as pd

LINE, BASE, TAGS = sys.argv[1], sys.argv[2], sys.argv[3:]
MEMBERS = ["pds_cosine", "de_wilcoxon_lfc_nmae", "de_wilcoxon_direction_fidelity_yield_raw",
           "de_wilcoxon_direction_reach_raw", "de_wilcoxon_sig_jaccard"]
SHORT = dict(zip(MEMBERS, ["pds", "nmae", "fid", "reach", "jac"]))


def read(tag):
    rows = []
    for d in sorted(glob.glob(f"data/proc/ce2/{LINE}_run_{tag}_e1?")):
        try:
            s = pd.read_csv(f"{d}/scored.csv").set_index("metric").from_replicate
            a = pd.read_csv(f"{d}/agg_results.csv")
        except FileNotFoundError:
            continue
        r = {SHORT[m]: s[m] for m in MEMBERS}
        r["mse_ratio"] = float(a.set_index("statistic").loc["mean", "expr_mse_unbiased_capped_norm"])
        rows.append(r)
    return pd.DataFrame(rows)


base = read(BASE)
out = []
for t in [BASE] + TAGS:
    df = read(t)
    if df.empty:
        print(f"{t}: no scored runs")
        continue
    row = {"tag": t, "n": len(df)}
    for c in df.columns:
        row[c] = f"{df[c].mean():.4f} ±{df[c].std(ddof=1) if len(df) > 1 else 0:.3f}"
        if t != BASE and c in base:
            row["Δ" + c] = round(df[c].mean() - base[c].mean(), 4)
    out.append(row)
print(pd.DataFrame(out).to_string(index=False))
