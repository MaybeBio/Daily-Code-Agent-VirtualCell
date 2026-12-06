"""Common response from the panel's own targets vs from every target a screen has.

stage71's c is each donor screen's mean over ALL its targets (thousands, most of
them silent knockdowns in a genome-wide screen). The truth's common response is
the mean over the panel's 300 targets, which are chosen and mostly respond. This
compares, by correlation with each harness truth's common DE response (as
stage72): c_all; c_panel, each donor's mean over the panel targets it measured;
and the two blended.

    python -m src.stage74_panel_common
"""
import numpy as np, polars as pl
from src.stage57_h1_bench import pool

SCREENS = ["gwps", "hct116", "hek293t", "hepg2", "jurkat", "rpe1", "cd4", "h1", "hipsci", "kolf_hipsci"]
TRUTHS = {"h1": ("h1_run_h1_bsh4s030ds3_e11", "h1"), "jurkat": ("jurkat_run_le30_ds3b_e11", "jurkat"),
          "hepg2": ("hepg2_run_h2_ds3b_e11", "hepg2")}


def donor_means(targets, line):
    out = {}
    for s in SCREENS:
        if s == line:
            continue
        P, G, L = pool(s)
        rows = [i for i, p in enumerate(P) if p in targets]
        out[s] = (G, np.nanmean(L, 0), np.nanmean(L[rows], 0) if len(rows) >= 20 else None, len(rows))
    return out


def combine(genes, D, which):
    num = np.zeros(len(genes)); den = np.zeros(len(genes))
    gi = {g: i for i, g in enumerate(genes)}
    for s, (G, ca, cp, n) in D.items():
        v = ca if which == "all" else cp
        if v is None:
            continue
        idx = np.array([gi.get(g, -1) for g in G]); m = (idx >= 0) & np.isfinite(v)
        num[idx[m]] += v[m]; den[idx[m]] += 1
    return np.where(den > 0, num / np.maximum(den, 1), np.nan)


for name, (run, line) in TRUTHS.items():
    r = pl.read_parquet(f"data/proc/ce2/{run}/de_real.parquet").filter(pl.col("target") != pl.col("feature"))
    targets = set(r["target"].unique().to_list())
    t = r.group_by("feature").agg(pl.col("log2_fold_change").filter(pl.col("log2_fold_change").is_finite()).mean())
    genes = t["feature"].to_list(); y = t["log2_fold_change"].to_numpy()
    D = donor_means(targets, line)
    ca, cp = combine(genes, D, "all"), combine(genes, D, "panel")
    cov = {s: v[3] for s, v in D.items()}
    print(f"== {name}: {len(targets)} targets; panel coverage {cov}")
    for lab, x in [("c_all", ca), ("c_panel", cp), ("blend", np.nanmean([ca, cp], 0))]:
        ok = np.isfinite(x) & np.isfinite(y)
        print(f"   {lab:8s} r {np.corrcoef(x[ok], y[ok])[0,1]:+.3f}  slope {np.polyfit(x[ok], y[ok], 1)[0]:.2f}  sd {np.nanstd(x):.4f}")
