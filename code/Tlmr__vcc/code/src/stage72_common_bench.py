"""Which estimate of the common response transfers? Proxy bench on three held-out truths.

Truth common response: mean over targets of the reference's own DE log2FC (cell-eval2 de_real
table of a harness run), own target gene left out. Predictors: per-screen uncentred mean
response (bulk_profiles, mean over each screen's targets), combined over the donor screens
(truth line excluded) as mean / median / agreement-shrunk mean. Reported: Pearson r over genes
and the slope of truth on predictor (the lambda that the DE members would want, up to units).

    python -m src.stage72_common_bench
"""
import numpy as np, polars as pl
from src.stage57_h1_bench import pool

SCREENS = ["gwps", "hct116", "hek293t", "hepg2", "jurkat", "rpe1", "cd4", "h1", "hipsci", "kolf_hipsci"]
TRUTHS = {"h1": ("h1_run_h1_bsh4s030ds3_e11", "h1"), "jurkat": ("jurkat_run_le30_ds3b_e11", "jurkat"),
          "hepg2": ("hepg2_run_h2_ds3b_e11", "hepg2")}

means = {}
for s in SCREENS:
    P, G, L = pool(s)
    means[s] = dict(zip(G, np.nanmean(L, 0)))

for name, (run, line) in TRUTHS.items():
    r = pl.read_parquet(f"data/proc/ce2/{run}/de_real.parquet").filter(pl.col("target") != pl.col("feature"))
    t = r.group_by("feature").agg(pl.col("log2_fold_change").filter(pl.col("log2_fold_change").is_finite()).mean())
    genes = t["feature"].to_list(); y = t["log2_fold_change"].to_numpy()
    donors = [s for s in SCREENS if s != line]
    M = np.array([[means[s].get(g, np.nan) for g in genes] for s in donors])
    print(f"== {name}: {len(genes)} genes")
    for s, row in zip(donors, M):
        ok = np.isfinite(row) & np.isfinite(y)
        print(f"   {s:12s} r {np.corrcoef(row[ok], y[ok])[0,1]:+.3f}")
    n = np.isfinite(M).sum(0)
    mu = np.nanmean(M, 0); med = np.nanmedian(M, 0); v = np.nanvar(M, 0, ddof=1)
    zs = np.nanmean(M / np.nanstd(M, 1, keepdims=True), 0)
    for k in [None, 1, 4]:
        x = mu if k is None else mu * mu * mu / (mu * mu + k * np.nanmedian(v) / n)
        ok = np.isfinite(x) & np.isfinite(y)
        print(f"   mean{'' if k is None else f' shrunk k{k}':10s} r {np.corrcoef(x[ok], y[ok])[0,1]:+.3f}  slope {np.polyfit(x[ok], y[ok], 1)[0]:.2f}")
    for lab, x in [("median", med), ("z-mean", zs)]:
        ok = np.isfinite(x) & np.isfinite(y)
        print(f"   {lab:14s} r {np.corrcoef(x[ok], y[ok])[0,1]:+.3f}")
