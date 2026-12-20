"""Paired equivalence vs scVI for the CosMx scGPT / scGPT-spatial raw-count reruns (scgpt_cosmx_v2).
The older extra_tests/cosmx equivalence row for scGPT used the superseded embedding (built from the
log-normalised layer), so it is recomputed here with the same recipe as within_type_tests.py:
per-cell within-type JS difference, 1,000 bootstrap resamples of cells, 95% percentile interval, margin 0.01.
"""
from pathlib import Path
import numpy as np, pandas as pd
R = Path(__file__).resolve().parents[1] / "results"      # code/results
old = np.load(R / "extra_tests/cosmx/percell_within_k30.npz")
new = np.load(R / "new_models/scgpt_cosmx_v2/cosmx/extra1/percell_within_k30.npz")
assert np.allclose(old["scVI"], new["scVI"], equal_nan=True), "scVI per-cell values differ between runs"
rng = np.random.default_rng(0); rows = []
for m in ("scGPT", "scGPT-spatial"):
    d = (new[m] - new["scVI"]).astype(float); d = d[np.isfinite(d)]
    boots = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(1000)])
    lo, hi = np.percentile(boots, [2.5, 97.5])
    verdict = "equal" if -0.01 < lo and hi < 0.01 else ("worse" if lo > 0 else "better")
    rows.append(dict(dataset="cosmx", method=m, diff=d.mean(), lo=lo, hi=hi, verdict=verdict, n=len(d)))
out = pd.DataFrame(rows); out.to_csv(R / "new_models" / "scgpt_cosmx_v2" / "equivalence_cosmx_scgpt_v2.csv", index=False); print(out)
