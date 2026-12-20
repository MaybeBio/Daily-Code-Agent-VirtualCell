"""
compare_models.py — compare several models scored by score.py on the SAME index cells.

Usage
-----
python compare_models.py --runs results/merfish/scGPT results/merfish/Nicheformer ... --out results/merfish/_comparison

Reads every run's per_cell_scores.csv.gz (headline k), keeps the cells present in all runs and writes:
  table_headline.csv   one row per model and control: mean of every metric (section-weighted)
  friedman.csv         per metric: Friedman test across the models on the same cells + Kendall's W
                       (W = 0: models rank cells the same way at random; W = 1: perfectly consistent ranking)
  pairwise.csv         per metric and model pair: mean difference, Wilcoxon p (Holm-corrected), rank-biserial r
Controls (type-only oracle, random, positive control) are deterministic given the dataset, so they are
taken from the first run.
"""
import argparse, itertools
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

METRICS = ["js", "kl", "emd", "sns_f1", "covet"]
CONTROLS = ["Oracle (type only)", "Random", "Positive control"]

ap = argparse.ArgumentParser()
ap.add_argument("--runs", nargs="+", required=True, help="out_dir of each score.py run")
ap.add_argument("--out", required=True)
args = ap.parse_args()
out = Path(args.out); out.mkdir(parents=True, exist_ok=True)

frames = []
for i, r in enumerate(args.runs):
    d = pd.read_csv(Path(r) / "per_cell_scores.csv.gz")
    if i > 0:
        d = d[~d.method.isin(CONTROLS)]
    frames.append(d)
D = pd.concat(frames, ignore_index=True)
assert D.k.nunique() == 1, "runs used different headline k"

# keep only cells scored by every method, so all comparisons are paired
n_methods = D.method.nunique()
cnt = D.groupby(["section", "cell_id"]).method.nunique()
common = cnt[cnt == n_methods].index
D = D.set_index(["section", "cell_id"]).loc[common].reset_index()
print(f"{len(common)} cells shared by {n_methods} methods")

tab = D.groupby("method")[METRICS + ["js_null"]].mean()
tab["norm_js"] = 1 - tab["js"] / tab["js_null"]
tab.drop(columns="js_null").sort_values("js").to_csv(out / "table_headline.csv")

models = [m for m in D.method.unique() if m not in CONTROLS]
wide = {met: D.pivot(index=["section", "cell_id"], columns="method", values=met) for met in METRICS}
fr, pw = [], []
for met, W in wide.items():
    ok = [m for m in models if W[m].notna().any()]          # a run made with --no_covet has no COVET
    if len(ok) < 2:
        continue
    X = W[ok].dropna()
    if len(ok) >= 3:
        s = stats.friedmanchisquare(*[X[m].to_numpy() for m in ok])
        fr.append(dict(metric=met, n_cells=len(X), n_models=len(ok), chi2=s.statistic, p_value=s.pvalue,
                       kendalls_w=s.statistic / (len(X) * (len(ok) - 1))))
    rows = []
    for a, b in itertools.combinations(ok, 2):
        d = (X[a] - X[b]).to_numpy(); nz = d[d != 0]
        r = stats.rankdata(np.abs(nz))
        rows.append(dict(metric=met, model_a=a, model_b=b, mean_diff_a_minus_b=d.mean(),
                         p_value=stats.wilcoxon(nz).pvalue if len(nz) >= 10 else np.nan,
                         rank_biserial=(r[nz > 0].sum() - r[nz < 0].sum()) / r.sum() if len(nz) else np.nan))
    p = np.array([x["p_value"] for x in rows]); order = np.argsort(p); m = len(p)
    holm = np.empty(m); run = 0.0
    for rank, j in enumerate(order):                     # Holm step-down correction
        run = max(run, min(1.0, (m - rank) * p[j])); holm[j] = run
    for x, h in zip(rows, holm):
        x["p_holm"] = h
    pw += rows
pd.DataFrame(fr).to_csv(out / "friedman.csv", index=False)
pd.DataFrame(pw).to_csv(out / "pairwise.csv", index=False)
pd.set_option("display.width", 200)
print(tab.round(4).to_string()); print(pd.DataFrame(fr).round(4).to_string(index=False))
