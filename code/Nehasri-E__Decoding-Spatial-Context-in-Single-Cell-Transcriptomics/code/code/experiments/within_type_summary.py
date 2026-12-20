"""Summaries of within_type_tests.py output for all three datasets.

Writes into results/extra_tests/:
  equivalence.csv   paired within-type difference (model - scVI) per dataset, cells pooled over sections,
                    95% bootstrap CI and a TOST-style verdict against the 0.01 margin fixed in advance:
                    "equal" if the whole CI lies inside (-0.01, +0.01), "worse"/"better" if the whole CI lies
                    beyond it, "unclear" otherwise.
  per_type.csv      within-type JS per cell type and model; and for each type, model - scVI.
  k_robust.csv      within-type JS at k = 10, 30, 50 (cell-weighted over sections).
  sensitivity_summary.csv  spike-in curve (cell-weighted over sections) + the smallest spike the tests detect.
"""
from pathlib import Path
import numpy as np, pandas as pd

R = Path(__file__).resolve().parents[1] / "results/extra_tests"
rng = np.random.default_rng(0)
MARGIN = 0.01
eq_rows, type_rows, k_rows, s_rows = [], [], [], []
for ds in ["merfish", "xenium", "cosmx"]:
    f = R / ds / "percell_within_k30.npz"
    if not f.exists():
        continue
    d = np.load(f, allow_pickle=True)
    lab, sec = d["__label"], d["__section"]
    models = [m for m in d.files if not m.startswith("__")]
    ref = d["scVI"]
    for m in models:
        if m == "scVI":
            continue
        diff = d[m] - ref
        boots = np.array([diff[rng.integers(0, len(diff), len(diff))].mean() for _ in range(1000)])
        lo, hi = np.quantile(boots, [0.025, 0.975])
        verdict = ("equal" if -MARGIN < lo and hi < MARGIN else "worse" if lo >= MARGIN else
                   "better" if hi <= -MARGIN else "unclear")
        eq_rows.append(dict(dataset=ds, method=m, mean_model=d[m].mean(), mean_scVI=ref.mean(), diff=diff.mean(),
                            lo=lo, hi=hi, verdict_vs_margin=verdict, share_cells_model_better=(diff < 0).mean()))
    for t in np.unique(lab):
        mk = lab == t
        for m in models:
            type_rows.append(dict(dataset=ds, cell_type=t, n=int(mk.sum()), method=m, js_within=d[m][mk].mean(),
                                  minus_scVI=(d[m][mk] - ref[mk]).mean()))
    w = pd.read_csv(R / ds / "within_type_k.csv")
    g = w.groupby(["method", "k"]).apply(lambda x: np.average(x.js_within_type, weights=x.n), include_groups=False)
    for (m, k), v in g.items():
        k_rows.append(dict(dataset=ds, method=m, k=k, js_within=v))
    s = pd.read_csv(R / ds / "sensitivity.csv")
    sg = s.groupby("alpha").apply(lambda x: pd.Series({c: np.average(x[c], weights=x.n) for c in ["js", "same_type", "real_nbr"]}),
                                  include_groups=False).reset_index()
    wk = w[(w.k == 30) & w.method.str.startswith("PCA + ")].copy()
    wk["alpha"] = wk.method.str.extract(r"\+ (\d+)%")[0].astype(float) / 100
    sw = wk.groupby("alpha").apply(lambda x: np.average(x.js_within_type, weights=x.n), include_groups=False)
    sg["within"] = sg.alpha.map(sw)
    sg.insert(0, "dataset", ds)
    s_rows.append(sg)

eq = pd.DataFrame(eq_rows); eq.to_csv(R / "equivalence.csv", index=False)
pt = pd.DataFrame(type_rows); pt.to_csv(R / "per_type.csv", index=False)
kr = pd.DataFrame(k_rows).pivot_table(index=["dataset", "method"], columns="k", values="js_within").reset_index()
kr.to_csv(R / "k_robust.csv", index=False)
sens = pd.concat(s_rows); sens.to_csv(R / "sensitivity_summary.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
print(eq.round(4).to_string(index=False))
print(kr.round(3).to_string(index=False))
print(sens.round(4).to_string(index=False))
big = pt[pt.n >= 500].copy()
print("\nper-type: largest model advantage over scVI (types with >= 500 cells)")
print(big[big.method != "scVI"].sort_values("minus_scVI").groupby("dataset").head(6).round(4).to_string(index=False))
