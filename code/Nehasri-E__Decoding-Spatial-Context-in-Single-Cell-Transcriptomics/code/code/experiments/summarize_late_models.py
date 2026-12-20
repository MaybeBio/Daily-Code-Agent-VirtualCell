"""One table for the models added last: Geneformer, STAGATE, GraphST, and Novae/CellPLM on Xenium/CosMx.
Reads results/new_models/<tag>/<dataset>/ (written by run_experiments.sh (stage late_models), same scripts as all other models)
and writes results/new_models/summary.csv, plus equivalence.csv (paired within-type vs scVI, 0.01 margin)."""
from pathlib import Path
import numpy as np, pandas as pd
R = Path(__file__).resolve().parents[1] / "results/new_models"
rng = np.random.default_rng(0); MARGIN = 0.01
wavg = lambda d, c, w="n": float(np.average(d[c], weights=d[w]))
rows, eq = [], []
for tag in sorted(p.name for p in R.iterdir() if p.is_dir()):
    for ds in ["merfish", "xenium", "cosmx"]:
        D = R / tag / ds
        if not (D / "core/main_k30.csv").exists(): continue
        core = pd.read_csv(D / "core/main_k30.csv")
        wt = pd.read_csv(D / "core/within_type.csv")
        models = [m for m in core.method.unique() if m not in ("PCA-HVG", "scVI", "Positive control", "Random", "Oracle (type only)") and "(64-d)" not in m]
        nb = pd.read_csv(D / "extra2/neighbours_added.csv") if (D / "extra2/neighbours_added.csv").exists() else None
        ts = pd.read_csv(D / "extra2/two_section.csv") if (D / "extra2/two_section.csv").exists() else None
        di = pd.read_csv(D / "extra3/lookalike_distance.csv") if (D / "extra3/lookalike_distance.csv").exists() else None
        ni = pd.read_csv(D / "extra3/niche_prediction.csv") if (D / "extra3/niche_prediction.csv").exists() else None
        n30 = pd.read_csv(D / "extra3/niche_prediction_dim30.csv") if (D / "extra3/niche_prediction_dim30.csv").exists() else None
        for m in models + ["scVI", "PCA-HVG"]:
            c = core[core.method == m]; nc = "n_cells" if "n_cells" in c else ("n" if "n" in c else None)
            r = dict(tag=tag, dataset=ds, method=m)
            for col, out in [("js_mean", "plain_js"), ("same_type_share", "same_type"), ("f1_at_k", "real_nbr")]:
                if col in c: r[out] = wavg(c, col, nc) if nc else c[col].mean()
            w = wt[wt.method == m]; r["within_js"] = wavg(w, "js_within_type") if len(w) else np.nan
            f = D / f"covet_{m}/summary_by_k.csv"
            if f.exists():
                s = pd.read_csv(f); s = s[(s.k == 30) & (s.method == m)]; r["covet"] = wavg(s, "covet_mean", "n_index_cells")
            if nb is not None:
                x = nb[nb.method == m + " + neighbours"]; r["within_js_plus_nbrs"] = wavg(x, "within_js") if len(x) else np.nan
            if ts is not None:
                x = ts[ts.method == m]; r["two_section_js"] = wavg(x, "js") if len(x) else np.nan
            if di is not None:
                x = di[di.method == m]; r["distance_ratio"] = wavg(x, "dist_ratio") if len(x) else np.nan
            if ni is not None:
                x = ni[ni.method == m]; r["niche_acc"] = float(x.acc.iloc[0]) if len(x) else np.nan
            if n30 is not None:
                x = n30[n30.method == m]; r["niche_acc_30d"] = float(x.acc.iloc[0]) if len(x) else np.nan
            rows.append(r)
        f = D / "extra1/percell_within_k30.npz"
        if f.exists():
            d = np.load(f, allow_pickle=True); ref = d["scVI"]
            for m in models:
                k = m.replace(" ", "_")
                if k not in d.files: continue
                diff = d[k] - ref
                b = np.array([diff[rng.integers(0, len(diff), len(diff))].mean() for _ in range(1000)]); lo, hi = np.quantile(b, [.025, .975])
                v = "equal" if -MARGIN < lo and hi < MARGIN else "worse" if lo >= MARGIN else "better" if hi <= -MARGIN else "unclear"
                eq.append(dict(tag=tag, dataset=ds, method=m, mean_model=d[k].mean(), mean_scVI=ref.mean(), diff=diff.mean(), lo=lo, hi=hi, verdict=v))
pd.DataFrame(rows).to_csv(R / "summary.csv", index=False); pd.DataFrame(eq).to_csv(R / "equivalence.csv", index=False)
print(pd.DataFrame(rows).round(3).to_string()); print(pd.DataFrame(eq).round(4).to_string())
