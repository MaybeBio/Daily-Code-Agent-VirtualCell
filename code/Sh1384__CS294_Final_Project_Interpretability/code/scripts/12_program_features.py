"""Program-linked features for any run (generic version of the tier-2 'program' block of 08_report.py).

For each of the 29 a-priori programs, tier 2 steers the feature whose activity correlates best (within
condition, train cells) with that program's measured gene-set score. Here: is the targeted program the one
that rises in the model's expression readout?  on_z = gene-set z of the steering-induced change for the
targeted program; rank = its rank among all programs (1 = most increased). Two-fold alpha selection.
    PYTHONPATH=src python scripts/12_program_features.py --run tcell_uce [--tag _native]
"""
import argparse
import glob
import re

import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--tag", default="")
p.add_argument("--root", default="results")
a = p.parse_args()

rows = []
for f in sorted(glob.glob(f"{a.root}/eval/{a.run}/L*_token{a.tag}_tier2_all.parquet")):
    d = pd.read_parquet(f).reset_index(drop=True)
    d = d[d["kind"] == "program"]
    L = int(re.search(r"/L(\d+)_", f).group(1))
    for sel, rep, fold in (("val", "test", "A"), ("test", "val", "B")):
        s = d[d["split"] == sel]
        best = s.loc[s.groupby("name")["composite"].idxmax(), ["name", "alpha"]]
        r = d[d["split"] == rep].merge(best, on=["name", "alpha"])
        pz = [c for c in r.columns if c.startswith("pz_")]
        for _, x in r.iterrows():
            on = x.get(f"pz_{x['program']}", np.nan)
            others = np.array([x[c] for c in pz if c != f"pz_{x['program']}" and np.isfinite(x[c])])
            rows.append(dict(layer=L, method=str(x["dict"]).split("_")[0], program=x["program"], fold=fold,
                             readout=x.get("readout", "decoder"), on_z=on, off_mean_z=others.mean() if len(others) else np.nan,
                             rank=1 + int((others > on).sum()) if np.isfinite(on) else np.nan, E=x["E"], S=x["S"]))
pr = pd.DataFrame(rows)
stem = f"{a.root}/report/{a.run}{a.tag}_program_features"
pr.to_csv(f"{stem}.csv", index=False)
pm = pr.groupby(["layer", "method", "program"])[["on_z", "off_mean_z", "rank"]].mean().reset_index()
summ = pm.groupby(["layer", "method"]).agg(n_programs=("on_z", "count"), frac_on_z_gt2=("on_z", lambda x: float((x > 2).mean())),
                                           median_rank=("rank", "median"), mean_on_z=("on_z", "mean"),
                                           mean_off_z=("off_mean_z", "mean")).round(2).reset_index()
summ["readout"] = ",".join(sorted(pr["readout"].astype(str).unique()))
summ.to_csv(f"{stem}_summary.csv", index=False)
pd.set_option("display.width", 220)
print(summ.to_string(index=False))
