"""Tier-2 (individual features) summary for one run: does a feature's association with the state predict its
steering effect?  Standalone copy of the tier-2 block of scripts/08_report.py (which is hard-wired to tcell_scgpt).
Writes results/report/<run>_tier2_features.csv and <run>_tier2_association_vs_control.csv (same columns).
    PYTHONPATH=src python scripts/tier2_table.py --run tcell_transcriptformer
"""
import argparse
import glob
import os
import re

import pandas as pd
from scipy import stats

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--root", default="results")
p.add_argument("--tag", default="", help="suffix of the steering/eval run (e.g. _native); default \"\" = unchanged")
a = p.parse_args()
ROOT, OUT, run = a.root, f"{a.root}/report", a.run


def two_fold(df):
    out = []
    for sel, rep, fold in (("val", "test", "A"), ("test", "val", "B")):
        s = df[df["split"] == sel]
        keys = ["layer", "name"]
        best = s.loc[s.groupby(keys)["composite"].idxmax(), keys + ["alpha"]]
        r = df[df["split"] == rep].merge(best, on=keys + ["alpha"])
        r["fold"] = fold
        out.append(r)
    return pd.concat(out)


rows = []
for f in sorted(glob.glob(f"{ROOT}/eval/{run}/L*_token{a.tag}_tier2_all.parquet")):
    d = pd.read_parquet(f)
    d["layer"] = int(re.search(r"/L(\d+)_", f).group(1))
    rows.append(d)
d2 = pd.concat(rows, ignore_index=True)
d2["method"] = d2["dict"].str.split("_").str[0]
feats = []
for f in glob.glob(f"{ROOT}/dicts/{run}/L*_token/*.features.parquet"):
    ft = pd.read_parquet(f)
    ft["layer"] = int(re.search(r"/L(\d+)_", f).group(1))
    ft["dict"] = os.path.basename(f).split(".")[0]
    feats.append(ft[["layer", "dict", "feature", "auroc_eff", "cohen_d", "mlog10p_enrich", "n_sets_sig",
                     "best_rho_within", "frac_active"]])
feats = pd.concat(feats)
t2 = two_fold(d2[d2["kind"].isin(["top", "random"])])
per = t2.groupby(["layer", "name", "dict", "feature", "kind", "method"])[
    ["composite", "E", "S", "V", "axis_shift", "probe_frac_target"]].mean().reset_index()
per = per.merge(feats, on=["layer", "dict", "feature"], how="left")
per["abs_d"] = per["cohen_d"].abs()
per.to_csv(f"{OUT}/{run}{a.tag}_tier2_features.csv", index=False)
rows = []
for (L, mth), g in per.groupby(["layer", "method"]):
    for x in ("auroc_eff", "abs_d", "mlog10p_enrich", "n_sets_sig"):
        for yv in ("E", "composite"):
            if g[x].nunique() > 2:
                rho, pv = stats.spearmanr(g[x], g[yv])
                rows.append(dict(layer=L, method=mth, predictor=x, outcome=yv, rho=rho, p=pv, n=len(g)))
assoc = pd.DataFrame(rows)
assoc.to_csv(f"{OUT}/{run}{a.tag}_tier2_association_vs_control.csv", index=False)
pd.set_option("display.width", 250)
print("Spearman(predictor, E) per layer x method:")
print(assoc[assoc.outcome == "E"].pivot_table(index=["layer", "method", "n"], columns="predictor", values="rho").round(2).to_string())
print("\nE by kind (two-fold mean per feature):")
print(per.groupby(["layer", "method", "kind"])["E"].describe()[["count", "mean", "min", "50%", "max"]].round(3).to_string())
print("\nauroc_eff by kind:")
print(per.groupby(["layer", "method", "kind"])["auroc_eff"].describe()[["count", "min", "50%", "max"]].round(3).to_string())
hi = per[per["auroc_eff"] > 0.99]
print("\nE among features with AUROC > 0.99:")
print(hi.groupby(["layer", "method"])["E"].describe().round(3).to_string())
prog = two_fold(d2[d2["kind"] == "program"])
if len(prog):
    print("\nprogram-linked features: E (two-fold mean) summary per layer x method")
    print(prog.groupby(["layer", "method", "name"])["E"].mean().groupby(["layer", "method"]).describe()[["count", "mean", "max"]].round(3).to_string())
if a.tag and len(prog) and any(c.startswith("pz_") for c in prog):
    # tagged runs with an expression readout: does steering a program-linked feature move ITS program?
    # own_z = program z-score (vs expression-matched random gene sets) of the feature's own program; rank = rank of
    # the own program among all programs' z for that feature (1 = most up-regulated); two-fold mean.
    pzc = [c for c in prog if c.startswith("pz_")]
    pm = prog.groupby(["layer", "method", "name", "program"])[pzc + ["E", "V"]].mean().reset_index()
    pm["own_z"] = [r[f"pz_{r['program']}"] if f"pz_{r['program']}" in pm else float("nan") for _, r in pm.iterrows()]
    pm["own_rank"] = [(r[pzc].astype(float) > r["own_z"]).sum() + 1 for _, r in pm.iterrows()]
    pm["mean_other_z"] = [r[[c for c in pzc if c != f"pz_{r['program']}"]].astype(float).mean() for _, r in pm.iterrows()]
    pm[["layer", "method", "name", "program", "E", "V", "own_z", "own_rank", "mean_other_z"]].to_csv(
        f"{OUT}/{run}{a.tag}_tier2_program_features.csv", index=False)
    g = pm.groupby(["layer", "method"])
    summ = pd.DataFrame(dict(n=g.size(), median_own_z=g["own_z"].median(), frac_own_z_gt2=g["own_z"].apply(lambda x: (x > 2).mean()),
                             frac_own_rank_top3=g["own_rank"].apply(lambda x: (x <= 3).mean()),
                             median_own_rank=g["own_rank"].median(), median_other_z=g["mean_other_z"].median(),
                             n_programs=len(pzc)))
    print("\nprogram-linked features, native readout: z-score of the feature's OWN program (two-fold mean)")
    print(summ.round(2).to_string())
