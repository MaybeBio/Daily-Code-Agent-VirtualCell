"""Aggregate tier-1 evaluation tables across layers into method-level summaries.
SAE results are averaged over seeds (mean and sd); random controls over draws."""
import argparse
import glob
import os
import re

import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--level", default="token")
p.add_argument("--tag", default="")
p.add_argument("--root", default="results")
a = p.parse_args()

METRICS = ["composite", "composite_ESV_ridge", "E", "S", "V", "alpha", "probe_frac_target", "axis_shift", "off_axis", "selectivity",
           "nn_group_match", "knn_frac_target", "fid_spearman", "fid_auroc_up", "fidm_spearman", "ind_spearman",
           "ind_auroc_up", "prog_spearman", "co_program_recall", "co_program_meanz", "off_program_absz",
           "cos_diffmeans"]


def label(name):
    if ":" not in name:
        return name
    d, k = name.split(":", 1)
    k = "control" if d.startswith("random") else k
    return f"{d.split('_s')[0] if d.startswith('sae') else d}:{k}" if k != "control" else d


rows = []
for f in sorted(glob.glob(f"{a.root}/eval/{a.run}/L*_{a.level}{a.tag}_tier1_selected.parquet")):
    L = int(re.search(r"/L(\d+)_", f).group(1))
    d = pd.read_parquet(f)
    d["layer"] = L
    d["method"] = d["name"].map(label)
    rows.append(d)
df = pd.concat(rows)
ms = [m for m in METRICS if m in df]
g = df.groupby(["layer", "method"])[ms]
summ = g.mean().join(g.std().add_suffix("_sd")).join(g.size().rename("n")).reset_index()
out = f"{a.root}/summary/{a.run}"
os.makedirs(out, exist_ok=True)
summ.to_csv(f"{out}/tier1_{a.level}{a.tag}_by_layer.csv", index=False)
df.to_parquet(f"{out}/tier1_{a.level}{a.tag}_selected_all.parquet")
pd.set_option("display.width", 250)
if "composite_def" in df:  # written by 05: hmean(E,S,V) with a model decoder, hmean(E,S) without (V then = ridge probe)
    print("composite definition:", sorted(df["composite_def"].dropna().unique()),
          "| expression readout:", sorted(df["readout"].dropna().unique()))
show = ["method", "n", "alpha", "composite", "composite_sd", "composite_ESV_ridge", "E", "S", "V", "probe_frac_target", "axis_shift", "selectivity",
        "ind_spearman", "co_program_recall", "off_program_absz", "cos_diffmeans"]
for L, s in summ.groupby("layer"):
    print(f"\n=== layer {L} (test split, alpha chosen on val)")
    print(s[[c for c in show if c in s]].sort_values("composite", ascending=False).round(3).to_string(index=False))
piv = summ.pivot(index="method", columns="layer", values="composite").round(3)
print("\n=== composite by layer\n", piv.to_string())
