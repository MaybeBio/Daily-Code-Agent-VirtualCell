"""Two-fold tier-1 table for one run, written to results/report/<run>_tier1_by_layer.csv.

Standalone copy of the logic of load_all() / two_fold() / summarise() / headline() in scripts/08_report.py
(which also draws every figure of the report): fold A = alpha chosen per direction on the val donor, metrics
on the test donor; fold B = the reverse; mean over folds per direction; then mean / sd over the directions of
a method (5 SAE seeds, 6 random directions).
    PYTHONPATH=src python scripts/tier1_table.py --run tcell_transcriptformer
"""
import argparse
import glob
import re

import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--tier", type=int, default=1, help="1 (headline) or 3 (SAE-native interventions)")
p.add_argument("--level", default="token")
p.add_argument("--tag", default="")
p.add_argument("--root", default="results")
p.add_argument("--out", default=None)
a = p.parse_args()

MET = ["composite", "E", "S", "V", "alpha", "probe_frac_target", "axis_shift", "off_axis", "selectivity", "nn_group_match",
       "fid_spearman", "fid_auroc_up", "fidm_spearman", "ind_spearman", "ind_auroc_up", "prog_spearman",
       "co_program_recall", "co_program_meanz", "off_program_absz", "cos_diffmeans"]
ORDER = ["diffmeans", "probe", "pca:top1", "ica:top1", "sae:top1", "pca:combo10", "ica:combo10", "sae:combo10", "random",
         "sae:top1pos", "sae:clamp1", "sae:clamp10", "sae:clamp50"]


def label(name):
    if ":" not in name:
        return name
    d, k = name.split(":", 1)
    if d.startswith("random"):
        return "random"
    return f"{d.split('_s')[0]}:{k}"


def two_fold(df):
    out = []
    for sel, rep, fold in (("val", "test", "A"), ("test", "val", "B")):
        s = df[df["split"] == sel]
        if s.empty or df[df["split"] == rep].empty:
            continue
        keys = [k for k in ("layer", "name") if k in df]
        best = s.loc[s.groupby(keys)["composite"].idxmax(), keys + ["alpha"]]
        r = df[df["split"] == rep].merge(best, on=keys + ["alpha"])
        r["fold"] = fold
        out.append(r)
    return pd.concat(out) if out else pd.DataFrame()


def summarise(df2, by=("layer", "method"), cols=("composite", "E", "S", "V")):
    cols = [c for c in cols if c in df2]
    per_dir = df2.groupby(list(by) + ["name"])[cols].mean().reset_index()
    g = per_dir.groupby(list(by))[cols]
    return g.mean().join(g.std().add_suffix("_sd")).join(g.size().rename("n_dir")).reset_index()


rows = []
for f in sorted(glob.glob(f"{a.root}/eval/{a.run}/L*_{a.level}{a.tag}_tier{a.tier}_all.parquet")):
    d = pd.read_parquet(f)
    d["layer"] = int(re.search(r"/L(\d+)_", f).group(1))
    rows.append(d)
df = pd.concat(rows, ignore_index=True)
df["method"] = df["name"].map(label)
tf = two_fold(df)
summ = summarise(tf, cols=MET)
out = a.out or f"{a.root}/report/{a.run}_tier{a.tier}_by_layer.csv"
summ.to_csv(out, index=False)
print("layers:", sorted(df["layer"].unique()), "| folds:", sorted(tf["fold"].unique()), "| composite:",
      sorted(df["composite_def"].unique()) if "composite_def" in df else "?", "->", out)
pd.set_option("display.width", 250)
for c in ("composite", "E", "S", "V", "alpha"):
    print(f"\n{c} (two-fold mean; rows = method, columns = layer)")
    print(summ.pivot(index="method", columns="layer", values=c).reindex(ORDER).dropna(how="all").round(3).to_string())
print("\nn directions per method:", summ.groupby("method")["n_dir"].first().to_dict())
