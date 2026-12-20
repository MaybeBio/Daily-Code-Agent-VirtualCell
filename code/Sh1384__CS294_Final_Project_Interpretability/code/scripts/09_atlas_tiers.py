"""Atlas arm: tier-2 (feature-level association vs control) and tier-3 (SAE-native interventions) summaries for
the atlas-trained dictionaries, mirroring the tcell_scgpt tables written by scripts/08_report.py (logic copied;
08 is not edited).

  results/report/<run>_atlas_tier2_features.csv
  results/report/<run>_atlas_tier2_association_vs_control.csv
  results/report/<run>_atlas_tier3_by_layer.csv
"""
import argparse
import glob
import os
import re

import pandas as pd
from scipy import stats

p = argparse.ArgumentParser()
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--combined", default="tcell_scgpt_atlas")
p.add_argument("--tag", default="_atlas")
a = p.parse_args()
ROOT, OUT = "results", "results/report"
MET = ["composite", "E", "S", "V", "alpha", "probe_frac_target", "axis_shift", "off_axis", "selectivity", "nn_group_match",
       "fid_spearman", "fid_auroc_up", "fidm_spearman", "ind_spearman", "ind_auroc_up", "prog_spearman",
       "co_program_recall", "co_program_meanz", "off_program_absz", "cos_diffmeans"]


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


def load_all(tier):
    rows = []
    for f in sorted(glob.glob(f"{ROOT}/eval/{a.run}/L*_token{a.tag}_tier{tier}_all.parquet")):
        d = pd.read_parquet(f)
        d["layer"] = int(re.search(r"/L(\d+)_", f).group(1))
        rows.append(d)
    if not rows:
        return pd.DataFrame()
    d = pd.concat(rows, ignore_index=True)
    d["method"] = d["name"].map(label)
    return d


pd.set_option("display.width", 250, "display.max_columns", 30)
stem = f"{OUT}/{a.run}{a.tag}"
d3 = load_all(3)
if not d3.empty:
    s3 = summarise(two_fold(d3), cols=MET)
    s3.to_csv(f"{stem}_tier3_by_layer.csv", index=False)
    print("TIER 3 (atlas dictionaries)\n", s3[["layer", "method", "composite", "composite_sd", "E", "S", "V", "alpha", "n_dir"]].round(3).to_string())
    ref = f"{OUT}/{a.run}_tier3_by_layer.csv"
    if os.path.exists(ref):
        r = pd.read_csv(ref)
        print("in-distribution reference\n", r[r["layer"].isin(s3["layer"].unique())][["layer", "method", "composite", "composite_sd", "E", "S", "V", "n_dir"]].round(3).to_string())

d2 = load_all(2)
if not d2.empty:
    d2["method"] = d2["dict"].str.split("_").str[0]
    feats = []
    for f in glob.glob(f"{ROOT}/dicts/{a.combined}/L*_token/*.features.parquet"):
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
    per.to_csv(f"{stem}_tier2_features.csv", index=False)
    rows = []
    for (L, mth), g in per.groupby(["layer", "method"]):
        for x in ("auroc_eff", "abs_d", "mlog10p_enrich", "n_sets_sig"):
            for yv in ("E", "composite"):
                if g[x].nunique() > 2:
                    rho, pv = stats.spearmanr(g[x], g[yv])
                    rows.append(dict(layer=L, method=mth, predictor=x, outcome=yv, rho=rho, p=pv, n=len(g)))
    assoc = pd.DataFrame(rows)
    assoc.to_csv(f"{stem}_tier2_association_vs_control.csv", index=False)
    print("TIER 2 association -> E (atlas dictionaries)\n",
          assoc[assoc["outcome"] == "E"].pivot_table(index=["layer", "predictor"], columns="method", values="rho").round(2).to_string())
    print("p-values\n", assoc[assoc["outcome"] == "E"].pivot_table(index=["layer", "predictor"], columns="method", values="p").round(3).to_string())
    print("E by kind\n", per.groupby(["layer", "method", "kind"])["E"].describe()[["count", "mean", "50%", "min", "max"]].round(3).to_string())
    hi = per[per["auroc_eff"] > 0.99]
    print("E among features with AUROC > 0.99\n", hi.groupby(["layer", "method"])["E"].describe()[["count", "50%", "min", "max"]].round(3).to_string())
    ref = f"{OUT}/{a.run}_tier2_association_vs_control.csv"
    if os.path.exists(ref):
        r = pd.read_csv(ref)
        r = r[(r["outcome"] == "E") & r["layer"].isin(per["layer"].unique())]
        print("in-distribution reference (rho -> E)\n", r.pivot_table(index=["layer", "predictor"], columns="method", values="rho").round(2).to_string())
print("DONE")
