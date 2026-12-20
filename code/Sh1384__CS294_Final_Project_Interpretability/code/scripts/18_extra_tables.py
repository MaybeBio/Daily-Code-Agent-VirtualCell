"""Two-fold summary tables for the per-model 'depth' analyses (PBMC, transfer, 106-donor replication,
atlas-trained dictionaries, cell-level dictionaries, random-init control) of Geneformer / TranscriptFormer / UCE.
Same logic as two_fold() / summarise() in 08_report.py.   PYTHONPATH=src python scripts/18_extra_tables.py
"""
import glob
import json
import os
import re

import numpy as np
import pandas as pd

ROOT = "results"
MODELS = dict(geneformer=dict(layers=(5, 8), one=5, tag=""), transcriptformer=dict(layers=(3, 7), one=7, tag="_native"),
              uce=dict(layers=(16, 22), one=22, tag=""))
KEEP = ["diffmeans", "probe", "pca:top1", "ica:top1", "sae:top1", "pca:combo10", "ica:combo10", "sae:combo10", "random",
        "sae:top1pos", "sae:clamp1", "sae:clamp10", "sae:clamp50"]


def label(n):
    if ":" not in n:
        return n
    a, k = n.split(":", 1)
    return "random" if a.startswith("random") else f"{a.split('_s')[0]}:{k}"


def two_fold(f):
    d = pd.read_parquet(f).reset_index(drop=True)
    d["method"] = d["name"].map(label)
    out = []
    for sel, rep in (("val", "test"), ("test", "val")):
        s = d[d["split"] == sel]
        if s.empty or d[d["split"] == rep].empty:
            continue
        b = s.loc[s.groupby("name")["composite"].idxmax(), ["name", "alpha"]]
        out.append(d[d["split"] == rep].merge(b, on=["name", "alpha"]))
    if not out:
        return None
    t = pd.concat(out)
    per = t.groupby(["name", "method"])[["composite", "E", "S", "V"]].mean().reset_index()
    g = per.groupby("method")
    return g[["composite", "E", "S", "V"]].mean().join(g["composite"].std().rename("composite_sd")).reset_index()


def transfer(f_all, f_sel):
    d = pd.read_parquet(f_all).reset_index(drop=True)
    d["method"] = d["name"].map(label)
    z = pd.read_parquet(f_sel)
    z["method"] = z["name"].map(label)
    zero = z.groupby("method")[["E", "V", "alpha"]].mean().add_suffix("_zero")
    b = d.loc[d.groupby("name")["ed_reduction"].idxmax()]
    orc = b.groupby("method")[["ed_reduction", "alpha"]].mean()
    orc.columns = ["E_oracle", "alpha_oracle"]
    return zero.join(orc).reset_index()


rows = {k: [] for k in ("pbmc", "transfer", "soskic", "atlas", "controls")}
for m, cfg in MODELS.items():
    for ds, key in (("pbmc", "pbmc"), ("soskic5d", "soskic")):
        for f in sorted(glob.glob(f"{ROOT}/eval/{ds}_{m}/L*_token_tier[13]_all.parquet")):
            t = two_fold(f)
            if t is not None:
                rows[key].append(t.assign(model=m, layer=int(re.search(r"/L(\d+)_", f).group(1)),
                                          tier=int(re.search(r"tier(\d)", f).group(1))))
    for ds in ("tcell_indep", "tcell_soskic"):
        for f in sorted(glob.glob(f"{ROOT}/eval/{ds}_{m}/L*_token_*_tier[13]_all.parquet")):
            sub = re.search(r"_token_(\w+?)_tier", f).group(1)
            rows["transfer"].append(transfer(f, f.replace("_all", "_selected")).assign(
                model=m, dataset=ds, subset=sub, tier=int(re.search(r"tier(\d)", f).group(1))))
    L = cfg["one"]
    for tier in (1, 3):
        fa = f"{ROOT}/eval/tcell_{m}/L{L}_token_atlas_tier{tier}_all.parquet"
        fi = f"{ROOT}/eval/tcell_{m}/L{L}_token{cfg['tag']}_tier{tier}_all.parquet"
        if os.path.exists(fa) and os.path.exists(fi):
            a, i = two_fold(fa), two_fold(fi)
            rows["atlas"].append(i.merge(a, on="method", suffixes=("_indist", "_atlas")).assign(model=m, layer=L, tier=tier))
    fc = f"{ROOT}/eval/tcell_{m}/L{L}_cell_tier1_all.parquet"
    if os.path.exists(fc):
        rows["controls"].append(two_fold(fc).assign(model=m, layer=L, control="cell-level dictionaries"))
    for run, nm in ((f"tcell_{m}", "pretrained"), (f"tcell_{m}_rand", "random init")):
        for dn in ("pca", "ica", "sae_s0"):
            f = f"{ROOT}/dicts/{run}/L{L}_token/{dn}.features.parquet"
            if os.path.exists(f):
                ft = pd.read_parquet(f)
                ft = ft[ft["alive"]]
                rows["controls"].append(pd.DataFrame([dict(model=m, layer=L, control=f"random-init check ({nm})", method=dn,
                                                           max_auroc=ft["auroc_eff"].max(), n_auroc_gt_0p9=int((ft["auroc_eff"] > 0.9).sum()),
                                                           frac_enriched=float((ft["n_sets_sig"] > 0).mean()), n_features=len(ft))]))
os.makedirs(f"{ROOT}/report", exist_ok=True)
for k, v in rows.items():
    if v:
        d = pd.concat(v, ignore_index=True)
        if "method" in d and k != "controls":
            d = d[d["method"].isin(KEEP)]
        d.to_csv(f"{ROOT}/report/all_models_extra_{k}.csv", index=False)
        print(k, d.shape)
