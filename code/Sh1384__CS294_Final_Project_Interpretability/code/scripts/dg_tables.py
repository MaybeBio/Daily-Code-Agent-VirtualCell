"""Tables for the Geneformer 'depth' analyses A-E -> results/report/geneformer_extra_{pbmc,transfer,soskic,atlas,controls}.csv
Two-fold logic and method labels are those of scripts/tier1_table.py (copied; that script is not edited).
    PYTHONPATH=src python scripts/dg_tables.py [pbmc transfer soskic atlas controls]
"""
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd

ROOT, OUT, M = "results", "results/report", "geneformer"
MET = ["composite", "E", "S", "V", "alpha", "probe_frac_target", "fid_spearman", "ind_spearman", "co_program_recall",
       "off_program_absz", "cos_diffmeans"]
ORDER = ["diffmeans", "probe", "pca:top1", "ica:top1", "sae:top1", "pca:combo10", "ica:combo10", "sae:combo10", "random",
         "sae:top1pos", "sae:clamp1", "sae:clamp10", "sae:clamp50"]
pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 500)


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


def summarise(df2, by=("layer", "method"), cols=MET):
    cols = [c for c in cols if c in df2]
    per_dir = df2.groupby(list(by) + ["name"])[cols].mean().reset_index()
    g = per_dir.groupby(list(by))[cols]
    return g.mean().join(g.std()[["composite", "E", "S", "V"]].add_suffix("_sd")).join(g.size().rename("n_dir")).reset_index()


def table(run, tier, level="token", tag="", layers=None):
    rows = []
    for f in sorted(glob.glob(f"{ROOT}/eval/{run}/L*_{level}{tag}_tier{tier}_all.parquet")):
        L = int(re.search(r"/L(\d+)_", f).group(1))
        if layers and L not in layers:
            continue
        d = pd.read_parquet(f)
        d["layer"] = L
        rows.append(d)
    if not rows:
        print("MISSING", run, tier, level, tag)
        return pd.DataFrame()
    df = pd.concat(rows, ignore_index=True)
    assert set(df["composite_def"].unique()) == {"hmean(E,S,V)"}, df["composite_def"].unique()
    df["method"] = df["name"].map(label)
    s = summarise(two_fold(df))
    s.insert(0, "tier", tier)
    s.insert(0, "run", run + (f"[{level}{tag}]" if (level != "token" or tag) else ""))
    s["_o"] = s["method"].map({m: i for i, m in enumerate(ORDER)})
    return s.sort_values(["layer", "_o"]).drop(columns="_o")


def show(t, cols=("composite", "E", "S", "V", "alpha")):
    for c in cols:
        print(f"\n{c}")
        print(t.pivot_table(index="method", columns=["run", "tier", "layer"], values=c).reindex(ORDER).dropna(how="all").round(3).to_string())


def pbmc():
    t = pd.concat([table(f"pbmc_{M}", 1), table(f"pbmc_{M}", 3)], ignore_index=True)
    t.to_csv(f"{OUT}/{M}_extra_pbmc.csv", index=False)
    show(t)
    pcs = [pd.read_csv(f) for f in sorted(glob.glob(f"{OUT}/{M}_extra_pbmc_per_celltype_tier*.csv"))]
    if pcs:
        pc = pd.concat(pcs, ignore_index=True)
        g = pc.groupby(["layer", "tier", "method", "cell_type"]).agg(E=("E", "mean"), E_raw=("E_raw", "mean"),
                                                                      n_src=("n_src", "mean"), n_tgt=("n_tgt", "mean")).reset_index()
        g.to_csv(f"{OUT}/{M}_extra_pbmc_per_celltype.csv", index=False)
        for (L, tier), x in g.groupby(["layer", "tier"]):
            print(f"\nper-cell-type E (unclipped), layer {L} tier {tier}")
            print(x.pivot(index="method", columns="cell_type", values="E_raw").reindex(ORDER).dropna(how="all").round(2).to_string())
        print(g.groupby("cell_type")[["n_src", "n_tgt"]].mean().round(0).to_string())


def transfer():
    rows = []
    for run, ds, tags in ((f"tcell_indep_{M}", "Szabo2019", ("_blood", "_tissue")),
                          (f"tcell_soskic_{M}", "Soskic2022", ("_16h", "_40h", "_5d"))):
        for tag in tags:
            for tier in (1, 3):
                fa = f"{ROOT}/eval/{run}/L5_token{tag}_tier{tier}_all.parquet"
                if not os.path.exists(fa):
                    print("MISSING", fa)
                    continue
                al = pd.read_parquet(fa)
                al = al[al["split"] == "test"]
                se = pd.read_parquet(fa.replace("_all", "_selected"))
                o = al.loc[al.groupby("name")["ed_reduction"].idxmax()]  # oracle dose: best alpha ON THE TARGET dataset
                z = se.set_index("name")
                o = o.set_index("name")
                d = pd.DataFrame(dict(method=[label(n) for n in z.index], E_zero=z["E"], E_zero_raw=z["ed_reduction"], S_zero=z["S"],
                                      V_zero=z["V"], V_zero_raw=z["fid_spearman"], composite_zero=z["composite"],
                                      alpha_zero=z["alpha"], probe_frac_target_zero=z["probe_frac_target"],
                                      E_oracle=o["ed_reduction"].reindex(z.index), alpha_oracle=o["alpha"].reindex(z.index),
                                      V_at_oracle=o["V"].reindex(z.index), S_at_oracle=o["S"].reindex(z.index)))
                g = d.groupby("method").mean(numeric_only=True).join(d.groupby("method").size().rename("n_dir")).reset_index()
                R = np.load(f"{ROOT}/steer/{run}/L5_token{tag}/steer_tier{tier}.npz", allow_pickle=True)
                g.insert(0, "n_tgt", len(R["rows_test_tgt"]))
                g.insert(0, "n_src", len(R["rows_test_src"]))
                g.insert(0, "tier", tier)
                g.insert(0, "subset", tag[1:])
                g.insert(0, "dataset", ds)
                rows.append(g)
    t = pd.concat(rows, ignore_index=True)
    t["_o"] = t["method"].map({m: i for i, m in enumerate(ORDER)})
    t = t.sort_values(["dataset", "subset", "tier", "_o"]).drop(columns="_o")
    t.to_csv(f"{OUT}/{M}_extra_transfer.csv", index=False)
    for c in ("E_zero", "E_oracle", "V_zero", "S_zero", "composite_zero", "alpha_zero", "alpha_oracle", "probe_frac_target_zero"):
        print(f"\n{c}")
        print(t.pivot_table(index="method", columns=["dataset", "subset"], values=c).reindex(ORDER).dropna(how="all").round(3).to_string())
    print(t.groupby(["dataset", "subset", "tier"])[["n_src", "n_tgt"]].first().to_string())


def soskic():
    run = f"soskic5d_{M}"
    t = pd.concat([table(run, 1), table(run, 3)], ignore_index=True)
    for tier in (1, 3):
        f = f"{OUT}/{run}_tier{tier}_bootstrap_bydonor.csv"
        if os.path.exists(f):
            b = pd.read_csv(f)[["layer", "method", "composite", "composite_lo", "composite_hi", "E_lo", "E_hi",
                                "dcomposite_vs_diffmeans", "dcomposite_lo", "dcomposite_hi", "separated_from_diffmeans"]]
            b = b.rename(columns={c: f"boot_{c}" for c in b.columns if c not in ("layer", "method")})
            b["tier"] = tier
            t = t.merge(b, on=["layer", "method", "tier"], how="left", suffixes=("", f"_t{tier}"))
    # collapse duplicated bootstrap columns from the two merges
    for c in [c for c in t.columns if c.endswith("_t3")]:
        t[c[:-3]] = t[c[:-3]].where(t[c[:-3]].notna(), t[c])
        t = t.drop(columns=c)
    t.to_csv(f"{OUT}/{M}_extra_soskic.csv", index=False)
    show(t)
    bc = [c for c in ("boot_composite", "boot_composite_lo", "boot_composite_hi") if c in t]
    if bc:
        print(t[["tier", "layer", "method", "composite"] + bc].round(3).to_string(index=False))


def atlas():
    run = f"tcell_{M}"
    parts = []
    for src, tag in (("in-distribution", ""), ("atlas-244k", "_atlas")):
        for tier in (1, 3):
            x = table(run, tier, tag=tag, layers=[5])
            if len(x):
                x.insert(0, "dictionary_source", src)
                parts.append(x)
    t = pd.concat(parts, ignore_index=True)
    f = f"{ROOT}/dicts/atlas_{M}/L5_token/fit_summary.json"
    if os.path.exists(f):
        fs = json.load(open(f))
        fam = lambda k: "sae" if k.startswith("sae") else k
        own = pd.DataFrame([dict(fam=fam(k), a=v["fvu_atlas_val"], t=v["fvu_tcell"]) for k, v in fs.items() if not k.startswith("_")]).groupby("fam").mean()
        ind = pd.DataFrame([dict(fam=fam(k), a=v["fvu_atlas_val"], t=v["fvu_tcell"]) for k, v in fs["_indist_dictionaries"].items()]).groupby("fam").mean()
        print("FVU atlas-trained dictionaries (atlas val tokens / T-cell tokens):\n", own.round(4), "\nFVU in-distribution dictionaries:\n", ind.round(4), "\n", fs["_n"])
        t["fvu_atlas_tokens"] = [np.nan if r.method.split(":")[0] not in own.index else (own if r.dictionary_source != "in-distribution" else ind).loc[r.method.split(":")[0], "a"] for r in t.itertuples()]
        t["fvu_tcell_tokens"] = [np.nan if r.method.split(":")[0] not in own.index else (own if r.dictionary_source != "in-distribution" else ind).loc[r.method.split(":")[0], "t"] for r in t.itertuples()]
    t.to_csv(f"{OUT}/{M}_extra_atlas.csv", index=False)
    for c in ("composite", "E", "S", "V", "cos_diffmeans"):
        print(f"\n{c}")
        print(t.pivot_table(index="method", columns=["tier", "dictionary_source"], values=c).reindex(ORDER).dropna(how="all").round(3).to_string())
    for src, dr in (("in-distribution", run), ("atlas-244k", f"{run}_atlas")):
        sel = json.load(open(f"{ROOT}/dicts/{dr}/L5_token/selection.json"))
        print(src, {k: (round(max(v["top"][0]["auroc_train"], 1 - v["top"][0]["auroc_train"]), 4), v["n_alive"], round(v["frac_interpretable"], 3))
                    for k, v in sel.items() if k.startswith(("pca", "ica", "sae"))})


def controls():
    run = f"tcell_{M}"
    parts = []
    x = table(run, 1, level="cell", layers=[5])
    if len(x):
        x.insert(0, "control", "cell-level dictionaries")
        parts.append(x)
    x = table(run, 1, layers=[5])
    x.insert(0, "control", "token-level dictionaries (reference)")
    parts.append(x)
    t = pd.concat(parts, ignore_index=True)
    show(t, cols=("composite", "E", "S", "V"))
    rr = []
    for lab, r in (("pretrained", run), ("random_init", f"{run}_rand")):
        d = f"{ROOT}/dicts/{r}/L5_token"
        if not os.path.exists(f"{d}/selection.json"):
            print("MISSING", d)
            continue
        sel = json.load(open(f"{d}/selection.json"))
        fit = json.load(open(f"{d}/fit_summary.json"))
        for name in sorted(k for k in sel if k.startswith(("pca", "ica", "sae", "random"))):
            ft = pd.read_parquet(f"{d}/{name}.features.parquet")
            ft = ft[ft["alive"]]
            rr.append(dict(control="random-init model", run=r, model=lab, layer=5, method=name, n_alive=len(ft),
                           best_auroc_train=float(ft["auroc_eff"].max()),
                           best_auroc_val=float(np.maximum(ft["auroc_val"], 1 - ft["auroc_val"])[ft["auroc_eff"].idxmax()]),
                           n_auroc_gt_0p9=int((ft["auroc_eff"] > 0.9).sum()),
                           frac_enriched=float((ft["n_sets_sig"] > 0).mean()), val_fvu=fit.get(name, {}).get("val_fvu", np.nan)))
    r = pd.DataFrame(rr)
    if len(r):
        print(r.round(4).to_string(index=False))
    pd.concat([t, r], ignore_index=True).to_csv(f"{OUT}/{M}_extra_controls.csv", index=False)


for w in (sys.argv[1:] or ["pbmc", "transfer", "soskic", "atlas", "controls"]):
    print(f"\n{'=' * 30} {w}")
    dict(pbmc=pbmc, transfer=transfer, soskic=soskic, atlas=atlas, controls=controls)[w]()
