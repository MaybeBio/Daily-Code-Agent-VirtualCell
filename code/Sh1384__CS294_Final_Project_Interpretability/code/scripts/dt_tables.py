"""Tables for the TranscriptFormer "depth" analyses A-E (logs/depth_brief.md) -> results/report/transcriptformer_extra_*.csv.

Two-fold logic and method labels are those of scripts/tier1_table.py (fold A: alpha chosen per direction on val,
metrics on test; fold B: the reverse; mean over folds per direction; mean / sd over the directions of a method).
    PYTHONPATH=src python scripts/dt_tables.py pbmc|transfer|soskic|atlas|controls|cap
"""
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd

ROOT, OUT, M = "results", "results/report", "transcriptformer"
ORDER = ["diffmeans", "probe", "pca:top1", "ica:top1", "sae:top1", "pca:combo10", "ica:combo10", "sae:combo10", "random",
         "sae:top1pos", "sae:clamp1", "sae:clamp10", "sae:clamp50"]
COLS = ["composite", "E", "S", "V", "alpha", "cos_diffmeans", "probe_frac_target", "fidm_spearman", "ind_spearman"]
pd.set_option("display.width", 250)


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


def summarise(df2, by=("layer", "method"), cols=COLS):
    cols = [c for c in cols if c in df2]
    per_dir = df2.groupby(list(by) + ["name"])[cols].mean().reset_index()
    g = per_dir.groupby(list(by))[cols]
    return g.mean().join(g.std().add_suffix("_sd")).join(g.size().rename("n_dir")).reset_index()


def load(run, level="token", tag="", tier=1):
    rows = []
    for f in sorted(glob.glob(f"{ROOT}/eval/{run}/L*_{level}{tag}_tier{tier}_all.parquet")):
        d = pd.read_parquet(f)
        d["layer"] = int(re.search(r"/L(\d+)_", f).group(1))
        rows.append(d)
    df = pd.concat(rows, ignore_index=True)
    df["method"] = df["name"].map(label)
    return df


def table(run, **kw):
    df = load(run, **kw)
    s = summarise(two_fold(df))
    s["method"] = pd.Categorical(s["method"], [m for m in ORDER if m in set(s["method"])])
    return s.sort_values(["layer", "method"]).reset_index(drop=True)


def n_cells(run, layer, level="token", tag="", tier=1):
    R = np.load(f"{ROOT}/steer/{run}/L{layer}_{level}{tag}/steer_tier{tier}.npz", allow_pickle=True)
    return {k[5:]: int(len(R[k])) for k in R.files if k.startswith("rows_")}


def show(s, cols=("composite", "E", "S", "V", "alpha")):
    for c in cols:
        print(f"\n{c}")
        print(s.pivot(index="method", columns="layer", values=c).round(3).to_string())


def cap_fractions():
    rows = []
    for run in ("tcell_transcriptformer", "pbmc_transcriptformer", "soskic5d_transcriptformer", "tcell_indep_transcriptformer",
                "tcell_soskic_transcriptformer", "atlas_transcriptformer"):
        if not os.path.exists(f"{ROOT}/acts/{run}/n_tokens.npy"):
            continue
        m = pd.read_parquet(f"{ROOT}/acts/{run}/meta.parquet")
        n = np.load(f"{ROOT}/acts/{run}/n_tokens.npy")
        grp = {"all": np.ones(len(m), bool)}
        if "y" in m:
            grp = {"source (y=0)": (m["y"] == 0).values, "target (y=1)": (m["y"] == 1).values}
        if run == "tcell_indep_transcriptformer":
            b = m["condition_detail"].str.startswith("blood").values
            grp = {f"{k} {t}": v & bb for k, v in grp.items() for t, bb in (("blood", b), ("tissue", ~b))}
        if run == "tcell_soskic_transcriptformer":
            g2 = {"source (y=0)": grp["source (y=0)"]}
            for tp in ("16h", "40h", "5d"):
                g2[f"target {tp}"] = grp["target (y=1)"] & m["condition_detail"].str.startswith(tp).values
            grp = g2
        for k, v in grp.items():
            rows.append(dict(run=run, group=k, n_cells=int(v.sum()), median_gene_tokens=float(np.median(n[v])),
                             frac_at_cap_2046=float((n[v] >= 2046).mean())))
    d = pd.DataFrame(rows)
    d.to_csv(f"{OUT}/{M}_extra_seqlen_cap.csv", index=False)
    print(d.round(3).to_string(index=False))


def pbmc():
    run = f"pbmc_{M}"
    s = table(run)
    for L in sorted(s["layer"].unique()):
        s.loc[s["layer"] == L, "n_cells"] = json.dumps(n_cells(run, L))
    s.to_csv(f"{OUT}/{M}_extra_pbmc.csv", index=False)
    show(s)
    f = f"{OUT}/{run}_subtype_breakdown.csv"
    if os.path.exists(f):
        d = pd.read_csv(f)
        own = d[d["source"] == d["target"]]
        pc = own.groupby(["layer", "method", "source"]).agg(E=("E", "mean"), n_src=("n_src", "mean"), n_tgt=("n_tgt", "mean")).reset_index()
        cross = d[d["source"] != d["target"]].groupby(["layer", "method", "source"])["E"].mean().rename("E_vs_other_types").reset_index()
        pc = pc.merge(cross, on=["layer", "method", "source"]).rename(columns=dict(source="cell_type"))
        pc.to_csv(f"{OUT}/{M}_extra_pbmc_per_celltype.csv", index=False)
        for L in sorted(pc["layer"].unique()):
            print(f"\nper-cell-type E (own type), layer {L}; two-fold mean")
            print(pc[pc.layer == L].pivot(index="method", columns="cell_type", values="E").reindex(ORDER).dropna(how="all").round(2).to_string())
            print(pc[pc.layer == L].groupby("cell_type")[["n_src", "n_tgt"]].first().T.to_string())


def transfer():
    rows = []
    for run, tags in ((f"tcell_indep_{M}", ("_blood", "_tissue")), (f"tcell_soskic_{M}", ("_16h", "_40h", "_5d"))):
        for tag in tags:
            fa = f"{ROOT}/eval/{run}/L7_token{tag}_tier1_all.parquet"
            if not os.path.exists(fa):
                print("missing", fa)
                continue
            al = pd.read_parquet(fa)
            al = al[al["split"] == "test"]
            zs = pd.read_parquet(fa.replace("_all", "_selected"))
            # oracle dose: best alpha on the target dataset itself (by E, as REPORT 5.4 / 5.13) -- not zero-shot
            io = al.groupby("name")["ed_reduction"].idxmax()
            orc = al.loc[io, ["name", "alpha", "ed_reduction", "E", "V", "S"]].rename(
                columns=dict(alpha="alpha_oracle", ed_reduction="ed_reduction_oracle", E="E_oracle", V="V_at_oracle", S="S_at_oracle"))
            z = zs[["name", "alpha", "E", "S", "V", "composite", "ed_reduction", "probe_frac_target", "axis_shift"]].rename(
                columns=dict(alpha="alpha_zeroshot", E="E_zeroshot", S="S_zeroshot", V="V_zeroshot", composite="composite_zeroshot",
                             ed_reduction="ed_reduction_zeroshot"))
            d = z.merge(orc, on="name")
            d["method"] = d["name"].map(label)
            g = d.groupby("method").mean(numeric_only=True).join(d.groupby("method").size().rename("n_dir")).reset_index()
            n = n_cells(run, 7, tag=tag)
            g.insert(0, "dataset", run.replace(f"_{M}", "") + tag)
            g["n_src"], g["n_tgt"] = n.get("test_src"), n.get("test_tgt")
            rows.append(g)
    d = pd.concat(rows, ignore_index=True)
    d["method"] = pd.Categorical(d["method"], [m for m in ORDER if m in set(d["method"])])
    d = d.sort_values(["dataset", "method"])
    d.to_csv(f"{OUT}/{M}_extra_transfer.csv", index=False)
    for c in ("E_zeroshot", "E_oracle", "V_zeroshot", "alpha_zeroshot", "alpha_oracle", "probe_frac_target", "ed_reduction_zeroshot"):
        print(f"\n{c}")
        print(d.pivot(index="method", columns="dataset", values=c).round(3).to_string())
    print(d.groupby("dataset")[["n_src", "n_tgt"]].first())


def soskic():
    run = f"soskic5d_{M}"
    out = []
    for tier in (1, 3):
        if not glob.glob(f"{ROOT}/eval/{run}/L*_token_tier{tier}_all.parquet"):
            continue
        s = table(run, tier=tier)
        s.insert(0, "tier", tier)
        out.append(s)
        print(f"\n===== tier {tier}")
        show(s)
    s = pd.concat(out, ignore_index=True)
    fb = f"{OUT}/{run}_tier1_bootstrap_bydonor.csv"
    if os.path.exists(fb):
        b = pd.read_csv(fb)[["layer", "method", "composite_lo", "composite_hi", "dcomposite_vs_diffmeans", "dcomposite_lo",
                             "dcomposite_hi", "separated_from_diffmeans"]]
        b["tier"] = 1
        s = s.merge(b, on=["tier", "layer", "method"], how="left")
        print(s[s.tier == 1][["layer", "method", "composite", "composite_lo", "composite_hi", "dcomposite_vs_diffmeans",
                              "separated_from_diffmeans"]].round(3).to_string(index=False))
    s.to_csv(f"{OUT}/{M}_extra_soskic.csv", index=False)


def atlas():
    run, L = f"tcell_{M}", 7
    out = []
    for src, tag in (("in-distribution", "_native"), ("atlas", "_atlas")):
        s = table(run, tag=tag)
        s = s[s["layer"] == L]
        s.insert(0, "dictionary_source", src)
        s["n_cells"] = json.dumps(n_cells(run, L, tag=tag))
        out.append(s)
    s = pd.concat(out, ignore_index=True)
    fs = json.load(open(f"{ROOT}/dicts/atlas_{M}/L{L}_token/fit_summary.json"))
    fam = lambda k: "sae" if k.startswith("sae") else k
    fv = []
    for src, dd in (("atlas", {k: v for k, v in fs.items() if not k.startswith("_")}), ("in-distribution", fs["_indist_dictionaries"])):
        t = pd.DataFrame(dd).T[["fvu_atlas_val", "fvu_tcell"]].astype(float)
        t = t.groupby(t.index.map(fam)).mean()
        t.insert(0, "dictionary_source", src)
        fv.append(t.reset_index().rename(columns=dict(index="family")))
    fv = pd.concat(fv)
    sel_a = json.load(open(f"{ROOT}/dicts/tcell_{M}_atlas/L{L}_token/selection.json"))
    sel_i = json.load(open(f"{ROOT}/dicts/tcell_{M}/L{L}_token/selection.json"))
    au = []
    for src, sel in (("atlas", sel_a), ("in-distribution", sel_i)):
        for k, v in sel.items():
            if k.startswith(("pca", "ica", "sae")):
                au.append(dict(dictionary_source=src, family=fam(k), best_auroc_train=max(v["top"][0]["auroc_train"], 1 - v["top"][0]["auroc_train"]),
                               frac_enriched=v["frac_interpretable"]))
    au = pd.DataFrame(au).groupby(["dictionary_source", "family"]).mean().reset_index()
    fv = fv.merge(au, on=["dictionary_source", "family"], how="left")
    for c in ("fvu_atlas_val", "fvu_tcell", "best_auroc_train", "frac_enriched"):
        for _, r in fv.iterrows():
            for mth in (f"{r['family']}:top1", f"{r['family']}:combo10"):
                s.loc[(s["dictionary_source"] == r["dictionary_source"]) & (s["method"] == mth), c] = r[c]
    s["atlas_tokens"] = json.dumps(fs["_n"])
    s.to_csv(f"{OUT}/{M}_extra_atlas.csv", index=False)
    for c in ("composite", "E", "S", "V", "cos_diffmeans"):
        print(f"\n{c} (layer {L})")
        print(s.pivot(index="method", columns="dictionary_source", values=c).round(3).to_string())
    print(fv.round(4).to_string(index=False), fs["_n"])


def controls():
    run, L = f"tcell_{M}", 7
    out = []
    if glob.glob(f"{ROOT}/eval/{run}/L{L}_cell_tier1_all.parquet"):
        for lev, tag in (("cell", ""), ("token", "_native")):
            s = table(run, level=lev, tag=tag)
            s = s[s["layer"] == L]
            s.insert(0, "control", f"{lev}-level dictionaries")
            s["n_cells"] = json.dumps(n_cells(run, L, level=lev, tag=tag))
            out.append(s)
        s = pd.concat(out, ignore_index=True)
        for c in ("composite", "E", "S", "V", "cos_diffmeans"):
            print(f"\n{c} (layer {L})")
            print(s.pivot(index="method", columns="control", values=c).round(3).to_string())
    rows = []
    for lab, r in (("pretrained", run), ("random_init", f"{run}_rand")):
        dd = f"{ROOT}/dicts/{r}/L{L}_token"
        if not os.path.exists(f"{dd}/selection.json"):
            continue
        sel, fs = json.load(open(f"{dd}/selection.json")), json.load(open(f"{dd}/fit_summary.json"))
        meta = pd.read_parquet(f"{ROOT}/acts/{r}/meta.parquet")
        ntok = len(np.load(f"{ROOT}/acts/{r}/tok_cell.npy"))
        for k in sorted(sel):
            if not k.startswith(("pca", "ica", "sae", "random")):
                continue
            ft = pd.read_parquet(f"{dd}/{k}.features.parquet")
            ft = ft[ft["alive"]]
            rows.append(dict(control="random-init vs pretrained", model=lab, dictionary=k, family="sae" if k.startswith("sae") else k,
                             n_features=len(ft), best_auroc_train=float(ft["auroc_eff"].max()),
                             best_auroc_val=float(np.maximum(ft["auroc_val"], 1 - ft["auroc_val"]).max()),
                             n_auroc_gt_0p9=int((ft["auroc_eff"] > 0.9).sum()), frac_enriched=sel[k]["frac_interpretable"],
                             val_fvu=fs.get(k, {}).get("val_fvu", np.nan), n_train_cells=int((meta["split"] == "train").sum()),
                             n_tokens=ntok, tok_per_cell=round(ntok / max(int((meta["split"] != "test").sum()), 1), 1)))
    r = pd.DataFrame(rows)
    if len(r):
        print(r.round(3).to_string(index=False))
        print(r.groupby(["model", "family"])[["best_auroc_train", "best_auroc_val", "n_auroc_gt_0p9", "frac_enriched", "val_fvu"]].mean().round(3))
    pd.concat(out + [r], ignore_index=True).to_csv(f"{OUT}/{M}_extra_controls.csv", index=False)


if __name__ == "__main__":
    for w in sys.argv[1:]:
        dict(pbmc=pbmc, transfer=transfer, soskic=soskic, atlas=atlas, controls=controls, cap=cap_fractions)[w]()
