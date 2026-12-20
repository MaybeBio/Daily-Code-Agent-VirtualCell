"""Tables for the UCE "depth" analyses A-E (docs/uce_extra_analyses.md). Light, CPU only; reads results/eval, results/dicts.
    PYTHONPATH=src python scripts/uce_extra_tables.py [--only pbmc transfer soskic atlas controls]
Two-fold logic (two_fold / summarise / label) is copied from scripts/tier1_table.py.
Writes results/report/uce_extra_{pbmc,pbmc_per_celltype,transfer,soskic,atlas,controls}.csv
"""
import argparse
import glob
import json
import os
import pickle
import re

import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--only", nargs="+", default=["pbmc", "transfer", "soskic", "atlas", "controls"])
p.add_argument("--layer", type=int, default=22)
a = p.parse_args()
ROOT, OUT = "results", "results/report"
MET = ["composite", "E", "S", "V", "alpha", "probe_frac_target", "fid_spearman", "ind_spearman", "cos_diffmeans"]
ORDER = ["diffmeans", "probe", "pca:top1", "ica:top1", "sae:top1", "pca:combo10", "ica:combo10", "sae:combo10", "random",
         "sae:top1pos", "sae:clamp1", "sae:clamp10", "sae:clamp50"]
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


def summarise(df2, by=("layer", "method"), cols=MET):
    cols = [c for c in cols if c in df2]
    per_dir = df2.groupby(list(by) + ["name"])[cols].mean().reset_index()
    g = per_dir.groupby(list(by))[cols]
    return g.mean().join(g.std().add_suffix("_sd")).join(g.size().rename("n_dir")).reset_index()


def table(run, tier=1, level="token", tag="", layers=None):
    rows = []
    for f in sorted(glob.glob(f"{ROOT}/eval/{run}/L*_{level}{tag}_tier{tier}_all.parquet")):
        L = int(re.search(r"/L(\d+)_", f).group(1))
        if layers and L not in layers:
            continue
        d = pd.read_parquet(f)
        d["layer"] = L
        rows.append(d)
    if not rows:
        return None, None
    df = pd.concat(rows, ignore_index=True)
    df["method"] = df["name"].map(label)
    tf = two_fold(df)
    return summarise(tf), tf


def show(s, cols=("composite", "E", "S", "V")):
    for c in cols:
        print(f"-- {c}")
        print(s.pivot(index="method", columns="layer", values=c).reindex(ORDER).dropna(how="all").round(3).to_string())


# ------------------------------------------------------------------ A: PBMC interferon
if "pbmc" in a.only:
    from scsteer.metrics import energy_distance
    s, tf = table("pbmc_uce")
    s.insert(0, "run", "pbmc_uce")
    s.to_csv(f"{OUT}/uce_extra_pbmc.csv", index=False)
    print("\n===== A. PBMC IFN (two-fold)")
    show(s)
    # per-cell-type E, both folds (alpha chosen on the other held-out split), unclipped as in 08_report.py
    meta = pd.read_parquet(f"{ROOT}/acts/pbmc_uce/meta.parquet")
    ct = meta["cell_type"].astype(str).values
    rows = []
    for L in sorted(tf["layer"].unique()):
        sdir = f"{ROOT}/steer/pbmc_uce/L{L}_token"
        R = np.load(f"{sdir}/steer_tier1.npz", allow_pickle=True)
        names = [d["name"] for d in json.load(open(f"{sdir}/directions_tier1.json"))]
        sdv = np.sqrt(pickle.load(open(f"{sdir}/pca.pkl", "rb")).explained_variance_).astype(np.float32)
        alphas = list(R["alphas"])
        for fold, rep in (("A", "test"), ("B", "val")):
            sel = tf[(tf.layer == L) & (tf.fold == fold)].set_index("name")
            cs, cg = ct[R[f"rows_{rep}_src"]], ct[R[f"rows_{rep}_tgt"]]
            for i, name in enumerate(names):
                j = alphas.index(float(sel.loc[name, "alpha"]))
                for c in np.unique(cs):
                    ms_, mt_ = cs == c, cg == c
                    if ms_.sum() < 30 or mt_.sum() < 30:
                        continue
                    Zb, Zt = R[f"Z_{rep}_src"][ms_] * sdv, R[f"Z_{rep}_tgt"][mt_] * sdv
                    Zs = R[f"Zs_{rep}_src"][i, j][ms_].astype(np.float32) * sdv
                    rows.append(dict(layer=L, fold=fold, method=label(name), name=name, cell_type=c, n_src=int(ms_.sum()),
                                     n_tgt=int(mt_.sum()), E=1 - energy_distance(Zs, Zt) / energy_distance(Zb, Zt)))
    pc = pd.DataFrame(rows)
    pcs = pc.groupby(["layer", "method", "cell_type"]).agg(E=("E", "mean"), n_src=("n_src", "mean"), n_tgt=("n_tgt", "mean")).reset_index()
    pcs.to_csv(f"{OUT}/uce_extra_pbmc_per_celltype.csv", index=False)
    for L in sorted(pcs["layer"].unique()):
        print(f"-- per-cell-type E (unclipped; two-fold mean), layer {L}")
        print(pcs[pcs.layer == L].pivot(index="method", columns="cell_type", values="E").reindex(ORDER).dropna(how="all").round(2).to_string())
    print(pc.groupby(["fold", "cell_type"])[["n_src", "n_tgt"]].first().T.to_string())
    print("cell types in held-out source cells:", pd.Series(ct[meta["split"].isin(["val", "test"]) & (meta["y"] == 0)]).value_counts().to_dict())

# ------------------------------------------------------------------ B: transfer
if "transfer" in a.only:
    rows = []
    for run, ds in (("tcell_indep_uce", "szabo2019"), ("tcell_soskic_uce", "soskic2022")):
        for f in sorted(glob.glob(f"{ROOT}/eval/{run}/L{a.layer}_token_*_tier1_selected.parquet")):
            sub = re.search(r"_token_(\w+?)_tier1_selected", f).group(1)
            z = pd.read_parquet(f)
            z["method"] = z["name"].map(label)
            cols = [c for c in ["E", "S", "V", "composite", "alpha", "ed_reduction", "probe_frac_target", "ind_spearman"] if c in z]
            zs = z.groupby("method")[cols].mean().add_suffix("_zeroshot")
            d = pd.read_parquet(f.replace("_selected", "_all")).reset_index(drop=True)
            d = d[d["split"] == "test"]
            b = d.loc[d.groupby("name")["ed_reduction"].idxmax()]
            b = b.assign(method=b["name"].map(label)).groupby("method")[["ed_reduction", "alpha", "fid_spearman", "S", "probe_frac_target"]].mean()
            b.columns = ["E_oracle", "alpha_oracle", "V_oracle", "S_oracle", "probe_frac_oracle"]
            bc = d.loc[d.groupby("name")["composite"].idxmax()]
            bc = bc.assign(method=bc["name"].map(label)).groupby("method")[["composite", "alpha"]].mean()
            bc.columns = ["composite_oracle", "alpha_oracle_composite"]
            R = np.load(f"{ROOT}/steer/{run}/L{a.layer}_token_{sub}/steer_tier1.npz", allow_pickle=True)
            t = zs.join(b).join(bc).reset_index()
            t.insert(0, "n_tgt", len(R["rows_test_tgt"]))
            t.insert(0, "n_src", len(R["rows_test_src"]))
            t.insert(0, "subset", sub)
            t.insert(0, "dataset", ds)
            t.insert(0, "layer", a.layer)
            rows.append(t)
    if rows:
        t = pd.concat(rows, ignore_index=True)
        t.to_csv(f"{OUT}/uce_extra_transfer.csv", index=False)
        print("\n===== B. transfer (directions + alpha fixed on Cano-Gamez)")
        for c in ("E_zeroshot", "V_zeroshot", "S_zeroshot", "alpha_zeroshot", "E_oracle", "alpha_oracle", "V_oracle", "probe_frac_target_zeroshot"):
            print(f"-- {c}")
            print(t.pivot(index="method", columns=["dataset", "subset"], values=c).reindex(ORDER).dropna(how="all").round(2).to_string())
        print(t.groupby(["dataset", "subset"])[["n_src", "n_tgt"]].first().to_string())

# ------------------------------------------------------------------ C: 106-donor replication
if "soskic" in a.only:
    out = []
    for tier in (1, 3):
        s, _ = table("soskic5d_uce", tier=tier)
        if s is None:
            continue
        s.insert(0, "tier", tier)
        f = f"{OUT}/soskic5d_uce_tier{tier}_bootstrap_bydonor.csv"
        if os.path.exists(f):
            b = pd.read_csv(f)[["layer", "method", "composite", "composite_lo", "composite_hi", "dcomposite_vs_diffmeans",
                                "dcomposite_lo", "dcomposite_hi", "separated_from_diffmeans", "E_lo", "E_hi", "S_lo", "S_hi"]]
            s = s.merge(b.rename(columns=dict(composite="composite_boot_mean")), on=["layer", "method"], how="left")
        out.append(s)
        print(f"\n===== C. soskic5d_uce tier {tier} (two-fold)")
        show(s)
        if "composite_lo" in s:
            print(s[["layer", "method", "composite", "composite_lo", "composite_hi", "dcomposite_vs_diffmeans", "dcomposite_lo",
                     "dcomposite_hi", "separated_from_diffmeans"]].round(3).to_string(index=False))
    if out:
        s = pd.concat(out, ignore_index=True)
        s.insert(0, "run", "soskic5d_uce")
        s.to_csv(f"{OUT}/uce_extra_soskic.csv", index=False)

# ------------------------------------------------------------------ D: atlas
if "atlas" in a.only:
    import torch
    L = a.layer
    out = []
    for src, tag, drun in (("in-distribution", "", "tcell_uce"), ("atlas-244k", "_atlas", "tcell_uce_atlas")):
        s, tf = table("tcell_uce", tag=tag, layers=[L])
        if s is None:
            continue
        s.insert(0, "source", src)
        sel = json.load(open(f"{ROOT}/dicts/{drun}/L{L}_token/selection.json"))
        au = {}
        for k, v in sel.items():
            if k.startswith(("pca", "ica", "sae")):
                au.setdefault(k.split("_s")[0], []).append(max(v["top"][0]["auroc_train"], 1 - v["top"][0]["auroc_train"]))
        s["best_auroc_train"] = s["method"].map(lambda m_: np.mean(au[m_.split(":")[0]]) if m_.split(":")[0] in au else np.nan)
        # SAE seed stability of the top-1 direction
        U = []
        for k in sorted(sel):
            if k.startswith("sae_s"):
                d = torch.load(f"{ROOT}/dicts/{drun}/L{L}_token/{k}.pt", weights_only=False)
                from scsteer.dictionaries import Dictionary
                dd = Dictionary.from_state(d)
                t = sel[k]["top"][0]
                u = t["sign"] * dd.directions[t["feature"]]
                U.append(u / np.linalg.norm(u))
        C = np.stack(U) @ np.stack(U).T
        s["sae_top1_seed_cos"] = float(C[np.triu_indices(len(U), 1)].mean())
        out.append(s)
    if out:
        s = pd.concat(out, ignore_index=True)
        fs = json.load(open(f"{ROOT}/dicts/atlas_uce/L{L}_token/fit_summary.json"))
        fv = []
        for k, v in fs.items():
            if k.startswith(("pca", "ica", "sae")):
                fv.append(dict(source="atlas-244k", dict=k, fvu_atlas_val=v["fvu_atlas_val"], fvu_tcell=v["fvu_tcell"]))
        for k, v in fs.get("_indist_dictionaries", {}).items():
            fv.append(dict(source="in-distribution", dict=k, fvu_atlas_val=v["fvu_atlas_val"], fvu_tcell=v["fvu_tcell"]))
        fv = pd.DataFrame(fv)
        fv["family"] = fv["dict"].str.split("_s").str[0]
        fvm = fv.groupby(["source", "family"])[["fvu_atlas_val", "fvu_tcell"]].mean().reset_index()
        s["family"] = s["method"].str.split(":").str[0]
        s = s.merge(fvm, on=["source", "family"], how="left").drop(columns="family")
        s.to_csv(f"{OUT}/uce_extra_atlas.csv", index=False)
        print(f"\n===== D. atlas vs in-distribution, layer {L}; tokens:", fs.get("_n"))
        for c in ("composite", "E", "S", "V", "cos_diffmeans", "best_auroc_train"):
            print(f"-- {c}")
            print(s.pivot(index="method", columns="source", values=c).reindex(ORDER).dropna(how="all").round(3).to_string())
        print(fvm.round(3).to_string(index=False))
        print(s.groupby("source")["sae_top1_seed_cos"].first().round(3).to_dict())

# ------------------------------------------------------------------ E: controls
if "controls" in a.only:
    L = a.layer
    out = []
    s, _ = table("tcell_uce", level="cell", layers=[L])
    if s is not None:
        s.insert(0, "control", "cell-level dictionaries (tier 1, two-fold)")
        out.append(s)
        s2, _ = table("tcell_uce", level="token", layers=[L])
        s2.insert(0, "control", "token-level dictionaries (reference, existing run)")
        out.append(s2)
        print(f"\n===== E(i). cell-level vs token-level dictionaries, layer {L}")
        for c in ("composite", "E", "S", "V", "cos_diffmeans"):
            print(f"-- {c}")
            print(pd.concat([s.assign(layer="cell"), s2.assign(layer="token")]).pivot(index="method", columns="layer", values=c)
                  .reindex(ORDER).dropna(how="all").round(3).to_string())
    rr = []
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    for arm, run in (("pretrained (existing run, 1.30 M train tokens)", "tcell_uce"), ("pretrained, token-matched", "tcell_uce_pre16"),
                     ("random init, ESM-2 token table kept", "tcell_uce_randkeep"), ("random init, everything", "tcell_uce_rand")):
        dd = f"{ROOT}/dicts/{run}/L{L}_token"
        if not os.path.exists(f"{dd}/selection.json"):
            continue
        sel = json.load(open(f"{dd}/selection.json"))
        fs = json.load(open(f"{dd}/fit_summary.json"))
        meta = pd.read_parquet(f"{ROOT}/acts/{run}/meta.parquet")
        E = np.load(f"{ROOT}/acts/{run}/final_emb.npy")
        tr, va = (meta["split"] == "train").values, (meta["split"] == "val").values
        clf = LogisticRegression(max_iter=2000).fit(E[tr], meta["y"].values[tr])
        r = dict(arm=arm, run=run, layer=L, n_train_cells=int(tr.sum()), n_val_cells=int(va.sum()),
                 n_train_tokens=int(tr[np.load(f"{ROOT}/acts/{run}/tok_cell.npy")].sum()),
                 final_emb_probe_auroc_val=float(roc_auc_score(meta["y"].values[va], clf.decision_function(E[va]))))
        for fam in ("pca", "ica", "sae"):
            ks = [k for k in sel if k == fam or k.startswith(fam + "_s")]
            ft = [pd.read_parquet(f"{dd}/{k}.features.parquet") for k in ks]
            ft = [f_[f_["alive"]] for f_ in ft]
            r[f"{fam}_best_auroc_train"] = float(np.mean([f_["auroc_eff"].max() for f_ in ft]))
            r[f"{fam}_best_auroc_val_of_top_train"] = float(np.mean([max(v_, 1 - v_) for v_ in
                                                                    [f_.sort_values("auroc_eff", ascending=False)["auroc_val"].iloc[0] for f_ in ft]]))
            r[f"{fam}_frac_enriched"] = float(np.mean([sel[k]["frac_interpretable"] for k in ks]))
            r[f"{fam}_n_auroc_gt0.9"] = float(np.mean([(f_["auroc_eff"] > 0.9).sum() for f_ in ft]))
            r[f"{fam}_n_alive"] = float(np.mean([len(f_) for f_ in ft]))
            r[f"{fam}_val_fvu"] = float(np.mean([fs[k]["val_fvu"] for k in ks]))
        r["random_dirs_frac_enriched"] = float(sel["random"]["frac_interpretable"])
        r["n_sae_seeds"] = len([k for k in sel if k.startswith("sae_s")])
        fp = f"{ROOT}/acts/{run}/random_init_fingerprint.json"
        if os.path.exists(fp):
            fpj = json.load(open(fp))
            r["frac_params_reinitialised"] = sum(d["n"] for d in fpj.values() if d["changed"]) / sum(d["n"] for d in fpj.values())
            r["tensors_unchanged"] = ";".join(k for k, d in fpj.items() if not d["changed"])
        rr.append(r)
    if rr:
        rr = pd.DataFrame(rr)
        rr.insert(0, "control", "random-initialised network (select only)")
        out.append(rr)
        print(f"\n===== E(ii). random init, layer {L}")
        print(rr.drop(columns=["control"]).set_index("arm").T.to_string())
    if out:
        pd.concat(out, ignore_index=True).to_csv(f"{OUT}/uce_extra_controls.csv", index=False)
print("DONE")
