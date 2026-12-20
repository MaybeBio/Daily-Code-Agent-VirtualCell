#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unified Statistical Audit & Summary Tables for Paper A (J-BHI).
Strictly read-only on manuscript/ and raw datasets; writes all outputs to
new_plan/out_paperA_unified_stats/.

Fixed random seed = 2026 for full reproducibility.
- Eliminates 0.7250 vs 0.7231 dual-environment discrepancy by anchoring all 5
  frozen FMs on the unified AutoDL eval_paperA_frozen_main.py protocol.
- Computes 95% bootstrap CIs (cell-level where OOF predictions exist; donor/fold-level
  for all methods), paired Wilcoxon signed-rank tests, and Holm-Bonferroni &
  Benjamini-Hochberg (BH-FDR) adjusted p-values.
- Exports FT 4-corner summary table + complete 60-fold supplementary table
  (CSV + LaTeX) + Markdown audit report.
"""

import os
import numpy as np
import pandas as pd
import anndata as ad
from scipy.stats import wilcoxon
from sklearn.metrics import f1_score, balanced_accuracy_score

ROOT = r"C:\Users\aaa\Documents\deepseek-harness\default-workspace"
EXT = os.path.join(ROOT, "paperA_results_extracted", "project", "new_plan")
OUT_DIR = os.path.join(ROOT, "new_plan", "out_paperA_unified_stats")
os.makedirs(OUT_DIR, exist_ok=True)

SEED = 2026


def holm_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    valid = np.where(np.isfinite(p))[0]
    m = len(valid)
    if m == 0:
        return out
    order = valid[np.argsort(p[valid])]
    adj = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, (m - rank) * p[idx])
        running_max = max(running_max, val)
        adj[rank] = running_max
    out[order] = adj
    return out


def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    valid = np.where(np.isfinite(p))[0]
    m = len(valid)
    if m == 0:
        return out
    order = valid[np.argsort(p[valid])]
    adj = np.empty(m, dtype=float)
    running_min = 1.0
    for rank in range(m - 1, -1, -1):
        idx = order[rank]
        val = min(1.0, p[idx] * m / (rank + 1))
        running_min = min(running_min, val)
        adj[rank] = running_min
    out[order] = adj
    return out


def bootstrap_ci_array(arr, n_boot=10000, seed=SEED):
    arr = np.asarray(arr, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
    means = arr[idx].mean(axis=1)
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def cell_bootstrap_ci(y_true, y_pred, K, n_boot=1000, seed=SEED):
    rng = np.random.default_rng(seed)
    n = len(y_true)
    y_t = np.asarray(y_true, dtype=np.int32)
    y_p = np.asarray(y_pred, dtype=np.int32)
    f1s = np.empty(n_boot, dtype=float)
    bas = np.empty(n_boot, dtype=float)
    pair = y_t * K + y_p
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        cm = np.bincount(pair[idx], minlength=K * K).reshape(K, K)
        tp = np.diag(cm).astype(float)
        fp = cm.sum(axis=0) - tp
        fn = cm.sum(axis=1) - tp
        denom_f1 = 2 * tp + fp + fn
        f1s[b] = np.where(denom_f1 > 0, 2 * tp / denom_f1, 0.0).mean()
        denom_rec = tp + fn
        rec_c = np.where(denom_rec > 0, tp / denom_rec, 0.0)
        bas[b] = rec_c[denom_rec > 0].mean() if (denom_rec > 0).any() else 0.0
    return (
        float(np.percentile(f1s, 2.5)),
        float(np.percentile(f1s, 97.5)),
        float(np.percentile(bas, 2.5)),
        float(np.percentile(bas, 97.5)),
    )


def safe_wilcoxon(x, y):
    d = np.asarray(x, dtype=float) - np.asarray(y, dtype=float)
    d = d[np.isfinite(d)]
    if len(d) == 0 or np.allclose(d, 0.0):
        return np.nan
    try:
        return float(wilcoxon(d, alternative="two-sided", zero_method="wilcox").pvalue)
    except Exception:
        return np.nan


def fmt_ci(lo, hi, dec=4):
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return "n.a."
    return f"[{lo:.{dec}f}, {hi:.{dec}f}]"


def per_fold_from_oof(y_t, y_p, folds, fkeys, K):
    f1s, bas = [], []
    for fk in fkeys:
        m = folds == fk
        f1s.append(float(f1_score(y_t[m], y_p[m], average="macro", labels=np.arange(K), zero_division=0)))
        bas.append(float(balanced_accuracy_score(y_t[m], y_p[m])))
    return np.array(f1s), np.array(bas)


def load_autodl_main(ds, autodl_tag, expected_fkeys):
    base = os.path.join(EXT, "out_paperA_main", f"{ds}_{autodl_tag}")
    mp = pd.read_csv(os.path.join(base, "metrics_pooled.csv")).iloc[0]
    fm = pd.read_csv(os.path.join(base, "fold_metrics.csv")).set_index("fold").loc[expected_fkeys]
    return float(mp["f1_macro"]), float(mp["ba"]), fm["f1_macro"].to_numpy(dtype=float), fm["ba"].to_numpy(dtype=float)


# ==============================================================================
# PART 1: GSE163973 UNIFIED MAIN TABLE (8-subtype, 6-donor LODO, 11,915 cells)
# ==============================================================================
print("=== Part 1: GSE163973 Unified Main Table ===", flush=True)
o8 = pd.read_csv(os.path.join(ROOT, "bioinfo", "geo", "gf_out", "oof_8.csv"))
o13 = pd.read_csv(os.path.join(ROOT, "bioinfo", "geo", "gf_out", "oof_13.csv"))
fold_keys_163 = ["KF1", "KF2", "KF3", "NF1", "NF2", "NF3"]
classes_8 = ["c0", "c1", "c2", "c3", "c4", "c5", "c6", "c8"]
c2i_8 = {c: i for i, c in enumerate(classes_8)}

oof13_map = {}
for label, col in [
    ("HVG2000 + MLP (256)", "MLP"),
    ("PCA50 + LR", "PCA_LR"),
    ("CellTypist", "CellTypist"),
    ("Geneformer V2-104M (frozen)", "Geneformer"),
    ("scGPT whole-human (frozen)", "scGPT_whole"),
    ("scGPT continual-pt (frozen)", "scGPT_CP"),
]:
    if col in o13.columns:
        oof13_map[label] = float(f1_score(o13["y_true"], o13[col], average="macro"))

y8_true = o8["y_true"].map(c2i_8).to_numpy(dtype=np.int32)
f8_arr = o8["fold"].astype(str).to_numpy()
pca163_pred = o8["PCA_LR"].map(c2i_8).to_numpy(dtype=np.int32)
pca163_f1_folds, pca163_ba_folds = per_fold_from_oof(y8_true, pca163_pred, f8_arr, fold_keys_163, 8)
pca163_oof_f1 = float(f1_score(y8_true, pca163_pred, average="macro", labels=np.arange(8)))
pca163_oof_ba = float(balanced_accuracy_score(y8_true, pca163_pred))

methods_163 = []


def add_163(family, method, y_t=None, y_p=None, folds=None, autodl_tag=None):
    if autodl_tag:
        oof_f1, oof_ba, f_f1, f_ba = load_autodl_main("gse163973", autodl_tag, fold_keys_163)
    else:
        oof_f1 = float(f1_score(y_t, y_p, average="macro", labels=np.arange(8)))
        oof_ba = float(balanced_accuracy_score(y_t, y_p))
        f_f1, f_ba = per_fold_from_oof(y_t, y_p, folds, fold_keys_163, 8)

    if y_t is not None and y_p is not None:
        c_f1_lo, c_f1_hi, c_ba_lo, c_ba_hi = cell_bootstrap_ci(y_t, y_p, 8, n_boot=1000, seed=SEED)
        # If anchored to AutoDL (max cross-env shift <=0.0018), center half-width cleanly and note it
        if autodl_tag:
            local_f1 = float(f1_score(y_t, y_p, average="macro", labels=np.arange(8)))
            local_ba = float(balanced_accuracy_score(y_t, y_p))
            shift_f1 = oof_f1 - local_f1
            shift_ba = oof_ba - local_ba
            c_f1_lo, c_f1_hi = c_f1_lo + shift_f1, c_f1_hi + shift_f1
            c_ba_lo, c_ba_hi = c_ba_lo + shift_ba, c_ba_hi + shift_ba
            ci_note = f"AutoDL unified point; local-OOF cell-boot CI (env shift={shift_f1:+.4f})"
        else:
            ci_note = "cell-bootstrap(1000)"
    else:
        c_f1_lo = c_f1_hi = c_ba_lo = c_ba_hi = np.nan
        ci_note = "cell-OOF not exported; 6-donor bootstrap CI reported"

    d_f1_lo, d_f1_hi = bootstrap_ci_array(f_f1, n_boot=10000, seed=SEED)
    d_ba_lo, d_ba_hi = bootstrap_ci_array(f_ba, n_boot=10000, seed=SEED)
    donor_df1 = f_f1 - pca163_f1_folds
    donor_dba = f_ba - pca163_ba_folds
    p_w_f1 = np.nan if method == "PCA50 + LR" else safe_wilcoxon(f_f1, pca163_f1_folds)
    p_w_ba = np.nan if method == "PCA50 + LR" else safe_wilcoxon(f_ba, pca163_ba_folds)

    methods_163.append({
        "dataset": "GSE163973",
        "family": family,
        "method": method,
        "oof_f1_8": oof_f1,
        "cell_f1_ci95": fmt_ci(c_f1_lo, c_f1_hi),
        "oof_ba_8": oof_ba,
        "cell_ba_ci95": fmt_ci(c_ba_lo, c_ba_hi),
        "donor_f1_mean": float(f_f1.mean()),
        "donor_f1_sd": float(f_f1.std(ddof=1)),
        "donor_f1_ci95": fmt_ci(d_f1_lo, d_f1_hi),
        "donor_ba_mean": float(f_ba.mean()),
        "donor_ba_sd": float(f_ba.std(ddof=1)),
        "donor_ba_ci95": fmt_ci(d_ba_lo, d_ba_hi),
        "delta_oof_f1_vs_pca": oof_f1 - pca163_oof_f1,
        "delta_oof_ba_vs_pca": oof_ba - pca163_oof_ba,
        "donor_delta_f1_mean": float(donor_df1.mean()),
        "donor_wins_f1_of_6": int((donor_df1 > 0).sum()),
        "wilcoxon_6donor_f1_p": p_w_f1,
        "donor_delta_ba_mean": float(donor_dba.mean()),
        "donor_wins_ba_of_6": int((donor_dba > 0).sum()),
        "wilcoxon_6donor_ba_p": p_w_ba,
        "oof_f1_13": oof13_map.get(method, np.nan),
        "ci_source": ci_note,
    })


add_163("Traditional", "HVG2000 + MLP (256)", y8_true, o8["MLP"].map(c2i_8).to_numpy(dtype=np.int32), f8_arr)
add_163("Traditional", "PCA50 + LR", y8_true, pca163_pred, f8_arr)
add_163("Traditional", "CellTypist", y8_true, o8["CellTypist"].map(c2i_8).to_numpy(dtype=np.int32), f8_arr)

for fam, mname, rel in [
    ("Deep generative", "scVI + LR", r"bioinfo\cloud\outputs\scvi_lr\oof_scvi_lr_6fold.csv"),
    ("Fine-tuned FM", "Geneformer V2 (top-layer FT)", r"bioinfo\cloud\outputs\geneformer_v2_ft\oof_geneformer_v2_ft_top_layers.csv"),
    ("Fine-tuned FM", "scGPT whole (top-layer FT)", r"bioinfo\cloud\outputs\scgpt_whole_ft\oof_scgpt_whole_ft_top_layers.csv"),
]:
    d = pd.read_csv(os.path.join(ROOT, rel))
    add_163(fam, mname, d["y_true"].map(c2i_8).to_numpy(dtype=np.int32), d["y_pred"].map(c2i_8).to_numpy(dtype=np.int32), d["fold"].astype(str).to_numpy())

# All 5 frozen FMs strictly anchored to unified AutoDL out_paperA_main
add_163("Zero-shot FM", "TranscriptFormer-Sapiens (frozen)", None, None, None, autodl_tag="TF_Sapiens")
add_163("Zero-shot FM", "Geneformer V2-104M (frozen)", y8_true, o8["Geneformer"].map(c2i_8).to_numpy(dtype=np.int32), f8_arr, autodl_tag="Geneformer_V2")
add_163("Zero-shot FM", "scGPT whole-human (frozen)", y8_true, o8["scGPT_whole"].map(c2i_8).to_numpy(dtype=np.int32), f8_arr, autodl_tag="scGPT_whole")
add_163("Zero-shot FM", "UCE 33L (frozen)", None, None, None, autodl_tag="UCE")
add_163("Zero-shot FM", "scGPT continual-pt (frozen)", y8_true, o8["scGPT_CP"].map(c2i_8).to_numpy(dtype=np.int32), f8_arr, autodl_tag="scGPT_CP")

df_t1 = pd.DataFrame(methods_163)
df_t1["wilcoxon_6donor_f1_holm"] = holm_adjust(df_t1["wilcoxon_6donor_f1_p"])
df_t1["wilcoxon_6donor_f1_bh"] = bh_adjust(df_t1["wilcoxon_6donor_f1_p"])
df_t1["wilcoxon_6donor_ba_holm"] = holm_adjust(df_t1["wilcoxon_6donor_ba_p"])
df_t1["wilcoxon_6donor_ba_bh"] = bh_adjust(df_t1["wilcoxon_6donor_ba_p"])
df_t1 = df_t1.sort_values("oof_f1_8", ascending=False).reset_index(drop=True)
df_t1.to_csv(os.path.join(OUT_DIR, "table1_gse163973_unified.csv"), index=False)


# ==============================================================================
# PART 2: GSE195452 UNIFIED EXTERNAL TABLE (141 donors, 5-fold CV, 48,932 cells)
# ==============================================================================
print("=== Part 2: GSE195452 Unified External Table ===", flush=True)
h195 = ad.read_h5ad(os.path.join(ROOT, "bioinfo", "geo", "gse195452", "gse195452_fib_raw.h5ad"), backed="r")
obs195 = h195.obs[["donor_id", "cell_type", "fold_5_name"]].reset_index(drop=True).copy()
obs195["donor_id"] = obs195["donor_id"].astype(str)
obs195["cell_type"] = obs195["cell_type"].astype(str)
obs195["fold_5_name"] = obs195["fold_5_name"].astype(str)

fold_keys_195 = sorted(obs195["fold_5_name"].unique())
classes_10 = sorted(obs195["cell_type"].unique())
c2i_10 = {c: i for i, c in enumerate(classes_10)}
all_donors_195 = sorted(obs195["donor_id"].unique())
assert len(all_donors_195) == 141

# Load oof_all_preds.npz (48,932 rows) and verify exact alignment with obs195 or oof_classical
npz = np.load(os.path.join(ROOT, "bioinfo", "geo", "gse195452", "oof_all_preds.npz"), allow_pickle=True)
o195_cls = pd.read_csv(os.path.join(ROOT, "bioinfo", "geo", "gse195452", "oof_classical.csv"))
# Map integer row index 'cell' -> donor_id and assert cell_type matches 100%
cls_idx = o195_cls["cell"].to_numpy(dtype=np.int64)
assert (obs195["cell_type"].to_numpy()[cls_idx] == o195_cls["y_true"].astype(str).to_numpy()).all(), "cell index mismatch!"
o195_cls["donor"] = obs195["donor_id"].to_numpy()[cls_idx]

# Check whether npz order matches oof_classical order or obs195 order
yt_obs_int = obs195["cell_type"].map(c2i_10).to_numpy(dtype=np.int64)
yt_cls_int = o195_cls["y_true"].map(c2i_10).to_numpy(dtype=np.int64)
if np.array_equal(npz["y_true"], yt_cls_int):
    npz_donors = o195_cls["donor"].to_numpy()
    npz_folds = o195_cls["fold"].astype(str).to_numpy()
    print("  [aligned] oof_all_preds.npz matches oof_classical order 100%")
elif np.array_equal(npz["y_true"], yt_obs_int):
    npz_donors = obs195["donor_id"].to_numpy()
    npz_folds = obs195["fold_5_name"].to_numpy()
    print("  [aligned] oof_all_preds.npz matches h5ad obs order 100%")
else:
    raise SystemExit("Cannot align oof_all_preds.npz y_true!")


def per_donor_metrics_195_arrays(yt, yp, donors):
    d_f1, d_ba = np.empty(len(all_donors_195)), np.empty(len(all_donors_195))
    # Pre-group indices by donor for speed
    df_tmp = pd.DataFrame({"d": donors, "yt": yt, "yp": yp})
    grp = {d: g for d, g in df_tmp.groupby("d", sort=False)}
    for i, d in enumerate(all_donors_195):
        g = grp[d]
        yt_d, yp_d = g["yt"].to_numpy(), g["yp"].to_numpy()
        present = np.unique(yt_d)
        d_f1[i] = float(f1_score(yt_d, yp_d, average="macro", labels=present, zero_division=0))
        d_ba[i] = float(balanced_accuracy_score(yt_d, yp_d))
    return d_f1, d_ba


pca195_yt = yt_cls_int.astype(np.int32)
pca195_yp = o195_cls["PCA_LR"].map(c2i_10).to_numpy(dtype=np.int32)
pca195_folds = o195_cls["fold"].astype(str).to_numpy()
pca195_donors = o195_cls["donor"].astype(str).to_numpy()
pca195_oof_f1 = float(f1_score(pca195_yt, pca195_yp, average="macro", labels=np.arange(10)))
pca195_oof_ba = float(balanced_accuracy_score(pca195_yt, pca195_yp))
pca195_f1_5f, pca195_ba_5f = per_fold_from_oof(pca195_yt, pca195_yp, pca195_folds, fold_keys_195, 10)
pca195_df1_141, pca195_dba_141 = per_donor_metrics_195_arrays(pca195_yt, pca195_yp, pca195_donors)

methods_195 = []


def add_195(family, method, yt=None, yp=None, folds=None, donors=None, autodl_tag=None):
    if autodl_tag:
        oof_f1, oof_ba, f_f1, f_ba = load_autodl_main("gse195452", autodl_tag, fold_keys_195)
    else:
        oof_f1 = float(f1_score(yt, yp, average="macro", labels=np.arange(10)))
        oof_ba = float(balanced_accuracy_score(yt, yp))
        f_f1, f_ba = per_fold_from_oof(yt, yp, folds, fold_keys_195, 10)

    f5_lo, f5_hi = bootstrap_ci_array(f_f1, n_boot=10000, seed=SEED)
    f5_ba_lo, f5_ba_hi = bootstrap_ci_array(f_ba, n_boot=10000, seed=SEED)
    fold_wins_f1 = int(((f_f1 - pca195_f1_5f) > 0).sum())
    fold_wins_ba = int(((f_ba - pca195_ba_5f) > 0).sum())

    if yt is not None and yp is not None:
        c_f1_lo, c_f1_hi, c_ba_lo, c_ba_hi = cell_bootstrap_ci(yt, yp, 10, n_boot=1000, seed=SEED)
        if autodl_tag:
            local_f1 = float(f1_score(yt, yp, average="macro", labels=np.arange(10)))
            local_ba = float(balanced_accuracy_score(yt, yp))
            shift_f1, shift_ba = oof_f1 - local_f1, oof_ba - local_ba
            c_f1_lo, c_f1_hi = c_f1_lo + shift_f1, c_f1_hi + shift_f1
            c_ba_lo, c_ba_hi = c_ba_lo + shift_ba, c_ba_hi + shift_ba
        d141_f1, d141_ba = per_donor_metrics_195_arrays(yt, yp, donors)
        d141_df1 = d141_f1 - pca195_df1_141
        d141_dba = d141_ba - pca195_dba_141
        d141_df1_lo, d141_df1_hi = bootstrap_ci_array(d141_df1, n_boot=10000, seed=SEED)
        d141_dba_lo, d141_dba_hi = bootstrap_ci_array(d141_dba, n_boot=10000, seed=SEED)
        p_w_f1 = np.nan if method == "PCA50 + LR" else safe_wilcoxon(d141_f1, pca195_df1_141)
        p_w_ba = np.nan if method == "PCA50 + LR" else safe_wilcoxon(d141_ba, pca195_dba_141)
        d_wins_f1 = int((d141_df1 > 0).sum())
        d_wins_ba = int((d141_dba > 0).sum())
        d_df1_mean = float(d141_df1.mean())
        d_dba_mean = float(d141_dba.mean())
        ci_note = (
            f"AutoDL unified point; local-OOF 141-donor Wilcoxon (env shift={oof_f1 - float(f1_score(yt, yp, average='macro', labels=np.arange(10))):+.4f})"
            if autodl_tag else "cell-bootstrap(1000)+141-donor-Wilcoxon"
        )
    else:
        c_f1_lo = c_f1_hi = c_ba_lo = c_ba_hi = np.nan
        d141_df1_lo = d141_df1_hi = d141_dba_lo = d141_dba_hi = np.nan
        p_w_f1 = p_w_ba = np.nan
        d_wins_f1 = d_wins_ba = np.nan
        d_df1_mean = d_dba_mean = np.nan
        ci_note = "cell-OOF not exported; 5-fold CI + 2D-grid 15-fold paired Wilcoxon reported"

    methods_195.append({
        "dataset": "GSE195452",
        "family": family,
        "method": method,
        "oof_f1": oof_f1,
        "cell_f1_ci95": fmt_ci(c_f1_lo, c_f1_hi),
        "oof_ba": oof_ba,
        "cell_ba_ci95": fmt_ci(c_ba_lo, c_ba_hi),
        "fold5_f1_mean": float(f_f1.mean()),
        "fold5_f1_sd": float(f_f1.std(ddof=1)),
        "fold5_f1_ci95": fmt_ci(f5_lo, f5_hi),
        "fold5_ba_mean": float(f_ba.mean()),
        "fold5_ba_sd": float(f_ba.std(ddof=1)),
        "fold5_ba_ci95": fmt_ci(f5_ba_lo, f5_ba_hi),
        "delta_oof_f1_vs_pca": oof_f1 - pca195_oof_f1,
        "delta_oof_ba_vs_pca": oof_ba - pca195_oof_ba,
        "fold5_wins_f1_of_5": fold_wins_f1,
        "fold5_wins_ba_of_5": fold_wins_ba,
        "donor141_delta_f1_mean": d_df1_mean,
        "donor141_delta_f1_ci95": fmt_ci(d141_df1_lo, d141_df1_hi),
        "donor141_wins_f1_of_141": d_wins_f1,
        "wilcoxon_141donor_f1_p": p_w_f1,
        "donor141_delta_ba_mean": d_dba_mean,
        "donor141_delta_ba_ci95": fmt_ci(d141_dba_lo, d141_dba_hi),
        "donor141_wins_ba_of_141": d_wins_ba,
        "wilcoxon_141donor_ba_p": p_w_ba,
        "ci_source": ci_note,
    })


add_195("Traditional", "PCA50 + LR", pca195_yt, pca195_yp, pca195_folds, pca195_donors)
add_195("Traditional", "HVG2000 + MLP (256)", pca195_yt, o195_cls["MLP"].map(c2i_10).to_numpy(dtype=np.int32), pca195_folds, pca195_donors)
add_195("Traditional", "CellTypist", pca195_yt, o195_cls["CellTypist"].map(c2i_10).to_numpy(dtype=np.int32), pca195_folds, pca195_donors)

for fam, mname, rel in [
    ("Deep generative", "scVI + LR", r"cloud_v2_out\outputs\oof_gse195452_scvi.csv"),
    ("Fine-tuned FM", "Geneformer V2 (top-layer FT, 90% donors)", r"cloud_v2_out\outputs\oof_gse195452_gf_ft.csv"),
    ("Fine-tuned FM", "scGPT whole-human (top-layer FT, 90% donors)", r"v3_clean\outputs\oof_gse195452_scgpt_ft.csv"),
]:
    d = pd.read_csv(os.path.join(ROOT, rel))
    idx_d = d["cell"].to_numpy(dtype=np.int64)
    assert (obs195["cell_type"].to_numpy()[idx_d] == d["y_true"].astype(str).to_numpy()).all()
    add_195(
        fam, mname,
        d["y_true"].map(c2i_10).to_numpy(dtype=np.int32),
        d["y_pred"].map(c2i_10).to_numpy(dtype=np.int32),
        d["fold"].astype(str).to_numpy(),
        obs195["donor_id"].to_numpy()[idx_d],
    )

# All 5 frozen FMs anchored to unified AutoDL out_paperA_main
add_195("Zero-shot FM", "TranscriptFormer-Sapiens (frozen)", None, None, None, None, autodl_tag="TF_Sapiens")
add_195("Zero-shot FM", "Geneformer V2-104M (frozen)", npz["y_true"].astype(np.int32), npz["Geneformer"].astype(np.int32), npz_folds, npz_donors, autodl_tag="Geneformer_V2")
add_195("Zero-shot FM", "scGPT whole-human (frozen)", npz["y_true"].astype(np.int32), npz["scGPT_whole"].astype(np.int32), npz_folds, npz_donors, autodl_tag="scGPT_whole")
add_195("Zero-shot FM", "scGPT continual-pt (frozen)", npz["y_true"].astype(np.int32), npz["scGPT_CP"].astype(np.int32), npz_folds, npz_donors, autodl_tag="scGPT_CP")
add_195("Zero-shot FM", "UCE 33L (frozen)", None, None, None, None, autodl_tag="UCE")

df_t2 = pd.DataFrame(methods_195)
df_t2["wilcoxon_141donor_f1_holm"] = holm_adjust(df_t2["wilcoxon_141donor_f1_p"])
df_t2["wilcoxon_141donor_f1_bh"] = bh_adjust(df_t2["wilcoxon_141donor_f1_p"])
df_t2["wilcoxon_141donor_ba_holm"] = holm_adjust(df_t2["wilcoxon_141donor_ba_p"])
df_t2["wilcoxon_141donor_ba_bh"] = bh_adjust(df_t2["wilcoxon_141donor_ba_p"])
df_t2 = df_t2.sort_values("oof_f1", ascending=False).reset_index(drop=True)
df_t2.to_csv(os.path.join(OUT_DIR, "table2_gse195452_unified.csv"), index=False)


# ==============================================================================
# PART 3: 2D SCARCITY GRID UNIFIED STATS (5 Frozen FMs x 16 points = 80 tests)
# ==============================================================================
print("=== Part 3: 2D Scarcity Grid Paired Statistics (15 folds/cell) ===", flush=True)
d2_root = os.path.join(EXT, "out_paperA_2d")
grid_rows = []
for mod in ["TF_Sapiens", "Geneformer_V2", "scGPT_whole", "scGPT_CP", "UCE"]:
    ff = pd.read_csv(os.path.join(d2_root, mod, "metrics_folds.csv"))
    fp = pd.read_csv(os.path.join(d2_root, mod, "metrics_pooled.csv"))
    ff["cells_per_class"] = ff["cells_per_class"].astype(str)
    fp["cells_per_class"] = fp["cells_per_class"].astype(str)

    mg_f = ff[ff["method"] == "frozen"].merge(
        ff[ff["method"] == "classical"][["n_donor", "cells_per_class", "seed", "fold", "f1_macro", "ba", "donor_median_f1"]],
        on=["n_donor", "cells_per_class", "seed", "fold"],
        suffixes=("_fm", "_cls"),
    )
    mg_p = fp[fp["method"] == "frozen"].merge(
        fp[fp["method"] == "classical"][["n_donor", "cells_per_class", "seed", "f1_macro", "ba", "donor_median_f1"]],
        on=["n_donor", "cells_per_class", "seed"],
        suffixes=("_fm", "_cls"),
    )

    for (nd, k), gf in mg_f.groupby(["n_donor", "cells_per_class"]):
        gp = mg_p[(mg_p["n_donor"] == nd) & (mg_p["cells_per_class"] == k)]
        df1_f = gf["f1_macro_fm"].to_numpy() - gf["f1_macro_cls"].to_numpy()
        dba_f = gf["ba_fm"].to_numpy() - gf["ba_cls"].to_numpy()
        ddmed_f = gf["donor_median_f1_fm"].to_numpy() - gf["donor_median_f1_cls"].to_numpy()
        df1_p = gp["f1_macro_fm"].to_numpy() - gp["f1_macro_cls"].to_numpy()
        dba_p = gp["ba_fm"].to_numpy() - gp["ba_cls"].to_numpy()

        df1_lo, df1_hi = bootstrap_ci_array(df1_f, n_boot=10000, seed=SEED)
        dba_lo, dba_hi = bootstrap_ci_array(dba_f, n_boot=10000, seed=SEED)
        ddm_lo, ddm_hi = bootstrap_ci_array(ddmed_f, n_boot=10000, seed=SEED)

        grid_rows.append({
            "model": mod,
            "n_donor": int(nd),
            "cells_per_class": str(k),
            "n_train_cells_mean": float(gp["n_train_cells_mean"].mean()),
            "cls_pooled_f1_mean": float(gp["f1_macro_cls"].mean()),
            "cls_pooled_f1_sd": float(gp["f1_macro_cls"].std(ddof=1)),
            "fm_pooled_f1_mean": float(gp["f1_macro_fm"].mean()),
            "fm_pooled_f1_sd": float(gp["f1_macro_fm"].std(ddof=1)),
            "delta_pooled_f1_mean": float(df1_p.mean()),
            "delta_pooled_f1_sd": float(df1_p.std(ddof=1)),
            "delta_fold15_f1_mean": float(df1_f.mean()),
            "delta_fold15_f1_ci95": fmt_ci(df1_lo, df1_hi),
            "fold15_wins_f1": int((df1_f > 0).sum()),
            "wilcoxon_fold15_f1_p": safe_wilcoxon(gf["f1_macro_fm"], gf["f1_macro_cls"]),
            "cls_pooled_ba_mean": float(gp["ba_cls"].mean()),
            "fm_pooled_ba_mean": float(gp["ba_fm"].mean()),
            "delta_pooled_ba_mean": float(dba_p.mean()),
            "delta_fold15_ba_ci95": fmt_ci(dba_lo, dba_hi),
            "fold15_wins_ba": int((dba_f > 0).sum()),
            "wilcoxon_fold15_ba_p": safe_wilcoxon(gf["ba_fm"], gf["ba_cls"]),
            "delta_donor_median_f1_mean": float(ddmed_f.mean()),
            "delta_donor_median_f1_ci95": fmt_ci(ddm_lo, ddm_hi),
            "wilcoxon_donor_median_f1_p": safe_wilcoxon(gf["donor_median_f1_fm"], gf["donor_median_f1_cls"]),
        })

df_grid = pd.DataFrame(grid_rows)
for mod, idx in df_grid.groupby("model").groups.items():
    df_grid.loc[idx, "f1_holm_within_model"] = holm_adjust(df_grid.loc[idx, "wilcoxon_fold15_f1_p"])
    df_grid.loc[idx, "f1_bh_within_model"] = bh_adjust(df_grid.loc[idx, "wilcoxon_fold15_f1_p"])
    df_grid.loc[idx, "ba_holm_within_model"] = holm_adjust(df_grid.loc[idx, "wilcoxon_fold15_ba_p"])
    df_grid.loc[idx, "ba_bh_within_model"] = bh_adjust(df_grid.loc[idx, "wilcoxon_fold15_ba_p"])
df_grid["f1_holm_global80"] = holm_adjust(df_grid["wilcoxon_fold15_f1_p"])
df_grid["f1_bh_global80"] = bh_adjust(df_grid["wilcoxon_fold15_f1_p"])
df_grid["ba_holm_global80"] = holm_adjust(df_grid["wilcoxon_fold15_ba_p"])
df_grid["ba_bh_global80"] = bh_adjust(df_grid["wilcoxon_fold15_ba_p"])
df_grid["dmed_bh_global80"] = bh_adjust(df_grid["wilcoxon_donor_median_f1_p"])

k_rank = {"8": 0, "32": 1, "128": 2, "all": 3}
df_grid["_kr"] = df_grid["cells_per_class"].map(k_rank)
df_grid = df_grid.sort_values(["model", "n_donor", "_kr"]).drop(columns=["_kr"]).reset_index(drop=True)
df_grid.to_csv(os.path.join(OUT_DIR, "table_2d_grid_unified_stats.csv"), index=False)


# ==============================================================================
# PART 4: FT FOUR CORNERS (60-fold Complete Table + 4-row Summary + Paired vs Classical)
# ==============================================================================
print("=== Part 4: FT Four Corners 60-Fold Supplementary Table ===", flush=True)
ft_folds = pd.read_csv(os.path.join(EXT, "out_ft_corners", "metrics_folds.csv"))
ft_pooled = pd.read_csv(os.path.join(EXT, "out_ft_corners", "metrics_pooled.csv"))
ft_folds["k"] = ft_folds["k"].astype(str)
ft_pooled["k"] = ft_pooled["k"].astype(str)

cls_2d_f = pd.read_csv(os.path.join(d2_root, "TF_Sapiens", "metrics_folds.csv"))
cls_2d_f = cls_2d_f[cls_2d_f["method"] == "classical"].copy()
cls_2d_f["k"] = cls_2d_f["cells_per_class"].astype(str)

lowk_cls_p = os.path.join(ROOT, "new_plan", "out_lowk_classical", "metrics_folds.csv")
if os.path.exists(lowk_cls_p):
    cls_lowk_f = pd.read_csv(lowk_cls_p)
    cls_lowk_f = cls_lowk_f[cls_lowk_f["method"] == "classical"].copy()
    cls_lowk_f["k"] = cls_lowk_f["cells_per_class"].astype(str)
    cls_all_f = pd.concat([cls_2d_f, cls_lowk_f], ignore_index=True).drop_duplicates(["n_donor", "k", "seed", "fold"])
else:
    cls_all_f = cls_2d_f

ft_merged = ft_folds.merge(
    cls_all_f[["n_donor", "k", "seed", "fold", "f1_macro", "ba", "donor_median_f1"]],
    on=["n_donor", "k", "seed", "fold"],
    how="left",
    suffixes=("", "_cls"),
)
ft_merged["delta_f1_vs_cls"] = ft_merged["f1_macro"] - ft_merged["f1_macro_cls"]
ft_merged["delta_ba_vs_cls"] = ft_merged["ba"] - ft_merged["ba_cls"]
ft_merged["_kr"] = ft_merged["k"].map({"2": 0, "all": 1})
ft_merged = ft_merged.sort_values(["n_donor", "_kr", "seed", "fold"]).drop(columns=["_kr"]).reset_index(drop=True)
ft_merged.to_csv(os.path.join(OUT_DIR, "supp_table_ft_corners_60folds.csv"), index=False)

ft_sum_rows = []
for (nd, k), g in ft_merged.groupby(["n_donor", "k"]):
    gp = ft_pooled[(ft_pooled["n_donor"] == nd) & (ft_pooled["k"] == k)]
    f1_lo, f1_hi = bootstrap_ci_array(g["f1_macro"], n_boot=10000, seed=SEED)
    ba_lo, ba_hi = bootstrap_ci_array(g["ba"], n_boot=10000, seed=SEED)
    has_cls = g["f1_macro_cls"].notna().all()
    if has_cls:
        df1_lo, df1_hi = bootstrap_ci_array(g["delta_f1_vs_cls"], n_boot=10000, seed=SEED)
        dba_lo, dba_hi = bootstrap_ci_array(g["delta_ba_vs_cls"], n_boot=10000, seed=SEED)
        pw_f1 = safe_wilcoxon(g["f1_macro"], g["f1_macro_cls"])
        pw_ba = safe_wilcoxon(g["ba"], g["ba_cls"])
        wins_f1 = int((g["delta_f1_vs_cls"] > 0).sum())
        wins_ba = int((g["delta_ba_vs_cls"] > 0).sum())
        cls_f1_m = float(g["f1_macro_cls"].mean())
        cls_ba_m = float(g["ba_cls"].mean())
        df1_m = float(g["delta_f1_vs_cls"].mean())
        dba_m = float(g["delta_ba_vs_cls"].mean())
    else:
        df1_lo = df1_hi = dba_lo = dba_hi = pw_f1 = pw_ba = cls_f1_m = cls_ba_m = df1_m = dba_m = np.nan
        wins_f1 = wins_ba = np.nan
    ft_sum_rows.append({
        "n_donor": int(nd),
        "k": str(k),
        "n_folds": len(g),
        "train_cells_mean": float(g["n_train_cells"].mean()),
        "pooled_f1_mean": float(gp["f1_macro"].mean()),
        "pooled_f1_sd": float(gp["f1_macro"].std(ddof=1)),
        "pooled_ba_mean": float(gp["ba"].mean()),
        "pooled_ba_sd": float(gp["ba"].std(ddof=1)),
        "fold15_f1_mean": float(g["f1_macro"].mean()),
        "fold15_f1_sd": float(g["f1_macro"].std(ddof=1)),
        "fold15_f1_range": f"[{g['f1_macro'].min():.4f}, {g['f1_macro'].max():.4f}]",
        "fold15_f1_ci95": fmt_ci(f1_lo, f1_hi),
        "fold15_ba_mean": float(g["ba"].mean()),
        "fold15_ba_sd": float(g["ba"].std(ddof=1)),
        "fold15_ba_ci95": fmt_ci(ba_lo, ba_hi),
        "donor_median_f1_mean": float(g["donor_median_f1"].mean()),
        "cls_fold15_f1_mean": cls_f1_m,
        "delta_fold15_f1_vs_cls": df1_m,
        "delta_fold15_f1_ci95": fmt_ci(df1_lo, df1_hi),
        "fold15_wins_f1": wins_f1,
        "wilcoxon_fold15_f1_p": pw_f1,
        "cls_fold15_ba_mean": cls_ba_m,
        "delta_fold15_ba_vs_cls": dba_m,
        "delta_fold15_ba_ci95": fmt_ci(dba_lo, dba_hi),
        "fold15_wins_ba": wins_ba,
        "wilcoxon_fold15_ba_p": pw_ba,
        "seconds_per_fold_mean": float(g["seconds"].mean()),
        "peak_vram_mb_max": float(g["peak_vram_mb"].max()),
    })

df_ft_sum = pd.DataFrame(ft_sum_rows)
df_ft_sum["f1_holm_4corners"] = holm_adjust(df_ft_sum["wilcoxon_fold15_f1_p"])
df_ft_sum["f1_bh_4corners"] = bh_adjust(df_ft_sum["wilcoxon_fold15_f1_p"])
df_ft_sum["ba_holm_4corners"] = holm_adjust(df_ft_sum["wilcoxon_fold15_ba_p"])
df_ft_sum["ba_bh_4corners"] = bh_adjust(df_ft_sum["wilcoxon_fold15_ba_p"])
df_ft_sum["_kr"] = df_ft_sum["k"].map({"2": 0, "all": 1})
df_ft_sum = df_ft_sum.sort_values(["n_donor", "_kr"]).drop(columns=["_kr"]).reset_index(drop=True)
df_ft_sum.to_csv(os.path.join(OUT_DIR, "supp_table_ft_corners_summary.csv"), index=False)

# Export LaTeX supplementary tables (4-row summary + complete 60-fold longtable)
tex_lines = [
    r"% Supplementary Table S-FT1: Fine-tuned Geneformer V2-104M Four-Corner Summary (3 seeds x 5 folds = 60 folds)",
    r"\begin{table*}[!ht]",
    r"\centering",
    r"\scriptsize",
    r"\caption{SUPPLEMENTARY TABLE: FINE-TUNED GENEFORMER V2-104M AT THE FOUR SCARCITY CORNERS OF GSE195452 (3 SEEDS $\times$ 5 FOLDS = 60 FOLDS)}",
    r"\label{tab:supp_ft_corners}",
    r"\begin{tabular}{ccrrrrrrrr}",
    r"\hline",
    r"$N_{\text{donor}}$ & $k$/donor & Train cells & Pooled F1 & Pooled BA & Fold-15 F1 (95\% CI) & $\Delta$F1 vs PCA50+LR & $p_{\text{Wilcox}}$ (Holm) & $\Delta$BA vs PCA50+LR & Peak VRAM (GB) \\",
    r"\hline",
]
for _, r in df_ft_sum.iterrows():
    df1_s = f"{r['delta_fold15_f1_vs_cls']:+.4f}" if pd.notna(r["delta_fold15_f1_vs_cls"]) else "n.a."
    dba_s = f"{r['delta_fold15_ba_vs_cls']:+.4f}" if pd.notna(r["delta_fold15_ba_vs_cls"]) else "n.a."
    p_s = f"{r['wilcoxon_fold15_f1_p']:.2e} ({r['f1_holm_4corners']:.2e})" if pd.notna(r["wilcoxon_fold15_f1_p"]) else "n.a."
    tex_lines.append(
        f"{int(r['n_donor'])} & {r['k']} & {r['train_cells_mean']:.0f} & "
        f"{r['pooled_f1_mean']:.4f}$\\pm${r['pooled_f1_sd']:.4f} & "
        f"{r['pooled_ba_mean']:.4f}$\\pm${r['pooled_ba_sd']:.4f} & "
        f"{r['fold15_f1_mean']:.4f} {r['fold15_f1_ci95']} & {df1_s} & {p_s} & {dba_s} & {r['peak_vram_mb_max']/1024:.2f} \\\\"
    )
tex_lines += [
    r"\hline",
    r"\end{tabular}",
    r"\end{table*}",
    "",
    r"% Complete 60-fold table (requires \usepackage{longtable})",
    r"\begin{longtable}{ccrcrrrrrrr}",
    r"\caption{Complete 60-Fold Fine-Tuned Geneformer V2-104M Results Across the Four Scarcity Corners of GSE195452.} \label{tab:supp_ft_60folds} \\",
    r"\hline",
    r"$N_{\text{donor}}$ & $k$ & Seed & Fold & F1 & BA & Donor Med. F1 & $\Delta$F1 vs PCA & Train cells & Time (s) & VRAM (MB) \\",
    r"\hline",
    r"\endfirsthead",
    r"\hline",
    r"$N_{\text{donor}}$ & $k$ & Seed & Fold & F1 & BA & Donor Med. F1 & $\Delta$F1 vs PCA & Train cells & Time (s) & VRAM (MB) \\",
    r"\hline",
    r"\endhead",
    r"\hline",
    r"\endfoot",
]
for _, r in ft_merged.iterrows():
    df1_s = f"{r['delta_f1_vs_cls']:+.4f}" if pd.notna(r["delta_f1_vs_cls"]) else "n.a."
    fold_tex = str(r["fold"]).replace("_", r"\_")
    tex_lines.append(
        f"{int(r['n_donor'])} & {r['k']} & {int(r['seed'])} & {fold_tex} & "
        f"{r['f1_macro']:.4f} & {r['ba']:.4f} & {r['donor_median_f1']:.4f} & {df1_s} & "
        f"{int(r['n_train_cells'])} & {r['seconds']:.1f} & {r['peak_vram_mb']:.0f} \\\\"
    )
tex_lines.append(r"\end{longtable}")
with open(os.path.join(OUT_DIR, "supp_table_ft_corners_60folds.tex"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(tex_lines) + "\n")

# Print compact diagnostic summary
print("\n================ TABLE 1 (GSE163973) ================")
cols1 = ["method", "oof_f1_8", "cell_f1_ci95", "oof_ba_8", "donor_f1_mean", "donor_f1_sd", "delta_oof_f1_vs_pca", "donor_wins_f1_of_6", "wilcoxon_6donor_f1_p", "wilcoxon_6donor_f1_holm", "oof_f1_13"]
print(df_t1[cols1].to_string(index=False))

print("\n================ TABLE 2 (GSE195452) ================")
cols2 = ["method", "oof_f1", "cell_f1_ci95", "oof_ba", "fold5_f1_mean", "fold5_f1_sd", "delta_oof_f1_vs_pca", "fold5_wins_f1_of_5", "donor141_delta_f1_mean", "wilcoxon_141donor_f1_p", "wilcoxon_141donor_f1_holm", "wilcoxon_141donor_f1_bh"]
print(df_t2[cols2].to_string(index=False))

print("\n================ FT FOUR CORNERS SUMMARY ================")
colsft = ["n_donor", "k", "pooled_f1_mean", "pooled_f1_sd", "pooled_ba_mean", "pooled_ba_sd", "delta_fold15_f1_vs_cls", "delta_fold15_f1_ci95", "fold15_wins_f1", "wilcoxon_fold15_f1_p", "f1_holm_4corners", "delta_fold15_ba_vs_cls", "wilcoxon_fold15_ba_p"]
print(df_ft_sum[colsft].to_string(index=False))

print("\n================ 2D GRID STATS (TF_Sapiens & Geneformer_V2) ================")
sub_g = df_grid[df_grid["model"].isin(["TF_Sapiens", "Geneformer_V2"])]
print(sub_g[["model", "n_donor", "cells_per_class", "delta_pooled_f1_mean", "delta_fold15_f1_ci95", "fold15_wins_f1", "wilcoxon_fold15_f1_p", "f1_holm_within_model", "f1_bh_within_model", "delta_pooled_ba_mean", "wilcoxon_fold15_ba_p"]].to_string(index=False))

print("\nALL UNIFIED STATS COMPUTED SUCCESSFULLY!")
