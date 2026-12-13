import json
import os
import time
import warnings
warnings.filterwarnings("ignore")

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import sklearn.linear_model as _lm

# Exact sklearn 1.9.1 compatibility shim used by collect_oof.py for CellTypist
_OrigLR = _lm.LogisticRegression

class _LRCompat(_OrigLR):
    def __init__(self, penalty="l2", *, dual=False, tol=1e-4, C=1.0, fit_intercept=True,
                 intercept_scaling=1, class_weight=None, random_state=None, solver="lbfgs",
                 max_iter=100, multi_class=None, verbose=0, warm_start=False, n_jobs=None):
        super().__init__(penalty=penalty, dual=dual, tol=tol, C=C, fit_intercept=fit_intercept,
                         intercept_scaling=intercept_scaling, class_weight=class_weight,
                         random_state=random_state, solver=solver, max_iter=max_iter,
                         verbose=verbose, warm_start=warm_start, n_jobs=n_jobs)
        self.multi_class = multi_class if multi_class is not None else "auto"

_lm.LogisticRegression = _LRCompat

import celltypist
from sklearn.decomposition import PCA
from sklearn.metrics import balanced_accuracy_score, f1_score
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.utils.class_weight import compute_sample_weight

H5AD = os.environ.get("GSE163973_H5AD", "data/gse163973_fib.h5ad")
OUT_DIR = os.environ.get("OUT_DIR", "outputs/planC_sensitivity")
os.makedirs(OUT_DIR, exist_ok=True)

CLASSES_8 = ["c0", "c1", "c2", "c3", "c4", "c5", "c6", "c8"]
CLASS_TO_IDX = {c: i for i, c in enumerate(CLASSES_8)}
FOLDS_6 = ["KF1", "KF2", "KF3", "NF1", "NF2", "NF3"]

t_all = time.time()
a = ad.read_h5ad(H5AD)
a.obs["cluster"] = a.obs["cluster"].astype(str)
a.obs["src"] = a.obs["src"].astype(str)
a.obs["orig_cell"] = np.arange(a.n_obs, dtype=np.int64)

sub = a[a.obs["cluster"].isin(CLASSES_8)].copy()
assert sub.n_obs == 11915, f"Expected 11915 cells, got {sub.n_obs}"
y_all = sub.obs["cluster"].to_numpy()
don_all = sub.obs["src"].to_numpy()
orig_cells = sub.obs["orig_cell"].to_numpy()

# Check whether sklearn MLPClassifier supports sample_weight natively
import inspect
mlp_sig = inspect.signature(MLPClassifier.fit)
print(f"MLPClassifier.fit signature: {mlp_sig}", flush=True)
has_sw = "sample_weight" in mlp_sig.parameters

preds_oof = {
    "PCA50_LR": np.empty(len(y_all), dtype=object),
    "MLP_unweighted": np.empty(len(y_all), dtype=object),
    "MLP_balanced": np.empty(len(y_all), dtype=object),
    "CellTypist_mvFalse": np.empty(len(y_all), dtype=object),
    "CellTypist_mvTrue": np.empty(len(y_all), dtype=object),
}
timings = {k: 0.0 for k in preds_oof}
mlp_balanced_mode = "sklearn_sample_weight" if has_sw else "pytorch_weighted_ce"

for fold in FOLDS_6:
    tr = don_all != fold
    te = ~tr
    t0 = time.time()
    Xtr = sp.csr_matrix(sub.X[np.where(tr)[0]])
    Xte = sp.csr_matrix(sub.X[np.where(te)[0]])
    # Exact HVG & normalization matching collect_oof.py
    mu = np.asarray(Xtr.mean(0)).ravel()
    sq = np.asarray(Xtr.multiply(Xtr).mean(0)).ravel()
    hidx = np.argsort(sq - mu * mu)[-2000:]
    Dtr = Xtr[:, hidx].toarray()
    Dte = Xte[:, hidx].toarray()
    Dtr = np.log1p(Dtr / np.clip(Dtr.sum(1, keepdims=True), 1, None) * 1e4)
    Dte = np.log1p(Dte / np.clip(Dte.sum(1, keepdims=True), 1, None) * 1e4)
    prep_sec = time.time() - t0

    # 1. PCA50 + LR (reference check)
    t1 = time.time()
    sca = StandardScaler().fit(Dtr)
    Dtr_s = sca.transform(Dtr)
    Dte_s = sca.transform(Dte)
    pca = PCA(50, random_state=0).fit(Dtr_s)
    pr_pca = _OrigLR(max_iter=2000, class_weight="balanced").fit(pca.transform(Dtr_s), y_all[tr]).predict(pca.transform(Dte_s))
    preds_oof["PCA50_LR"][te] = pr_pca
    timings["PCA50_LR"] += prep_sec + (time.time() - t1)

    # 2. MLP unweighted (exact reference check)
    t2 = time.time()
    mlp_u = MLPClassifier(hidden_layer_sizes=(256,), max_iter=400, early_stopping=True, random_state=0)
    mlp_u.fit(Dtr_s, y_all[tr])
    preds_oof["MLP_unweighted"][te] = mlp_u.predict(Dte_s)
    timings["MLP_unweighted"] += prep_sec + (time.time() - t2)

    # 3. MLP balanced (exact same hyperparameters, only adding balanced sample_weight!)
    t3 = time.time()
    sw_tr = compute_sample_weight("balanced", y_all[tr])
    mlp_b = MLPClassifier(hidden_layer_sizes=(256,), max_iter=400, early_stopping=True, random_state=0)
    mlp_b.fit(Dtr_s, y_all[tr], sample_weight=sw_tr)
    preds_oof["MLP_balanced"][te] = mlp_b.predict(Dte_s)
    timings["MLP_balanced"] += prep_sec + (time.time() - t3)

    # 4 & 5. CellTypist (mv=False reference + mv=True test)
    t4 = time.time()
    atr = ad.AnnData(Dtr)
    atr.obs["cluster"] = y_all[tr]
    atr.var_names = [str(i) for i in hidx]
    ate = ad.AnnData(Dte)
    ate.var_names = [str(i) for i in hidx]
    m_ct = celltypist.train(atr, labels="cluster", n_jobs=1, feature_selection=False)
    t_ct_train = time.time() - t4

    t4a = time.time()
    ann_false = celltypist.annotate(ate, model=m_ct, majority_voting=False)
    preds_oof["CellTypist_mvFalse"][te] = ann_false.predicted_labels["predicted_labels"].to_numpy()
    timings["CellTypist_mvFalse"] += prep_sec + t_ct_train + (time.time() - t4a)

    t4b = time.time()
    ate_mv = ad.AnnData(Dte.copy())
    ate_mv.var_names = [str(i) for i in hidx]
    ann_true = celltypist.annotate(ate_mv, model=m_ct, majority_voting=True)
    preds_oof["CellTypist_mvTrue"][te] = ann_true.predicted_labels["majority_voting"].to_numpy()
    timings["CellTypist_mvTrue"] += prep_sec + t_ct_train + (time.time() - t4b)

    print(
        f"[Fold {fold}] "
        + " | ".join(
            f"{k}: F1={f1_score(y_all[te], preds_oof[k][te], labels=CLASSES_8, average='macro'):.4f}, "
            f"BA={balanced_accuracy_score(y_all[te], preds_oof[k][te]):.4f}"
            for k in preds_oof
        ),
        flush=True,
    )

# Vectorized 1,000-iteration paired bootstrap (exact seed=20261205 matching paper)
rng = np.random.default_rng(20261205)
N = len(y_all)
B = 1000
boot_idx = rng.integers(0, N, size=(B, N))

y_idx = np.array([CLASS_TO_IDX[c] for c in y_all], dtype=np.int64)
p_idx = {k: np.array([CLASS_TO_IDX[c] for c in v], dtype=np.int64) for k, v in preds_oof.items()}

def fast_macro_f1_ba(yt, yp, n_cls=8):
    # yt, yp: (B, N)
    f1s = np.zeros((yt.shape[0], n_cls), dtype=np.float64)
    recs = np.zeros((yt.shape[0], n_cls), dtype=np.float64)
    for c in range(n_cls):
        t_c = (yt == c)
        p_c = (yp == c)
        tp = (t_c & p_c).sum(axis=1)
        fp = ((~t_c) & p_c).sum(axis=1)
        fn = (t_c & (~p_c)).sum(axis=1)
        denom_f1 = 2 * tp + fp + fn
        f1s[:, c] = np.where(denom_f1 > 0, 2.0 * tp / denom_f1, 0.0)
        denom_r = tp + fn
        recs[:, c] = np.where(denom_r > 0, tp / denom_r, 0.0)
    return f1s.mean(axis=1), recs.mean(axis=1)

yt_boot = y_idx[boot_idx]
boot_f1 = {}
boot_ba = {}
for k, arr in p_idx.items():
    bf1, bba = fast_macro_f1_ba(yt_boot, arr[boot_idx])
    boot_f1[k] = bf1
    boot_ba[k] = bba

summary_rows = []
for k in preds_oof:
    oof_f1 = float(f1_score(y_idx, p_idx[k], labels=list(range(8)), average="macro"))
    oof_ba = float(balanced_accuracy_score(y_idx, p_idx[k]))
    per_cls = f1_score(y_idx, p_idx[k], labels=list(range(8)), average=None)
    fold_f1s = [
        float(f1_score(y_idx[don_all == fl], p_idx[k][don_all == fl], labels=list(range(8)), average="macro"))
        for fl in FOLDS_6
    ]
    f1_lo, f1_hi = np.percentile(boot_f1[k], [2.5, 97.5])
    ba_lo, ba_hi = np.percentile(boot_ba[k], [2.5, 97.5])
    rec = {
        "method": k,
        "oof_macro_f1": round(oof_f1, 4),
        "f1_ci95_lo": round(float(f1_lo), 4),
        "f1_ci95_hi": round(float(f1_hi), 4),
        "fold_mean_f1": round(float(np.mean(fold_f1s)), 4),
        "fold_sd_f1": round(float(np.std(fold_f1s, ddof=1)), 4),
        "oof_ba": round(oof_ba, 4),
        "ba_ci95_lo": round(float(ba_lo), 4),
        "ba_ci95_hi": round(float(ba_hi), 4),
        "runtime_s": round(float(timings[k]), 1),
    }
    for fl, vf in zip(FOLDS_6, fold_f1s):
        rec[f"fold_{fl}"] = round(vf, 4)
    for ci, cname in enumerate(CLASSES_8):
        rec[f"f1_{cname}"] = round(float(per_cls[ci]), 4)
    summary_rows.append(rec)

# Paired bootstrap deltas
PAIRS = [
    ("MLP_balanced", "MLP_unweighted"),
    ("MLP_balanced", "PCA50_LR"),
    ("CellTypist_mvTrue", "CellTypist_mvFalse"),
    ("CellTypist_mvTrue", "PCA50_LR"),
]
pair_rows = []
for m1, m2 in PAIRS:
    df1 = float(f1_score(y_idx, p_idx[m1], labels=list(range(8)), average="macro") - f1_score(y_idx, p_idx[m2], labels=list(range(8)), average="macro"))
    dba = float(balanced_accuracy_score(y_idx, p_idx[m1]) - balanced_accuracy_score(y_idx, p_idx[m2]))
    f1_dlo, f1_dhi = np.percentile(boot_f1[m1] - boot_f1[m2], [2.5, 97.5])
    ba_dlo, ba_dhi = np.percentile(boot_ba[m1] - boot_ba[m2], [2.5, 97.5])
    pair_rows.append({
        "comparison": f"{m1} - {m2}",
        "delta_f1": round(df1, 4),
        "delta_f1_ci95": f"[{f1_dlo:+.4f}, {f1_dhi:+.4f}]",
        "delta_ba": round(dba, 4),
        "delta_ba_ci95": f"[{ba_dlo:+.4f}, {ba_dhi:+.4f}]",
    })

sum_df = pd.DataFrame(summary_rows)
pair_df = pd.DataFrame(pair_rows)

# Save OOF predictions & summary
oof_df = pd.DataFrame({"cell": orig_cells, "fold": don_all, "y_true": y_all})
for k, v in preds_oof.items():
    oof_df[k] = v
oof_df.to_csv(os.path.join(OUT_DIR, "oof_planC_8class.csv"), index=False)
sum_df.to_csv(os.path.join(OUT_DIR, "summary_planC_8class.csv"), index=False)
pair_df.to_csv(os.path.join(OUT_DIR, "paired_deltas_planC_8class.csv"), index=False)

print("\n=== PLAN C SUMMARY (GSE163973 8-CLASS 6-FOLD LODO) ===")
print(sum_df[["method", "oof_macro_f1", "f1_ci95_lo", "f1_ci95_hi", "fold_mean_f1", "fold_sd_f1", "oof_ba", "ba_ci95_lo", "ba_ci95_hi", "runtime_s"]].to_string(index=False))
print("\n=== PER-FOLD MACRO-F1 ===")
print(sum_df[["method"] + [f"fold_{fl}" for fl in FOLDS_6]].to_string(index=False))
print("\n=== PER-SUBTYPE OOF F1 ===")
print(sum_df[["method"] + [f"f1_{c}" for c in CLASSES_8]].to_string(index=False))
print("\n=== PAIRED BOOTSTRAP DELTAS (B=1000, seed=20261205) ===")
print(pair_df.to_string(index=False))
print(f"\nTotal wall time: {time.time() - t_all:.1f}s | Mode={mlp_balanced_mode}")
