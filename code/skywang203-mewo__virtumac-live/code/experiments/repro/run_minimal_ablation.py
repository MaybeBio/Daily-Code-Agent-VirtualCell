#!/usr/bin/env python3
"""Minimal CPU ablation for milestone-1 reproducibility checks.

This script reads desensitized feature/meta archives from caller-provided
read-only locations and evaluates M1-vs-M2 single-cell / FOV prediction on 2h
and 6h data with a fixed 5-fold StratifiedGroupKFold split (grouped by FOV id).
Only generic labels M1 / M2 are used; other groups are never loaded into the
evaluation tensors and are never printed.

Heads compared per (timepoint, feature):
  1. LinearProbe_CellToFOVMean : in-fold scaling -> cell logistic regression
     (C=0.05, matching upstream training/benchmark_baselines.py; cell-level
     training fold N ~ 2,260) -> FOV probabilities by averaging cell
     probabilities.
  2. MeanPool_LR               : in-fold cell scaling -> mean-pooled FOV
     embedding -> in-fold FOV scaling -> logistic regression (C=1.0, the
     scikit-learn default; FOV-level training fold N ~ 16-20, where C=0.05
     would over-regularize).
  3. GatedAttentionMIL         : in-fold cell scaling -> repository
     ``training/mil.py`` Gated Attention-MIL (one fixed seed per fold).

All scalers and classifiers are fitted on the training fold only.  Metrics:
  * FOV level (all heads): AUROC, F1, LogLoss, Brier score; OOF estimate,
    5-fold mean +/- SD and 1000x stratified FOV bootstrap 95% CI.
  * Cell level (head 1 only): single-cell AUROC OOF, 5-fold mean +/- SD and
    1000x stratified grouped (FOV-cluster) bootstrap 95% CI.

Outputs written next to this script (or ``--out-dir``):
  * minimal_ablation.log
  * expected_metrics.json
No raw feature/meta files are copied or modified.
"""

from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import argparse
import datetime as _dt
import hashlib
import io
import json
import math
import platform
import warnings
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import sklearn
import torch
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, f1_score, log_loss, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
if str(EXPERIMENTS_DIR) not in sys.path:
    sys.path.insert(0, str(EXPERIMENTS_DIR))

from training.mil import predict_mil_by_fov, train_mil_model  # noqa: E402


class _CompatBool(int):
    """Small int wrapper providing ``.astype`` for NumPy 2.x compatibility."""

    def astype(self, dtype: Any) -> np.ndarray:
        return np.array(int(self), dtype=dtype)


class _CompatLabel(str):
    """String label whose equality returns an object with ``.astype``.

    ``training/mil.py::build_bags`` calls ``(groups_arr[i] == "M2").astype(int)``.
    With NumPy >= 2.x, elementwise string equality yields a plain Python bool,
    so we pass object-dtype labels that keep the call site working unchanged.
    """

    __hash__ = str.__hash__

    def __eq__(self, other: object) -> "_CompatBool":
        return _CompatBool(1 if str.__eq__(self, other) else 0)

    def __ne__(self, other: object) -> "_CompatBool":
        return _CompatBool(0 if str.__eq__(self, other) else 1)

SEED = 42
NEG_LABEL = "M1"
POS_LABEL = "M2"
TIMEPOINTS = ("2h", "6h")

MORPH_COLS = [
    "area",
    "eccentricity",
    "solidity",
    "extent",
    "major_axis_length",
    "minor_axis_length",
    "perimeter",
    "aspect_ratio",
    "circularity",
]
META_USECOLS = ["group", "image_id"] + MORPH_COLS

# name -> (kind, required basename pattern)
FEATURE_SPECS: List[Tuple[str, str]] = [
    ("Handcrafted_Morph", "metadata"),
    ("DINOv2_ViTS14_Fluo", "zip"),
    ("DINOv2_ViTS14_FluoNorm", "dir"),
]
EXTRA_FEATURE = ("DINOv3_ViTS16_FluoNorm", "dir")
HEADS = ("LinearProbe_CellToFOVMean", "MeanPool_LR", "GatedAttentionMIL")

# Safe columns kept for the optional sanitized prior-CSV reference block.
PRIOR_ABLATION_COLS = [
    "timepoint",
    "feature",
    "modality",
    "model",
    "cell_auroc_oof",
    "cell_auroc_fold_mean",
    "cell_auroc_fold_sd",
    "fov_auroc_oof",
    "fov_f1_oof",
]
PRIOR_TRANSFER_COLS = [
    "direction",
    "feature",
    "modality",
    "tgt_cell_auroc",
    "tgt_fov_auroc",
]


def _sha256_stream(fh: Any) -> str:
    h = hashlib.sha256()
    for chunk in iter(lambda: fh.read(1 << 20), b""):
        h.update(chunk)
    return h.hexdigest()


def _sha256_path(path: Path) -> str:
    with open(path, "rb") as fh:
        return _sha256_stream(fh)


def _find_member(zf: zipfile.ZipFile, basename: str) -> str:
    hits = [n for n in zf.namelist() if n == basename or n.endswith("/" + basename)]
    if len(hits) != 1:
        raise FileNotFoundError(f"Expected exactly one zip member for {basename}, got {len(hits)}")
    return hits[0]


def _hash_and_read_meta(zf: zipfile.ZipFile, tp: str) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    member = _find_member(zf, f"VirtuMac_Metadata_{tp}.csv")
    info = zf.getinfo(member)
    with zf.open(member) as fh:
        sha = _sha256_stream(fh)
    # Only a whitelist of non-sensitive columns is materialised.
    with zf.open(member) as fh:
        df = pd.read_csv(fh, usecols=META_USECOLS)
    meta = {"id": f"features_zip:{member}", "bytes": int(info.file_size), "sha256": sha}
    return df, meta


def _hash_and_read_npy_zip(zf: zipfile.ZipFile, basename: str) -> Tuple[np.ndarray, Dict[str, Any]]:
    member = _find_member(zf, basename)
    info = zf.getinfo(member)
    with zf.open(member) as fh:
        sha = _sha256_stream(fh)
    with zf.open(member) as fh:
        arr = np.load(io.BytesIO(fh.read()), allow_pickle=False)
    meta = {"id": f"features_zip:{member}", "bytes": int(info.file_size), "sha256": sha}
    return np.asarray(arr), meta


def _hash_and_read_npy_dir(directory: Path, basename: str) -> Tuple[np.ndarray, Dict[str, Any]]:
    path = directory / basename
    if not path.is_file():
        raise FileNotFoundError(f"Missing FluoNorm feature file: {basename}")
    meta = {"id": f"fluonorm_dir:{basename}", "bytes": int(path.stat().st_size), "sha256": _sha256_path(path)}
    return np.load(path, allow_pickle=False), meta


def _safe_auc(y: np.ndarray, p: np.ndarray) -> Optional[float]:
    if len(y) == 0 or len(np.unique(y)) < 2:
        return None
    return float(roc_auc_score(y, p))


def _safe_f1(y: np.ndarray, p: np.ndarray) -> Optional[float]:
    if len(y) == 0 or len(np.unique(y)) < 2:
        return None
    return float(f1_score(y, (p >= 0.5).astype(int), zero_division=0))


def _safe_logloss(y: np.ndarray, p: np.ndarray) -> Optional[float]:
    if len(y) == 0:
        return None
    pc = np.clip(np.asarray(p, dtype=np.float64), 1e-6, 1.0 - 1e-6)
    return float(log_loss(y, pc, labels=[0, 1]))


def _safe_brier(y: np.ndarray, p: np.ndarray) -> Optional[float]:
    if len(y) == 0:
        return None
    return float(brier_score_loss(y, np.asarray(p, dtype=np.float64)))


def _fov_metrics(y: np.ndarray, p: np.ndarray) -> Dict[str, Optional[float]]:
    return {
        "auroc": _safe_auc(y, p),
        "f1": _safe_f1(y, p),
        "logloss": _safe_logloss(y, p),
        "brier": _safe_brier(y, p),
    }


def _finite(values: Sequence[Optional[float]]) -> List[float]:
    return [float(v) for v in values if v is not None and np.isfinite(v)]


def _fold_stats(values: Sequence[Optional[float]]) -> Dict[str, Any]:
    vals = _finite(values)
    if not vals:
        return {"mean": None, "sd": None, "n_valid_folds": 0}
    sd = float(np.std(vals, ddof=1)) if len(vals) > 1 else None
    return {"mean": float(np.mean(vals)), "sd": sd, "n_valid_folds": len(vals)}


def _percentile_ci(samples: Sequence[Optional[float]]) -> Optional[List[float]]:
    vals = _finite(samples)
    if not vals:
        return None
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return [float(lo), float(hi)]


def _stratified_index_bootstrap(
    y: np.ndarray, rng: np.random.Generator, n_boot: int
) -> List[np.ndarray]:
    idx_pos = np.where(y == 1)[0]
    idx_neg = np.where(y == 0)[0]
    if len(idx_pos) == 0 or len(idx_neg) == 0:
        return []
    out: List[np.ndarray] = []
    for _ in range(n_boot):
        pos = rng.choice(idx_pos, size=len(idx_pos), replace=True)
        neg = rng.choice(idx_neg, size=len(idx_neg), replace=True)
        out.append(np.concatenate([pos, neg]))
    return out


def _fov_bootstrap_ci(
    y_fov: np.ndarray, p_fov: np.ndarray, n_boot: int
) -> Dict[str, Optional[List[float]]]:
    rng = np.random.default_rng(SEED)
    boot_idx = _stratified_index_bootstrap(y_fov, rng, n_boot)
    keys = ("auroc", "f1", "logloss", "brier")
    acc: Dict[str, List[Optional[float]]] = {k: [] for k in keys}
    for idx in boot_idx:
        m = _fov_metrics(y_fov[idx], p_fov[idx])
        for k in keys:
            acc[k].append(m[k])
    return {k: _percentile_ci(acc[k]) for k in keys}


def _cell_grouped_bootstrap_ci(
    y_cell: np.ndarray, p_cell: np.ndarray, fov_ids: np.ndarray, n_boot: int
) -> Dict[str, Optional[List[float]]]:
    """Stratified cluster bootstrap: resample FOVs with replacement within class."""
    unique_fovs = np.unique(fov_ids)
    fov_y = np.array([int(y_cell[fov_ids == fid][0]) for fid in unique_fovs], dtype=int)
    fov_to_cells = {fid: np.where(fov_ids == fid)[0] for fid in unique_fovs}
    pos = unique_fovs[fov_y == 1]
    neg = unique_fovs[fov_y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return {"auroc": None}
    rng = np.random.default_rng(SEED)
    samples: List[Optional[float]] = []
    for _ in range(n_boot):
        draw = np.concatenate(
            [
                rng.choice(pos, size=len(pos), replace=True),
                rng.choice(neg, size=len(neg), replace=True),
            ]
        )
        cells = np.concatenate([fov_to_cells[fid] for fid in draw])
        samples.append(_safe_auc(y_cell[cells], p_cell[cells]))
    return {"auroc": _percentile_ci(samples)}


def _pool_by_fov(
    X: np.ndarray, fov_ids: np.ndarray, ordered_fovs: Sequence[Any]
) -> np.ndarray:
    rows = []
    for fid in ordered_fovs:
        mask = fov_ids == fid
        if not np.any(mask):
            raise ValueError("FOV not found in fold partition")
        rows.append(X[mask].mean(axis=0))
    return np.vstack(rows).astype(np.float32)


def _fold_fov_order(fov_ids_subset: np.ndarray) -> List[Any]:
    # Deterministic FOV order: first appearance in the metadata subset.
    seen: List[Any] = []
    seen_set = set()
    for fid in fov_ids_subset.tolist():
        if fid not in seen_set:
            seen_set.add(fid)
            seen.append(fid)
    return seen


def _run_eval_for_feature(
    tp: str,
    feat_name: str,
    X_raw_full: np.ndarray,
    mask_m12: np.ndarray,
    df_meta: pd.DataFrame,
    folds: List[Tuple[np.ndarray, np.ndarray]],
    args: argparse.Namespace,
) -> Dict[str, Any]:
    """Evaluate all heads for one (timepoint, feature) matrix."""
    groups = np.asarray(df_meta["group"].astype(str), dtype=str)
    image_ids = np.asarray(df_meta["image_id"].astype(str), dtype=str)
    X = np.asarray(X_raw_full, dtype=np.float32)[mask_m12]
    groups = groups[mask_m12]
    image_ids = image_ids[mask_m12]
    y_cell = (groups == POS_LABEL).astype(np.int32)
    n_cells = int(len(y_cell))

    # Global FOV table derived only from M1/M2 rows.
    fov_order = _fold_fov_order(image_ids)
    fov_to_idx = {fid: i for i, fid in enumerate(fov_order)}
    fov_ids = np.array(fov_order, dtype=object)
    fov_y = np.array([int(y_cell[image_ids == fid][0]) for fid in fov_ids], dtype=np.int32)
    n_fov = int(len(fov_ids))
    fov_to_cells = {fid: np.where(image_ids == fid)[0] for fid in fov_ids}

    # Verify folds are strict FOV groups (no field appears in two folds).
    cell_fold = np.full(n_cells, -1, dtype=np.int32)
    for fi, (_tr, va) in enumerate(folds):
        cell_fold[va] = fi
    fov_fold = np.array([int(cell_fold[fov_to_cells[fid][0]]) for fid in fov_ids], dtype=np.int32)
    for fid, cells in fov_to_cells.items():
        if len(np.unique(cell_fold[cells])) != 1:
            raise RuntimeError("A field was split across folds")

    n_folds = len(folds)
    oof_cell_lp = np.full(n_cells, np.nan, dtype=np.float64)
    oof_fov_probs: Dict[str, np.ndarray] = {
        h: np.full(n_fov, np.nan, dtype=np.float64) for h in HEADS
    }
    fold_metrics: Dict[str, Dict[str, List[Optional[float]]]] = {
        h: {k: [] for k in ("auroc", "f1", "logloss", "brier")} for h in HEADS
    }
    fold_cell_auc_lp: List[Optional[float]] = []

    for fi, (tr, va) in enumerate(folds):
        # Fold-internal scaling on training cells only.
        scaler = StandardScaler()
        Xtr = scaler.fit_transform(X[tr]).astype(np.float32)
        Xva = scaler.transform(X[va]).astype(np.float32)
        ytr = y_cell[tr]
        yva = y_cell[va]
        gtr = groups[tr]
        gva = groups[va]
        ftr = image_ids[tr]
        fva = image_ids[va]
        val_fovs = _fold_fov_order(fva)
        val_fov_idx = np.array([fov_to_idx[fid] for fid in val_fovs], dtype=int)
        val_fov_y = fov_y[val_fov_idx]

        # ---------------- Head 1: LinearProbe_CellToFOVMean ---------------- #
        # C=0.05 mirrors upstream benchmark_baselines.py (cell-level N ~ 2,260 per fold).
        clf_lp = LogisticRegression(
            C=float(args.lr_c),
            max_iter=1000,
            class_weight="balanced",
            random_state=SEED,
        )
        clf_lp.fit(Xtr, ytr)
        p_cell_va = clf_lp.predict_proba(Xva)[:, 1]
        oof_cell_lp[va] = p_cell_va
        fov_p_lp = np.array(
            [float(p_cell_va[fva == fid].mean()) for fid in val_fovs], dtype=np.float64
        )
        oof_fov_probs["LinearProbe_CellToFOVMean"][val_fov_idx] = fov_p_lp
        m_lp = _fov_metrics(val_fov_y, fov_p_lp)
        for k in m_lp:
            fold_metrics["LinearProbe_CellToFOVMean"][k].append(m_lp[k])
        fold_cell_auc_lp.append(_safe_auc(yva, p_cell_va))

        # ---------------- Head 2: MeanPool_LR (embedding mean) ------------- #
        # FOV-level training fold N is only ~16-20 mean-pooled embeddings, so use
        # the scikit-learn default C=1.0 (C=0.05 would over-regularize this head).
        tr_fovs = _fold_fov_order(ftr)
        Xtr_pool = _pool_by_fov(Xtr, ftr, tr_fovs)
        Xva_pool = _pool_by_fov(Xva, fva, val_fovs)
        pool_scaler = StandardScaler()
        Xtr_pool_s = pool_scaler.fit_transform(Xtr_pool)
        Xva_pool_s = pool_scaler.transform(Xva_pool)
        ytr_pool = np.array([int(y_cell[np.where(image_ids == fid)[0][0]]) for fid in tr_fovs], dtype=int)
        clf_mp = LogisticRegression(
            C=float(args.meanpool_c),
            max_iter=1000,
            class_weight="balanced",
            random_state=SEED,
        )
        clf_mp.fit(Xtr_pool_s, ytr_pool)
        fov_p_mp = clf_mp.predict_proba(Xva_pool_s)[:, 1]
        oof_fov_probs["MeanPool_LR"][val_fov_idx] = fov_p_mp
        m_mp = _fov_metrics(val_fov_y, fov_p_mp)
        for k in m_mp:
            fold_metrics["MeanPool_LR"][k].append(m_mp[k])

        # ---------------- Head 3: GatedAttentionMIL ------------------------- #
        mil_groups = np.array([_CompatLabel(x) for x in gtr.tolist()], dtype=object)
        mil_model = train_mil_model(
            Xtr,
            mil_groups,
            ftr,
            seed=SEED + fi,
            epochs=int(args.epochs),
            subbags_per_fov=int(args.subbags_per_fov),
            bag_size=int(args.bag_size),
            device="cpu",
        )
        mil_probs, _attn = predict_mil_by_fov(mil_model, Xva, fva, device="cpu")
        fov_p_mil = np.array([float(mil_probs[str(fid)]) for fid in val_fovs], dtype=np.float64)
        oof_fov_probs["GatedAttentionMIL"][val_fov_idx] = fov_p_mil
        m_mil = _fov_metrics(val_fov_y, fov_p_mil)
        for k in m_mil:
            fold_metrics["GatedAttentionMIL"][k].append(m_mil[k])

    if any(not np.all(np.isfinite(v)) for v in oof_fov_probs.values()):
        raise RuntimeError("Non-finite FOV OOF predictions")

    head_results: Dict[str, Any] = {}
    for head in HEADS:
        p_fov = oof_fov_probs[head]
        oof_m = _fov_metrics(fov_y, p_fov)
        ci_fov = _fov_bootstrap_ci(fov_y, p_fov, int(args.n_boot))
        fov_block: Dict[str, Any] = {
            "auroc_oof": oof_m["auroc"],
            "auroc_fold_mean": _fold_stats(fold_metrics[head]["auroc"])["mean"],
            "auroc_fold_sd": _fold_stats(fold_metrics[head]["auroc"])["sd"],
            "auroc_bootstrap_95ci": ci_fov["auroc"],
            "f1_oof": oof_m["f1"],
            "f1_fold_mean": _fold_stats(fold_metrics[head]["f1"])["mean"],
            "f1_fold_sd": _fold_stats(fold_metrics[head]["f1"])["sd"],
            "f1_bootstrap_95ci": ci_fov["f1"],
            "logloss_oof": oof_m["logloss"],
            "logloss_fold_mean": _fold_stats(fold_metrics[head]["logloss"])["mean"],
            "logloss_fold_sd": _fold_stats(fold_metrics[head]["logloss"])["sd"],
            "logloss_bootstrap_95ci": ci_fov["logloss"],
            "brier_oof": oof_m["brier"],
            "brier_fold_mean": _fold_stats(fold_metrics[head]["brier"])["mean"],
            "brier_fold_sd": _fold_stats(fold_metrics[head]["brier"])["sd"],
            "brier_bootstrap_95ci": ci_fov["brier"],
        }
        entry: Dict[str, Any] = {"fov": fov_block}
        if head == "LinearProbe_CellToFOVMean":
            cell_ci = _cell_grouped_bootstrap_ci(y_cell, oof_cell_lp, image_ids, int(args.n_boot))
            cell_oof = _safe_auc(y_cell, oof_cell_lp)
            cell_stats = _fold_stats(fold_cell_auc_lp)
            entry["cell"] = {
                "auroc_oof": cell_oof,
                "auroc_fold_mean": cell_stats["mean"],
                "auroc_fold_sd": cell_stats["sd"],
                "auroc_bootstrap_95ci": cell_ci["auroc"],
                "bootstrap_scheme": "stratified grouped (FOV-cluster) bootstrap, 1000 resamples",
            }
        head_results[head] = entry

    return {
        "timepoint": tp,
        "feature": feat_name,
        "n_cells": n_cells,
        "n_fov": n_fov,
        "n_fov_m1": int((fov_y == 0).sum()),
        "n_fov_m2": int((fov_y == 1).sum()),
        "n_cells_m1": int((y_cell == 0).sum()),
        "n_cells_m2": int((y_cell == 1).sum()),
        "n_folds": n_folds,
        "heads": head_results,
    }


def _load_prior_reference(prior_dir: Optional[Path]) -> Optional[Dict[str, Any]]:
    if prior_dir is None:
        return None
    ablation_path = prior_dir / "VirtuMac_Final_Ablation_CV_Metrics.csv"
    transfer_path = prior_dir / "VirtuMac_CrossTime_Transfer_Results.csv"
    out: Dict[str, Any] = {
        "provenance": (
            "Sanitized numeric rows from prior upstream CSV summaries "
            "(group-specific probability columns omitted; values are historical OOF readouts)."
        ),
        "source_files": {
            "ablation_cv_metrics": ablation_path.name,
            "cross_time_transfer": transfer_path.name,
        },
    }
    if ablation_path.is_file():
        df = pd.read_csv(ablation_path, usecols=PRIOR_ABLATION_COLS)
        out["ablation_cv_metrics"] = df.to_dict(orient="records")
    else:
        out["ablation_cv_metrics"] = []
    if transfer_path.is_file():
        df = pd.read_csv(transfer_path, usecols=PRIOR_TRANSFER_COLS)
        out["cross_time_transfer"] = df.to_dict(orient="records")
    else:
        out["cross_time_transfer"] = []
    return out


def _fmt(v: Optional[float]) -> str:
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "NA"
    return f"{float(v):.4f}"


def _fmt_ci(ci: Optional[Sequence[float]]) -> str:
    if not ci:
        return "[NA, NA]"
    return f"[{_fmt(ci[0])}, {_fmt(ci[1])}]"


def _json_default(obj: Any) -> Any:
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def _clean_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _clean_json(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_clean_json(v) for v in obj]
    if isinstance(obj, float):
        return None if not np.isfinite(obj) else obj
    if isinstance(obj, (np.floating,)):
        v = float(obj)
        return None if not np.isfinite(v) else v
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def parse_args() -> argparse.Namespace:
    default_out = Path(__file__).resolve().parent
    p = argparse.ArgumentParser(description="Minimal CPU ablation on desensitized 2h/6h features.")
    p.add_argument("--features-zip", type=Path, required=True, help="Archive with Features_*_Fluo/Silhouette.npy and Metadata CSVs.")
    p.add_argument("--fluonorm-dir", type=Path, required=True, help="Directory with extracted Features_*_FluoNorm.npy files.")
    p.add_argument("--prior-metrics-dir", type=Path, default=None, help="Optional directory with prior summary CSVs for sanitized reference block.")
    p.add_argument("--out-dir", type=Path, default=default_out, help="Output directory for log and JSON (default: script directory).")
    p.add_argument("--n-folds", type=int, default=5)
    p.add_argument("--n-boot", type=int, default=1000)
    p.add_argument("--epochs", type=int, default=60)
    p.add_argument("--subbags-per-fov", type=int, default=6)
    p.add_argument("--bag-size", type=int, default=64)
    p.add_argument("--lr-c", type=float, default=0.05, help="LogisticRegression C for cell head (matches upstream benchmark_baselines.py).")
    p.add_argument(
        "--meanpool-c",
        type=float,
        default=1.0,
        help="LogisticRegression C for mean-pooled FOV head (scikit-learn default; FOV-level N~16-20).",
    )
    p.add_argument("--include-dinov3-reference", action="store_true", default=True, help="Include DINOv3_ViTS16_FluoNorm reference rows.")
    return p.parse_args()


def main() -> int:
    warnings.filterwarnings("ignore", category=UserWarning)
    warnings.filterwarnings("ignore", category=FutureWarning)
    args = parse_args()
    torch.use_deterministic_algorithms(False)
    np.random.seed(SEED)
    torch.manual_seed(SEED)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    feature_specs = list(FEATURE_SPECS)
    if args.include_dinov3_reference:
        feature_specs.append(EXTRA_FEATURE)

    input_records: List[Dict[str, Any]] = []
    zip_path = Path(args.features_zip)
    if not zip_path.is_file():
        raise FileNotFoundError("features-zip does not exist")
    zip_meta = {
        "id": "features_zip:outer_file",
        "bytes": int(zip_path.stat().st_size),
        "sha256": _sha256_path(zip_path),
    }

    results: List[Dict[str, Any]] = []
    log_lines: List[str] = []
    started = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    import os

    n_threads = max(1, min(8, os.cpu_count() or 1))
    torch.set_num_threads(n_threads)

    with zipfile.ZipFile(zip_path) as zf:
        # Verify required Raw entries exist up-front.
        tp_payload: Dict[str, Dict[str, Any]] = {}
        for tp in TIMEPOINTS:
            df_meta, meta_rec = _hash_and_read_meta(zf, tp)
            input_records.append(meta_rec)
            groups_all = df_meta["group"].astype(str)
            m12_mask = groups_all.isin([NEG_LABEL, POS_LABEL]).to_numpy()
            if not m12_mask.any():
                raise RuntimeError("No M1/M2 rows found")
            raw_arr, raw_rec = _hash_and_read_npy_zip(zf, f"Features_{tp}_dinov2_vits14_Fluo.npy")
            input_records.append(raw_rec)
            if raw_arr.shape[0] != len(df_meta):
                raise ValueError("Raw feature matrix row count does not match metadata")
            tp_payload[tp] = {
                "df_meta": df_meta,
                "m12_mask": m12_mask,
                "raw": raw_arr,
            }

    # Load FluoNorm matrices read-only from the provided extracted directory.
    fluo_dir = Path(args.fluonorm_dir)
    for tp in TIMEPOINTS:
        for feat_name, kind in feature_specs:
            if kind != "dir":
                continue
            basename = f"Features_{tp}_" + {
                "DINOv2_ViTS14_FluoNorm": "dinov2_vits14_FluoNorm",
                "DINOv3_ViTS16_FluoNorm": "dinov3_vits16_FluoNorm",
            }[feat_name] + ".npy"
            arr, rec = _hash_and_read_npy_dir(fluo_dir, basename)
            input_records.append(rec)
            tp_payload[tp].setdefault("dir_arrays", {}).setdefault(feat_name, arr)

    input_records.insert(0, zip_meta)

    log_lines.append("Minimal CPU ablation log")
    log_lines.append(f"generated_utc={started}")
    log_lines.append("=== Environment ===")
    log_lines.append(f"python={platform.python_version()}")
    log_lines.append(f"numpy={np.__version__}")
    log_lines.append(f"pandas={pd.__version__}")
    log_lines.append(f"scikit-learn={sklearn.__version__}")
    log_lines.append(f"torch={torch.__version__}")
    log_lines.append(f"seed={SEED}")
    log_lines.append("device=cpu")
    log_lines.append(f"torch_threads={n_threads}")
    log_lines.append("=== Protocol ===")
    log_lines.append(f"n_folds={args.n_folds} | split=StratifiedGroupKFold(n_splits={args.n_folds},groups=image_id) on M1-vs-M2 subset")
    log_lines.append("labels=M1(0) vs M2(1); other groups excluded from tensors/evaluation")
    log_lines.append("preprocessing=fold-internal StandardScaler (fit on training cells only)")
    log_lines.append(
        f"heads=LinearProbe_CellToFOVMean,MeanPool_LR,GatedAttentionMIL | "
        f"lr_c={args.lr_c} (cell-level N~2,260; upstream benchmark_baselines.py) | "
        f"meanpool_c={args.meanpool_c} (FOV-level mean-pooled N~16-20; scikit-learn default) | "
        f"mil_epochs={args.epochs} | "
        f"mil_subbags_per_fov={args.subbags_per_fov} | mil_bag_size={args.bag_size}"
    )
    log_lines.append(
        f"metrics=FOV AUROC/F1/LogLoss/Brier (OOF, fold mean+/-sd, {args.n_boot}x stratified FOV bootstrap 95% CI); "
        "cell-level AUROC for head 1 only (OOF, fold mean+/-sd, stratified FOV-cluster grouped bootstrap 95% CI)"
    )
    log_lines.append("=== Inputs (logical ids, bytes, sha256) ===")
    for rec in input_records:
        log_lines.append(f"{rec['id']} | bytes={rec['bytes']} | sha256={rec['sha256']}")

    for tp in TIMEPOINTS:
        df_meta = tp_payload[tp]["df_meta"]
        m12_mask = tp_payload[tp]["m12_mask"]
        groups = np.asarray(df_meta["group"].astype(str), dtype=str)
        image_ids = np.asarray(df_meta["image_id"].astype(str), dtype=str)
        groups = groups[m12_mask]
        image_ids = image_ids[m12_mask]
        y = (groups == POS_LABEL).astype(np.int32)
        folds = list(
            StratifiedGroupKFold(n_splits=int(args.n_folds)).split(
                np.zeros((len(y), 1), dtype=np.int8), y, groups=image_ids
            )
        )

        log_lines.append(f"=== Dataset summary: {tp} ===")
        log_lines.append(
            f"tp={tp} | n_cells={len(y)} | n_fov={len(np.unique(image_ids))} | "
            f"M1: cells={(y == 0).sum()} fovs={len(np.unique(image_ids[y == 0]))} | "
            f"M2: cells={(y == 1).sum()} fovs={len(np.unique(image_ids[y == 1]))}"
        )

        for feat_name, kind in feature_specs:
            if kind == "metadata":
                X_full = df_meta[MORPH_COLS].to_numpy(dtype=np.float32)
            elif feat_name == "DINOv2_ViTS14_Fluo":
                X_full = tp_payload[tp]["raw"]
            else:
                X_full = tp_payload[tp]["dir_arrays"][feat_name]
            if X_full.shape[0] != len(df_meta):
                raise ValueError(f"Feature/meta row mismatch for {feat_name} at {tp}")

            res = _run_eval_for_feature(tp, feat_name, X_full, m12_mask, df_meta, folds, args)
            results.append(res)

            log_lines.append(f"--- {tp} | {feat_name} | n_cells={res['n_cells']} n_fov={res['n_fov']} ---")
            for head in HEADS:
                f = res["heads"][head]["fov"]
                log_lines.append(
                    f"  {head} | FOV AUROC={_fmt(f['auroc_oof'])} "
                    f"(fold {_fmt(f['auroc_fold_mean'])}±{_fmt(f['auroc_fold_sd'])}; "
                    f"CI {_fmt_ci(f['auroc_bootstrap_95ci'])}) | "
                    f"F1={_fmt(f['f1_oof'])} (fold {_fmt(f['f1_fold_mean'])}±{_fmt(f['f1_fold_sd'])}; "
                    f"CI {_fmt_ci(f['f1_bootstrap_95ci'])}) | "
                    f"LogLoss={_fmt(f['logloss_oof'])} (fold {_fmt(f['logloss_fold_mean'])}±{_fmt(f['logloss_fold_sd'])}; "
                    f"CI {_fmt_ci(f['logloss_bootstrap_95ci'])}) | "
                    f"Brier={_fmt(f['brier_oof'])} (fold {_fmt(f['brier_fold_mean'])}±{_fmt(f['brier_fold_sd'])}; "
                    f"CI {_fmt_ci(f['brier_bootstrap_95ci'])})"
                )
                if head == "LinearProbe_CellToFOVMean":
                    c = res["heads"][head]["cell"]
                    log_lines.append(
                        f"  {head} | CELL AUROC={_fmt(c['auroc_oof'])} "
                        f"(fold {_fmt(c['auroc_fold_mean'])}±{_fmt(c['auroc_fold_sd'])}; "
                        f"grouped CI {_fmt_ci(c['auroc_bootstrap_95ci'])})"
                    )

    prior_ref = _load_prior_reference(Path(args.prior_metrics_dir) if args.prior_metrics_dir else None)
    if prior_ref is not None:
        log_lines.append("=== Prior CSV reference (sanitized) ===")
        log_lines.append(
            f"ablation_cv_metrics rows={len(prior_ref.get('ablation_cv_metrics', []))} | "
            f"cross_time_transfer rows={len(prior_ref.get('cross_time_transfer', []))}"
        )

    payload: Dict[str, Any] = {
        "schema_version": 1,
        "generated_utc": started,
        "script": Path(__file__).name,
        "seed": SEED,
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scikit_learn": sklearn.__version__,
            "torch": torch.__version__,
            "device": "cpu",
        },
        "protocol": {
            "labels": "M1(0) vs M2(1) only; other groups excluded from evaluation tensors",
            "split": "StratifiedGroupKFold(n_splits=5, groups=image_id)",
            "preprocessing": "fold-internal StandardScaler fitted on training cells only",
            "heads": list(HEADS),
            "lr_c": float(args.lr_c),
            "lr_c_note": "LinearProbe_CellToFOVMean: C=0.05 matches upstream benchmark_baselines.py (cell-level N~2,260)",
            "meanpool_c": float(args.meanpool_c),
            "meanpool_c_note": "MeanPool_LR: FOV-level training N~16-20 mean-pooled embeddings; C=1.0 scikit-learn default avoids over-regularization",
            "mil_epochs": int(args.epochs),
            "mil_subbags_per_fov": int(args.subbags_per_fov),
            "mil_bag_size": int(args.bag_size),
            "n_bootstrap": int(args.n_boot),
            "bootstrap_scheme_fov": "stratified by label, resample FOVs with replacement (1000x), percentile 95% CI",
            "bootstrap_scheme_cell": "stratified grouped (FOV-cluster) bootstrap, 1000x, percentile 95% CI",
        },
        "inputs": input_records,
        "results": results,
        "reference_from_prior_csv": prior_ref,
    }
    payload = _clean_json(payload)

    log_text = "\n".join(log_lines) + "\n"
    json_text = json.dumps(payload, ensure_ascii=False, indent=2, default=_json_default, allow_nan=False) + "\n"

    (out_dir / "minimal_ablation.log").write_text(log_text, encoding="utf-8", newline="\n")
    (out_dir / "expected_metrics.json").write_text(json_text, encoding="utf-8", newline="\n")
    print(log_text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
