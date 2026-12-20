#!/usr/bin/env python3
"""Benchmark PK: handcrafted morphology vs DINOv2 / DINOv3 features x 3 downstream models.

Protocol (per timepoint, 2h and 6h):

* M1 vs M2 single cells, 5-fold StratifiedGroupKFold split by field of view.
* Three downstream heads: LinearProbe (logistic regression), LightGBM and a
  single-seed Gated Attention-MIL.
* Features are standardized with M0-anchored robust scaling (+ ZCA sphering for
  high-dimensional embeddings) fitted on the same timepoint only.
* Unseen M0 and BLK fields are scored zero-shot by every fold model; FOV-level
  predictions are averaged across folds.

Inputs (in ``--data-dir``)::

    VirtuMac_Metadata_<tp>.csv
    Features_<tp>_<suffix>.npy          (suffix as listed in FEATURE_SPECS)

Outputs (in ``--out-dir``)::

    VirtuMac_Benchmark_CV_Metrics.csv
    VirtuMac_Benchmark_FOV_Predictions.csv
    VirtuMac_2h_MIL_CellAttention_<feature>.csv   (pioneer weights of best 2h MIL)
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, f1_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import ensure_dir  # noqa: E402
from training.mil import GatedAttentionMIL, predict_mil_by_fov, train_mil_model  # noqa: E402
from training.whitening import m0_mad_sphering  # noqa: E402

SEED = 42

MORPH_COLS = [
    "area", "eccentricity", "solidity", "extent",
    "major_axis_length", "minor_axis_length",
    "perimeter", "aspect_ratio", "circularity",
]

# (display name, .npy suffix, modality)
FEATURE_SPECS: List[Tuple[str, Optional[str], str]] = [
    ("Handcrafted_Morph", None, "Geometry"),
    ("DINOv2_ViTS14_Fluo", "dinov2_vits14_Fluo", "Fluo"),
    ("DINOv2_ViTS14_Sil", "dinov2_vits14_Silhouette", "Silhouette"),
    ("DINOv3_ViTS16_Fluo", "dinov3_vits16_Fluo", "Fluo"),
    ("DINOv3_ViTS16_Sil", "dinov3_vits16_Silhouette", "Silhouette"),
    ("DINOv3_ConvNeXtS_Fluo", "dinov3_convnext_small_Fluo", "Fluo"),
    ("DINOv3_ConvNeXtS_Sil", "dinov3_convnext_small_Silhouette", "Silhouette"),
]


def load_feature_matrix(
    data_dir: Path, tp: str, npy_suffix: Optional[str], df_meta: pd.DataFrame
) -> Optional[np.ndarray]:
    """Load raw feature matrix for one feature spec (``None`` if the .npy is missing)."""
    if npy_suffix is None:
        return df_meta[MORPH_COLS].values.astype(np.float32)
    npy_path = data_dir / f"Features_{tp}_{npy_suffix}.npy"
    if not npy_path.exists():
        return None
    X_raw = np.load(npy_path)
    if len(X_raw) != len(df_meta):
        raise ValueError(f"Row mismatch: {npy_path.name} has {len(X_raw)} rows, metadata has {len(df_meta)}")
    return X_raw


def eval_fov_table(df_fov_pred: pd.DataFrame) -> Tuple[float, float, float]:
    y_true = (df_fov_pred["group"] == "M2").astype(int).values
    y_prob = df_fov_pred["prob_m2"].values
    auroc = roc_auc_score(y_true, y_prob)
    y_hat = (y_prob >= 0.5).astype(int)
    return float(auroc), float(balanced_accuracy_score(y_true, y_hat)), float(f1_score(y_true, y_hat))


def _fov_mean(df_part: pd.DataFrame, probs: np.ndarray) -> pd.DataFrame:
    return (
        df_part[["image_id", "group"]]
        .assign(prob_m2=probs)
        .groupby(["image_id", "group"], as_index=False)["prob_m2"]
        .mean()
    )


def run_downstream_cv(
    X_proc: np.ndarray,
    df_meta: pd.DataFrame,
    tp: str,
    feat_name: str,
    model_name: str,
    folds: List[Tuple[np.ndarray, np.ndarray]],
    device: str,
    epochs: int = 60,
    subbags_per_fov: int = 6,
    bag_size: int = 64,
) -> Tuple[Dict[str, Any], pd.DataFrame, Optional[pd.DataFrame]]:
    """Run one (feature, downstream model) combination and return metrics + FOV predictions."""
    groups = df_meta["group"].values
    m12_mask = np.isin(groups, ["M1", "M2"])
    m0_mask = groups == "M0"
    blk_mask = groups == "BLK"

    df_m12 = df_meta.loc[m12_mask].reset_index(drop=True)
    y_m12 = (df_m12["group"] == "M2").astype(int).values
    fov_m12 = df_m12["image_id"].values
    df_m0 = df_meta.loc[m0_mask].reset_index(drop=True)
    df_blk = df_meta.loc[blk_mask].reset_index(drop=True)

    X_m12 = X_proc[m12_mask]
    X_m0 = X_proc[m0_mask]
    X_blk = X_proc[blk_mask]

    oof_cell_prob: Optional[np.ndarray] = None
    rel_attn_2h: Optional[np.ndarray] = None

    if model_name in ("LinearProbe", "LightGBM"):
        oof_cell_prob = np.zeros(len(df_m12), dtype=np.float32)
        m0_folds, blk_folds = [], []
        for tr_idx, va_idx in folds:
            if model_name == "LinearProbe":
                clf = LogisticRegression(C=0.05, max_iter=1000, class_weight="balanced", random_state=SEED)
            else:
                import lightgbm as lgb

                clf = lgb.LGBMClassifier(
                    n_estimators=200, learning_rate=0.05, num_leaves=15,
                    subsample=0.8, colsample_bytree=0.5, reg_lambda=5.0,
                    class_weight="balanced", random_state=SEED, n_jobs=-1, verbose=-1,
                )
            clf.fit(X_m12[tr_idx], y_m12[tr_idx])
            oof_cell_prob[va_idx] = clf.predict_proba(X_m12[va_idx])[:, 1]
            m0_folds.append(clf.predict_proba(X_m0)[:, 1])
            blk_folds.append(clf.predict_proba(X_blk)[:, 1])

        fov_m12_df = _fov_mean(df_m12, oof_cell_prob)
        fov_m0_df = _fov_mean(df_m0, np.mean(m0_folds, axis=0))
        fov_blk_df = _fov_mean(df_blk, np.mean(blk_folds, axis=0))
        cell_auc = float(roc_auc_score(y_m12, oof_cell_prob))
    else:
        # Gated Attention-MIL: one model per fold, FOV-level bag.
        oof_fov_probs: Dict[str, float] = {}
        m0_acc: Dict[str, List[float]] = {}
        blk_acc: Dict[str, List[float]] = {}
        rel_attn_full = np.zeros(len(df_m12), dtype=np.float32)
        for fi, (tr_idx, va_idx) in enumerate(folds):
            model = train_mil_model(
                X_m12[tr_idx], df_m12["group"].values[tr_idx], fov_m12[tr_idx],
                seed=SEED + fi * 17, epochs=epochs, subbags_per_fov=subbags_per_fov,
                bag_size=bag_size, device=device,
            )
            va_fp, va_att = predict_mil_by_fov(model, X_m12[va_idx], fov_m12[va_idx], device=device)
            oof_fov_probs.update(va_fp)
            rel_attn_full[va_idx] = va_att
            for grp_key, Xg, dfg, acc in (("M0", X_m0, df_m0, m0_acc), ("BLK", X_blk, df_blk, blk_acc)):
                if len(dfg) == 0:
                    continue
                gp, _ = predict_mil_by_fov(model, Xg, dfg["image_id"].values, device=device)
                for fid, val in gp.items():
                    acc.setdefault(fid, []).append(val)

        fov_m12_df = df_m12[["image_id", "group"]].drop_duplicates().copy()
        fov_m12_df["prob_m2"] = fov_m12_df["image_id"].map(oof_fov_probs)
        fov_m0_df = df_m0[["image_id", "group"]].drop_duplicates().copy()
        fov_m0_df["prob_m2"] = fov_m0_df["image_id"].map({k: float(np.mean(v)) for k, v in m0_acc.items()})
        fov_blk_df = df_blk[["image_id", "group"]].drop_duplicates().copy()
        fov_blk_df["prob_m2"] = fov_blk_df["image_id"].map({k: float(np.mean(v)) for k, v in blk_acc.items()})
        cell_auc = float("nan")
        if feat_name == "DINOv2_ViTS14_Fluo" or tp == "2h":
            rel_attn_2h = rel_attn_full

    fov_auc, fov_bacc, fov_f1 = eval_fov_table(fov_m12_df)
    p_m1 = fov_m12_df[fov_m12_df["group"] == "M1"]["prob_m2"].values
    p_m2 = fov_m12_df[fov_m12_df["group"] == "M2"]["prob_m2"].values
    p_m0 = fov_m0_df["prob_m2"].values
    p_blk = fov_blk_df["prob_m2"].values
    if len(p_blk) > 1 and len(p_m2) > 1:
        _, p_u = stats.mannwhitneyu(p_blk, p_m2, alternative="two-sided")
    else:
        p_u = float("nan")

    row: Dict[str, Any] = {
        "timepoint": tp,
        "feature": feat_name,
        "model": model_name,
        "cell_auroc_oof": cell_auc,
        "fov_auroc_oof": fov_auc,
        "fov_bacc_oof": fov_bacc,
        "fov_f1_oof": fov_f1,
        "M0_fov_prob": float(np.mean(p_m0)) if len(p_m0) else float("nan"),
        "M1_fov_prob": float(np.mean(p_m1)) if len(p_m1) else float("nan"),
        "M2_fov_prob": float(np.mean(p_m2)) if len(p_m2) else float("nan"),
        "BLK_fov_prob": float(np.mean(p_blk)) if len(p_blk) else float("nan"),
        "BLK_minus_M2": float(np.mean(p_blk) - np.mean(p_m2)) if len(p_blk) and len(p_m2) else float("nan"),
        "BLK_vs_M2_p": float(p_u),
    }
    fov_pred = pd.concat(
        [
            fov_m12_df.assign(timepoint=tp, feature=feat_name, model=model_name),
            fov_m0_df.assign(timepoint=tp, feature=feat_name, model=model_name),
            fov_blk_df.assign(timepoint=tp, feature=feat_name, model=model_name),
        ],
        ignore_index=True,
    )

    attention_df = None
    if model_name == "AttentionMIL" and tp == "2h" and rel_attn_2h is not None:
        attention_df = df_m12[["image_id", "group", "cell_id", "pos_x", "pos_y"]].copy()
        attention_df["rel_attention"] = rel_attn_2h
        attention_df["feature"] = feat_name
    return row, fov_pred, attention_df


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Benchmark PK: morphology vs DINOv2 / DINOv3.")
    parser.add_argument("--data-dir", type=Path, required=True, help="Folder with metadata CSV and feature .npy files.")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--timepoints", nargs="+", default=["2h", "6h"])
    parser.add_argument("--n-splits", type=int, default=5)
    parser.add_argument("--epochs", type=int, default=60)
    parser.add_argument("--subbags-per-fov", type=int, default=6)
    parser.add_argument("--bag-size", type=int, default=64)
    parser.add_argument("--features", nargs="+", default=None, help="Optional subset of FEATURE_SPECS names.")
    parser.add_argument("--skip-mil", action="store_true")
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    import torch

    device = args.device
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    out_dir = ensure_dir(args.out_dir)

    specs = [s for s in FEATURE_SPECS if (args.features is None or s[0] in args.features)]
    all_rows: List[Dict[str, Any]] = []
    all_fov_preds: List[pd.DataFrame] = []
    best_attention: Dict[str, pd.DataFrame] = {}

    for tp in args.timepoints:
        meta_path = args.data_dir / f"VirtuMac_Metadata_{tp}.csv"
        if not meta_path.exists():
            print(f"[skip] {meta_path.name} not found")
            continue
        df_meta = pd.read_csv(meta_path)
        m0_mask = (df_meta["group"] == "M0").values
        m12_mask = df_meta["group"].isin(["M1", "M2"]).values
        blk_mask = (df_meta["group"] == "BLK").values
        df_m12 = df_meta.loc[m12_mask].reset_index(drop=True)
        y_m12 = (df_m12["group"] == "M2").astype(int).values
        folds = list(StratifiedGroupKFold(n_splits=args.n_splits).split(df_m12, y_m12, groups=df_m12["image_id"].values))

        print(f"\n=== timepoint {tp} | cells M0:{(df_meta['group']=='M0').sum()} M1:{(df_meta['group']=='M1').sum()} "
              f"M2:{(df_meta['group']=='M2').sum()} BLK:{blk_mask.sum()} ===")

        for feat_name, npy_suffix, _modality in specs:
            X_raw = load_feature_matrix(args.data_dir, tp, npy_suffix, df_meta)
            if X_raw is None:
                print(f"  [missing] Features_{tp}_{npy_suffix}.npy")
                continue
            X_proc = m0_mad_sphering(X_raw, m0_mask, apply_sphering=True)

            model_names = ["LinearProbe", "LightGBM"] + ([] if args.skip_mil else ["AttentionMIL"])
            for model_name in model_names:
                row, fov_pred, attention_df = run_downstream_cv(
                    X_proc, df_meta, tp, feat_name, model_name, folds, device,
                    epochs=args.epochs, subbags_per_fov=args.subbags_per_fov, bag_size=args.bag_size,
                )
                all_rows.append(row)
                all_fov_preds.append(fov_pred)
                if attention_df is not None:
                    best_attention.setdefault(tp, attention_df)
                print(
                    f"  {feat_name:<24s} | {model_name:<12s} | CellAUC={row['cell_auroc_oof']:.3f} | "
                    f"FOVAUC={row['fov_auroc_oof']:.3f} | M1={row['M1_fov_prob']:.2f} M2={row['M2_fov_prob']:.2f} "
                    f"BLK={row['BLK_fov_prob']:.2f} (p={row['BLK_vs_M2_p']:.2e})"
                )

    if not all_rows:
        print("Nothing evaluated; check --data-dir contents.")
        return 1

    df_cv = pd.DataFrame(all_rows)
    df_fov = pd.concat(all_fov_preds, ignore_index=True)
    df_cv.to_csv(out_dir / "VirtuMac_Benchmark_CV_Metrics.csv", index=False, encoding="utf-8-sig")
    df_fov.to_csv(out_dir / "VirtuMac_Benchmark_FOV_Predictions.csv", index=False, encoding="utf-8-sig")
    print("\n=== benchmark summary ===")
    print(df_cv.to_string(index=False))

    for tp, att_df in best_attention.items():
        out_csv = out_dir / f"VirtuMac_{tp}_MIL_CellAttention.csv"
        att_df.to_csv(out_csv, index=False, encoding="utf-8-sig")
        print(f"pioneer attention table -> {out_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
