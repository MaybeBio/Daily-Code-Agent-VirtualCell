#!/usr/bin/env python3
"""Four-ladder anti-shortcut ablation, cross-time zero-shot transfer and UMAP.

Steps
-----
1. Main ablation: 10 feature sets x 3 downstream models x 2 timepoints using the
   same protocol as ``training/benchmark_baselines.py`` (M1 vs M2, 5-fold
   StratifiedGroupKFold by field of view, M0-anchored scaling).
   Ladder: handcrafted morphology -> raw Fluo -> FluoNorm -> silhouette.
2. Cross-time zero-shot transfer: train on one timepoint (2h or 6h) and evaluate
   the other one without refitting, using FluoNorm embeddings.
3. UMAP of the 2h DINOv3 ViT-S/16 FluoNorm space (PCA-30 -> UMAP) for the latent
   polarization trajectory figure.

Outputs (in ``--out-dir``)::

    VirtuMac_Final_Ablation_CV_Metrics.csv
    VirtuMac_Final_FOV_Predictions.csv
    VirtuMac_CrossTime_Transfer_Results.csv
    VirtuMac_UMAP_DINOv3_ViTS16_FluoNorm.csv / .png
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import GROUP_COLORS, ensure_dir  # noqa: E402
from training.benchmark_baselines import (  # noqa: E402
    MORPH_COLS,
    eval_fov_table,
    load_feature_matrix,
    run_downstream_cv,
)
from training.mil import predict_mil_by_fov, train_mil_model  # noqa: E402
from training.whitening import m0_mad_sphering  # noqa: E402

SEED = 42

# (display name, .npy suffix, modality)
FEATURE_SPECS_10: List[Tuple[str, Optional[str], str]] = [
    ("Handcrafted_Morph", None, "Geometry"),
    ("DINOv2_ViTS14_Fluo", "dinov2_vits14_Fluo", "Fluo"),
    ("DINOv2_ViTS14_FluoNorm", "dinov2_vits14_FluoNorm", "FluoNorm"),
    ("DINOv2_ViTS14_Sil", "dinov2_vits14_Silhouette", "Silhouette"),
    ("DINOv3_ViTS16_Fluo", "dinov3_vits16_Fluo", "Fluo"),
    ("DINOv3_ViTS16_FluoNorm", "dinov3_vits16_FluoNorm", "FluoNorm"),
    ("DINOv3_ViTS16_Sil", "dinov3_vits16_Silhouette", "Silhouette"),
    ("DINOv3_ConvNeXtS_Fluo", "dinov3_convnext_small_Fluo", "Fluo"),
    ("DINOv3_ConvNeXtS_FluoNorm", "dinov3_convnext_small_FluoNorm", "FluoNorm"),
    ("DINOv3_ConvNeXtS_Sil", "dinov3_convnext_small_Silhouette", "Silhouette"),
]

TRANSFER_FEATURES = ["DINOv2_ViTS14_FluoNorm", "DINOv3_ViTS16_FluoNorm", "DINOv3_ConvNeXtS_FluoNorm"]


def _load_tp(data_dir: Path, tp: str) -> Tuple[pd.DataFrame, np.ndarray]:
    df_meta = pd.read_csv(data_dir / f"VirtuMac_Metadata_{tp}.csv")
    return df_meta, (df_meta["group"] == "M0").values


def run_transfer(
    src_tp: str,
    tgt_tp: str,
    feat_name: str,
    npy_suffix: str,
    data_dir: Path,
    device: str,
    epochs: int,
    model_name: str,
) -> Dict[str, Any]:
    """Train on ``src_tp`` (M1 vs M2) and evaluate zero-shot on ``tgt_tp`` (M1 vs M2)."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score

    df_src, m0_src = _load_tp(data_dir, src_tp)
    df_tgt, m0_tgt = _load_tp(data_dir, tgt_tp)

    X_src_raw = load_feature_matrix(data_dir, src_tp, npy_suffix, df_src)
    X_tgt_raw = load_feature_matrix(data_dir, tgt_tp, npy_suffix, df_tgt)
    if X_src_raw is None or X_tgt_raw is None:
        return {}

    X_src = m0_mad_sphering(X_src_raw, m0_src, apply_sphering=True)
    X_tgt = m0_mad_sphering(X_tgt_raw, m0_tgt, apply_sphering=True)

    src_m12 = df_src["group"].isin(["M1", "M2"]).values
    tgt_m12 = df_tgt["group"].isin(["M1", "M2"]).values
    y_src = (df_src.loc[src_m12, "group"] == "M2").astype(int).values
    y_tgt = (df_tgt.loc[tgt_m12, "group"] == "M2").astype(int).values

    if model_name == "LinearProbe":
        clf = LogisticRegression(C=0.05, max_iter=1000, class_weight="balanced", random_state=SEED)
        clf.fit(X_src[src_m12], y_src)
        cell_prob = clf.predict_proba(X_tgt[tgt_m12])[:, 1]
        cell_auc = float(roc_auc_score(y_tgt, cell_prob))
        fov_df = (
            df_tgt.loc[tgt_m12, ["image_id", "group"]]
            .assign(prob_m2=cell_prob)
            .groupby(["image_id", "group"], as_index=False)["prob_m2"]
            .mean()
        )
    else:
        model = train_mil_model(
            X_src[src_m12], df_src.loc[src_m12, "group"].values, df_src.loc[src_m12, "image_id"].values,
            seed=SEED, epochs=epochs, device=device,
        )
        fov_probs, _ = predict_mil_by_fov(model, X_tgt[tgt_m12], df_tgt.loc[tgt_m12, "image_id"].values, device=device)
        fov_df = df_tgt.loc[tgt_m12, ["image_id", "group"]].drop_duplicates().copy()
        fov_df["prob_m2"] = fov_df["image_id"].map(fov_probs)
        cell_auc = float("nan")

    fov_auc, fov_bacc, fov_f1 = eval_fov_table(fov_df)
    return {
        "direction": f"{src_tp}_to_{tgt_tp}",
        "feature": feat_name,
        "model": model_name,
        "cell_auroc": cell_auc,
        "fov_auroc": fov_auc,
        "fov_bacc": fov_bacc,
        "fov_f1": fov_f1,
        "n_src_cells": int(src_m12.sum()),
        "n_tgt_cells": int(tgt_m12.sum()),
    }


def run_umap(data_dir: Path, out_dir: Path) -> Optional[pd.DataFrame]:
    """PCA-30 -> UMAP embedding of 2h DINOv3 ViT-S/16 FluoNorm features."""
    npy_path = data_dir / "Features_2h_dinov3_vits16_FluoNorm.npy"
    meta_path = data_dir / "VirtuMac_Metadata_2h.csv"
    if not (npy_path.exists() and meta_path.exists()):
        print("[umap] skipped: 2h FluoNorm features or metadata not found.")
        return None
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sklearn.decomposition import PCA

    df_meta = pd.read_csv(meta_path)
    X = np.load(npy_path)
    X_pca = PCA(n_components=30, random_state=SEED).fit_transform(X).astype(np.float32)
    try:
        import umap

        xy = umap.UMAP(n_neighbors=25, min_dist=0.35, metric="cosine", random_state=SEED).fit_transform(X_pca).astype(np.float32)
    except Exception as exc:  # umap-learn missing or numba error
        print(f"[umap] skipped ({type(exc).__name__}: {exc})")
        return None

    df_umap = df_meta[["image_id", "group"]].copy()
    df_umap["umap_x"] = xy[:, 0]
    df_umap["umap_y"] = xy[:, 1]
    df_umap.to_csv(out_dir / "VirtuMac_UMAP_DINOv3_ViTS16_FluoNorm.csv", index=False, encoding="utf-8-sig")

    fig, ax = plt.subplots(figsize=(6.2, 5.4), constrained_layout=True)
    for g in ["M0", "M1", "M2", "BLK"]:
        sub = df_umap[df_umap["group"] == g]
        if len(sub):
            ax.scatter(sub["umap_x"], sub["umap_y"], s=7, alpha=0.45, color=GROUP_COLORS[g], label=g, edgecolors="none")
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.set_title("DINOv3 ViT-S/16 FluoNorm latent space (2h)")
    ax.legend(frameon=False, markerscale=2.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.savefig(out_dir / "VirtuMac_UMAP_DINOv3_ViTS16_FluoNorm.png", dpi=220, bbox_inches="tight")
    plt.close(fig)
    return df_umap


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Ablation, cross-time transfer and UMAP.")
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--timepoints", nargs="+", default=["2h", "6h"])
    parser.add_argument("--n-splits", type=int, default=5)
    parser.add_argument("--epochs", type=int, default=60)
    parser.add_argument("--features", nargs="+", default=None, help="Subset of the 10 ablation feature names.")
    parser.add_argument("--transfer-features", nargs="+", default=TRANSFER_FEATURES)
    parser.add_argument("--skip-mil", action="store_true")
    parser.add_argument("--skip-transfer", action="store_true")
    parser.add_argument("--skip-umap", action="store_true")
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    import torch
    from sklearn.model_selection import StratifiedGroupKFold

    device = args.device
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    out_dir = ensure_dir(args.out_dir)

    specs = [s for s in FEATURE_SPECS_10 if (args.features is None or s[0] in args.features)]
    cv_rows: List[Dict[str, Any]] = []
    fov_preds: List[pd.DataFrame] = []

    for tp in args.timepoints:
        meta_path = args.data_dir / f"VirtuMac_Metadata_{tp}.csv"
        if not meta_path.exists():
            print(f"[skip] {meta_path.name} not found")
            continue
        df_meta = pd.read_csv(meta_path)
        m0_mask = (df_meta["group"] == "M0").values
        df_m12 = df_meta[df_meta["group"].isin(["M1", "M2"])].reset_index(drop=True)
        y_m12 = (df_m12["group"] == "M2").astype(int).values
        folds = list(StratifiedGroupKFold(n_splits=args.n_splits).split(df_m12, y_m12, groups=df_m12["image_id"].values))

        print(f"\n=== ablation | timepoint {tp} ===")
        for feat_name, npy_suffix, _modality in specs:
            X_raw = load_feature_matrix(args.data_dir, tp, npy_suffix, df_meta)
            if X_raw is None:
                print(f"  [missing] Features_{tp}_{npy_suffix}.npy")
                continue
            X_proc = m0_mad_sphering(X_raw, m0_mask, apply_sphering=True)
            model_names = ["LinearProbe", "LightGBM"] + ([] if args.skip_mil else ["AttentionMIL"])
            for model_name in model_names:
                row, fov_pred, _att = run_downstream_cv(
                    X_proc, df_meta, tp, feat_name, model_name, folds, device, epochs=args.epochs
                )
                cv_rows.append(row)
                fov_preds.append(fov_pred)
                print(
                    f"  {feat_name:<26s} | {model_name:<12s} | CellAUC={row['cell_auroc_oof']:.3f} | "
                    f"A2Blind BLK={row['BLK_fov_prob']:.2f} M2={row['M2_fov_prob']:.2f}"
                )

    if cv_rows:
        pd.DataFrame(cv_rows).to_csv(out_dir / "VirtuMac_Final_Ablation_CV_Metrics.csv", index=False, encoding="utf-8-sig")
    if fov_preds:
        pd.concat(fov_preds, ignore_index=True).to_csv(
            out_dir / "VirtuMac_Final_FOV_Predictions.csv", index=False, encoding="utf-8-sig"
        )

    if not args.skip_transfer:
        name_to_suffix = {s[0]: s[1] for s in FEATURE_SPECS_10}
        rows: List[Dict[str, Any]] = []
        for feat_name in args.transfer_features:
            suffix = name_to_suffix.get(feat_name)
            if suffix is None:
                continue
            for src_tp, tgt_tp in [("2h", "6h"), ("6h", "2h")]:
                for model_name in (["LinearProbe"] + ([] if args.skip_mil else ["AttentionMIL"])):
                    res = run_transfer(src_tp, tgt_tp, feat_name, suffix, args.data_dir, device, args.epochs, model_name)
                    if res:
                        rows.append(res)
        if rows:
            df_tr = pd.DataFrame(rows)
            df_tr.to_csv(out_dir / "VirtuMac_CrossTime_Transfer_Results.csv", index=False, encoding="utf-8-sig")
            print("\n=== cross-time zero-shot transfer ===")
            print(df_tr.to_string(index=False))

    if not args.skip_umap:
        run_umap(args.data_dir, out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
