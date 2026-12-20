#!/usr/bin/env python3
"""Export pure-NumPy live inference assets from upstream FluoNorm features.

Reproduces the three artifacts consumed by ``src/config.py``:

* ``model_bundle.npz``  - M0-anchored whitening, 2h linear probe, 5-seed Gated
  Attention-MIL weights, PCA-30 projection, 2,400-point UMAP reference and the
  6h perturbation direction vector.
* ``gallery_6h.npz``    - 1,200 real 6h cells (300 per group) with FluoNorm
  patches, L2-normalized embeddings and probe scores.
* ``live_config.json``  - desensitized display configuration plus the 18h
  wet-lab anchors (``BLK`` and ``blockade_*`` keys).

The 18h anchors are never hardcoded here: they are read from ``--anchors-json``
(default: ``<repo>/assets/live_config.json``) and re-serialized with the four
canonical groups (M0 / M1 / M2 / BLK).

Inputs (``--data-dir``): VirtuMac_Metadata_{2h,6h}.csv and
Features_{2h,6h}_dinov2_vits14_FluoNorm.npy; (``--patches-dir``):
VirtuMac_Patches_128x128_6h.npz.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import CANONICAL_GROUPS, GROUP_DISPLAY_LABELS, ensure_dir, load_json, save_json  # noqa: E402
from training.mil import predict_mil_by_fov, state_dict_to_numpy, train_mil_model  # noqa: E402
from training.whitening import fit_m0_sphering  # noqa: E402

SEED = 42
SPHERING_REG = 0.1
MIL_SEEDS = [42, 102, 202, 302, 402]
MIL_EPOCHS = 70
MIL_SUBBAGS_PER_FOV = 6
MIL_BAG_SIZE = 64
BG_PER_GROUP = 600
GALLERY_PER_GROUP = 300

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_ANCHORS = REPO_ROOT / "assets" / "live_config.json"


def stretch_fluonorm_subset(pf: np.ndarray, ps: np.ndarray) -> np.ndarray:
    """Apply per-cell [P1, P99] -> [10, 255] FluoNorm stretch to a subset of patches."""
    out = np.zeros_like(pf, dtype=np.uint8)
    for i in range(pf.shape[0]):
        m = ps[i] > 0
        vals = pf[i][m]
        if vals.size == 0:
            continue
        lo, hi = float(np.percentile(vals, 1)), float(np.percentile(vals, 99))
        if hi <= lo + 1e-3:
            lo, hi = float(vals.min()), float(vals.max())
        if hi > lo + 1e-3:
            sc = np.clip((pf[i].astype(np.float32) - lo) / (hi - lo) * 245.0 + 10.0, 10.0, 255.0).astype(np.uint8)
            out[i] = np.where(m, sc, 0)
        else:
            out[i] = np.where(m, 128, 0).astype(np.uint8)
    return out


def normalize_anchors(raw: Dict[str, Any]) -> Dict[str, Any]:
    """Validate and re-serialize 18h anchors with canonical keys only."""
    if "gt_18h_fov_anchors" in raw:
        raw = raw["gt_18h_fov_anchors"]
    out: Dict[str, Any] = {}
    for marker in ("ARG1", "INOS"):
        if marker not in raw:
            raise ValueError(f"Anchors JSON is missing marker '{marker}'.")
        stats = raw[marker]
        marker_out: Dict[str, Any] = {}
        for g in CANONICAL_GROUPS:
            if g not in stats or "mean" not in stats[g] or "sd" not in stats[g]:
                raise ValueError(f"Anchors JSON is missing '{marker}.{g}.mean/sd'.")
            marker_out[g] = {"mean": float(stats[g]["mean"]), "sd": float(stats[g]["sd"])}
        if marker == "ARG1":
            marker_out["blockade_drop_pct"] = float(stats["blockade_drop_pct"])
            marker_out["p_blockade_vs_m2"] = float(stats["p_blockade_vs_m2"])
        else:
            marker_out["blockade_increase_pct"] = float(stats["blockade_increase_pct"])
            if "z_prime" in stats:
                marker_out["z_prime"] = float(stats["z_prime"])
            marker_out["p_blockade_vs_m2"] = float(stats["p_blockade_vs_m2"])
        out[marker] = marker_out
    return out


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Export live NumPy assets (bundle / gallery / config).")
    parser.add_argument("--data-dir", type=Path, required=True, help="Folder with metadata CSV and FluoNorm .npy files.")
    parser.add_argument("--patches-dir", type=Path, required=True, help="Folder with VirtuMac_Patches_128x128_6h.npz.")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--anchors-json", type=Path, default=DEFAULT_ANCHORS,
                        help="JSON holding gt_18h_fov_anchors (default: <repo>/assets/live_config.json).")
    parser.add_argument("--backbone", type=str, default="dinov2_vits14")
    parser.add_argument("--seeds", nargs="+", type=int, default=MIL_SEEDS)
    parser.add_argument("--epochs", type=int, default=MIL_EPOCHS)
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    parser.add_argument("--skip-umap", action="store_true", help="Skip UMAP reference points (bundle will lack umap_bg_*).")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    import torch

    device = args.device
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    out_dir = ensure_dir(args.out_dir)

    # ---------------------------- load inputs ---------------------------- #
    df_2h = pd.read_csv(args.data_dir / "VirtuMac_Metadata_2h.csv")
    df_6h = pd.read_csv(args.data_dir / "VirtuMac_Metadata_6h.csv")
    X_2h_raw = np.load(args.data_dir / f"Features_2h_{args.backbone}_FluoNorm.npy")
    X_6h_raw = np.load(args.data_dir / f"Features_6h_{args.backbone}_FluoNorm.npy")
    anchors = normalize_anchors(load_json(args.anchors_json))

    Z_2h, stats_2h = fit_m0_sphering(X_2h_raw, (df_2h["group"] == "M0").values, reg=SPHERING_REG)
    Z_6h, _ = fit_m0_sphering(X_6h_raw, (df_6h["group"] == "M0").values, reg=SPHERING_REG)
    print(f"whitening done -> 2h: {Z_2h.shape}, 6h: {Z_6h.shape}")

    # ---------------------------- linear probes -------------------------- #
    m12_2h = df_2h["group"].isin(["M1", "M2"]).values
    y_2h = (df_2h.loc[m12_2h, "group"] == "M2").astype(int).values
    clf_2h = LogisticRegression(C=0.05, max_iter=1000, class_weight="balanced", random_state=SEED)
    clf_2h.fit(Z_2h[m12_2h], y_2h)
    cell_prob_2h = clf_2h.predict_proba(Z_2h)[:, 1].astype(np.float32)

    m12_6h = df_6h["group"].isin(["M1", "M2"]).values
    y_6h = (df_6h.loc[m12_6h, "group"] == "M2").astype(int).values
    clf_6h = LogisticRegression(C=0.05, max_iter=1000, class_weight="balanced", random_state=SEED)
    clf_6h.fit(Z_6h[m12_6h], y_6h)
    cell_prob_6h = clf_6h.predict_proba(Z_6h)[:, 1].astype(np.float32)

    # ---------------------- 5-seed Gated Attention-MIL ------------------- #
    print(f"training {len(args.seeds)}-seed Gated Attention-MIL ensemble ...")
    mil_weights: List[Dict[str, np.ndarray]] = []
    fov_mil_probs_acc: Dict[str, List[float]] = {fid: [] for fid in df_2h["image_id"].unique()}
    cell_attn_acc = np.zeros(len(df_2h), dtype=np.float32)
    for sd in args.seeds:
        model = train_mil_model(
            Z_2h[m12_2h], df_2h["group"].values[m12_2h], df_2h["image_id"].values[m12_2h],
            seed=sd, epochs=args.epochs, subbags_per_fov=MIL_SUBBAGS_PER_FOV,
            bag_size=MIL_BAG_SIZE, device=device,
        )
        mil_weights.append(state_dict_to_numpy(model))
        fov_probs, rel_attn = predict_mil_by_fov(model, Z_2h, df_2h["image_id"].values, device=device)
        for fid, prob in fov_probs.items():
            fov_mil_probs_acc[fid].append(prob)
        cell_attn_acc += rel_attn / float(len(args.seeds))

    # --------------------------- PCA + UMAP ref -------------------------- #
    pca_2h = PCA(n_components=30, random_state=SEED)
    X_2h_pca = pca_2h.fit_transform(Z_2h).astype(np.float32)
    bundle_arrays: Dict[str, np.ndarray] = {
        "m0_2h_med": stats_2h["med"],
        "m0_2h_scale": stats_2h["scale"],
        "m0_2h_W": stats_2h["W"],
        "clf_2h_coef": clf_2h.coef_.astype(np.float32),
        "clf_2h_intercept": clf_2h.intercept_.astype(np.float32),
        "pca_2h_mean": pca_2h.mean_.astype(np.float32),
        "pca_2h_components": pca_2h.components_.astype(np.float32),
    }
    if not args.skip_umap:
        import umap

        umap_2h_xy = umap.UMAP(n_neighbors=25, min_dist=0.35, metric="cosine", random_state=SEED).fit_transform(
            X_2h_pca
        ).astype(np.float32)
        rng_bg = np.random.default_rng(SEED)
        bg_indices = []
        for g in CANONICAL_GROUPS:
            g_idx = np.where(df_2h["group"].values == g)[0]
            take = min(BG_PER_GROUP, len(g_idx))
            if take > 0:
                bg_indices.append(rng_bg.choice(g_idx, size=take, replace=False))
        bg_indices = np.concatenate(bg_indices)
        bundle_arrays["umap_bg_pca"] = X_2h_pca[bg_indices]
        bundle_arrays["umap_bg_xy"] = umap_2h_xy[bg_indices]
        bundle_arrays["umap_bg_groups"] = df_2h["group"].values[bg_indices].astype("<U8")

    # 6h perturbation direction (BLK minus M2 mean in whitened space).
    mu_6h_m2 = Z_6h[df_6h["group"] == "M2"].mean(axis=0)
    mu_6h_blk = Z_6h[df_6h["group"] == "BLK"].mean(axis=0)
    bundle_arrays["delta_blockade_shift_6h"] = (mu_6h_blk - mu_6h_m2).astype(np.float32)

    for i, wd in enumerate(mil_weights):
        for k, v in wd.items():
            bundle_arrays[f"mil_{i}_{k.replace('.', '_')}"] = v

    np.savez_compressed(out_dir / "model_bundle.npz", **bundle_arrays)
    print(f"model_bundle.npz: {len(bundle_arrays)} arrays")

    # ------------------------- live_config.json -------------------------- #
    live_config = {
        "backbone_timm_id": "vit_small_patch14_dinov2.lvd142m",
        "backbone_img_size": 126,
        "n_mil_ensemble": len(args.seeds),
        "group_labels_desensitized": {g: GROUP_DISPLAY_LABELS[g] for g in CANONICAL_GROUPS},
        "gt_18h_fov_anchors": anchors,
    }
    save_json(out_dir / "live_config.json", live_config)
    print("live_config.json written (desensitized labels + canonical anchor keys)")

    # --------------------------- 6h gallery ------------------------------ #
    d6 = np.load(args.patches_dir / "VirtuMac_Patches_128x128_6h.npz")
    p6_fluo = d6["patches_fluo"]
    p6_sil = d6["patches_silhouette"]
    rng_gal = np.random.default_rng(SEED + 7)
    gal_idx = []
    for g in CANONICAL_GROUPS:
        g_i = np.where(df_6h["group"].values == g)[0]
        take = min(GALLERY_PER_GROUP, len(g_i))
        if take > 0:
            gal_idx.append(rng_gal.choice(g_i, size=take, replace=False))
    gal_idx = np.concatenate(gal_idx)
    gal_patches = stretch_fluonorm_subset(p6_fluo[gal_idx], p6_sil[gal_idx])
    d6.close()

    gal_feats = Z_6h[gal_idx].astype(np.float32)
    gal_feats_norm = (gal_feats / (np.linalg.norm(gal_feats, axis=1, keepdims=True) + 1e-8)).astype(np.float16)
    np.savez_compressed(
        out_dir / "gallery_6h.npz",
        patches_fluonorm=gal_patches,
        feats_l2_f16=gal_feats_norm,
        groups=df_6h["group"].values[gal_idx].astype("<U8"),
        prob_m2_6h=cell_prob_6h[gal_idx].astype(np.float32),
        area=df_6h["area"].values[gal_idx].astype(np.float32),
        eccentricity=df_6h["eccentricity"].values[gal_idx].astype(np.float32),
        mpi=df_6h["MPI"].values[gal_idx].astype(np.float32),
    )
    print(f"gallery_6h.npz: {len(gal_idx)} cells")

    # --------------------- 2h representative FOV list -------------------- #
    fov_summary = (
        df_2h.assign(prob_lin=cell_prob_2h, rel_attn=cell_attn_acc)
        .groupby(["group", "image_id"], as_index=False)
        .agg(
            cell_count=("cell_id", "count"),
            lin_prob_m2=("prob_lin", "mean"),
            max_pioneer_attn=("rel_attn", "max"),
            median_mpi=("MPI", "median"),
        )
    )
    fov_summary["mil_prob_m2"] = fov_summary["image_id"].map(lambda x: float(np.mean(fov_mil_probs_acc[x])))
    fov_summary.to_csv(out_dir / "VirtuMac_2h_FOV_Candidates.csv", index=False, encoding="utf-8-sig")

    print("\n=== 2h candidate FOVs closest to each group median (for demo packaging) ===")
    for g in CANONICAL_GROUPS:
        sub = fov_summary[fov_summary["group"] == g].copy()
        if not len(sub):
            continue
        sub["dist_to_med"] = (sub["lin_prob_m2"] - sub["lin_prob_m2"].median()).abs()
        top2 = sub.sort_values("dist_to_med").head(2)
        print(f"\n[{g}]")
        print(top2[["image_id", "cell_count", "lin_prob_m2", "mil_prob_m2", "max_pioneer_attn", "median_mpi"]].to_string(index=False))

    print(f"\nLive assets written to {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
