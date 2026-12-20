#!/usr/bin/env python3
"""Build the desensitized demo FOV bundle (``demo_fovs.npz``) for the live app.

For each of the four canonical groups (M0 / M1 / M2 / BLK) one representative
2h field pair (F-actin + DAPI) is segmented with Cellpose, converted to 128x128
FluoNorm patches, encoded by DINOv2 ViT-S/14 and passed through the exported
NumPy bundle (M0-anchored whitening -> linear probe -> 5-seed Gated
Attention-MIL -> PCA/k-NN UMAP projection).

Inputs
------
``--assets-dir`` : folder with ``model_bundle.npz`` and ``live_config.json``
``--raw-dir``    : folder with ``<group>_actin.tif`` and ``<group>_dapi.tif``
                   (or pass ``--pairs-json`` mapping group -> ACTIN / DAPI file)

Outputs
-------
``--out``        : ``demo_fovs.npz`` with 15 arrays per group (``{group}_*``)
``--qc-png``     : optional 2x2 segmentation / Top-4 pioneer QC figure
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cv2
import numpy as np
from scipy.special import erf

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import (  # noqa: E402
    CANONICAL_GROUPS,
    GROUP_DISPLAY_LABELS,
    center_pad_patch,
    ensure_dir,
    load_json,
    read_image,
    rolling_ball_bg_subtract,
    stretch_u8,
    to_float_255,
)

# --------------------------------------------------------------------------- #
# Pure-NumPy inference (must stay numerically identical to src/inference.py)
# --------------------------------------------------------------------------- #
def np_sigmoid(x: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(x, -40.0, 40.0)))


def np_gelu(x: np.ndarray) -> np.ndarray:
    return 0.5 * x * (1.0 + erf(x / np.sqrt(2.0)))


def np_layernorm(x: np.ndarray, weight: np.ndarray, bias: np.ndarray, eps: float = 1e-5) -> np.ndarray:
    mean = x.mean(axis=-1, keepdims=True)
    var = ((x - mean) ** 2).mean(axis=-1, keepdims=True)
    return (x - mean) / np.sqrt(var + eps) * weight + bias


def run_bundle_inference(feats_raw: np.ndarray, bundle, live_cfg: Dict[str, Any]):
    """Return ``(Z_white, cell_probs, fov_prob_lin, fov_prob_mil, rel_attn, umap_xy)``."""
    Z = np.clip((feats_raw - bundle["m0_2h_med"]) / bundle["m0_2h_scale"], -10.0, 10.0)
    Z = np.clip(Z @ bundle["m0_2h_W"], -10.0, 10.0).astype(np.float32)

    logits_lin = Z @ bundle["clf_2h_coef"].T + bundle["clf_2h_intercept"]
    cell_probs = np_sigmoid(logits_lin.squeeze(-1)).astype(np.float32)
    fov_prob_lin = float(cell_probs.mean())

    n_ens = int(live_cfg["n_mil_ensemble"])
    mil_probs: List[float] = []
    rel_attn_acc = np.zeros(len(Z), dtype=np.float32)
    for i in range(n_ens):
        h = Z @ bundle[f"mil_{i}_enc_fc_weight"].T + bundle[f"mil_{i}_enc_fc_bias"]
        h = np_layernorm(h, bundle[f"mil_{i}_enc_ln_weight"], bundle[f"mil_{i}_enc_ln_bias"])
        h = np_gelu(h)
        v = np.tanh(h @ bundle[f"mil_{i}_attn_V_weight"].T + bundle[f"mil_{i}_attn_V_bias"])
        u = np_sigmoid(h @ bundle[f"mil_{i}_attn_U_weight"].T + bundle[f"mil_{i}_attn_U_bias"])
        a_logits = (v * u) @ bundle[f"mil_{i}_attn_w_weight"].T + bundle[f"mil_{i}_attn_w_bias"]
        a_logits = a_logits.squeeze(-1)
        a_logits = a_logits - a_logits.max()
        aw = np.exp(a_logits)
        aw = aw / (aw.sum() + 1e-12)
        bag = (aw[:, None] * h).sum(axis=0)
        logit_bag = float(bag @ bundle[f"mil_{i}_cls_weight"].squeeze(0) + bundle[f"mil_{i}_cls_bias"].squeeze(0))
        mil_probs.append(float(np_sigmoid(logit_bag)))
        rel_attn_acc += (aw * len(Z)) / n_ens
    fov_prob_mil = float(np.mean(mil_probs))

    X_pca = (Z - bundle["pca_2h_mean"]) @ bundle["pca_2h_components"].T
    q_norm = X_pca / (np.linalg.norm(X_pca, axis=1, keepdims=True) + 1e-8)
    bg_pca = bundle["umap_bg_pca"]
    bg_norm = bg_pca / (np.linalg.norm(bg_pca, axis=1, keepdims=True) + 1e-8)
    sim = q_norm @ bg_norm.T
    k = min(15, sim.shape[1])
    topk_idx = np.argpartition(-sim, k - 1, axis=1)[:, :k]
    rows = np.arange(len(Z))[:, None]
    topk_sim = np.clip(sim[rows, topk_idx], 1e-4, None)
    topk_w = topk_sim / topk_sim.sum(axis=1, keepdims=True)
    umap_xy = (bundle["umap_bg_xy"][topk_idx] * topk_w[:, :, None]).sum(axis=1).astype(np.float32)

    return Z, cell_probs, fov_prob_lin, fov_prob_mil, rel_attn_acc.astype(np.float32), umap_xy


# --------------------------------------------------------------------------- #
# Preprocessing helpers
# --------------------------------------------------------------------------- #
def load_gray_255(path: Path) -> np.ndarray:
    """Read an image as a single 0-255 float channel."""
    arr = read_image(path).astype(np.float32)
    if arr.max() > 255.0:
        arr = arr / 257.0
    if arr.ndim == 3:
        dom = int(np.argmax([arr[:, :, c].mean() for c in range(min(3, arr.shape[-1]))]))
        arr = arr[:, :, dom]
    return np.clip(arr, 0.0, 255.0)


def extract_128_fluonorm_patches(
    actin_bg: np.ndarray, masks: np.ndarray, min_area: int = 200
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Crop cells, apply per-cell [P1, P99] -> [10, 255] FluoNorm and center on 128x128."""
    cids = np.unique(masks)
    cids = cids[cids > 0]
    valid_cids, patches, centroids, areas = [], [], [], []
    for cid in cids:
        ys, xs = np.where(masks == cid)
        area = int(ys.size)
        if area < min_area:
            continue
        y0, y1 = int(ys.min()), int(ys.max()) + 1
        x0, x1 = int(xs.min()), int(xs.max()) + 1
        sub_m = masks[y0:y1, x0:x1] == cid
        sub_img = actin_bg[y0:y1, x0:x1]
        vals = sub_img[sub_m]
        lo, hi = float(np.percentile(vals, 1)), float(np.percentile(vals, 99))
        if hi <= lo + 1e-3:
            lo, hi = float(vals.min()), float(vals.max())
        if hi > lo + 1e-3:
            norm_sub = np.clip((sub_img - lo) / (hi - lo) * 245.0 + 10.0, 10.0, 255.0).astype(np.uint8)
        else:
            norm_sub = np.full_like(sub_img, 128, dtype=np.uint8)
        norm_sub = np.where(sub_m, norm_sub, 0).astype(np.uint8)
        pf, _pm, _sc = center_pad_patch(norm_sub, np.where(sub_m, 255, 0).astype(np.uint8), patch_size=128, max_span=120)
        valid_cids.append(int(cid))
        patches.append(pf)
        centroids.append((float(xs.mean()), float(ys.mean())))
        areas.append(float(area))
    return (
        np.array(valid_cids, dtype=np.int32),
        np.stack(patches, axis=0) if patches else np.zeros((0, 128, 128), dtype=np.uint8),
        np.array(centroids, dtype=np.float32),
        np.array(areas, dtype=np.float32),
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build demo_fovs.npz for the live simulator.")
    parser.add_argument("--assets-dir", type=Path, required=True, help="Folder with model_bundle.npz and live_config.json.")
    parser.add_argument("--raw-dir", type=Path, required=True, help="Folder with the 8 raw 2h TIFFs.")
    parser.add_argument("--pairs-json", type=Path, default=None,
                        help="Optional JSON: {group: {ACTIN: file, DAPI: file}}. Default: <group>_actin.tif / <group>_dapi.tif.")
    parser.add_argument("--out", type=Path, required=True, help="Output path for demo_fovs.npz.")
    parser.add_argument("--qc-png", type=Path, default=None)
    parser.add_argument("--groups", nargs="+", default=list(CANONICAL_GROUPS))
    parser.add_argument("--display-max-w", type=int, default=1024)
    parser.add_argument("--min-area", type=int, default=200)
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    import torch
    import torch.nn.functional as F
    import timm
    from cellpose import models

    device = args.device
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device = torch.device(device)

    bundle = np.load(args.assets_dir / "model_bundle.npz")
    live_cfg = load_json(args.assets_dir / "live_config.json")
    pairs = json.loads(args.pairs_json.read_text(encoding="utf-8")) if args.pairs_json else {
        g: {"ACTIN": f"{g}_actin.tif", "DAPI": f"{g}_dapi.tif"} for g in args.groups
    }

    # Cellpose (v3 cyto3 when available, otherwise v4 CellposeModel).
    try:
        cp_model = models.Cellpose(gpu=(device.type == "cuda"), model_type="cyto3")
        cp_mode = "v3"
    except Exception:
        cp_model = models.CellposeModel(gpu=(device.type == "cuda"))
        cp_mode = "v4"
    print(f"Cellpose ready (API={cp_mode}, device={device})")

    backbone = timm.create_model(
        live_cfg["backbone_timm_id"], pretrained=True, num_classes=0, dynamic_img_size=True
    ).eval().to(device)
    bcfg = timm.data.resolve_model_data_config(backbone)
    mean_t = torch.tensor(bcfg["mean"], device=device).view(1, 3, 1, 1)
    std_t = torch.tensor(bcfg["std"], device=device).view(1, 3, 1, 1)
    target_sz = int(live_cfg["backbone_img_size"])

    @torch.inference_mode()
    def extract_feats(patches_u8: np.ndarray, bs: int = 128) -> np.ndarray:
        outs = []
        for s in range(0, len(patches_u8), bs):
            b = torch.from_numpy(patches_u8[s:s + bs]).to(device)
            x = b.float().div_(255.0).unsqueeze(1).repeat(1, 3, 1, 1)
            if x.shape[-1] != target_sz:
                x = F.interpolate(x, size=(target_sz, target_sz), mode="bilinear", align_corners=False)
            x = (x - mean_t) / std_t
            with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
                outs.append(backbone(x).float().cpu().numpy())
        return np.concatenate(outs, axis=0).astype(np.float32)

    demo_arrays: Dict[str, np.ndarray] = {}
    qc_previews: Dict[str, Tuple[Any, ...]] = {}

    for g in args.groups:
        t0 = time.time()
        actin_raw = load_gray_255(args.raw_dir / pairs[g]["ACTIN"])
        dapi_raw = load_gray_255(args.raw_dir / pairs[g]["DAPI"])
        actin_bg, _ = rolling_ball_bg_subtract(actin_raw, radius_px=120)
        dapi_bg, _ = rolling_ball_bg_subtract(dapi_raw, radius_px=100)

        img_cp = np.stack([np.zeros_like(actin_bg), actin_bg, dapi_bg], axis=-1)
        if cp_mode == "v3":
            masks, _, _, _ = cp_model.eval(img_cp, channels=[2, 3], diameter=None)
        else:
            masks = cp_model.eval(img_cp, diameter=None)[0]
        masks = masks.astype(np.int32)

        valid_cids, patches_u8, centroids, _areas = extract_128_fluonorm_patches(actin_bg, masks, min_area=args.min_area)
        if len(valid_cids) < 8:
            raise RuntimeError(f"[{g}] too few valid cells ({len(valid_cids)}); check the input pair.")

        feats_raw = extract_feats(patches_u8)
        Z_white, cell_probs, fov_lin, fov_mil, rel_attn, umap_xy = run_bundle_inference(feats_raw, bundle, live_cfg)

        top_k = min(4, len(valid_cids))
        top4_order = np.argsort(-rel_attn)[:top_k].astype(np.int32)

        h, w = masks.shape
        scale_disp = min(1.0, float(args.display_max_w) / float(w))
        dh, dw = int(round(h * scale_disp)), int(round(w * scale_disp))
        lut = np.zeros(int(masks.max()) + 1, dtype=np.uint16)
        for new_idx, old_cid in enumerate(valid_cids, start=1):
            lut[old_cid] = new_idx
        masks_disp = cv2.resize(lut[masks], (dw, dh), interpolation=cv2.INTER_NEAREST).astype(np.uint16)

        disp_g = stretch_u8(actin_bg, 1.0, 99.6)
        disp_b = stretch_u8(dapi_bg, 1.0, 99.6)
        rgb_full = np.stack([np.zeros_like(disp_g), disp_g, disp_b], axis=-1)
        rgb_disp = cv2.resize(rgb_full, (dw, dh), interpolation=cv2.INTER_AREA).astype(np.uint8)
        actin_disp = cv2.resize(disp_g, (dw, dh), interpolation=cv2.INTER_AREA).astype(np.uint8)
        dapi_disp = cv2.resize(disp_b, (dw, dh), interpolation=cv2.INTER_AREA).astype(np.uint8)
        centroids_disp = (centroids * scale_disp).astype(np.float32)

        demo_arrays[f"{g}_rgb_disp"] = rgb_disp
        demo_arrays[f"{g}_actin_disp"] = actin_disp
        demo_arrays[f"{g}_dapi_disp"] = dapi_disp
        demo_arrays[f"{g}_masks_disp"] = masks_disp
        demo_arrays[f"{g}_centroids_disp"] = centroids_disp
        demo_arrays[f"{g}_cell_probs"] = cell_probs
        demo_arrays[f"{g}_cell_rel_attn"] = rel_attn
        demo_arrays[f"{g}_umap_xy"] = umap_xy
        demo_arrays[f"{g}_fov_prob_lin"] = np.array([fov_lin], dtype=np.float32)
        demo_arrays[f"{g}_fov_prob_mil"] = np.array([fov_mil], dtype=np.float32)
        demo_arrays[f"{g}_top4_idx"] = top4_order
        demo_arrays[f"{g}_top4_patches"] = patches_u8[top4_order]
        demo_arrays[f"{g}_top4_Z_white"] = Z_white[top4_order].astype(np.float32)
        demo_arrays[f"{g}_top4_attn"] = rel_attn[top4_order].astype(np.float32)
        demo_arrays[f"{g}_top4_probs"] = cell_probs[top4_order].astype(np.float32)

        qc_previews[g] = (rgb_disp, centroids_disp, top4_order, len(valid_cids), fov_lin, fov_mil)
        print(
            f"[{g}] done ({time.time() - t0:.1f}s) | cells={len(valid_cids):3d} | "
            f"Linear P(M2)={fov_lin:.3f} | MIL P(M2)={fov_mil:.3f} | Top1 attn={rel_attn[top4_order[0]]:.2f}x"
        )

    ensure_dir(args.out.parent)
    np.savez_compressed(args.out, **demo_arrays)
    print(f"\ndemo bundle written: {args.out} ({args.out.stat().st_size / 1024 / 1024:.2f} MB, {len(demo_arrays)} arrays)")

    if args.qc_png is not None:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(2, 2, figsize=(15, 7.2), constrained_layout=True)
        for ax, g in zip(axes.ravel(), args.groups):
            rgb_d, c_d, t4, n_c, p_lin, p_mil = qc_previews[g]
            ax.imshow(rgb_d)
            for rank, idx in enumerate(t4, start=1):
                cx, cy = c_d[idx]
                ax.scatter([cx], [cy], s=140, facecolors="none", edgecolors="#FF3B30", linewidths=1.8)
                ax.text(cx + 10, cy - 8, f"P{rank}", color="white", fontsize=8.5, fontweight="bold")
            ax.set_title(f"{GROUP_DISPLAY_LABELS[g]} | n={n_c} | Lin={p_lin:.2f}, MIL={p_mil:.2f}", fontsize=10.5)
            ax.axis("off")
        ensure_dir(args.qc_png.parent)
        fig.savefig(args.qc_png, dpi=220, bbox_inches="tight")
        plt.close(fig)
        print(f"QC figure written: {args.qc_png}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
