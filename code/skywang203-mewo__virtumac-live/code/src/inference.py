"""DINOv2 feature extraction and pure-NumPy Attention-MIL inference kernel.

To keep cold-start latency minimal on CPU containers, PyTorch and ``timm`` are
imported lazily only when a user uploads a custom 2h microscopy image. All
downstream whitening, linear probing, 5-seed Gated Attention-MIL inference, and
PCA-to-UMAP k-NN projection run in pure NumPy.
"""

from __future__ import annotations

import os
import time
from pathlib import Path
from typing import Any, Dict, Optional, Union

import cv2
import numpy as np
from scipy.special import erf

from .config import AssetBundle, load_assets
from .preprocessing import (
    build_display_arrays,
    extract_fluonorm_patches,
    fast_rolling_ball_background,
    read_microscopy_channel,
    segment_cells_cpu,
)

_BACKBONE_CACHE: Dict[str, Any] = {
    "backbone_id": None,
    "model": None,
    "mean": None,
    "std": None,
    "device": None,
}


# ==================== Pure-NumPy Activations & Layers ====================
def np_sigmoid(x: np.ndarray) -> np.ndarray:
    """Numerically stable sigmoid activation."""
    return 1.0 / (1.0 + np.exp(-np.clip(x, -40.0, 40.0)))


def np_gelu(x: np.ndarray) -> np.ndarray:
    """Exact Gaussian Error Linear Unit (GELU) activation."""
    return 0.5 * x * (1.0 + erf(x / np.sqrt(2.0)))


def np_layernorm(
    x: np.ndarray,
    weight: np.ndarray,
    bias: np.ndarray,
    eps: float = 1e-5,
) -> np.ndarray:
    """Last-axis LayerNorm matching PyTorch semantics."""
    mean = x.mean(axis=-1, keepdims=True)
    var = ((x - mean) ** 2).mean(axis=-1, keepdims=True)
    return (x - mean) / np.sqrt(var + eps) * weight + bias


# ==================== Lazy DINOv2 Feature Extractor ====================
def get_dinov2_backbone(backbone_id: str, device: Optional[str] = None) -> Dict[str, Any]:
    """Lazily load and cache the frozen DINOv2 ViT backbone via ``timm``."""
    if (
        _BACKBONE_CACHE["model"] is not None
        and _BACKBONE_CACHE["backbone_id"] == backbone_id
    ):
        return _BACKBONE_CACHE

    import timm
    import torch

    use_cuda = torch.cuda.is_available() if device is None else (device == "cuda")
    if not use_cuda:
        torch.set_num_threads(min(4, max(1, os.cpu_count() or 2)))

    dev = torch.device("cuda" if use_cuda else "cpu")
    try:
        model = timm.create_model(
            backbone_id,
            pretrained=True,
            num_classes=0,
            dynamic_img_size=True,
        ).eval().to(dev)
    except Exception as exc:
        raise RuntimeError(
            f"Failed to load DINOv2 backbone '{backbone_id}' ({type(exc).__name__}). "
            "Check network access or set HF_ENDPOINT to an accessible mirror."
        ) from exc

    data_cfg = timm.data.resolve_model_data_config(model)
    _BACKBONE_CACHE["backbone_id"] = backbone_id
    _BACKBONE_CACHE["model"] = model
    _BACKBONE_CACHE["mean"] = torch.tensor(data_cfg["mean"], device=dev).view(1, 3, 1, 1)
    _BACKBONE_CACHE["std"] = torch.tensor(data_cfg["std"], device=dev).view(1, 3, 1, 1)
    _BACKBONE_CACHE["device"] = dev
    return _BACKBONE_CACHE


def extract_dinov2_embeddings(
    patches_u8: np.ndarray,
    backbone_id: str,
    img_size: int = 126,
    batch_size: int = 64,
) -> np.ndarray:
    """Encode single-cell uint8 FluoNorm patches into 384-D DINOv2 embeddings."""
    import torch
    import torch.nn.functional as F

    bb = get_dinov2_backbone(backbone_id)
    model, mean_t, std_t, dev = bb["model"], bb["mean"], bb["std"], bb["device"]

    outputs = []
    with torch.inference_mode():
        for start in range(0, len(patches_u8), batch_size):
            batch = torch.from_numpy(patches_u8[start:start + batch_size]).to(dev)
            x = batch.float().div_(255.0).unsqueeze(1).repeat(1, 3, 1, 1)
            if x.shape[-1] != img_size or x.shape[-2] != img_size:
                x = F.interpolate(
                    x,
                    size=(img_size, img_size),
                    mode="bilinear",
                    align_corners=False,
                )
            x = (x - mean_t) / std_t
            outputs.append(model(x).float().cpu().numpy())

    return np.concatenate(outputs, axis=0).astype(np.float32)


# ==================== Pure-NumPy Downstream Inference ====================
def infer_from_embeddings(
    feats_raw: np.ndarray,
    assets: AssetBundle,
) -> Dict[str, Any]:
    """Run M0-anchored ZCA whitening, linear probe, 5-seed MIL, and UMAP k-NN."""
    b = assets.bundle

    # 1) M0-anchored robust scaling + ZCA whitening
    z_white = np.clip((feats_raw - b["m0_2h_med"]) / b["m0_2h_scale"], -10.0, 10.0)
    z_white = np.clip(z_white @ b["m0_2h_W"], -10.0, 10.0).astype(np.float32)

    # 2) Cell-level linear probe P(M2)
    logits_lin = z_white @ b["clf_2h_coef"].T + b["clf_2h_intercept"]
    cell_probs = np_sigmoid(logits_lin.squeeze(-1)).astype(np.float32)
    fov_prob_lin = float(cell_probs.mean())

    # 3) 5-seed Gated Attention-MIL ensemble for FOV fate & pioneer weights
    n_ens = int(assets.cfg["n_mil_ensemble"])
    mil_probs = []
    rel_attn_acc = np.zeros(len(z_white), dtype=np.float32)
    for i in range(n_ens):
        h = z_white @ b[f"mil_{i}_enc_fc_weight"].T + b[f"mil_{i}_enc_fc_bias"]
        h = np_layernorm(h, b[f"mil_{i}_enc_ln_weight"], b[f"mil_{i}_enc_ln_bias"])
        h = np_gelu(h)

        v = np.tanh(h @ b[f"mil_{i}_attn_V_weight"].T + b[f"mil_{i}_attn_V_bias"])
        u = np_sigmoid(h @ b[f"mil_{i}_attn_U_weight"].T + b[f"mil_{i}_attn_U_bias"])
        a_logits = (v * u) @ b[f"mil_{i}_attn_w_weight"].T + b[f"mil_{i}_attn_w_bias"]
        a_logits = a_logits.squeeze(-1)
        a_logits = a_logits - a_logits.max()

        aw = np.exp(a_logits)
        aw = aw / (aw.sum() + 1e-12)

        bag = (aw[:, None] * h).sum(axis=0)
        logit_bag = float(
            bag @ b[f"mil_{i}_cls_weight"].squeeze(0)
            + b[f"mil_{i}_cls_bias"].squeeze(0)
        )
        mil_probs.append(float(np_sigmoid(logit_bag)))
        rel_attn_acc += (aw * len(z_white)) / float(n_ens)

    fov_prob_mil = float(np.mean(mil_probs))

    # 4) Cosine k-NN barycentric projection into reference 2D UMAP manifold
    x_pca = (z_white - b["pca_2h_mean"]) @ b["pca_2h_components"].T
    q_norm = x_pca / (np.linalg.norm(x_pca, axis=1, keepdims=True) + 1e-8)
    sim = q_norm @ assets.umap_bg_pca_norm.T

    n_ref = sim.shape[1]
    k = min(15, n_ref)
    if k < n_ref:
        topk_idx = np.argpartition(-sim, k - 1, axis=1)[:, :k]
    else:
        topk_idx = np.broadcast_to(np.arange(n_ref), (len(z_white), n_ref))

    rows = np.arange(len(z_white))[:, None]
    topk_sim = np.clip(sim[rows, topk_idx], 1e-4, None)
    topk_w = topk_sim / topk_sim.sum(axis=1, keepdims=True)
    umap_xy = (assets.umap_bg_xy[topk_idx] * topk_w[:, :, None]).sum(axis=1).astype(np.float32)

    return {
        "z_white": z_white,
        "cell_probs": cell_probs,
        "fov_prob_lin": fov_prob_lin,
        "fov_prob_mil": fov_prob_mil,
        "cell_rel_attn": rel_attn_acc,
        "umap_xy": umap_xy,
    }


def run_custom_fov_pipeline(
    actin_path: Union[str, Path],
    dapi_path: Optional[Union[str, Path]] = None,
    assets: Optional[AssetBundle] = None,
    min_cells: int = 3,
) -> Dict[str, Any]:
    """End-to-end preprocessing and blind neural inference on a custom 2h FOV."""
    if assets is None:
        assets = load_assets()

    t0 = time.perf_counter()
    actin_raw, is_merge, raw_arr = read_microscopy_channel(actin_path, prefer_channel="G")

    notice = ""
    if dapi_path is not None:
        dapi_raw, _, _ = read_microscopy_channel(dapi_path, prefer_channel="B")
        if dapi_raw.shape != actin_raw.shape:
            dapi_raw = cv2.resize(
                dapi_raw,
                (actin_raw.shape[1], actin_raw.shape[0]),
                interpolation=cv2.INTER_LINEAR,
            )
    elif is_merge and raw_arr.ndim == 3 and raw_arr.shape[-1] >= 3:
        dapi_raw = np.clip(raw_arr[:, :, 2], 0.0, 255.0)
        notice = (
            "检测到彩色合成图，已自动拆分 G/B 通道；为避免通道间溢色影响定量分析，"
            "推荐优先上传未合并的单通道原图。"
        )
    else:
        dapi_raw = None

    actin_bg = fast_rolling_ball_background(actin_raw, radius_px=120)
    dapi_bg = (
        fast_rolling_ball_background(dapi_raw, radius_px=100)
        if dapi_raw is not None
        else None
    )
    masks = segment_cells_cpu(actin_bg, dapi_bg)
    valid_cids, patches_u8, centroids = extract_fluonorm_patches(actin_bg, masks, min_area=180)
    if len(valid_cids) < min_cells:
        raise ValueError(
            f"Only {len(valid_cids)} valid cells detected (minimum required: {min_cells}). "
            "Please verify the image channel, focus, and dynamic range."
        )

    feats_raw = extract_dinov2_embeddings(
        patches_u8=patches_u8,
        backbone_id=assets.cfg["backbone_timm_id"],
        img_size=int(assets.cfg["backbone_img_size"]),
    )
    inf = infer_from_embeddings(feats_raw, assets)

    top_k = min(4, len(valid_cids))
    top4_order = np.argsort(-inf["cell_rel_attn"])[:top_k].astype(np.int32)
    disp = build_display_arrays(actin_bg, dapi_bg, masks, valid_cids, centroids)

    elapsed = time.perf_counter() - t0
    return {
        "source_type": "custom",
        "label": f"Custom 2h FOV: {Path(actin_path).name} ({elapsed:.1f}s)",
        "group_key": "CUSTOM",
        "rgb_disp": disp["rgb_disp"],
        "actin_disp": disp["actin_disp"],
        "dapi_disp": disp["dapi_disp"],
        "masks_disp": disp["masks_disp"],
        "centroids_disp": disp["centroids_disp"],
        "cell_probs": inf["cell_probs"],
        "cell_rel_attn": inf["cell_rel_attn"],
        "umap_xy": inf["umap_xy"],
        "fov_prob_lin": inf["fov_prob_lin"],
        "fov_prob_mil": inf["fov_prob_mil"],
        "top4_idx": top4_order,
        "top4_patches": patches_u8[top4_order],
        "top4_Z_white": inf["z_white"][top4_order],
        "top4_attn": inf["cell_rel_attn"][top4_order],
        "top4_probs": inf["cell_probs"][top4_order],
        "notice": notice,
    }
