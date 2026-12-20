#!/usr/bin/env python3
"""Per-cell FluoNorm normalization and backbone feature extraction.

For every single-cell patch the intra-cell intensities (mask > 0) are linearly
rescaled from their own [P1, P99] range to [10, 255], background pixels are set
to 0, and the resulting patch is encoded by the three frozen backbones::

    <out-dir>/Features_<tp>_<backbone>_FluoNorm.npy

These ``*_FluoNorm.npy`` matrices are the upstream input of
``training/benchmark_baselines.py``, ``training/ablation_cross_time.py`` and
``training/export_live_assets.py``.
"""

from __future__ import annotations

import argparse
import gc
import sys
import time
from pathlib import Path
from typing import List, Tuple

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import ensure_dir  # noqa: E402

MODEL_SPECS: List[Tuple[str, str, int, bool]] = [
    ("dinov2_vits14", "vit_small_patch14_dinov2.lvd142m", 126, True),
    ("dinov3_vits16", "vit_small_patch16_dinov3.lvd1689m", 128, True),
    ("dinov3_convnext_small", "convnext_small.dinov3_lvd1689m", 128, False),
]


def build_per_cell_norm(patches_fluo: np.ndarray, patches_sil: np.ndarray):
    """Return ``(normalized_u8, raw_cell_means, normalized_cell_means)``."""
    n = patches_fluo.shape[0]
    out = np.zeros_like(patches_fluo, dtype=np.uint8)
    raw_means = np.zeros(n, dtype=np.float32)
    norm_means = np.zeros(n, dtype=np.float32)
    for i in range(n):
        m = patches_sil[i] > 0
        vals = patches_fluo[i][m]
        if vals.size == 0:
            continue
        raw_means[i] = float(vals.mean())
        lo = float(np.percentile(vals, 1))
        hi = float(np.percentile(vals, 99))
        if hi <= lo + 1e-3:
            hi = float(vals.max())
            lo = float(vals.min())
        if hi > lo + 1e-3:
            scaled = np.clip(
                (patches_fluo[i].astype(np.float32) - lo) / (hi - lo) * 245.0 + 10.0, 10.0, 255.0
            ).astype(np.uint8)
            out[i] = np.where(m, scaled, 0)
        else:
            out[i] = np.where(m, 128, 0).astype(np.uint8)
        norm_means[i] = float(out[i][m].mean())
    return out, raw_means, norm_means


def run_extract(model, arr_u8: np.ndarray, target_sz: int, mean_t, std_t, device, batch_size: int) -> np.ndarray:
    import torch
    import torch.nn.functional as F

    n = arr_u8.shape[0]
    feats = []
    t0 = time.time()
    with torch.inference_mode():
        for step, start in enumerate(range(0, n, batch_size), 1):
            b = torch.from_numpy(arr_u8[start:start + batch_size]).to(device, non_blocking=True)
            x = b.float().div_(255.0).unsqueeze(1).repeat(1, 3, 1, 1)
            if x.shape[-1] != target_sz:
                x = F.interpolate(x, size=(target_sz, target_sz), mode="bilinear", align_corners=False)
            x = (x - mean_t) / std_t
            with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
                feats.append(model(x).float().cpu().numpy())
            if step % 15 == 0 or start + batch_size >= n:
                print(f"    progress {min(start + batch_size, n)}/{n} ({time.time() - t0:.1f}s)")
    return np.concatenate(feats, axis=0).astype(np.float32)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="FluoNorm normalization + feature extraction.")
    parser.add_argument("--patches-dir", type=Path, required=True, help="Folder with VirtuMac_Patches_128x128_<tp>.npz.")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--meta-dir", type=Path, default=None, help="Optional folder with VirtuMac_Metadata_<tp>.csv for brightness diagnostics.")
    parser.add_argument("--timepoints", nargs="+", default=["2h", "6h"])
    parser.add_argument("--backbones", nargs="+", default=[m[0] for m in MODEL_SPECS])
    parser.add_argument("--batch-size", type=int, default=0, help="0 = auto (256 on CUDA, 128 on CPU).")
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    import timm
    import torch

    device = args.device
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device = torch.device(device)
    batch_size = args.batch_size or (256 if device.type == "cuda" else 128)
    out_dir = ensure_dir(args.out_dir)

    norm_cache = {}
    for tp in args.timepoints:
        npz_path = args.patches_dir / f"VirtuMac_Patches_128x128_{tp}.npz"
        if not npz_path.exists():
            print(f"[skip] {npz_path.name} not found")
            continue
        data = np.load(npz_path)
        p_norm, raw_m, norm_m = build_per_cell_norm(data["patches_fluo"], data["patches_silhouette"])
        data.close()
        norm_cache[tp] = p_norm
        print(f"[{tp}] FluoNorm done: {p_norm.shape}")
        if args.meta_dir is not None:
            meta_path = args.meta_dir / f"VirtuMac_Metadata_{tp}.csv"
            if meta_path.exists():
                df_m = pd.read_csv(meta_path)
                chk = df_m[["group"]].assign(raw_mean=raw_m, fluonorm_mean=norm_m).groupby("group").mean()
                print(chk.round(2).to_string())

    specs = [m for m in MODEL_SPECS if m[0] in args.backbones]
    for short_name, timm_id, img_sz, is_vit in specs:
        print(f"\n>>> loading {short_name} ({timm_id})")
        try:
            model = timm.create_model(
                timm_id, pretrained=True, num_classes=0, **({"dynamic_img_size": True} if is_vit else {})
            ).eval().to(device)
            run_sz = img_sz
        except Exception:
            model = timm.create_model(timm_id, pretrained=True, num_classes=0).eval().to(device)
            run_sz = timm.data.resolve_model_data_config(model)["input_size"][-1]
        cfg = timm.data.resolve_model_data_config(model)
        mean_t = torch.tensor(cfg["mean"], device=device).view(1, 3, 1, 1)
        std_t = torch.tensor(cfg["std"], device=device).view(1, 3, 1, 1)

        for tp, p_norm in norm_cache.items():
            print(f"  extracting [{tp} | FluoNorm] ...")
            f_mat = run_extract(model, p_norm, run_sz, mean_t, std_t, device, batch_size)
            out_p = out_dir / f"Features_{tp}_{short_name}_FluoNorm.npy"
            np.save(out_p, f_mat)
            print(f"  saved: {out_p.name} {f_mat.shape}")

        del model
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

    print("\nFluoNorm feature extraction finished.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
