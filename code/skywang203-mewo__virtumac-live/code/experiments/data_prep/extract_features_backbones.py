#!/usr/bin/env python3
"""Extract frozen backbone features for 2h / 6h patches (texture + silhouette ablation).

Three backbones are supported (matching the upstream benchmark):

* ``dinov2_vits14``          -> timm ``vit_small_patch14_dinov2.lvd142m``  (126 px input, 384-D)
* ``dinov3_vits16``          -> timm ``vit_small_patch16_dinov3.lvd1689m`` (128 px input, 384-D)
* ``dinov3_convnext_small``  -> timm ``convnext_small.dinov3_lvd1689m``    (128 px input, 768-D)

For each timepoint and backbone two matrices are written::

    <out-dir>/Features_<tp>_<backbone>_Fluo.npy
    <out-dir>/Features_<tp>_<backbone>_Silhouette.npy   (unless --skip-silhouette)
"""

from __future__ import annotations

import argparse
import gc
import sys
from pathlib import Path
from typing import List, Tuple

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import ensure_dir  # noqa: E402

# (short_name, timm_id, image_size, is_vit)
MODEL_SPECS: List[Tuple[str, str, int, bool]] = [
    ("dinov2_vits14", "vit_small_patch14_dinov2.lvd142m", 126, True),
    ("dinov3_vits16", "vit_small_patch16_dinov3.lvd1689m", 128, True),
    ("dinov3_convnext_small", "convnext_small.dinov3_lvd1689m", 128, False),
]


def extract_array_features(model, patches_u8: np.ndarray, target_size: int, mean_t, std_t, batch_size: int, device) -> np.ndarray:
    """Encode uint8 single-channel patches into backbone embeddings."""
    import torch
    import torch.nn.functional as F

    feats = []
    with torch.inference_mode():
        for start in range(0, len(patches_u8), batch_size):
            batch = torch.from_numpy(patches_u8[start:start + batch_size]).to(device, non_blocking=True)
            x = batch.float().div_(255.0).unsqueeze(1).repeat(1, 3, 1, 1)
            if x.shape[-1] != target_size:
                x = F.interpolate(x, size=(target_size, target_size), mode="bilinear", align_corners=False)
            x = (x - mean_t) / std_t
            with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
                out = model(x)
            feats.append(out.float().cpu().numpy())
    return np.concatenate(feats, axis=0).astype(np.float32)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Backbone feature extraction (texture + silhouette).")
    parser.add_argument("--patches-dir", type=Path, required=True, help="Folder with VirtuMac_Patches_128x128_<tp>.npz.")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--timepoints", nargs="+", default=["2h", "6h"])
    parser.add_argument("--backbones", nargs="+", default=[m[0] for m in MODEL_SPECS])
    parser.add_argument("--batch-size", type=int, default=256)
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    parser.add_argument("--skip-silhouette", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    import timm
    import torch

    device = args.device
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device = torch.device(device)
    out_dir = ensure_dir(args.out_dir)
    specs = [m for m in MODEL_SPECS if m[0] in args.backbones]

    for short_name, timm_id, img_size, is_vit in specs:
        print(f"\n=== loading {short_name} ({timm_id}) ===")
        kwargs = {"pretrained": True, "num_classes": 0}
        if is_vit:
            kwargs["dynamic_img_size"] = True
        model = timm.create_model(timm_id, **kwargs).eval().to(device)
        data_cfg = timm.data.resolve_model_data_config(model)
        mean_t = torch.tensor(data_cfg["mean"], device=device).view(1, 3, 1, 1)
        std_t = torch.tensor(data_cfg["std"], device=device).view(1, 3, 1, 1)

        for tp in args.timepoints:
            npz_path = args.patches_dir / f"VirtuMac_Patches_128x128_{tp}.npz"
            if not npz_path.exists():
                print(f"  [skip] {npz_path.name} not found")
                continue
            data = np.load(npz_path)
            f_fluo = extract_array_features(model, data["patches_fluo"], img_size, mean_t, std_t, args.batch_size, device)
            np.save(out_dir / f"Features_{tp}_{short_name}_Fluo.npy", f_fluo)
            print(f"  [{tp} Fluo]       shape={f_fluo.shape} -> Features_{tp}_{short_name}_Fluo.npy")
            if not args.skip_silhouette and "patches_silhouette" in data.files:
                f_sil = extract_array_features(model, data["patches_silhouette"], img_size, mean_t, std_t, args.batch_size, device)
                np.save(out_dir / f"Features_{tp}_{short_name}_Silhouette.npy", f_sil)
                print(f"  [{tp} Silhouette] shape={f_sil.shape} -> Features_{tp}_{short_name}_Silhouette.npy")
            data.close()

        del model
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

    print("\nBackbone feature extraction finished.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
