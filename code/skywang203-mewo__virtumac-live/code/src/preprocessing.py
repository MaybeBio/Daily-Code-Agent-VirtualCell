"""Microscopy I/O, background removal, CPU segmentation, and FluoNorm extraction.

This module implements the anti-shortcut single-cell preprocessing pipeline:
1. Bit-depth-safe fluorescence image reading (8-bit/16-bit TIFF, PNG, JPEG).
2. Fast rolling-ball illumination background subtraction.
3. Lightweight Otsu + nuclear-seeded watershed segmentation for CPU inference.
4. Per-cell ``FluoNorm`` (1st-99th percentile intensity normalization on zeroed
   backgrounds) to prevent downstream vision models from exploiting global
   exposure shortcuts.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Optional, Tuple, Union

import cv2
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage.feature import peak_local_max
from skimage.segmentation import watershed


def read_microscopy_channel(
    file_path: Union[str, Path],
    prefer_channel: str = "G",
) -> Tuple[np.ndarray, bool, np.ndarray]:
    """Read a fluorescence microscopy image and return a 0-255 float32 channel.

    Args:
        file_path: Path to an input ``.tif/.tiff/.png/.jpg`` image.
        prefer_channel: Preferred color channel (``"G"`` for F-actin, ``"B"`` for
            DAPI, or ``"auto"`` to pick the channel with highest mean intensity).

    Returns:
        Tuple of ``(channel_f32, is_rgb_merge, raw_scaled_array)``.
    """
    import tifffile

    path = Path(file_path)
    if not path.is_file():
        raise FileNotFoundError(f"Input image not found: {path}")

    arr: Optional[np.ndarray] = None
    try:
        arr = tifffile.imread(str(path))
    except Exception:
        bgr = cv2.imread(str(path), cv2.IMREAD_UNCHANGED)
        if bgr is not None:
            arr = bgr[:, :, ::-1] if bgr.ndim == 3 else bgr

    if arr is None:
        arr = np.array(Image.open(str(path)))

    arr = arr.astype(np.float32)
    # Normalize 16-bit microscopy images into [0, 255] dynamic range.
    if arr.max() > 255.0:
        arr = arr / 257.0

    is_rgb_merge = False
    if arr.ndim == 3 and arr.shape[-1] >= 3:
        g_mean = float(arr[:, :, 1].mean())
        b_mean = float(arr[:, :, 2].mean())
        if g_mean > 3.0 and b_mean > 3.0:
            is_rgb_merge = True

        if prefer_channel == "B":
            ch = arr[:, :, 2]
        elif prefer_channel == "G":
            ch = arr[:, :, 1]
        else:
            dom = int(np.argmax([arr[:, :, c].mean() for c in range(3)]))
            ch = arr[:, :, dom]
        return np.clip(ch, 0.0, 255.0), is_rgb_merge, arr

    if arr.ndim == 3:
        arr = arr[:, :, 0]
    return np.clip(arr, 0.0, 255.0), False, arr


def fast_rolling_ball_background(
    img_f32: np.ndarray,
    radius_px: int = 120,
) -> np.ndarray:
    """Subtract uneven illumination via downsampled morphological opening."""
    h, w = img_f32.shape
    sh, sw = max(16, h // 4), max(16, w // 4)
    small = cv2.resize(img_f32, (sw, sh), interpolation=cv2.INTER_AREA)

    k = max(5, (radius_px // 4) * 2 + 1)
    kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (k, k))
    bg_small = cv2.morphologyEx(small, cv2.MORPH_OPEN, kernel)
    bg_small = cv2.GaussianBlur(bg_small, (0, 0), sigmaX=max(2.0, k / 6.0))
    bg = cv2.resize(bg_small, (w, h), interpolation=cv2.INTER_LINEAR)
    return np.clip(img_f32 - bg, 0.0, 255.0)


def percentile_stretch_u8(
    ch: np.ndarray,
    p_lo: float = 1.0,
    p_hi: float = 99.6,
) -> np.ndarray:
    """Linearly stretch a single fluorescence channel to uint8 for display."""
    pos = ch[ch > 0]
    if pos.size < 30:
        return np.zeros_like(ch, dtype=np.uint8)
    lo = float(np.percentile(ch, p_lo))
    hi = float(np.percentile(ch, p_hi))
    if hi <= lo + 1e-3:
        hi = float(ch.max())
    return np.clip((ch - lo) / max(hi - lo, 1e-3) * 255.0, 0.0, 255.0).astype(np.uint8)


def segment_cells_cpu(
    actin_bg: np.ndarray,
    dapi_bg: Optional[np.ndarray] = None,
    min_nuc_dist: int = 18,
    min_cell_dist: int = 22,
) -> np.ndarray:
    """Fast CPU instance segmentation using Otsu foreground + watershed.

    When a paired DAPI nuclear channel is available, nuclear distance-transform
    peaks are used as watershed seeds to split touching cells more reliably.
    """
    a_u8 = percentile_stretch_u8(actin_bg, 2.0, 99.5)
    a_blur = cv2.GaussianBlur(a_u8, (5, 5), 0)
    otsu_t, _ = cv2.threshold(a_blur, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)

    fg = a_blur > max(12, int(otsu_t * 0.65))
    fg = ndi.binary_fill_holes(fg)
    k5 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5))
    fg = cv2.morphologyEx(fg.astype(np.uint8), cv2.MORPH_OPEN, k5) > 0

    dist = ndi.distance_transform_edt(fg)
    if dapi_bg is not None and float(dapi_bg.max()) > 5.0:
        d_u8 = percentile_stretch_u8(dapi_bg, 2.0, 99.5)
        d_blur = cv2.GaussianBlur(d_u8, (5, 5), 0)
        d_t, _ = cv2.threshold(d_blur, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
        nuc = (d_blur > max(20, int(d_t * 0.75))) & fg
        nuc = ndi.binary_fill_holes(nuc)
        d_dist = ndi.distance_transform_edt(nuc)
        coords = peak_local_max(d_dist, min_distance=min_nuc_dist, labels=nuc)
    else:
        coords = peak_local_max(dist, min_distance=min_cell_dist, labels=fg)

    markers = np.zeros(fg.shape, dtype=np.int32)
    for idx, (row, col) in enumerate(coords, start=1):
        markers[row, col] = idx

    if len(coords) == 0:
        labeled, _ = ndi.label(fg)
        return labeled.astype(np.int32)

    return watershed(-dist, markers, mask=fg).astype(np.int32)


def extract_fluonorm_patches(
    actin_bg: np.ndarray,
    masks: np.ndarray,
    patch_size: int = 128,
    max_cell_span: int = 120,
    min_area: int = 180,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Crop masked single cells and apply per-cell FluoNorm intensity scaling.

    Neighboring pixels outside each cell mask are zeroed out, and intra-cell
    intensities are independently rescaled from [P1, P99] to [10, 255] before
    centering on a square canvas.
    """
    cids = np.unique(masks)
    cids = cids[cids > 0]

    valid_cids = []
    patches = []
    centroids = []

    for cid in cids:
        ys, xs = np.where(masks == cid)
        if ys.size < min_area:
            continue

        y0, y1 = int(ys.min()), int(ys.max()) + 1
        x0, x1 = int(xs.min()), int(xs.max()) + 1
        sub_mask = masks[y0:y1, x0:x1] == cid
        sub_img = actin_bg[y0:y1, x0:x1]
        vals = sub_img[sub_mask]

        lo = float(np.percentile(vals, 1))
        hi = float(np.percentile(vals, 99))
        if hi <= lo + 1e-3:
            lo, hi = float(vals.min()), float(vals.max())

        if hi > lo + 1e-3:
            norm_sub = np.clip(
                (sub_img - lo) / (hi - lo) * 245.0 + 10.0,
                10.0,
                255.0,
            ).astype(np.uint8)
        else:
            norm_sub = np.full_like(sub_img, 128, dtype=np.uint8)
        norm_sub = np.where(sub_mask, norm_sub, 0).astype(np.uint8)

        bh, bw = norm_sub.shape
        if max(bh, bw) > max_cell_span:
            scale = float(max_cell_span) / float(max(bh, bw))
            nh = max(1, int(round(bh * scale)))
            nw = max(1, int(round(bw * scale)))
            norm_sub = cv2.resize(norm_sub, (nw, nh), interpolation=cv2.INTER_AREA)
            mask_rs = (
                cv2.resize(sub_mask.astype(np.uint8), (nw, nh), interpolation=cv2.INTER_NEAREST)
                > 0
            )
            norm_sub = np.where(mask_rs, norm_sub, 0).astype(np.uint8)
            bh, bw = nh, nw

        canvas = np.zeros((patch_size, patch_size), dtype=np.uint8)
        oy = (patch_size - bh) // 2
        ox = (patch_size - bw) // 2
        canvas[oy:oy + bh, ox:ox + bw] = norm_sub

        valid_cids.append(int(cid))
        patches.append(canvas)
        centroids.append((float(xs.mean()), float(ys.mean())))

    return (
        np.array(valid_cids, dtype=np.int32),
        np.stack(patches, axis=0)
        if patches
        else np.zeros((0, patch_size, patch_size), dtype=np.uint8),
        np.array(centroids, dtype=np.float32)
        if centroids
        else np.zeros((0, 2), dtype=np.float32),
    )


def build_display_arrays(
    actin_bg: np.ndarray,
    dapi_bg: Optional[np.ndarray],
    masks: np.ndarray,
    valid_cids: np.ndarray,
    centroids: np.ndarray,
    max_display_width: int = 1024,
) -> Dict[str, np.ndarray]:
    """Remap valid cell IDs to contiguous [1..N] and resize FOV arrays for UI."""
    h, w = masks.shape
    scale_disp = min(1.0, float(max_display_width) / float(w))
    dh, dw = int(round(h * scale_disp)), int(round(w * scale_disp))

    lut = np.zeros(int(masks.max()) + 1, dtype=np.uint16)
    for new_idx, old_cid in enumerate(valid_cids, start=1):
        lut[old_cid] = new_idx
    masks_disp = cv2.resize(
        lut[masks], (dw, dh), interpolation=cv2.INTER_NEAREST
    ).astype(np.uint16)

    disp_g = percentile_stretch_u8(actin_bg, 1.0, 99.6)
    disp_b = (
        percentile_stretch_u8(dapi_bg, 1.0, 99.6)
        if dapi_bg is not None
        else np.zeros_like(disp_g)
    )
    rgb_full = np.stack([np.zeros_like(disp_g), disp_g, disp_b], axis=-1)

    return {
        "rgb_disp": cv2.resize(rgb_full, (dw, dh), interpolation=cv2.INTER_AREA),
        "actin_disp": cv2.resize(disp_g, (dw, dh), interpolation=cv2.INTER_AREA),
        "dapi_disp": cv2.resize(disp_b, (dw, dh), interpolation=cv2.INTER_AREA),
        "masks_disp": masks_disp,
        "centroids_disp": (centroids * scale_disp).astype(np.float32),
    }
