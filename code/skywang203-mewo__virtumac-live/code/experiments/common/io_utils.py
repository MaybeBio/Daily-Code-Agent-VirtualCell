"""Shared I/O, image and group-label helpers for the upstream experiments.

Every script under ``experiments/`` is a Colab-free, CLI-driven port of the
original upstream research notebooks. Group labels are generalized to four
canonical states: ``M0``, ``M1``, ``M2`` and ``BLK``.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import cv2
import numpy as np
import pandas as pd

CANONICAL_GROUPS: Tuple[str, ...] = ("M0", "M1", "M2", "BLK")

GROUP_DISPLAY_LABELS: Dict[str, str] = {
    "M0": "M0 (Unactivated Control)",
    "M1": "M1 (Pro-inflammatory Control)",
    "M2": "M2 (Anti-inflammatory Polarized)",
    "BLK": "BLK (M2 + Virtual Pathway Blockade)",
}

GROUP_COLORS: Dict[str, str] = {
    "M0": "#7F8C8D",
    "M1": "#D62728",
    "M2": "#1F77B4",
    "BLK": "#9467BD",
}

VALID_EXTS = {".tif", ".tiff", ".png", ".jpg", ".jpeg"}


# --------------------------------------------------------------------------- #
# Paths and file discovery
# --------------------------------------------------------------------------- #
def natural_key(value: Any) -> List[Any]:
    """Sort key that orders embedded integers numerically."""
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(value))]


def ensure_dir(path: Path) -> Path:
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    return path


def list_images(directory: Path) -> List[Path]:
    """Return image files in ``directory`` sorted in natural order."""
    directory = Path(directory)
    if not directory.is_dir():
        return []
    files = [p for p in directory.iterdir() if p.is_file() and p.suffix.lower() in VALID_EXTS]
    files.sort(key=lambda p: natural_key(p.name))
    return files


def pair_directories(dir_a: Path, dir_b: Path) -> List[Tuple[Path, Path]]:
    """Pair two image directories by natural filename order."""
    files_a = list_images(dir_a)
    files_b = list_images(dir_b)
    return list(zip(files_a, files_b))


# --------------------------------------------------------------------------- #
# Group label handling
# --------------------------------------------------------------------------- #
def load_group_map(path: Optional[Path]) -> Dict[str, str]:
    """Load an optional external mapping ``{raw_label: canonical_label}``.

    The JSON file may be either a flat mapping or ``{"group_map": {...}}``.
    Keys are matched case-insensitively; values must be canonical groups.
    """
    if path is None:
        return {}
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    if isinstance(raw, dict) and "group_map" in raw and isinstance(raw["group_map"], dict):
        raw = raw["group_map"]
    if not isinstance(raw, dict):
        raise ValueError(f"Group map must be a JSON object: {path}")
    mapping: Dict[str, str] = {}
    for key, value in raw.items():
        target = str(value).strip().upper()
        if target not in CANONICAL_GROUPS:
            raise ValueError(
                f"Group map value '{value}' for key '{key}' is not one of {CANONICAL_GROUPS}."
            )
        mapping[str(key).strip().upper()] = target
    return mapping


def canonical_group(value: Any, group_map: Optional[Dict[str, str]] = None) -> str:
    """Map an arbitrary group label to one of ``M0 / M1 / M2 / BLK``.

    External tables that still carry legacy labels must be translated through
    ``--group-map-json``; unmapped labels raise a ``ValueError``.
    """
    key = str(value).strip().upper()
    if group_map and key in group_map:
        return group_map[key]
    if key in CANONICAL_GROUPS:
        return key
    raise ValueError(
        f"Unknown group label '{value}'. Use canonical labels {CANONICAL_GROUPS} "
        "or provide an external mapping via --group-map-json."
    )


def canonicalize_series(series: pd.Series, group_map: Optional[Dict[str, str]] = None) -> pd.Series:
    """Vectorized version of :func:`canonical_group` for a pandas Series."""
    return series.map(lambda v: canonical_group(v, group_map))


# --------------------------------------------------------------------------- #
# Image I/O and intensity scaling
# --------------------------------------------------------------------------- #
def read_image(path: Path) -> np.ndarray:
    """Read a TIFF/PNG/JPEG microscopy image as a numpy array."""
    path = Path(path)
    try:
        import tifffile

        return tifffile.imread(str(path))
    except Exception:
        bgr = cv2.imread(str(path), cv2.IMREAD_UNCHANGED)
        if bgr is not None:
            return bgr[:, :, ::-1] if bgr.ndim == 3 else bgr
        from PIL import Image

        return np.array(Image.open(str(path)))


def to_float_255(arr: np.ndarray) -> Tuple[np.ndarray, str]:
    """Linearly map uint8 (0-255) and uint16 (0-65535) data onto a 0-255 float scale."""
    bit_depth = "16bit" if (arr.dtype == np.uint16 or float(arr.max()) > 255.0) else "8bit"
    arr_f = arr.astype(np.float32)
    if bit_depth == "16bit":
        arr_f = arr_f / 257.0
    return arr_f, bit_depth


def rolling_ball_bg_subtract(
    img_f: np.ndarray,
    radius_px: int = 120,
    scale: int = 4,
) -> Tuple[np.ndarray, float]:
    """Approximate rolling-ball background subtraction with a downsampled opening."""
    h, w = img_f.shape
    small = cv2.resize(
        img_f, (max(1, w // scale), max(1, h // scale)), interpolation=cv2.INTER_AREA
    )
    k = max(3, int(round(radius_px / scale)) * 2 + 1)
    kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (k, k))
    bg_small = cv2.morphologyEx(small, cv2.MORPH_OPEN, kernel)
    bg_small = cv2.GaussianBlur(bg_small, (0, 0), sigmaX=max(1.0, k / 4.0))
    bg = cv2.resize(bg_small, (w, h), interpolation=cv2.INTER_LINEAR)
    return np.clip(img_f - bg, 0, None), float(np.median(bg))


def stretch_u8(img_f: np.ndarray, p_low: float = 1.0, p_high: float = 99.5) -> np.ndarray:
    """Percentile contrast stretch to uint8."""
    lo, hi = np.percentile(img_f, (p_low, p_high))
    if hi <= lo:
        return np.zeros_like(img_f, dtype=np.uint8)
    return (np.clip((img_f - lo) / (hi - lo), 0, 1) * 255).astype(np.uint8)


def center_pad_patch(
    fluo_u8: np.ndarray,
    mask_u8: np.ndarray,
    patch_size: int = 128,
    max_span: int = 120,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Center a single-cell crop on a square canvas, downscaling spans above ``max_span``."""
    h, w = fluo_u8.shape
    scale = 1.0
    if max(h, w) > max_span:
        scale = max_span / float(max(h, w))
        new_w = max(1, int(round(w * scale)))
        new_h = max(1, int(round(h * scale)))
        fluo_u8 = cv2.resize(fluo_u8, (new_w, new_h), interpolation=cv2.INTER_AREA)
        mask_u8 = cv2.resize(mask_u8, (new_w, new_h), interpolation=cv2.INTER_NEAREST)
        h, w = new_h, new_w
    canvas_f = np.zeros((patch_size, patch_size), dtype=np.uint8)
    canvas_m = np.zeros((patch_size, patch_size), dtype=np.uint8)
    y0, x0 = (patch_size - h) // 2, (patch_size - w) // 2
    canvas_f[y0:y0 + h, x0:x0 + w] = fluo_u8
    canvas_m[y0:y0 + h, x0:x0 + w] = mask_u8
    return canvas_f, canvas_m, scale


# --------------------------------------------------------------------------- #
# Serialization helpers
# --------------------------------------------------------------------------- #
def write_excel(path: Path, sheets: Dict[str, pd.DataFrame]) -> Path:
    """Write several DataFrames into one workbook (sheet order preserved)."""
    path = Path(path)
    ensure_dir(path.parent)
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        for name, frame in sheets.items():
            frame.to_excel(writer, sheet_name=name, index=False)
    return path


def save_json(path: Path, obj: Any) -> Path:
    path = Path(path)
    ensure_dir(path.parent)
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding="utf-8")
    return path


def load_json(path: Path) -> Any:
    return json.loads(Path(path).read_text(encoding="utf-8"))
