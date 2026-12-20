"""Centralized path resolution, asset loading, and display configuration.

All file paths are resolved relative to the repository root (or overridden via
the ``VIRTUMAC_ASSETS_DIR`` environment variable). Legacy binary archive keys
are normalized at load time so existing ``.npz`` bundles work out of the box
with fully generalized phenotype labels.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np

# ==================== Repository Paths ====================
PROJECT_ROOT: Path = Path(__file__).resolve().parent.parent
DEFAULT_ASSETS_DIR: Path = Path(
    os.environ.get("VIRTUMAC_ASSETS_DIR", str(PROJECT_ROOT / "assets"))
).resolve()
DOCS_DIR: Path = PROJECT_ROOT / "docs"

# Canonical lowercase filenames first; legacy filenames kept as fallback aliases.
ASSET_CANDIDATES: Dict[str, Tuple[str, ...]] = {
    "config": ("live_config.json", "VirtuMac_Live_Config.json"),
    "model_bundle": ("model_bundle.npz", "VirtuMac_Live_Model_Bundle.npz"),
    "gallery_6h": ("gallery_6h.npz", "VirtuMac_Live_6h_Gallery.npz"),
    "demo_fovs": ("demo_fovs.npz", "VirtuMac_Live_Demo_FOVs.npz"),
}

# ==================== Generalized Phenotype Definitions ====================
STATE_KEYS: Tuple[str, ...] = ("M0", "M1", "M2", "BLK")
_LEGACY_BLOCKADE_KEY: str = "A2A"

STATE_SHORT_LABELS: Dict[str, str] = {
    "M0": "M0",
    "M1": "M1",
    "M2": "M2",
    "BLK": "Blockade",
}

GROUP_DISPLAY_LABELS: Dict[str, str] = {
    "M0": "M0 Unactivated Control",
    "M1": "M1 Pro-inflammatory Control",
    "M2": "M2 Anti-inflammatory Polarized",
    "BLK": "M2 + Virtual Pathway Blockade",
}

DEMO_CHOICES = [
    ("M2 Anti-inflammatory Polarized (抗炎纺锤体拉长组)", "M2"),
    ("M2 + Virtual Pathway Blockade (通路阻断回缩变圆组)", "BLK"),
    ("M1 Pro-inflammatory Control (促炎收缩变圆组)", "M1"),
    ("M0 Unactivated Control (静息基线对照组)", "M0"),
]

VIEW_MODE_CHOICES = [
    ("纯细胞骨架物理变形 (Live F-actin + DAPI Morphing)", "morph_only"),
    ("物理变形 + 虚拟功能染色叠加 (Morphing + ARG-1 / iNOS)", "morph_plus_if"),
]

GROUP_COLORS_HEX: Dict[str, str] = {
    "M0": "#7F8C8D",
    "M1": "#E74C3C",
    "M2": "#2ECC71",
    "BLK": "#8E44AD",
}

GROUP_COLORS_RGB: Dict[str, Tuple[int, int, int]] = {
    "M0": (140, 152, 154),
    "M1": (235, 76, 60),
    "M2": (46, 204, 113),
    "BLK": (165, 94, 234),
}


@dataclass(frozen=True)
class AssetBundle:
    """In-memory container for inference weights, gallery index, and anchors."""

    cfg: Dict[str, Any]
    bundle: Dict[str, np.ndarray]
    demo_fovs: Dict[str, np.ndarray]
    gal_patches: np.ndarray          # (N_gal, 128, 128) uint8
    gal_feats: np.ndarray            # (N_gal, 384) float32 L2-normalized
    gal_groups: np.ndarray           # (N_gal,) str in STATE_KEYS
    gal_probs: np.ndarray            # (N_gal,) float32
    gal_ecc: np.ndarray              # (N_gal,) float32
    gal_area: np.ndarray             # (N_gal,) float32
    umap_bg_xy: np.ndarray           # (N_bg, 2) float32
    umap_bg_groups: np.ndarray       # (N_bg,) str in STATE_KEYS
    umap_bg_pca: np.ndarray          # (N_bg, D_pca) float32
    umap_bg_pca_norm: np.ndarray     # (N_bg, D_pca) float32 L2-normalized
    umap_centroids: Dict[str, np.ndarray]
    delta_blockade_shift_6h: np.ndarray
    gt_anchors: Dict[str, Any]


_ASSET_CACHE: Optional[AssetBundle] = None


def find_asset(logical_name: str, assets_dir: Optional[Path] = None) -> Path:
    """Locate a required asset in ``assets/`` (or repository root fallback)."""
    if logical_name not in ASSET_CANDIDATES:
        raise KeyError(f"Unknown asset logical name: '{logical_name}'")

    search_root = Path(assets_dir).resolve() if assets_dir is not None else DEFAULT_ASSETS_DIR
    search_dirs = [search_root, PROJECT_ROOT]
    candidates = ASSET_CANDIDATES[logical_name]

    for directory in search_dirs:
        for filename in candidates:
            candidate_path = directory / filename
            if candidate_path.is_file():
                return candidate_path

    expected = candidates[0]
    raise FileNotFoundError(
        f"Required asset '{expected}' not found in '{search_root}'. "
        f"Run `python scripts/download_assets.py` or place the release bundle "
        f"files into '{search_root}'."
    )


def _normalize_group_array(raw_groups: np.ndarray) -> np.ndarray:
    """Map legacy blockade labels in prebuilt archives to generalized 'BLK'."""
    str_groups = raw_groups.astype(str)
    return np.where(str_groups == _LEGACY_BLOCKADE_KEY, "BLK", str_groups)


def _normalize_gt_anchors(raw_anchors: Dict[str, Any]) -> Dict[str, Any]:
    """Normalize 18h wet-lab statistical anchor keys for unified downstream use."""
    normalized: Dict[str, Any] = {}
    key_aliases = {
        _LEGACY_BLOCKADE_KEY: "BLK",
        "a2a_drop_pct": "blockade_drop_pct",
        "a2a_increase_pct": "blockade_increase_pct",
        "p_a2a_vs_m2": "p_blockade_vs_m2",
    }
    for marker, stats in raw_anchors.items():
        marker_dict: Dict[str, Any] = {}
        for key, value in stats.items():
            marker_dict[key_aliases.get(key, key)] = value
        normalized[marker] = marker_dict
    return normalized


def load_assets(assets_dir: Optional[Path] = None, force_reload: bool = False) -> AssetBundle:
    """Load and cache all JSON/NPZ runtime assets."""
    global _ASSET_CACHE
    if _ASSET_CACHE is not None and not force_reload and assets_dir is None:
        return _ASSET_CACHE

    cfg_path = find_asset("config", assets_dir)
    bundle_path = find_asset("model_bundle", assets_dir)
    gallery_path = find_asset("gallery_6h", assets_dir)
    demo_path = find_asset("demo_fovs", assets_dir)

    with open(cfg_path, "r", encoding="utf-8") as f:
        cfg = json.load(f)

    with np.load(bundle_path, allow_pickle=False) as b_npz:
        bundle = {k: b_npz[k] for k in b_npz.files}
    with np.load(gallery_path, allow_pickle=False) as g_npz:
        gallery = {k: g_npz[k] for k in g_npz.files}
    with np.load(demo_path, allow_pickle=False) as d_npz:
        demo_fovs = {k: d_npz[k] for k in d_npz.files}

    umap_bg_xy = bundle["umap_bg_xy"].astype(np.float32)
    umap_bg_groups = _normalize_group_array(bundle["umap_bg_groups"])
    umap_bg_pca = bundle["umap_bg_pca"].astype(np.float32)
    umap_bg_pca_norm = umap_bg_pca / (
        np.linalg.norm(umap_bg_pca, axis=1, keepdims=True) + 1e-8
    )

    umap_centroids = {
        state: umap_bg_xy[umap_bg_groups == state].mean(axis=0).astype(np.float32)
        for state in STATE_KEYS
    }

    if "delta_blockade_shift_6h" in bundle:
        delta_shift = bundle["delta_blockade_shift_6h"].astype(np.float32)
    else:
        delta_shift = bundle["delta_a2a_shift_6h"].astype(np.float32)

    loaded = AssetBundle(
        cfg=cfg,
        bundle=bundle,
        demo_fovs=demo_fovs,
        gal_patches=gallery["patches_fluonorm"],
        gal_feats=gallery["feats_l2_f16"].astype(np.float32),
        gal_groups=_normalize_group_array(gallery["groups"]),
        gal_probs=gallery["prob_m2_6h"].astype(np.float32),
        gal_ecc=gallery["eccentricity"].astype(np.float32),
        gal_area=gallery["area"].astype(np.float32),
        umap_bg_xy=umap_bg_xy,
        umap_bg_groups=umap_bg_groups,
        umap_bg_pca=umap_bg_pca,
        umap_bg_pca_norm=umap_bg_pca_norm,
        umap_centroids=umap_centroids,
        delta_blockade_shift_6h=delta_shift,
        gt_anchors=_normalize_gt_anchors(cfg["gt_18h_fov_anchors"]),
    )

    if assets_dir is None:
        _ASSET_CACHE = loaded
    return loaded


def get_demo_array(assets: AssetBundle, group_key: str, suffix: str) -> np.ndarray:
    """Fetch a precomputed demo FOV array with seamless legacy key fallback."""
    primary_key = f"{group_key}_{suffix}"
    if primary_key in assets.demo_fovs:
        return assets.demo_fovs[primary_key]
    if group_key == "BLK":
        legacy_key = f"{_LEGACY_BLOCKADE_KEY}_{suffix}"
        if legacy_key in assets.demo_fovs:
            return assets.demo_fovs[legacy_key]
    raise KeyError(f"Demo FOV array '{primary_key}' not found in demo archive.")
