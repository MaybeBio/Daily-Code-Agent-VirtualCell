"""Biomechanical single-cell elastic deformation engine and FOV state cache.

Per-cell local F-actin/DAPI buffers and principal-axis coordinates are computed
once per FOV, enabling sub-200 ms interactive morphing via ``cv2.remap`` on CPU.
"""

from __future__ import annotations

from typing import Any, Dict, List, Tuple

import cv2
import numpy as np
from skimage.measure import regionprops

from .config import AssetBundle, GROUP_DISPLAY_LABELS, get_demo_array

_DEMO_STATE_CACHE: Dict[str, Dict[str, Any]] = {}


def precompute_cell_morph_objects(
    actin_u8: np.ndarray,
    dapi_u8: np.ndarray,
    masks: np.ndarray,
    cell_probs: np.ndarray,
) -> Tuple[List[Dict[str, Any]], Dict[int, Dict[str, Any]], np.ndarray]:
    """Pre-extract local F-actin/DAPI canvases and principal-axis grids per cell."""
    n_cells = len(cell_probs)
    objs: List[Dict[str, Any]] = []
    idx_to_obj: Dict[int, Dict[str, Any]] = {}

    for prop in regionprops(masks):
        cid = int(prop.label)
        if cid < 1 or cid > n_cells:
            continue
        idx = cid - 1
        y0, x0, y1, x1 = prop.bbox
        bh, bw = y1 - y0, x1 - x0
        if bh < 3 or bw < 3:
            continue

        rad = int(max(bh, bw) * 0.95) + 12
        sz = rad * 2 + 1
        cy_loc = prop.centroid[0] - y0
        cx_loc = prop.centroid[1] - x0

        sub_m = masks[y0:y1, x0:x1] == cid
        sub_a = np.where(sub_m, actin_u8[y0:y1, x0:x1], 0).astype(np.float32)
        sub_d = np.where(sub_m, dapi_u8[y0:y1, x0:x1], 0).astype(np.float32)

        buf_a = np.zeros((sz, sz), dtype=np.float32)
        buf_d = np.zeros((sz, sz), dtype=np.float32)
        buf_m = np.zeros((sz, sz), dtype=np.float32)

        oy = int(round(rad - cy_loc))
        ox = int(round(rad - cx_loc))
        sy0, sx0 = max(0, -oy), max(0, -ox)
        dy0, dx0 = max(0, oy), max(0, ox)
        ch = min(bh - sy0, sz - dy0)
        cw = min(bw - sx0, sz - dx0)
        if ch <= 0 or cw <= 0:
            continue

        buf_a[dy0:dy0 + ch, dx0:dx0 + cw] = sub_a[sy0:sy0 + ch, sx0:sx0 + cw]
        buf_d[dy0:dy0 + ch, dx0:dx0 + cw] = sub_d[sy0:sy0 + ch, sx0:sx0 + cw]
        buf_m[dy0:dy0 + ch, dx0:dx0 + cw] = sub_m[sy0:sy0 + ch, sx0:sx0 + cw].astype(np.float32)

        ori = float(prop.orientation)
        ux = float(np.sin(ori))
        uy = float(-np.cos(ori))
        rng_c = np.random.default_rng(cid * 997 + 13)
        asym = float(rng_c.uniform(-0.22, 0.22))
        tip_bias = float(rng_c.uniform(0.88, 1.24))
        ecc = float(prop.eccentricity)
        if ecc < 0.28:
            ang = float(rng_c.uniform(0, np.pi))
            ux, uy = float(np.cos(ang)), float(np.sin(ang))

        yy, xx = np.mgrid[0:sz, 0:sz].astype(np.float32)
        dx = xx - rad
        dy = yy - rad
        u_coord = dx * ux + dy * uy
        v_coord = -dx * uy + dy * ux
        major_r = max(float(prop.axis_major_length) * 0.5, 4.0)
        minor_r = max(float(prop.axis_minor_length) * 0.5, 3.0)
        r_norm = np.sqrt(dx * dx + dy * dy) / major_r

        nuc_area = float((buf_d > 35.0).sum())
        nuc_r = max(2.5, float(np.sqrt(nuc_area / np.pi)))

        obj = {
            "idx": idx,
            "cid": cid,
            "cy": float(prop.centroid[0]),
            "cx": float(prop.centroid[1]),
            "rad": rad,
            "sz": sz,
            "buf_a": buf_a,
            "buf_d": buf_d,
            "buf_m": buf_m,
            "ux": ux,
            "uy": uy,
            "u_coord": u_coord,
            "v_coord": v_coord,
            "r_norm": r_norm,
            "ecc": ecc,
            "asym": asym,
            "tip_bias": tip_bias,
            "major_r": major_r,
            "minor_r": minor_r,
            "nuc_r": nuc_r,
            "area_disp": float(prop.area),
        }
        objs.append(obj)
        idx_to_obj[idx] = obj

    m2h_bin = (masks > 0).astype(np.uint8)
    ghost_contour_2h = (
        cv2.morphologyEx(m2h_bin, cv2.MORPH_GRADIENT, np.ones((3, 3), np.uint8)) > 0
    )
    return objs, idx_to_obj, ghost_contour_2h


def warp_single_cell(
    obj: Dict[str, Any],
    drive: float,
    prog: float,
    morph_gain: float = 1.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Apply biomechanically constrained elastic warp to one cell patch.

    * ``drive > 0`` (M2 elongation): spindle stretching and pseudopod extension.
    * ``drive < 0`` (M1 / Pathway Blockade): pseudopod retraction, rounding,
      nuclear-envelope preservation, and cortical F-actin ring brightening.
    """
    eff_prog = float(np.clip(prog * morph_gain, 0.0, 1.55))
    if eff_prog < 1e-4 or abs(drive) < 1e-4:
        return obj["buf_a"], obj["buf_d"], obj["buf_m"], obj["ecc"], 1.0

    u = obj["u_coord"]
    v = obj["v_coord"]
    r = obj["r_norm"]
    rad = obj["rad"]
    ux, uy = obj["ux"], obj["uy"]
    major_r = obj["major_r"]
    minor_r = obj["minor_r"]

    if drive >= 0:
        d_pos = drive * eff_prog
        su = 1.0 + 0.62 * d_pos * obj["tip_bias"]
        sv = 1.0 - 0.10 * d_pos + 0.14 * d_pos * np.exp(-((u / (major_r * 1.15)) ** 2))
        u_norm = u / max(major_r * su, 4.0)
        tip_ext = 1.0 + 0.22 * d_pos * np.clip(u_norm * u_norm, 0.0, 1.45)
        u_src = u / (su * tip_ext)
        v_bend = obj["asym"] * d_pos * minor_r * 0.30 * (u_norm ** 2)
        taper = 1.0 + 0.16 * d_pos * np.clip(u_norm * u_norm, 0.0, 1.4)
        v_src = (v - v_bend) * taper / np.maximum(sv, 0.70)

        nu_src = u / (1.0 + 0.12 * min(d_pos, 1.2))
        nv_src = v / (1.0 - 0.04 * min(d_pos, 1.2))

        est_ecc = float(
            np.clip(obj["ecc"] + (0.92 - obj["ecc"]) * 0.55 * min(d_pos, 1.3), 0.10, 0.95)
        )
        est_area_ratio = float(np.clip(su * (1.0 - 0.04 * d_pos), 0.85, 2.30))
    else:
        d_neg = min((-drive) * eff_prog, 1.35)
        aspect = major_r / max(minor_r, 2.5)
        target_r = max(obj["nuc_r"] * 1.28, minor_r * 0.94)
        su_target = float(np.clip(target_r / major_r, 0.60, 0.95))
        sv_target = float(np.clip(target_r / minor_r, 0.88, 1.24))
        su = 1.0 + (su_target - 1.0) * min(d_neg, 1.0)
        sv = 1.0 + (sv_target - 1.0) * min(d_neg, 1.0)

        outer_w = np.clip((r - 0.52) / 0.85, 0.0, 1.0)
        retract = 1.0 + 0.30 * d_neg * (outer_w ** 2)
        u_src = (u / su) * retract
        v_src = (v / sv) * (1.0 + 0.10 * d_neg * (outer_w ** 2))

        nu_src = u / max(0.84, 1.0 - 0.16 * min(d_neg, 1.0) * min(max(0.0, aspect - 1.0), 0.8))
        nv_src = v / min(1.06, 1.0 + 0.05 * min(d_neg, 1.0))

        est_ecc = float(np.clip(obj["ecc"] * (1.0 - 0.50 * min(d_neg, 1.15)), 0.14, 0.90))
        est_area_ratio = float(np.clip(su * sv * (1.0 - 0.12 * min(d_neg, 1.0)), 0.45, 1.10))

    map_x = (u_src * ux - v_src * uy + rad).astype(np.float32)
    map_y = (u_src * uy + v_src * ux + rad).astype(np.float32)
    warped_a = cv2.remap(
        obj["buf_a"],
        map_x,
        map_y,
        interpolation=cv2.INTER_LINEAR,
        borderMode=cv2.BORDER_CONSTANT,
        borderValue=0,
    )
    warped_m = cv2.remap(
        obj["buf_m"],
        map_x,
        map_y,
        interpolation=cv2.INTER_LINEAR,
        borderMode=cv2.BORDER_CONSTANT,
        borderValue=0,
    )

    nmap_x = (nu_src * ux - nv_src * uy + rad).astype(np.float32)
    nmap_y = (nu_src * uy + nv_src * ux + rad).astype(np.float32)
    warped_d = cv2.remap(
        obj["buf_d"],
        nmap_x,
        nmap_y,
        interpolation=cv2.INTER_LINEAR,
        borderMode=cv2.BORDER_CONSTANT,
        borderValue=0,
    )

    if drive < 0:
        d_neg = min((-drive) * eff_prog, 1.2)
        nuc_mask = (warped_d > 25.0).astype(np.float32)
        warped_m = np.maximum(
            warped_m,
            cv2.dilate(nuc_mask, np.ones((3, 3), np.float32)) * 0.85,
        )
        edge = np.clip(warped_m - cv2.erode(warped_m, np.ones((3, 3), np.float32)), 0.0, 1.0)
        warped_a = np.clip(warped_a * (1.0 + 0.15 * d_neg) + edge * 58.0 * d_neg, 0, 255)
    else:
        warped_a = np.clip(warped_a * (1.0 + 0.12 * min(drive * eff_prog, 1.2)), 0, 255)

    return warped_a, warped_d, warped_m, est_ecc, est_area_ratio


def attach_morph_objects(state: Dict[str, Any]) -> Dict[str, Any]:
    """Attach precomputed per-cell deformation objects to a custom FOV state."""
    objs, idx_to_obj, ghost_2h = precompute_cell_morph_objects(
        state["actin_disp"],
        state["dapi_disp"],
        state["masks_disp"],
        state["cell_probs"],
    )
    state["morph_objs"] = objs
    state["idx_to_obj"] = idx_to_obj
    state["ghost_2h"] = ghost_2h
    state["base_med_ecc"] = float(np.median([o["ecc"] for o in objs])) if objs else 0.60
    return state


def load_demo_state(group_key: str, assets: AssetBundle) -> Dict[str, Any]:
    """Load and cache one of the 4 desensitized 2h test FOV states."""
    if group_key in _DEMO_STATE_CACHE:
        return _DEMO_STATE_CACHE[group_key]

    actin_disp = get_demo_array(assets, group_key, "actin_disp")
    dapi_disp = get_demo_array(assets, group_key, "dapi_disp")
    masks_disp = get_demo_array(assets, group_key, "masks_disp")
    cell_probs = get_demo_array(assets, group_key, "cell_probs")

    objs, idx_to_obj, ghost_2h = precompute_cell_morph_objects(
        actin_disp, dapi_disp, masks_disp, cell_probs
    )

    state = {
        "source_type": "demo",
        "label": assets.cfg.get("group_labels_desensitized", {}).get(
            group_key, GROUP_DISPLAY_LABELS.get(group_key, group_key)
        ),
        "group_key": group_key,
        "rgb_disp": get_demo_array(assets, group_key, "rgb_disp"),
        "actin_disp": actin_disp,
        "dapi_disp": dapi_disp,
        "masks_disp": masks_disp,
        "centroids_disp": get_demo_array(assets, group_key, "centroids_disp"),
        "cell_probs": cell_probs,
        "cell_rel_attn": get_demo_array(assets, group_key, "cell_rel_attn"),
        "umap_xy": get_demo_array(assets, group_key, "umap_xy"),
        "fov_prob_lin": float(get_demo_array(assets, group_key, "fov_prob_lin")[0]),
        "fov_prob_mil": float(get_demo_array(assets, group_key, "fov_prob_mil")[0]),
        "top4_idx": get_demo_array(assets, group_key, "top4_idx"),
        "top4_patches": get_demo_array(assets, group_key, "top4_patches"),
        "top4_Z_white": get_demo_array(assets, group_key, "top4_Z_white"),
        "top4_attn": get_demo_array(assets, group_key, "top4_attn"),
        "top4_probs": get_demo_array(assets, group_key, "top4_probs"),
        "morph_objs": objs,
        "idx_to_obj": idx_to_obj,
        "ghost_2h": ghost_2h,
        "base_med_ecc": float(np.median([o["ecc"] for o in objs])) if objs else 0.60,
        "notice": "",
    }
    _DEMO_STATE_CACHE[group_key] = state
    return state
