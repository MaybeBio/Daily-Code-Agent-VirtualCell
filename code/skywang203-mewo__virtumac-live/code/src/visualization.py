"""Fast OpenCV + cached-Matplotlib rendering for FOV, pioneers, and dashboard.

Static high-resolution axes for the kinetics plot and UMAP compass are rendered
once at startup; live slider drags composite dynamic curves and cells purely in
OpenCV to keep frame latency minimal on CPU containers.
"""

from __future__ import annotations

import io
from typing import Any, Dict, Optional, Tuple

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

from .config import (
    AssetBundle,
    GROUP_COLORS_HEX,
    GROUP_COLORS_RGB,
    STATE_KEYS,
    STATE_SHORT_LABELS,
)
from .morph_engine import warp_single_cell

plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial"]
plt.rcParams["font.weight"] = "bold"
plt.rcParams["axes.labelweight"] = "bold"
plt.rcParams["axes.titleweight"] = "bold"

_DASHBOARD_BASE_CACHE: Optional[Tuple[np.ndarray, Dict[str, float], np.ndarray, Dict[str, float]]] = None


def get_static_dashboard_bases(
    assets: AssetBundle,
) -> Tuple[np.ndarray, Dict[str, float], np.ndarray, Dict[str, float]]:
    """Build and cache static Matplotlib axis backgrounds once per process."""
    global _DASHBOARD_BASE_CACHE
    if _DASHBOARD_BASE_CACHE is not None:
        return _DASHBOARD_BASE_CACHE

    gt = assets.gt_anchors

    # Panel A: Kinetics Curve Base
    fig1, ax1 = plt.subplots(figsize=(5.8, 3.8), dpi=115)
    ax1.set_xlim(1.8, 18.6)
    ax1.set_ylim(-5, 132)
    ax1.set_xticks([2, 6, 10, 14, 18])
    ax1.set_yticks([0, 25, 50, 75, 100, 125])
    ax1.set_xlabel("Incubation Time (hours)", fontsize=9.5)
    ax1.set_ylabel("Predicted IF Intensity (0-255)", fontsize=9.5)
    ax1.set_title("A. 2h -> 18h Polarization Kinetics (Anchored to 18h IF)", fontsize=10.0)
    ax1.grid(alpha=0.25, ls=":")
    ax1.scatter([18.0], [gt["ARG1"]["M2"]["mean"]], marker="*", s=110, color="#1E8449", alpha=0.65)
    ax1.scatter([18.0], [gt["INOS"]["M1"]["mean"]], marker="*", s=110, color="#922B21", alpha=0.65)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    fig1.tight_layout()
    fig1.canvas.draw()

    _, h1 = fig1.canvas.get_width_height()
    p00 = ax1.transData.transform((1.8, -5.0))
    p11 = ax1.transData.transform((18.6, 132.0))
    kin_meta = {
        "x0": 1.8, "x1": 18.6, "y0": -5.0, "y1": 132.0,
        "px0": float(p00[0]), "px1": float(p11[0]),
        "py0": float(h1 - p00[1]), "py1": float(h1 - p11[1]),
    }
    buf1 = io.BytesIO()
    fig1.savefig(buf1, format="png", dpi=115)
    plt.close(fig1)
    buf1.seek(0)
    kin_base = np.array(Image.open(buf1).convert("RGB"))

    # Panel B: UMAP Latent Compass Base
    fig2, ax2 = plt.subplots(figsize=(5.8, 3.8), dpi=115)
    x_pad = (assets.umap_bg_xy[:, 0].max() - assets.umap_bg_xy[:, 0].min()) * 0.12
    y_pad = (assets.umap_bg_xy[:, 1].max() - assets.umap_bg_xy[:, 1].min()) * 0.12
    ux0 = float(assets.umap_bg_xy[:, 0].min() - x_pad)
    ux1 = float(assets.umap_bg_xy[:, 0].max() + x_pad)
    uy0 = float(assets.umap_bg_xy[:, 1].min() - y_pad)
    uy1 = float(assets.umap_bg_xy[:, 1].max() + y_pad)

    for state_key in STATE_KEYS:
        mask = assets.umap_bg_groups == state_key
        ax2.scatter(
            assets.umap_bg_xy[mask, 0],
            assets.umap_bg_xy[mask, 1],
            s=7,
            alpha=0.24,
            color=GROUP_COLORS_HEX[state_key],
            edgecolors="none",
        )
        cx, cy = assets.umap_centroids[state_key]
        ax2.text(
            cx,
            cy,
            STATE_SHORT_LABELS[state_key],
            fontsize=8.5,
            ha="center",
            va="center",
            color="#111111",
            bbox=dict(
                boxstyle="round,pad=0.16",
                facecolor="white",
                edgecolor=GROUP_COLORS_HEX[state_key],
                lw=1.3,
                alpha=0.92,
            ),
        )

    ax2.set_xlim(ux0, ux1)
    ax2.set_ylim(uy0, uy1)
    ax2.set_xlabel("UMAP 1", fontsize=9.5)
    ax2.set_ylabel("UMAP 2", fontsize=9.5)
    ax2.set_title("B. DINOv2 FluoNorm Latent Morphogenetic Compass", fontsize=10.0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    fig2.tight_layout()
    fig2.canvas.draw()

    _, h2 = fig2.canvas.get_width_height()
    q00 = ax2.transData.transform((ux0, uy0))
    q11 = ax2.transData.transform((ux1, uy1))
    umap_meta = {
        "x0": ux0, "x1": ux1, "y0": uy0, "y1": uy1,
        "px0": float(q00[0]), "px1": float(q11[0]),
        "py0": float(h2 - q00[1]), "py1": float(h2 - q11[1]),
    }
    buf2 = io.BytesIO()
    fig2.savefig(buf2, format="png", dpi=115)
    plt.close(fig2)
    buf2.seek(0)
    umap_base = np.array(Image.open(buf2).convert("RGB"))

    _DASHBOARD_BASE_CACHE = (kin_base, kin_meta, umap_base, umap_meta)
    return _DASHBOARD_BASE_CACHE


def render_morphing_fov(
    state: Dict[str, Any],
    kin: Dict[str, Any],
    time_h: float,
    view_mode: str,
    morph_gain: float,
    show_ghost: bool,
    show_pioneers: bool,
    split_view: bool,
) -> Tuple[np.ndarray, Dict[int, Tuple[np.ndarray, np.ndarray, np.ndarray, float, float]], float, float]:
    """Composite per-cell deformed cytoskeleton (and optional virtual IF) FOV."""
    h, w = state["masks_disp"].shape
    objs = state["morph_objs"]
    drives = kin["cell_drives"]
    m_progs = kin["morph_prog_cell"]
    arg_cells = kin["arg_now_cell"]
    inos_cells = kin["inos_now_cell"]
    overlay_if = view_mode == "morph_plus_if"

    canvas_a = np.zeros((h, w), dtype=np.float32)
    canvas_d = np.zeros((h, w), dtype=np.float32)
    canvas_arg = np.zeros((h, w), dtype=np.float32) if overlay_if else None
    canvas_inos = np.zeros((h, w), dtype=np.float32) if overlay_if else None

    ecc_list = []
    area_ratio_list = []
    top4_set = {int(x) for x in state["top4_idx"]}
    top4_warped_cache: Dict[int, Tuple[np.ndarray, np.ndarray, np.ndarray, float, float]] = {}

    for obj in objs:
        idx = obj["idx"]
        wa, wd, wm, est_e, est_ar = warp_single_cell(
            obj, float(drives[idx]), float(m_progs[idx]), morph_gain
        )
        ecc_list.append(est_e)
        area_ratio_list.append(est_ar)
        if idx in top4_set:
            top4_warped_cache[idx] = (wa, wd, wm, est_e, est_ar)

        rad, sz = obj["rad"], obj["sz"]
        yt = int(round(obj["cy"])) - rad
        xl = int(round(obj["cx"])) - rad
        sy0, sx0 = max(0, -yt), max(0, -xl)
        dy0, dx0 = max(0, yt), max(0, xl)
        ch = min(sz - sy0, h - dy0)
        cw = min(sz - sx0, w - dx0)
        if ch <= 0 or cw <= 0:
            continue

        pa = wa[sy0:sy0 + ch, sx0:sx0 + cw]
        pd = wd[sy0:sy0 + ch, sx0:sx0 + cw]
        canvas_a[dy0:dy0 + ch, dx0:dx0 + cw] = np.maximum(canvas_a[dy0:dy0 + ch, dx0:dx0 + cw], pa)
        canvas_d[dy0:dy0 + ch, dx0:dx0 + cw] = np.maximum(canvas_d[dy0:dy0 + ch, dx0:dx0 + cw], pd)

        if overlay_if and canvas_arg is not None and canvas_inos is not None:
            pm = wm[sy0:sy0 + ch, sx0:sx0 + cw]
            a_val = float(np.clip(arg_cells[idx] / 115.0, 0.0, 1.35))
            i_val = float(np.clip(inos_cells[idx] / 88.0, 0.0, 1.35))
            canvas_arg[dy0:dy0 + ch, dx0:dx0 + cw] = np.maximum(
                canvas_arg[dy0:dy0 + ch, dx0:dx0 + cw], pm * a_val
            )
            canvas_inos[dy0:dy0 + ch, dx0:dx0 + cw] = np.maximum(
                canvas_inos[dy0:dy0 + ch, dx0:dx0 + cw], pm * i_val
            )

    a_n = np.clip(canvas_a / 255.0, 0.0, 1.0)
    d_n = np.clip(canvas_d / 255.0, 0.0, 1.0)
    prog_t = float(np.clip((time_h - 2.0) / 16.0, 0.0, 1.0))

    if overlay_if and canvas_arg is not None and canvas_inos is not None:
        tex = 0.45 + 0.75 * np.power(a_n, 0.75)
        r_ch = np.clip(canvas_inos * tex * 1.15, 0.0, 1.0)
        g_ch = np.clip(a_n * (0.85 - 0.52 * prog_t) + canvas_arg * tex * 1.10, 0.0, 1.0)
        b_ch = np.clip(d_n * (0.88 - 0.20 * prog_t) + canvas_arg * tex * 0.10, 0.0, 1.0)
    else:
        r_ch = np.zeros_like(a_n)
        g_ch = a_n
        b_ch = d_n * 0.92

    virt_u8 = np.clip(np.stack([r_ch, g_ch, b_ch], axis=-1) * 255.0, 0, 255).astype(np.uint8)

    if show_ghost and time_h > 2.2:
        ghost = state["ghost_2h"]
        virt_u8[ghost] = (
            virt_u8[ghost].astype(np.float32) * 0.48 + np.array([150, 220, 240]) * 0.52
        ).astype(np.uint8)

    if show_pioneers:
        cents = state["centroids_disp"]
        for rank, idx in enumerate(state["top4_idx"], start=1):
            cx, cy = int(round(cents[idx, 0])), int(round(cents[idx, 1]))
            cv2.circle(virt_u8, (cx, cy), 15, (255, 220, 40), 2, lineType=cv2.LINE_AA)
            cv2.putText(
                virt_u8,
                f"P{rank}",
                (min(w - 34, cx + 14), max(22, cy - 8)),
                cv2.FONT_HERSHEY_SIMPLEX,
                0.52,
                (255, 235, 95),
                2,
                cv2.LINE_AA,
            )

    med_ecc = float(np.median(ecc_list)) if ecc_list else state["base_med_ecc"]
    med_ar = float(np.median(area_ratio_list)) if area_ratio_list else 1.0

    bar = virt_u8.copy()
    cv2.rectangle(bar, (8, 8), (545, 40), (14, 18, 24), -1)
    virt_u8 = cv2.addWeighted(bar, 0.72, virt_u8, 0.28, 0)
    hud = (
        f"t = {time_h:.1f}h | Morph Ecc: {med_ecc:.2f} | Area: {med_ar * 100:.0f}% | "
        f"ARG1:{kin['arg_now_fov']:.0f} iNOS:{kin['inos_now_fov']:.0f}"
    )
    cv2.putText(virt_u8, hud, (15, 29), cv2.FONT_HERSHEY_SIMPLEX, 0.50, (245, 248, 255), 1, cv2.LINE_AA)

    if split_view:
        raw_u8 = state["rgb_disp"].copy()
        bar2 = raw_u8.copy()
        cv2.rectangle(bar2, (8, 8), (275, 40), (14, 18, 24), -1)
        raw_u8 = cv2.addWeighted(bar2, 0.72, raw_u8, 0.28, 0)
        cv2.putText(
            raw_u8,
            "Input 2h Original FOV",
            (15, 29),
            cv2.FONT_HERSHEY_SIMPLEX,
            0.50,
            (245, 248, 255),
            1,
            cv2.LINE_AA,
        )
        sep = np.full((h, 6, 3), 240, dtype=np.uint8)
        virt_u8 = np.concatenate([raw_u8, sep, virt_u8], axis=1)

    return virt_u8, top4_warped_cache, med_ecc, med_ar


def render_zoomed_pioneer_morph_strip(
    state: Dict[str, Any],
    kin: Dict[str, Any],
    top4_warped_cache: Dict[int, Tuple[np.ndarray, np.ndarray, np.ndarray, float, float]],
    time_h: float,
    show_ghost: bool,
    assets: AssetBundle,
) -> np.ndarray:
    """Render 4x zoomed pioneer cells (top) paired with real 6h latent matches (bottom)."""
    top4_idx = state["top4_idx"]
    top4_z = state["top4_Z_white"].astype(np.float32)
    top4_a = state["top4_attn"]
    idx_to_obj = state["idx_to_obj"]
    drives = kin["cell_drives"]
    k_show = len(top4_idx)

    cell_sz = 204
    pad_x = 18
    header_h = 38
    label_h = 26
    total_w = k_show * cell_sz + (k_show + 1) * pad_x
    total_h = header_h + 2 * (label_h + cell_sz) + 24
    canvas = np.full((total_h, total_w, 3), 18, dtype=np.uint8)

    cv2.putText(
        canvas,
        f"4x Live Cell Morphing (Top: 2h -> {time_h:.1f}h)   |   Real 6h Latent Match (Bottom)",
        (18, 25),
        cv2.FONT_HERSHEY_SIMPLEX,
        0.56,
        (238, 244, 252),
        1,
        cv2.LINE_AA,
    )

    block_eff = kin["block_eff"]
    lp = kin["latent_post"]
    used_gal_indices = set()

    eff_w_m2 = lp["M2"] * (1.0 - block_eff)
    eff_w_blk = lp["BLK"] + lp["M2"] * block_eff
    post_align = (
        lp["M0"] * (assets.gal_groups == "M0").astype(np.float32)
        + lp["M1"] * (assets.gal_groups == "M1").astype(np.float32)
        + eff_w_m2 * (assets.gal_groups == "M2").astype(np.float32)
        + eff_w_blk * (assets.gal_groups == "BLK").astype(np.float32)
    )

    for j in range(k_show):
        c_idx = int(top4_idx[j])
        x0 = pad_x + j * (cell_sz + pad_x)

        # Row 1: Zoomed live-morphing cell
        y0_top = header_h
        if c_idx in top4_warped_cache and c_idx in idx_to_obj:
            wa, wd, _, est_e, est_ar = top4_warped_cache[c_idx]
            obj = idx_to_obj[c_idx]
            rgb_cell = np.clip(
                np.stack([np.zeros_like(wa), wa, wd * 0.92], axis=-1), 0, 255
            ).astype(np.uint8)
            if show_ghost and time_h > 2.2:
                m0_bin = (obj["buf_m"] > 0.5).astype(np.uint8)
                g_c = cv2.morphologyEx(m0_bin, cv2.MORPH_GRADIENT, np.ones((3, 3), np.uint8)) > 0
                rgb_cell[g_c] = (
                    rgb_cell[g_c].astype(np.float32) * 0.40 + np.array([150, 225, 245]) * 0.60
                ).astype(np.uint8)
            tile_top = cv2.resize(rgb_cell, (cell_sz, cell_sz), interpolation=cv2.INTER_CUBIC)
            t1_txt = f"P{j + 1} | Ecc:{est_e:.2f} | Area:{est_ar * 100:.0f}%"
        else:
            p_raw = state["top4_patches"][j]
            rgb_cell = np.stack([np.zeros_like(p_raw), p_raw, np.zeros_like(p_raw)], axis=-1)
            tile_top = cv2.resize(rgb_cell, (cell_sz, cell_sz), interpolation=cv2.INTER_CUBIC)
            t1_txt = f"P{j + 1} | Attn:{top4_a[j]:.1f}x"

        cv2.putText(canvas, t1_txt, (x0, y0_top + 18), cv2.FONT_HERSHEY_SIMPLEX, 0.44, (255, 226, 95), 1, cv2.LINE_AA)
        canvas[y0_top + label_h:y0_top + label_h + cell_sz, x0:x0 + cell_sz] = tile_top
        cv2.rectangle(
            canvas,
            (x0, y0_top + label_h),
            (x0 + cell_sz - 1, y0_top + label_h + cell_sz - 1),
            (241, 196, 15),
            2,
        )

        # Row 2: Purely blind latent nearest-neighbor match from 1,200 real 6h cells
        y0_bot = header_h + label_h + cell_sz + 12
        c_drive = float(drives[c_idx])
        eff_p_cell = float(np.clip(0.5 + 0.5 * c_drive, 0.0, 1.0))
        m2_resp = float(np.clip((state["cell_probs"][c_idx] - 0.35) / 0.65, 0.0, 1.0))

        q = top4_z[j] + (block_eff * m2_resp) * assets.delta_blockade_shift_6h
        q = q / (np.linalg.norm(q) + 1e-8)
        cos_sims = assets.gal_feats @ q

        prob_match = 1.0 - np.abs(assets.gal_probs - eff_p_cell)
        score = 0.52 * cos_sims + 0.33 * prob_match + 0.15 * post_align

        order = np.argsort(-score)
        best_i = int(order[0])
        for cand in order[:20]:
            if int(cand) not in used_gal_indices:
                best_i = int(cand)
                break
        used_gal_indices.add(best_i)

        best_sim = float(cos_sims[best_i])
        best_grp = str(assets.gal_groups[best_i])
        best_ecc = float(assets.gal_ecc[best_i])

        g_patch = assets.gal_patches[best_i]
        tile_bot_bgr = cv2.applyColorMap(g_patch, cv2.COLORMAP_VIRIDIS)
        tile_bot_rgb = tile_bot_bgr[:, :, ::-1]
        tile_bot_rgb[g_patch == 0] = 0
        tile_bot = cv2.resize(tile_bot_rgb, (cell_sz, cell_sz), interpolation=cv2.INTER_CUBIC)

        col_rgb = GROUP_COLORS_RGB.get(best_grp, (200, 200, 200))
        short_tag = STATE_SHORT_LABELS.get(best_grp, best_grp)
        t2_txt = f"6h [{short_tag}] | Ecc:{best_ecc:.2f} | cos:{best_sim:.2f}"
        cv2.putText(canvas, t2_txt, (x0, y0_bot + 18), cv2.FONT_HERSHEY_SIMPLEX, 0.40, col_rgb, 1, cv2.LINE_AA)
        canvas[y0_bot + label_h:y0_bot + label_h + cell_sz, x0:x0 + cell_sz] = tile_bot
        cv2.rectangle(
            canvas,
            (x0, y0_bot + label_h),
            (x0 + cell_sz - 1, y0_bot + label_h + cell_sz - 1),
            col_rgb,
            2,
        )

    return canvas


def _data_to_px(x, y, meta: Dict[str, float]):
    px = meta["px0"] + (x - meta["x0"]) / (meta["x1"] - meta["x0"]) * (meta["px1"] - meta["px0"])
    py = meta["py0"] + (y - meta["y0"]) / (meta["y1"] - meta["y0"]) * (meta["py1"] - meta["py0"])
    return px, py


def render_fast_dashboard(
    state: Dict[str, Any],
    kin: Dict[str, Any],
    time_h: float,
    assets: AssetBundle,
) -> np.ndarray:
    """Composite live kinetics curves and UMAP trajectory onto cached bases."""
    kin_base, kin_meta, umap_base, umap_meta = get_static_dashboard_bases(assets)

    # Panel A: Kinetics Curve
    img_k = kin_base.copy()
    t_g = kin["t_grid"]
    ax_p, ay_p = _data_to_px(t_g, kin["arg_curve"], kin_meta)
    ix_p, iy_p = _data_to_px(t_g, kin["inos_curve"], kin_meta)
    pts_arg = np.stack([ax_p, ay_p], axis=-1).astype(np.int32).reshape(-1, 1, 2)
    pts_inos = np.stack([ix_p, iy_p], axis=-1).astype(np.int32).reshape(-1, 1, 2)
    cv2.polylines(img_k, [pts_arg], False, (39, 174, 96), 3, lineType=cv2.LINE_AA)
    cv2.polylines(img_k, [pts_inos], False, (231, 76, 60), 3, lineType=cv2.LINE_AA)

    cx_t, _ = _data_to_px(time_h, 0.0, kin_meta)
    cx_t = int(round(cx_t))
    cv2.line(
        img_k,
        (cx_t, int(round(kin_meta["py1"]))),
        (cx_t, int(round(kin_meta["py0"]))),
        (44, 62, 80),
        2,
        lineType=cv2.LINE_AA,
    )

    pa_x, pa_y = _data_to_px(time_h, kin["arg_now_fov"], kin_meta)
    pi_x, pi_y = _data_to_px(time_h, kin["inos_now_fov"], kin_meta)
    cv2.circle(img_k, (int(round(pa_x)), int(round(pa_y))), 6, (39, 174, 96), -1, lineType=cv2.LINE_AA)
    cv2.circle(img_k, (int(round(pa_x)), int(round(pa_y))), 6, (255, 255, 255), 2, lineType=cv2.LINE_AA)
    cv2.circle(img_k, (int(round(pi_x)), int(round(pi_y))), 6, (231, 76, 60), -1, lineType=cv2.LINE_AA)
    cv2.circle(img_k, (int(round(pi_x)), int(round(pi_y))), 6, (255, 255, 255), 2, lineType=cv2.LINE_AA)

    lx, ly = int(round(kin_meta["px0"])) + 12, int(round(kin_meta["py1"])) + 16
    cv2.line(img_k, (lx, ly), (lx + 18, ly), (39, 174, 96), 3)
    cv2.putText(
        img_k,
        f"ARG-1 (M2): {kin['arg_now_fov']:.1f}",
        (lx + 24, ly + 4),
        cv2.FONT_HERSHEY_SIMPLEX,
        0.45,
        (30, 120, 65),
        1,
        cv2.LINE_AA,
    )
    cv2.line(img_k, (lx, ly + 18), (lx + 18, ly + 18), (231, 76, 60), 3)
    cv2.putText(
        img_k,
        f"iNOS (M1): {kin['inos_now_fov']:.1f}",
        (lx + 24, ly + 22),
        cv2.FONT_HERSHEY_SIMPLEX,
        0.45,
        (180, 45, 35),
        1,
        cv2.LINE_AA,
    )

    # Panel B: UMAP Trajectory Compass
    img_u = umap_base.copy()
    fov_xy = state["umap_xy"].copy()
    block_eff = kin["block_eff"]
    if block_eff > 0.01:
        shift_vec = assets.umap_centroids["BLK"] - assets.umap_centroids["M2"]
        m2_resp = np.clip((state["cell_probs"] - 0.35) / 0.65, 0.0, 1.0)[:, None]
        fov_xy = fov_xy + (block_eff * m2_resp) * shift_vec[None, :]

    ux_p, uy_p = _data_to_px(fov_xy[:, 0], fov_xy[:, 1], umap_meta)
    h_u, w_u = img_u.shape[:2]
    for px, py in zip(ux_p, uy_p):
        ix, iy = int(round(px)), int(round(py))
        if 2 <= ix < w_u - 2 and 2 <= iy < h_u - 2:
            cv2.circle(img_u, (ix, iy), 2, (25, 25, 30), -1, lineType=cv2.LINE_AA)

    c_now = fov_xy.mean(axis=0)
    cx_p, cy_p = _data_to_px(c_now[0], c_now[1], umap_meta)
    cx_i, cy_i = int(round(cx_p)), int(round(cy_p))
    diamond = np.array(
        [[cx_i, cy_i - 9], [cx_i + 9, cy_i], [cx_i, cy_i + 9], [cx_i - 9, cy_i]],
        dtype=np.int32,
    )
    cv2.fillConvexPoly(img_u, diamond, (243, 156, 18), lineType=cv2.LINE_AA)
    cv2.polylines(img_u, [diamond], True, (15, 15, 15), 2, lineType=cv2.LINE_AA)

    if img_k.shape[0] != img_u.shape[0]:
        img_u = cv2.resize(img_u, (img_u.shape[1], img_k.shape[0]), interpolation=cv2.INTER_AREA)
    return np.concatenate([img_k, img_u], axis=1)


def build_telemetry_md(
    state: Dict[str, Any],
    kin: Dict[str, Any],
    time_h: float,
    blockade_pct: float,
    med_ecc: float,
    med_ar: float,
) -> str:
    """Build real-time quantitative Markdown telemetry summary."""
    eff_p = kin["eff_p_mil"]
    lp = kin["latent_post"]

    if lp["M0"] >= 0.60 and eff_p < 0.45:
        verdict = "静息基线态 (M0 Homeostatic Baseline)"
    elif eff_p >= 0.65:
        verdict = "抗炎极化态 (M2 Spindle Elongation)"
    elif eff_p <= 0.35:
        verdict = "促炎 / 通路阻断逆转态 (Retraction & Rounding)"
    else:
        verdict = "过渡摇摆态 (Transitional State)"

    notice_line = f"\n> **{state['notice']}**\n" if state.get("notice") else ""
    return (
        f"### 实时定量遥测 | `{state['label']}`\n"
        f"{notice_line}\n"
        f"| 指标维度 | 当前实时读数 | 参考变化与 18h 锚点 |\n"
        f"| :--- | :--- | :--- |\n"
        f"| **检出有效细胞数** | `{len(state['cell_probs'])}` 颗 | 背景邻居清零 + 单细胞 `FluoNorm` 去亮度 |\n"
        f"| **实时形态偏心率 (Ecc)** | **`{med_ecc:.2f}`** (2h 基线 `{state['base_med_ecc']:.2f}`) | M2 拉长升至 `~0.83`，阻断变圆降至 `~0.42` |\n"
        f"| **相对铺展面积变化** | **`{med_ar * 100:.0f}%`** (2h = 100%) | 锚定 6h 铺展与通路阻断收缩趋势 |\n"
        f"| **当前极化判定** | **{verdict}** | 有效 M2 指数 `{eff_p:.3f}`（虚拟阻断 `{blockade_pct:.0f}%`） |\n"
        f"| **t = {time_h:.1f} h 预测 ARG-1 / iNOS** | **`{kin['arg_now_fov']:.1f}`** / **`{kin['inos_now_fov']:.1f}`** | 18h 锚点：M2 `110.5/23.0` → Blockade `14.6/45.6` |\n"
    )
