#!/usr/bin/env python3
"""Dual-channel whole-cell segmentation and 128x128 patch extraction (2h / 6h).

Pipeline (per timepoint and group):
1. Pair DAPI and F-actin fields by natural filename order.
2. Auto-detect the active fluorescence channel and unify bit depth to 0-255.
3. Subtract uneven illumination with a downsampled rolling-ball approximation.
4. Segment whole cells with Cellpose (dual-channel input) and drop border objects.
5. Cut one 128x128 de-backgrounded patch per cell (texture + binary silhouette),
   alongside nine handcrafted morphology features and the M0-anchored MPI score.

Outputs (per timepoint)::

    <out-dir>/VirtuMac_Patches_128x128_<tp>.npz   patches_fluo, patches_silhouette
    <out-dir>/VirtuMac_Metadata_<tp>.csv
    <out-dir>/VirtuMac_Skeleton_2h6h_Morphology_Baseline.xlsx
    <out-dir>/VirtuMac_Skeleton_2h6h_Segmentation_QC.png
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from skimage import measure, segmentation  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import (  # noqa: E402
    CANONICAL_GROUPS,
    GROUP_COLORS,
    canonical_group,
    center_pad_patch,
    ensure_dir,
    load_group_map,
    pair_directories,
    read_image,
    rolling_ball_bg_subtract,
    stretch_u8,
    to_float_255,
    write_excel,
)

MORPH_Z_COLS = [
    "area", "eccentricity", "solidity", "major_axis_length", "minor_axis_length",
    "perimeter", "aspect_ratio", "circularity",
]


def extract_dapi_255(img: np.ndarray) -> Tuple[np.ndarray, str]:
    im_f, bit_depth = to_float_255(img)
    return (im_f if im_f.ndim == 2 else im_f[:, :, 2]), bit_depth


def extract_actin_auto_255(img: np.ndarray) -> Tuple[np.ndarray, str, str]:
    """Pick the channel that carries the F-actin signal and return it on a 0-255 scale."""
    im_f, bit_depth = to_float_255(img)
    if im_f.ndim == 2:
        return im_f, "GRAY", bit_depth
    r_ch, g_ch = im_f[:, :, 0], im_f[:, :, 1]
    score_r = float(np.percentile(r_ch, 99.5) - np.percentile(r_ch, 10)) + 0.1 * float(
        r_ch.max() - np.percentile(r_ch, 50)
    )
    score_g = float(np.percentile(g_ch, 99.5) - np.percentile(g_ch, 10)) + 0.1 * float(
        g_ch.max() - np.percentile(g_ch, 50)
    )
    return (r_ch, "R", bit_depth) if score_r > score_g else (g_ch, "G", bit_depth)


def init_cellpose(device: str, diameter: float):
    """Return ``(model, is_v4, diameter_arg)`` compatible with Cellpose v3 and v4."""
    from cellpose import models

    use_gpu = device == "cuda"
    diam_arg = None if diameter <= 0 else float(diameter)
    if hasattr(models, "Cellpose"):
        return models.Cellpose(gpu=use_gpu, model_type="cyto3"), False, diam_arg
    return models.CellposeModel(gpu=use_gpu), True, diam_arg


def segment_cells_dual(cp_model, is_v4: bool, diam_arg, actin_u8: np.ndarray, dapi_u8: np.ndarray) -> np.ndarray:
    """Segment whole cells from a two-channel stack (R = F-actin, G = DAPI, B = 0)."""
    img_rgb = np.stack([actin_u8, dapi_u8, np.zeros_like(actin_u8)], axis=-1)
    if is_v4:
        return cp_model.eval(img_rgb, diameter=diam_arg, flow_threshold=0.6, cellprob_threshold=-0.5)[0]
    masks, _, _, _ = cp_model.eval(
        img_rgb, diameter=diam_arg, channels=[1, 2], flow_threshold=0.6, cellprob_threshold=-0.5
    )
    return masks


def process_timepoint(
    tp: str,
    raw_dir: Path,
    groups: List[str],
    group_map: Optional[Dict[str, str]],
    cp_model,
    is_v4: bool,
    diam_arg,
    args: argparse.Namespace,
) -> Tuple[Optional[pd.DataFrame], List[np.ndarray], List[np.ndarray], Dict[str, Any]]:
    fluo_list: List[np.ndarray] = []
    sil_list: List[np.ndarray] = []
    meta_rows: List[Dict[str, Any]] = []
    qc_seg: Dict[str, Any] = {}

    for raw_group in groups:
        group = canonical_group(raw_group, group_map)
        pairs = pair_directories(raw_dir / tp / raw_group / "DAPI", raw_dir / tp / raw_group / "ACTIN")
        if not pairs:
            continue
        print(f"\n[{tp} / {group}] {len(pairs)} field pairs")

        for dfp, afp in pairs:
            d_raw = read_image(dfp)
            a_raw = read_image(afp)

            # Swap accidentally inverted DAPI / ACTIN slots.
            d_255, _ = extract_dapi_255(d_raw)
            a_b_check = to_float_255(a_raw)[0][:, :, 2] if a_raw.ndim == 3 else np.zeros_like(d_255)
            if np.percentile(d_255, 99) < 20 and np.percentile(a_b_check, 99) > 50:
                print(f"  [swap] {dfp.name} <-> {afp.name}")
                d_raw, a_raw = a_raw, d_raw
                dfp, afp = afp, dfp
                d_255, _ = extract_dapi_255(d_raw)

            a_255, active_ch, bit_depth = extract_actin_auto_255(a_raw)

            d_clean, _ = rolling_ball_bg_subtract(d_255, radius_px=80)
            a_clean, bg_med = rolling_ball_bg_subtract(a_255, radius_px=args.bg_radius)
            d_u8 = stretch_u8(d_clean)
            a_u8_seg = stretch_u8(a_clean)
            a_u8_lin = np.clip(a_clean, 0, 255).astype(np.uint8)

            masks_raw = segment_cells_dual(cp_model, is_v4, diam_arg, a_u8_seg, d_u8)
            masks_clean = segmentation.clear_border(masks_raw)
            props = measure.regionprops(masks_clean, intensity_image=a_clean)
            fov_id = afp.stem
            kept = 0

            for p in props:
                if p.area < args.min_cell_area:
                    continue
                lbl = int(p.label)
                minr, minc, maxr, maxc = p.bbox
                m_loc = masks_clean[minr:maxr, minc:maxc] == lbl
                # Keep only the current cell; neighbours and background are zeroed.
                f_loc = np.where(m_loc, a_u8_lin[minr:maxr, minc:maxc], 0)
                s_loc = np.where(m_loc, 255, 0).astype(np.uint8)
                pf, ps, sc = center_pad_patch(f_loc, s_loc, patch_size=args.patch_size, max_span=args.max_cell_span)

                p_idx = len(fluo_list)
                fluo_list.append(pf)
                sil_list.append(ps)

                perim = float(p.perimeter)
                circ = min(float(4.0 * np.pi * p.area / (perim ** 2 + 1e-8)), 1.0)
                aspect = float(p.axis_major_length / (p.axis_minor_length + 1e-8))
                pix_v = a_clean[minr:maxr, minc:maxc][m_loc]

                meta_rows.append(
                    {
                        "patch_idx": p_idx,
                        "timepoint": tp,
                        "group": group,
                        "image_id": fov_id,
                        "dapi_file": dfp.name,
                        "actin_file": afp.name,
                        "active_channel": active_ch,
                        "bit_depth": bit_depth,
                        "cell_id": lbl,
                        "pos_y": float(p.centroid[0]),
                        "pos_x": float(p.centroid[1]),
                        "area": float(p.area),
                        "eccentricity": float(p.eccentricity),
                        "solidity": float(p.solidity),
                        "extent": float(p.extent),
                        "major_axis_length": float(p.axis_major_length),
                        "minor_axis_length": float(p.axis_minor_length),
                        "perimeter": perim,
                        "aspect_ratio": aspect,
                        "circularity": circ,
                        "actin_mean_intensity": float(np.mean(pix_v)),
                        "actin_std_intensity": float(np.std(pix_v, ddof=0)),
                        "actin_p90_intensity": float(np.percentile(pix_v, 90)),
                        "scale_applied": float(sc),
                        "bg_est_median_255": bg_med,
                    }
                )
                kept += 1

            print(f"  {fov_id:<24s} [{bit_depth:5s}|{active_ch}] cells={kept:4d} | bg={bg_med:4.2f}")

            if group not in qc_seg and kept > 0:
                h, w = a_clean.shape
                cy, cx, s = h // 2, w // 2, 240
                qc_seg[group] = (
                    a_u8_seg[cy - s:cy + s, cx - s:cx + s],
                    masks_clean[cy - s:cy + s, cx - s:cx + s],
                    fov_id,
                    active_ch,
                )

    if not fluo_list:
        return None, [], [], qc_seg

    df_tp = pd.DataFrame(meta_rows)
    # M0-anchored morphological z-scores and MPI = 2.3 * Z_e + Z_c (>0 M2-like, <0 M1-like).
    m0_sub = df_tp[df_tp["group"] == "M0"]
    if len(m0_sub) > 0:
        for col in MORPH_Z_COLS:
            mu = float(m0_sub[col].mean())
            sd = float(m0_sub[col].std(ddof=0)) + 1e-12
            df_tp[f"{col}_z"] = (df_tp[col] - mu) / sd
        df_tp["Z_e"] = df_tp["eccentricity_z"]
        df_tp["Z_c"] = df_tp["circularity_z"]
        df_tp["MPI"] = 2.3 * df_tp["Z_e"] + df_tp["Z_c"]

    return df_tp, fluo_list, sil_list, qc_seg


def save_qc_figure(qc_seg: Dict[str, Any], out_path: Path) -> None:
    if not qc_seg:
        return
    keys = sorted(qc_seg.keys())
    cols = min(4, len(keys))
    rows = int(np.ceil(len(keys) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(4.2 * cols, 4.0 * rows), constrained_layout=True)
    axes = np.atleast_1d(axes).ravel()
    for i, k in enumerate(keys):
        img_c, m_c, fid, ch_n = qc_seg[k]
        axes[i].imshow(img_c, cmap="Reds" if ch_n == "R" else "Greens")
        axes[i].contour(segmentation.find_boundaries(m_c, mode="inner"), levels=[0.5], colors="cyan", linewidths=0.7)
        axes[i].set_title(f"{k} [{ch_n}]\n{fid}", fontsize=9)
        axes[i].axis("off")
    for j in range(len(keys), len(axes)):
        axes[j].axis("off")
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Whole-cell segmentation and 128x128 patch extraction.")
    parser.add_argument("--raw-dir", type=Path, required=True, help="Root folder with <timepoint>/<group>/{DAPI,ACTIN}.")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--timepoints", nargs="+", default=["2h", "6h"])
    parser.add_argument("--groups", nargs="+", default=list(CANONICAL_GROUPS))
    parser.add_argument("--group-map-json", type=Path, default=None)
    parser.add_argument("--cellpose-diameter", type=float, default=0.0)
    parser.add_argument("--min-cell-area", type=int, default=150)
    parser.add_argument("--bg-radius", type=int, default=120)
    parser.add_argument("--patch-size", type=int, default=128)
    parser.add_argument("--max-cell-span", type=int, default=120)
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    out_dir = ensure_dir(args.out_dir)
    group_map = load_group_map(args.group_map_json)

    device = args.device
    if device == "auto":
        import torch

        device = "cuda" if torch.cuda.is_available() else "cpu"
    cp_model, is_v4, diam_arg = init_cellpose(device, args.cellpose_diameter)
    print(f"Cellpose ready (API={'v4' if is_v4 else 'v3'}, device={device})")

    all_meta: List[pd.DataFrame] = []
    for tp in args.timepoints:
        df_tp, fluo_list, sil_list, qc_seg = process_timepoint(
            tp, args.raw_dir, args.groups, group_map, cp_model, is_v4, diam_arg, args
        )
        if df_tp is None:
            print(f"[{tp}] no cells found, skipped.")
            continue

        arr_fluo = np.stack(fluo_list, axis=0)
        arr_sil = np.stack(sil_list, axis=0)
        npz_path = out_dir / f"VirtuMac_Patches_128x128_{tp}.npz"
        np.savez_compressed(npz_path, patches_fluo=arr_fluo, patches_silhouette=arr_sil)
        df_tp.to_csv(out_dir / f"VirtuMac_Metadata_{tp}.csv", index=False, encoding="utf-8-sig")
        print(f">>> [{tp}] saved {arr_fluo.shape[0]} cells -> {npz_path.name} ({npz_path.stat().st_size / 1024 / 1024:.1f} MB)")
        save_qc_figure(qc_seg, out_dir / f"VirtuMac_Skeleton_{tp}_Segmentation_QC.png")
        all_meta.append(df_tp)

    if all_meta:
        df_all = pd.concat(all_meta, ignore_index=True)
        df_summary = (
            df_all.groupby(["timepoint", "group"], as_index=False)
            .agg(
                fov_count=("image_id", "nunique"),
                cell_count=("cell_id", "count"),
                area_mean=("area", "mean"),
                eccentricity_mean=("eccentricity", "mean"),
                circularity_mean=("circularity", "mean"),
                MPI_mean=("MPI", "mean"),
                actin_intensity_mean=("actin_mean_intensity", "mean"),
            )
        )
        write_excel(
            out_dir / "VirtuMac_Skeleton_2h6h_Morphology_Baseline.xlsx",
            {"Group_Summary": df_summary, "SingleCell_Morphology": df_all},
        )
        print("\n=== 2h / 6h morphology & MPI summary ===")
        print(df_summary.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
