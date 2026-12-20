#!/usr/bin/env python3
"""18h immunofluorescence single-channel quantification (ARG1 / iNOS) + 128x128 patches.

Pipeline per marker (``ARG1`` or ``INOS``) and group:
1. Pair DAPI and single-channel protein images by natural filename order.
2. Unify 8-bit / 16-bit images onto a 0-255 scale and auto-detect the signal channel.
3. Segment nuclei with Cellpose (nuclei model) and expand labels by a fixed pixel
   radius to obtain whole-cell masks (Voronoi expansion).
4. Quantify linear mean intensity per cell, derive M0-anchored z-scores and the
   signed molecular score (ARG1: +z, INOS: -z), run two-sided Mann-Whitney tests
   with Bonferroni correction over the six group pairs.
5. Optionally export 128x128 patches (texture + silhouette) for ARG1 / INOS.

Outputs::

    <out-dir>/VirtuMac_18h_IF_Unified_Results.xlsx
        sheets: SingleCell_Data, FOV_Summary, Group_Summary, Stats_Tests
    <out-dir>/VirtuMac_18h_IF_Quantification.png
    <out-dir>/VirtuMac_18h_IF_Segmentation_QC.png
    <patch-dir>/VirtuMac_18h_Patches_128x128_<marker>.npz
    <patch-dir>/VirtuMac_18h_Patches_Metadata_<marker>.csv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from scipy import stats  # noqa: E402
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

COMPARISON_PAIRS: List[Tuple[str, str]] = [
    ("BLK", "M2"), ("BLK", "M0"), ("BLK", "M1"), ("M2", "M1"), ("M2", "M0"), ("M1", "M0"),
]


def extract_dapi_255(img: np.ndarray) -> Tuple[np.ndarray, str]:
    im_f, bit_depth = to_float_255(img)
    if im_f.ndim == 2:
        return im_f, bit_depth
    return im_f[:, :, 2], bit_depth


def extract_signal_auto_255(img: np.ndarray) -> Tuple[np.ndarray, str, str]:
    """Auto-detect whether the protein signal lives in R or G and scale to 0-255."""
    im_f, bit_depth = to_float_255(img)
    if im_f.ndim == 2:
        return im_f, "GRAY", bit_depth
    r_ch = im_f[:, :, 0]
    g_ch = im_f[:, :, 1]
    score_r = float(np.percentile(r_ch, 99.5) - np.percentile(r_ch, 10)) + 0.1 * float(
        r_ch.max() - np.percentile(r_ch, 50)
    )
    score_g = float(np.percentile(g_ch, 99.5) - np.percentile(g_ch, 10)) + 0.1 * float(
        g_ch.max() - np.percentile(g_ch, 50)
    )
    return (r_ch, "R", bit_depth) if score_r > score_g else (g_ch, "G", bit_depth)


def init_nuclei_model(device: str):
    from cellpose import models

    use_gpu = device == "cuda"
    if hasattr(models, "Cellpose"):
        return models.Cellpose(gpu=use_gpu, model_type="nuclei"), False
    return models.CellposeModel(gpu=use_gpu), True


def segment_nuclei(cp_model, is_v4: bool, dapi_u8: np.ndarray) -> np.ndarray:
    if is_v4:
        return cp_model.eval(dapi_u8, diameter=None, flow_threshold=0.8, cellprob_threshold=-0.5)[0]
    masks, _, _, _ = cp_model.eval(
        dapi_u8, diameter=None, channels=[0, 0], flow_threshold=0.8, cellprob_threshold=-0.5
    )
    return masks


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="18h single-channel IF quantification.")
    parser.add_argument("--raw-dir", type=Path, required=True, help="Root folder with <marker>/<group>/{DAPI,GREEN}.")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--patch-dir", type=Path, default=None, help="Where 128x128 18h patches are written.")
    parser.add_argument("--markers", nargs="+", default=["ARG1", "INOS"])
    parser.add_argument("--groups", nargs="+", default=list(CANONICAL_GROUPS))
    parser.add_argument("--group-map-json", type=Path, default=None)
    parser.add_argument("--cyto-expand-px", type=int, default=14)
    parser.add_argument("--min-nuc-area", type=int, default=80)
    parser.add_argument("--bg-radius", type=int, default=120)
    parser.add_argument("--patch-size", type=int, default=128)
    parser.add_argument("--max-cell-span", type=int, default=120)
    parser.add_argument("--no-patches", action="store_true")
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    out_dir = ensure_dir(args.out_dir)
    patch_dir = ensure_dir(args.patch_dir) if args.patch_dir is not None else None
    export_patches = (not args.no_patches) and patch_dir is not None
    group_map = load_group_map(args.group_map_json)

    device = args.device
    if device == "auto":
        import torch

        device = "cuda" if torch.cuda.is_available() else "cpu"
    cp_model, is_v4 = init_nuclei_model(device)
    print(f"Cellpose nuclei model ready (API={'v4' if is_v4 else 'v3'}, device={device})")

    records: List[Dict[str, Any]] = []
    qc_samples: Dict[Tuple[str, str], Any] = {}

    for marker in args.markers:
        fluo_patches: List[np.ndarray] = []
        sil_patches: List[np.ndarray] = []
        patch_meta: List[Dict[str, Any]] = []

        for raw_group in args.groups:
            group = canonical_group(raw_group, group_map)
            pairs = pair_directories(
                args.raw_dir / marker / raw_group / "DAPI",
                args.raw_dir / marker / raw_group / "GREEN",
            )
            if not pairs:
                continue
            print(f"\n[{marker} / {group}] {len(pairs)} field pairs")

            for dfp, gfp in pairs:
                d_img_raw = read_image(dfp)
                s_img_raw = read_image(gfp)

                d_255, _ = extract_dapi_255(d_img_raw)
                s_b_check = to_float_255(s_img_raw)[0][:, :, 2] if s_img_raw.ndim == 3 else np.zeros_like(d_255)
                if np.percentile(d_255, 99) < 20 and np.percentile(s_b_check, 99) > 50:
                    print(f"  [swap] {dfp.name} <-> {gfp.name}")
                    d_img_raw, s_img_raw = s_img_raw, d_img_raw
                    dfp, gfp = gfp, dfp
                    d_255, _ = extract_dapi_255(d_img_raw)

                sig_255, active_ch, bit_depth = extract_signal_auto_255(s_img_raw)

                d_clean, _ = rolling_ball_bg_subtract(d_255, radius_px=80)
                d_u8 = stretch_u8(d_clean)
                nuc_masks = segment_nuclei(cp_model, is_v4, d_u8)

                valid_ids = [p.label for p in measure.regionprops(nuc_masks) if p.area >= args.min_nuc_area]
                nuc_clean = np.where(np.isin(nuc_masks, valid_ids), nuc_masks, 0)
                if nuc_clean.max() == 0:
                    print(f"  [skip] {dfp.name}: no nucleus detected")
                    continue

                cell_masks = segmentation.expand_labels(nuc_clean, distance=args.cyto_expand_px)
                cyto_ring_masks = np.where(nuc_clean == 0, cell_masks, 0)

                sig_clean, bg_med = rolling_ball_bg_subtract(sig_255, radius_px=args.bg_radius)
                sig_u8_linear = np.clip(sig_clean, 0, 255).astype(np.uint8)

                nuc_props = {p.label: p for p in measure.regionprops(nuc_clean)}
                cell_props = measure.regionprops(cell_masks, intensity_image=sig_clean)
                ring_props = {
                    p.label: p.mean_intensity
                    for p in measure.regionprops(cyto_ring_masks, intensity_image=sig_clean)
                }

                fov_id = gfp.stem
                fov_means: List[float] = []
                for cp in cell_props:
                    lbl = int(cp.label)
                    if lbl not in nuc_props:
                        continue
                    np_obj = nuc_props[lbl]
                    mean_int = float(cp.mean_intensity)
                    ring_int = float(ring_props.get(lbl, mean_int))
                    fov_means.append(mean_int)

                    records.append(
                        {
                            "image_id": fov_id,
                            "dapi_file": dfp.name,
                            "signal_file": gfp.name,
                            "active_channel": active_ch,
                            "bit_depth": bit_depth,
                            "timepoint": "18h",
                            "marker": marker,
                            "group": group,
                            "cell_id": lbl,
                            "pos_y": float(np_obj.centroid[0]),
                            "pos_x": float(np_obj.centroid[1]),
                            "nuc_area_px": float(np_obj.area),
                            "cell_area_px": float(cp.area),
                            "marker_mean_intensity": mean_int,
                            "cyto_ring_mean_intensity": ring_int,
                            "marker_intden": float(mean_int * cp.area),
                            "bg_est_median_255": bg_med,
                        }
                    )

                    if export_patches:
                        minr, minc, maxr, maxc = cp.bbox
                        m_local = cell_masks[minr:maxr, minc:maxc] == lbl
                        f_local = np.where(m_local, sig_u8_linear[minr:maxr, minc:maxc], 0)
                        s_local = np.where(m_local, 255, 0).astype(np.uint8)
                        pf, ps, sc = center_pad_patch(
                            f_local, s_local, patch_size=args.patch_size, max_span=args.max_cell_span
                        )
                        p_idx = len(fluo_patches)
                        fluo_patches.append(pf)
                        sil_patches.append(ps)
                        patch_meta.append(
                            {
                                "patch_idx": p_idx, "marker": marker, "group": group,
                                "image_id": fov_id, "cell_id": lbl,
                                "active_channel": active_ch, "bit_depth": bit_depth,
                                "mean_intensity_255": mean_int, "scale_applied": float(sc),
                            }
                        )

                print(
                    f"  {fov_id:<22s} [{bit_depth:5s} | ch={active_ch}] cells={len(fov_means):4d} | "
                    f"bg={bg_med:4.2f} | mean(0-255)={np.mean(fov_means) if fov_means else 0.0:6.2f}"
                )

                if (marker, group) not in qc_samples:
                    h, w = sig_clean.shape
                    cy, cx, s = h // 2, w // 2, 220
                    qc_samples[(marker, group)] = (
                        sig_255[cy - s:cy + s, cx - s:cx + s],
                        nuc_clean[cy - s:cy + s, cx - s:cx + s],
                        cell_masks[cy - s:cy + s, cx - s:cx + s],
                        fov_id, active_ch,
                    )

        if export_patches and fluo_patches:
            arr_f = np.stack(fluo_patches, axis=0)
            arr_s = np.stack(sil_patches, axis=0)
            df_pm = pd.DataFrame(patch_meta)
            np.savez_compressed(
                patch_dir / f"VirtuMac_18h_Patches_128x128_{marker}.npz",
                patches_fluo=arr_f, patches_silhouette=arr_s,
            )
            df_pm.to_csv(patch_dir / f"VirtuMac_18h_Patches_Metadata_{marker}.csv", index=False, encoding="utf-8-sig")
            print(f"[{marker}] 18h patches saved: {arr_f.shape[0]} cells")

    if not records:
        raise SystemExit("No cells extracted; check --raw-dir layout and marker names.")

    df_cells = pd.DataFrame(records)
    df_cells["marker_intensity_z"] = np.nan
    df_cells["molecular_score"] = np.nan

    # M0-anchored z-score per marker; signed molecular score (ARG1: +, INOS: -).
    for marker in df_cells["marker"].unique():
        sub_m0 = df_cells[(df_cells["marker"] == marker) & (df_cells["group"] == "M0")]["marker_mean_intensity"]
        mu_m0 = float(sub_m0.mean())
        sd_m0 = float(sub_m0.std(ddof=0)) + 1e-8
        idx = df_cells["marker"] == marker
        z_val = (df_cells.loc[idx, "marker_mean_intensity"] - mu_m0) / sd_m0
        sign = 1.0 if marker == "ARG1" else -1.0
        df_cells.loc[idx, "marker_intensity_z"] = z_val
        df_cells.loc[idx, "molecular_score"] = sign * z_val

    df_group = (
        df_cells.groupby(["marker", "group"], as_index=False)
        .agg(
            fov_count=("image_id", "nunique"),
            cell_count=("cell_id", "count"),
            channels_used=("active_channel", lambda s: ",".join(sorted(s.unique()))),
            bit_depths=("bit_depth", lambda s: ",".join(sorted(s.unique()))),
            intensity_mean_255=("marker_mean_intensity", "mean"),
            intensity_median_255=("marker_mean_intensity", "median"),
            intensity_sd_255=("marker_mean_intensity", "std"),
            cyto_ring_mean_255=("cyto_ring_mean_intensity", "mean"),
            z_score_mean=("marker_intensity_z", "mean"),
            molecular_score_mean=("molecular_score", "mean"),
        )
    )
    df_fov = (
        df_cells.groupby(["marker", "group", "image_id", "active_channel", "bit_depth"], as_index=False)
        .agg(
            cell_count=("cell_id", "count"),
            intensity_mean_255=("marker_mean_intensity", "mean"),
            intensity_median_255=("marker_mean_intensity", "median"),
            cyto_ring_mean_255=("cyto_ring_mean_intensity", "mean"),
            z_score_mean=("marker_intensity_z", "mean"),
            molecular_score_mean=("molecular_score", "mean"),
        )
    )

    stat_rows: List[Dict[str, Any]] = []
    for level, df_use, col in [
        ("FOV", df_fov, "intensity_mean_255"),
        ("SingleCell", df_cells, "marker_mean_intensity"),
    ]:
        for m in sorted(df_use["marker"].unique()):
            sub = df_use[df_use["marker"] == m]
            for g1, g2 in COMPARISON_PAIRS:
                v1 = sub[sub["group"] == g1][col].dropna()
                v2 = sub[sub["group"] == g2][col].dropna()
                if len(v1) > 1 and len(v2) > 1:
                    _, p_raw = stats.mannwhitneyu(v1, v2, alternative="two-sided")
                    p_adj = min(p_raw * len(COMPARISON_PAIRS), 1.0)
                    stat_rows.append(
                        {
                            "Level": level, "Marker": m, "Comparison": f"{g1} vs {g2}",
                            "N1": len(v1), "Mean1": float(v1.mean()),
                            "N2": len(v2), "Mean2": float(v2.mean()),
                            "p_raw": float(p_raw), "p_bonferroni": float(p_adj),
                        }
                    )
    df_stats = pd.DataFrame(stat_rows)

    xlsx_path = write_excel(
        out_dir / "VirtuMac_18h_IF_Unified_Results.xlsx",
        {"SingleCell_Data": df_cells, "FOV_Summary": df_fov, "Group_Summary": df_group, "Stats_Tests": df_stats},
    )
    print("\n=== unified 0-255 group summary ===")
    print(df_group.to_string(index=False))
    print(f"\nResults written to {xlsx_path}")

    # Three-panel summary figure.
    order = [g for g in ["M0", "M1", "M2", "BLK"] if g in df_cells["group"].unique()]
    palette = {g: GROUP_COLORS[g] for g in order}
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), constrained_layout=True)
    for idx, (m, title) in enumerate(
        [("INOS", "A. 18h iNOS intensity (0-255 scale)"), ("ARG1", "B. 18h ARG-1 intensity (0-255 scale)")]
    ):
        ax = axes[idx]
        sub = df_fov[df_fov["marker"] == m]
        if len(sub):
            sns.boxplot(data=sub, x="group", y="intensity_mean_255", order=order, palette=palette, width=0.5, showfliers=False, ax=ax)
            sns.stripplot(data=sub, x="group", y="intensity_mean_255", order=order, color="black", size=5.5, alpha=0.85, jitter=0.15, ax=ax)
        ax.set_title(title, fontsize=11.5)
        ax.set_xlabel("")
        ax.set_ylabel("Mean fluorescence intensity (0-255)", fontsize=10)

    ax = axes[2]
    sns.boxplot(data=df_fov, x="group", y="molecular_score_mean", order=order, palette=palette, width=0.5, showfliers=False, ax=ax)
    sns.stripplot(
        data=df_fov, x="group", y="molecular_score_mean", hue="marker", order=order,
        palette={"ARG1": "#2CA02C", "INOS": "#E67E22"}, size=6, alpha=0.9, jitter=0.18, ax=ax,
    )
    ax.axhline(0.0, ls="--", color="black", lw=1.2)
    ax.set_title("C. Unified 18h molecular score (FOV)", fontsize=11.5)
    ax.set_xlabel("")
    ax.set_ylabel("Molecular score (<0 M1-like, >0 M2-like)", fontsize=10)
    ax.legend(title="Marker", frameon=False, fontsize=9, title_fontsize=9)
    for a in axes:
        a.spines["top"].set_visible(False)
        a.spines["right"].set_visible(False)
    fig.savefig(out_dir / "VirtuMac_18h_IF_Quantification.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Segmentation / channel QC figure.
    if qc_samples:
        qc_keys = sorted(qc_samples.keys())
        cols = min(4, len(qc_keys))
        rows = int(np.ceil(len(qc_keys) / cols))
        fig_qc, axes_qc = plt.subplots(rows, cols, figsize=(4.2 * cols, 4.0 * rows), constrained_layout=True)
        axes_qc = np.atleast_1d(axes_qc).ravel()
        for i, k in enumerate(qc_keys):
            s_crop, n_crop, c_crop, fid, ch_name = qc_samples[k]
            ax = axes_qc[i]
            cmap_use = "Reds" if ch_name == "R" else "Greens"
            vmax = max(30.0, np.percentile(s_crop, 99.5))
            ax.imshow(s_crop, cmap=cmap_use, vmin=0, vmax=vmax)
            ax.contour(n_crop > 0, levels=[0.5], colors="cyan", linewidths=0.7)
            ax.contour(segmentation.find_boundaries(c_crop, mode="inner"), levels=[0.5], colors="yellow", linewidths=0.6)
            ax.set_title(f"{k[0]} | {k[1]} [{ch_name}]\n{fid}", fontsize=9)
            ax.axis("off")
        for j in range(len(qc_keys), len(axes_qc)):
            axes_qc[j].axis("off")
        fig_qc.savefig(out_dir / "VirtuMac_18h_IF_Segmentation_QC.png", dpi=220, bbox_inches="tight")
        plt.close(fig_qc)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
