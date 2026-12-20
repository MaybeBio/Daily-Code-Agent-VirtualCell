#!/usr/bin/env python3
"""Unsupervised field-of-view quality control for 2h / 6h single-cell tables.

For every field (timepoint x group x image_id) four objective metrics are
computed: median cell area, median intra-cell intensity CV, median normalized
phalloidin intensity and median solidity. Robust modified z-scores (median/MAD)
are computed within each timepoint x group stratum; fields exceeding the
threshold on any metric are flagged ``FAIL`` unless the per-group removal cap
protects them (turning them into ``PASS_BORDERLINE``).

Outputs::

    <output-xlsx>   cleaned single-cell table (original columns preserved)
    <report-xlsx>   FOV_QC_Audit_Log + Removed_FOVs sheets
    <plot-png>      optional four-panel diagnostics figure
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import (  # noqa: E402
    GROUP_COLORS,
    canonicalize_series,
    load_group_map,
    write_excel,
)

QC_METRICS = ["median_area", "median_intensity_cv", "median_phalloidin_norm", "median_solidity"]


def compute_fov_table(df_raw: pd.DataFrame) -> pd.DataFrame:
    rows: List[Dict[str, object]] = []
    for (tp, grp, img_id), gdf in df_raw.groupby(["timepoint_norm", "group_norm", "image_id"]):
        max_int = gdf["phalloidin_mean_intensity"].max()
        denom = 65535.0 if max_int > 255.0 else 255.0
        norm_int = gdf["phalloidin_mean_intensity"] / denom
        cell_cv = gdf["phalloidin_std_intensity"] / (gdf["phalloidin_mean_intensity"] + 1e-6)
        rows.append(
            {
                "timepoint": tp,
                "group": grp,
                "image_id": img_id,
                "cell_count": len(gdf),
                "bit_depth_est": "16bit" if denom > 255.0 else "8bit",
                "median_area": float(gdf["area"].median()),
                "median_solidity": float(gdf["solidity"].median()),
                "median_phalloidin_norm": float(norm_int.median()),
                "median_intensity_cv": float(cell_cv.median()),
            }
        )
    return pd.DataFrame(rows)


def add_robust_z(qc_df: pd.DataFrame) -> pd.DataFrame:
    for m in QC_METRICS:
        qc_df[f"{m}_mz"] = 0.0
    for (_, _), idx in qc_df.groupby(["timepoint", "group"]).groups.items():
        sub = qc_df.loc[idx]
        if len(sub) < 3:
            continue
        for m in QC_METRICS:
            vals = sub[m].values.astype(float)
            med = np.median(vals)
            mad = np.median(np.abs(vals - med))
            if mad > 1e-8:
                mz = 0.6745 * (vals - med) / mad
            else:
                sd = np.std(vals)
                mz = (vals - med) / sd if sd > 1e-8 else np.zeros_like(vals)
            qc_df.loc[idx, f"{m}_mz"] = mz
    qc_df["qc_max_abs_mz"] = qc_df[[f"{m}_mz" for m in QC_METRICS]].abs().max(axis=1)
    return qc_df


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Unsupervised FOV quality control.")
    parser.add_argument("--input-xlsx", type=Path, required=True)
    parser.add_argument("--sheet", type=str, default="SingleCell_Data")
    parser.add_argument("--output-xlsx", type=Path, required=True)
    parser.add_argument("--report-xlsx", type=Path, required=True)
    parser.add_argument("--plot-png", type=Path, default=None)
    parser.add_argument("--min-cells", type=int, default=15)
    parser.add_argument("--robust-z", type=float, default=2.5)
    parser.add_argument("--max-remove-ratio", type=float, default=0.25)
    parser.add_argument("--manual-exclude-ids", nargs="*", default=[])
    parser.add_argument("--group-map-json", type=Path, default=None)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    group_map = load_group_map(args.group_map_json)
    df_raw = pd.read_excel(args.input_xlsx, sheet_name=args.sheet)

    df_raw["timepoint_norm"] = df_raw["timepoint"].astype(str).str.strip().str.lower()
    df_raw["group_norm"] = canonicalize_series(df_raw["group"].astype(str).str.strip(), group_map)
    df_raw["image_id"] = df_raw["image_id"].astype(str).str.strip()

    qc_df = compute_fov_table(df_raw)
    qc_df = add_robust_z(qc_df)

    status: List[str] = []
    reasons: List[str] = []
    manual_ids = set(args.manual_exclude_ids or [])
    for _, row in qc_df.iterrows():
        r: List[str] = []
        if row["image_id"] in manual_ids:
            r.append("Manual_Visual_Reject")
        if row["cell_count"] < args.min_cells:
            r.append(f"Low_Cell_Count_{int(row['cell_count'])}")
        if abs(row["median_area_mz"]) > args.robust_z:
            r.append(f"Abnormal_Area_MZ_{row['median_area_mz']:+.1f}")
        if abs(row["median_intensity_cv_mz"]) > args.robust_z:
            r.append(f"Abnormal_Focus_CV_MZ_{row['median_intensity_cv_mz']:+.1f}")
        if abs(row["median_phalloidin_norm_mz"]) > args.robust_z:
            r.append(f"Abnormal_Exposure_MZ_{row['median_phalloidin_norm_mz']:+.1f}")
        if abs(row["median_solidity_mz"]) > args.robust_z + 0.5:
            r.append(f"Abnormal_Solidity_MZ_{row['median_solidity_mz']:+.1f}")
        if r:
            status.append("FAIL")
            reasons.append(" | ".join(r))
        else:
            status.append("PASS")
            reasons.append("OK")
    qc_df["qc_status"] = status
    qc_df["qc_reason"] = reasons

    # Protection cap: never remove more than MAX_REMOVE_RATIO of a stratum.
    for (_, _), idx in qc_df.groupby(["timepoint", "group"]).groups.items():
        sub = qc_df.loc[idx]
        failed = sub[sub["qc_status"] == "FAIL"]
        max_drop = max(1, int(np.floor(len(sub) * args.max_remove_ratio))) if len(sub) >= 4 else 0
        if len(failed) > max_drop:
            ranked_fail = failed.sort_values("qc_max_abs_mz", ascending=False)
            for k_idx in ranked_fail.index[max_drop:]:
                reason = qc_df.loc[k_idx, "qc_reason"]
                if "Manual_Visual_Reject" not in reason and "Low_Cell_Count" not in reason:
                    qc_df.loc[k_idx, "qc_status"] = "PASS_BORDERLINE"

    removed_df = qc_df[qc_df["qc_status"] == "FAIL"].sort_values(
        ["timepoint", "group", "qc_max_abs_mz"], ascending=[True, True, False]
    )
    passed_keys = set(
        zip(qc_df.loc[qc_df["qc_status"] != "FAIL", "timepoint"],
            qc_df.loc[qc_df["qc_status"] != "FAIL", "group"],
            qc_df.loc[qc_df["qc_status"] != "FAIL", "image_id"])
    )
    keep_mask = [
        (tp, grp, img) in passed_keys
        for tp, grp, img in zip(df_raw["timepoint_norm"], df_raw["group_norm"], df_raw["image_id"])
    ]
    df_clean = df_raw.loc[keep_mask].copy()

    n_fov_before = int(qc_df.shape[0])
    n_fov_removed = int((qc_df["qc_status"] == "FAIL").sum())
    n_fov_after = n_fov_before - n_fov_removed
    print("=== unsupervised FOV quality control ===")
    print(f"FOVs before: {n_fov_before} | removed: {n_fov_removed} | kept: {n_fov_after}")
    print(f"cells before: {len(df_raw)} | cells after: {len(df_clean)}")
    if n_fov_removed:
        print("removed fields:")
        print(removed_df[["timepoint", "group", "image_id", "cell_count", "qc_reason"]].to_string(index=False))

    write_excel(args.output_xlsx, {"SingleCell_Data": df_clean})
    write_excel(
        args.report_xlsx,
        {"FOV_QC_Audit_Log": qc_df.sort_values(["qc_status", "qc_max_abs_mz"], ascending=[True, False]), "Removed_FOVs": removed_df},
    )
    print(f"cleaned table -> {args.output_xlsx}")
    print(f"audit report  -> {args.report_xlsx}")

    if args.plot_png is not None:
        fig, axes = plt.subplots(1, 2, figsize=(13, 4.5), constrained_layout=True)
        order = [g for g in ["M0", "M1", "M2", "BLK"] if g in qc_df["group"].unique()]
        for ax, metric in zip(axes, ["median_area", "median_phalloidin_norm"]):
            for i, g in enumerate(order):
                sub = qc_df[qc_df["group"] == g]
                ok = sub[sub["qc_status"] != "FAIL"]
                bad = sub[sub["qc_status"] == "FAIL"]
                ax.scatter([i] * len(ok), ok[metric], color=GROUP_COLORS[g], s=22, alpha=0.8)
                ax.scatter([i] * len(bad), bad[metric], color="black", marker="x", s=30)
            ax.set_xticks(range(len(order)))
            ax.set_xticklabels(order)
            ax.set_title(metric)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
        fig.savefig(args.plot_png, dpi=200, bbox_inches="tight")
        plt.close(fig)
        print(f"diagnostics   -> {args.plot_png}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
