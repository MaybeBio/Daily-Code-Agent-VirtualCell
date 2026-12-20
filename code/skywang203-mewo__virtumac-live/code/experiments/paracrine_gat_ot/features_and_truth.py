#!/usr/bin/env python3
"""Build 12-dim phalloidin features, 18h molecular truth and sparse paracrine graphs.

This is the first step of the independent paracrine-GAT / optimal-transport branch
(``paracrine_gat_ot/``). It consumes the single-cell tables produced by the data
preparation stage:

* ``--input-xlsx``  : 2h/6h single-cell table (sheet ``SingleCell_Data``) with
  columns ``timepoint, group, image_id, area, eccentricity, solidity,
  major_axis_length, minor_axis_length, perimeter, aspect_ratio, circularity,
  skeleton_branches, skeleton_total_length, phalloidin_mean_intensity,
  phalloidin_std_intensity, pos_x, pos_y, label``.
* ``--truth-xlsx``  : 18h immunofluorescence single-cell table with
  ``group, marker, marker_mean_intensity``.

Steps
-----
1. Unify 8/16-bit phalloidin intensity onto a 0-1 scale and build 12 handcrafted
   cytoskeleton features z-scored against the same-timepoint M0 group (clipped
   to +/-``--clip-z``, no MPI).
2. Build 18h dual-marker molecular truth as ``log1p`` intensity z-scored against
   M0 using the global standard deviation of each marker.
3. Assign 5-fold spatial blocks for M1 vs M2 only; M0 (unseen control) and BLK
   (unseen perturbation) never enter training.
4. Build sparse within-block k-NN graphs (radius ``--radius-um``) with an extra
   log local-density node feature.

The result is saved as one ``paracrine_dataset.pt`` consumed by
``train_cv_ablation.py`` and ``stress_test.py``.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import torch
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import canonicalize_series, ensure_dir, load_group_map  # noqa: E402

RAW_CYTO_COLS: List[str] = [
    "area", "eccentricity", "solidity",
    "major_axis_length", "minor_axis_length",
    "perimeter", "aspect_ratio", "circularity",
    "skeleton_branches", "skeleton_total_length",
    "phalloidin_mean_norm", "phalloidin_std_norm",
]
CYTO_Z_COLS: List[str] = [f"{c}_z" for c in RAW_CYTO_COLS]


def prepare_2h6h(df_26: pd.DataFrame, group_map, clip_z: float) -> pd.DataFrame:
    """Normalize intensity scale and build M0-anchored 12-dim z-scored features."""
    df = df_26.copy()
    df["timepoint"] = df["timepoint"].astype(str).str.strip().str.lower()
    df["group"] = canonicalize_series(df["group"].astype(str).str.strip(), group_map)
    df["image_id"] = df["image_id"].astype(str).str.strip()

    df["phalloidin_mean_norm"] = df["phalloidin_mean_intensity"].astype(float)
    df["phalloidin_std_norm"] = df["phalloidin_std_intensity"].astype(float)
    for (_tp, _grp, _img), idx in df.groupby(["timepoint", "group", "image_id"]).groups.items():
        max_val = df.loc[idx, "phalloidin_mean_intensity"].max()
        denom = 65535.0 if max_val > 255.0 else 255.0
        df.loc[idx, "phalloidin_mean_norm"] = df.loc[idx, "phalloidin_mean_intensity"] / denom
        df.loc[idx, "phalloidin_std_norm"] = df.loc[idx, "phalloidin_std_intensity"] / denom

    for _tp, idx in df.groupby("timepoint").groups.items():
        sub = df.loc[idx]
        m0_sub = sub[sub["group"] == "M0"]
        for raw_c, z_c in zip(RAW_CYTO_COLS, CYTO_Z_COLS):
            mu = m0_sub[raw_c].mean()
            sd = m0_sub[raw_c].std(ddof=0)
            z_vals = (sub[raw_c] - mu) / sd if sd > 1e-8 else 0.0
            df.loc[idx, z_c] = np.clip(np.nan_to_num(z_vals, nan=0.0), -clip_z, clip_z)
    return df


def build_truth(df_18: pd.DataFrame, group_map, device: str):
    """Return ``(targets, stats)`` for 18h ARG1 / INOS log-z truth pools (M0/M1/M2 only)."""
    df = df_18.copy()
    df["group"] = canonicalize_series(df["group"].astype(str).str.strip(), group_map)
    df = df[df["group"].isin(["M0", "M1", "M2"])].copy()
    df["marker"] = df["marker"].astype(str).str.strip().str.upper()
    df["log_intensity"] = np.log1p(np.clip(df["marker_mean_intensity"].astype(float), 0.0, None))

    targets: Dict[str, Dict[str, torch.Tensor]] = {"INOS": {}, "ARG1": {}}
    stats: Dict[str, Any] = {}
    for mk in ["INOS", "ARG1"]:
        sub_mk = df[df["marker"].str.contains(mk)].copy()
        if len(sub_mk) == 0:
            raise ValueError(f"Marker '{mk}' not found in the 18h truth table.")
        mu_m0 = sub_mk[sub_mk["group"] == "M0"]["log_intensity"].mean()
        sd_global = sub_mk["log_intensity"].std(ddof=0)
        sub_mk["mol_target"] = (sub_mk["log_intensity"] - mu_m0) / max(sd_global, 1e-8)
        for grp in ["M0", "M1", "M2"]:
            vals = sub_mk[sub_mk["group"] == grp]["mol_target"].values.astype(np.float32)
            targets[mk][grp] = torch.tensor(vals, dtype=torch.float32, device=device)
            stats[f"{mk}_{grp}"] = [float(np.mean(vals)) if len(vals) else 0.0, float(np.std(vals) + 1e-4) if len(vals) else 1.0]
    return targets, stats


def assign_spatial_blocks_and_folds(df_sub: pd.DataFrame, n_folds: int = 5, seed: int = 42) -> pd.DataFrame:
    """Fold assignment that never splits one field; falls back to x-order tiles for sparse groups."""
    rng = np.random.default_rng(seed)
    parts = []
    for _grp, gdf in df_sub.groupby("group"):
        gdf = gdf.copy()
        fovs = sorted(gdf["image_id"].unique().tolist())
        if len(fovs) >= n_folds:
            gdf["block_id"] = gdf["group"] + "_" + gdf["image_id"]
        else:
            n_tiles = math.ceil(n_folds / max(len(fovs), 1))
            print(f"[info] {gdf['timepoint'].iloc[0]} {gdf['group'].iloc[0]}: only {len(fovs)} fields, "
                  f"splitting each into {n_tiles} non-overlapping spatial tiles.")
            block_map: Dict[Any, str] = {}
            for img_id, idf in gdf.groupby("image_id"):
                ranks = idf["pos_x"].rank(method="first")
                bins = pd.qcut(ranks, q=n_tiles, labels=False)
                for r_idx, b in zip(idf.index, bins):
                    block_map[r_idx] = f"{gdf['group'].iloc[0]}_{img_id}_tile{int(b)}"
            gdf["block_id"] = gdf.index.map(block_map)
        uniq_blocks = sorted(gdf["block_id"].unique().tolist())
        rng.shuffle(uniq_blocks)
        fold_map = {blk: i % n_folds for i, blk in enumerate(uniq_blocks)}
        gdf["fold"] = gdf["block_id"].map(fold_map)
        parts.append(gdf)
    return pd.concat(parts, ignore_index=True)


def build_sparse_graph_bundle(df_sub: pd.DataFrame, radius_um: float = 100.0, device: str = "cpu") -> Dict[str, Any]:
    """Build node features (12 z-features + log local density) and directed edges per spatial block."""
    area_unit = np.pi * (radius_um ** 2) / 1e4
    node_feats_all, x_cyto_all, groups_all, meta_parts = [], [], [], []
    src_all, dst_all, dist_all = [], [], []
    offset = 0

    for _blk_id, gdf in df_sub.groupby("block_id", sort=False):
        gdf = gdf.reset_index(drop=True)
        n = len(gdf)
        if n == 0:
            continue
        coords = gdf[["pos_x", "pos_y"]].values.astype(np.float32)
        tree = cKDTree(coords)
        pairs = tree.query_pairs(r=radius_um, output_type="ndarray")
        self_loops = np.arange(n, dtype=np.int64)
        if len(pairs) > 0:
            src = np.concatenate([pairs[:, 0], pairs[:, 1], self_loops])
            dst = np.concatenate([pairs[:, 1], pairs[:, 0], self_loops])
        else:
            src = self_loops
            dst = self_loops
        dists = np.linalg.norm(coords[src] - coords[dst], axis=1).astype(np.float32)
        deg = np.bincount(dst, minlength=n).astype(np.float32) - 1.0
        local_density = np.log1p(deg / max(area_unit, 1e-6)).reshape(-1, 1)

        x_cyto = gdf[CYTO_Z_COLS].values.astype(np.float32)
        node_feat = np.concatenate([x_cyto, local_density], axis=1)
        node_feats_all.append(node_feat)
        x_cyto_all.append(x_cyto)
        groups_all.extend(gdf["group"].tolist())
        keep_cols = [c for c in ["image_id", "block_id", "timepoint", "group", "label", "pos_x", "pos_y"] if c in gdf.columns]
        meta_parts.append(gdf[keep_cols].copy())
        src_all.append(src + offset)
        dst_all.append(dst + offset)
        dist_all.append(dists)
        offset += n

    return {
        "node_feat": torch.tensor(np.vstack(node_feats_all), dtype=torch.float32, device=device),
        "x_cyto": torch.tensor(np.vstack(x_cyto_all), dtype=torch.float32, device=device),
        "edge_src": torch.tensor(np.concatenate(src_all), dtype=torch.long, device=device),
        "edge_dst": torch.tensor(np.concatenate(dst_all), dtype=torch.long, device=device),
        "edge_dist": torch.tensor(np.concatenate(dist_all), dtype=torch.float32, device=device),
        "groups": np.array(groups_all),
        "meta_df": pd.concat(meta_parts, ignore_index=True),
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build paracrine-GAT dataset (features, truth, folds).")
    parser.add_argument("--input-xlsx", type=Path, required=True, help="2h/6h single-cell table.")
    parser.add_argument("--truth-xlsx", type=Path, required=True, help="18h IF single-cell table.")
    parser.add_argument("--sheet", type=str, default="SingleCell_Data")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--radius-um", type=float, default=100.0)
    parser.add_argument("--n-folds", type=int, default=5)
    parser.add_argument("--clip-z", type=float, default=5.0)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--group-map-json", type=Path, default=None)
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="cpu")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    group_map = load_group_map(args.group_map_json)
    out_dir = ensure_dir(args.out_dir)
    device = args.device
    if device == "auto":
        import torch as _torch

        device = "cuda" if _torch.cuda.is_available() else "cpu"

    np.random.seed(args.seed)
    torch.manual_seed(args.seed)

    df_26 = prepare_2h6h(pd.read_excel(args.input_xlsx, sheet_name=args.sheet), group_map, args.clip_z)
    df_18 = pd.read_excel(args.truth_xlsx, sheet_name=args.sheet)
    targets, truth_stats = build_truth(df_18, group_map, device)

    print("=== 18h molecular truth anchors (log-z, M0 anchored) ===")
    for grp in ["M0", "M1", "M2"]:
        mi, si = truth_stats[f"INOS_{grp}"]
        ma, sa = truth_stats[f"ARG1_{grp}"]
        print(f"18h {grp} | iNOS_logZ = {mi:+.3f} +- {si:.3f} | ARG1_logZ = {ma:+.3f} +- {sa:.3f}")

    df_2h_m12 = assign_spatial_blocks_and_folds(
        df_26[(df_26["timepoint"] == "2h") & (df_26["group"].isin(["M1", "M2"]))].copy(),
        n_folds=args.n_folds, seed=args.seed,
    )
    df_6h_m12 = assign_spatial_blocks_and_folds(
        df_26[(df_26["timepoint"] == "6h") & (df_26["group"].isin(["M1", "M2"]))].copy(),
        n_folds=args.n_folds, seed=args.seed + 1,
    )
    df_2h_m0 = df_26[(df_26["timepoint"] == "2h") & (df_26["group"] == "M0")].copy()
    df_6h_m0 = df_26[(df_26["timepoint"] == "6h") & (df_26["group"] == "M0")].copy()
    df_2h_blk = df_26[(df_26["timepoint"] == "2h") & (df_26["group"] == "BLK")].copy()
    df_6h_blk = df_26[(df_26["timepoint"] == "6h") & (df_26["group"] == "BLK")].copy()
    df_2h_blk["block_id"] = "BLK_" + df_2h_blk["image_id"]
    df_2h_m0["block_id"] = "M0_" + df_2h_m0["image_id"]

    print("\n=== dataset role counts ===")
    print(f"train/OOF pool   - 2h M1: {sum(df_2h_m12['group']=='M1')} | 2h M2: {sum(df_2h_m12['group']=='M2')}")
    print(f"6h target pool   - 6h M1: {sum(df_6h_m12['group']=='M1')} | 6h M2: {sum(df_6h_m12['group']=='M2')}")
    print(f"unseen control   - 2h M0: {len(df_2h_m0)} | 6h M0: {len(df_6h_m0)}")
    print(f"unseen perturb.  - 2h BLK: {len(df_2h_blk)} | 6h BLK: {len(df_6h_blk)}")

    payload = {
        "df_2h_m12": df_2h_m12,
        "df_6h_m12": df_6h_m12,
        "df_2h_m0": df_2h_m0,
        "df_6h_m0": df_6h_m0,
        "df_2h_blk": df_2h_blk,
        "df_6h_blk": df_6h_blk,
        "truth": {mk: {g: targets[mk][g].cpu() for g in targets[mk]} for mk in targets},
        "truth_stats": truth_stats,
        "cyto_z_cols": CYTO_Z_COLS,
        "radius_um": args.radius_um,
        "n_folds": args.n_folds,
    }
    out_path = out_dir / "paracrine_dataset.pt"
    torch.save(payload, out_path)
    print(f"\nDataset written: {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
