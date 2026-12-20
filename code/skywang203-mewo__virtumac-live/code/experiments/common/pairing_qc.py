#!/usr/bin/env python3
"""Quick pairing, bit-depth and channel health check for raw microscopy folders.

Expected layout::

    <raw-dir>/<timepoint>/<group>/DAPI/*.tif
    <raw-dir>/<timepoint>/<group>/ACTIN/*.tif

The script pairs DAPI and F-actin files by natural filename order, reports the
detected bit depth and dominant signal channel, and flags mismatched pair
counts. Nothing is written unless ``--out-json`` is given.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import (  # noqa: E402
    CANONICAL_GROUPS,
    canonical_group,
    load_group_map,
    pair_directories,
    read_image,
    to_float_255,
)


def describe_channels(path: Path) -> Dict[str, Any]:
    """Return shape, dtype, bit depth and per-channel percentiles for one image."""
    arr = read_image(path)
    arr_f, bit_depth = to_float_255(arr)
    info: Dict[str, Any] = {
        "shape": list(arr.shape),
        "dtype": str(arr.dtype),
        "bit_depth": bit_depth,
        "channel_p50": [],
        "channel_p99": [],
        "channel_max": [],
    }
    if arr_f.ndim == 2:
        channels = [arr_f]
    else:
        channels = [arr_f[:, :, c] for c in range(min(3, arr_f.shape[-1]))]
    for ch in channels:
        info["channel_p50"].append(round(float(np.percentile(ch, 50)), 1))
        info["channel_p99"].append(round(float(np.percentile(ch, 99)), 1))
        info["channel_max"].append(round(float(ch.max()), 1))
    return info


def scan(raw_dir: Path, timepoints: List[str], groups: List[str], group_map: Optional[Dict[str, str]]) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    for tp in timepoints:
        for raw_group in groups:
            group = canonical_group(raw_group, group_map)
            base = raw_dir / tp / raw_group
            pairs = pair_directories(base / "DAPI", base / "ACTIN")
            rows.append(
                {
                    "timepoint": tp,
                    "group": group,
                    "n_dapi": len(list((base / "DAPI").glob("*"))) if (base / "DAPI").is_dir() else 0,
                    "n_actin": len(list((base / "ACTIN").glob("*"))) if (base / "ACTIN").is_dir() else 0,
                    "n_pairs": len(pairs),
                    "pairs": [
                        {"dapi": d.name, "actin": a.name} for d, a in pairs
                    ],
                    "first_pair_dapi": describe_channels(pairs[0][0]) if pairs else None,
                    "first_pair_actin": describe_channels(pairs[0][1]) if pairs else None,
                }
            )
    return rows


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Pairing and bit-depth health check.")
    parser.add_argument("--raw-dir", type=Path, required=True, help="Root folder with <timepoint>/<group>/{DAPI,ACTIN}.")
    parser.add_argument("--timepoints", nargs="+", default=["2h", "6h"])
    parser.add_argument("--groups", nargs="+", default=list(CANONICAL_GROUPS))
    parser.add_argument("--group-map-json", type=Path, default=None,
                        help="Optional JSON mapping external folder labels onto M0/M1/M2/BLK.")
    parser.add_argument("--out-json", type=Path, default=None)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    group_map = load_group_map(args.group_map_json)
    rows = scan(args.raw_dir, args.timepoints, args.groups, group_map)
    ok = True
    for row in rows:
        flag = "OK" if row["n_pairs"] > 0 and row["n_dapi"] == row["n_actin"] else "WARN"
        if flag != "OK":
            ok = False
        print(f"[{flag}] {row['timepoint']} | {row['group']}: dapi={row['n_dapi']} actin={row['n_actin']} pairs={row['n_pairs']}")
        if row["first_pair_actin"]:
            a = row["first_pair_actin"]
            d = row["first_pair_dapi"]
            print(f"       first pair -> DAPI {d['shape']} {d['dtype']} | ACTIN {a['shape']} {a['dtype']} ({a['bit_depth']})")
    if args.out_json is not None:
        from common.io_utils import save_json

        save_json(args.out_json, rows)
        print(f"Report written to {args.out_json}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
