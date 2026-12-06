#!/usr/bin/env python3
"""Step 1: Download and verify all POMA public benchmark datasets under `data/raw/`.

Examples:
    python scripts/01_download_datasets.py
    python scripts/01_download_datasets.py --skip-native-2m
    python scripts/01_download_datasets.py --only tdc_admet,pmo,gdpa1,aintibody,mtlmpo_2026
    python scripts/01_download_datasets.py --verify-only
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.data.download import ALL_DATASET_KEYS, download_all, verify_datasets


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download and verify all POMA public benchmark datasets locally under data/raw/."
    )
    parser.add_argument(
        "--only",
        type=str,
        default=None,
        help=f"Comma-separated subset of datasets to fetch. Valid keys: {', '.join(ALL_DATASET_KEYS)}.",
    )
    parser.add_argument(
        "--skip-native-2m",
        action="store_true",
        help="Skip downloading the 578 MB 2M-sequence native repertoire zips from Bashour et al. (2024).",
    )
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="Only inspect local dataset availability without downloading.",
    )
    args = parser.parse_args()

    if not args.verify_only:
        only_set = {k.strip() for k in args.only.split(",") if k.strip()} if args.only else None
        download_all(include_full_native_2m=not args.skip_native_2m, only=only_set)

    status = verify_datasets()
    print("\nDataset verification summary (data/raw/):")
    all_public_ok = True
    for key, (ok, info) in status.items():
        tag = "OK     " if ok else ("OPTIONAL" if key == "abrank" else "MISSING")
        print(f"  [{tag}] {key:14s} -> {info}")
        if not ok and key != "abrank":
            all_public_ok = False
    if not all_public_ok and args.verify_only:
        sys.exit(1)


if __name__ == "__main__":
    main()
