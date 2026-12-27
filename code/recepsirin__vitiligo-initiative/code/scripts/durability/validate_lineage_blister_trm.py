#!/usr/bin/env python3
"""Run Pre-Registration #20 (PREREG-LINEAGE-BLISTER-TRM-SPECIFICITY-2026-V1).

Verifies the SHA-256 pre-registration seal before evaluating:
  - Arm L: GSE45223 (36 human hESC -> DSi / NC / BE lineage timecourse)
  - Arm P: GSE182301 (38 human suction-blister Olink proteomics samples)
  - Arm T: GSE169237 (32 FACS-sorted Pmel CD8+ T-cell bulk RNA-seq samples across 8 organs)

Writes ``docs/durability/data/lineage-blister-trm-specificity-validation.json``.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from vitiligo.models.lineage_blister_trm import (
    DEFAULT_GEO_DIR,
    DEFAULT_OUTPUT_JSON,
    run_lineage_blister_trm_validation,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--geo-dir", type=Path, default=DEFAULT_GEO_DIR)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT_JSON)
    args = parser.parse_args()

    result = run_lineage_blister_trm_validation(geo_dir=args.geo_dir)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    dec = result["decision"]
    print(f"Wrote {args.out} ({args.out.stat().st_size:,} bytes)")
    print(f"Seal verified: {result['seal']['verified']} ({result['seal']['sealed_sha256'][:12]})")
    for k, v in dec.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
