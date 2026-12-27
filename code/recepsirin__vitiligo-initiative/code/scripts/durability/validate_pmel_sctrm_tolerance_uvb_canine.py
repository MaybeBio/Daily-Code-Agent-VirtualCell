#!/usr/bin/env python3
"""Run Pre-Registration #23 (PREREG-PMEL-SCTRM-TOLERANCE-UVB-CANINE-2026-V1).

Verifies the SHA-256 pre-registration seal before evaluating:
  - Arm P: GSE171161 (5,727 single-cell MAV Pmel CD8+ T cells across Skin, LN, Lung, Liver)
  - Arm T: GSE171221 (Bulk RNA-seq of 3 WT tolerant vs 3 Dct-/- non-tolerant splenic Trp2 CD8+ T cells)
  - Arm S: GSE247694 (3 10x immune-enriched mouse dorsal skin scRNA-seq libraries: WTctrl, WTUV, RPUV)
  - Arm C: GSE154024 (3rd-species canine NanoString skin: 2 VKH + 1 Vitiligo vs 5 Healthy)

Writes ``docs/durability/data/pmel-sctrm-tolerance-uvb-canine-validation.json``.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from vitiligo.models.pmel_sctrm_tolerance_uvb_canine import (
    DEFAULT_GEO_DIR,
    DEFAULT_OUTPUT_JSON,
    run_pmel_sctrm_tolerance_uvb_canine_validation,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--geo-dir", type=Path, default=DEFAULT_GEO_DIR)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT_JSON)
    args = parser.parse_args()

    result = run_pmel_sctrm_tolerance_uvb_canine_validation(geo_dir=args.geo_dir)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    print(f"Wrote {args.out} ({args.out.stat().st_size:,} bytes)")
    print(f"Seal verified: {result['seal']['verified']} ({result['seal']['sealed_sha256'][:12]})")
    print(f"Total libraries/samples: {result['total_libraries_or_samples']}")
    for k, v in result["decision"].items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
