#!/usr/bin/env python3
"""Run Pre-Registration #21 (PREREG-MITF-NICHE-UVB-VITILIGO-2026-V1).

Verifies the SHA-256 pre-registration seal before evaluating:
  - Arm M: GSE102271 (6 FACS-sorted mouse hair-follicle McSCs: 3 WT vs 3 Mitf^{mi-vga9/+})
  - Arm D: GSE180647 (9 vitiligo skin immune subsets: 3 CD8+, 3 CD11c+CD11b-, 3 CD11c+CD11b+)
  - Arm U: GSE247532 (16 telogen dorsal skin samples: 4F+4M 3x UVB vs 4F+4M control)
  - Arm V: GSE302067 (7 hairless hk14SCF/HRM skin samples: 4 control vs 3 vitiligo weeks 7-12)

Writes ``docs/repigmentation/data/mitf-niche-uvb-vitiligo-validation.json``.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from vitiligo.models.mitf_niche_uvb_vitiligo import (
    DEFAULT_GEO_DIR,
    DEFAULT_OUTPUT_JSON,
    run_mitf_niche_uvb_vitiligo_validation,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--geo-dir", type=Path, default=DEFAULT_GEO_DIR)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT_JSON)
    args = parser.parse_args()

    result = run_mitf_niche_uvb_vitiligo_validation(geo_dir=args.geo_dir)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    print(f"Wrote {args.out} ({args.out.stat().st_size:,} bytes)")
    print(f"Seal verified: {result['seal']['verified']} ({result['seal']['sealed_sha256'][:12]})")
    print(f"Total samples: {result['total_samples']}")
    for k, v in result["decision"].items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
