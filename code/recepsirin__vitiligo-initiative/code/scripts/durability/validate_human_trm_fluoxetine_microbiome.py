#!/usr/bin/env python3
"""Run Pre-Registration #22 (PREREG-HUMAN-TRM-SCRNA-FLUOXETINE-MICROBIOME-2026-V1).

Verifies the SHA-256 pre-registration seal before evaluating:
  - Arm H: GSE176487 (Human PT649 4-tissue sorted T-cell 10x scRNA-seq + paired scTCR-seq)
  - Arm F: GSE344141 (2026 mouse dorsal skin RPT + topical fluoxetine vs NB-UVB, n=12)
  - Arm G: GSE273242 (Mouse tail skin vitiligo 9v9 + gut ABX 6v9 + hippuric acid 5v3, n=38)
  - Arm E: GSE53147 (Mouse ear-skin vitiligo Illumina microarrays, 3v3, n=6)

Writes ``docs/durability/data/human-trm-fluoxetine-microbiome-validation.json``.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from vitiligo.models.human_trm_fluoxetine_microbiome import (
    DEFAULT_GEO_DIR,
    DEFAULT_OUTPUT_JSON,
    run_human_trm_fluoxetine_microbiome_validation,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--geo-dir", type=Path, default=DEFAULT_GEO_DIR)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT_JSON)
    args = parser.parse_args()

    result = run_human_trm_fluoxetine_microbiome_validation(geo_dir=args.geo_dir)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    print(f"Wrote {args.out} ({args.out.stat().st_size:,} bytes)")
    print(f"Seal verified: {result['seal']['verified']} ({result['seal']['sealed_sha256'][:12]})")
    print(f"Total samples/libraries: {result['total_samples']}")
    for k, v in result["decision"].items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
