#!/usr/bin/env python3
"""Run pre-registered ChEMBL 37 + Open Targets 26.09 kinome repurposing audit (Seal #25).

Usage:
    python scripts/kinome/validate_kinome_repurposing.py
    python scripts/kinome/validate_kinome_repurposing.py --offline
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from vitiligo.kinome.chembl_repurposing import (
    render_repurposing_markdown,
    run_kinome_repurposing_validation,
)

ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_JSON_OUT = ROOT / "docs" / "kinome" / "data" / "kinome-chembl-repurposing-validation.json"
DEFAULT_MD_OUT = ROOT / "docs" / "kinome" / "kinome-chembl-repurposing-result.md"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Require all ChEMBL/OpenTargets data to exist in local cache (no HTTP calls).",
    )
    parser.add_argument("--json-out", default=str(DEFAULT_JSON_OUT))
    parser.add_argument("--md-out", default=str(DEFAULT_MD_OUT))
    args = parser.parse_args()

    result = run_kinome_repurposing_validation(allow_network=not args.offline)
    json_path = Path(args.json_out)
    md_path = Path(args.md_out)
    json_path.parent.mkdir(parents=True, exist_ok=True)
    md_path.parent.mkdir(parents=True, exist_ok=True)

    json_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    md_path.write_text(render_repurposing_markdown(result), encoding="utf-8")

    r1 = result["arm1_gate_r1_clinical_inventory"]
    r2 = result["arm2_gate_r2_safety_topical_novelty"]
    r3 = result["arm3_gate_r3_polypharmacology_selectivity"]
    print(
        f"Gate R1: {r1['verdict']} ({r1['n_kinases_with_phase2_inhibitor']}/50 kinases, "
        f"{r1['n_distinct_phase2_inhibitors']} Ph>=2 inhibitors)"
    )
    print(
        f"Gate R2: {r2['verdict']} ({r2['n_non_oncology_derm_viable']} non-oncology viable, "
        f"{r2['n_viable_topical_novel_candidates']} novel topical, "
        f"{r2['n_oncology_only_excluded']} oncology-only excluded)"
    )
    print(
        f"Gate R3: {r3['verdict']} ({r3['n_clean_immune_topical_novel']} clean immune, "
        f"{r3['n_clean_regen_topical_novel']} clean regen, "
        f"reclass={r3['peak_immune_conflict_reclassification_pct']}%)"
    )
    print(f"Wrote {json_path} and {md_path}")


if __name__ == "__main__":
    main()
