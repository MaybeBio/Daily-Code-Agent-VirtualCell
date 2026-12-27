#!/usr/bin/env python3
"""Run pre-registered AlphaFold Kinome vitiligo audit (PREREG #24, CC BY-NC 4.0).

Usage:
    python scripts/kinome/validate_alphafold_kinome.py
    python scripts/kinome/validate_alphafold_kinome.py --offline
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from vitiligo.kinome.alphafold_kinome import (
    render_kinome_markdown,
    run_alphafold_kinome_validation,
)

ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_JSON_OUT = ROOT / "docs" / "kinome" / "data" / "alphafold-kinome-vitiligo-validation.json"
DEFAULT_MD_OUT = ROOT / "docs" / "kinome" / "alphafold-kinome-vitiligo-result.md"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Require all AlphaFold Kinome responses to exist in local cache (no HTTP calls).",
    )
    parser.add_argument("--json-out", default=str(DEFAULT_JSON_OUT))
    parser.add_argument("--md-out", default=str(DEFAULT_MD_OUT))
    args = parser.parse_args()

    result = run_alphafold_kinome_validation(allow_network=not args.offline)
    json_path = Path(args.json_out)
    md_path = Path(args.md_out)
    json_path.parent.mkdir(parents=True, exist_ok=True)
    md_path.parent.mkdir(parents=True, exist_ok=True)

    json_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    md_path.write_text(render_kinome_markdown(result), encoding="utf-8")

    g1 = result["arm1_gate1_calibration"]
    g2 = result["arm2_gate2_proteome_conservation"]
    g3 = result["arm3_gate3_compartment_expression"]
    g4 = result["arm4_gate4_druggability_and_conflicts"]
    print(
        f"Gate 1: {g1['verdict']} ({g1['n_recovered_top15']}/{g1['n_primary_controls']} top-15, median rank {g1['median_best_canonical_rank']})"
    )
    print(
        f"Gate 2: {g2['verdict']} ({g2['n_conserved_substrate_kinase_pairs']} conserved pairs, OR={g2['conservation_odds_ratio']}, p={g2['conservation_fisher_p']:.2e})"
    )
    print(
        f"Gate 3: raw pruning {g3['raw_pruning_rate_pct']}% ({g3['n_raw_pruned_unexpressed']}/{g3['n_raw_human_substrate_kinase_pairs']}), conserved expressed={g3['n_conserved_expressed_pairs']}/{g3['n_conserved_pairs_total']}"
    )
    print(
        f"Gate 4: {g4['n_conserved_expressed_kinases']} conserved skin-expressed kinases ({g4['n_with_structured_kg_inhibitors']} with structured KG inhibitors)"
    )
    print(f"Wrote {json_path} and {md_path}")


if __name__ == "__main__":
    main()
