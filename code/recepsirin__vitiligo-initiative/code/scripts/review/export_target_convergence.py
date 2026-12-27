#!/usr/bin/env python3
"""Generate docs/target-convergence-matrix.{json,md} deterministically.

Reads strictly from data/vitiligo.db, curation/mechanisms.json, and committed
validation JSON artifacts via ``vitiligo.reports.target_convergence``.
"""

from __future__ import annotations

import json
from pathlib import Path

from vitiligo.reports.target_convergence import (
    DEFAULT_ROOT,
    build_target_convergence_matrix,
    render_target_convergence_markdown,
)


def main(root: Path = DEFAULT_ROOT) -> None:
    matrix = build_target_convergence_matrix(root)
    json_out = root / "docs" / "target-convergence-matrix.json"
    md_out = root / "docs" / "target-convergence-matrix.md"

    json_out.write_text(
        json.dumps(matrix, indent=2, sort_keys=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    md_out.write_text(render_target_convergence_markdown(matrix), encoding="utf-8")

    s = matrix["summary"]
    print(
        f"Wrote {json_out.relative_to(root)} ({json_out.stat().st_size:,} bytes) and "
        f"{md_out.relative_to(root)} ({md_out.stat().st_size:,} bytes)"
    )
    print(
        f"Targets: {s['n_targets']} across {s['n_axes']} axes | "
        f"Validated: {s['n_clinically_validated']} | Repurposing: {s['n_clinical_repurposing']} | "
        f"White space: {s['n_white_space_targets']} ({s['n_zero_kg_drug_white_space']} zero-KG-drug) | "
        f"3-species: {s['n_three_species_conserved']} | GWAS-anchored: {s['n_gwas_anchored']}"
    )


if __name__ == "__main__":
    main()
