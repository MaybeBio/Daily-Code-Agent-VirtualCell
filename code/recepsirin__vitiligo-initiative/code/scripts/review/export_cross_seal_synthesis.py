#!/usr/bin/env python3
"""Generate docs/cross-seal-evidence-synthesis.{json,md} deterministically.

Reads strictly from committed validation JSON artifacts and SHA-256 seals via
``vitiligo.reports.cross_seal_synthesis``.
"""

from __future__ import annotations

import json
from pathlib import Path

from vitiligo.reports.cross_seal_synthesis import (
    DEFAULT_ROOT,
    build_cross_seal_synthesis,
    render_cross_seal_markdown,
)


def main(root: Path = DEFAULT_ROOT) -> None:
    synthesis = build_cross_seal_synthesis(root)
    json_out = root / "docs" / "cross-seal-evidence-synthesis.json"
    md_out = root / "docs" / "cross-seal-evidence-synthesis.md"

    json_out.write_text(json.dumps(synthesis, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    md_out.write_text(render_cross_seal_markdown(synthesis), encoding="utf-8")

    cc = synthesis["corpus_completion"]
    print(
        f"Wrote {json_out.relative_to(root)} ({json_out.stat().st_size:,} bytes) and "
        f"{md_out.relative_to(root)} ({md_out.stat().st_size:,} bytes)"
    )
    print(
        f"Seals: {synthesis['preregistration_seals']['verified']}/{synthesis['preregistration_seals']['total']} | "
        f"Audited GEOs: {cc['n_total_audited_viable_geos']} + {cc['n_excluded_or_wrapper_geos']} excluded/wrapper = "
        f"{cc['n_total_corpus_geos_accounted']} | S1PR1 contexts: {len(synthesis['s1pr1_16_context_ledger'])}"
    )


if __name__ == "__main__":
    main()
