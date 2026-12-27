#!/usr/bin/env python3
"""Build docs/cellgemma-hardened-stats.json from committed CellGemma benchmark outputs."""

from __future__ import annotations

import json
from pathlib import Path

from vitiligo.cellgemma.hardened_stats import build_cellgemma_hardened_stats

ROOT = Path(__file__).resolve().parent.parent.parent
OUT_JSON = ROOT / "docs" / "cellgemma-hardened-stats.json"


def main() -> None:
    payload = build_cellgemma_hardened_stats(root=ROOT)
    OUT_JSON.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    cyt = payload["cytokine_calibration_hardened"]
    p43 = cyt["parse_prereg_4v3_ifn_jak"]
    d43 = cyt["dong_prereg_4v3_ifn_jak"]
    pool = cyt["pooled_parse_dong_zscore_8v6_ifn_jak"]
    exp16 = cyt["expanded_parse_10_drivers_vs_6_controls_ifn_jak"]
    print(f"Wrote {OUT_JSON} ({OUT_JSON.stat().st_size:,} bytes)")
    print(
        f"  parse 4v3: AUROC={p43['auroc']} g={p43['hedges_g']:+.2f} "
        f"gap={p43['non_overlap_gap_oriented']:+.4f} perm_p={p43['exact_perm_p_auroc_one_sided']:.4f} "
        f"(floor={p43['exact_perm_floor_one_sided']:.4f})"
    )
    print(
        f"  dong  4v3: AUROC={d43['auroc']} g={d43['hedges_g']:+.2f} "
        f"gap={d43['non_overlap_gap_oriented']:+.4f} perm_p={d43['exact_perm_p_auroc_one_sided']:.4f}"
    )
    print(
        f"  pooled 8v6: AUROC={pool['auroc']} g={pool['hedges_g']:+.2f} "
        f"perm_p={pool['exact_perm_p_auroc_one_sided']:.6f} (floor={pool['exact_perm_floor_one_sided']:.6f})"
    )
    print(
        f"  expanded 10v6: AUROC={exp16['auroc']} g={exp16['hedges_g']:+.2f} "
        f"perm_p={exp16['exact_perm_p_auroc_one_sided']:.6f} (floor={exp16['exact_perm_floor_one_sided']:.6f})"
    )


if __name__ == "__main__":
    main()
