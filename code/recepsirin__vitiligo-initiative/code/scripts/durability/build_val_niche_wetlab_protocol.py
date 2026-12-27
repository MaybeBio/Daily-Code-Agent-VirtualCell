#!/usr/bin/env python3
"""Build empirically powered ex-vivo wet-lab validation package (VAL-NICHE-2026-V1).

Generates:
  - docs/durability/data/val-niche-wetlab-power.json
  - docs/durability/val-niche-wetlab-protocol.md
"""

from __future__ import annotations

import json
from pathlib import Path

from vitiligo.models.wetlab_validation_design import (
    DEFAULT_OUTPUT_JSON,
    DEFAULT_OUTPUT_MD,
    DEFAULT_ROOT,
    build_val_niche_wetlab_package,
    render_val_niche_protocol_markdown,
)


def main(root: Path = DEFAULT_ROOT) -> None:
    pkg = build_val_niche_wetlab_package(root=root)
    json_path = root / DEFAULT_OUTPUT_JSON
    md_path = root / DEFAULT_OUTPUT_MD
    json_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(
        json.dumps(pkg, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    md_path.write_text(render_val_niche_protocol_markdown(pkg), encoding="utf-8")
    s = pkg["summary"]
    print(f"Wrote {json_path.relative_to(root)} ({json_path.stat().st_size:,} bytes)")
    print(f"Wrote {md_path.relative_to(root)} ({md_path.stat().st_size:,} bytes)")
    print(
        f"Summary: endpoints={s['n_endpoints_calibrated']}, qualified_leads={s['n_qualified_leads']}, "
        f"explant IFN_JAK SD={s['explant_ifn_jak_sd_log2']} vs CXCL9 SD={s['explant_cxcl9_sd_log2']} "
        f"({s['explant_composite_sd_reduction_ratio']}x), "
        f"melanocyte TROPHIC_5g SD={s['melanocyte_trophic5_sd_log2']} "
        f"(N={s['melanocyte_n_30pct_tox_paired_alpha01']} @ alpha=0.01)"
    )


if __name__ == "__main__":
    main()
