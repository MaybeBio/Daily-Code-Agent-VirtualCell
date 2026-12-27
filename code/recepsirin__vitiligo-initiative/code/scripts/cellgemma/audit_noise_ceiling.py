#!/usr/bin/env python3
"""Run and export the 5-cohort biological split-half noise-ceiling audit."""

from __future__ import annotations

import json
from pathlib import Path

from vitiligo.cellgemma.noise_ceiling import (
    DEFAULT_AUDIT_JSON,
    DEFAULT_AUDIT_MD,
    DEFAULT_ROOT,
    build_noise_ceiling_audit,
    render_noise_ceiling_markdown,
)


def main(root: Path = DEFAULT_ROOT) -> None:
    audit = build_noise_ceiling_audit(root)
    json_out = root / DEFAULT_AUDIT_JSON
    md_out = root / DEFAULT_AUDIT_MD

    json_out.write_text(
        json.dumps(audit, indent=2, sort_keys=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    md_out.write_text(render_noise_ceiling_markdown(audit), encoding="utf-8")

    s = audit["summary"]
    print(
        f"Wrote {json_out.relative_to(root)} ({json_out.stat().st_size:,} bytes) and "
        f"{md_out.relative_to(root)} ({md_out.stat().st_size:,} bytes)"
    )
    print(
        f"GSE272551 DEG ceilings: Crisa SB={s['gse272551_crisaborole_deg_ceiling_sb']}, "
        f"PF SB={s['gse272551_pf07038124_deg_ceiling_sb']} | "
        f"Max CellGemma % ceiling: Crisa={s['gse272551_max_cellgemma_crisa_pct_ceiling']}%, "
        f"PF={s['gse272551_max_cellgemma_pf_pct_ceiling']}%"
    )
    print(
        f"GSE129921 IFN r={s['gse129921_ifng_expr_r_tot']} | "
        f"GSE234070 IFN r={s['gse234070_ifng_expr_r_tot']} / siJAK1 r={s['gse234070_jak1_sirna_expr_r_tot']} / null={s['gse234070_vehicle_null_r_tot']} | "
        f"GSE203262 blister r={s['gse203262_suction_blister_ls_nl_r_tot']} | "
        f"GSE231794 blood r={s['gse231794_unstim_blood_pbmc_r_tot']}"
    )


if __name__ == "__main__":
    main()
