#!/usr/bin/env python3
"""Run Seal #26: Single-cell & 8 um spatial co-residency audit of AlphaFold Kinome edges.

Usage:
    python scripts/kinome/validate_kinome_singlecell_spatial.py
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from vitiligo.kinome.singlecell_spatial_coresidency import (
    render_coresidency_markdown,
    run_kinome_singlecell_spatial_audit,
)

ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_JSON_OUT = ROOT / "docs" / "kinome" / "data" / "kinome-singlecell-spatial-validation.json"
DEFAULT_MD_OUT = ROOT / "docs" / "kinome" / "kinome-singlecell-spatial-result.md"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--json-out", default=str(DEFAULT_JSON_OUT))
    parser.add_argument("--md-out", default=str(DEFAULT_MD_OUT))
    args = parser.parse_args()

    res = run_kinome_singlecell_spatial_audit()
    json_path = Path(args.json_out)
    md_path = Path(args.md_out)
    json_path.parent.mkdir(parents=True, exist_ok=True)
    md_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(
        json.dumps(res, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    md_path.write_text(render_coresidency_markdown(res), encoding="utf-8")

    a1 = res["arm1_gate_sc1_vascular_control"]
    a2 = res["arm2_gate_sc2_edge_coresidency"]
    a3 = res["arm3_gate_sc3_drug_target_safety"]
    a4 = res["arm4_gate_sc4_spatial_localization"]
    print(
        f"Seal #26 ({res['preregistration_id']}, sha256={res['preregistration_sha256'][:12]}...):"
    )
    print(
        f"  Arm 1 (SC1 Vascular Control): {a1['verdict']} "
        f"(Endo={a1['gse298871_endothelial_share_pct']}%, T+Mel={a1['gse298871_tcell_plus_melanocyte_share_pct']}%, "
        f"Visium ratio={a1['gse326094_spatial_vascular_vs_epidermis']['ratio_a_over_b']}x)"
    )
    print(
        f"  Arm 2 (SC2 Edge Co-Residency): {a2['verdict']} "
        f"(VAL leads={a2['n_val_kinome_lead_pairs_validated']}/{a2['n_val_kinome_lead_pairs_total']}, "
        f"111 edges={a2['classification_counts']}, bulk reclassified={a2['n_bulk_skin_edges_reclassified_by_sc']})"
    )
    print(
        f"  Arm 3 (SC3 Safety & LS): {a3['sc3a_verdict']} / {a3['sc3b_verdict']} "
        f"(PRKCQ T-restricted={a3['sc3a_prkcq_tcell_restricted']}, PRKCB T-restricted={a3['sc3a_prkcb_tcell_restricted']}, "
        f"Tier1A LS>=80%={a3['sc3b_n_tier1a_pass_80pct']}/4)"
    )
    print(
        f"  Arm 4 (SC4 Visium HD Spatial): {a4['verdict']} "
        f"(Regen epi/vasc={a4['pooled_regenerative_epi_vs_vasc']['ratio_a_over_b']}x, "
        f"mw_p={a4['pooled_regenerative_epi_vs_vasc']['mw_p_greater']:.2e}, "
        f"block_p={a4['pooled_regenerative_epi_vs_vasc']['block_wilcoxon_p_greater']:.2e})"
    )
    print(f"Wrote {json_path} and {md_path}")


if __name__ == "__main__":
    main()
