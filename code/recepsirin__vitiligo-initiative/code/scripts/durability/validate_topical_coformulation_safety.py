#!/usr/bin/env python3
"""Run Pre-Registered Seal #34: Topical Co-Formulation, Cutaneous ADME & openFDA Safety Audit."""

from __future__ import annotations

import argparse
import json

from vitiligo.models.topical_coformulation_safety import (
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    render_markdown_report,
    run_topical_coformulation_audit,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--refresh-apis",
        action="store_true",
        help="Re-query openFDA labels & FAERS instead of using local cache.",
    )
    args = parser.parse_args()

    result = run_topical_coformulation_audit(refresh_apis=args.refresh_apis)
    DEFAULT_OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    DEFAULT_OUT_JSON.write_text(
        json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    DEFAULT_OUT_MD.write_text(render_markdown_report(result), encoding="utf-8")

    s = result["summary"]
    print(f"Seal #34 ({result['protocol_id']}) — {s['gates_passed']}/{s['gates_total']} gates PASS")
    for k, v in s["gate_results"].items():
        print(f"  {k}: {'PASS' if v else 'FAIL'}")
    print(f"  F1 flux AUROC={s['f1_flux_auroc']} (p={s['f1_flux_mwu_p']:.4f})")
    print(
        f"  F2 RUX margin={s['f2_ruxolitinib_margin']}x | leads>=10x={s['f2_leads_clearing_10x']}"
    )
    print(
        f"  F3 PL/LS CPM: CES1={s['f3_pl_ls_ces1_cpm']} CES2={s['f3_pl_ls_ces2_cpm']} CYP3A4={s['f3_pl_ls_cyp3a4_cpm']}"
    )
    print(
        f"  F4 FAERS KIT flagged={s['f4_kit_controls_flagged']} | addon flagged={s['f4_addon_leads_flagged']}"
    )
    print(f"  F5 single-vehicle compatible={s['f5_single_vehicle_compatible_leads']}")
    print(f"Wrote {DEFAULT_OUT_JSON} and {DEFAULT_OUT_MD}")


if __name__ == "__main__":
    main()
