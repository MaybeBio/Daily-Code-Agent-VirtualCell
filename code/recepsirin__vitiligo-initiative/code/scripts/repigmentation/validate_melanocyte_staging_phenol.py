#!/usr/bin/env python3
"""Run Pre-Registration #19 (PREREG-MELANOCYTE-STAGING-PHENOL-2026-V1).

python scripts/repigmentation/validate_melanocyte_staging_phenol.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

from vitiligo.models.melanocyte_staging_phenol import (
    DEFAULT_GEO_DIR,
    DEFAULT_OUTPUT_JSON,
    run_melanocyte_staging_phenol_validation,
    write_validation_json,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--geo-dir", type=Path, default=DEFAULT_GEO_DIR)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT_JSON)
    args = parser.parse_args()

    result = run_melanocyte_staging_phenol_validation(geo_dir=args.geo_dir)
    out = write_validation_json(result, out_path=args.out)

    dec = result["decision"]
    m1a = result["arm_m_gse45226_staging"]["m1a_progenitor_activation"]
    m1b = result["arm_m_gse45226_staging"]["m1b_terminal_pigment_specificity"]
    c1 = result["arm_c_gse31641_phenol"]["c1_upr_stress_positive_control"]
    c2 = result["arm_c_gse31641_phenol"]["c2_mechanistic_comparison_vs_ifng"]

    print(f"Seal verified: {result['seal']['verified']} ({result['seal']['sealed_sha256'][:12]})")
    print(
        f"Arm M (GSE45226 Staging, n=24, scale={result['arm_m_gse45226_staging']['detected_scale']}): "
        f"{dec['arm_m_staging_verdict']} | "
        f"M1a Prog-ESC MCSC={m1a['delta_mcsc_prog_vs_esc']:+.3f} Early6={m1a['delta_early6_prog_vs_esc']:+.3f} "
        f"(p={m1a['gene_level_mcsc_wilcoxon_p']:.4g}) | "
        f"M1b Mat-Prog MEL_DIFF={m1b['delta_mel_mature_vs_prog']:+.3f} vs MCSC={m1b['delta_mcsc_mature_vs_prog']:+.3f} "
        f"(AUROC={m1b['mature_all_vs_prog_auroc']:.3f}, p={m1b['mature_all_vs_prog_p']:.4g}) | "
        f"S1PR1_neg={dec['arm_m_s1pr1_neg_pass']}"
    )
    print(
        f"Arm C (GSE31641 Phenols, n=7, scale={result['arm_c_gse31641_phenol']['detected_scale']}): "
        f"C1={dec['arm_c_upr_control_verdict']} "
        f"(UPR 4TBP={c1['upr_stress_8']['tbp_late_mean_lfc']:+.3f}, MBEH={c1['upr_stress_8']['mbeh_late_mean_lfc']:+.3f}, "
        f"r={c1['cross_agent_pearson_r']:+.3f}, p={c1['cross_agent_pearson_p']:.3e}) | "
        f"C2a={dec['arm_c_pde4b_verdict']} | C2b={dec['arm_c_ifn_verdict']} | "
        f"MEL_DIFF(4TBP/MBEH)={c2['mel_diff']['tbp_late_mean_lfc']:+.3f}/{c2['mel_diff']['mbeh_late_mean_lfc']:+.3f} | "
        f"MCSC={c2['mcsc_core']['tbp_late_mean_lfc']:+.3f}/{c2['mcsc_core']['mbeh_late_mean_lfc']:+.3f} | "
        f"S1PR1_neg={dec['arm_c_s1pr1_neg_pass']}"
    )
    print(f"Wrote {out} ({out.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
