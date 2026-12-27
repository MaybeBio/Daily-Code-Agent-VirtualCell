#!/usr/bin/env python3
"""Run Pre-Registration #18 (PREREG-MULTI-CONTEXT-HUMAN-2026-V1) across 4 human cohorts.

python scripts/durability/validate_multi_context_human.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

from vitiligo.models.multi_context_human import (
    DEFAULT_GEO_DIR,
    DEFAULT_OUTPUT_JSON,
    run_multi_context_validation,
    write_validation_json,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--geo-dir", type=Path, default=DEFAULT_GEO_DIR)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT_JSON)
    args = parser.parse_args()

    result = run_multi_context_validation(geo_dir=args.geo_dir)
    out = write_validation_json(result, out_path=args.out)

    dec = result["decision"]
    a1 = result["arm_a_gse229557_tcr"]["a1_skin_vs_blood_compartmentalization"]
    a2 = result["arm_a_gse229557_tcr"]["a2_vitiligo_tumor_vs_blood_similarity"]
    a3 = result["arm_a_gse229557_tcr"]["a3_private_vs_public_repertoire"]
    b1 = result["arm_b_gse295344_neutrophils"]["b1_ifn_pdl1_positive_control"]
    b2 = result["arm_b_gse295344_neutrophils"]["b2_mechanism_crosstalk"]
    c1 = result["arm_c_gse188603_pig3v_hcq"]["c1_hcq_target_engagement"]
    c2 = result["arm_c_gse188603_pig3v_hcq"]["c2_vitiligo_melanocyte_modules"]
    d1 = result["arm_d_gse168325_n1_skin"]["d1_mature_melanocyte_control"]
    d2 = result["arm_d_gse168325_n1_skin"]["d2_mcsc_directional_corroboration"]
    d3 = result["arm_d_gse168325_n1_skin"]["d3_whole_skin_trm_s1pr1_diagnostic"]

    print(f"Seal verified: {result['seal']['verified']} ({result['seal']['sealed_sha256'][:12]})")
    print(
        f"Arm A (GSE229557 TCR, n=10): A1={dec['arm_a_tcr_compartment_verdict']} "
        f"(med enrich={a1['median_enrichment_top20']}x, {a1['n_patients_vit_gt_pbmc']}/10, p={a1['wilcoxon_p_one_sided']:.4g}) | "
        f"A2={dec['arm_a_tcr_similarity_verdict']} "
        f"(MH tum={a2['median_mh_vitiligo_tumor_mean']:.4f} vs pbmc={a2['median_mh_vitiligo_pbmc']:.4f}, p2={a2['wilcoxon_p_two_sided']:.4g}) | "
        f"A3={dec['arm_a_tcr_privacy_verdict']} (public={a3['n_public_clones_ge2_patients']}/{a3['n_unique_vitiligo_clones']} = {a3['public_clone_fraction']:.2%})"
    )
    print(
        f"Arm B (GSE295344 Neutrophils, n=3v3): B1={dec['arm_b_neutrophil_ifn_verdict']} "
        f"(IFN_JAK={b1['ifn_jak_mean_log2fc']:+.2f}, {b1['ifn_jak_n_sig_up_gt1']}/16 sig, CD274={b1['cd274']['log2fc'] if b1['cd274'] else None}) | "
        f"IL15={b2['il15_axis_induced']}, IL1B={b2['il1b_induced']}, PDE4B={b2['pde4b_induced']}, S1PR1_neg={b2['s1pr1_negative_control_pass']}"
    )
    print(
        f"Arm C (GSE188603 PIG3V HCQ, n=2v2): C1={c1['flag']} (mean={c1['mean_log2fc']:+.3f}) | "
        f"C2={dec['arm_c_hcq_verdict']} (MEL_DIFF={c2['mel_diff']['mean_log2fc']:+.3f}, "
        f"MCSC={c2['mcsc_core']['mean_log2fc']:+.3f}, IFN_JAK={c2['ifn_jak_module']['mean_log2fc']:+.3f})"
    )
    print(
        f"Arm D (GSE168325 n=1 Skin): {dec['arm_d_n1_skin_verdict']} "
        f"(scale={result['arm_d_gse168325_n1_skin']['detected_scale']}, "
        f"D1={d1['n_down_ls_lt_nl']}/5 mean={d1['mean_delta_log2']:+.3f}, "
        f"D2 dS_McSC={d2['delta_s_mcsc']:+.4f} {d2['n_mcsc_genes_down']}/12 down, "
        f"D3 S_TRM={d3['delta_s_trm']:+.4f} S1PR1={d3['s1pr1_nl_log2']}->{d3['s1pr1_ls_log2']})"
    )
    print(f"Wrote {out} ({out.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
