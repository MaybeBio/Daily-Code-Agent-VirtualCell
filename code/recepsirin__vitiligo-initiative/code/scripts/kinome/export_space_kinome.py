#!/usr/bin/env python3
"""Export compact, CC BY-NC 4.0 segregated Kinome summary JSON for the Hugging Face Space.

Reads only committed Seal #24, Seal #25, and Peer-Review Hardening JSON outputs and writes
``docs/kinome/data/kinome-space-summary.json`` for strict sync into
``exports/hf_space/kinome_audit_summary.json``.

License notice: Strictly segregated as CC BY-NC 4.0 (AlphaFold Kinome) / CC BY-SA 3.0
(ChEMBL 37) non-commercial research output; excluded from Apache-2.0 / CC BY 4.0 KG releases.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent.parent
SEAL24_JSON = ROOT / "docs" / "kinome" / "data" / "alphafold-kinome-vitiligo-validation.json"
SEAL25_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-chembl-repurposing-validation.json"
HARDENING_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-hardening-audit.json"
SEAL26_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-singlecell-spatial-validation.json"
CLINICAL_AE_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-clinical-safety-audit.json"
SEAL27_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-structure-genetics-escape-validation.json"
DEFAULT_OUT = ROOT / "docs" / "kinome" / "data" / "kinome-space-summary.json"

ASSAY_TIER_MAP: dict[str, tuple[str, str]] = {
    "BMS-582949": (
        "Tier 1A-1 (Topical Immune)",
        "Ph2 psoriasis/RA; 1 ext hit (MAPK11 7.2); test topical +/- 100 nM ruxolitinib on STAT1 pS727.",
    ),
    "LOSMAPIMOD": (
        "Tier 1A-2 (Topical Immune)",
        "Ph3; MAPK11/STK24/MAPKAPK2 <=10x (MK2 via p38alpha complex); test topical STAT1 pS727.",
    ),
    "ARRY-797": (
        "Tier 1A-3 (Topical Immune)",
        "Ph3; 0 ext hits <=10x (4.5 nM MAPK14); ultra-selective topical p38alpha comparator.",
    ),
    "PH-797804": (
        "Tier 1A Backup (Immune)",
        "Ph2; 0 ext hits <=10x (3.9 nM MAPK14); oral p38alpha class tachyphylaxis -> topical only.",
    ),
    "ACUMAPIMOD": (
        "Tier 1A Backup (Immune)",
        "Ph2; MoA-only p38alpha; confirm direct potency & skin permeation.",
    ),
    "DILMAPIMOD": (
        "Tier 1A Backup (Immune)",
        "Ph2; MoA-only p38alpha; oral COPD class caveat -> topical only.",
    ),
    "MW-150": (
        "Tier 1A Backup (Immune)",
        "Ph2; 0 ext hits <=10x; lower potency (pChEMBL 6.64) p38alpha backup.",
    ),
    "NEFLAMAPIMOD": (
        "Systemic Immune Comparator",
        "Ph2 oral MAPK14 (1 ext MAPK11 7.0); systemic reference against topical p38alpha leads.",
    ),
    "OFIRNOFLAST": (
        "Tier 1A-6 (NEK7 / PDE4B)",
        "Ph2 systemic NEK7/NLRP3 (0 ext <=10x); tests NEK7 regulation of melanocyte PDE4B / IL1B.",
    ),
    "BARDOXOLONE METHYL": (
        "Systemic Immune Comparator",
        "Ph3; ChEMBL lists NFE2L2 (INHIBITOR) — pharmacologically KEAP1 covalent inhibitor / NRF2 activator + IKBKB.",
    ),
    "NETARSUDIL": (
        "Tier 1B-1 (FDA Topical Regen)",
        "FDA-approved topical ROCK2/ROCK1 (0 ext <=10x); test melanocyte dendrite/adhesion & CTNNB1 sign.",
    ),
    "RIPASUDIL": (
        "Tier 1B-2 (Topical Regen)",
        "Ph3 / Japan-approved topical ROCK2/ROCK1 (0 ext <=10x; cLogP 1.75 comparator to netarsudil).",
    ),
    "VEROSUDIL": (
        "Tier 1B Backup (Topical Regen)",
        "Ph2 topical ROCK2 (pChEMBL 8.70, 0 ext <=10x); high-potency ROCK backup.",
    ),
    "FASUDIL": (
        "Tier 1B Backup (Regen)",
        "Approved (Japan); lower ROCK2 potency (6.80) with PKN3/CLK1 <=10x.",
    ),
    "INDIRUBIN": (
        "Tier 1B-3 (GSK3B Sign Test)",
        "Ph2 psoriasis; GSK3B 8.35 vs CDK2 8.5 off-target + purple/red dye staining caveat.",
    ),
    "TIDEGLUSIB": (
        "Tier 1B-4 (GSK3B Sign Test)",
        "Ph2 non-ATP-competitive GSK3B (0 ext <=10x); Open Targets flags carcinogenicity/mitochondria -> pulsed topical only.",
    ),
    "SOTRASTAURIN": (
        "Tier 2-1 (Dual-Axis Conflict)",
        "Ph2 psoriasis/uveitis; co-engages T-cell PRKCQ (9.0) + JAK1 228S (0 aa) vs CTNNB1 conflict -> Stage 1 MEL_DIFF gate.",
    ),
    "RUBOXISTAURIN": (
        "Tier 2-2 (PKCbeta/PRKCQ Immune-Biased)",
        "Ph3; Seal #26 proves PRKCB (0.9% Mel, 6.4x T/Mel) & PRKCQ (0.0% Mel) spare melanocytes -> predicted wider Stage 1 safety window vs sotrastaurin.",
    ),
    "SAR-407899 FREE BASE": (
        "Broad Polypharmacology",
        "Ph2 PRKG1/ROCK2 with 7 external kinases <=10x (PKN2, CDC42BPA, AAK1) + dual-axis conflict.",
    ),
    "DECERNOTINIB": (
        "Demoted (External JAK3)",
        "Demoted out of Ser/Thr tier: primary curated target is JAK3 (pChEMBL 8.6 vs PRKCD 7.2).",
    ),
    "TANZISERTIB": (
        "Demoted (External JNK1/2/3)",
        "Demoted out of Ser/Thr tier: primary curated targets are MAPK8/9/10 (pChEMBL 8.2 vs GAK 6.8).",
    ),
    "VX-702": (
        "Demoted (Kinobeads Caution)",
        "Demoted by mechanical rule: Kinobeads MAPKAPK2 (9.5, p38alpha-MK2 co-complex pulldown) + ALK (8.7) / MYLK (8.5).",
    ),
}


def build_kinome_space_summary() -> dict[str, Any]:
    """Build deterministic compact Space payload from committed Seal #24/#25/Hardening JSONs."""
    d24 = json.loads(SEAL24_JSON.read_text(encoding="utf-8"))
    d25 = json.loads(SEAL25_JSON.read_text(encoding="utf-8"))
    dh = json.loads(HARDENING_JSON.read_text(encoding="utf-8"))
    d26 = json.loads(SEAL26_JSON.read_text(encoding="utf-8"))
    dae = json.loads(CLINICAL_AE_JSON.read_text(encoding="utf-8"))
    d27 = json.loads(SEAL27_JSON.read_text(encoding="utf-8"))
    ae_by_drug = {r["pref_name"]: r for r in dae["drug_safety_profiles"]}
    ae_sum = dae["summary"]
    s27_a1 = d27["arm1_gate_sg1_3d_structure_and_modres"]
    s27_a2 = d27["arm2_gate_sg2_human_genetics_and_mgi"]
    s27_a3 = d27["arm3_gate_sg3_jak1_escape_and_105_biopsies"]
    s27_gen = {r["kinase_symbol"]: r for r in s27_a2["all_50_kinase_genetics"]}
    s27_esc = {r["kinase_symbol"]: r for r in s27_a3["all_50_kinase_escape_and_border"]}

    g1 = d24["arm1_gate1_calibration"]
    g2 = d24["arm2_gate2_proteome_conservation"]
    g3 = d24["arm3_gate3_compartment_expression"]
    r1 = d25["arm1_gate_r1_clinical_inventory"]
    r2 = d25["arm2_gate_r2_safety_topical_novelty"]
    r3 = d25["arm3_gate_r3_polypharmacology_selectivity"]
    r4 = d25["arm4_gate_r4_assay_cascade_and_safety"]
    sc = dh["check1_full_proteome_selectivity"]["classification_counts"]
    p50 = dh["check2_human_mouse_residue_homology"]["primary_ge_050"]
    s25 = dh["check2_human_mouse_residue_homology"]["sensitivity_ge_025"]
    tp50 = dh["check3_residue_topology_and_ectokinase"]["primary_ge_050"]
    ts25 = dh["check3_residue_topology_and_ectokinase"]["sensitivity_ge_025"]
    sb = dh["check4_kinase_self_assignment"]

    drug_meta = {d["molecule_chembl_id"]: d for d in d25["all_non_oncology_viable_drugs"]}
    leads: list[dict[str, Any]] = []
    for row in dh["check1_full_proteome_selectivity"]["drug_profiles"]:
        dm = drug_meta.get(row["molecule_chembl_id"], {})
        td = dm.get("topical_details") or {}
        sd = dm.get("safety_details") or {}
        tier, watchpoint = ASSAY_TIER_MAP.get(
            row["pref_name"],
            ("Candidate", "; ".join(row.get("clinical_caveats") or [])),
        )
        ext_hits = [
            f"{x['target_label']} ({x['pchembl']:.1f})"
            for x in (row.get("top_external_coengaged_10x") or [])[:4]
        ]
        ae_row = ae_by_drug.get(row["pref_name"])
        ae_counts = (ae_row or {}).get("active_ae_event_counts") or {}
        pk = row["seal25_peak_kinase"]
        gk = s27_gen.get(pk) or {}
        ek = s27_esc.get(pk) or {}
        leads.append(
            {
                "pref_name": row["pref_name"],
                "molecule_chembl_id": row["molecule_chembl_id"],
                "max_phase": row["max_phase"],
                "seal25_selectivity_class": row["seal25_selectivity_class"],
                "full_proteome_selectivity_class": row["full_proteome_selectivity_class"],
                "seal25_topical_class": row["seal25_topical_class"],
                "mw": td.get("mw"),
                "alogp": td.get("alogp"),
                "psa": td.get("psa"),
                "strict_zero_oncology_verified": bool(sd.get("strict_zero_oncology_verified")),
                "seal25_peak_kinase": pk,
                "seal25_peak_pchembl": row["seal25_peak_pchembl"],
                "n_external_coengaged_within_10x": row["n_external_coengaged_within_10x"],
                "external_curated_moas": row["external_curated_moas"],
                "top_external_coengaged_summary": ", ".join(ext_hits) if ext_hits else "None (0)",
                "assay_tier": tier,
                "watchpoint": watchpoint,
                "ctgov_posted_trials": (ae_row or {}).get("n_posted_ctgov_trials"),
                "ctgov_active_n": (ae_row or {}).get("active_at_risk"),
                "ctgov_active_sae_pct": (ae_row or {}).get("active_sae_rate_pct"),
                "ctgov_control_sae_pct": (ae_row or {}).get("control_sae_rate_pct"),
                "ctgov_lft_events": ae_counts.get("hepatic_lft_elevation"),
                "ctgov_pigment_events": ae_counts.get("pigmentation_or_vitiligo"),
                "ctgov_non_ocular_rash_events": ae_counts.get("cutaneous_rash_dermatitis"),
                "ctgov_oncology_trials": (ae_row or {}).get("n_oncology_trials"),
                "ctgov_safety_flags": (ae_row or {}).get("safety_flags") or [],
                "target_lof_loeuf": gk.get("lof_loeuf"),
                "target_mgi_lethal": gk.get("mgi_lethal"),
                "target_jak1_kd_pct_retained": ek.get("gse234070_jak1_kd_pct_retained"),
                "target_pl_median_cpm": ek.get("gse311770_pl_median_cpm"),
            }
        )

    flagged = ts25.get("inaccessible_or_flagged_edges") or []
    flagged_summary = (
        f"{flagged[0]['substrate']} {flagged[0]['matched_human_site']} "
        f"({flagged[0]['kinase_symbol']}, {flagged[0]['human_topology_domain']})"
        if flagged
        else "None"
    )

    return {
        "schema_version": "1.0.0",
        "title": "AlphaFold Kinome x ChEMBL 37 Pre-Registered Vitiligo Signaling Audit (Seals #24-#25)",
        "produced_by": "scripts/kinome/export_space_kinome.py",
        "license": {
            "tag": "CC BY-NC 4.0 / CC BY-SA 3.0",
            "non_commercial_only": True,
            "excluded_from_apache_kg": True,
            "causal_ladder_rung": "< perturbation_in_vitro",
            "notice": (
                "Upstream kinase-substrate predictions derive from EMBL-EBI / Google DeepMind "
                "AlphaFold Kinome (CC BY-NC 4.0, non-commercial research only) and clinical "
                "pharmacology from ChEMBL 37 (CC BY-SA 3.0) & Open Targets 26.09. Strictly "
                "segregated from Apache-2.0 / CC BY 4.0 Knowledge Graph & Zenodo downloads."
            ),
        },
        "assets": {
            "figure_svg": "fig_kinome_signaling_and_repurposing.svg",
            "figure_seal26_svg": "fig_kinome_singlecell_spatial.svg",
            "figure_seal27_svg": "fig_kinome_structure_genetics_escape.svg",
            "hf_dataset_url": "https://huggingface.co/datasets/vitiligo-initiative/vitiligo-alphafold-kinome-audit",
            "protocol_url": "https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/kinome/kinome-preclinical-assay-cascade.md",
            "hardening_report_url": "https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/kinome/kinome-hardening-audit.md",
            "seal26_report_url": "https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/kinome/kinome-singlecell-spatial-result.md",
            "seal27_report_url": "https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/kinome/kinome-structure-genetics-escape-result.md",
            "clinical_safety_report_url": "https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/kinome/kinome-clinical-safety-audit.md",
        },
        "headline": {
            "seal24_verdict": f"{g1['verdict']} / {g2['verdict']}",
            "seal25_verdict": f"{r1['verdict']} / {r2['verdict']} / {r3['verdict']}",
            "gate1_top15": g1["n_recovered_top15"],
            "gate1_total": 12,
            "gate1_median_rank": g1["median_best_canonical_rank"],
            "gate1_wilcoxon_p": g1["wilcoxon_percentile_gt_05_p"],
            "gate1_tyr_top5": len(g1["scope_guard"]["tyrosine_kinases_in_top5"]),
            "primary_conserved_pairs": p50["n_conserved_pairs"],
            "primary_exact_0aa": p50["n_exact_homologous_residue"],
            "primary_accessible": tp50["n_accessible_or_ectokinase"],
            "primary_or": g2["conservation_odds_ratio"],
            "primary_fisher_p": g2["conservation_fisher_p"],
            "primary_non_skin_pruned": g3["n_conserved_pruned_pairs"],
            "sensitivity_conserved_pairs": s25["n_conserved_pairs"],
            "sensitivity_exact_0aa": s25["n_exact_homologous_residue"],
            "sensitivity_exact_pct": s25["pct_exact_homologous"],
            "sensitivity_accessible": ts25["n_accessible_or_ectokinase"],
            "sensitivity_accessible_pct": ts25["pct_accessible_or_ectokinase"],
            "sensitivity_flagged": len(flagged),
            "sensitivity_flagged_edge": flagged_summary,
            "kinases_with_phase2": r1["n_kinases_with_phase2_inhibitor"],
            "kinases_total": r1["n_locked_kinases"],
            "kg_expansion_fold": r1["expansion_vs_local_kg_fold"],
            "distinct_phase2_inhibitors": r1["n_distinct_phase2_inhibitors"],
            "oncology_excluded": r2["n_oncology_only_excluded"],
            "withdrawn_excluded": r2["n_withdrawn_disqualified"],
            "novel_topical_candidates": r2["n_viable_topical_novel_candidates"],
            "ot_chemical_probe_kinases": r4["n_kinases_with_high_quality_probes"],
            "whole_proteome_audited": dh["check1_full_proteome_selectivity"]["n_drugs_audited"],
            "whole_proteome_on_target": sc["ON_TARGET_SELECTIVE_LEAD"],
            "whole_proteome_broad": sc["ON_TARGET_BROAD_POLYPHARMACOLOGY"],
            "whole_proteome_demoted": sc["EXTERNAL_PRIMARY_TARGET_REPURPOSING"],
            "self_assignment_verdict": sb["verdict"],
            "self_assignment_in_catalog": sb["n_locked_substrates_in_af_kinome_catalog"],
            "self_assignment_locked_substrates": sb["n_locked_substrates_audited"],
            "self_assignment_tyr_kinases": sb["n_protein_kinase_substrates"],
            "seal26_sc_cells_qc": d26["cohorts"]["pooled_singlecell"]["n_cells_qc"],
            "seal26_visium_bins": d26["cohorts"]["GSE326094_visium_hd"]["n_bins_8um"],
            "seal26_sc1_endo_pct": d26["arm1_gate_sc1_vascular_control"][
                "gse298871_endothelial_share_pct"
            ],
            "seal26_sc1_visium_ratio": d26["arm1_gate_sc1_vascular_control"][
                "gse326094_spatial_vascular_vs_epidermis"
            ]["ratio_a_over_b"],
            "seal26_sc2_leads_validated": d26["arm2_gate_sc2_edge_coresidency"][
                "n_val_kinome_lead_pairs_validated"
            ],
            "seal26_sc2_leads_total": d26["arm2_gate_sc2_edge_coresidency"][
                "n_val_kinome_lead_pairs_total"
            ],
            "seal26_sc2_bulk_reclassified": d26["arm2_gate_sc2_edge_coresidency"][
                "n_bulk_skin_edges_reclassified_by_sc"
            ],
            "seal26_sc3_prkcq_tcell_restricted": d26["arm3_gate_sc3_drug_target_safety"][
                "sc3a_prkcq_tcell_restricted"
            ],
            "seal26_sc3_prkcb_tcell_restricted": d26["arm3_gate_sc3_drug_target_safety"][
                "sc3a_prkcb_tcell_restricted"
            ],
            "seal26_sc3_tier1a_ls_pass": d26["arm3_gate_sc3_drug_target_safety"][
                "sc3b_n_tier1a_pass_80pct"
            ],
            "seal26_sc4_regen_epi_over_vasc": d26["arm4_gate_sc4_spatial_localization"][
                "pooled_regenerative_epi_vs_vasc"
            ]["ratio_a_over_b"],
            "clinical_ae_leads_with_results": ae_sum["n_leads_with_posted_ctgov_ae"],
            "clinical_ae_leads_total": ae_sum["n_leads_audited"],
            "clinical_ae_unique_trials": ae_sum["unique_posted_trials_audited"],
            "clinical_ae_active_n": ae_sum["total_active_participants_at_risk"],
            "clinical_ae_control_n": ae_sum["total_control_participants_at_risk"],
            "clinical_ae_active_pigment_events": ae_sum[
                "total_active_pigmentation_or_vitiligo_events"
            ],
            "clinical_ae_control_pigment_events": ae_sum[
                "total_control_pigmentation_or_vitiligo_events"
            ],
            "seal27_pred_median_rsa": s27_a1["median_predicted_rsa"],
            "seal27_bg_median_rsa": s27_a1["median_background_rsa"],
            "seal27_modres_or": s27_a1["uniprot_mod_res_enrichment"]["odds_ratio"],
            "seal27_buried_kills": s27_a1["n_buried_folded_core_all"],
            "seal27_total_sites": s27_a1["n_unique_predicted_sites"],
            "seal27_t1b_constrained": s27_a2["tier1b_constrained_count"],
            "seal27_t1b_total": s27_a2["tier1b_total"],
            "seal27_t1b_median_loeuf": s27_a2["tier1b_median_loeuf"],
            "seal27_t1a_escape_persist": s27_a3["tier1a_persistent_count"],
            "seal27_t1a_total": s27_a3["tier1a_total"],
            "seal27_border_expr": s27_a3["val_kinome_border_ls_expressed_count"],
            "seal27_val_total": s27_a3["val_kinome_total"],
        },
        "zero_onc_leads": leads,
        "assay_cascade_stages": [
            {
                "stage": "Stage 1 — Primary Human Melanocytes (NHEM)",
                "cohort_analog": "GSE129921 (n >= 3 donors)",
                "go_gate": "Tier 1A: >=50% STAT1 pS727 or PDE4B/CXCL10 drop + >=30% MEL_DIFF rescue at <=1 uM; Tier 1B: >=+0.50 log2 MCSC_CORE/MEL_DIFF without ISG_INNATE_12.",
                "kill_gate": "Viability <85% at 1 uM OR >0.50 log2 basal MEL_DIFF/MITF drop.",
            },
            {
                "stage": "Stage 2 — Ex Vivo Full-Thickness Human Skin Explants",
                "cohort_analog": "GSE234070 (n >= 4 donors)",
                "go_gate": "Tier 1A + 100 nM ruxolitinib boosts IFN_JAK_MODULE reversal by >=+25 pp & cuts unreversed IL1B/PDE4B/LAMC2 by >=40% (p < 0.05).",
                "kill_gate": "Epidermal necrosis/acantholysis, SOX10+ basal melanocyte loss, OR >2x IL1B/CXCL8 phenolic stress induction.",
            },
            {
                "stage": "Stage 3 — Human Skin CD8+ TRM Co-Culture",
                "cohort_analog": "GSE176487 / GSE182301",
                "go_gate": "Tier 2 (sotrastaurin/ruboxistaurin): >=50% IL-15/IL-7 TRM IFNG/GZMB suppression at >=5x melanocyte therapeutic index.",
                "kill_gate": "Pan-cell toxicity OR therapeutic index <3x vs Stage 1 MEL_DIFF.",
            },
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default=str(DEFAULT_OUT))
    args = parser.parse_args()
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    payload = build_kinome_space_summary()
    out_path.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"Wrote {out_path} ({len(payload['zero_onc_leads'])} leads, "
        f"{payload['headline']['whole_proteome_on_target']}/"
        f"{payload['headline']['whole_proteome_audited']} on-target)"
    )


if __name__ == "__main__":
    main()
