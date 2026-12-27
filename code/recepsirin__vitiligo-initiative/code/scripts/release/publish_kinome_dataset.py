#!/usr/bin/env python3
"""Build and publish the CC BY-NC 4.0 AlphaFold Kinome vitiligo audit dataset on Hugging Face.

Strictly segregated from our Apache-2.0 (`vitiligo-initiative/vitiligo-cellgemma-benchmark`) and
CC BY 4.0 (`vitiligo-initiative/vitiligo-knowledge-graph`) datasets to honor EMBL-EBI / Google DeepMind's
CC BY-NC 4.0 non-commercial license on AlphaFold Kinome and ChEMBL 37's CC BY-SA 3.0 terms.

Usage:
    python scripts/release/publish_kinome_dataset.py           # dry build into exports/hf_kinome_audit/
    python scripts/release/publish_kinome_dataset.py --push    # build and push to Hugging Face Hub
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_OUT_DIR = ROOT / "exports" / "hf_kinome_audit"
DEFAULT_REPO_ID = "vitiligo-initiative/vitiligo-alphafold-kinome-audit"

SEAL24_JSON = ROOT / "docs" / "kinome" / "data" / "alphafold-kinome-vitiligo-validation.json"
SEAL25_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-chembl-repurposing-validation.json"
HARDENING_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-hardening-audit.json"
SEAL26_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-singlecell-spatial-validation.json"
CLINICAL_AE_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-clinical-safety-audit.json"
SEAL27_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-structure-genetics-escape-validation.json"
FIGURE_SVG = ROOT / "docs" / "kinome" / "figures" / "fig_kinome_signaling_and_repurposing.svg"
FIGURE_SEAL26_SVG = ROOT / "docs" / "kinome" / "figures" / "fig_kinome_singlecell_spatial.svg"
FIGURE_SEAL27_SVG = (
    ROOT / "docs" / "kinome" / "figures" / "fig_kinome_structure_genetics_escape.svg"
)


def _write_jsonl(path: Path, rows: list[dict[str, Any]]) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for row in rows:
            fh.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n")
    return len(rows)


def build_kinome_dataset(out_dir: Path = DEFAULT_OUT_DIR) -> dict[str, int]:
    """Assemble all 9 viewer-ready JSONL configs, raw JSONs, SVG figures, and README."""
    d24 = json.loads(SEAL24_JSON.read_text(encoding="utf-8"))
    d25 = json.loads(SEAL25_JSON.read_text(encoding="utf-8"))
    dh = json.loads(HARDENING_JSON.read_text(encoding="utf-8"))
    d26 = json.loads(SEAL26_JSON.read_text(encoding="utf-8"))
    dae = json.loads(CLINICAL_AE_JSON.read_text(encoding="utf-8"))
    d27 = json.loads(SEAL27_JSON.read_text(encoding="utf-8"))

    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. gate1_calibration_controls (16 rows: 12 primary + 4 exploratory)
    g1 = d24["arm1_gate1_calibration"]
    g1_rows: list[dict[str, Any]] = []
    for is_prim, items in ((True, g1["primary_controls"]), (False, g1["exploratory_controls"])):
        for c in items:
            g1_rows.append(
                {
                    "control_id": c["control_id"],
                    "control_group": "primary_locked" if is_prim else "exploratory_literature",
                    "substrate": c["substrate"],
                    "human_uniprot": c["human_uniprot"],
                    "site": c["site"],
                    "canonical_kinases": ", ".join(c["canonical_kinases"]),
                    "biological_role": c["biological_role"],
                    "present_in_af_kinome": bool(c["present_in_af_kinome"]),
                    "site_confidence": c["site_confidence"],
                    "confidence_classification": c["confidence_classification"] or "",
                    "n_kinases_ranked": int(c["n_kinases_ranked"]),
                    "best_canonical_rank": c["best_canonical_rank"],
                    "best_canonical_kinase": c["best_canonical_kinase"] or "",
                    "best_canonical_score": c["best_canonical_score"],
                    "within_site_percentile": c["within_site_percentile"],
                    "in_top_15": bool(c["in_top_15"]),
                    "top3_predicted": ", ".join(
                        f"{t['kinase_symbol']} ({t['score']:.2f})" for t in c["top5_predicted"][:3]
                    ),
                }
            )

    # 2. conserved_kinome_edges (112 rows combining Seal #24 + exact Needleman-Wunsch homology)
    prim_keys = {
        (e["substrate"], e["kinase_symbol"])
        for e in d24["arm2_gate2_proteome_conservation"]["conserved_edges"]
    }
    sens_g3 = d24["exploratory_calibrated_sensitivity_025"]["compartment_expression"]
    expr_lookup: dict[tuple[str, str], tuple[bool, dict[str, Any]]] = {}
    for e in sens_g3["conserved_expressed_edges"]:
        expr_lookup[(e["substrate"], e["kinase_symbol"])] = (True, e.get("expression") or {})
    for e in sens_g3["conserved_pruned_edges"]:
        expr_lookup[(e["substrate"], e["kinase_symbol"])] = (False, e.get("expression") or {})

    hom_lookup = {
        (r["substrate"], r["kinase_symbol"]): r
        for r in dh["check2_human_mouse_residue_homology"]["sensitivity_ge_025"]["pair_rows"]
    }
    topo_lookup = {
        (r["substrate"], r["kinase_symbol"]): r
        for r in dh["check3_residue_topology_and_ectokinase"]["sensitivity_ge_025"]["pair_rows"]
    }
    edge_rows: list[dict[str, Any]] = []
    for e in d24["exploratory_calibrated_sensitivity_025"]["proteome_conservation"][
        "conserved_edges"
    ]:
        key = (e["substrate"], e["kinase_symbol"])
        expressed, ep = expr_lookup.get(key, (False, {}))
        hr = hom_lookup.get(key, {})
        tr = topo_lookup.get(key, {})
        edge_rows.append(
            {
                "substrate": e["substrate"],
                "axis": e["axis"],
                "compartment": e["compartment"],
                "is_zero_kg_whitespace": bool(e["is_zero_kg_whitespace"]),
                "kinase_symbol": e["kinase_symbol"],
                "kinase_accession": e["kinase_accession"],
                "kinase_group": e.get("kinase_group") or "",
                "kinase_family": e.get("kinase_family") or "",
                "in_primary_ge_050": key in prim_keys,
                "human_best_site": e["human_best_site"],
                "human_best_score": float(e["human_best_score"]),
                "mouse_best_site": e["mouse_best_site"],
                "mouse_best_score": float(e["mouse_best_score"]),
                "expressed_in_human_compartment": expressed,
                "gse129921_mel_mean_tpm": float(ep.get("gse129921_mel_mean_tpm") or 0.0),
                "gse234070_explant_mean_tpm": float(ep.get("gse234070_explant_mean_tpm") or 0.0),
                "gse311770_median_cpm": float(ep.get("gse311770_median_cpm") or 0.0),
                "ortholog_identity_pct": hr.get("ortholog_identity_pct"),
                "homology_status": hr.get("homology_status") or "",
                "aligned_residue_delta": hr.get("aligned_residue_delta"),
                "matched_human_site": hr.get("matched_human_site") or e["human_best_site"],
                "matched_mouse_site": hr.get("matched_mouse_site") or e["mouse_best_site"],
                "human_topology_domain": tr.get("human_topology_domain") or "",
                "mouse_topology_domain": tr.get("mouse_topology_domain") or "",
                "topology_verdict": tr.get("topology_verdict") or "",
            }
        )

    # 3. zero_onc_drug_selectivity (22 rows: 19 Zero-Onc topical + 3 systemic comparators)
    drug_meta = {d["molecule_chembl_id"]: d for d in d25["all_non_oncology_viable_drugs"]}
    sel_rows: list[dict[str, Any]] = []
    for r in dh["check1_full_proteome_selectivity"]["drug_profiles"]:
        dm = drug_meta.get(r["molecule_chembl_id"], {})
        td = dm.get("topical_details") or {}
        sd = dm.get("safety_details") or {}
        sel_rows.append(
            {
                "pref_name": r["pref_name"],
                "molecule_chembl_id": r["molecule_chembl_id"],
                "max_phase": float(r["max_phase"]),
                "seal25_selectivity_class": r["seal25_selectivity_class"],
                "full_proteome_selectivity_class": r["full_proteome_selectivity_class"],
                "seal25_topical_class": r["seal25_topical_class"],
                "mw": td.get("mw"),
                "alogp": td.get("alogp"),
                "psa": td.get("psa"),
                "strict_zero_oncology_verified": bool(sd.get("strict_zero_oncology_verified")),
                "black_box_warning": bool(sd.get("black_box_warning")),
                "seal25_peak_kinase": r["seal25_peak_kinase"],
                "seal25_peak_pchembl": r["seal25_peak_pchembl"],
                "global_peak_pchembl": r["global_peak_pchembl"],
                "n_external_coengaged_within_10x": int(r["n_external_coengaged_within_10x"]),
                "external_curated_moas": ", ".join(r["external_curated_moas"]),
                "top_external_coengaged_10x": ", ".join(
                    f"{x['target_label']} ({x['pchembl']:.1f})"
                    for x in r["top_external_coengaged_10x"]
                ),
                "non_oncology_indications": ", ".join(
                    sd.get("sample_non_oncology_indications") or []
                ),
                "clinical_caveats": " | ".join(r["clinical_caveats"]),
            }
        )

    # 4. priority_kinase_dossier (50 rows)
    k_rows: list[dict[str, Any]] = []
    for k in d25["arm4_gate_r4_assay_cascade_and_safety"]["per_kinase_dossier"]:
        k_rows.append(
            {
                "kinase_symbol": k["kinase_symbol"],
                "kinase_accession": k["kinase_accession"],
                "kinase_family": k["kinase_family"],
                "target_chembl_id": k["target_chembl_id"] or "",
                "ensembl_id": k["ensembl_id"] or "",
                "seal24_triage_class": k["seal24_triage_class"],
                "immune_barrier_substrates": ", ".join(k["immune_barrier_substrates"]),
                "regenerative_tolerance_substrates": ", ".join(
                    k["regenerative_tolerance_substrates"]
                ),
                "other_substrates": ", ".join(k["other_substrates"]),
                "n_phase2_inhibitors_all": int(k["n_phase2_inhibitors_all"]),
                "n_phase2_inhibitors_non_oncology": int(k["n_phase2_inhibitors_non_oncology"]),
                "top_non_oncology_inhibitors": ", ".join(
                    d["pref_name"] for d in k["top_non_oncology_inhibitors"][:4]
                ),
                "n_high_quality_chemical_probes": int(k["n_high_quality_chemical_probes"]),
                "high_quality_chemical_probes": ", ".join(
                    p["probe_id"] for p in k["high_quality_chemical_probes"][:4]
                ),
                "ot_small_molecule_tractable": bool(k["ot_small_molecule_tractable"]),
                "ot_safety_liabilities": ", ".join(k["ot_safety_liabilities"][:5]),
            }
        )

    # 5. singlecell_spatial_coresidency (111 accessible edges from Seal #26)
    sc_rows: list[dict[str, Any]] = []
    for r in d26["arm2_gate_sc2_edge_coresidency"]["all_111_accessible_edges"]:
        sc_rows.append(
            {
                "substrate": r["substrate"],
                "kinase_symbol": r["kinase_symbol"],
                "compartment": r["compartment"],
                "in_primary_ge_050": bool(r["in_primary_ge_050"]),
                "passed_seal24_bulk_skin": bool(r["passed_seal24_bulk_skin"]),
                "matched_human_site": r["matched_human_site"],
                "homology_status": r["homology_status"],
                "total_dual_cells_pooled": int(r["total_dual_cells_pooled"]),
                "total_dual_gse298871": int(r["total_dual_gse298871"]),
                "total_dual_gse203262": int(r["total_dual_gse203262"]),
                "n_dual_target_compartment": int(r["n_dual_target_compartment"]),
                "n_dual_stromal_endo_fibro": int(r["n_dual_stromal_endo_fibro"]),
                "n_dual_melanocyte": int(r["n_dual_melanocyte"]),
                "n_dual_t_cell": int(r["n_dual_t_cell"]),
                "n_dual_myeloid": int(r["n_dual_myeloid"]),
                "n_dual_keratinocyte": int(r["n_dual_keratinocyte"]),
                "kinase_target_pct_cells": float(r["kinase_target_pct_cells"]),
                "kinase_target_cp10k": float(r["kinase_target_cp10k"]),
                "kinase_stromal_cp10k": float(r["kinase_stromal_cp10k"]),
                "sc_coresidency_class": r["sc_coresidency_class"],
                "sc_sub_reason": r["sc_sub_reason"],
            }
        )

    # 6. clinical_trial_ae_safety (18 on-target Zero-Onc / systemic leads)
    ae_rows: list[dict[str, Any]] = []
    for r in dae["drug_safety_profiles"]:
        act_ae = r["active_ae_event_counts"]
        ctrl_ae = r["control_ae_event_counts"]
        ae_rows.append(
            {
                "pref_name": r["pref_name"],
                "peak_kinase": r["peak_kinase"],
                "seal25_axis": r["seal25_axis"],
                "n_posted_ctgov_trials": int(r["n_posted_ctgov_trials"]),
                "n_oncology_trials": int(r["n_oncology_trials"]),
                "sample_nct_ids": ", ".join(r["sample_nct_ids"]),
                "top_indications": ", ".join(r["top_indications"]),
                "active_at_risk": int(r["active_at_risk"]),
                "active_sae_affected": int(r["active_sae_affected"]),
                "active_sae_rate_pct": r["active_sae_rate_pct"],
                "active_deaths": int(r["active_deaths"]),
                "control_at_risk": int(r["control_at_risk"]),
                "control_sae_affected": int(r["control_sae_affected"]),
                "control_sae_rate_pct": r["control_sae_rate_pct"],
                "control_deaths": int(r["control_deaths"]),
                "active_pigmentation_or_vitiligo": int(act_ae["pigmentation_or_vitiligo"]),
                "control_pigmentation_or_vitiligo": int(ctrl_ae["pigmentation_or_vitiligo"]),
                "active_non_ocular_rash_dermatitis": int(act_ae["cutaneous_rash_dermatitis"]),
                "active_ocular_local_tolerability": int(act_ae["ocular_local_tolerability"]),
                "active_hepatic_lft_elevation": int(act_ae["hepatic_lft_elevation"]),
                "active_serious_infection_sae": int(act_ae["serious_infection_sae"]),
                "active_cardiac_or_fluid_sae": int(act_ae["cardiac_or_fluid_sae"]),
                "active_malignancy_sae": int(act_ae["malignancy_sae"]),
                "safety_flags": ", ".join(r["safety_flags"]),
            }
        )

    # 7. site_3d_accessibility (42 unique predicted conserved human sites from Seal #27)
    s27_a1 = d27["arm1_gate_sg1_3d_structure_and_modres"]
    s27_a2 = d27["arm2_gate_sg2_human_genetics_and_mgi"]
    s27_a3 = d27["arm3_gate_sg3_jak1_escape_and_105_biopsies"]
    site3d_rows: list[dict[str, Any]] = [
        {
            "substrate": r["substrate"],
            "uniprot": r["uniprot"],
            "site": r["site"],
            "position": int(r["position"]),
            "kinases": ", ".join(r["kinases"]),
            "in_primary_ge_050": bool(r["in_primary_ge_050"]),
            "rsa": float(r["rsa"]),
            "asa": float(r["asa"]),
            "plddt": float(r["plddt"]),
            "accessibility_3d_class": r["accessibility_3d_class"],
            "is_known_uniprot_phosphosite": bool(r["is_known_uniprot_phosphosite"]),
            "uniprot_mod_res": r["uniprot_mod_res"],
        }
        for r in s27_a1["all_predicted_site_3d_rows"]
    ]

    # 8. structure_genetics_escape_14 (14 integrated VAL-KINOME-2026-V1 target kinases)
    sge14_rows: list[dict[str, Any]] = [
        {
            "kinase_symbol": r["kinase_symbol"],
            "val_tier": r["val_tier"],
            "lead_3d_min_rsa": r["lead_3d_min_rsa"],
            "lead_3d_n_buried": int(r["lead_3d_n_buried"]),
            "lead_3d_any_uniprot_mod_res": bool(r["lead_3d_any_uniprot_mod_res"]),
            "sc_melanocyte_pct": r["sc_melanocyte_pct"],
            "sc_t_cell_pct": r["sc_t_cell_pct"],
            "jak1_kd_pct_retained": float(r["jak1_kd_pct_retained"]),
            "jak1_escape_class": r["jak1_escape_class"],
            "gse311770_pl_median_cpm": float(r["gse311770_pl_median_cpm"]),
            "gse311770_ls_median_cpm": float(r["gse311770_ls_median_cpm"]),
            "lof_loeuf": r["lof_loeuf"],
            "mgi_lethal": bool(r["mgi_lethal"]),
            "mgi_immune_skin": bool(r["mgi_immune_skin"]),
            "mgi_pigmentation": bool(r["mgi_pigmentation"]),
            "on_target_leads": ", ".join(r["on_target_leads"]),
            "total_ctgov_active_n": int(r["total_ctgov_active_n"]),
            "caution_flags": ", ".join(r["caution_flags"]) if r["caution_flags"] else "CLEAR",
        }
        for r in d27["arm4_integrated_14_kinase_scorecard"]
    ]

    # 9. audit_summary_gates (20 rows)
    ae_sum = dae["summary"]
    a1_26 = d26["arm1_gate_sc1_vascular_control"]
    a2_26 = d26["arm2_gate_sc2_edge_coresidency"]
    a3_26 = d26["arm3_gate_sc3_drug_target_safety"]
    a4_26 = d26["arm4_gate_sc4_spatial_localization"]
    g2 = d24["arm2_gate2_proteome_conservation"]
    g3 = d24["arm3_gate3_compartment_expression"]
    r1 = d25["arm1_gate_r1_clinical_inventory"]
    r2 = d25["arm2_gate_r2_safety_topical_novelty"]
    r3 = d25["arm3_gate_r3_polypharmacology_selectivity"]
    sc = dh["check1_full_proteome_selectivity"]["classification_counts"]
    p50 = dh["check2_human_mouse_residue_homology"]["primary_ge_050"]
    s25 = dh["check2_human_mouse_residue_homology"]["sensitivity_ge_025"]
    tp50 = dh["check3_residue_topology_and_ectokinase"]["primary_ge_050"]
    ts25 = dh["check3_residue_topology_and_ectokinase"]["sensitivity_ge_025"]
    sb = dh["check4_kinase_self_assignment"]
    summary_rows = [
        {
            "seal": "Seal #24",
            "gate": "Arm 1 — Gate 1 Calibration (K1a/K1b/K1c)",
            "verdict": g1["verdict"],
            "metric": f"{g1['n_recovered_top15']}/12 top-15 (median rank {g1['median_best_canonical_rank']}, Wilcoxon p={g1['wilcoxon_percentile_gt_05_p']:.5f}, 0 Tyr)",
        },
        {
            "seal": "Seal #24",
            "gate": "Arm 2 — Human-Mouse Conservation (K2, >=0.50)",
            "verdict": g2["verdict"],
            "metric": f"{g2['n_conserved_substrate_kinase_pairs']} conserved pairs (OR={g2['conservation_odds_ratio']}, Fisher p={g2['conservation_fisher_p']:.2e})",
        },
        {
            "seal": "Seal #24",
            "gate": "Arm 3 — Compartment Expression Pruning (K3)",
            "verdict": "ATLAS_FILTER_APPLIED",
            "metric": f"Pruned {g3['n_conserved_pruned_pairs']}/{g3['n_conserved_pairs_total']} primary conserved non-skin kinases (retinal GRK1 0.63, testis GRK4 0.55/0.57)",
        },
        {
            "seal": "Seal #25",
            "gate": "Arm 1 — Clinical Pharmacology Gap (R1)",
            "verdict": r1["verdict"],
            "metric": f"{r1['n_kinases_with_phase2_inhibitor']}/50 kinases ({r1['expansion_vs_local_kg_fold']}x local KG) with {r1['n_distinct_phase2_inhibitors']} Ph>=2 inhibitors",
        },
        {
            "seal": "Seal #25",
            "gate": "Arm 2 — Safety, Topical & Novelty (R2)",
            "verdict": r2["verdict"],
            "metric": f"{r2['n_oncology_only_excluded']} oncology-only excluded; {r2['n_viable_topical_novel_candidates']} novel topical candidates",
        },
        {
            "seal": "Seal #25",
            "gate": "Arm 3 — 50-Kinase Selectivity (R3)",
            "verdict": r3["verdict"],
            "metric": f"{r3['n_clean_immune_strict_zero_oncology']} strict Zero-Onc clean immune, {r3['n_clean_regen_strict_zero_oncology']} clean regen; {r3['peak_immune_conflict_reclassification_pct']}% peak-immune reclassified",
        },
        {
            "seal": "Hardening",
            "gate": "Check 1 — Full-Proteome ChEMBL 37 Selectivity",
            "verdict": "EXTERNAL_TARGETS_FILTERED",
            "metric": f"{sc['ON_TARGET_SELECTIVE_LEAD']}/22 on-target leads; demoted decernotinib (JAK3), tanzisertib (JNK), VX-702",
        },
        {
            "seal": "Hardening",
            "gate": "Check 2 — Exact Human-Mouse Residue Alignment",
            "verdict": "PRIMARY_100PCT_EXACT_WS_FAILED",
            "metric": f"Primary >=0.50: {p50['n_exact_homologous_residue']}/{p50['n_conserved_pairs']} (100%) exact 0 aa; Sens >=0.25: {s25['n_exact_homologous_residue']}/{s25['n_conserved_pairs']} ({s25['pct_exact_homologous']}%); 0/5 white-space bridges (ITGA6 592T extracellular)",
        },
        {
            "seal": "Hardening",
            "gate": "Check 3 — Automated UniProtKB Residue Topology & Ectokinase Gate",
            "verdict": "PRIMARY_100PCT_ACCESSIBLE_ITGA6_KILLED",
            "metric": f"Primary >=0.50: {tp50['n_accessible_or_ectokinase']}/{tp50['n_conserved_pairs']} ({tp50['pct_accessible_or_ectokinase']}%) accessible; Sens >=0.25: {ts25['n_accessible_or_ectokinase']}/{ts25['n_conserved_pairs']} ({ts25['pct_accessible_or_ectokinase']}%) accessible across 36 orthologs; solely flags ITGA6 592T (Extracellular 24-1050)",
        },
        {
            "seal": "Hardening",
            "gate": "Check 4 — Kinase Self-Assignment Bias Audit",
            "verdict": sb["verdict"],
            "metric": f"{sb['n_locked_substrates_in_af_kinome_catalog']}/{sb['n_locked_substrates_audited']} locked substrates in AF-Kinome Ser/Thr catalog; {sb['n_self_assignment_top1']} top-1 and {sb['n_self_assignment_any_rank']} any-rank self-hits across 5 Tyr-kinase substrates (JAK1/2/3/TYK2/KIT)",
        },
        {
            "seal": "Seal #26",
            "gate": "Arm 1 — Single-Cell & 8 um Spatial Vascular Control (SC1)",
            "verdict": a1_26["verdict"],
            "metric": f"GSE298871 S1PR1-GRK2/5/6: {a1_26['gse298871_endothelial_share_pct']}% Endothelial vs {a1_26['gse298871_tcell_plus_melanocyte_share_pct']}% T+Mel; GSE326094 {a1_26['gse326094_spatial_vascular_vs_epidermis']['ratio_a_over_b']}x vascular/epidermis",
        },
        {
            "seal": "Seal #26",
            "gate": "Arm 2 — Single-Cell Co-Residency Across 111 Accessible Edges (SC2)",
            "verdict": a2_26["verdict"],
            "metric": f"{a2_26['n_val_kinome_lead_pairs_validated']}/{a2_26['n_val_kinome_lead_pairs_total']} VAL-KINOME leads co-resident; {a2_26['n_bulk_skin_edges_reclassified_by_sc']} bulk-skin edges reclassified across 43,635 human skin cells",
        },
        {
            "seal": "Seal #26",
            "gate": "Arm 3 — PKC Isoform Melanocyte Safety Split & LS Persistence (SC3)",
            "verdict": f"{a3_26['sc3a_verdict']} / {a3_26['sc3b_verdict']}",
            "metric": f"PRKCQ (0.0% Mel) & PRKCB (0.9% Mel, 6.4x T/Mel) immune-restricted vs PRKCA/PRKCD/PRKD1 in Mel; {a3_26['sc3b_n_tier1a_pass_80pct']}/4 Tier 1A kinases detected in 11/11 LS biopsies",
        },
        {
            "seal": "Seal #26",
            "gate": "Arm 4 — Intact 8 um Visium HD Spatial Epidermal Enrichment (SC4)",
            "verdict": a4_26["verdict"],
            "metric": f"Regen CTNNB1/SOX9-(CSNK1/GSK3B/ROCK) {a4_26['pooled_regenerative_epi_vs_vasc']['ratio_a_over_b']}x epidermis/vascular (MW p={a4_26['pooled_regenerative_epi_vs_vasc']['mw_p_greater']:.2e}, 256 um block p={a4_26['pooled_regenerative_epi_vs_vasc']['block_wilcoxon_p_greater']:.4f})",
        },
        {
            "seal": "Clinical AE",
            "gate": "ClinicalTrials.gov v2 Posted AE Safety Audit (18 On-Target Leads)",
            "verdict": "HUMAN_SAFETY_DENOMINATORS_AUDITED",
            "metric": f"{ae_sum['n_leads_with_posted_ctgov_ae']}/{ae_sum['n_leads_audited']} leads across {ae_sum['unique_posted_trials_audited']} unique trials ({ae_sum['total_active_participants_at_risk']:,} active vs {ae_sum['total_control_participants_at_risk']:,} ctrl; {ae_sum['total_active_pigmentation_or_vitiligo_events']} active vs {ae_sum['total_control_pigmentation_or_vitiligo_events']} ctrl pigment; topical ROCKi 0 LFT/0 pigment; sotrastaurin NCT01801358 uveal-melanoma MEK-combo caveat)",
        },
        {
            "seal": "Seal #27",
            "gate": "Arm 1a — 3D AFDB v6 Shrake-Rupley RSA & pLDDT Exposure (SG1a)",
            "verdict": s27_a1["sg1a_verdict"],
            "metric": f"Med RSA {s27_a1['median_predicted_rsa']} vs {s27_a1['median_background_rsa']} bg (p={s27_a1['rsa_mw_p_greater']:.2e}); JAK1 228S exposed (0.361); buried kills: CTNNB1 179S (0.000) & IL1B 133S (0.018)",
        },
        {
            "seal": "Seal #27",
            "gate": "Arm 1b — UniProtKB MOD_RES Experimental Phosphosite Enrichment (SG1b)",
            "verdict": s27_a1["sg1b_verdict"],
            "metric": f"{s27_a1['uniprot_mod_res_enrichment']['predicted_known']}/{s27_a1['n_unique_predicted_sites']} known vs {s27_a1['uniprot_mod_res_enrichment']['background_known']}/{s27_a1['n_background_intracellular_ser_thr']} bg (OR={s27_a1['uniprot_mod_res_enrichment']['odds_ratio']}, p={s27_a1['uniprot_mod_res_enrichment']['fisher_p']:.2e})",
        },
        {
            "seal": "Seal #27",
            "gate": "Arm 2 — gnomAD LOEUF & MGI/IMPC Mammalian KO Stratification (SG2a/b)",
            "verdict": f"{s27_a2['sg2a_verdict']} / {s27_a2['sg2b_verdict']}",
            "metric": f"5/6 Tier 1B constrained (med LOEUF {s27_a2['tier1b_median_loeuf']}) -> topical mandatory; SG2b honest miss 8/14 MGI imm/skin (threshold 9); PRKCD ALPS 0.90 favors ruboxistaurin",
        },
        {
            "seal": "Seal #27",
            "gate": "Arm 3a — Causal JAK1-siRNA Escape Persistence in Human Skin (GSE234070, SG3a)",
            "verdict": s27_a3["sg3a_verdict"],
            "metric": f"JAK1 KD {s27_a3['jak1_positive_knockdown_control']['pct_retained']}% retained (-1.59 log2, p=0.0286); 4/4 Tier 1A escape JAK1 KD (94.5-114.6%); 0/51 kinases collapse",
        },
        {
            "seal": "Seal #27",
            "gate": "Arm 3b — 105-Biopsy Active Perilesional & Lesional Expression (GSE311770, SG3b)",
            "verdict": s27_a3["sg3b_verdict"],
            "metric": "12/14 VAL targets >=5 CPM in PL & LS (ROCK1 +0.34 p<1e-4 & ROCK2 +0.21 p=0.0066 up in PL vs HC; IKBKE & PRKCQ drop out in shallow 1mm bulk)",
        },
    ]

    counts = {
        "audit_summary_gates": _write_jsonl(
            out_dir / "data" / "audit_summary_gates.jsonl", summary_rows
        ),
        "gate1_calibration_controls": _write_jsonl(
            out_dir / "data" / "gate1_calibration_controls.jsonl", g1_rows
        ),
        "conserved_kinome_edges": _write_jsonl(
            out_dir / "data" / "conserved_kinome_edges.jsonl", edge_rows
        ),
        "singlecell_spatial_coresidency": _write_jsonl(
            out_dir / "data" / "singlecell_spatial_coresidency.jsonl", sc_rows
        ),
        "site_3d_accessibility": _write_jsonl(
            out_dir / "data" / "site_3d_accessibility.jsonl", site3d_rows
        ),
        "structure_genetics_escape_14": _write_jsonl(
            out_dir / "data" / "structure_genetics_escape_14.jsonl", sge14_rows
        ),
        "zero_onc_drug_selectivity": _write_jsonl(
            out_dir / "data" / "zero_onc_drug_selectivity.jsonl", sel_rows
        ),
        "clinical_trial_ae_safety": _write_jsonl(
            out_dir / "data" / "clinical_trial_ae_safety.jsonl", ae_rows
        ),
        "priority_kinase_dossier": _write_jsonl(
            out_dir / "data" / "priority_kinase_dossier.jsonl", k_rows
        ),
    }

    # Copy raw structured JSONs & 3-panel SVG assets
    raw_dir = out_dir / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)
    for src in (
        SEAL24_JSON,
        SEAL25_JSON,
        HARDENING_JSON,
        SEAL26_JSON,
        CLINICAL_AE_JSON,
        SEAL27_JSON,
    ):
        shutil.copy2(src, raw_dir / src.name)
    assets_dir = out_dir / "assets"
    assets_dir.mkdir(parents=True, exist_ok=True)
    for fig in (FIGURE_SVG, FIGURE_SEAL26_SVG, FIGURE_SEAL27_SVG):
        shutil.copy2(fig, assets_dir / fig.name)

    readme = """---
license: cc-by-nc-4.0
pretty_name: Vitiligo AlphaFold Kinome & ChEMBL 37 Pre-Registered Signaling Audit
task_categories:
  - tabular-classification
tags:
  - biology
  - alphafold
  - alphafold-kinome
  - kinome
  - phosphorylation
  - vitiligo
  - drug-repurposing
  - chembl
  - open-targets
  - benchmark
  - pre-registered
configs:
  - config_name: default
    data_files:
      - split: train
        path: data/conserved_kinome_edges.jsonl
  - config_name: audit_summary_gates
    data_files:
      - split: train
        path: data/audit_summary_gates.jsonl
  - config_name: gate1_calibration_controls
    data_files:
      - split: train
        path: data/gate1_calibration_controls.jsonl
  - config_name: zero_onc_drug_selectivity
    data_files:
      - split: train
        path: data/zero_onc_drug_selectivity.jsonl
  - config_name: priority_kinase_dossier
    data_files:
      - split: train
        path: data/priority_kinase_dossier.jsonl
  - config_name: singlecell_spatial_coresidency
    data_files:
      - split: train
        path: data/singlecell_spatial_coresidency.jsonl
  - config_name: clinical_trial_ae_safety
    data_files:
      - split: train
        path: data/clinical_trial_ae_safety.jsonl
  - config_name: site_3d_accessibility
    data_files:
      - split: train
        path: data/site_3d_accessibility.jsonl
  - config_name: structure_genetics_escape_14
    data_files:
      - split: train
        path: data/structure_genetics_escape_14.jsonl
---

# Vitiligo AlphaFold Kinome & ChEMBL 37 Pre-Registered Signaling Audit

> **License & Causal-Ladder Notice:** Upstream kinase-substrate predictions derive from EMBL-EBI / Google DeepMind **AlphaFold Kinome** (**CC BY-NC 4.0**, non-commercial research only) and clinical pharmacology derives from **ChEMBL 37** (**CC BY-SA 3.0**) and **Open Targets 26.09**. This dataset is strictly segregated from our Apache-2.0 (`vitiligo-initiative/vitiligo-cellgemma-benchmark`) and CC BY 4.0 (`vitiligo-initiative/vitiligo-knowledge-graph`) releases. All predictions sit **strictly below `perturbation_in_vitro`** (`in_silico_structural_prediction` / `in_silico_repurposing_hypothesis`) and require wet-lab validation before clinical claims.

![AlphaFold Kinome x ChEMBL 37 Signaling & Clinical Repurposing Summary](assets/fig_kinome_signaling_and_repurposing.svg)

![Seal #26 Single-Cell & 8 um Visium HD Spatial Kinome Co-Residency](assets/fig_kinome_singlecell_spatial.svg)

![Seal #27 3D AlphaFold DB v6 Steric Accessibility, gnomAD/MGI Genetics, & Causal JAK1-Escape Audit](assets/fig_kinome_structure_genetics_escape.svg)

## Overview

Two cryptographically pre-registered empirical stress tests (**Seal #24** `PREREG-ALPHAFOLD-KINOME-VITILIGO-2026-V1` and **Seal #25** `PREREG-KINOME-CHEMBL-REPURPOSING-2026-V1`, both SHA-256 hashed before querying EMBL-EBI / ChEMBL / Open Targets) plus a post-hoc peer-review hardening audit evaluating **AlphaFold Kinome** (Dec 10, 2026) across `38` human + `38` mouse ortholog vitiligo signaling substrates, `4` primary human skin/melanocyte/CD8+ T-cell expression cohorts (`GSE129921`, `GSE234070`, `GSE176487`, `GSE311770`), `11,764` ChEMBL 37 clinical Phase >= 2 small molecules, and `2,257` vitiligo-scoped clinical trials.

## Five Concrete Empirical Findings & Practical Gotchas for AlphaFold Kinome Users

1. **Canonical Ser/Thr Calibration (`7/12` primary top-15, `0` Tyr):** AlphaFold Kinome placed `7/12` UniProtKB-verified vitiligo/melanocyte/inflammasome positive controls in the top-15 (`median rank 9.0 / 372`, Wilcoxon $p = 0.00195$, binomial $p = 1.10 \times 10^{-7}$; `4/4` exploratory literature controls in top-7 including `PDE4B` S659 `MAPK1` rank `#1`) with `0` tyrosine residues or tyrosine kinases (`JAK1/2/3/TYK2/KIT`) in top-5. Five controls missed (`MITF 180S`, `NLRP1 112T`, `FOXP3 19S` absent; `STAT1 749T` rank 62, `MITF 516S` rank 28).
2. **Mouse API Naming Gotcha & Empirical Score Scale:** EMBL-EBI's `/api/kinase-annotations/{accession}` emits **KinBase/Manning shorthand** rather than gene symbols for **`135/338` mouse kinases** (e.g., `PKCa` for `P20444`, `GPRK6` for `O70293`, `IKKb` for `O88351`) and `8/372` legacy aliases in human (`ADRBK1` for `GRK2`). Naive cross-species string matching fails (`OR = 1.40, p = 0.39`); mapping via UniProt `gene_primary` recovers **`OR = 52.82`, $p = 1.79 \times 10^{-11}$** (`17` conserved pairs at `>= 0.50`). Across all `38` human substrates, `high`/`very high` top-5 multi-class probability scores have median **`0.35`**, 75th percentile **`0.43`**, and 90th percentile **`0.51`** (Gate 1 canonical hits scored `0.15-0.43`).
3. **Why Compartment-Grounded Expression Pruning Is Essential:** AlphaFold Kinome's single highest-scoring conserved call on melanocyte `EDNRB` (`0.63`) was **retina-restricted rhodopsin kinase `GRK1`** (`0.00` TPM in primary human melanocytes), automatically pruned alongside testis-restricted `GRK4` (`0.55`/`0.57`) and CNS-restricted `PRKCG`, `CAMK2A/B`, `PAK5`, and melanocyte-absent `PRKCQ`.
4. **Exact Human-Mouse Residue Homology, Automated UniProtKB Topology, & Self-Bias Check:** Needleman-Wunsch alignment across all `18` shared ortholog pairs (`36` UniProt accessions) proved **`17/17` (`100.0%`)** primary (`>= 0.50`) and **`94/112` (`83.9%`)** sensitivity (`>= 0.25`) pairs align to the **exact same homologous Ser/Thr residue (`delta = 0 aa`)** (`JAK1 228S`, `STAT1 727S/735S`, `EDNRB 435S`, `CTNNB1 45S`). Automated UniProtKB `Topological domain`/`Transmembrane`/`Signal` + secretory ectokinase gating verified **`17/17` (`100.0%`)** primary and **`111/112` (`99.1%`)** sensitivity pairs sit in accessible intracellular/cytoplasmic domains—mechanically isolating **`ITGA6 592T` (`PRKCA`, `Extracellular 24-1050` vs. mouse `Cytoplasmic 1038-1091`)** as the sole topology-inaccessible edge among all `112` conserved pairs (`0/5` zero-KG white-space receptor bridges aligned). All `5` kinase substrates (`JAK1`, `JAK2`, `JAK3`, `TYK2`, `KIT`) are tyrosine kinases absent from AF-Kinome's Ser/Thr catalog (`0/38` substrates in catalog, **`0`** self-assignment leakage).
5. **ChEMBL 37 Full-Proteome Selectivity & Dermatology Safety Triage:** `46/50` conserved skin-expressed kinases (`11.5x` vs. our local vitiligo KG's `4/50`) have Phase >= 2 inhibitors (`132` distinct drugs; `43` oncology-only and `3` withdrawn excluded). Full-proteome ChEMBL 37 auditing confirmed **`18/22`** `Zero-Onc`/systemic leads as `ON_TARGET_SELECTIVE_LEAD` (`BMS-582949`, `ARRY-797`, `PH-797804`, `losmapimod` on `MAPK14` [noting systemic oral p38alpha tachyphylaxis history]; FDA-approved topical `netarsudil`, `ripasudil`, `verosudil` on `ROCK1/2`; `tideglusib` on `GSK3B`; `ofirnoflast` on `NEK7`), flagged `indirubin` (`CDK2` `8.5` + staining) and `sotrastaurin`/`ruboxistaurin` (`CTNNB1` conflict + T-cell `PRKCQ`), and mechanically demoted `decernotinib` (`JAK3` primary), `tanzisertib` (`JNK1/2/3` primary), and `VX-702` (Kinobeads `ALK`/`MYLK` plus `p38alpha-MAPKAPK2` co-complex pulldown).

## Dataset Configs

| Config | Rows | Description |
|---|---:|---|
| `default` (`conserved_kinome_edges`) | `112` | All human-mouse conserved (`>= 0.25`) vitiligo substrate-kinase edges with primary flag, skin expression, exact Needleman-Wunsch residue homology (`delta_aa`), and automated UniProtKB membrane/secretory topology verdicts. |
| `audit_summary_gates` | `20` | Headline mechanical verdicts across Seals #24-#27, Hardening Checks 1-4, and ClinicalTrials.gov v2 AE safety audit. |
| `singlecell_spatial_coresidency` | `111` | **Seal #26:** Single-cell (`43,635` human skin cells: `GSE298871` + `GSE203262`) target vs. stromal co-residency across all `111` topology-accessible conserved edges (`16/16` `VAL` leads validated; `11` bulk-skin edges reclassified; `PRKCQ`/`PRKCB` immune-restricted vs `PRKCA`/`PRKCD`/`PRKD1` in melanocytes). |
| `site_3d_accessibility` | `42` | **Seal #27 (Arm 1):** 3D AlphaFold DB v6 Shrake-Rupley RSA, pLDDT, and UniProtKB `MOD_RES` audit across all `42` unique conserved predicted human Ser/Thr sites (`RSA 0.711` vs `0.497` bg, $p = 5.39 \times 10^{-4}$; `MOD_RES` `OR = 10.46`; confirms `JAK1 228S` exposed & curated while killing buried `CTNNB1 179S` [`0.000`] and `IL1B 133S` [`0.018`]). |
| `structure_genetics_escape_14` | `14` | **Seal #27 (Arms 2-4):** Integrated 8-gate wet-lab readiness scorecard across all `14` `VAL-KINOME-2026-V1` target kinases combining 3D RSA, `gnomAD LOEUF` (`5/6` Tier 1B constrained), MGI KO + autoimmune GWAS (`PRKCD` ALPS `0.90`), `GSE234070` `JAK1`-siRNA escape (`4/4` Tier 1A `94.5-114.6%` retained), `GSE311770` `105`-biopsy PL/LS CPM (`ROCK1`/`ROCK2` elevated in PL), and CT.gov AE counts. |
| `clinical_trial_ae_safety` | `18` | **ClinicalTrials.gov v2 AE Safety Audit:** Deterministic posted human trial safety denominators across all `18` `ON_TARGET_SELECTIVE_LEAD` drugs (`13/18` leads, `69` unique trials, `11,466` active vs. `7,089` comparator exposures, pigmentation/rash/LFT/infection/cardiac counts, and `NCT01801358` oncology-combo flag). |
| `gate1_calibration_controls` | `16` | `12` locked primary + `4` exploratory UniProtKB canonical Ser/Thr calibration sites. |
| `zero_onc_drug_selectivity` | `22` | Full-proteome ChEMBL 37 selectivity, topicality (`MW`/`cLogP`/`PSA`), and clinical caveats for all `19` strict `Zero-Onc` topical + `3` systemic leads. |
| `priority_kinase_dossier` | `50` | Complete 50-kinase dossier pairing clinical inhibitors with Open Targets `26.09` validated chemical probes (`24/50`) and target safety liabilities (`31/50`). |

## Links & Reproducibility

- Full code, SHA-256 seals, and laboratory assay-cascade protocol (`VAL-KINOME-2026-V1`): [github.com/recepsirin/vitiligo-initiative/tree/master/docs/kinome](https://github.com/recepsirin/vitiligo-initiative/tree/master/docs/kinome)
- Interactive Vitiligo Discovery Suite: [vitiligo-initiative/vitiligo-discovery-suite](https://huggingface.co/spaces/vitiligo-initiative/vitiligo-discovery-suite)
- Separate Apache-2.0 CellGemma Benchmark: [vitiligo-initiative/vitiligo-cellgemma-benchmark](https://huggingface.co/datasets/vitiligo-initiative/vitiligo-cellgemma-benchmark)
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    return counts


def push_dataset(out_dir: Path, repo_id: str) -> str:
    from huggingface_hub import HfApi

    api = HfApi()
    api.create_repo(repo_id=repo_id, repo_type="dataset", exist_ok=True)
    commit = api.upload_folder(
        folder_path=str(out_dir),
        repo_id=repo_id,
        repo_type="dataset",
        commit_message="Add Seal #27 3D AFDB v6 RSA/pLDDT, gnomAD/MGI genetics, & causal JAK1-escape configs (9 configs, 405 rows) + SVG",
        delete_patterns=["*.jsonl", "raw/*.json", "assets/*.svg"],
    )
    return str(commit.oid)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR))
    parser.add_argument("--repo-id", default=DEFAULT_REPO_ID)
    parser.add_argument("--push", action="store_true")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    counts = build_kinome_dataset(out_dir)
    print(
        f"Built {out_dir} ({sum(counts.values())} total JSONL rows across {len(counts)} configs): {counts}"
    )
    if args.push:
        oid = push_dataset(out_dir, args.repo_id)
        print(f"Pushed {args.repo_id} -> commit {oid}")


if __name__ == "__main__":
    main()
