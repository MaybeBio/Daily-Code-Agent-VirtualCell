"""Unit tests for the peer-review hardening audit (selectivity, homology, topology, self-bias)."""

from __future__ import annotations

import json
from pathlib import Path

from vitiligo.kinome.hardening_audit import (
    align_protein_pair,
    classify_residue_topology,
    evaluate_full_proteome_selectivity,
)


def test_align_protein_pair_handles_indel_offset() -> None:
    """Needleman-Wunsch aligns homologous residues accurately across an N-terminal insertion."""
    seq_h = "MAAAAASDDDDDK"  # S at 1-based pos 7
    seq_m = "MAAAASDDDDDK"  # S at 1-based pos 6
    aln = align_protein_pair(seq_h, seq_m)
    assert aln["human_to_mouse"][7] == 6
    assert aln["identity_pct"] > 90.0


def test_full_proteome_selectivity_demotes_external_primary_target() -> None:
    """A drug whose primary curated MoA & higher potency is external (e.g. JAK3) gets demoted."""
    seal25 = {
        "arm3_gate_r3_polypharmacology_selectivity": {
            "clean_immune_topical_novel_candidates": [
                {
                    "pref_name": "CLEANP38",
                    "molecule_chembl_id": "CHEMBL_CLEAN",
                    "max_phase": 3.0,
                    "selectivity_class": "CLEAN_AXIS_SELECTIVE_IMMUNE",
                    "topical_class": "TOPICAL_PHYSCHEM_FEASIBLE",
                    "peak_kinase": "MAPK14",
                    "peak_pchembl": 8.3,
                    "safety_details": {"strict_zero_oncology_verified": True},
                }
            ],
            "clean_regen_topical_novel_candidates": [],
            "dual_conflict_viable_topical_candidates": [
                {
                    "pref_name": "JAK3DRUG",
                    "molecule_chembl_id": "CHEMBL_JAK3",
                    "max_phase": 2.0,
                    "selectivity_class": "POLYPHARMACOLOGY_DUAL_AXIS_CONFLICT",
                    "topical_class": "TOPICAL_PHYSCHEM_FEASIBLE",
                    "peak_kinase": "PRKCD",
                    "peak_pchembl": 7.1,
                    "safety_details": {"strict_zero_oncology_verified": True},
                }
            ],
        },
        "all_non_oncology_viable_drugs": [],
        "arm4_gate_r4_assay_cascade_and_safety": {
            "per_kinase_dossier": [
                {"kinase_symbol": "MAPK14", "target_chembl_id": "CHEMBL260"},
                {"kinase_symbol": "PRKCD", "target_chembl_id": "CHEMBL2996"},
            ]
        },
    }
    hcache = {
        "parent_to_mids": {"CHEMBL_CLEAN": ["CHEMBL_CLEAN"], "CHEMBL_JAK3": ["CHEMBL_JAK3"]},
        "all_mechanisms": [
            {
                "molecule_chembl_id": "CHEMBL_CLEAN",
                "target_chembl_id": "CHEMBL260",
                "action_type": "INHIBITOR",
                "mechanism_of_action": "p38 inhibitor",
            },
            {
                "molecule_chembl_id": "CHEMBL_JAK3",
                "target_chembl_id": "CHEMBL2148",
                "action_type": "INHIBITOR",
                "mechanism_of_action": "JAK3 inhibitor",
            },
        ],
        "all_human_activities": [
            {
                "molecule_chembl_id": "CHEMBL_CLEAN",
                "target_chembl_id": "CHEMBL260",
                "pchembl_value": "8.3",
            },
            {
                "molecule_chembl_id": "CHEMBL_JAK3",
                "target_chembl_id": "CHEMBL2996",
                "pchembl_value": "7.1",
            },
            {
                "molecule_chembl_id": "CHEMBL_JAK3",
                "target_chembl_id": "CHEMBL2148",
                "pchembl_value": "8.6",
            },
        ],
        "target_meta": {
            "CHEMBL260": {
                "target_type": "SINGLE PROTEIN",
                "organism": "Homo sapiens",
                "pref_name": "MAPK14",
                "gene_symbols": ["MAPK14"],
            },
            "CHEMBL2996": {
                "target_type": "SINGLE PROTEIN",
                "organism": "Homo sapiens",
                "pref_name": "PRKCD",
                "gene_symbols": ["PRKCD"],
            },
            "CHEMBL2148": {
                "target_type": "SINGLE PROTEIN",
                "organism": "Homo sapiens",
                "pref_name": "JAK3",
                "gene_symbols": ["JAK3"],
            },
        },
    }
    res = evaluate_full_proteome_selectivity(seal25, hcache)
    by_name = {r["pref_name"]: r for r in res["drug_profiles"]}
    assert by_name["CLEANP38"]["full_proteome_selectivity_class"] == "ON_TARGET_SELECTIVE_LEAD"
    assert (
        by_name["JAK3DRUG"]["full_proteome_selectivity_class"]
        == "EXTERNAL_PRIMARY_TARGET_REPURPOSING"
    )


def test_committed_hardening_audit_contract() -> None:
    """Committed hardening audit verifies 17/17 exact primary site homology & catches external targets."""
    root = Path(__file__).resolve().parents[2]
    data = json.loads(
        (root / "docs" / "kinome" / "data" / "kinome-hardening-audit.json").read_text(
            encoding="utf-8"
        )
    )
    assert data["license"]["excluded_from_apache_kg"] is True

    p50 = data["check2_human_mouse_residue_homology"]["primary_ge_050"]
    assert p50["n_conserved_pairs"] == 17
    assert p50["n_exact_homologous_residue"] == 17
    assert p50["pct_exact_homologous"] == 100.0

    s25 = data["check2_human_mouse_residue_homology"]["sensitivity_ge_025"]
    assert s25["n_conserved_pairs"] == 112
    assert s25["n_exact_homologous_residue"] >= 90

    by_drug = {r["pref_name"]: r for r in data["check1_full_proteome_selectivity"]["drug_profiles"]}
    assert (
        by_drug["DECERNOTINIB"]["full_proteome_selectivity_class"]
        == "EXTERNAL_PRIMARY_TARGET_REPURPOSING"
    )
    assert (
        by_drug["TANZISERTIB"]["full_proteome_selectivity_class"]
        == "EXTERNAL_PRIMARY_TARGET_REPURPOSING"
    )
    assert by_drug["BMS-582949"]["full_proteome_selectivity_class"] == "ON_TARGET_SELECTIVE_LEAD"
    assert by_drug["NETARSUDIL"]["full_proteome_selectivity_class"] == "ON_TARGET_SELECTIVE_LEAD"
    assert by_drug["TIDEGLUSIB"]["full_proteome_selectivity_class"] == "ON_TARGET_SELECTIVE_LEAD"

    topo = data["check3_residue_topology_and_ectokinase"]
    assert topo["n_ortholog_accessions_annotated"] == 36
    assert topo["primary_ge_050"]["n_accessible_or_ectokinase"] == 17
    assert topo["primary_ge_050"]["verdict_counts"]["TOPOLOGY_INACCESSIBLE"] == 0
    assert topo["sensitivity_ge_025"]["n_conserved_pairs"] == 112
    assert topo["sensitivity_ge_025"]["n_accessible_or_ectokinase"] == 111
    flagged = topo["sensitivity_ge_025"]["inaccessible_or_flagged_edges"]
    assert len(flagged) == 1
    assert flagged[0]["substrate"] == "ITGA6"
    assert flagged[0]["kinase_symbol"] == "PRKCA"
    assert flagged[0]["matched_human_site"] == "592T"
    assert flagged[0]["topology_verdict"] == "TOPOLOGY_INACCESSIBLE"
    assert "Extracellular" in flagged[0]["human_topology_domain"]

    self_bias = data["check4_kinase_self_assignment"]
    assert self_bias["verdict"] == "ZERO_SELF_ASSIGNMENT_LEAKAGE"
    assert self_bias["n_locked_substrates_audited"] == 38
    assert self_bias["n_protein_kinase_substrates"] == 5
    assert self_bias["n_locked_substrates_in_af_kinome_catalog"] == 0
    assert self_bias["n_self_assignment_top1"] == 0
    assert self_bias["n_self_assignment_any_rank"] == 0


def test_classify_residue_topology_gates_extracellular_and_allows_ectokinases() -> None:
    """Topology gate blocks cytosolic kinases on extracellular/TM/signal sites & allows ectokinases."""
    itga6_record = {
        "accession": "P23229",
        "subcellular_locations": ["Cell membrane"],
        "features": [
            {"type": "Signal", "description": "", "start": 1, "end": 23},
            {
                "type": "Topological domain",
                "description": "Extracellular",
                "start": 24,
                "end": 1050,
            },
            {"type": "Transmembrane", "description": "Helical", "start": 1051, "end": 1076},
            {
                "type": "Topological domain",
                "description": "Cytoplasmic",
                "start": 1077,
                "end": 1130,
            },
        ],
    }
    dom, verdict = classify_residue_topology(592, "PRKCA", itga6_record)
    assert dom == "Extracellular(24-1050)"
    assert verdict == "TOPOLOGY_INACCESSIBLE"

    _, verdict_ecto = classify_residue_topology(592, "FAM20C", itga6_record)
    assert verdict_ecto == "ECTOKINASE_COMPATIBLE"

    _, verdict_tm = classify_residue_topology(1060, "FAM20C", itga6_record)
    assert verdict_tm == "TOPOLOGY_INACCESSIBLE"

    _, verdict_sig = classify_residue_topology(10, "PRKCA", itga6_record)
    assert verdict_sig == "TOPOLOGY_INACCESSIBLE"

    dom_cyto, verdict_cyto = classify_residue_topology(1100, "PRKCA", itga6_record)
    assert dom_cyto == "Cytoplasmic(1077-1130)"
    assert verdict_cyto == "ACCESSIBLE_INTRACELLULAR"

    # Cytosolic precursor without Signal/Transmembrane (e.g., pro-IL-1beta) stays accessible
    il1b_record = {
        "accession": "P01584",
        "subcellular_locations": ["Cytoplasm, cytosol", "Secreted"],
        "features": [],
    }
    dom_sol, verdict_sol = classify_residue_topology(133, "IKBKB", il1b_record)
    assert dom_sol == "Intracellular_soluble"
    assert verdict_sol == "ACCESSIBLE_INTRACELLULAR"

    # Classically secreted protein with Signal peptide and no TM helix blocks cytosolic kinases
    secreted_record = {
        "accession": "P01579",
        "subcellular_locations": ["Secreted"],
        "features": [{"type": "Signal", "description": "", "start": 1, "end": 23}],
    }
    _, verdict_sec_cyto = classify_residue_topology(100, "PRKCA", secreted_record)
    assert verdict_sec_cyto == "TOPOLOGY_INACCESSIBLE"
    _, verdict_sec_ecto = classify_residue_topology(100, "FAM20C", secreted_record)
    assert verdict_sec_ecto == "ECTOKINASE_COMPATIBLE"
