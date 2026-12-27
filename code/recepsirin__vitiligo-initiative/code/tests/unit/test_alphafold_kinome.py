"""Unit tests for the pre-registered AlphaFold Kinome vitiligo audit (Seal #24)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from vitiligo.kinome.alphafold_kinome import (
    AF_KINOME_LICENSE_TAG,
    GATE1_CONTROLS,
    LOCKED_SUBSTRATES,
    PositiveControlSpec,
    SubstrateSpec,
    evaluate_gate1_controls,
    evaluate_gate2_proteome_conservation,
    evaluate_gate3_compartment_expression,
    evaluate_gate4_druggability_and_conflicts,
    render_kinome_markdown,
    verify_prereg_seal,
)


def test_prereg24_seal_verifies_and_detects_tampering(tmp_path: Path) -> None:
    """Real Seal #24 verifies cleanly and tampering above ## Amendments fails."""
    info = verify_prereg_seal()
    assert info["verified"] is True
    assert info["prereg_id"] == "PREREG-ALPHAFOLD-KINOME-VITILIGO-2026-V1"
    assert len(info["sealed_sha256"]) == 64

    doc = tmp_path / "prereg.md"
    seal = tmp_path / "prereg.sha256"
    doc.write_text("# Plan\n\nThreshold = 7\n\n## Amendments\n\nNone yet.\n", encoding="utf-8")
    import hashlib

    digest = hashlib.sha256(doc.read_bytes()).hexdigest()
    seal.write_text(f"{digest}  prereg.md  2026-12-12T00:00:00Z\n", encoding="utf-8")
    assert verify_prereg_seal(doc, seal)["verified"] is True

    # Appending under Amendments preserves seal
    doc.write_text(
        "# Plan\n\nThreshold = 7\n\n## Amendments\n\n### Amendment 1\nClarified field.\n",
        encoding="utf-8",
    )
    assert verify_prereg_seal(doc, seal)["verified"] is True

    # Editing above Amendments breaks seal
    doc.write_text(
        "# Plan\n\nThreshold = 5\n\n## Amendments\n\nNone yet.\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Pre-registration seal mismatch"):
        verify_prereg_seal(doc, seal)


def _make_kinases(
    top_entries: list[tuple[str, str, float]], n_total: int = 30
) -> list[dict[str, object]]:
    out: list[dict[str, object]] = [
        {
            "kinase_accession": acc,
            "kinase_name": f"{sym}_HUMAN",
            "kinase_group": "CMGC",
            "kinase_family": "MAPK",
            "score": score,
        }
        for sym, acc, score in top_entries
    ]
    for i in range(len(out), n_total):
        out.append(
            {
                "kinase_accession": f"QDUMMY{i:03d}",
                "kinase_name": f"KIN{i:03d}_HUMAN",
                "kinase_group": "OTHER",
                "kinase_family": "OTHER",
                "score": max(0.01, 0.20 - i * 0.005),
            }
        )
    return out


def test_gate1_calibration_pass_and_scope_guard() -> None:
    """Gate 1 passes on calibrated controls and catches tyrosine leakage in K1c."""
    primary_12 = [c for c in GATE1_CONTROLS if c.is_primary]
    cache: dict[str, dict[str, object]] = {}
    for idx, c in enumerate(primary_12):
        # Put canonical kinase at rank 1 for first 9 controls, rank 25 for last 3
        if idx < 9:
            kinases = _make_kinases(
                [(c.canonical_kinases[0], c.canonical_kinase_accessions[0], 0.91)]
            )
        else:
            kinases = _make_kinases([], n_total=30)
            kinases[24] = {
                "kinase_accession": c.canonical_kinase_accessions[0],
                "kinase_name": f"{c.canonical_kinases[0]}_HUMAN",
                "kinase_group": "CMGC",
                "kinase_family": "TEST",
                "score": 0.08,
            }
        cache.setdefault(c.human_uniprot, {"results": []})
        res_list = cache[c.human_uniprot]["results"]
        assert isinstance(res_list, list)
        res_list.append(
            {
                "substrate_accession": c.human_uniprot,
                "unp_residue_number": c.residue_number,
                "unp_residue_name": c.residue_name,
                "site_prediction_confidence": 8.5,
                "confidence_classification": "very high",
                "kinases": kinases,
            }
        )

    res = evaluate_gate1_controls(cache)
    assert res["verdict"] == "AF_KINOME_VITILIGO_CALIBRATED"
    assert res["k1a_pass"] is True
    assert res["k1b_pass"] is True
    assert res["k1c_scope_guard_pass"] is True
    assert res["n_recovered_top15"] == 9
    assert res["median_best_canonical_rank"] == 1.0

    # Injecting a tyrosine site or JAK1 into top-5 triggers K1c scope guard failure
    bad_sub = SubstrateSpec("STAT1", "IFN", "cd8_trm_skin", "P42224", "P42225")
    bad_cache = {
        "P42224": {
            "results": [
                {
                    "substrate_accession": "P42224",
                    "unp_residue_number": 701,
                    "unp_residue_name": "Y",
                    "site_prediction_confidence": 9.0,
                    "confidence_classification": "very high",
                    "kinases": _make_kinases([("JAK1", "P23458", 0.95)], n_total=10),
                }
            ]
        }
    }
    bad_res = evaluate_gate1_controls(
        bad_cache,
        controls=(
            PositiveControlSpec("T1", "STAT1", "P42224", 727, "S", ("CDK8",), ("P49336",), "test"),
        ),
        substrates=(bad_sub,),
    )
    assert bad_res["k1c_scope_guard_pass"] is False
    assert bad_res["scope_guard"]["tyrosine_residues_found"] == 1
    assert len(bad_res["scope_guard"]["tyrosine_kinases_in_top5"]) == 1


def test_gates2_to_4_conservation_pruning_and_axis_conflict_triage(tmp_path: Path) -> None:
    """End-to-end synthetic check of conservation, expression pruning, KG drugs, and conflict flags."""
    subs = (
        SubstrateSpec("IL7R", "TRM", "cd8_trm_skin", "H_IL7R", "M_IL7R", True),
        SubstrateSpec("MITF", "Pigment", "melanocyte_skin", "H_MITF", "M_MITF", False),
        SubstrateSpec("NLRP1", "Innate", "myeloid_niche", "H_NLRP1", "M_NLRP1", False),
    )

    def _entry(acc: str, pos: int, kin_scores: list[tuple[str, float]]) -> dict[str, object]:
        return {
            "results": [
                {
                    "substrate_accession": acc,
                    "unp_residue_number": pos,
                    "unp_residue_name": "S",
                    "site_prediction_confidence": 8.0,
                    "confidence_classification": "high",
                    "kinases": [
                        {
                            "kinase_accession": f"ACC_{k}",
                            "kinase_name": k,
                            "kinase_group": "CMGC",
                            "kinase_family": "FAM",
                            "score": sc,
                        }
                        for k, sc in kin_scores
                    ],
                }
            ]
        }

    # MAPK14 hits both NLRP1 and MITF -> DUAL_AXIS_CONFLICT_LIABILITY
    # IKBKB hits IL7R (whitespace) only -> AXIS_SELECTIVE_IMMUNE_BARRIER
    # UNEXPR hits IL7R in both species but has zero skin expression -> pruned in Gate 3
    # GSK3B hits MITF only -> AXIS_SELECTIVE_REGENERATIVE
    cache = {
        "H_IL7R": _entry("H_IL7R", 350, [("IKBKB", 0.88), ("UNEXPR", 0.80)]),
        "M_IL7R": _entry("M_IL7R", 349, [("IKBKB", 0.85), ("UNEXPR", 0.77)]),
        "H_MITF": _entry("H_MITF", 180, [("MAPK14", 0.90), ("GSK3B", 0.82)]),
        "M_MITF": _entry("M_MITF", 180, [("MAPK14", 0.87), ("GSK3B", 0.81)]),
        "H_NLRP1": _entry("H_NLRP1", 112, [("MAPK14", 0.92)]),
        "M_NLRP1": _entry("M_NLRP1", 110, [("MAPK14", 0.86)]),
    }

    g2 = evaluate_gate2_proteome_conservation(cache, substrates=subs)
    assert g2["n_conserved_substrate_kinase_pairs"] == 5
    assert g2["zero_kg_whitespace_coverage"]["with_conserved_kinases"] == ["IL7R"]

    expr = {
        "IKBKB": {
            "gse176487_skin_cd8_frac": 0.22,
            "gse234070_explant_mean_tpm": 15.0,
            "gse311770_median_cpm": 12.0,
        },
        "MAPK14": {
            "gse129921_mel_mean_tpm": 25.0,
            "gse234070_explant_mean_tpm": 30.0,
            "gse311770_median_cpm": 20.0,
            "gse129921_ifng_lfc": 0.95,
            "gse129921_ifng_p": 0.01,
        },
        "GSK3B": {"gse129921_mel_mean_tpm": 18.0, "gse234070_explant_mean_tpm": 22.0},
        "UNEXPR": {
            "gse176487_skin_cd8_frac": 0.0,
            "gse234070_explant_mean_tpm": 0.0,
            "gse311770_median_cpm": 0.0,
        },
    }
    g3 = evaluate_gate3_compartment_expression(g2, expr)
    assert g3["n_raw_pruned_unexpressed"] == 1
    assert g3["n_conserved_expressed_pairs"] == 4
    assert [r["kinase_symbol"] for r in g3["regulated_kinases"]] == ["MAPK14"]

    kg = {
        "IKBKB": {"structured_inhibitors": ["DRUG_IKK"], "literature_inhibitors": []},
        "MAPK14": {"structured_inhibitors": ["PAMAPIMOD"], "literature_inhibitors": ["Quercetin"]},
        "GSK3B": {"structured_inhibitors": [], "literature_inhibitors": ["lithium"]},
    }
    g4 = evaluate_gate4_druggability_and_conflicts(g3, kg)
    by_k = {r["kinase_symbol"]: r for r in g4["kinase_triage_ledger"]}
    assert by_k["IKBKB"]["triage_class"] == "AXIS_SELECTIVE_IMMUNE_BARRIER"
    assert by_k["MAPK14"]["triage_class"] == "DUAL_AXIS_CONFLICT_LIABILITY"
    assert by_k["GSK3B"]["triage_class"] == "AXIS_SELECTIVE_REGENERATIVE"

    # Markdown renderer includes CC BY-NC 4.0 license and passes on synthetic payload
    dummy_res = {
        "preregistration": {
            "prereg_id": "PREREG-TEST",
            "sealed_sha256": "a" * 64,
            "sealed_utc": "2026-12-12T00:00:00Z",
        },
        "arm1_gate1_calibration": {
            "verdict": "AF_KINOME_VITILIGO_CALIBRATED",
            "n_primary_controls": 12,
            "n_recovered_top15": 9,
            "n_recovered_top5": 7,
            "top15_binomial_p": 1e-9,
            "median_best_canonical_rank": 3.0,
            "wilcoxon_percentile_gt_05_p": 0.001,
            "scope_guard": {"tyrosine_residues_found": 0},
            "primary_controls": [],
            "exploratory_controls": [],
        },
        "arm2_gate2_proteome_conservation": g2,
        "arm3_gate3_compartment_expression": g3,
        "arm4_gate4_druggability_and_conflicts": g4,
    }
    md = render_kinome_markdown(dummy_res)
    assert AF_KINOME_LICENSE_TAG in md
    assert "DUAL_AXIS_CONFLICT_LIABILITY" in md
    assert "IKBKB" in md


def test_locked_substrates_count_and_uniqueness() -> None:
    """All 38 locked substrates have distinct human and mouse UniProt accessions."""
    assert len(LOCKED_SUBSTRATES) == 38
    assert len({s.symbol for s in LOCKED_SUBSTRATES}) == 38
    assert len({s.human_uniprot for s in LOCKED_SUBSTRATES}) == 38
    assert len({s.mouse_uniprot for s in LOCKED_SUBSTRATES}) == 38
    assert sum(1 for s in LOCKED_SUBSTRATES if s.is_zero_kg_whitespace) == 7


def test_uniprot_symbol_map_reconciles_mouse_manning_names() -> None:
    """Mouse KinBase shorthand (e.g. PKCa, GPRK6) matches human HGNC via UniProt accession map."""
    subs = (SubstrateSpec("JAK1", "IFN", "cd8_trm_skin", "P23458", "P52332"),)
    cache = {
        "P23458": {
            "results": [
                {
                    "unp_residue_number": 229,
                    "unp_residue_name": "S",
                    "site_prediction_confidence": 5.0,
                    "confidence_classification": "very high",
                    "kinases": [
                        {
                            "kinase_accession": "P17252",
                            "kinase_name": "PRKCA",
                            "kinase_group": "AGC",
                            "kinase_family": "PKC",
                            "score": 0.55,
                        }
                    ],
                }
            ]
        },
        "P52332": {
            "results": [
                {
                    "unp_residue_number": 228,
                    "unp_residue_name": "S",
                    "site_prediction_confidence": 5.0,
                    "confidence_classification": "very high",
                    "kinases": [
                        {
                            "kinase_accession": "P20444",
                            "kinase_name": "PKCa",
                            "kinase_group": "AGC",
                            "kinase_family": "PKC",
                            "score": 0.52,
                        }
                    ],
                }
            ]
        },
    }
    # Without symbol_map, PKCa fails to match PRKCA
    raw_res = evaluate_gate2_proteome_conservation(cache, substrates=subs)
    assert raw_res["n_conserved_substrate_kinase_pairs"] == 0

    # With authoritative UniProt symbol_map, P20444 -> PRKCA matches cleanly
    mapped_res = evaluate_gate2_proteome_conservation(
        cache, substrates=subs, symbol_map={"P17252": "PRKCA", "P20444": "PRKCA"}
    )
    assert mapped_res["n_conserved_substrate_kinase_pairs"] == 1
    assert mapped_res["conserved_edges"][0]["kinase_symbol"] == "PRKCA"


def test_committed_kinome_validation_artifact_contract() -> None:
    """Committed Seal #24 JSON carries CC BY-NC 4.0 governance and verified primary gates."""
    root = Path(__file__).resolve().parents[2]
    artifact = root / "docs" / "kinome" / "data" / "alphafold-kinome-vitiligo-validation.json"
    data = json.loads(artifact.read_text(encoding="utf-8"))

    assert data["preregistration"]["verified"] is True
    assert data["license"]["spdx"] == AF_KINOME_LICENSE_TAG
    assert data["license"]["excluded_from_apache_kg"] is True
    assert data["license"]["causal_ladder_rung"] == "in_silico_structural_prediction"

    g1 = data["arm1_gate1_calibration"]
    assert g1["verdict"] == "AF_KINOME_VITILIGO_CALIBRATED"
    assert g1["k1a_pass"] is True
    assert g1["k1b_pass"] is True
    assert g1["k1c_scope_guard_pass"] is True
    assert g1["scope_guard"]["tyrosine_residues_found"] == 0

    g2 = data["arm2_gate2_proteome_conservation"]
    assert g2["verdict"] == "HUMAN_MOUSE_KINOME_CONSERVED"
    assert g2["min_score_threshold"] == 0.50
    assert g2["n_conserved_substrate_kinase_pairs"] == 17

    g3 = data["arm3_gate3_compartment_expression"]
    pruned_kins = {e["kinase_symbol"] for e in g3["conserved_pruned_edges"]}
    assert "GRK1" in pruned_kins  # Retinal rhodopsin kinase pruned from melanocyte EDNRB

    sens = data["exploratory_calibrated_sensitivity_025"]
    assert sens["min_score_threshold"] == 0.25
    assert sens["proteome_conservation"]["n_conserved_substrate_kinase_pairs"] > 100
    assert (
        len(sens["proteome_conservation"]["zero_kg_whitespace_coverage"]["with_conserved_kinases"])
        >= 3
    )
