"""Automated unit tests verifying verbatim CellGemma prompt contract, Pareto math & FAERS stats."""

from __future__ import annotations

import numpy as np
import pandas as pd

from cisprotect.evaluation.pareto import compute_pareto_frontier, rank_dual_compartment_candidates
from cisprotect.prompts.cellgemma_prompt import (
    PREAMBLE,
    DrugSpec,
    build_cellgemma_prompt,
    compute_mean_shift_baseline,
    format_combinatorial_drugs,
    normalize_pseudobulk,
    parse_residual_genes,
    wrap_gemma4_turn,
)
from cisprotect.validation.faers import compute_ror_stats


def test_combinatorial_prompt_matches_cellgemma_spec() -> None:
    cisp = DrugSpec("Cisplatin", "N.N.[Cl-].[Cl-].[Pt+2]", 10.0)
    cand = DrugSpec("Cilastatin", "CC1(C)CC1C(=O)N/C(=C/CCCCCSCC(C(=O)O)N)C(=O)O", 1.0)
    combo = format_combinatorial_drugs([cisp, cand])
    assert combo.startswith("Drug name: Cisplatin\nDrug SMILES: N.N.[Cl-].[Cl-].[Pt+2]\nConcentration: 10 uM\n")
    assert "Drug name: Cilastatin\n" in combo

    genes = ["LRP2", "CUBN", "HAVCR1", "ZERO_GENE"]
    ctrl = normalize_pseudobulk(np.array([500.0, 200.0, 50.0, 0.0]))
    base = compute_mean_shift_baseline(ctrl, genes, {"HAVCR1": 1.5, "LRP2": -0.2})
    prompt = build_cellgemma_prompt(combo, genes, ctrl, base, top_k=1000)

    assert prompt.startswith(PREAMBLE)
    assert "Source: LRP2 CUBN HAVCR1\n" in prompt
    assert "ZERO_GENE" not in prompt
    assert prompt.endswith("Target: ")

    wrapped = wrap_gemma4_turn(prompt)
    assert wrapped.startswith("<bos><|turn>user\n")
    assert wrapped.endswith("<turn|>\n<|turn>model\n")


def test_parse_residual_genes_preserves_rank_and_deduplicates() -> None:
    raw = "+HAVCR1 +CDKN1A -LRP2 +havcr1 -SLC5A2 +FAKEGENE"
    up, down = parse_residual_genes(raw, valid_genes=["HAVCR1", "CDKN1A", "LRP2", "SLC5A2"])
    assert up == ["HAVCR1", "CDKN1A"]
    assert down == ["LRP2", "SLC5A2"]


def test_pareto_frontier_rejects_antagonist_and_ranks_cytoprotectant() -> None:
    sigs = {
        "pt_cisplatin_injury_up": ["HAVCR1", "LCN2", "CDKN1A"],
        "pt_healthy_identity_up": ["HNF4A", "LRP2", "PPARA"],
        "pt_cisplatin_uptake_transporters": {"uptake_reduce": ["SLC22A2"], "efflux_increase": ["SLC47A1"]},
        "bystander_nephron_toxicity_up": ["DDIT3", "BAX"],
        "tumor_cisplatin_killing_up": ["CDKN1A", "BBC3", "BAX"],
        "tumor_proliferation_survival_down": ["MKI67", "TOP2A"],
    }
    weights = {
        "kidney_injury_suppression": 0.5,
        "kidney_identity_preservation": 0.5,
        "bystander_nephron_safety": 0.0,
        "max_tumor_antagonism_tolerance": 0.05,
    }
    df = pd.DataFrame(
        [
            # Anchors
            {"candidate_drug": "ANCHOR", "condition": "cisplatin_alone", "compartment": "kidney_pt", "profile_id": "k1", "generated_text": "+HAVCR1 +LCN2 -HNF4A -LRP2"},
            {"candidate_drug": "ANCHOR", "condition": "cisplatin_alone", "compartment": "tumor", "profile_id": "t1", "generated_text": "+CDKN1A +BBC3 +BAX -MKI67"},
            # Good Pareto hit: protects kidney AND preserves tumor killing
            {"candidate_drug": "GOOD_DRUG", "condition": "cisplatin_plus_drug", "compartment": "kidney_pt", "profile_id": "k1", "generated_text": "-HAVCR1 -LCN2 +HNF4A +LRP2 +PPARA"},
            {"candidate_drug": "GOOD_DRUG", "condition": "cisplatin_plus_drug", "compartment": "tumor", "profile_id": "t1", "generated_text": "+CDKN1A +BBC3 +BAX -MKI67 -TOP2A"},
            # Bad antagonist: protects kidney BUT destroys tumor killing
            {"candidate_drug": "ANTAG_DRUG", "condition": "cisplatin_plus_drug", "compartment": "kidney_pt", "profile_id": "k1", "generated_text": "-HAVCR1 -LCN2 +HNF4A +LRP2"},
            {"candidate_drug": "ANTAG_DRUG", "condition": "cisplatin_plus_drug", "compartment": "tumor", "profile_id": "t1", "generated_text": "-CDKN1A -BBC3 -BAX +MKI67 +TOP2A"},
        ]
    )
    ranked = rank_dual_compartment_candidates(df, sigs, weights)
    good_row = ranked[ranked["candidate_drug"] == "GOOD_DRUG"].iloc[0]
    antag_row = ranked[ranked["candidate_drug"] == "ANTAG_DRUG"].iloc[0]
    assert bool(good_row["passes_oncology_safety"]) is True
    assert bool(good_row["is_pareto_optimal"]) is True
    assert bool(antag_row["passes_oncology_safety"]) is False
    assert ranked.iloc[0]["candidate_drug"] == "GOOD_DRUG"


def test_faers_ror_stats_directionality() -> None:
    # Strong nephrotoxin: 20% AKI vs 5% background
    tox = compute_ror_stats(a=200, b=800, c=3000, d=57000)
    assert tox["ror"] > 3.0
    assert tox["ror_ci_low"] > 1.0
    assert tox["fisher_p"] < 1e-10

    # Strong protectant: 2% AKI vs 6% background
    prot = compute_ror_stats(a=20, b=980, c=4500, d=70500)
    assert prot["ror"] < 0.4
    assert prot["ror_ci_high"] < 1.0
    assert prot["fisher_p"] < 1e-6


def test_pareto_frontier_helper() -> None:
    pts = pd.DataFrame({"x": [1.0, 2.0, 1.5, 0.5], "y": [2.0, 1.0, 1.5, 0.5]})
    mask = compute_pareto_frontier(pts, "x", "y")
    assert mask.tolist() == [True, True, True, False]
