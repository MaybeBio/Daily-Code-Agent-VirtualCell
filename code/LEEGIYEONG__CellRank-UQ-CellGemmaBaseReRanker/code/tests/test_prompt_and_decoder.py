"""Unit tests for prompt construction, CPU ExpressionDecoder, and InferenceCache."""

from __future__ import annotations

import numpy as np
import pytest

from cellrank_uq.decoder import (
    analyze_parsed_tokens,
    load_decoder,
    parse_output_sentence,
    reconstruct_expression,
)
from cellrank_uq.llama_client import InferenceCache, _has_nan_or_garbled
from cellrank_uq.paths import DATA_DIR, DEFAULT_CONFIG_PATH, REPO_ROOT
from cellrank_uq.prompt_builder import (
    build_prompt,
    canonicalize_smiles,
    drug_perturbation_text,
    load_control_cell,
    load_controls_sample,
    wrap_gemma4_turn,
)


def test_canonicalize_smiles_valid_and_invalid() -> None:
    canon1 = canonicalize_smiles("c1ccccc1O")
    canon2 = canonicalize_smiles("Oc1ccccc1")
    assert canon1 == canon2 == "Oc1ccccc1"

    with pytest.raises(ValueError):
        canonicalize_smiles("not_a_smiles!!!")
    with pytest.raises(ValueError):
        canonicalize_smiles("   ")


def test_build_prompt_and_wrap_gemma4_turn() -> None:
    genes = ["TP53", "MYC", "GAPDH", "ACTB"]
    ctrl = np.array([1.2, 0.5, 4.0, 0.0], dtype=np.float32)
    baseline = np.array([1.0, 1.5, 3.5, 0.2], dtype=np.float32)
    pert = drug_perturbation_text("Aspirin", "CC(=O)Oc1ccccc1C(=O)O", 0.5)
    prompt = build_prompt(pert, genes, ctrl, baseline)

    assert "Drug name: Aspirin" in prompt
    assert "Concentration: 0.5 uM" in prompt
    assert "Source: GAPDH TP53 MYC" in prompt
    assert "Mean Global prediction: GAPDH MYC TP53 ACTB" in prompt
    assert prompt.endswith("Target: ")

    wrapped = wrap_gemma4_turn(prompt)
    assert wrapped.startswith("<|turn>user\n")
    assert wrapped.endswith("<turn|>\n<|turn>model\n")
    assert "<bos>" not in wrapped
    # Idempotent wrapping
    assert wrap_gemma4_turn(wrapped) == wrapped


def test_parse_output_and_analyze_tokens() -> None:
    gene_to_idx = {"MYC": 0, "GAPDH": 1, "TP53": 2, "NANOG": 3}
    text = "+myc -GAPDH +TP53 -FAKEGENE +NANOG"
    up, down = parse_output_sentence(text, gene_to_idx)
    assert up == ["MYC", "TP53", "NANOG"]
    assert down == ["GAPDH"]

    stats = analyze_parsed_tokens(text, gene_to_idx)
    assert stats["signed_tokens"] == 5
    assert stats["valid_count"] == 4
    assert stats["valid_ratio"] == pytest.approx(0.8)
    assert stats["unknown_tokens"] == ["-FAKEGENE"]
    assert stats["has_garbled"] is False

    assert _has_nan_or_garbled("+NANOG -TP53") is False
    assert _has_nan_or_garbled("+NaN -TP53") is True
    assert _has_nan_or_garbled("+MYC \ufffd") is True


def test_tahoe_decoder_cpu_reconstruction() -> None:
    decoder, mean_deltas = load_decoder("tahoe")
    assert next(decoder.parameters()).device.type == "cpu"

    controls = load_controls_sample()
    genes, ctrl_expr, baseline = load_control_cell(
        "tahoe", cell_idx=0, mean_deltas=mean_deltas, controls_data=controls
    )
    sample_genes = [g for g in ("MYC", "GAPDH", "TP53", "ACTB") if g in genes]
    assert len(sample_genes) >= 3
    response = f"+{sample_genes[0]} -{sample_genes[1]} +{sample_genes[2]}"

    pred_expr, pred_lfc = reconstruct_expression(
        response_text=response,
        gene_names=genes,
        ctrl_expr=ctrl_expr,
        baseline=baseline,
        decoder=decoder,
    )
    assert pred_expr.shape == ctrl_expr.shape
    assert pred_lfc.shape == ctrl_expr.shape
    assert np.all(np.isfinite(pred_expr))
    assert np.all(np.isfinite(pred_lfc))
    assert np.all(pred_expr >= 0.0)


def test_inference_cache_append_reload_and_skip(tmp_path) -> None:
    cache_path = tmp_path / "nested" / "inference_cache.jsonl"
    cache = InferenceCache(cache_path)
    assert len(cache) == 0
    assert not cache.has("drug_a", 0.5, 42)

    rec = {
        "drug_id": "drug_a",
        "drug_name": "DrugA",
        "smiles": "CCO",
        "dose_um": 0.5,
        "seed": 42,
        "response_text": "+MYC -GAPDH",
    }
    cache.append(rec)
    assert len(cache) == 1
    assert cache.has("drug_a", 0.5, 42)

    reloaded = InferenceCache(cache_path)
    assert len(reloaded) == 1
    got = reloaded.get("drug_a", 0.5, 42)
    assert got is not None
    assert got["response_text"] == "+MYC -GAPDH"


def test_repo_paths_resolution() -> None:
    assert REPO_ROOT.exists()
    assert DEFAULT_CONFIG_PATH.exists()
    assert DATA_DIR.exists()
