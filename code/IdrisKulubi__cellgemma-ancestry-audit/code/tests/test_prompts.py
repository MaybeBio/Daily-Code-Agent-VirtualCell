"""Prompt construction must match the model card's reference code byte for byte.

These run offline on synthetic cells. scripts/00_verify_reproduction.py repeats the comparison on
the card's real control cells.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellgemma_audit import preprocess, prompts  # noqa: E402

_spec = importlib.util.spec_from_file_location("gate0", ROOT / "scripts" / "00_verify_reproduction.py")
gate0 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gate0)
Card = gate0.CardReference


def _synthetic(seed: int, n_genes: int = 3000):
    rng = np.random.default_rng(seed)
    genes = [f"g{i}" for i in range(n_genes)]  # lower-case on purpose: both sides upper-case
    ctrl = np.round(rng.gamma(0.4, 1.5, n_genes), 1).astype(np.float32)  # many ties and zeros
    ctrl[rng.random(n_genes) < 0.4] = 0.0
    deltas = {g: float(np.round(rng.normal(0, 0.5), 1)) for g in genes}
    controls_all = {"ds": {"genes": genes, "cells": [{"expression": ctrl.tolist()}]}}
    return controls_all, genes, ctrl, deltas


def _ours(controls_all, deltas, pert):
    genes = [g.upper() for g in controls_all["ds"]["genes"]]
    ctrl = np.array(controls_all["ds"]["cells"][0]["expression"], dtype=np.float32)
    base = prompts.mean_shift_baseline(ctrl, genes, deltas)
    return prompts.build_prompt(
        perturbation=pert,
        source_genes=prompts.top_genes(ctrl, genes),
        mean_global_genes=prompts.top_genes(base, genes),
    )


@pytest.mark.parametrize("seed", [0, 1, 2, 3])
def test_prompt_byte_identical_to_card_reference(seed):
    controls_all, _, _, deltas = _synthetic(seed)
    pert = "Drug name: X\nDrug SMILES: CCO\nConcentration: 0.5 uM"
    g, c, b = Card.load_control_cell(controls_all, "ds", 0, deltas)
    ref = Card.build_prompt(pert, g, c, b)
    ours = _ours(controls_all, deltas, pert)
    assert ours.text == ref
    assert prompts.wrap_turn(ours) == Card.wrap(ref)


def test_preamble_matches_card():
    assert prompts.PREAMBLE == Card.PREAMBLE


def test_top_genes_excludes_non_positive_and_caps_k():
    genes = ["A", "B", "C", "D"]
    assert prompts.top_genes(np.array([0.0, 3.0, -1.0, 1.0]), genes) == ["B", "D"]
    assert prompts.top_genes(np.array([4.0, 3.0, 2.0, 1.0]), genes, k=2) == ["A", "B"]


def test_mean_shift_baseline_clips_at_zero_and_is_case_insensitive():
    base = prompts.mean_shift_baseline(np.array([1.0, 0.5]), ["a", "B"], {"A": -2.0, "b": 0.25})
    np.testing.assert_allclose(base, [0.0, 0.75])


def test_mean_shift_baseline_missing_gene_raises():
    with pytest.raises(KeyError):
        prompts.mean_shift_baseline(np.array([1.0]), ["A"], {"B": 0.0})


def test_cell_sentence_delegates_to_top_genes():
    v = np.array([0.0, 2.0, 1.0])
    assert preprocess.cell_sentence(v, ["A", "B", "C"]) == ["B", "C"]


def test_validate_accepts_built_prompt():
    controls_all, _, _, deltas = _synthetic(0)
    prompts.validate_prompt(_ours(controls_all, deltas, "Drug name: X"))


@pytest.mark.parametrize(
    "mutate, msg",
    [
        (lambda t: t.replace("\n\nSource: ", "\nSource: "), "Source"),
        (lambda t: t.replace("\nTarget: ", "\n"), "Target"),
        (lambda t: t[len(prompts.PREAMBLE):], "preamble"),
        (lambda t: t.rstrip(), "does not end"),
        (lambda t: prompts.wrap_turn(t), "already turn-wrapped"),
        (lambda t: t + "<|think|>", "thinking"),
    ],
)
def test_validate_rejects_malformed(mutate, msg):
    controls_all, _, _, deltas = _synthetic(0)
    good = _ours(controls_all, deltas, "Drug name: X").text
    with pytest.raises(ValueError, match=msg):
        prompts.validate_prompt(mutate(good))


def test_validate_rejects_out_of_order():
    t = (
        f"{prompts.PREAMBLE}\n\nDrug name: X\n\n"
        "Mean Global prediction: A B\n\nSource: A B\nTarget: "
    )
    with pytest.raises(ValueError, match="out of order"):
        prompts.validate_prompt(t)
