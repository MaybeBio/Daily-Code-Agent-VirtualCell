"""Prompt construction utilities matching the official CellGemma format."""

from __future__ import annotations

import json
from typing import Any

import numpy as np
from huggingface_hub import hf_hub_download
from rdkit import Chem

PROMPT_INSTRUCTION = (
    "Examine how the single-cell sample, captured in 'Source:', responds"
    " transcriptionally to the perturbation under the stated experimental"
    " conditions. You are given the dataset-wide average prediction in 'Mean"
    " Global prediction:' and you need to predict the residual from that mean"
    " to the true final expression."
)


def canonicalize_smiles(smiles: str) -> str:
    """Return RDKit canonical isomeric SMILES, raising ValueError if invalid."""
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES must be a non-empty string.")
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        raise ValueError(f"Invalid SMILES string: {smiles!r}")
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def load_controls_sample(repo_id: str = "google/cellgemma-e4b") -> dict[str, Any]:
    """Download and parse ``controls_sample.json`` from the CellGemma Hub repo."""
    path = hf_hub_download(repo_id=repo_id, filename="controls_sample.json")
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def load_control_cell(
    dataset: str,
    cell_idx: int,
    mean_deltas: dict[str, float],
    controls_data: dict[str, Any] | None = None,
) -> tuple[list[str], np.ndarray, np.ndarray]:
    """Return ``(genes, control_expr, mean_shift_baseline)`` for one control cell."""
    if controls_data is None:
        controls_data = load_controls_sample()
    controls = controls_data[dataset]
    genes = [g.upper() for g in controls["genes"]]
    ctrl_expr = np.array(
        controls["cells"][cell_idx]["expression"], dtype=np.float32
    )
    mean_deltas_upper = {k.upper(): float(v) for k, v in mean_deltas.items()}
    mean_vec = np.array([mean_deltas_upper[g] for g in genes], dtype=np.float32)
    baseline = np.maximum(0.0, ctrl_expr + mean_vec)
    return genes, ctrl_expr, baseline


def build_source_sentence(
    expr: np.ndarray, gene_names: list[str], top_k: int = 1000
) -> str:
    """Format an expression vector into a rank-ordered top-K gene sentence."""
    ranked = [gene_names[i] for i in np.argsort(expr)[::-1] if expr[i] > 0]
    return " ".join(ranked[:top_k])


def drug_perturbation_text(
    drug_name: str,
    smiles: str,
    concentration_um: float,
    canonicalize: bool = True,
) -> str:
    """Format small-molecule perturbation metadata for CellGemma."""
    formatted_smiles = canonicalize_smiles(smiles) if canonicalize else smiles
    return (
        f"Drug name: {drug_name}\n"
        f"Drug SMILES: {formatted_smiles}\n"
        f"Concentration: {concentration_um} uM"
    )


def build_prompt(
    perturbation_text: str,
    gene_names: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
) -> str:
    """Assemble the fixed CellGemma perturbation prompt template."""
    return (
        f"{PROMPT_INSTRUCTION}\n\n"
        f"{perturbation_text}\n\n"
        f"Source: {build_source_sentence(ctrl_expr, gene_names)}\n\n"
        f"Mean Global prediction: {build_source_sentence(baseline, gene_names)}\n"
        "Target: "
    )


def wrap_gemma4_turn(prompt: str) -> str:
    """Wrap raw CellGemma prompt in Gemma 4 turn tokens without ``<bos>``.

    ``llama-server`` automatically prepends ``<bos>``; adding it here would
    duplicate ``<bos>`` and corrupt prompt tokenization.
    """
    if prompt.startswith("<|turn>user\n"):
        return prompt
    return f"<|turn>user\n{prompt}<turn|>\n<|turn>model\n"
