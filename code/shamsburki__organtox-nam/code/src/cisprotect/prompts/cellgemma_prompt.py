"""Exact verbatim prompt builder and output parser for google/cellgemma-e4b.

Matches Google DeepMind's official CellGemma model card specification:
- Input expression: pseudobulked raw counts -> protein-coding genes -> library-size normalized -> log1p
- Uppercase HGNC gene symbols
- Source: top 1,000 genes with expression > 0, ranked descending
- Mean Global prediction: top 1,000 genes of max(0, control + mean_delta_global)
- Combinatorial perturbations: each perturbation block stacked sequentially in full
- Turn wrapper: <bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n (add_special_tokens=False)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Mapping, Sequence

import numpy as np

# Verbatim preamble from google/cellgemma-e4b README.md — do NOT modify wording.
PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)


@dataclass(frozen=True)
class DrugSpec:
    """Small-molecule perturbation specification."""

    name: str
    smiles: str
    concentration_um: float

    def to_block(self) -> str:
        """Format drug perturbation exactly as seen during CellGemma training."""
        conc_str = f"{self.concentration_um:g} uM"
        return (
            f"Drug name: {self.name}\n"
            f"Drug SMILES: {self.smiles}\n"
            f"Concentration: {conc_str}"
        )


def format_combinatorial_drugs(drugs: Sequence[DrugSpec]) -> str:
    """Stack one or more DrugSpec blocks sequentially per CellGemma combinatorial format."""
    if not drugs:
        raise ValueError("At least one DrugSpec is required.")
    return "\n".join(drug.to_block() for drug in drugs)


def normalize_pseudobulk(
    counts: np.ndarray,
    target_sum: float = 1e4,
) -> np.ndarray:
    """Library-size normalize raw pseudobulk counts and apply log1p."""
    arr = np.asarray(counts, dtype=np.float32)
    arr = np.maximum(arr, 0.0)
    total = float(arr.sum())
    if total <= 0.0:
        return np.zeros_like(arr, dtype=np.float32)
    normed = (arr / total) * float(target_sum)
    return np.log1p(normed).astype(np.float32)


def compute_mean_shift_baseline(
    ctrl_expr: np.ndarray,
    genes: Sequence[str],
    mean_deltas: Mapping[str, float] | None = None,
) -> np.ndarray:
    """Compute max(0, control + mean_delta_global) aligned to gene list.

    When mean_deltas is None or a gene is absent from mean_deltas, its mean shift defaults to 0.0.
    """
    ctrl = np.asarray(ctrl_expr, dtype=np.float32)
    if not mean_deltas:
        return np.maximum(0.0, ctrl).astype(np.float32)
    upper_deltas = {k.upper(): float(v) for k, v in mean_deltas.items()}
    shift = np.array([upper_deltas.get(g.upper(), 0.0) for g in genes], dtype=np.float32)
    return np.maximum(0.0, ctrl + shift).astype(np.float32)


def top_genes_sentence(
    expr: np.ndarray,
    genes: Sequence[str],
    k: int = 1000,
) -> str:
    """Format top-k strictly positive expressed genes, highest first, as a space-separated sentence."""
    arr = np.asarray(expr, dtype=np.float32)
    if len(arr) != len(genes):
        raise ValueError(f"Expression length ({len(arr)}) != genes length ({len(genes)}).")
    order = np.argsort(arr, kind="mergesort")[::-1]
    ranked = [genes[i].upper() for i in order if arr[i] > 0.0]
    return " ".join(ranked[:k])


def build_cellgemma_prompt(
    perturbation_text: str,
    genes: Sequence[str],
    ctrl_expr: np.ndarray,
    baseline_expr: np.ndarray | None = None,
    top_k: int = 1000,
) -> str:
    """Assemble the exact Stage 1 CellGemma prompt."""
    base = ctrl_expr if baseline_expr is None else baseline_expr
    src_sentence = top_genes_sentence(ctrl_expr, genes, k=top_k)
    mean_sentence = top_genes_sentence(base, genes, k=top_k)
    return (
        f"{PREAMBLE}\n\n"
        f"{perturbation_text.strip()}\n\n"
        f"Source: {src_sentence}\n\n"
        f"Mean Global prediction: {mean_sentence}\n"
        "Target: "
    )


def wrap_gemma4_turn(prompt: str) -> str:
    """Wrap raw prompt in exact Gemma 4 non-conversational turn markers.

    Tokenize with add_special_tokens=False to avoid duplicating <bos>.
    """
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def parse_residual_genes(
    generated_text: str,
    valid_genes: Iterable[str] | None = None,
) -> tuple[list[str], list[str]]:
    """Parse Stage 1 output into rank-ordered (upregulated, downregulated) gene lists.

    Deduplicates while preserving first-seen rank order (earlier tokens = larger predicted shift).
    """
    valid_set = {g.upper() for g in valid_genes} if valid_genes is not None else None
    up: list[str] = []
    down: list[str] = []
    seen_up: set[str] = set()
    seen_down: set[str] = set()

    for raw_tok in generated_text.split():
        tok = raw_tok.strip().rstrip(",;.")
        if len(tok) < 2:
            continue
        sign, gene = tok[0], tok[1:].upper()
        if valid_set is not None and gene not in valid_set:
            continue
        if sign == "+" and gene not in seen_up:
            seen_up.add(gene)
            up.append(gene)
        elif sign == "-" and gene not in seen_down:
            seen_down.add(gene)
            down.append(gene)
    return up, down
