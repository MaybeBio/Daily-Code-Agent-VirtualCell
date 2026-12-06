"""Shared CellGemma prompt construction, DEG token parsing, and ExpressionDecoder utilities."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import safetensors.torch
import torch
from torch import nn

MODEL_ID = "google/cellgemma-e4b"

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

MEAN_GLOBAL_TASK_ONE_HOT = [0.0] * 7 + [1.0]


class ExpressionDecoder(nn.Module):
    """Official CellGemma Stage 2 MLP decoder predicting expression change relative to baseline."""

    def __init__(self, input_dim: int, hidden_dims: List[int], max_exp_arg: float = 88.0):
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers: List[nn.Module] = [self.bn0]
        d = input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features: torch.Tensor, control_expression: torch.Tensor) -> torch.Tensor:
        eps = 1e-6
        ctrl = control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def load_decoder_from_dir(assets_dir: Path, name: str) -> Tuple[ExpressionDecoder, Dict[str, float]]:
    """Load ExpressionDecoder weights and global mean deltas from local assets directory."""
    dec_dir = assets_dir / "decoders" / name
    with open(dec_dir / "config.json", encoding="utf-8") as f:
        cfg = json.load(f)
    decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    state = safetensors.torch.load_file(str(dec_dir / "model.safetensors"))
    decoder.load_state_dict(state)
    decoder.eval()
    with open(dec_dir / "mean_delta_global.json", encoding="utf-8") as f:
        mean_deltas = {k.upper(): float(v) for k, v in json.load(f).items()}
    return decoder, mean_deltas


def compute_mean_shift_baseline(
    genes: List[str], ctrl_expr: np.ndarray, mean_deltas: Dict[str, float]
) -> np.ndarray:
    """Compute non-negative mean-shift baseline expression vector."""
    mean_vec = np.array([mean_deltas.get(g, 0.0) for g in genes], dtype=np.float32)
    return np.maximum(0.0, ctrl_expr + mean_vec)


def top_genes(v: np.ndarray, genes: List[str], k: int = 1000) -> str:
    """Format the top-k expressed genes (>0), highest first, as a space-separated string."""
    ranked = [genes[i] for i in np.argsort(v)[::-1] if v[i] > 0]
    return " ".join(ranked[:k])


def build_prompt(
    perturbation_text: str, genes: List[str], ctrl_expr: np.ndarray, baseline: np.ndarray
) -> str:
    """Build exact CellGemma user prompt."""
    return (
        f"{PREAMBLE}\n\n{perturbation_text.strip()}\n\n"
        f"Source: {top_genes(ctrl_expr, genes)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes)}\n"
        "Target: "
    )


def wrap_gemma4_turn(prompt: str) -> str:
    """Wrap prompt in exact Gemma 4 user/model turn tags without thinking mode."""
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def parse_genes(text: str, gene_to_idx: Dict[str, int]) -> Tuple[List[str], List[str], int]:
    """Split generated text into valid ordered (up_genes, down_genes, n_invalid_tokens).

    Deduplicates while preserving first-occurrence rank order.
    """
    tokens = text.strip().split()
    up: List[str] = []
    down: List[str] = []
    seen_up = set()
    seen_down = set()
    n_invalid = 0
    for tok in tokens:
        if tok.startswith("+") and len(tok) > 1:
            g = tok[1:].upper()
            if g in gene_to_idx:
                if g not in seen_up:
                    up.append(g)
                    seen_up.add(g)
            else:
                n_invalid += 1
        elif tok.startswith("-") and len(tok) > 1:
            g = tok[1:].upper()
            if g in gene_to_idx:
                if g not in seen_down:
                    down.append(g)
                    seen_down.add(g)
            else:
                n_invalid += 1
        else:
            n_invalid += 1
    return up, down, n_invalid


def reconstruct_expression(
    up: List[str],
    down: List[str],
    genes: List[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
    decoder: ExpressionDecoder,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Run Stage 2 ExpressionDecoder to get (predicted_expr, total_lfc, residual_vec)."""
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    residual_vec = np.zeros_like(baseline, dtype=np.float32)
    if up or down:
        features = []
        ctrl_vals = []
        indices = []
        for is_up, g_list in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(g_list):
                idx = gene_to_idx.get(g)
                if idx is None:
                    continue
                features.append(
                    [is_up, float(rank), float(len(up)), float(len(down))] + MEAN_GLOBAL_TASK_ONE_HOT
                )
                ctrl_vals.append(float(baseline[idx]))
                indices.append(idx)
        if features:
            with torch.no_grad():
                deltas = decoder(
                    torch.tensor(features, dtype=torch.float32),
                    torch.tensor(ctrl_vals, dtype=torch.float32),
                )
            residual_vec[indices] = deltas.cpu().numpy().flatten()
    predicted_expr = baseline + residual_vec
    total_lfc = predicted_expr - ctrl_expr
    return predicted_expr, total_lfc, residual_vec
