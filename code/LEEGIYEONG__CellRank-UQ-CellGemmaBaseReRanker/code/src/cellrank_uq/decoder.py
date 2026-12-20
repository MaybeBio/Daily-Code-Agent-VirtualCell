"""CPU Stage 2 ExpressionDecoder and +GENE/-GENE output parser."""

from __future__ import annotations

import json
from typing import Any

import numpy as np
import safetensors.torch
import torch
from huggingface_hub import hf_hub_download
from torch import nn

# Task one-hot encoding for the `mean_global` residual task.
_MEAN_GLOBAL_TASK_ONE_HOT = [0.0] * 7 + [1.0]


class ExpressionDecoder(nn.Module):
    """MLP that reconstructs expression deltas from rank features and baseline expression."""

    def __init__(
        self,
        input_dim: int,
        hidden_dims: list[int],
        max_exp_arg: float = 88.0,
    ) -> None:
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers: list[nn.Module] = [self.bn0]
        d = input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(
        self, features: torch.Tensor, control_expression: torch.Tensor
    ) -> torch.Tensor:
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def load_decoder(
    name: str = "tahoe", repo_id: str = "google/cellgemma-e4b"
) -> tuple[ExpressionDecoder, dict[str, float]]:
    """Load dataset-specific ExpressionDecoder on CPU and its global mean deltas."""
    cfg_path = hf_hub_download(repo_id=repo_id, filename=f"decoders/{name}/config.json")
    with open(cfg_path, encoding="utf-8") as f:
        cfg = json.load(f)

    decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    weights_path = hf_hub_download(
        repo_id=repo_id, filename=f"decoders/{name}/model.safetensors"
    )
    state_dict = safetensors.torch.load_file(weights_path, device="cpu")
    decoder.load_state_dict(state_dict)

    deltas_path = hf_hub_download(
        repo_id=repo_id, filename=f"decoders/{name}/mean_delta_global.json"
    )
    with open(deltas_path, encoding="utf-8") as f:
        mean_deltas = json.load(f)

    return decoder.to("cpu").eval(), mean_deltas


def parse_output_sentence(
    sentence: str, gene_to_idx: dict[str, int]
) -> tuple[list[str], list[str]]:
    """Split Stage 1 output into known upregulated and downregulated HGNC symbols."""
    tokens = sentence.split()
    up = [t[1:].upper() for t in tokens if len(t) > 1 and t.startswith("+")]
    down = [t[1:].upper() for t in tokens if len(t) > 1 and t.startswith("-")]
    up = [g for g in up if g in gene_to_idx]
    down = [g for g in down if g in gene_to_idx]
    return up, down


def analyze_parsed_tokens(
    sentence: str, gene_to_idx: dict[str, int]
) -> dict[str, Any]:
    """Compute token validity statistics for Verification Gate M1."""
    tokens = sentence.split()
    signed_raw = [t for t in tokens if len(t) > 1 and t[0] in ("+", "-")]
    up, down = parse_output_sentence(sentence, gene_to_idx)
    valid_count = len(up) + len(down)
    signed_tokens = len(signed_raw)
    valid_ratio = valid_count / signed_tokens if signed_tokens > 0 else 0.0
    unknown_tokens = [t for t in signed_raw if t[1:].upper() not in gene_to_idx]
    has_garbled = (
        ("\ufffd" in sentence)
        or any(t.lstrip("+-").lower() in {"nan", "inf", "-inf"} for t in tokens)
        or (len(tokens) == 0)
    )
    return {
        "total_tokens": len(tokens),
        "signed_tokens": signed_tokens,
        "valid_up": len(up),
        "valid_down": len(down),
        "valid_count": valid_count,
        "valid_ratio": valid_ratio,
        "unknown_tokens": unknown_tokens,
        "has_garbled": has_garbled,
    }


def reconstruct_expression(
    response_text: str,
    gene_names: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
    decoder: ExpressionDecoder,
) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(predicted_expr, predicted_lfc)`` on CPU using ``ExpressionDecoder``."""
    gene_to_idx = {g: i for i, g in enumerate(gene_names)}
    up, down = parse_output_sentence(response_text, gene_to_idx)

    residual_vec = np.zeros_like(baseline, dtype=np.float32)
    if up or down:
        features: list[list[float]] = []
        ctrl_vals: list[float] = []
        indices: list[int] = []
        for is_up, genes in ((1.0, up), (0.0, down)):
            for rank, gene in enumerate(genes):
                idx = gene_to_idx[gene]
                features.append(
                    [is_up, float(rank), float(len(up)), float(len(down))]
                    + _MEAN_GLOBAL_TASK_ONE_HOT
                )
                ctrl_vals.append(float(baseline[idx]))
                indices.append(idx)

        with torch.no_grad():
            deltas = decoder(
                torch.tensor(features, dtype=torch.float32, device="cpu"),
                torch.tensor(ctrl_vals, dtype=torch.float32, device="cpu"),
            )
        residual_vec[indices] = deltas.cpu().numpy().flatten().astype(np.float32)

    predicted_expr = (baseline + residual_vec).astype(np.float32)
    predicted_lfc = (predicted_expr - ctrl_expr).astype(np.float32)
    return predicted_expr, predicted_lfc
