"""CellGemma local inference engine for Apple Silicon (MLX Stage 1 + PyTorch Stage 2 Decoder).

Uses:
- Stage 1 (LLM): `galinilin/cellgemma-e4b-MLX-8bit` via `mlx-lm` (~8-9 GB unified memory)
- Stage 2 (Decoder & Metadata): Official `google/cellgemma-e4b` ExpressionDecoders,
  `kg_sentences.json`, and `controls_sample.json`.
"""

from __future__ import annotations

import json
import time
from dataclasses import dataclass
from typing import Optional

import numpy as np
import safetensors.torch
import torch
from huggingface_hub import hf_hub_download
from mlx_lm import generate as mlx_generate
from mlx_lm import load as mlx_load
from mlx_lm.sample_utils import make_sampler
from torch import nn

OFFICIAL_REPO_ID = "google/cellgemma-e4b"
DEFAULT_MLX_MODEL_ID = "galinilin/cellgemma-e4b-MLX-8bit"

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)


def load_hf_json(filename: str, repo_id: str = OFFICIAL_REPO_ID) -> dict:
    """Download and parse a JSON file from the official CellGemma Hugging Face repo."""
    path = hf_hub_download(repo_id, filename)
    with open(path, encoding="utf-8") as f:
        return json.load(f)


class ExpressionDecoder(nn.Module):
    """Official CellGemma Stage 2 MLP decoder mapping ranked +GENE/-GENE to deltas."""

    def __init__(self, input_dim: int, hidden_dims: list[int], max_exp_arg: float = 88.0):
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

    def forward(self, features: torch.Tensor, control_expression: torch.Tensor) -> torch.Tensor:
        eps = 1e-6
        ctrl = control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


@dataclass
class PredictionResult:
    perturbation_label: str
    dataset: str
    raw_text: str
    up_genes: list[str]
    down_genes: list[str]
    predicted_expr: np.ndarray
    predicted_lfc: np.ndarray
    genes: list[str]
    elapsed_sec: float


class CellGemmaEngine:
    """Local Apple Silicon CellGemma runner combining MLX Stage 1 and official Stage 2."""

    def __init__(self, mlx_model_id: str = DEFAULT_MLX_MODEL_ID):
        self.mlx_model_id = mlx_model_id
        self.model = None
        self.tokenizer = None
        self._kg_sentences: Optional[dict[str, str]] = None
        self._controls_sample: Optional[dict] = None
        self._decoders: dict[str, tuple[ExpressionDecoder, dict[str, float]]] = {}

    def load_llm(self) -> None:
        if self.model is None:
            print(f"[CellGemma] Loading MLX Stage 1 model: {self.mlx_model_id} ...")
            t0 = time.time()
            self.model, self.tokenizer = mlx_load(self.mlx_model_id)
            print(f"[CellGemma] Loaded in {time.time() - t0:.1f}s")

    @property
    def kg_sentences(self) -> dict[str, str]:
        if self._kg_sentences is None:
            self._kg_sentences = load_hf_json("kg_sentences.json")
        return self._kg_sentences

    @property
    def controls_sample(self) -> dict:
        if self._controls_sample is None:
            self._controls_sample = load_hf_json("controls_sample.json")
        return self._controls_sample

    def load_decoder(self, dataset: str) -> tuple[ExpressionDecoder, dict[str, float]]:
        if dataset not in self._decoders:
            cfg = load_hf_json(f"decoders/{dataset}/config.json")
            decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
            weights_path = hf_hub_download(
                OFFICIAL_REPO_ID, f"decoders/{dataset}/model.safetensors"
            )
            decoder.load_state_dict(safetensors.torch.load_file(weights_path))
            decoder.eval()
            mean_deltas_raw = load_hf_json(f"decoders/{dataset}/mean_delta_global.json")
            mean_deltas = {k.upper(): float(v) for k, v in mean_deltas_raw.items()}
            self._decoders[dataset] = (decoder, mean_deltas)
        return self._decoders[dataset]

    def format_knockdown(self, gene: str) -> str:
        g = gene.upper()
        if g not in self.kg_sentences:
            raise KeyError(f"Gene '{g}' not found in official kg_sentences.json")
        return f"Gene knockdown: {self.kg_sentences[g].strip()}"

    def format_cytokine(self, gene: str) -> str:
        g = gene.upper()
        if g not in self.kg_sentences:
            raise KeyError(f"Cytokine gene '{g}' not found in official kg_sentences.json")
        return f"{g}: {self.kg_sentences[g].strip()}"

    def format_combinatorial_knockdown(self, genes: list[str]) -> str:
        return "\n".join(self.format_knockdown(g) for g in genes)

    @staticmethod
    def top_genes(v: np.ndarray, genes: list[str], k: int = 1000) -> str:
        ranked = [genes[i] for i in np.argsort(v)[::-1] if v[i] > 0]
        return " ".join(ranked[:k])

    @staticmethod
    def build_prompt(
        perturbation_text: str,
        genes: list[str],
        ctrl_expr: np.ndarray,
        baseline: np.ndarray,
    ) -> str:
        return (
            f"{PREAMBLE}\n\n{perturbation_text}\n\n"
            f"Source: {CellGemmaEngine.top_genes(ctrl_expr, genes)}\n\n"
            f"Mean Global prediction: {CellGemmaEngine.top_genes(baseline, genes)}\n"
            "Target: "
        )

    @staticmethod
    def parse_genes(text: str, gene_to_idx: dict[str, int]) -> tuple[list[str], list[str]]:
        tokens = text.split()
        up_seen, down_seen = set(), set()
        up, down = [], []
        for t in tokens:
            if t.startswith("+"):
                g = t[1:].upper()
                if g in gene_to_idx and g not in up_seen:
                    up.append(g)
                    up_seen.add(g)
            elif t.startswith("-"):
                g = t[1:].upper()
                if g in gene_to_idx and g not in down_seen:
                    down.append(g)
                    down_seen.add(g)
        return up, down

    def generate_stage1(
        self,
        prompt: str,
        temperature: float = 0.7,
        max_tokens: int = 2048,
    ) -> tuple[str, float]:
        self.load_llm()
        wrapped = f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
        prompt_ids = self.tokenizer.encode(wrapped, add_special_tokens=False)
        sampler = make_sampler(temp=temperature)
        t0 = time.time()
        text = mlx_generate(
            self.model,
            self.tokenizer,
            prompt=prompt_ids,
            max_tokens=max_tokens,
            sampler=sampler,
            verbose=False,
        )
        elapsed = time.time() - t0
        # Strip trailing turn marker if present
        if "<turn|>" in text:
            text = text.split("<turn|>")[0]
        return text.strip(), elapsed

    def reconstruct_stage2(
        self,
        text: str,
        genes: list[str],
        ctrl_expr: np.ndarray,
        baseline: np.ndarray,
        decoder: ExpressionDecoder,
    ) -> tuple[list[str], list[str], np.ndarray, np.ndarray]:
        gene_to_idx = {g: i for i, g in enumerate(genes)}
        up, down = self.parse_genes(text, gene_to_idx)
        residual_vec = np.zeros_like(baseline, dtype=np.float32)
        if up or down:
            task_oh = [0.0] * 7 + [1.0]
            feats, ctrl_vals, idxs = [], [], []
            for is_up, g_list in ((1.0, up), (0.0, down)):
                for rank, g in enumerate(g_list):
                    idx = gene_to_idx[g]
                    feats.append(
                        [is_up, float(rank), float(len(up)), float(len(down))] + task_oh
                    )
                    ctrl_vals.append(float(baseline[idx]))
                    idxs.append(idx)
            with torch.no_grad():
                deltas = decoder(
                    torch.tensor(feats, dtype=torch.float32),
                    torch.tensor(ctrl_vals, dtype=torch.float32),
                )
            residual_vec[idxs] = deltas.cpu().numpy().flatten()
        predicted_expr = baseline + residual_vec
        predicted_lfc = predicted_expr - ctrl_expr
        return up, down, predicted_expr, predicted_lfc

    def predict_from_profile(
        self,
        dataset: str,
        perturbation_label: str,
        perturbation_text: str,
        genes: list[str],
        ctrl_expr: np.ndarray,
        temperature: float = 0.7,
        max_tokens: int = 2048,
    ) -> PredictionResult:
        decoder, mean_deltas = self.load_decoder(dataset)
        genes_upper = [g.upper() for g in genes]
        mean_vec = np.array(
            [mean_deltas.get(g, 0.0) for g in genes_upper], dtype=np.float32
        )
        baseline = np.maximum(0.0, ctrl_expr.astype(np.float32) + mean_vec)
        prompt = self.build_prompt(perturbation_text, genes_upper, ctrl_expr, baseline)
        raw_text, elapsed = self.generate_stage1(
            prompt, temperature=temperature, max_tokens=max_tokens
        )
        up, down, pred_expr, pred_lfc = self.reconstruct_stage2(
            raw_text, genes_upper, ctrl_expr, baseline, decoder
        )
        return PredictionResult(
            perturbation_label=perturbation_label,
            dataset=dataset,
            raw_text=raw_text,
            up_genes=up,
            down_genes=down,
            predicted_expr=pred_expr,
            predicted_lfc=pred_lfc,
            genes=genes_upper,
            elapsed_sec=elapsed,
        )

    def predict_sample_control(
        self,
        dataset: str,
        perturbation_label: str,
        perturbation_text: str,
        cell_idx: int = 0,
        temperature: float = 0.7,
        max_tokens: int = 2048,
    ) -> PredictionResult:
        controls = self.controls_sample[dataset]
        genes = [g.upper() for g in controls["genes"]]
        ctrl_expr = np.array(controls["cells"][cell_idx]["expression"], dtype=np.float32)
        return self.predict_from_profile(
            dataset=dataset,
            perturbation_label=perturbation_label,
            perturbation_text=perturbation_text,
            genes=genes,
            ctrl_expr=ctrl_expr,
            temperature=temperature,
            max_tokens=max_tokens,
        )
