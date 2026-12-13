"""Frozen google/cellgemma-e4b (A_prior) & official Stage-2 ExpressionDecoder for Norman CRISPRa."""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

import numpy as np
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
_MEAN_GLOBAL_TASK_ONE_HOT = [0.0] * 7 + [1.0]

# Standard HGNC symbol updates for 2019 Norman aliases absent from 2026 kg_sentences.json
_HGNC_ALIAS_FALLBACK = {
    "C19ORF26": "CBARP",
    "C3ORF72": "FOXL2NB",
    "KIAA1804": "MAP3K21",
    "RHOXF2BB": "RHOXF2B",
    "S1PR2": "S1PR2",
    "ZBTB10": "ZBTB10",
}


class ExpressionDecoder(nn.Module):
    """Official CellGemma Stage-2 per-gene scalar MLP decoder with exponential non-negativity clamp."""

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
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def load_hf_json(filename: str, repo_id: str = MODEL_ID) -> Any:
    from huggingface_hub import hf_hub_download

    return json.loads(Path(hf_hub_download(repo_id, filename)).read_text(encoding="utf-8"))


def load_norman_decoder(repo_id: str = MODEL_ID) -> tuple[ExpressionDecoder, dict[str, float]]:
    import safetensors.torch
    from huggingface_hub import hf_hub_download

    cfg = load_hf_json("decoders/norman/config.json", repo_id)
    decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    weights = hf_hub_download(repo_id, "decoders/norman/model.safetensors")
    decoder.load_state_dict(safetensors.torch.load_file(weights))
    mean_deltas = {k.upper(): float(v) for k, v in load_hf_json("decoders/norman/mean_delta_global.json", repo_id).items()}
    return decoder.eval(), mean_deltas


def load_kg_sentences(repo_id: str = MODEL_ID) -> dict[str, str]:
    raw = load_hf_json("kg_sentences.json", repo_id)
    return {k.upper(): str(v).strip() for k, v in raw.items()}


def format_crispra_perturbation(genes: list[str], kg_sentences: dict[str, str], prefix: str = "Gene activation:") -> str:
    """Format single or combinatorial CRISPRa perturbation using official kg_sentences.json entries."""
    lines = []
    for g in genes:
        gu = g.upper()
        sent = kg_sentences.get(gu)
        if sent is None and gu in _HGNC_ALIAS_FALLBACK:
            sent = kg_sentences.get(_HGNC_ALIAS_FALLBACK[gu])
        lines.append(f"{prefix} {sent if sent else gu}")
    return "\n".join(lines)


def build_source_sentence(expr: np.ndarray, gene_names: list[str], top_k: int = 1000) -> str:
    idx = np.argsort(expr)[::-1]
    return " ".join([gene_names[i] for i in idx if expr[i] > 0][:top_k])


def build_cellgemma_prompt(
    perturbation_text: str,
    gene_names: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
    source_sentence: str | None = None,
    baseline_sentence: str | None = None,
) -> str:
    """Strict official CellGemma prompt template (zero system prompt, zero think token)."""
    src = source_sentence if source_sentence is not None else build_source_sentence(ctrl_expr, gene_names)
    bline = baseline_sentence if baseline_sentence is not None else build_source_sentence(baseline, gene_names)
    return (
        f"{PREAMBLE}\n\n"
        f"{perturbation_text}\n\n"
        f"Source: {src}\n\n"
        f"Mean Global prediction: {bline}\n"
        "Target: "
    )


def wrap_gemma4_turn(prompt: str) -> str:
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def parse_output_sentence(sentence: str, gene_to_idx: dict[str, int]) -> tuple[list[str], list[str]]:
    """Parse ranked +GENE / -GENE tokens in rank order (first-occurrence collision guard)."""
    tokens = (sentence or "").split()
    up: list[str] = []
    down: list[str] = []
    seen_up: set[str] = set()
    seen_down: set[str] = set()
    for t in tokens:
        if t.startswith("+"):
            g = t[1:].upper()
            if g in gene_to_idx and g not in seen_up:
                up.append(g)
                seen_up.add(g)
        elif t.startswith("-"):
            g = t[1:].upper()
            if g in gene_to_idx and g not in seen_down:
                down.append(g)
                seen_down.add(g)
    return up, down


def reconstruct_expression(
    response_text: str,
    gene_names: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
    decoder: ExpressionDecoder,
) -> tuple[np.ndarray, np.ndarray, list[str], list[str]]:
    """Reconstruct continuous (predicted_expr, predicted_delta, up_genes, down_genes) via ExpressionDecoder."""
    gene_to_idx = {g: i for i, g in enumerate(gene_names)}
    up, down = parse_output_sentence(response_text, gene_to_idx)
    residual_vec = np.zeros_like(baseline, dtype=np.float32)
    if up or down:
        feats, cvals, idxs = [], [], []
        seen_idx: set[int] = set()
        for is_up, gl in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(gl):
                idx = gene_to_idx[g]
                if idx in seen_idx:
                    continue
                seen_idx.add(idx)
                feats.append([is_up, float(rank), float(len(up)), float(len(down))] + _MEAN_GLOBAL_TASK_ONE_HOT)
                cvals.append(float(baseline[idx]))
                idxs.append(idx)
        if feats:
            with torch.no_grad():
                deltas = decoder(
                    torch.tensor(feats, dtype=torch.float32),
                    torch.tensor(cvals, dtype=torch.float32),
                )
            residual_vec[idxs] = deltas.cpu().numpy().flatten()
    predicted_expr = np.maximum(0.0, baseline + residual_vec).astype(np.float32)
    predicted_delta = (predicted_expr - ctrl_expr).astype(np.float32)
    return predicted_expr, predicted_delta, up, down


def run_batched_cellgemma_cache(
    pert_names: list[str],
    gene_names: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
    decoder: ExpressionDecoder,
    kg_sentences: dict[str, str],
    cache_jsonl: Path,
    batch_size: int = 12,
    max_new_tokens: int = 2048,
    temperature: float = 0.7,
    seed: int = 42,
    prefix: str = "Gene activation:",
) -> tuple[dict[str, dict[str, Any]], dict[str, float]]:
    """Run frozen google/cellgemma-e4b in bfloat16 batches with incremental JSONL caching & resume."""
    from transformers import AutoModelForCausalLM, AutoTokenizer

    cached: dict[str, dict[str, Any]] = {}
    if cache_jsonl.exists():
        for line in cache_jsonl.read_text(encoding="utf-8").splitlines():
            if line.strip():
                rec = json.loads(line)
                cached[rec["perturbation"]] = rec

    pending = [p for p in pert_names if p not in cached]
    telemetry = {"n_total": len(pert_names), "n_resumed": len(cached), "n_generated": 0, "peak_vram_gb": 0.0, "sec_per_pert": 0.0, "gen_wall_s": 0.0}
    if not pending:
        return cached, telemetry

    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
        torch.cuda.reset_peak_memory_stats()

    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    tokenizer.padding_side = "left"
    if tokenizer.pad_token_id is None:
        tokenizer.pad_token_id = tokenizer.eos_token_id
    model = AutoModelForCausalLM.from_pretrained(MODEL_ID, device_map="auto", dtype=torch.bfloat16).eval()
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")

    src_sent = build_source_sentence(ctrl_expr, gene_names)
    base_sent = build_source_sentence(baseline, gene_names)
    t_gen0 = time.time()

    for b_start in range(0, len(pending), batch_size):
        batch = pending[b_start : b_start + batch_size]
        wrapped_prompts = []
        for p in batch:
            gs = [g.upper() for g in p.replace("+", "_").split("_")]
            pt = format_crispra_perturbation(gs, kg_sentences, prefix=prefix)
            wrapped_prompts.append(wrap_gemma4_turn(build_cellgemma_prompt(pt, gene_names, ctrl_expr, baseline, src_sent, base_sent)))

        tb = time.time()
        enc = tokenizer(wrapped_prompts, return_tensors="pt", padding=True, add_special_tokens=False).to(model.device)
        in_len = enc["input_ids"].shape[1]
        with torch.inference_mode():
            out = model.generate(
                **enc,
                max_new_tokens=max_new_tokens,
                do_sample=True,
                temperature=temperature,
                pad_token_id=tokenizer.pad_token_id,
                eos_token_id=[tokenizer.eos_token_id, eot_id],
            )
        dt_b = time.time() - tb

        with cache_jsonl.open("a", encoding="utf-8") as f:
            for i, p in enumerate(batch):
                gen_ids = out[i, in_len:]
                # Trim padding/EOS cleanly
                text = tokenizer.decode(gen_ids, skip_special_tokens=True).strip()
                pred_expr, pred_delta, up, down = reconstruct_expression(text, gene_names, ctrl_expr, baseline, decoder)
                rec = {
                    "perturbation": p,
                    "gen_tokens": int((gen_ids != tokenizer.pad_token_id).sum().item()),
                    "n_up": len(up),
                    "n_down": len(down),
                    "up_genes": up,
                    "down_genes": down,
                    "response_text": text,
                    "batch_sec_per_pert": round(dt_b / len(batch), 2),
                }
                cached[p] = rec
                f.write(json.dumps(rec) + "\n")

        done_n = b_start + len(batch)
        vram_now = (torch.cuda.max_memory_allocated() / (1024**3)) if torch.cuda.is_available() else 0.0
        print(
            f"[CellGemma A_prior] {done_n:3d}/{len(pending)} ({dt_b:.1f}s, {dt_b/len(batch):.1f}s/pert) | "
            f"VRAM={vram_now:.2f}GB | elapsed={time.time()-t_gen0:.0f}s",
            flush=True,
        )

    gen_wall = time.time() - t_gen0
    telemetry["n_generated"] = len(pending)
    telemetry["gen_wall_s"] = round(gen_wall, 2)
    telemetry["sec_per_pert"] = round(gen_wall / max(len(pending), 1), 2)
    telemetry["peak_vram_gb"] = round((torch.cuda.max_memory_allocated() / (1024**3)), 2) if torch.cuda.is_available() else 0.0

    del model
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    return cached, telemetry
