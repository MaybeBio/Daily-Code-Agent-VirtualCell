"""Two-stage CellGemma local/GPU inference runner with persistent SHA-256 caching."""

from __future__ import annotations

import gc
import hashlib
import json
import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from vitiligo.cellgemma.baselines import BaselineProfile
from vitiligo.cellgemma.decoder import (
    DECODER_TARGET_SUMS,
    DEFAULT_MODEL_ID,
    build_prompt,
    canonicalize_smiles,
    classify_sign_collapse,
    compute_mean_baseline,
    format_crispr_perturbation,
    format_cytokine_perturbation,
    format_drug_perturbation,
    load_decoder_assets,
    load_hf_json,
    normalize_to_log1p,
    reconstruct_expression,
    wrap_gemma4_turn,
)
from vitiligo.logging import get_logger

logger = get_logger(__name__)

DEFAULT_CACHE_DIR = Path("data/cache/cellgemma/predictions")


@dataclass
class PerturbationResult:
    """Complete Stage-1 + Stage-2 CellGemma perturbation prediction for one baseline + treatment."""

    cache_key: str
    model_id: str
    dataset: str
    baseline_id: str
    perturbation_kind: str
    perturbation_name: str
    perturbation_text: str
    smiles: str | None
    concentration_um: float | None
    seed: int
    temperature: float
    max_new_tokens: int
    is_truncated: bool
    input_tokens: int
    output_tokens: int
    elapsed_s: float
    device: str
    dtype: str
    raw_text: str
    up_genes: list[str]
    down_genes: list[str]
    genes: list[str]
    ctrl_expr: np.ndarray
    baseline_expr: np.ndarray
    residual_vec: np.ndarray
    predicted_expr: np.ndarray
    predicted_lfc: np.ndarray

    def to_cache_dict(self) -> dict[str, Any]:
        """Compact JSON-serializable Stage-1 payload (Stage-2 vectors reconstruct in <2ms)."""
        return {
            "cache_key": self.cache_key,
            "model_id": self.model_id,
            "dataset": self.dataset,
            "baseline_id": self.baseline_id,
            "perturbation_kind": self.perturbation_kind,
            "perturbation_name": self.perturbation_name,
            "perturbation_text": self.perturbation_text,
            "smiles": self.smiles,
            "concentration_um": self.concentration_um,
            "seed": self.seed,
            "temperature": self.temperature,
            "max_new_tokens": self.max_new_tokens,
            "is_truncated": self.is_truncated,
            "input_tokens": self.input_tokens,
            "output_tokens": self.output_tokens,
            "elapsed_s": self.elapsed_s,
            "device": self.device,
            "dtype": self.dtype,
            "raw_text": self.raw_text,
        }

    def summary_dict(self, top_n: int = 12) -> dict[str, Any]:
        """Compact summary dictionary suitable for benchmark/screen JSON exports."""
        g2i = {g: i for i, g in enumerate(self.genes)}
        top_up = [
            {
                "gene": g,
                "rank": idx + 1,
                "lfc": round(float(self.predicted_lfc[g2i[g]]), 4),
                "residual": round(float(self.residual_vec[g2i[g]]), 4),
            }
            for idx, g in enumerate(self.up_genes[:top_n])
            if g in g2i
        ]
        top_down = [
            {
                "gene": g,
                "rank": idx + 1,
                "lfc": round(float(self.predicted_lfc[g2i[g]]), 4),
                "residual": round(float(self.residual_vec[g2i[g]]), 4),
            }
            for idx, g in enumerate(self.down_genes[:top_n])
            if g in g2i
        ]
        sc = classify_sign_collapse(self.raw_text)
        return {
            "cache_key": self.cache_key,
            "dataset": self.dataset,
            "baseline_id": self.baseline_id,
            "perturbation_kind": self.perturbation_kind,
            "perturbation_name": self.perturbation_name,
            "smiles": self.smiles,
            "concentration_um": self.concentration_um,
            "n_up": len(self.up_genes),
            "n_down": len(self.down_genes),
            "is_truncated": self.is_truncated,
            "sign_collapse_kind": sc["sign_collapse_kind"],
            "has_sign_collapse": sc["has_sign_collapse"],
            "first_break_word_idx": sc["first_break_word_idx"],
            "output_tokens": self.output_tokens,
            "elapsed_s": round(self.elapsed_s, 2),
            "top_up": top_up,
            "top_down": top_down,
        }


def compute_cache_key(
    *,
    model_id: str,
    dataset: str,
    baseline_id: str,
    prompt: str,
    seed: int,
    temperature: float,
    max_new_tokens: int,
) -> str:
    """Deterministic SHA-256 cache key for a single CellGemma prompt execution."""
    payload = json.dumps(
        {
            "model_id": model_id,
            "dataset": dataset,
            "baseline_id": baseline_id,
            "prompt": prompt,
            "seed": seed,
            "temperature": round(temperature, 4),
            "max_new_tokens": max_new_tokens,
        },
        sort_keys=True,
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:24]


class CellGemmaRunner:
    """Manages CellGemma weights, Stage-2 decoders, KG sentences, and cached batch inference."""

    def __init__(
        self,
        model_id: str = DEFAULT_MODEL_ID,
        cache_dir: Path = DEFAULT_CACHE_DIR,
        hf_token: str | None = None,
        device_override: str | None = None,
    ) -> None:
        self.model_id = model_id
        self.cache_dir = cache_dir
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.hf_token = hf_token or os.environ.get("HF_TOKEN") or None
        self.device_override = device_override

        self._model: Any = None
        self._tokenizer: Any = None
        self._device: str = ""
        self._dtype_name: str = ""
        self._decoders: dict[str, tuple[Any, dict[str, float], list[str]]] = {}
        self._kg_sentences: dict[str, str] | None = None
        self._controls_sample: dict[str, Any] | None = None

    def get_decoder(self, dataset: str) -> tuple[Any, dict[str, float], list[str]]:
        """Lazy-load Stage-2 ExpressionDecoder, mean_delta_global, and gene list for `dataset`."""
        if dataset not in self._decoders:
            logger.info("Loading CellGemma Stage-2 decoder '%s'...", dataset)
            self._decoders[dataset] = load_decoder_assets(
                dataset=dataset,
                model_id=self.model_id,
                token=self.hf_token,
            )
        return self._decoders[dataset]

    def get_kg_sentences(self) -> dict[str, str]:
        """Lazy-load official `kg_sentences.json` for CRISPR/cytokine perturbations."""
        if self._kg_sentences is None:
            raw = load_hf_json("kg_sentences.json", model_id=self.model_id, token=self.hf_token)
            self._kg_sentences = {str(k).upper(): str(v) for k, v in raw.items()}
        return self._kg_sentences

    def get_controls_sample(self) -> dict[str, Any]:
        """Lazy-load official `controls_sample.json` reference cells."""
        if self._controls_sample is None:
            self._controls_sample = load_hf_json(
                "controls_sample.json",
                model_id=self.model_id,
                token=self.hf_token,
            )
        return self._controls_sample

    def _select_device(self) -> tuple[str, Any]:
        import torch

        if self.device_override:
            dev = self.device_override
            if dev == "cpu":
                return "cpu", torch.float32
            return dev, torch.bfloat16
        if torch.cuda.is_available():
            return "cuda", torch.bfloat16
        if torch.backends.mps.is_available():
            return "mps", torch.bfloat16
        return "cpu", torch.float32

    def ensure_model_loaded(self) -> None:
        """Load `google/cellgemma-e4b` onto CUDA, Apple MPS (`eager` attention), or CPU."""
        if self._model is not None and self._tokenizer is not None:
            return
        import torch
        from transformers import AutoModelForCausalLM, AutoTokenizer

        device, dtype = self._select_device()
        logger.info("Loading %s onto %s (%s)...", self.model_id, device, dtype)
        t0 = time.perf_counter()
        self._tokenizer = AutoTokenizer.from_pretrained(self.model_id, token=self.hf_token)
        self._tokenizer.padding_side = "left"

        if device == "mps":
            try:
                loaded: Any = AutoModelForCausalLM.from_pretrained(
                    self.model_id,
                    dtype=dtype,
                    low_cpu_mem_usage=True,
                    attn_implementation="eager",
                    token=self.hf_token,
                )
                model = loaded.to("mps")
            except Exception as exc:
                logger.warning("MPS bf16 load failed (%s); falling back to float16", exc)
                dtype = torch.float16
                loaded = AutoModelForCausalLM.from_pretrained(
                    self.model_id,
                    dtype=dtype,
                    low_cpu_mem_usage=True,
                    attn_implementation="eager",
                    token=self.hf_token,
                )
                model = loaded.to("mps")
        elif device == "cuda":
            loaded = AutoModelForCausalLM.from_pretrained(
                self.model_id,
                dtype=dtype,
                low_cpu_mem_usage=True,
                token=self.hf_token,
            )
            model = loaded.to("cuda")
        else:
            model = AutoModelForCausalLM.from_pretrained(
                self.model_id,
                dtype=dtype,
                low_cpu_mem_usage=True,
                token=self.hf_token,
            )

        self._model = model.eval()
        self._device = device
        self._dtype_name = str(dtype).replace("torch.", "")
        logger.info(
            "Loaded %s on %s (%s) in %.1fs",
            self.model_id,
            self._device,
            self._dtype_name,
            time.perf_counter() - t0,
        )

    def _run_stage1(
        self,
        prompt: str,
        seed: int,
        temperature: float,
        max_new_tokens: int,
    ) -> tuple[str, bool, int, int, float]:
        import torch

        self.ensure_model_loaded()
        wrapped = wrap_gemma4_turn(prompt)
        inputs = self._tokenizer(
            wrapped,
            return_tensors="pt",
            add_special_tokens=False,
        ).to(self._model.device)
        input_len = int(inputs["input_ids"].shape[1])

        eot_id = self._tokenizer.convert_tokens_to_ids("<turn|>")
        eos_ids = [self._tokenizer.eos_token_id]
        if isinstance(eot_id, int) and eot_id >= 0 and eot_id not in eos_ids:
            eos_ids.append(eot_id)

        torch.manual_seed(seed)
        if self._device == "cuda":
            torch.cuda.manual_seed_all(seed)
        elif self._device == "mps" and hasattr(torch, "mps"):
            torch.mps.manual_seed(seed)

        t0 = time.perf_counter()
        with torch.no_grad():
            outputs = self._model.generate(
                **inputs,
                max_new_tokens=max_new_tokens,
                do_sample=temperature > 0.0,
                temperature=temperature if temperature > 0.0 else None,
                pad_token_id=self._tokenizer.pad_token_id,
                eos_token_id=eos_ids,
            )
        elapsed = time.perf_counter() - t0
        gen_ids = outputs[0, input_len:]
        output_len = int(gen_ids.shape[0])
        last_tok = int(gen_ids[-1].item()) if output_len > 0 else -1
        is_truncated = output_len >= max_new_tokens and last_tok not in eos_ids
        raw_text = str(self._tokenizer.decode(gen_ids, skip_special_tokens=True)).strip()
        return raw_text, is_truncated, input_len, output_len, elapsed

    def _run_stage1_batch(
        self,
        prompts: list[str],
        seed: int,
        temperature: float,
        max_new_tokens: int,
    ) -> list[tuple[str, bool, int, int, float]]:
        """Run batched left-padded Stage-1 generation on CUDA/MPS/CPU."""
        import torch

        if not prompts:
            return []
        if len(prompts) == 1:
            return [self._run_stage1(prompts[0], seed, temperature, max_new_tokens)]

        self.ensure_model_loaded()
        wrapped = [wrap_gemma4_turn(p) for p in prompts]
        inputs = self._tokenizer(
            wrapped,
            return_tensors="pt",
            padding=True,
            add_special_tokens=False,
        ).to(self._model.device)
        padded_input_len = int(inputs["input_ids"].shape[1])
        attn_mask = inputs["attention_mask"]

        eot_id = self._tokenizer.convert_tokens_to_ids("<turn|>")
        eos_ids = [self._tokenizer.eos_token_id]
        if isinstance(eot_id, int) and eot_id >= 0 and eot_id not in eos_ids:
            eos_ids.append(eot_id)

        torch.manual_seed(seed)
        if self._device == "cuda":
            torch.cuda.manual_seed_all(seed)
        elif self._device == "mps" and hasattr(torch, "mps"):
            torch.mps.manual_seed(seed)

        t0 = time.perf_counter()
        with torch.no_grad():
            outputs = self._model.generate(
                **inputs,
                max_new_tokens=max_new_tokens,
                do_sample=temperature > 0.0,
                temperature=temperature if temperature > 0.0 else None,
                pad_token_id=self._tokenizer.pad_token_id,
                eos_token_id=eos_ids,
            )
        total_elapsed = time.perf_counter() - t0
        per_item_elapsed = total_elapsed / len(prompts)

        results: list[tuple[str, bool, int, int, float]] = []
        eos_set = set(eos_ids)
        pad_id = self._tokenizer.pad_token_id
        for idx in range(len(prompts)):
            gen_ids = outputs[idx, padded_input_len:]
            gen_list = gen_ids.tolist()
            # Trim trailing pad/eos tokens to compute exact generated length and truncation status
            trimmed: list[int] = []
            hit_eos = False
            for tid in gen_list:
                if tid in eos_set:
                    hit_eos = True
                    break
                if pad_id is not None and tid == pad_id:
                    continue
                trimmed.append(int(tid))
            output_len = len(trimmed)
            is_truncated = (not hit_eos) and (len(gen_list) >= max_new_tokens)
            input_len = int(attn_mask[idx].sum().item())
            raw_text = str(self._tokenizer.decode(trimmed, skip_special_tokens=True)).strip()
            results.append((raw_text, is_truncated, input_len, output_len, per_item_elapsed))

        del inputs, outputs
        gc.collect()
        if self._device == "mps" and hasattr(torch, "mps"):
            torch.mps.synchronize()
            torch.mps.empty_cache()
        elif self._device == "cuda":
            torch.cuda.empty_cache()
        return results

    def predict_drugs_batch(
        self,
        *,
        baseline: BaselineProfile,
        drugs: list[tuple[str, str]],
        concentration_um: float = 1.0,
        dataset: str = "tahoe",
        seed: int = 42,
        temperature: float = 0.7,
        max_new_tokens: int = 512,
        batch_size: int = 4,
        force_rerun: bool = False,
    ) -> list[PerturbationResult]:
        """Run cached, batched small-molecule predictions for many drugs on one BaselineProfile."""
        decoder, mean_deltas, genes = self.get_decoder(dataset)
        target_sum = DECODER_TARGET_SUMS.get(dataset, 10000.0)
        ctrl_expr = normalize_to_log1p(baseline.raw_counts, genes, target_sum=target_sum)
        baseline_expr = compute_mean_baseline(ctrl_expr, genes, mean_deltas)

        prepared: list[dict[str, Any]] = []
        uncached_indices: list[int] = []
        for idx, (drug_name, raw_smiles) in enumerate(drugs):
            canon_smiles = canonicalize_smiles(raw_smiles, strip_salts=True)
            pert_text = format_drug_perturbation(
                drug_name, canon_smiles, concentration_um=concentration_um
            )
            prompt = build_prompt(pert_text, genes, ctrl_expr, baseline_expr, top_k=1000)
            cache_key = compute_cache_key(
                model_id=self.model_id,
                dataset=dataset,
                baseline_id=baseline.baseline_id,
                prompt=prompt,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
            )
            cache_file = self.cache_dir / f"{cache_key}.json"
            prepared.append(
                {
                    "drug_name": drug_name,
                    "smiles": canon_smiles,
                    "pert_text": pert_text,
                    "prompt": prompt,
                    "cache_key": cache_key,
                    "cache_file": cache_file,
                    "stage1": None,
                }
            )
            if cache_file.is_file() and not force_rerun:
                cached = json.loads(cache_file.read_text(encoding="utf-8"))
                prepared[-1]["stage1"] = (
                    str(cached["raw_text"]),
                    bool(cached["is_truncated"]),
                    int(cached["input_tokens"]),
                    int(cached["output_tokens"]),
                    float(cached["elapsed_s"]),
                    str(cached["device"]),
                    str(cached["dtype"]),
                )
            else:
                uncached_indices.append(idx)

        step = max(1, batch_size)
        for start in range(0, len(uncached_indices), step):
            chunk_idxs = uncached_indices[start : start + step]
            chunk_names = [prepared[i]["drug_name"] for i in chunk_idxs]
            logger.info(
                "Batch [%d-%d/%d] on %s: %s",
                start + 1,
                start + len(chunk_idxs),
                len(uncached_indices),
                baseline.baseline_id,
                ", ".join(chunk_names),
            )
            chunk_prompts = [prepared[i]["prompt"] for i in chunk_idxs]
            outputs = self._run_stage1_batch(
                prompts=chunk_prompts,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
            )
            for i, (raw_text, is_trunc, in_tok, out_tok, elapsed) in zip(
                chunk_idxs, outputs, strict=True
            ):
                prepared[i]["stage1"] = (
                    raw_text,
                    is_trunc,
                    in_tok,
                    out_tok,
                    elapsed,
                    self._device,
                    self._dtype_name,
                )
                # Flush each completed prediction to disk immediately so batches are resumable
                out_cf: Path = prepared[i]["cache_file"]
                out_cf.write_text(
                    json.dumps(
                        {
                            "cache_key": prepared[i]["cache_key"],
                            "model_id": self.model_id,
                            "dataset": dataset,
                            "baseline_id": baseline.baseline_id,
                            "perturbation_kind": "drug",
                            "perturbation_name": prepared[i]["drug_name"],
                            "perturbation_text": prepared[i]["pert_text"],
                            "smiles": prepared[i]["smiles"],
                            "concentration_um": concentration_um,
                            "seed": seed,
                            "temperature": temperature,
                            "max_new_tokens": max_new_tokens,
                            "is_truncated": is_trunc,
                            "input_tokens": in_tok,
                            "output_tokens": out_tok,
                            "elapsed_s": elapsed,
                            "device": self._device,
                            "dtype": self._dtype_name,
                            "raw_text": raw_text,
                        },
                        indent=2,
                    ),
                    encoding="utf-8",
                )

        results: list[PerturbationResult] = []
        for item in prepared:
            raw_text, is_trunc, in_tok, out_tok, elapsed, device, dtype = item["stage1"]
            up, down, residual_vec, predicted_expr, predicted_lfc = reconstruct_expression(
                raw_text=raw_text,
                genes=genes,
                ctrl_expr=ctrl_expr,
                baseline=baseline_expr,
                decoder=decoder,
                is_truncated=is_trunc,
            )
            res = PerturbationResult(
                cache_key=item["cache_key"],
                model_id=self.model_id,
                dataset=dataset,
                baseline_id=baseline.baseline_id,
                perturbation_kind="drug",
                perturbation_name=item["drug_name"],
                perturbation_text=item["pert_text"],
                smiles=item["smiles"],
                concentration_um=concentration_um,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
                is_truncated=is_trunc,
                input_tokens=in_tok,
                output_tokens=out_tok,
                elapsed_s=elapsed,
                device=device,
                dtype=dtype,
                raw_text=raw_text,
                up_genes=up,
                down_genes=down,
                genes=genes,
                ctrl_expr=ctrl_expr,
                baseline_expr=baseline_expr,
                residual_vec=residual_vec,
                predicted_expr=predicted_expr,
                predicted_lfc=predicted_lfc,
            )
            out_cache_file: Path = item["cache_file"]
            if not out_cache_file.is_file() or force_rerun:
                out_cache_file.write_text(
                    json.dumps(res.to_cache_dict(), indent=2), encoding="utf-8"
                )
            results.append(res)
        return results

    def predict_crispr_batch(
        self,
        *,
        baseline: BaselineProfile,
        genes_to_kd: list[str],
        dataset: str = "jurkat",
        seed: int = 42,
        temperature: float = 0.7,
        max_new_tokens: int = 512,
        batch_size: int = 4,
        force_rerun: bool = False,
    ) -> list[PerturbationResult]:
        """Run cached, batched single-gene CRISPR knockdowns on one BaselineProfile."""
        decoder, mean_deltas, genes = self.get_decoder(dataset)
        kg = self.get_kg_sentences()
        target_sum = DECODER_TARGET_SUMS.get(dataset, 10000.0)
        ctrl_expr = normalize_to_log1p(baseline.raw_counts, genes, target_sum=target_sum)
        baseline_expr = compute_mean_baseline(ctrl_expr, genes, mean_deltas)

        prepared: list[dict[str, Any]] = []
        uncached_indices: list[int] = []
        for idx, gene in enumerate(genes_to_kd):
            sym = gene.strip().upper()
            if sym not in kg:
                raise KeyError(f"Gene {sym!r} not found in CellGemma kg_sentences.json")
            pert_text = format_crispr_perturbation(sym, kg[sym])
            prompt = build_prompt(pert_text, genes, ctrl_expr, baseline_expr, top_k=1000)
            cache_key = compute_cache_key(
                model_id=self.model_id,
                dataset=dataset,
                baseline_id=baseline.baseline_id,
                prompt=prompt,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
            )
            cache_file = self.cache_dir / f"{cache_key}.json"
            prepared.append(
                {
                    "gene": sym,
                    "pert_text": pert_text,
                    "prompt": prompt,
                    "cache_key": cache_key,
                    "cache_file": cache_file,
                    "stage1": None,
                }
            )
            if cache_file.is_file() and not force_rerun:
                cached = json.loads(cache_file.read_text(encoding="utf-8"))
                prepared[-1]["stage1"] = (
                    str(cached["raw_text"]),
                    bool(cached["is_truncated"]),
                    int(cached["input_tokens"]),
                    int(cached["output_tokens"]),
                    float(cached["elapsed_s"]),
                    str(cached["device"]),
                    str(cached["dtype"]),
                )
            else:
                uncached_indices.append(idx)

        step = max(1, batch_size)
        for start in range(0, len(uncached_indices), step):
            chunk_idxs = uncached_indices[start : start + step]
            chunk_prompts = [prepared[i]["prompt"] for i in chunk_idxs]
            logger.info(
                "CRISPR batch [%d-%d/%d] on %s: %s",
                start + 1,
                start + len(chunk_idxs),
                len(uncached_indices),
                baseline.baseline_id,
                ", ".join(prepared[i]["gene"] for i in chunk_idxs),
            )
            outputs = self._run_stage1_batch(
                prompts=chunk_prompts,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
            )
            for i, (raw_text, is_trunc, in_tok, out_tok, elapsed) in zip(
                chunk_idxs, outputs, strict=True
            ):
                prepared[i]["stage1"] = (
                    raw_text,
                    is_trunc,
                    in_tok,
                    out_tok,
                    elapsed,
                    self._device,
                    self._dtype_name,
                )
                out_cf_kd: Path = prepared[i]["cache_file"]
                out_cf_kd.write_text(
                    json.dumps(
                        {
                            "cache_key": prepared[i]["cache_key"],
                            "model_id": self.model_id,
                            "dataset": dataset,
                            "baseline_id": baseline.baseline_id,
                            "perturbation_kind": "crispr",
                            "perturbation_name": f"KD:{prepared[i]['gene']}",
                            "perturbation_text": prepared[i]["pert_text"],
                            "smiles": None,
                            "concentration_um": None,
                            "seed": seed,
                            "temperature": temperature,
                            "max_new_tokens": max_new_tokens,
                            "is_truncated": is_trunc,
                            "input_tokens": in_tok,
                            "output_tokens": out_tok,
                            "elapsed_s": elapsed,
                            "device": self._device,
                            "dtype": self._dtype_name,
                            "raw_text": raw_text,
                        },
                        indent=2,
                    ),
                    encoding="utf-8",
                )

        results: list[PerturbationResult] = []
        for item in prepared:
            raw_text, is_trunc, in_tok, out_tok, elapsed, device, dtype = item["stage1"]
            up, down, residual_vec, predicted_expr, predicted_lfc = reconstruct_expression(
                raw_text=raw_text,
                genes=genes,
                ctrl_expr=ctrl_expr,
                baseline=baseline_expr,
                decoder=decoder,
                is_truncated=is_trunc,
            )
            res = PerturbationResult(
                cache_key=item["cache_key"],
                model_id=self.model_id,
                dataset=dataset,
                baseline_id=baseline.baseline_id,
                perturbation_kind="crispr",
                perturbation_name=f"KD:{item['gene']}",
                perturbation_text=item["pert_text"],
                smiles=None,
                concentration_um=None,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
                is_truncated=is_trunc,
                input_tokens=in_tok,
                output_tokens=out_tok,
                elapsed_s=elapsed,
                device=device,
                dtype=dtype,
                raw_text=raw_text,
                up_genes=up,
                down_genes=down,
                genes=genes,
                ctrl_expr=ctrl_expr,
                baseline_expr=baseline_expr,
                residual_vec=residual_vec,
                predicted_expr=predicted_expr,
                predicted_lfc=predicted_lfc,
            )
            out_cache_file: Path = item["cache_file"]
            if not out_cache_file.is_file() or force_rerun:
                out_cache_file.write_text(
                    json.dumps(res.to_cache_dict(), indent=2), encoding="utf-8"
                )
            results.append(res)
        return results

    def predict_cytokines_batch(
        self,
        *,
        baseline: BaselineProfile,
        cytokine_specs: list[tuple[str, list[str]]],
        dataset: str = "parse",
        seed: int = 42,
        temperature: float = 0.7,
        max_new_tokens: int = 512,
        batch_size: int = 2,
        force_rerun: bool = False,
    ) -> list[PerturbationResult]:
        """Run cached, batched single or combinatorial cytokine perturbations on one BaselineProfile."""
        decoder, mean_deltas, genes = self.get_decoder(dataset)
        kg = self.get_kg_sentences()
        target_sum = DECODER_TARGET_SUMS.get(dataset, 10000.0)
        ctrl_expr = normalize_to_log1p(baseline.raw_counts, genes, target_sum=target_sum)
        baseline_expr = compute_mean_baseline(ctrl_expr, genes, mean_deltas)

        prepared: list[dict[str, Any]] = []
        uncached_indices: list[int] = []
        for idx, (label, cyts) in enumerate(cytokine_specs):
            blocks: list[str] = []
            for gene in cyts:
                sym = gene.strip().upper()
                if sym not in kg:
                    raise KeyError(f"Cytokine {sym!r} not found in CellGemma kg_sentences.json")
                blocks.append(format_cytokine_perturbation(sym, kg[sym]))
            pert_text = "\n\n".join(blocks)
            prompt = build_prompt(pert_text, genes, ctrl_expr, baseline_expr, top_k=1000)
            cache_key = compute_cache_key(
                model_id=self.model_id,
                dataset=dataset,
                baseline_id=baseline.baseline_id,
                prompt=prompt,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
            )
            cache_file = self.cache_dir / f"{cache_key}.json"
            prepared.append(
                {
                    "label": label,
                    "pert_text": pert_text,
                    "prompt": prompt,
                    "cache_key": cache_key,
                    "cache_file": cache_file,
                    "stage1": None,
                }
            )
            if cache_file.is_file() and not force_rerun:
                cached = json.loads(cache_file.read_text(encoding="utf-8"))
                prepared[-1]["stage1"] = (
                    str(cached["raw_text"]),
                    bool(cached["is_truncated"]),
                    int(cached["input_tokens"]),
                    int(cached["output_tokens"]),
                    float(cached["elapsed_s"]),
                    str(cached["device"]),
                    str(cached["dtype"]),
                )
            else:
                uncached_indices.append(idx)

        step = max(1, batch_size)
        for start in range(0, len(uncached_indices), step):
            chunk_idxs = uncached_indices[start : start + step]
            chunk_prompts = [prepared[i]["prompt"] for i in chunk_idxs]
            logger.info(
                "Cytokine batch [%d-%d/%d] on %s: %s",
                start + 1,
                start + len(chunk_idxs),
                len(uncached_indices),
                baseline.baseline_id,
                ", ".join(prepared[i]["label"] for i in chunk_idxs),
            )
            outputs = self._run_stage1_batch(
                prompts=chunk_prompts,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
            )
            for i, (raw_text, is_trunc, in_tok, out_tok, elapsed) in zip(
                chunk_idxs, outputs, strict=True
            ):
                prepared[i]["stage1"] = (
                    raw_text,
                    is_trunc,
                    in_tok,
                    out_tok,
                    elapsed,
                    self._device,
                    self._dtype_name,
                )
                out_cf_cyt: Path = prepared[i]["cache_file"]
                out_cf_cyt.write_text(
                    json.dumps(
                        {
                            "cache_key": prepared[i]["cache_key"],
                            "model_id": self.model_id,
                            "dataset": dataset,
                            "baseline_id": baseline.baseline_id,
                            "perturbation_kind": "cytokine",
                            "perturbation_name": f"CYTOKINE:{prepared[i]['label']}",
                            "perturbation_text": prepared[i]["pert_text"],
                            "smiles": None,
                            "concentration_um": None,
                            "seed": seed,
                            "temperature": temperature,
                            "max_new_tokens": max_new_tokens,
                            "is_truncated": is_trunc,
                            "input_tokens": in_tok,
                            "output_tokens": out_tok,
                            "elapsed_s": elapsed,
                            "device": self._device,
                            "dtype": self._dtype_name,
                            "raw_text": raw_text,
                        },
                        indent=2,
                    ),
                    encoding="utf-8",
                )

        results: list[PerturbationResult] = []
        for item in prepared:
            raw_text, is_trunc, in_tok, out_tok, elapsed, device, dtype = item["stage1"]
            up, down, residual_vec, predicted_expr, predicted_lfc = reconstruct_expression(
                raw_text=raw_text,
                genes=genes,
                ctrl_expr=ctrl_expr,
                baseline=baseline_expr,
                decoder=decoder,
                is_truncated=is_trunc,
            )
            res = PerturbationResult(
                cache_key=item["cache_key"],
                model_id=self.model_id,
                dataset=dataset,
                baseline_id=baseline.baseline_id,
                perturbation_kind="cytokine",
                perturbation_name=f"CYTOKINE:{item['label']}",
                perturbation_text=item["pert_text"],
                smiles=None,
                concentration_um=None,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
                is_truncated=is_trunc,
                input_tokens=in_tok,
                output_tokens=out_tok,
                elapsed_s=elapsed,
                device=device,
                dtype=dtype,
                raw_text=raw_text,
                up_genes=up,
                down_genes=down,
                genes=genes,
                ctrl_expr=ctrl_expr,
                baseline_expr=baseline_expr,
                residual_vec=residual_vec,
                predicted_expr=predicted_expr,
                predicted_lfc=predicted_lfc,
            )
            out_cf_final: Path = item["cache_file"]
            if not out_cf_final.is_file() or force_rerun:
                out_cf_final.write_text(json.dumps(res.to_cache_dict(), indent=2), encoding="utf-8")
            results.append(res)
        return results

    def predict_clinical_batch(
        self,
        *,
        baseline: BaselineProfile,
        treatments: list[str],
        dataset: str = "tisch",
        seed: int = 42,
        temperature: float = 0.7,
        max_new_tokens: int = 512,
        batch_size: int = 2,
        force_rerun: bool = False,
    ) -> list[PerturbationResult]:
        """Run cached, batched clinical-treatment predictions (e.g. TISCH2 plain-text therapies)."""
        decoder, mean_deltas, genes = self.get_decoder(dataset)
        target_sum = DECODER_TARGET_SUMS.get(dataset, 10000.0)
        ctrl_expr = normalize_to_log1p(baseline.raw_counts, genes, target_sum=target_sum)
        baseline_expr = compute_mean_baseline(ctrl_expr, genes, mean_deltas)

        prepared: list[dict[str, Any]] = []
        uncached_indices: list[int] = []

        for idx, treatment in enumerate(treatments):
            label = treatment.strip()
            prompt = build_prompt(label, genes, ctrl_expr, baseline_expr, top_k=1000)
            cache_key = compute_cache_key(
                model_id=self.model_id,
                dataset=dataset,
                baseline_id=baseline.baseline_id,
                prompt=prompt,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
            )
            cache_file = self.cache_dir / f"{cache_key}.json"
            prepared.append(
                {
                    "label": label,
                    "pert_text": label,
                    "prompt": prompt,
                    "cache_key": cache_key,
                    "cache_file": cache_file,
                    "stage1": None,
                }
            )
            if cache_file.is_file() and not force_rerun:
                cached = json.loads(cache_file.read_text(encoding="utf-8"))
                prepared[-1]["stage1"] = (
                    str(cached["raw_text"]),
                    bool(cached["is_truncated"]),
                    int(cached["input_tokens"]),
                    int(cached["output_tokens"]),
                    float(cached["elapsed_s"]),
                    str(cached["device"]),
                    str(cached["dtype"]),
                )
            else:
                uncached_indices.append(idx)

        step = max(1, batch_size)
        for start in range(0, len(uncached_indices), step):
            chunk_idxs = uncached_indices[start : start + step]
            chunk_prompts = [prepared[i]["prompt"] for i in chunk_idxs]
            logger.info(
                "Clinical batch [%d-%d/%d] (%s) on %s: %s",
                start + 1,
                start + len(chunk_idxs),
                len(uncached_indices),
                dataset,
                baseline.baseline_id,
                ", ".join(prepared[i]["label"] for i in chunk_idxs),
            )
            outputs = self._run_stage1_batch(
                prompts=chunk_prompts,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
            )
            for i, (raw_text, is_trunc, in_tok, out_tok, elapsed) in zip(
                chunk_idxs, outputs, strict=True
            ):
                prepared[i]["stage1"] = (
                    raw_text,
                    is_trunc,
                    in_tok,
                    out_tok,
                    elapsed,
                    self._device,
                    self._dtype_name,
                )
                out_cf_clin: Path = prepared[i]["cache_file"]
                out_cf_clin.write_text(
                    json.dumps(
                        {
                            "cache_key": prepared[i]["cache_key"],
                            "model_id": self.model_id,
                            "dataset": dataset,
                            "baseline_id": baseline.baseline_id,
                            "perturbation_kind": "clinical",
                            "perturbation_name": f"CLINICAL:{prepared[i]['label']}",
                            "perturbation_text": prepared[i]["pert_text"],
                            "smiles": None,
                            "concentration_um": None,
                            "seed": seed,
                            "temperature": temperature,
                            "max_new_tokens": max_new_tokens,
                            "is_truncated": is_trunc,
                            "input_tokens": in_tok,
                            "output_tokens": out_tok,
                            "elapsed_s": elapsed,
                            "device": self._device,
                            "dtype": self._dtype_name,
                            "raw_text": raw_text,
                        },
                        indent=2,
                    ),
                    encoding="utf-8",
                )

        results: list[PerturbationResult] = []
        for item in prepared:
            raw_text, is_trunc, in_tok, out_tok, elapsed, device, dtype = item["stage1"]
            up, down, residual_vec, predicted_expr, predicted_lfc = reconstruct_expression(
                raw_text=raw_text,
                genes=genes,
                ctrl_expr=ctrl_expr,
                baseline=baseline_expr,
                decoder=decoder,
                is_truncated=is_trunc,
            )
            res = PerturbationResult(
                cache_key=item["cache_key"],
                model_id=self.model_id,
                dataset=dataset,
                baseline_id=baseline.baseline_id,
                perturbation_kind="clinical",
                perturbation_name=f"CLINICAL:{item['label']}",
                perturbation_text=item["pert_text"],
                smiles=None,
                concentration_um=None,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
                is_truncated=is_trunc,
                input_tokens=in_tok,
                output_tokens=out_tok,
                elapsed_s=elapsed,
                device=device,
                dtype=dtype,
                raw_text=raw_text,
                up_genes=up,
                down_genes=down,
                genes=genes,
                ctrl_expr=ctrl_expr,
                baseline_expr=baseline_expr,
                residual_vec=residual_vec,
                predicted_expr=predicted_expr,
                predicted_lfc=predicted_lfc,
            )
            out_cf_final2: Path = item["cache_file"]
            if not out_cf_final2.is_file() or force_rerun:
                out_cf_final2.write_text(
                    json.dumps(res.to_cache_dict(), indent=2), encoding="utf-8"
                )
            results.append(res)
        return results

    def _execute_or_load(
        self,
        *,
        dataset: str,
        baseline_id: str,
        genes: list[str],
        ctrl_expr: np.ndarray,
        baseline_expr: np.ndarray,
        decoder: Any,
        perturbation_kind: str,
        perturbation_name: str,
        perturbation_text: str,
        smiles: str | None,
        concentration_um: float | None,
        seed: int = 42,
        temperature: float = 0.7,
        max_new_tokens: int = 2048,
        force_rerun: bool = False,
    ) -> PerturbationResult:
        prompt = build_prompt(perturbation_text, genes, ctrl_expr, baseline_expr, top_k=1000)
        cache_key = compute_cache_key(
            model_id=self.model_id,
            dataset=dataset,
            baseline_id=baseline_id,
            prompt=prompt,
            seed=seed,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
        )
        cache_file = self.cache_dir / f"{cache_key}.json"

        if cache_file.is_file() and not force_rerun:
            cached = json.loads(cache_file.read_text(encoding="utf-8"))
            raw_text = str(cached["raw_text"])
            is_truncated = bool(cached["is_truncated"])
            input_tokens = int(cached["input_tokens"])
            output_tokens = int(cached["output_tokens"])
            elapsed_s = float(cached["elapsed_s"])
            device = str(cached["device"])
            dtype = str(cached["dtype"])
        else:
            raw_text, is_truncated, input_tokens, output_tokens, elapsed_s = self._run_stage1(
                prompt=prompt,
                seed=seed,
                temperature=temperature,
                max_new_tokens=max_new_tokens,
            )
            device = self._device
            dtype = self._dtype_name

        up, down, residual_vec, predicted_expr, predicted_lfc = reconstruct_expression(
            raw_text=raw_text,
            genes=genes,
            ctrl_expr=ctrl_expr,
            baseline=baseline_expr,
            decoder=decoder,
            is_truncated=is_truncated,
        )

        result = PerturbationResult(
            cache_key=cache_key,
            model_id=self.model_id,
            dataset=dataset,
            baseline_id=baseline_id,
            perturbation_kind=perturbation_kind,
            perturbation_name=perturbation_name,
            perturbation_text=perturbation_text,
            smiles=smiles,
            concentration_um=concentration_um,
            seed=seed,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            is_truncated=is_truncated,
            input_tokens=input_tokens,
            output_tokens=output_tokens,
            elapsed_s=elapsed_s,
            device=device,
            dtype=dtype,
            raw_text=raw_text,
            up_genes=up,
            down_genes=down,
            genes=genes,
            ctrl_expr=ctrl_expr,
            baseline_expr=baseline_expr,
            residual_vec=residual_vec,
            predicted_expr=predicted_expr,
            predicted_lfc=predicted_lfc,
        )
        if not cache_file.is_file() or force_rerun:
            cache_file.write_text(json.dumps(result.to_cache_dict(), indent=2), encoding="utf-8")
        return result

    def predict_drug_on_baseline(
        self,
        *,
        baseline: BaselineProfile,
        drug_name: str,
        smiles: str,
        concentration_um: float = 1.0,
        dataset: str = "tahoe",
        seed: int = 42,
        temperature: float = 0.7,
        max_new_tokens: int = 2048,
        force_rerun: bool = False,
    ) -> PerturbationResult:
        """Run Stage-1 + Stage-2 small-molecule prediction on a vitiligo BaselineProfile."""
        decoder, mean_deltas, genes = self.get_decoder(dataset)
        target_sum = DECODER_TARGET_SUMS.get(dataset, 10000.0)
        ctrl_expr = normalize_to_log1p(baseline.raw_counts, genes, target_sum=target_sum)
        baseline_expr = compute_mean_baseline(ctrl_expr, genes, mean_deltas)
        canon_smiles = canonicalize_smiles(smiles, strip_salts=True)
        pert_text = format_drug_perturbation(
            drug_name, canon_smiles, concentration_um=concentration_um
        )
        return self._execute_or_load(
            dataset=dataset,
            baseline_id=baseline.baseline_id,
            genes=genes,
            ctrl_expr=ctrl_expr,
            baseline_expr=baseline_expr,
            decoder=decoder,
            perturbation_kind="drug",
            perturbation_name=drug_name,
            perturbation_text=pert_text,
            smiles=canon_smiles,
            concentration_um=concentration_um,
            seed=seed,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            force_rerun=force_rerun,
        )

    def predict_crispr_on_baseline(
        self,
        *,
        baseline: BaselineProfile,
        gene: str,
        dataset: str = "jurkat",
        seed: int = 42,
        temperature: float = 0.7,
        max_new_tokens: int = 2048,
        force_rerun: bool = False,
    ) -> PerturbationResult:
        """Run Stage-1 + Stage-2 single-gene CRISPR knockdown prediction on a BaselineProfile."""
        decoder, mean_deltas, genes = self.get_decoder(dataset)
        kg = self.get_kg_sentences()
        sym = gene.strip().upper()
        if sym not in kg:
            raise KeyError(f"Gene {sym!r} not found in CellGemma kg_sentences.json")
        target_sum = DECODER_TARGET_SUMS.get(dataset, 10000.0)
        ctrl_expr = normalize_to_log1p(baseline.raw_counts, genes, target_sum=target_sum)
        baseline_expr = compute_mean_baseline(ctrl_expr, genes, mean_deltas)
        pert_text = format_crispr_perturbation(sym, kg[sym])
        return self._execute_or_load(
            dataset=dataset,
            baseline_id=baseline.baseline_id,
            genes=genes,
            ctrl_expr=ctrl_expr,
            baseline_expr=baseline_expr,
            decoder=decoder,
            perturbation_kind="crispr",
            perturbation_name=f"KD:{sym}",
            perturbation_text=pert_text,
            smiles=None,
            concentration_um=None,
            seed=seed,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            force_rerun=force_rerun,
        )

    def predict_cytokine_on_baseline(
        self,
        *,
        baseline: BaselineProfile,
        gene: str,
        dataset: str = "parse",
        seed: int = 42,
        temperature: float = 0.7,
        max_new_tokens: int = 2048,
        force_rerun: bool = False,
    ) -> PerturbationResult:
        """Run Stage-1 + Stage-2 cytokine perturbation prediction on a BaselineProfile."""
        decoder, mean_deltas, genes = self.get_decoder(dataset)
        kg = self.get_kg_sentences()
        sym = gene.strip().upper()
        if sym not in kg:
            raise KeyError(f"Cytokine {sym!r} not found in CellGemma kg_sentences.json")
        target_sum = DECODER_TARGET_SUMS.get(dataset, 10000.0)
        ctrl_expr = normalize_to_log1p(baseline.raw_counts, genes, target_sum=target_sum)
        baseline_expr = compute_mean_baseline(ctrl_expr, genes, mean_deltas)
        pert_text = format_cytokine_perturbation(sym, kg[sym])
        return self._execute_or_load(
            dataset=dataset,
            baseline_id=baseline.baseline_id,
            genes=genes,
            ctrl_expr=ctrl_expr,
            baseline_expr=baseline_expr,
            decoder=decoder,
            perturbation_kind="cytokine",
            perturbation_name=f"CYTOKINE:{sym}",
            perturbation_text=pert_text,
            smiles=None,
            concentration_um=None,
            seed=seed,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            force_rerun=force_rerun,
        )

    def predict_official_control(
        self,
        *,
        dataset: str = "tahoe",
        cell_idx: int = 0,
        drug_name: str = "Panobinostat",
        smiles: str = "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
        concentration_um: float = 0.5,
        seed: int = 42,
        temperature: float = 0.7,
        max_new_tokens: int = 2048,
        force_rerun: bool = False,
    ) -> PerturbationResult:
        """Run an exact official `controls_sample.json` preset to verify pipeline fidelity."""
        decoder, mean_deltas, _ = self.get_decoder(dataset)
        controls = self.get_controls_sample()[dataset]
        genes = [str(g).upper() for g in controls["genes"]]
        cell = controls["cells"][cell_idx]
        ctrl_expr = np.asarray(cell["expression"], dtype=np.float32)
        baseline_expr = compute_mean_baseline(ctrl_expr, genes, mean_deltas)
        canon_smiles = canonicalize_smiles(smiles, strip_salts=True)
        pert_text = format_drug_perturbation(
            drug_name, canon_smiles, concentration_um=concentration_um
        )
        return self._execute_or_load(
            dataset=dataset,
            baseline_id=f"official_{dataset}_cell_{cell_idx}",
            genes=genes,
            ctrl_expr=ctrl_expr,
            baseline_expr=baseline_expr,
            decoder=decoder,
            perturbation_kind="drug",
            perturbation_name=drug_name,
            perturbation_text=pert_text,
            smiles=canon_smiles,
            concentration_um=concentration_um,
            seed=seed,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            force_rerun=force_rerun,
        )
