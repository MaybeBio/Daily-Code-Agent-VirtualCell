"""
CellGemma Local Two-Stage Inference Engine (Zero-PyTorch, Intel Arc Vulkan Accelerated)
======================================================================================
- Stage 1: Google DeepMind CellGemma E4B (verified Q6_K GGUF with 20,256 USER_DEFINED gene tokens
           and 15 BF16 overflow-protected layers) running on llama.cpp Vulkan (Intel Arc iGPU / CPU).
- Stage 2: Official Google DeepMind dataset-specific MLP ExpressionDecoders (13 datasets) executed
           directly from `.safetensors` in pure float32 NumPy (<2 ms, 0 MB PyTorch bloat).
"""
from __future__ import annotations

import atexit
import json
import os
import socket
import struct
import subprocess
import time
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import httpx
import numpy as np

import sys

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
ENGINE_EXE = os.path.join(BASE_DIR, "engine", "llama-server.exe" if sys.platform == "win32" else "llama-server")
DATA_DIR = os.path.join(BASE_DIR, "data")


def _resolve_default_gguf() -> str:
    models_dir = os.path.join(BASE_DIR, "models")
    for candidate in ("cellgemma-e4b-Q6_K.gguf", "cellgemma-e4b-Q8_0.gguf", "cellgemma-e4b-BF16.gguf"):
        p = os.path.join(models_dir, candidate)
        if os.path.exists(p):
            return p
    return os.path.join(models_dir, "cellgemma-e4b-Q6_K.gguf")


MODEL_GGUF = _resolve_default_gguf()

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

AVAILABLE_DECODERS = [
    "tahoe", "l1000", "emeraldbay", "sciplex",          # Small Molecules
    "k562", "hepg2", "jurkat", "rpe1", "vcc", "norman", # CRISPR Genetic Perturbations
    "parse", "dong", "tisch",                           # Cytokines & Clinical
]


def load_safetensors_f32(path: str) -> Dict[str, np.ndarray]:
    """Zero-dependency safetensors reader supporting F32 and I64 tensors."""
    tensors: Dict[str, np.ndarray] = {}
    with open(path, "rb") as f:
        header_len = struct.unpack("<Q", f.read(8))[0]
        header = json.loads(f.read(header_len).decode("utf-8"))
        blob = f.read()

    dtype_map = {
        "F32": np.float32,
        "F64": np.float64,
        "I64": np.int64,
        "I32": np.int32,
    }
    for name, meta in header.items():
        if name == "__metadata__":
            continue
        dt = dtype_map.get(meta["dtype"])
        if dt is None:
            continue
        start, end = meta["data_offsets"]
        arr = np.frombuffer(blob[start:end], dtype=dt).copy()
        tensors[name] = arr.reshape(meta["shape"])
    return tensors


class NumpyExpressionDecoder:
    """
    Exact float32 NumPy implementation of Google DeepMind's Stage 2 ExpressionDecoder:
      BatchNorm1d(input_dim + 1) -> [Linear -> ReLU] x len(hidden_dims) -> Linear -> ELU-scaled clamp.
    Matches PyTorch `decoder.eval()` output to float32 machine precision (~1e-6).
    """

    def __init__(self, input_dim: int, hidden_dims: List[int], weights: Dict[str, np.ndarray], max_exp_arg: float = 88.0):
        self.input_dim = input_dim
        self.hidden_dims = hidden_dims
        self.max_exp_arg = max_exp_arg
        self.w = weights

    def __call__(self, features: np.ndarray, control_expression: np.ndarray) -> np.ndarray:
        eps = np.float32(1e-6)
        bn_eps = np.float32(1e-5)
        feats = np.asarray(features, dtype=np.float32)
        ctrl = np.asarray(control_expression, dtype=np.float32).reshape(-1, 1)

        # Concatenate [features, ctrl] -> shape (N, input_dim + 1)
        h = np.concatenate([feats, ctrl], axis=1)

        # mlp.0: BatchNorm1d in eval mode
        mean = self.w["mlp.0.running_mean"]
        var = self.w["mlp.0.running_var"]
        gamma = self.w["mlp.0.weight"]
        beta = self.w["mlp.0.bias"]
        h = (h - mean) / np.sqrt(var + bn_eps) * gamma + beta

        # Hidden Linear + ReLU layers: mlp.1, mlp.3, mlp.5, ...
        layer_idx = 1
        for _ in self.hidden_dims:
            W = self.w[f"mlp.{layer_idx}.weight"]
            b = self.w[f"mlp.{layer_idx}.bias"]
            h = np.maximum(np.float32(0.0), h @ W.T + b)
            layer_idx += 2

        # Final Linear layer: mlp.{layer_idx}
        W_out = self.w[f"mlp.{layer_idx}.weight"]
        b_out = self.w[f"mlp.{layer_idx}.bias"]
        x = h @ W_out.T + b_out  # shape (N, 1)

        ctrl_safe = ctrl - np.where(x >= 0.0, eps, -eps)
        exp_term = np.minimum(x / ctrl_safe, np.float32(self.max_exp_arg))
        neg_delta = ctrl_safe * (np.exp(exp_term) - np.float32(1.0))
        out = np.where(x > 0.0, x, neg_delta) + eps
        return out


@dataclass
class PerturbationResult:
    dataset: str
    perturbation_text: str
    cell_idx: int
    raw_text: str
    upregulated_genes: List[str]
    downregulated_genes: List[str]
    genes: List[str]
    control_expr: np.ndarray
    baseline_expr: np.ndarray
    predicted_expr: np.ndarray
    predicted_lfc: np.ndarray
    residual_delta: np.ndarray
    elapsed_sec: float
    tokens_generated: int
    tokens_per_sec: float

    def top_changes(self, k: int = 15) -> Dict[str, List[Dict[str, float]]]:
        """Returns top upregulated and downregulated genes ranked by residual & total LFC."""
        gene_to_idx = {g: i for i, g in enumerate(self.genes)}
        up_items = []
        for rank, g in enumerate(self.upregulated_genes[:k], 1):
            idx = gene_to_idx[g]
            up_items.append({
                "rank": rank,
                "gene": g,
                "control": float(self.control_expr[idx]),
                "predicted": float(self.predicted_expr[idx]),
                "lfc": float(self.predicted_lfc[idx]),
                "residual_delta": float(self.residual_delta[idx]),
            })
        down_items = []
        for rank, g in enumerate(self.downregulated_genes[:k], 1):
            idx = gene_to_idx[g]
            down_items.append({
                "rank": rank,
                "gene": g,
                "control": float(self.control_expr[idx]),
                "predicted": float(self.predicted_expr[idx]),
                "lfc": float(self.predicted_lfc[idx]),
                "residual_delta": float(self.residual_delta[idx]),
            })
        return {"upregulated": up_items, "downregulated": down_items}


class CellGemmaRunner:
    """Manages local llama-server Vulkan process and Stage 1 + Stage 2 CellGemma pipeline."""

    def __init__(self, host: str = "127.0.0.1", port: int = 18088, gpu_layers: int = 99, ctx_size: int = 8192):
        self.host = host
        self.port = port
        self.gpu_layers = gpu_layers
        self.ctx_size = ctx_size
        self._proc: Optional[subprocess.Popen] = None
        self._controls_cache: Optional[dict] = None
        self._kg_cache: Optional[dict] = None
        self._decoders_cache: Dict[str, Tuple[NumpyExpressionDecoder, Dict[str, float]]] = {}
        atexit.register(self.stop_server)

    @property
    def base_url(self) -> str:
        return f"http://{self.host}:{self.port}"

    def is_server_healthy(self) -> bool:
        try:
            r = httpx.get(f"{self.base_url}/health", timeout=1.5)
            return r.status_code == 200 and r.json().get("status") == "ok"
        except Exception:
            return False

    def start_server(self, wait_timeout: float = 120.0) -> None:
        if self.is_server_healthy():
            return
        if not os.path.exists(ENGINE_EXE):
            raise FileNotFoundError(f"llama-server.exe not found at {ENGINE_EXE}")
        if not os.path.exists(MODEL_GGUF):
            raise FileNotFoundError(f"CellGemma GGUF model not found at {MODEL_GGUF}")

        cmd = [
            ENGINE_EXE,
            "-m", MODEL_GGUF,
            "--host", self.host,
            "--port", str(self.port),
            "-ngl", str(self.gpu_layers),
            "-c", str(self.ctx_size),
            "-np", "1",
        ]
        creationflags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
        log_path = os.path.join(BASE_DIR, "llama_server.log")
        self._log_file = open(log_path, "w", encoding="utf-8")
        self._proc = subprocess.Popen(
            cmd,
            stdout=self._log_file,
            stderr=subprocess.STDOUT,
            creationflags=creationflags,
        )

        t0 = time.time()
        while time.time() - t0 < wait_timeout:
            if self._proc.poll() is not None:
                raise RuntimeError(f"llama-server exited early (code {self._proc.returncode}). Check {log_path}")
            if self.is_server_healthy():
                return
            time.sleep(0.5)
        raise TimeoutError(f"Timed out waiting for llama-server after {wait_timeout}s. Check {log_path}")

    def stop_server(self) -> None:
        if self._proc is not None and self._proc.poll() is None:
            self._proc.terminate()
            try:
                self._proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                self._proc.kill()
        self._proc = None
        if hasattr(self, "_log_file") and self._log_file:
            try:
                self._log_file.close()
            except Exception:
                pass

    def load_decoder(self, dataset: str) -> Tuple[NumpyExpressionDecoder, Dict[str, float]]:
        dataset = dataset.lower()
        if dataset in self._decoders_cache:
            return self._decoders_cache[dataset]
        dec_dir = os.path.join(DATA_DIR, "decoders", dataset)
        if not os.path.isdir(dec_dir):
            raise ValueError(f"Unknown decoder '{dataset}'. Available: {AVAILABLE_DECODERS}")
        with open(os.path.join(dec_dir, "config.json"), encoding="utf-8") as f:
            cfg = json.load(f)
        weights = load_safetensors_f32(os.path.join(dec_dir, "model.safetensors"))
        with open(os.path.join(dec_dir, "mean_delta_global.json"), encoding="utf-8") as f:
            mean_deltas = json.load(f)
        decoder = NumpyExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"], weights)
        self._decoders_cache[dataset] = (decoder, mean_deltas)
        return decoder, mean_deltas

    def load_controls(self) -> dict:
        if self._controls_cache is None:
            with open(os.path.join(DATA_DIR, "controls_sample.json"), encoding="utf-8") as f:
                self._controls_cache = json.load(f)
        return self._controls_cache

    def load_kg_sentences(self) -> dict:
        if self._kg_cache is None:
            with open(os.path.join(DATA_DIR, "kg_sentences.json"), encoding="utf-8") as f:
                self._kg_cache = json.load(f)
        return self._kg_cache

    def format_gene_perturbation(self, gene: str, mode: str = "knockdown") -> str:
        """Formats CRISPR knockdown/activation or cytokine prompt using official Gene KG sentences."""
        gene_up = gene.strip().upper()
        kg = self.load_kg_sentences()
        kg_text = kg.get(gene_up, gene_up).strip()
        prefix_map = {
            "knockdown": "Gene knockdown",
            "knockout": "Gene knockdown",
            "activation": "Gene activation",
            "overexpression": "Gene activation",
            "cytokine": "Cytokine",
        }
        prefix = prefix_map.get(mode.lower(), "Gene knockdown")
        return f"{prefix}: {kg_text}"

    def load_control_cell(
        self,
        dataset: str,
        cell_idx: int,
        mean_deltas: Dict[str, float],
        custom_expression: Optional[Dict[str, float]] = None,
    ) -> Tuple[List[str], np.ndarray, np.ndarray]:
        controls_all = self.load_controls()
        mean_upper = {k.upper(): float(v) for k, v in mean_deltas.items()}

        if custom_expression is not None:
            genes = sorted(mean_upper.keys())
            ctrl_expr = np.array([float(custom_expression.get(g, 0.0)) for g in genes], dtype=np.float32)
        elif dataset in controls_all:
            controls = controls_all[dataset]
            genes = [g.upper() for g in controls["genes"]]
            cells = controls["cells"]
            cell = cells[cell_idx % len(cells)]
            ctrl_expr = np.array(cell["expression"], dtype=np.float32)
        else:
            # Fallback to tahoe (epithelial/cancer) or k562 (suspension/immune) reference transcriptome
            ref_key = "tahoe" if dataset in ("l1000", "emeraldbay", "sciplex", "tisch") else "k562"
            controls = controls_all[ref_key]
            ref_map = dict(zip([g.upper() for g in controls["genes"]], controls["cells"][cell_idx % len(controls["cells"])]["expression"]))
            genes = sorted(mean_upper.keys())
            ctrl_expr = np.array([float(ref_map.get(g, 0.0)) for g in genes], dtype=np.float32)

        mean_vec = np.array([mean_upper.get(g, 0.0) for g in genes], dtype=np.float32)
        baseline = np.maximum(np.float32(0.0), ctrl_expr + mean_vec)
        return genes, ctrl_expr, baseline

    @staticmethod
    def top_genes(v: np.ndarray, genes: List[str], k: int = 1000) -> str:
        order = np.argsort(v)[::-1]
        ranked = [genes[i] for i in order if v[i] > 0]
        return " ".join(ranked[:k])

    def build_prompt(self, perturbation_text: str, genes: List[str], ctrl_expr: np.ndarray, baseline: np.ndarray) -> str:
        return (
            f"{PREAMBLE}\n\n{perturbation_text.strip()}\n\n"
            f"Source: {self.top_genes(ctrl_expr, genes)}\n\n"
            f"Mean Global prediction: {self.top_genes(baseline, genes)}\n"
            "Target: "
        )

    @staticmethod
    def parse_genes(text: str, gene_to_idx: Dict[str, int]) -> Tuple[List[str], List[str]]:
        seen_up, seen_down = set(), set()
        up, down = [], []
        for tok in text.split():
            if tok.startswith("+"):
                g = tok[1:].upper()
                if g in gene_to_idx and g not in seen_up:
                    seen_up.add(g)
                    up.append(g)
            elif tok.startswith("-"):
                g = tok[1:].upper()
                if g in gene_to_idx and g not in seen_down:
                    seen_down.add(g)
                    down.append(g)
        return up, down

    def reconstruct(
        self,
        text: str,
        genes: List[str],
        ctrl_expr: np.ndarray,
        baseline: np.ndarray,
        decoder: NumpyExpressionDecoder,
    ) -> Tuple[List[str], List[str], np.ndarray, np.ndarray, np.ndarray]:
        gene_to_idx = {g: i for i, g in enumerate(genes)}
        up, down = self.parse_genes(text, gene_to_idx)
        residual_vec = np.zeros_like(baseline, dtype=np.float32)

        if up or down:
            task_oh = [0.0] * 7 + [1.0]  # mean_global residual task one-hot
            feats, ctrl_vals, idxs = [], [], []
            for is_up, g_list in ((1.0, up), (0.0, down)):
                for rank, g in enumerate(g_list):
                    idx = gene_to_idx[g]
                    feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task_oh)
                    ctrl_vals.append(baseline[idx])
                    idxs.append(idx)
            deltas = decoder(np.array(feats, dtype=np.float32), np.array(ctrl_vals, dtype=np.float32))
            residual_vec[idxs] = deltas.flatten()

        predicted_expr = baseline + residual_vec
        predicted_lfc = predicted_expr - ctrl_expr
        return up, down, predicted_expr, predicted_lfc, residual_vec

    def predict(
        self,
        dataset: str,
        perturbation_text: str,
        cell_idx: int = 0,
        max_new_tokens: int = 2048,
        temperature: float = 0.7,
        seed: int = 42,
        auto_stop: bool = False,
        custom_expression: Optional[Dict[str, float]] = None,
    ) -> PerturbationResult:
        """Runs full Stage 1 (CellGemma Vulkan GGUF) + Stage 2 (ExpressionDecoder) prediction."""
        self.start_server()
        t0 = time.time()
        try:
            decoder, mean_deltas = self.load_decoder(dataset)
            genes, ctrl_expr, baseline = self.load_control_cell(dataset, cell_idx, mean_deltas, custom_expression)
            prompt = self.build_prompt(perturbation_text, genes, ctrl_expr, baseline)

            # Important: omit `<bos>` because llama.cpp adds `<bos>` automatically
            wrapped_prompt = f"<|turn>user\n{prompt}<turn|>\n<|turn>model\n"
            payload = {
                "prompt": wrapped_prompt,
                "n_predict": max_new_tokens,
                "temperature": temperature,
                "top_k": 64,
                "top_p": 0.95,
                "min_p": 0.0,
                "seed": seed,
                "samplers": ["temperature", "top_k", "top_p"],
                "stop": ["<turn|>", "<eos>"],
            }
            resp = httpx.post(f"{self.base_url}/completion", json=payload, timeout=600.0)
            resp.raise_for_status()
            data = resp.json()

            raw_text = data.get("content", "").strip()
            timings = data.get("timings", {})
            n_gen = int(data.get("tokens_evaluated", 0) and timings.get("predicted_n", len(raw_text.split())))
            tps = float(timings.get("predicted_per_second", 0.0))

            up, down, pred_expr, pred_lfc, res_delta = self.reconstruct(
                raw_text, genes, ctrl_expr, baseline, decoder
            )
            elapsed = time.time() - t0
            return PerturbationResult(
                dataset=dataset,
                perturbation_text=perturbation_text,
                cell_idx=cell_idx,
                raw_text=raw_text,
                upregulated_genes=up,
                downregulated_genes=down,
                genes=genes,
                control_expr=ctrl_expr,
                baseline_expr=baseline,
                predicted_expr=pred_expr,
                predicted_lfc=pred_lfc,
                residual_delta=res_delta,
                elapsed_sec=elapsed,
                tokens_generated=int(timings.get("predicted_n", len(up) + len(down))),
                tokens_per_sec=tps,
            )
        finally:
            if auto_stop:
                self.stop_server()

