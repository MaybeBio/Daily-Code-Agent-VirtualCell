#!/usr/bin/env python3
"""VirtualCellAtHome — Portable Tier 1 Speedrun (2-Step Logit Screen) Runner.

COMMUNITY BETA adapter enabling non-CUDA hardware to run Tier 1 Speedrun
(1 prompt prefill + 2 single-token forward passes for '+' and '-'):
  - Apple Silicon Mac (`--backend mlx`):     runtime_precision = "mlx-8bit-ple-safe"
  - CPU / Vulkan (`--backend llamacpp`):     runtime_precision = "llamacpp-q8-bf16ffn"

Uses the exact same `vcah-logit-screen-v1` block schema (`pack_screen_block.py`)
and `POST /api/blocks/lease` + `POST /api/blocks/submit` contract as the
verified NVIDIA CUDA worker (`client/virtualcell_worker.py`).

Includes `--canary-only` mode to run the single canonical reference drug
(`Panobinostat 0.5 uM` in `A549`) and print a parity verification report
against canonical `pytorch-bf16`.

Maintained by @advancedsuperintelligence.
License: 0BSD (code).
"""

from __future__ import annotations

import argparse
import ctypes
import hashlib
import importlib.util
import json
import math
import os
import platform
import signal
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Sequence

try:
    import pack_screen_block
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import pack_screen_block

CLIENT_VERSION = "1.0-beta"
USER_AGENT = f"VirtualCellAtHome-PortableSpeedrun/{CLIENT_VERSION}"
DEFAULT_API_URL = "https://virtualcellathome.advancedsuperintelligence.workers.dev"
DEFAULT_MLX_MODEL_ID = "pratikgx/cellgemma-e4b-MLX-8bit"

BACKEND_RUNTIME_PRECISION: dict[str, str] = {
    "mlx": "mlx-8bit-ple-safe",
    "llamacpp": "llamacpp-q8-bf16ffn",
}

DURATION_BUDGET_SECONDS: dict[str, int] = {
    "10m": 600,
    "1h": 3600,
    "overnight": 28800,
}

CANARY_GENE_SYMBOLS: tuple[str, ...] = ("MYC", "TP53", "CDKN1A", "HSPA5", "ALAS2")

CANARY_DRUG: dict[str, Any] = {
    "drug_name": "Panobinostat",
    "smiles": "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
    "pubchem_cid": 6918837,
    "dose_um": 0.5,
    "dose": "0.5 uM",
    "cell_context": "A549",
    "cell_depmap_id": "ACH-000681",
    "dataset": "tahoe",
}

# Exact CellGemma prompt preamble (matches client/virtualcell_worker.py)
PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

COMMON_FDA_SMILES: dict[str, str] = {
    "panobinostat": "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
    "lbh589": "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
    "trametinib": "CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1",
    "metformin": "CN(C)C(=N)NC(=N)N",
    "vorinostat": "O=C(CCCCCCC(=O)Nc1ccccc1)NO",
    "dmso": "CS(C)=O",
}


def canonicalize_smiles_rdkit(smiles: str) -> str:
    """Convert PubChem Kekule SMILES to RDKit canonical isomeric aromatic SMILES when rdkit is available."""
    raw = str(smiles or "").strip()
    if not raw:
        return ""
    try:
        from rdkit import Chem, RDLogger  # type: ignore
        RDLogger.DisableLog("rdApp.*")
        mol = Chem.MolFromSmiles(raw)
        if mol is not None:
            return str(Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True))
    except Exception:
        pass
    return raw


# ---------------------------------------------------------------------------
# Community Beta Banner & Fail-Closed Dependency Checks
# ---------------------------------------------------------------------------

def print_community_beta_banner(backend: str, api_url: str) -> None:
    rt_prec = BACKEND_RUNTIME_PRECISION[backend]
    if backend == "mlx":
        hw_label = "Apple Silicon MLX"
        tester_note = "NEEDS FIRST MAC TESTER to verify parity vs canonical pytorch-bf16."
        quant_rule = (
            "Requires PLE-safe 8-bit MLX keeping token embeddings, Gemma 4 Per-Layer Embeddings (PLE), "
            "and layer norms in bf16 (e.g. pratikgx/cellgemma-e4b-MLX-8bit)."
        )
    else:
        hw_label = "CPU / Vulkan llama.cpp"
        tester_note = "NEEDS FIRST CPU TESTER to verify parity vs canonical pytorch-bf16 (~15-45s/drug)."
        quant_rule = (
            "Requires GGUF with ~20k gene tokens retyped to USER_DEFINED (preventing MYC subword splitting) "
            "and ffn_down tensors kept in bf16 (preventing Q8_0 NaNs)."
        )

    bar = "!" * 78
    print(bar, flush=True)
    print(f"  COMMUNITY BETA — UNTESTED ON THIS BACKEND ({hw_label})", flush=True)
    print(f"  runtime_precision : {rt_prec}", flush=True)
    print(f"  Status            : {tester_note}", flush=True)
    print(f"  Precision Rule    : {quant_rule}", flush=True)
    print(f"  Feedback / Parity : {api_url.rstrip('/')}/feedback", flush=True)
    print(bar, flush=True)


def require_backend_dependencies(backend: str) -> None:
    """Fail closed with exact pip install instructions if required backend packages are missing."""
    missing: list[str] = []
    if importlib.util.find_spec("numpy") is None:
        missing.append("numpy")

    if backend == "mlx":
        if importlib.util.find_spec("mlx") is None:
            missing.append("mlx")
        if importlib.util.find_spec("mlx_lm") is None:
            missing.append("mlx-lm")
        if missing:
            lines = [
                f"[FAIL-CLOSED] Missing required package(s) for --backend mlx: {', '.join(missing)}",
                "",
                "Install Apple Silicon MLX dependencies (macOS arm64, Python 3.10+):",
                "  python3 -m pip install --upgrade pip",
                "  pip install mlx mlx-lm numpy huggingface-hub",
                "",
                "Then run the 1-drug parity canary first:",
                "  python3 client/speedrun_portable.py --backend mlx --canary-only",
            ]
            if platform.system() != "Darwin" or platform.machine().lower() not in ("arm64", "aarch64"):
                lines.append("")
                lines.append(
                    f"Note: Current host is {platform.system()} ({platform.machine()}). "
                    "MLX requires an Apple Silicon Mac (macOS arm64)."
                )
            print("\n".join(lines), file=sys.stderr, flush=True)
            sys.exit(2)

    elif backend == "llamacpp":
        if importlib.util.find_spec("llama_cpp") is None:
            missing.append("llama-cpp-python")
        if missing:
            lines = [
                f"[FAIL-CLOSED] Missing required package(s) for --backend llamacpp: {', '.join(missing)}",
                "",
                "Install llama.cpp Python bindings (CPU / Vulkan):",
                "  python -m pip install --upgrade pip",
                "  pip install llama-cpp-python numpy",
                "",
                "Optional Vulkan / Metal / BLAS build flags (if compiling from source):",
                '  Linux/macOS (OpenBLAS): CMAKE_ARGS="-DGGML_BLAS=ON -DGGML_BLAS_VENDOR=OpenBLAS" pip install llama-cpp-python',
                '  Windows/Linux (Vulkan): CMAKE_ARGS="-DGGML_VULKAN=ON" pip install llama-cpp-python',
                "",
                "Then run the 1-drug parity canary first with a PLE-safe GGUF (USER_DEFINED genes + bf16 ffn_down):",
                "  python client/speedrun_portable.py --backend llamacpp --model-path <path/to/cellgemma-e4b-q8_0-bf16ffn.gguf> --canary-only",
            ]
            print("\n".join(lines), file=sys.stderr, flush=True)
            sys.exit(2)
    else:
        print(f"[FAIL-CLOSED] Unsupported backend: {backend!r}", file=sys.stderr, flush=True)
        sys.exit(2)


# ---------------------------------------------------------------------------
# Portable Prompt Builder & Verified Baseline Loader (Zero PyTorch Required)
# ---------------------------------------------------------------------------

def top_genes(vec: Any, genes: Sequence[str], k: int = 1000) -> str:
    import numpy as np

    arr = np.asarray(vec, dtype=np.float32)
    ranked = [genes[int(i)] for i in np.argsort(arr)[::-1] if arr[int(i)] > 0]
    return " ".join(ranked[:k])


def build_prompt(
    perturbation_text: str,
    genes: Sequence[str],
    ctrl_expr: Any,
    baseline: Any,
) -> str:
    return (
        f"{PREAMBLE}\n\n{perturbation_text}\n\n"
        f"Source: {top_genes(ctrl_expr, genes)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes)}\n"
        "Target: "
    )


def wrap_gemma4_turn(prompt: str) -> str:
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def format_drug_perturbation_text(drug_name: str, smiles: str, dose: str) -> str:
    clean_name = drug_name.strip()
    clean_smiles = canonicalize_smiles_rdkit(smiles.strip() or COMMON_FDA_SMILES.get(clean_name.lower(), ""))
    if not clean_smiles:
        raise ValueError(f"Missing SMILES for drug '{clean_name}'")
    clean_dose = dose.strip() or "0.5 uM"
    return f"Drug name: {clean_name}\nDrug SMILES: {clean_smiles}\nConcentration: {clean_dose}"


class PortableAssetCache:
    """Loads CellGemma gene vocabularies & verified baselines from local repo or API (zero torch)."""

    def __init__(self, api_url: str = DEFAULT_API_URL):
        self.api_url = api_url.rstrip("/")
        self.repo_public = Path(__file__).resolve().parent.parent / "worker" / "public"
        self._json_cache: dict[str, Any] = {}

    def _load_asset_json(self, asset_path: str) -> Any:
        norm = "/" + asset_path.lstrip("/")
        if norm in self._json_cache:
            return self._json_cache[norm]

        local_file = self.repo_public / norm.lstrip("/")
        if local_file.exists():
            data = json.loads(local_file.read_text(encoding="utf-8"))
        else:
            url = f"{self.api_url}{norm}"
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.loads(resp.read().decode("utf-8"))
        self._json_cache[norm] = data
        return data

    def load_genes(self, dataset: str = "tahoe") -> list[str]:
        ds = dataset.lower()
        asset = "/assets/data/k562_genes.json" if ds == "k562" else "/assets/data/tahoe_genes.json"
        raw = self._load_asset_json(asset)
        if not isinstance(raw, list) or not raw:
            raise ValueError(f"Malformed gene vocabulary asset: {asset}")
        return [str(g).strip().upper() for g in raw]

    def load_baseline(
        self,
        *,
        dataset: str = "tahoe",
        cell_context: str = "A549",
        baseline_asset: str | None = None,
        expected_baseline_id: str | None = None,
        expected_sha256: str | None = None,
    ) -> tuple[list[str], Any, Any]:
        import numpy as np

        ds = dataset.lower()
        genes = self.load_genes(ds)
        ctx_upper = (cell_context or "").strip().upper()

        is_default = (
            (ds == "tahoe" and (not ctx_upper or ctx_upper in ("A549", "ACH-000681")))
            or (ds == "k562" and (not ctx_upper or ctx_upper in ("K562", "ACH-000551")))
        )

        if baseline_asset and not str(baseline_asset).endswith("_baseline_0.json"):
            raw = self._load_asset_json(str(baseline_asset))
            actual_id = str(raw.get("baseline_id") or "")
            if expected_baseline_id and actual_id != expected_baseline_id:
                raise ValueError(
                    f"Baseline ID mismatch for {baseline_asset}: expected '{expected_baseline_id}', got '{actual_id}'"
                )
            ctrl_list = raw.get("ctrl_expr")
            base_list = raw.get("baseline")
            if not isinstance(ctrl_list, list) or not isinstance(base_list, list) or len(ctrl_list) != len(genes):
                raise ValueError(f"Malformed per-line baseline asset: {baseline_asset}")
            depmap_id = str(raw.get("depmap_id") or "")
            recomputed_src = json.dumps(
                {"depmap_id": depmap_id, "n_genes": len(ctrl_list), "ctrl_expr": ctrl_list},
                separators=(",", ":"),
            ).encode("utf-8")
            recomputed_sha = hashlib.sha256(recomputed_src).hexdigest()
            if expected_sha256 and recomputed_sha.lower() != expected_sha256.lower():
                raise ValueError(
                    f"Baseline SHA-256 mismatch for {baseline_asset}: expected '{expected_sha256}', got '{recomputed_sha}'"
                )
            return genes, np.asarray(ctrl_list, dtype=np.float32), np.asarray(base_list, dtype=np.float32)

        if not is_default:
            raise ValueError(
                f"Refusing to fall back to default {ds} baseline for non-default cell_context='{cell_context}' "
                "(missing verified per-line baseline_asset / baseline_sha256)."
            )

        default_asset = "/assets/data/k562_baseline_0.json" if ds == "k562" else "/assets/data/tahoe_baseline_0.json"
        raw = self._load_asset_json(default_asset)
        ctrl_list = raw.get("ctrl_expr")
        base_list = raw.get("baseline")
        if not isinstance(ctrl_list, list) or not isinstance(base_list, list) or len(ctrl_list) != len(genes):
            raise ValueError(f"Malformed default baseline asset: {default_asset}")
        return genes, np.asarray(ctrl_list, dtype=np.float32), np.asarray(base_list, dtype=np.float32)


# ---------------------------------------------------------------------------
# Numerically Stable Log-Softmax & Parity Math (NumPy only)
# ---------------------------------------------------------------------------

def np_log_softmax(logits_1d: Any) -> Any:
    import numpy as np

    x = np.asarray(logits_1d, dtype=np.float64)
    if x.ndim != 1:
        x = x.reshape(-1)
    if not np.all(np.isfinite(x)):
        raise RuntimeError(
            "Non-finite (NaN/Inf) logits detected! This usually means a broken quantization "
            "(e.g. GGUF without bf16 ffn_down or MLX with quantized Per-Layer Embeddings)."
        )
    m = float(np.max(x))
    shifted = x - m
    lse = m + math.log(float(np.sum(np.exp(shifted))))
    return x - lse


def cosine_similarity(a: Sequence[float], b: Sequence[float]) -> float:
    if len(a) != len(b) or not a:
        return 0.0
    dot = sum(float(x) * float(y) for x, y in zip(a, b))
    na = math.sqrt(sum(float(x) ** 2 for x in a))
    nb = math.sqrt(sum(float(y) ** 2 for y in b))
    if na <= 0.0 or nb <= 0.0:
        return 0.0
    return round(dot / (na * nb), 4)


def pearson_r(xs: Sequence[float], ys: Sequence[float]) -> float | None:
    n = len(xs)
    if n < 3 or n != len(ys):
        return None
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    if dx <= 0.0 or dy <= 0.0:
        return None
    return round(num / (dx * dy), 4)


def jaccard_sets(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return 1.0
    union = a | b
    return round(len(a & b) / len(union), 4) if union else 0.0


# ---------------------------------------------------------------------------
# Portable Scoring Backends (MLX & llama.cpp)
# ---------------------------------------------------------------------------

class MlxSpeedrunBackend:
    """Apple Silicon MLX 2-step logit-screen scorer (`mlx-8bit-ple-safe`).

    Hardened with Apple Silicon MLX fixes adapted from:
    - robert-mcdermott/cellgemma-mlx (Apache-2.0, commit 7f6e2131):
      CELLGEMMA_MLX_MODEL env support, <turn|> EOS registration, notebook warning filter.
    - shamsburki/organtox-nam (MIT, commit 25c8c9f4):
      explicit Metal cache clearing on 16 GB unified memory; see mlx_bf16_engine.py
      for zero-RAM NVMe mmap PLE + gene-pruned lm_head bit-exact BF16 on 16 GB Macs.
    """

    def __init__(self, model_id: str, *, allow_kv_reuse: bool = True) -> None:
        import warnings

        # Suppress harmless ipywidgets warning outside notebooks (robert-mcdermott/cellgemma-mlx, Apache-2.0)
        warnings.filterwarnings("ignore", message="IProgress not found")
        import mlx.core as mx  # type: ignore
        import mlx_lm  # type: ignore

        resolved_model = (
            os.environ.get("CELLGEMMA_MLX_MODEL", "").strip()
            if model_id == DEFAULT_MLX_MODEL_ID and os.environ.get("CELLGEMMA_MLX_MODEL", "").strip()
            else model_id
        )
        self.mx = mx
        self.mlx_lm = mlx_lm
        self.model_id = resolved_model
        self.allow_kv_reuse = allow_kv_reuse
        self.runtime_precision = BACKEND_RUNTIME_PRECISION["mlx"]

        t0 = time.time()
        print(f"[mlx] Loading {resolved_model} ...", flush=True)
        self.model, self.tokenizer = mlx_lm.load(resolved_model)
        # Register <turn|> as EOS just like Google's reference & robert-mcdermott/cellgemma-mlx (Apache-2.0)
        if hasattr(self.tokenizer, "add_eos_token"):
            self.tokenizer.add_eos_token("<turn|>")
        self._hf_tok = getattr(self.tokenizer, "_tokenizer", self.tokenizer)
        self.device_label = self._detect_device_label()
        self.model_sha = self._detect_model_sha(resolved_model)
        self.canary_summary = self.run_tokenizer_canary()
        print(
            f"[mlx] Loaded in {time.time() - t0:.1f}s | device={self.device_label} | sha={self.model_sha}",
            flush=True,
        )

    def _detect_device_label(self) -> str:
        chip = platform.machine()
        if platform.system() == "Darwin":
            try:
                import subprocess

                out = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True, timeout=3).strip()
                if out:
                    return f"{out} (MLX)"
            except Exception:
                pass
        return f"Apple Silicon {chip} (MLX)"

    def _detect_model_sha(self, model_id: str) -> str:
        if Path(model_id).exists():
            return hashlib.sha256(str(Path(model_id).resolve()).encode("utf-8")).hexdigest()[:12]
        try:
            from huggingface_hub import hf_hub_download  # type: ignore

            cfg_path = Path(hf_hub_download(model_id, "config.json", local_files_only=True))
            if cfg_path.parent.parent.name == "snapshots":
                return cfg_path.parent.name[:12]
        except Exception:
            pass
        return hashlib.sha256(model_id.encode("utf-8")).hexdigest()[:12]

    def _encode_no_special(self, text: str) -> list[int]:
        try:
            ids = self._hf_tok.encode(text, add_special_tokens=False)
        except TypeError:
            ids = self.tokenizer.encode(text)
        return [int(x) for x in ids]

    def run_tokenizer_canary(self) -> dict[str, Any]:
        unk_id = getattr(self._hf_tok, "unk_token_id", None)
        gene_ids: dict[str, int] = {}
        broken: list[str] = []
        for gene in CANARY_GENE_SYMBOLS:
            enc = self._encode_no_special(gene)
            if len(enc) != 1 or enc[0] < 0 or (unk_id is not None and enc[0] == unk_id):
                broken.append(f"{gene}->{enc!r}")
            else:
                gene_ids[gene] = enc[0]
        if broken:
            raise RuntimeError(
                "Startup integrity canary FAILED on MLX tokenizer: gene symbol(s) split into multiple tokens "
                f"({', '.join(broken)}). Use a PLE-safe CellGemma MLX conversion such as {DEFAULT_MLX_MODEL_ID}."
            )

        eot_id = None
        if hasattr(self._hf_tok, "convert_tokens_to_ids"):
            eot_id = self._hf_tok.convert_tokens_to_ids("<turn|>")
        if not isinstance(eot_id, int) or eot_id < 0 or (unk_id is not None and eot_id == unk_id):
            raise RuntimeError(f"Startup integrity canary FAILED: invalid <turn|> token ID {eot_id!r}.")

        tok_plus = self._encode_no_special("+")
        tok_minus = self._encode_no_special("-")
        if not tok_plus or not tok_minus:
            raise RuntimeError(f"Could not encode '+' ({tok_plus}) or '-' ({tok_minus}).")
        self.id_plus = tok_plus[0]
        self.id_minus = tok_minus[0]

        gene_str = ", ".join(f"{g}={tid}" for g, tid in gene_ids.items())
        print(f"[canary] PASS (MLX) | <turn|>={eot_id} | '+'={self.id_plus}, '-'={self.id_minus} | {gene_str}", flush=True)
        return {"ok": True, "gene_token_ids": gene_ids, "eot_token_id": eot_id}

    def resolve_gene_token_ids(self, genes: Sequence[str]) -> tuple[list[str], list[int]]:
        unk_id = getattr(self._hf_tok, "unk_token_id", None)
        valid_genes: list[str] = []
        valid_ids: list[int] = []
        has_conv = hasattr(self._hf_tok, "convert_tokens_to_ids")
        for g in genes:
            sym = str(g).strip().upper()
            if not sym:
                continue
            tid = None
            if has_conv:
                cand = self._hf_tok.convert_tokens_to_ids(sym)
                if isinstance(cand, int) and cand >= 0 and cand != unk_id:
                    tid = cand
            if tid is None:
                enc = self._encode_no_special(sym)
                if len(enc) == 1 and enc[0] != unk_id:
                    tid = enc[0]
            if tid is not None:
                valid_genes.append(sym)
                valid_ids.append(tid)
        return valid_genes, valid_ids

    def score_prompt(
        self,
        full_turn: str,
        gene_names: Sequence[str],
        gene_token_ids: Sequence[int],
    ) -> tuple[dict[str, float], dict[str, Any]]:
        import numpy as np

        mx = self.mx
        prompt_ids = self._encode_no_special(full_turn)
        kv_reused = False
        logits_up_np = None
        logits_dn_np = None

        if self.allow_kv_reuse:
            try:
                from mlx_lm.models.cache import make_prompt_cache  # type: ignore

                cache = make_prompt_cache(self.model)
                trimmable = bool(cache) and all(
                    hasattr(c, "trim") and (not hasattr(c, "is_trimmable") or c.is_trimmable())
                    for c in cache
                )
                if trimmable:
                    _ = self.model(mx.array([prompt_ids]), cache=cache)
                    out_up = self.model(mx.array([[self.id_plus]]), cache=cache)[0, -1, :]
                    mx.eval(out_up)
                    logits_up_np = np.array(out_up.astype(mx.float32), copy=False)
                    for c in cache:
                        c.trim(1)
                    out_dn = self.model(mx.array([[self.id_minus]]), cache=cache)[0, -1, :]
                    mx.eval(out_dn)
                    logits_dn_np = np.array(out_dn.astype(mx.float32), copy=False)
                    kv_reused = True
            except Exception:
                logits_up_np = None
                logits_dn_np = None
                kv_reused = False

        if logits_up_np is None or logits_dn_np is None:
            out_up = self.model(mx.array([prompt_ids + [self.id_plus]]))[0, -1, :]
            mx.eval(out_up)
            logits_up_np = np.array(out_up.astype(mx.float32), copy=False)

            out_dn = self.model(mx.array([prompt_ids + [self.id_minus]]))[0, -1, :]
            mx.eval(out_dn)
            logits_dn_np = np.array(out_dn.astype(mx.float32), copy=False)

        log_p_up = np_log_softmax(logits_up_np)
        log_p_dn = np_log_softmax(logits_dn_np)
        idx_arr = np.asarray(gene_token_ids, dtype=np.int64)
        diffs = log_p_up[idx_arr] - log_p_dn[idx_arr]
        scores = {g: float(diffs[i]) for i, g in enumerate(gene_names)}
        # Prevent Metal unified-memory growth across 250-drug blocks on 16 GB Apple Silicon Macs
        if hasattr(mx, "clear_cache"):
            mx.clear_cache()
        elif hasattr(mx, "metal") and hasattr(mx.metal, "clear_cache"):
            mx.metal.clear_cache()
        return scores, {"n_prompt_tokens": len(prompt_ids), "n_genes": len(gene_names), "kv_reused": kv_reused}


class LlamaCppSpeedrunBackend:
    """CPU / Vulkan llama.cpp 2-step logit-screen scorer (`llamacpp-q8-bf16ffn`)."""

    def __init__(
        self,
        *,
        model_path: str = "",
        hf_repo: str = "",
        hf_file: str = "",
        n_ctx: int = 4096,
        n_threads: int = 0,
        n_gpu_layers: int = 0,
        allow_kv_reuse: bool = True,
    ) -> None:
        import llama_cpp  # type: ignore

        self.llama_cpp = llama_cpp
        self.allow_kv_reuse = allow_kv_reuse
        self.runtime_precision = BACKEND_RUNTIME_PRECISION["llamacpp"]

        if not model_path and not (hf_repo and hf_file):
            raise ValueError(
                "For --backend llamacpp, provide --model-path <path/to/cellgemma.gguf> "
                "(or both --hf-repo and --hf-file). The GGUF MUST have ~20k gene tokens retyped to "
                "USER_DEFINED and ffn_down kept in bf16."
            )

        threads = n_threads if n_threads > 0 else max(1, (os.cpu_count() or 4))
        t0 = time.time()
        if model_path:
            p = Path(model_path)
            if not p.exists():
                raise FileNotFoundError(f"GGUF file not found: {p}")
            self.model_id = p.name
            self.model_sha = self._hash_file_header(p)
            print(f"[llamacpp] Loading GGUF {p.name} (n_ctx={n_ctx}, n_threads={threads}, n_gpu_layers={n_gpu_layers}) ...", flush=True)
            self.llm = llama_cpp.Llama(
                model_path=str(p),
                n_ctx=n_ctx,
                n_threads=threads,
                n_gpu_layers=n_gpu_layers,
                logits_all=False,
                verbose=False,
            )
        else:
            self.model_id = f"{hf_repo}/{hf_file}"
            self.model_sha = hashlib.sha256(self.model_id.encode("utf-8")).hexdigest()[:12]
            print(f"[llamacpp] Loading HF GGUF {self.model_id} ...", flush=True)
            self.llm = llama_cpp.Llama.from_pretrained(
                repo_id=hf_repo,
                filename=hf_file,
                n_ctx=n_ctx,
                n_threads=threads,
                n_gpu_layers=n_gpu_layers,
                logits_all=False,
                verbose=False,
            )

        self.n_vocab = int(self.llm.n_vocab())
        self.device_label = f"CPU llama.cpp ({threads}T)" if n_gpu_layers == 0 else f"llama.cpp (ngl={n_gpu_layers})"
        self.canary_summary = self.run_tokenizer_canary()
        print(
            f"[llamacpp] Loaded in {time.time() - t0:.1f}s | vocab={self.n_vocab} | device={self.device_label}",
            flush=True,
        )

    @staticmethod
    def _hash_file_header(path: Path) -> str:
        h = hashlib.sha256()
        with path.open("rb") as f:
            h.update(f.read(4 * 1024 * 1024))
        return h.hexdigest()[:12]

    def _tokenize(self, text: str, *, special: bool = False) -> list[int]:
        return [int(t) for t in self.llm.tokenize(text.encode("utf-8"), add_bos=False, special=special)]

    def run_tokenizer_canary(self) -> dict[str, Any]:
        gene_ids: dict[str, int] = {}
        broken: list[str] = []
        for gene in CANARY_GENE_SYMBOLS:
            enc = self._tokenize(gene, special=False)
            if len(enc) != 1 or enc[0] < 0 or enc[0] >= self.n_vocab:
                broken.append(f"{gene}->{enc!r}")
            else:
                gene_ids[gene] = enc[0]
        if broken:
            raise RuntimeError(
                "Startup integrity canary FAILED on llama.cpp GGUF tokenizer: gene symbol(s) were split into "
                f"multiple subword tokens ({', '.join(broken)}). You MUST convert the GGUF with all ~20k gene "
                "tokens retyped to USER_DEFINED (and keep ffn_down in bf16)."
            )

        eot_enc = self._tokenize("<turn|>", special=True)
        if len(eot_enc) != 1 or eot_enc[0] < 0:
            raise RuntimeError(
                f"Startup integrity canary FAILED: `<turn|>` tokenized to {eot_enc!r} instead of 1 special token."
            )
        eot_id = eot_enc[0]

        tok_plus = self._tokenize("+", special=False)
        tok_minus = self._tokenize("-", special=False)
        if not tok_plus or not tok_minus:
            raise RuntimeError(f"Could not tokenize '+' ({tok_plus}) or '-' ({tok_minus}).")
        self.id_plus = tok_plus[0]
        self.id_minus = tok_minus[0]

        gene_str = ", ".join(f"{g}={tid}" for g, tid in gene_ids.items())
        print(f"[canary] PASS (llama.cpp) | <turn|>={eot_id} | '+'={self.id_plus}, '-'={self.id_minus} | {gene_str}", flush=True)
        return {"ok": True, "gene_token_ids": gene_ids, "eot_token_id": eot_id}

    def resolve_gene_token_ids(self, genes: Sequence[str]) -> tuple[list[str], list[int]]:
        valid_genes: list[str] = []
        valid_ids: list[int] = []
        for g in genes:
            sym = str(g).strip().upper()
            if not sym:
                continue
            enc = self._tokenize(sym, special=False)
            if len(enc) == 1 and 0 <= enc[0] < self.n_vocab:
                valid_genes.append(sym)
                valid_ids.append(enc[0])
        return valid_genes, valid_ids

    def _read_last_logits(self) -> Any:
        import numpy as np

        ctx_ptr = getattr(getattr(self.llm, "_ctx", None), "ctx", None)
        if ctx_ptr is not None:
            for fn_name, call_args in (
                ("llama_get_logits_ith", (ctx_ptr, -1)),
                ("llama_get_logits", (ctx_ptr,)),
            ):
                fn = getattr(self.llama_cpp, fn_name, None)
                if fn is not None:
                    ptr = fn(*call_args)
                    if ptr:
                        buf = ctypes.cast(ptr, ctypes.POINTER(ctypes.c_float))
                        return np.ctypeslib.as_array(buf, shape=(self.n_vocab,)).copy()

        # Fallback if scores array is populated
        scores = getattr(self.llm, "scores", None)
        if scores is not None and len(scores) > 0:
            idx = max(0, int(getattr(self.llm, "n_tokens", 1)) - 1)
            return np.asarray(scores[idx], dtype=np.float32).copy()

        raise RuntimeError("Could not extract last-token logits from llama.cpp context.")

    def score_prompt(
        self,
        full_turn: str,
        gene_names: Sequence[str],
        gene_token_ids: Sequence[int],
    ) -> tuple[dict[str, float], dict[str, Any]]:
        import numpy as np

        prompt_ids = self._tokenize(full_turn, special=True)
        bos_id = int(self.llm.token_bos())
        if prompt_ids and prompt_ids[0] != bos_id and full_turn.startswith("<bos>"):
            prompt_ids = [bos_id] + prompt_ids

        kv_reused = False
        logits_up = None
        logits_dn = None

        if self.allow_kv_reuse and hasattr(self.llm, "save_state") and hasattr(self.llm, "load_state"):
            try:
                self.llm.reset()
                self.llm.eval(prompt_ids)
                prefix_state = self.llm.save_state()

                self.llm.eval([self.id_plus])
                logits_up = self._read_last_logits()

                self.llm.load_state(prefix_state)
                self.llm.eval([self.id_minus])
                logits_dn = self._read_last_logits()
                kv_reused = True
            except Exception:
                logits_up = None
                logits_dn = None
                kv_reused = False

        if logits_up is None or logits_dn is None:
            self.llm.reset()
            self.llm.eval(prompt_ids + [self.id_plus])
            logits_up = self._read_last_logits()

            self.llm.reset()
            self.llm.eval(prompt_ids + [self.id_minus])
            logits_dn = self._read_last_logits()

        log_p_up = np_log_softmax(logits_up)
        log_p_dn = np_log_softmax(logits_dn)
        idx_arr = np.asarray(gene_token_ids, dtype=np.int64)
        diffs = log_p_up[idx_arr] - log_p_dn[idx_arr]
        scores = {g: float(diffs[i]) for i, g in enumerate(gene_names)}
        return scores, {"n_prompt_tokens": len(prompt_ids), "n_genes": len(gene_names), "kv_reused": kv_reused}


# ---------------------------------------------------------------------------
# Control Plane HTTP Helpers (`/api/blocks/lease`, `/api/blocks/submit`, `/api/screens`, `/api/feedback`)
# ---------------------------------------------------------------------------

def _http_json(
    url: str,
    *,
    method: str = "GET",
    payload: dict[str, Any] | None = None,
    timeout: int = 60,
    max_retries: int = 3,
) -> dict[str, Any]:
    headers = {
        "User-Agent": USER_AGENT,
        "Accept": "application/json",
    }
    body: bytes | None = None
    if payload is not None:
        headers["Content-Type"] = "application/json"
        body = json.dumps(payload, separators=(",", ":"), ensure_ascii=False).encode("utf-8")

    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        req = urllib.request.Request(url, data=body, headers=headers, method=method)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read().decode("utf-8")
                return json.loads(raw) if raw.strip() else {}
        except urllib.error.HTTPError as exc:
            err_body = exc.read().decode("utf-8", errors="replace")[:500]
            if exc.code < 500 and exc.code != 429:
                raise RuntimeError(f"HTTP {exc.code} from {url}: {err_body}") from exc
            last_err = RuntimeError(f"HTTP {exc.code} from {url}: {err_body}")
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
        if attempt < max_retries:
            time.sleep(min(15, 2 ** attempt))
    raise RuntimeError(f"{method} {url} failed after {max_retries} attempts: {last_err}")


def fetch_canonical_bf16_reference(
    api_url: str,
    *,
    reference_json_path: str = "",
) -> dict[str, Any] | None:
    """Load canonical pytorch-bf16 Panobinostat A549 reference from local JSON or live /api/screens."""
    if reference_json_path:
        p = Path(reference_json_path)
        if p.exists():
            data = json.loads(p.read_text(encoding="utf-8"))
            if isinstance(data, dict) and isinstance(data.get("entries"), list) and data["entries"]:
                return data["entries"][0]
            if isinstance(data, dict):
                return data

    query = urllib.parse.urlencode({"cell": "A549", "drug": "Panobinostat", "limit": 20})
    url = f"{api_url.rstrip('/')}/api/screens?{query}"
    try:
        resp = _http_json(url, method="GET", timeout=20, max_retries=2)
        entries = resp.get("entries") or []
        if not isinstance(entries, list) or not entries:
            return None
        # Prefer exact 0.5 uM match first, else closest A549 Panobinostat entry
        exact = [
            e for e in entries
            if str(e.get("drug_name", "")).strip().lower() == "panobinostat"
            and abs(float(e.get("dose_um", -1.0)) - 0.5) < 1e-4
        ]
        if exact:
            return exact[0]
        pan = [e for e in entries if str(e.get("drug_name", "")).strip().lower() == "panobinostat"]
        return pan[0] if pan else entries[0]
    except Exception as exc:
        print(f"[warn] Could not fetch live bf16 reference from {url} ({exc}).", flush=True)
        return None


def _extract_gene_score_map(compact_or_record: dict[str, Any]) -> dict[str, float]:
    src = compact_or_record.get("compact_genes") if isinstance(compact_or_record.get("compact_genes"), dict) else compact_or_record
    out: dict[str, float] = {}
    for key in ("pathway_markers", "top_up", "top_down"):
        for item in src.get(key) or []:
            if isinstance(item, dict) and item.get("gene"):
                out[str(item["gene"]).upper()] = float(item.get("score", 0.0))
            elif isinstance(item, (list, tuple)) and len(item) >= 2:
                out[str(item[0]).upper()] = float(item[1])
    return out


def _extract_gene_set(compact_or_record: dict[str, Any], key: str) -> set[str]:
    src = compact_or_record.get("compact_genes") if isinstance(compact_or_record.get("compact_genes"), dict) else compact_or_record
    out: set[str] = set()
    for item in src.get(key) or []:
        if isinstance(item, dict) and item.get("gene"):
            out.add(str(item["gene"]).upper())
        elif isinstance(item, (list, tuple)) and len(item) >= 1:
            out.add(str(item[0]).upper())
    return out


# ---------------------------------------------------------------------------
# Canary-Only Mode (Panobinostat 0.5 uM in A549)
# ---------------------------------------------------------------------------

def run_canary_only(args: argparse.Namespace, backend_obj: Any) -> dict[str, Any]:
    assets = PortableAssetCache(args.api_url)
    genes, ctrl_expr, baseline = assets.load_baseline(
        dataset=CANARY_DRUG["dataset"],
        cell_context=CANARY_DRUG["cell_context"],
    )
    valid_genes, valid_gene_ids = backend_obj.resolve_gene_token_ids(genes)
    pert_text = format_drug_perturbation_text(
        CANARY_DRUG["drug_name"],
        CANARY_DRUG["smiles"],
        CANARY_DRUG["dose"],
    )
    full_turn = wrap_gemma4_turn(build_prompt(pert_text, genes, ctrl_expr, baseline))

    print(
        f"\n[canary-run] Scoring {CANARY_DRUG['drug_name']} ({CANARY_DRUG['dose']}) in {CANARY_DRUG['cell_context']} "
        f"({len(valid_genes):,} single-token genes) ...",
        flush=True,
    )
    t0 = time.time()
    gene_scores, run_stats = backend_obj.score_prompt(full_turn, valid_genes, valid_gene_ids)
    elapsed = time.time() - t0

    record = pack_screen_block.pack_drug_record(
        drug=CANARY_DRUG["drug_name"],
        gene_scores=gene_scores,
        smiles=CANARY_DRUG["smiles"],
        dose=CANARY_DRUG["dose_um"],
        cell_context=CANARY_DRUG["cell_context"],
        cell_depmap_id=CANARY_DRUG["cell_depmap_id"],
        pubchem_cid=CANARY_DRUG["pubchem_cid"],
        dataset=CANARY_DRUG["dataset"],
    )

    pw12 = record["pathway_12"]
    pw_map = dict(zip(pack_screen_block.PATHWAY_IDS, pw12))
    sanity = {
        "n_genes_scored": len(gene_scores),
        "growth_engine_negative": pw_map.get("growth_engine", 0.0) < 0.0,
        "cell_cycle_brakes_positive": pw_map.get("cell_cycle_brakes", 0.0) > 0.0,
        "cdkn1a_score": round(gene_scores.get("CDKN1A", 0.0), 4),
        "myc_score": round(gene_scores.get("MYC", 0.0), 4),
        "hdaci_direction_ok": (pw_map.get("growth_engine", 0.0) < 0.0 and pw_map.get("cell_cycle_brakes", 0.0) > 0.0),
    }

    ref = fetch_canonical_bf16_reference(args.api_url, reference_json_path=args.reference_json)
    parity: dict[str, Any] = {"reference_found": False}
    if ref and isinstance(ref.get("pathway_12"), list) and len(ref["pathway_12"]) == 12:
        ref_pw12 = [float(v) for v in ref["pathway_12"]]
        pw_cos = cosine_similarity(pw12, ref_pw12)
        up_jac = jaccard_sets(_extract_gene_set(record, "top_up"), _extract_gene_set(ref, "top_up"))
        dn_jac = jaccard_sets(_extract_gene_set(record, "top_down"), _extract_gene_set(ref, "top_down"))

        local_markers = _extract_gene_score_map(record)
        ref_markers = _extract_gene_score_map(ref)
        shared_genes = sorted(set(local_markers.keys()) & set(ref_markers.keys()))
        xs = [local_markers[g] for g in shared_genes]
        ys = [ref_markers[g] for g in shared_genes]
        marker_r = pearson_r(xs, ys)
        sign_agree = (
            round(
                sum(1 for x, y in zip(xs, ys) if (x >= 0 and y >= 0) or (x < 0 and y < 0)) / len(shared_genes),
                4,
            )
            if shared_genes
            else None
        )
        dose_exact = abs(float(ref.get("dose_um", -1.0)) - 0.5) < 1e-4
        parity = {
            "reference_found": True,
            "reference_exp_key": ref.get("exp_key"),
            "reference_dose_um": ref.get("dose_um"),
            "reference_dose_exact_match": dose_exact,
            "pathway_12_cosine": pw_cos,
            "top50_up_jaccard": up_jac,
            "top50_down_jaccard": dn_jac,
            "shared_marker_count": len(shared_genes),
            "shared_marker_pearson_r": marker_r,
            "shared_marker_sign_agreement": sign_agree,
        }

    report: dict[str, Any] = {
        "schema": "vcah-portable-canary-v1",
        "status": "COMMUNITY_BETA",
        "backend": args.backend,
        "runtime_precision": backend_obj.runtime_precision,
        "model_id": backend_obj.model_id,
        "model_sha": backend_obj.model_sha,
        "device": backend_obj.device_label,
        "os": f"{platform.system()} {platform.release()} ({platform.machine()})",
        "drug": CANARY_DRUG["drug_name"],
        "dose_um": CANARY_DRUG["dose_um"],
        "cell_context": CANARY_DRUG["cell_context"],
        "elapsed_sec": round(elapsed, 2),
        "kv_reused": bool(run_stats.get("kv_reused")),
        "tokenizer_canary": backend_obj.canary_summary,
        "biological_sanity": sanity,
        "parity_vs_bf16": parity,
        "pathway_12": pw12,
        "summary": record["summary"],
        "top_up_10": record["top_up"][:10],
        "top_down_10": record["top_down"][:10],
    }

    print("\n" + "=" * 78)
    print("VirtualCellAtHome — Portable Speedrun Canary Parity Report")
    print("=" * 78)
    print(f"Backend / Precision : {args.backend} ({backend_obj.runtime_precision}) [COMMUNITY BETA]")
    print(f"Model / Device      : {backend_obj.model_id} | {backend_obj.device_label}")
    print(f"Reference Condition : {CANARY_DRUG['drug_name']} {CANARY_DRUG['dose']} in {CANARY_DRUG['cell_context']} (ACH-000681)")
    print(f"Elapsed Time        : {elapsed:.2f}s (kv_reused={run_stats.get('kv_reused')}, genes={len(gene_scores):,})")
    print(f"Pathway Summary     : {record['summary']}")
    print(f"Top 10 UP           : {', '.join(f'{g}({s:+.2f})' for g, s in record['top_up'][:10])}")
    print(f"Top 10 DOWN         : {', '.join(f'{g}({s:+.2f})' for g, s in record['top_down'][:10])}")
    print(
        f"HDACi Sanity Check  : growth_engine={pw_map.get('growth_engine', 0.0):+.1f}, "
        f"cell_cycle_brakes={pw_map.get('cell_cycle_brakes', 0.0):+.1f}, "
        f"CDKN1A={sanity['cdkn1a_score']:+.3f}, MYC={sanity['myc_score']:+.3f} "
        f"-> {'PASS' if sanity['hdaci_direction_ok'] else 'CHECK'}"
    )
    if parity.get("reference_found"):
        dose_note = "" if parity.get("reference_dose_exact_match") else f" (note: ref dose={parity.get('reference_dose_um')} uM)"
        print("-" * 78)
        print(f"Parity vs Canonical pytorch-bf16 Reference ({parity.get('reference_exp_key')}){dose_note}:")
        print(f"  12-Gauge Pathway Cosine : {parity['pathway_12_cosine']}")
        print(f"  Top-50 UP Jaccard       : {parity['top50_up_jaccard']}")
        print(f"  Top-50 DOWN Jaccard     : {parity['top50_down_jaccard']}")
        print(
            f"  Shared Markers ({parity['shared_marker_count']}) : "
            f"Pearson r={parity['shared_marker_pearson_r']} | Sign agreement={parity['shared_marker_sign_agreement']}"
        )
    else:
        print("-" * 78)
        print("Canonical pytorch-bf16 live reference not found/offline; local HDACi sanity checks reported above.")
    print("-" * 78)
    print(f"Please share this canary parity report at: {args.api_url.rstrip('/')}/feedback")
    print("=" * 78, flush=True)

    if args.save_canary_report:
        out_path = Path(args.save_canary_report)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"[canary] Saved JSON report to {out_path}", flush=True)

    if args.submit_feedback:
        msg = (
            f"[Portable Canary Report] backend={args.backend} ({backend_obj.runtime_precision}), "
            f"device={backend_obj.device_label}, model={backend_obj.model_id}, "
            f"Panobinostat 0.5uM A549 in {elapsed:.1f}s | "
            f"HDACi sanity={'PASS' if sanity['hdaci_direction_ok'] else 'CHECK'} "
            f"(growth={pw_map.get('growth_engine', 0.0):+.1f}, brakes={pw_map.get('cell_cycle_brakes', 0.0):+.1f}) | "
            f"bf16 parity: cos={parity.get('pathway_12_cosine')}, r={parity.get('shared_marker_pearson_r')}, "
            f"up_jac={parity.get('top50_up_jaccard')}, dn_jac={parity.get('top50_down_jaccard')}."
        )
        fb_resp = _http_json(
            f"{args.api_url.rstrip('/')}/api/feedback",
            method="POST",
            payload={
                "category": "feature",
                "handle": pack_screen_block.sanitize_worker_handle(args.handle),
                "message": msg[:1950],
                "page_url": f"{args.api_url.rstrip('/')}/contribute",
            },
        )
        print(f"[feedback] Submitted canary report -> {fb_resp}", flush=True)

    return report


# ---------------------------------------------------------------------------
# Block Screening Loop (`POST /api/blocks/lease` -> pack -> `POST /api/blocks/submit`)
# ---------------------------------------------------------------------------

def _extract_first_leased_block(resp: dict[str, Any]) -> tuple[str | None, dict[str, Any], list[dict[str, Any]]]:
    if isinstance(resp.get("blocks"), list) and resp["blocks"]:
        block_obj = resp["blocks"][0]
    elif isinstance(resp.get("block"), dict):
        block_obj = resp["block"]
    else:
        block_obj = resp
    lease_id = resp.get("lease_id") or block_obj.get("lease_id")
    items = (
        block_obj.get("drugs")
        or block_obj.get("tasks")
        or block_obj.get("items")
        or resp.get("drugs")
        or []
    )
    if not isinstance(items, list):
        items = []
    return lease_id, block_obj, items


def run_block_loop(args: argparse.Namespace, backend_obj: Any) -> None:
    assets = PortableAssetCache(args.api_url)
    api_base = args.api_url.rstrip("/")
    clean_handle = pack_screen_block.sanitize_worker_handle(args.handle)
    duration_budget_sec = DURATION_BUDGET_SECONDS.get(args.duration, 600)
    save_dir = Path(args.save_blocks_dir) if args.save_blocks_dir else None
    if save_dir is not None:
        save_dir.mkdir(parents=True, exist_ok=True)

    gene_tok_cache: dict[str, tuple[list[str], list[int]]] = {}
    stop_requested = False

    def _handle_sigint(_signum: int, _frame: Any) -> None:
        nonlocal stop_requested
        if stop_requested:
            print("\nSecond interrupt received; exiting immediately.", flush=True)
            sys.exit(130)
        stop_requested = True
        print("\nGraceful shutdown requested (Ctrl-C) — finishing current drug before submitting...", flush=True)

    signal.signal(signal.SIGINT, _handle_sigint)
    if hasattr(signal, "SIGTERM"):
        signal.signal(signal.SIGTERM, _handle_sigint)

    session_start = time.time()
    blocks_done = 0
    drugs_done = 0

    while not stop_requested:
        if args.max_blocks > 0 and blocks_done >= args.max_blocks:
            print(f"[done] Reached --max-blocks={args.max_blocks}; exiting cleanly.", flush=True)
            break
        if blocks_done > 0 and (time.time() - session_start) >= duration_budget_sec:
            print(f"[done] Reached --duration={args.duration} ({duration_budget_sec}s); exiting cleanly.", flush=True)
            break

        lease_payload: dict[str, Any] = {
            "worker_handle": clean_handle,
            "duration": args.duration,
            "count": 1,
            "gpu_model": backend_obj.device_label,
            "model_id": backend_obj.model_id,
            "model_sha": backend_obj.model_sha,
            "runtime_precision": backend_obj.runtime_precision,
            "client_version": CLIENT_VERSION,
        }
        try:
            lease_resp = _http_json(f"{api_base}/api/blocks/lease", method="POST", payload=lease_payload)
        except Exception as exc:
            print(f"[error] POST /api/blocks/lease failed: {exc}. Sleeping {args.poll_interval}s...", flush=True)
            time.sleep(args.poll_interval)
            continue

        lease_id, block_obj, raw_items = _extract_first_leased_block(lease_resp)
        if not raw_items:
            print(f"[idle] No queued logit-screen blocks available; sleeping {args.poll_interval}s...", flush=True)
            for _ in range(args.poll_interval):
                if stop_requested:
                    break
                time.sleep(1)
            continue

        block_id = str(block_obj.get("block_id") or block_obj.get("id") or lease_id or f"block-{int(time.time())}")
        cell_ctx = str(block_obj.get("cell_context") or block_obj.get("cell_name") or "A549")
        cell_depmap = str(block_obj.get("cell_depmap_id") or "")
        dataset = str(block_obj.get("dataset") or ("k562" if cell_ctx.upper() == "K562" else "tahoe")).lower()
        baseline_asset = block_obj.get("baseline_asset")
        baseline_id = block_obj.get("baseline_id")
        baseline_sha = block_obj.get("baseline_sha256")
        baseline_file_sha = block_obj.get("baseline_file_sha256")
        campaign_id = block_obj.get("campaign_id")

        work_items = raw_items[: args.max_drugs] if args.max_drugs > 0 else raw_items
        is_partial = (len(work_items) < len(raw_items)) or bool(args.partial)

        try:
            genes, ctrl_expr, baseline = assets.load_baseline(
                dataset=dataset,
                cell_context=cell_ctx,
                baseline_asset=str(baseline_asset) if baseline_asset else None,
                expected_baseline_id=str(baseline_id) if baseline_id else None,
                expected_sha256=str(baseline_sha) if baseline_sha else None,
            )
        except Exception as exc:
            print(f"[warn] Skipping block {block_id}: baseline load/verification failed ({exc})", flush=True)
            continue

        if dataset not in gene_tok_cache:
            gene_tok_cache[dataset] = backend_obj.resolve_gene_token_ids(genes)
        valid_genes, valid_gene_ids = gene_tok_cache[dataset]

        print(
            f"[block] Leased {block_id} | cell={cell_ctx} ({dataset}) | "
            f"scoring {len(work_items)}/{len(raw_items)} drug(s) | precision={backend_obj.runtime_precision}",
            flush=True,
        )

        t_blk = time.time()
        packed_records: list[dict[str, Any]] = []
        for idx, item in enumerate(work_items, start=1):
            if stop_requested:
                is_partial = True
                break
            d_name = str(item.get("drug_name") or item.get("drug") or item.get("name") or "").strip()
            d_smiles = str(item.get("smiles") or item.get("canonical_smiles") or "").strip()
            d_dose_um = item.get("dose_um") if item.get("dose_um") is not None else block_obj.get("dose_um")
            d_dose_str = str(item.get("dose") or (f"{d_dose_um} uM" if d_dose_um is not None else "0.5 uM"))
            if not d_name:
                continue
            try:
                pert_text = format_drug_perturbation_text(d_name, d_smiles, d_dose_str)
            except ValueError as exc:
                print(f"[warn] Skipping drug {d_name}: {exc}", flush=True)
                continue

            full_turn = wrap_gemma4_turn(build_prompt(pert_text, genes, ctrl_expr, baseline))
            td0 = time.time()
            g_scores, _ = backend_obj.score_prompt(full_turn, valid_genes, valid_gene_ids)
            dt = time.time() - td0
            rec = pack_screen_block.pack_drug_record(
                drug=d_name,
                gene_scores=g_scores,
                smiles=d_smiles,
                dose=d_dose_um if d_dose_um is not None else d_dose_str,
                cell_context=str(item.get("cell_context") or cell_ctx),
                cell_depmap_id=str(item.get("cell_depmap_id") or cell_depmap),
                pubchem_cid=item.get("pubchem_cid"),
                dataset=dataset,
                drug_id=str(item.get("drug_id") or item.get("id") or ""),
            )
            packed_records.append(rec)
            print(
                f"  [{idx}/{len(work_items)}] {d_name} ({rec['dose_um']} uM) in {dt:.1f}s | {rec['summary']}",
                flush=True,
            )

        if not packed_records:
            print(f"[warn] 0 drugs scored for block {block_id}; continuing.", flush=True)
            continue

        block_sec = time.time() - t_blk
        gz_bytes = pack_screen_block.pack_block_jsonl_gz(
            packed_records,
            block_id=block_id,
            dataset=dataset,
            cell_context=cell_ctx,
            model_id=backend_obj.model_id,
            worker_handle=clean_handle,
            source_credit=args.source_credit or clean_handle,
            source_license=args.source_license,
            duration=args.duration,
        )

        if save_dir is not None:
            out_file = save_dir / f"{block_id}.vcah-block.jsonl.gz"
            out_file.write_bytes(gz_bytes)
            print(f"[save] Wrote local copy {out_file} ({len(gz_bytes):,} B)", flush=True)

        submit_payload = pack_screen_block.build_submit_payload(
            packed_records,
            block_id=block_id,
            lease_id=lease_id,
            worker_handle=clean_handle,
            gpu_model=backend_obj.device_label,
            model_id=backend_obj.model_id,
            model_sha=backend_obj.model_sha,
            source_credit=args.source_credit or clean_handle,
            source_license=args.source_license,
            packed_bytes=len(gz_bytes),
            sha256_hex=hashlib.sha256(gz_bytes).hexdigest(),
            elapsed_sec=block_sec,
            duration=args.duration,
            runtime_precision=backend_obj.runtime_precision,
        )
        if baseline_id:
            submit_payload["baseline_id"] = baseline_id
        if baseline_sha:
            submit_payload["baseline_sha256"] = baseline_sha
        if baseline_file_sha:
            submit_payload["baseline_file_sha256"] = baseline_file_sha
        if campaign_id:
            submit_payload["campaign_id"] = campaign_id
        if is_partial:
            submit_payload["partial"] = True

        if args.dry_run:
            print(
                f"[dry-run] Skipping POST /api/blocks/submit for {block_id} "
                f"({len(packed_records)} drugs, {len(gz_bytes):,} B, runtime_precision={backend_obj.runtime_precision})",
                flush=True,
            )
        else:
            try:
                sub_resp = _http_json(f"{api_base}/api/blocks/submit", method="POST", payload=submit_payload)
                print(
                    f"[submit] block={block_id} | {len(packed_records)} drugs in {block_sec:.1f}s | "
                    f"packed={len(gz_bytes):,} B | partial={is_partial} | resp={sub_resp}",
                    flush=True,
                )
            except Exception as exc:
                print(f"[error] POST /api/blocks/submit failed for {block_id}: {exc}", flush=True)
                continue

        blocks_done += 1
        drugs_done += len(packed_records)

    print(
        f"Portable Speedrun session complete: {blocks_done} block(s), {drugs_done} drug(s) "
        f"in {time.time() - session_start:.1f}s.",
        flush=True,
    )


# ---------------------------------------------------------------------------
# CLI Entrypoint
# ---------------------------------------------------------------------------

def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "VirtualCellAtHome Portable Tier 1 Speedrun (COMMUNITY BETA). "
            "Runs 2-step logit screening on Apple Silicon MLX (mlx-8bit-ple-safe) "
            "or CPU/Vulkan llama.cpp (llamacpp-q8-bf16ffn)."
        )
    )
    parser.add_argument(
        "--backend",
        choices=["mlx", "llamacpp"],
        required=True,
        help="Portable inference backend: 'mlx' (Apple Silicon) or 'llamacpp' (CPU/Vulkan GGUF).",
    )
    parser.add_argument(
        "--canary-only",
        action="store_true",
        help="Run ONLY the 1-drug Panobinostat 0.5 uM (A549) parity verification canary and exit.",
    )
    parser.add_argument(
        "--model-id",
        default=DEFAULT_MLX_MODEL_ID,
        help=f"HuggingFace or local MLX model ID for --backend mlx (default: {DEFAULT_MLX_MODEL_ID}).",
    )
    parser.add_argument(
        "--model-path",
        default="",
        help="Path to local PLE-safe GGUF file for --backend llamacpp (USER_DEFINED genes + bf16 ffn_down).",
    )
    parser.add_argument("--hf-repo", default="", help="Optional HuggingFace repo ID for --backend llamacpp.")
    parser.add_argument("--hf-file", default="", help="Optional HuggingFace GGUF filename for --backend llamacpp.")
    parser.add_argument("--n-ctx", type=int, default=4096, help="Context window for llama.cpp (default: 4096).")
    parser.add_argument("--n-threads", type=int, default=0, help="CPU threads for llama.cpp (0 = auto).")
    parser.add_argument("--n-gpu-layers", type=int, default=0, help="Offloaded GPU layers for llama.cpp (default: 0 = CPU).")
    parser.add_argument("--no-kv-reuse", action="store_true", help="Disable prompt KV-cache reuse between '+' and '-' passes.")
    parser.add_argument("--api-url", default=DEFAULT_API_URL, help=f"VirtualCellAtHome API base URL (default: {DEFAULT_API_URL}).")
    parser.add_argument("--handle", default="anonymous", help="Public volunteer handle (no PII).")
    parser.add_argument("--duration", choices=["10m", "1h", "overnight"], default="10m", help="Block lease duration (default: 10m).")
    parser.add_argument("--max-blocks", type=int, default=1, help="Maximum blocks to run (default: 1; 0 = run until duration/Ctrl-C).")
    parser.add_argument("--max-drugs", type=int, default=0, help="Optional cap on drugs scored per leased block (0 = full block; sets partial=true when capped).")
    parser.add_argument("--partial", action="store_true", help="Submit block results with partial=true checkpoint flag.")
    parser.add_argument("--poll-interval", type=int, default=15, help="Seconds to wait when no blocks are queued (default: 15).")
    parser.add_argument("--source-credit", default="", help="Optional public credit tag.")
    parser.add_argument("--source-license", default="CC0-1.0", help="Data license tag (default: CC0-1.0).")
    parser.add_argument("--save-blocks-dir", default="", help="Optional directory to save local *.vcah-block.jsonl.gz copies.")
    parser.add_argument("--reference-json", default="", help="Optional local JSON file containing canonical bf16 Panobinostat reference.")
    parser.add_argument("--save-canary-report", default="", help="Optional path to save --canary-only JSON report.")
    parser.add_argument("--submit-feedback", action="store_true", help="In --canary-only mode, also POST the parity report summary to /api/feedback.")
    parser.add_argument("--dry-run", action="store_true", help="Score and pack blocks locally without uploading to /api/blocks/submit.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    print_community_beta_banner(args.backend, args.api_url)
    require_backend_dependencies(args.backend)

    if args.backend == "mlx":
        backend_obj: Any = MlxSpeedrunBackend(
            model_id=args.model_id,
            allow_kv_reuse=not args.no_kv_reuse,
        )
    else:
        backend_obj = LlamaCppSpeedrunBackend(
            model_path=args.model_path,
            hf_repo=args.hf_repo,
            hf_file=args.hf_file,
            n_ctx=args.n_ctx,
            n_threads=args.n_threads,
            n_gpu_layers=args.n_gpu_layers,
            allow_kv_reuse=not args.no_kv_reuse,
        )

    if args.canary_only:
        run_canary_only(args, backend_obj)
    else:
        run_block_loop(args, backend_obj)


if __name__ == "__main__":
    main()
