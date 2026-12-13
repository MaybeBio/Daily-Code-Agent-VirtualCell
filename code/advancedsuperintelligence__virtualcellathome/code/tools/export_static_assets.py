#!/usr/bin/env python3
"""Export compact, browser-ready CellGemma static assets from the local HF cache.

CPU-only (< 2 seconds). Reads only the lightweight metadata and 12 KB decoder
checkpoints (`controls_sample.json`, `decoders/{tahoe,k562}/*`) from
`google/cellgemma-e4b` without loading the 16 GB LLM weights or touching CUDA.

Outputs into `worker/public/assets/data/`:
  - tahoe_genes.json, tahoe_decoder.json, tahoe_baseline_0.json
  - k562_genes.json,  k562_decoder.json,  k562_baseline_0.json
  - rpe1_decoder.json, hepg2_decoder.json, jurkat_decoder.json

Maintained by @advancedsuperintelligence.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import time
from pathlib import Path
from typing import Any

import numpy as np
import safetensors.torch
import torch
from huggingface_hub import hf_hub_download
from torch import nn

MODEL_ID = "google/cellgemma-e4b"
DATASETS = ("tahoe", "k562")
DECODER_ONLY_DATASETS = ("rpe1", "hepg2", "jurkat")
DEFAULT_OUT_DIR = Path(__file__).resolve().parent.parent / "worker" / "public" / "assets" / "data"


class ExpressionDecoder(nn.Module):
    """Exact PyTorch reference implementation of CellGemma's Stage-2 ExpressionDecoder."""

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


def resolve_hf_file(filename: str, allow_download: bool = True) -> str:
    """Resolve a small metadata/decoder file from the local HF cache first."""
    try:
        return hf_hub_download(MODEL_ID, filename, local_files_only=True)
    except Exception:
        if not allow_download:
            raise
        return hf_hub_download(MODEL_ID, filename, local_files_only=False)


def load_hf_json(filename: str, allow_download: bool = True) -> Any:
    path = resolve_hf_file(filename, allow_download=allow_download)
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def round_nested(obj: Any, decimals: int) -> Any:
    if isinstance(obj, (list, tuple)):
        return [round_nested(v, decimals) for v in obj]
    return round(float(obj), decimals)


def write_compact_json(path: Path, payload: Any) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = json.dumps(payload, separators=(",", ":"), ensure_ascii=True)
    path.write_text(raw, encoding="utf-8")
    return path.stat().st_size


def run_exported_decoder_np(
    dec_json: dict[str, Any],
    features: np.ndarray,
    control_expression: np.ndarray,
) -> np.ndarray:
    """Pure NumPy/JS-equivalent forward pass using the exported JSON weights."""
    cfg = dec_json["config"]
    bn = dec_json["bn"]
    bn_eps = float(cfg.get("bn_eps", 1e-5))
    eps = float(cfg.get("eps", 1e-6))
    max_exp_arg = float(cfg.get("max_exp_arg", 88.0))

    ctrl = control_expression.astype(np.float64).reshape(-1, 1)
    x = np.concatenate([features.astype(np.float64), ctrl], axis=1)

    mean = np.asarray(bn["running_mean"], dtype=np.float64)
    var = np.asarray(bn["running_var"], dtype=np.float64)
    gamma = np.asarray(bn["weight"], dtype=np.float64)
    beta = np.asarray(bn["bias"], dtype=np.float64)
    x = ((x - mean) / np.sqrt(var + bn_eps)) * gamma + beta

    for layer in dec_json["layers"]:
        w = np.asarray(layer["weight"], dtype=np.float64)
        b = np.asarray(layer["bias"], dtype=np.float64)
        x = x @ w.T + b
        if layer.get("activation") == "relu":
            x = np.maximum(x, 0.0)

    ctrl_safe = ctrl - np.where(x >= 0.0, eps, -eps)
    exp_term = np.minimum(x / ctrl_safe, max_exp_arg)
    neg_delta = ctrl_safe * (np.exp(exp_term) - 1.0)
    out = np.where(x > 0.0, x, neg_delta) + eps
    return out.reshape(-1)


def verify_decoder_parity(
    dataset: str,
    torch_decoder: ExpressionDecoder,
    dec_json: dict[str, Any],
    baseline: np.ndarray,
    tolerance: float = 1e-4,
) -> dict[str, float]:
    """Verify exported JSON decoder matches PyTorch ExpressionDecoder within tolerance."""
    n_up = 2048
    n_down = 2048
    task_oh = [0.0] * 7 + [1.0]
    rng = np.random.default_rng(42)
    sample_idxs = rng.choice(len(baseline), size=n_up + n_down, replace=False)

    feats = []
    ctrl_vals = []
    for rank, idx in enumerate(sample_idxs[:n_up]):
        feats.append([1.0, float(rank), float(n_up), float(n_down)] + task_oh)
        ctrl_vals.append(float(baseline[idx]))
    for rank, idx in enumerate(sample_idxs[n_up:]):
        feats.append([0.0, float(rank), float(n_up), float(n_down)] + task_oh)
        ctrl_vals.append(float(baseline[idx]))

    feats_np = np.asarray(feats, dtype=np.float32)
    ctrl_np = np.asarray(ctrl_vals, dtype=np.float32)

    with torch.no_grad():
        ref = torch_decoder(
            torch.from_numpy(feats_np),
            torch.from_numpy(ctrl_np),
        ).cpu().numpy().reshape(-1)

    t0 = time.perf_counter()
    exported = run_exported_decoder_np(dec_json, feats_np, ctrl_np)
    dt_ms = (time.perf_counter() - t0) * 1000.0

    abs_err = np.abs(ref.astype(np.float64) - exported)
    max_abs_err = float(np.max(abs_err))
    mean_abs_err = float(np.mean(abs_err))

    if not math.isfinite(max_abs_err) or max_abs_err >= tolerance:
        raise AssertionError(
            f"[{dataset}] Decoder parity check failed: max_abs_err={max_abs_err:.6e} >= {tolerance}"
        )

    return {
        "n_genes_tested": len(sample_idxs),
        "max_abs_err": max_abs_err,
        "mean_abs_err": mean_abs_err,
        "exported_eval_ms": round(dt_ms, 3),
    }


def build_decoder_payload(
    dataset: str,
    cfg: dict[str, Any],
    state_dict: dict[str, torch.Tensor],
) -> dict[str, Any]:
    """Convert an ExpressionDecoder PyTorch state_dict into compact browser-ready JSON."""
    layers_export = []
    # mlp.0 is BatchNorm1d; linear layers sit at mlp.1, mlp.3, ..., mlp.(2*L+1)
    n_hidden = len(cfg["hidden_dims"])
    for layer_idx in range(n_hidden + 1):
        seq_idx = 1 + 2 * layer_idx
        w_key = f"mlp.{seq_idx}.weight"
        b_key = f"mlp.{seq_idx}.bias"
        layers_export.append({
            "weight": round_nested(state_dict[w_key].cpu().tolist(), 6),
            "bias": round_nested(state_dict[b_key].cpu().tolist(), 6),
            "activation": "relu" if layer_idx < n_hidden else "none",
        })

    return {
        "dataset": dataset,
        "model_id": MODEL_ID,
        "config": {
            "input_dim": int(cfg["input_dim"]),
            "hidden_dims": [int(h) for h in cfg["hidden_dims"]],
            "max_exp_arg": 88.0,
            "bn_eps": 1e-5,
            "eps": 1e-6,
        },
        "bn": {
            "weight": round_nested(state_dict["bn0.weight"].cpu().tolist(), 6),
            "bias": round_nested(state_dict["bn0.bias"].cpu().tolist(), 6),
            "running_mean": round_nested(state_dict["bn0.running_mean"].cpu().tolist(), 6),
            "running_var": round_nested(state_dict["bn0.running_var"].cpu().tolist(), 6),
        },
        "layers": layers_export,
    }


def export_decoder_only(
    dataset: str,
    reference_baseline: np.ndarray,
    out_dir: Path,
    allow_download: bool = True,
    verify: bool = True,
) -> dict[str, Any]:
    """Export only the compact ExpressionDecoder JSON weights for an official CellGemma context."""
    cfg = load_hf_json(f"decoders/{dataset}/config.json", allow_download=allow_download)
    weights_path = resolve_hf_file(f"decoders/{dataset}/model.safetensors", allow_download=allow_download)

    state_dict = safetensors.torch.load_file(weights_path, device="cpu")
    torch_decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    torch_decoder.load_state_dict(state_dict)
    torch_decoder.eval()

    decoder_payload = build_decoder_payload(dataset, cfg, state_dict)
    decoder_path = out_dir / f"{dataset}_decoder.json"
    decoder_bytes = write_compact_json(decoder_path, decoder_payload)

    parity = None
    if verify:
        parity = verify_decoder_parity(
            dataset, torch_decoder, decoder_payload, reference_baseline, tolerance=1e-4
        )

    return {
        "dataset": dataset,
        "n_genes": None,
        "files": {
            decoder_path.name: decoder_bytes,
        },
        "parity": parity,
    }


def export_dataset(
    dataset: str,
    controls_all: dict[str, Any],
    out_dir: Path,
    allow_download: bool = True,
    verify: bool = True,
) -> dict[str, Any]:
    cfg = load_hf_json(f"decoders/{dataset}/config.json", allow_download=allow_download)
    weights_path = resolve_hf_file(f"decoders/{dataset}/model.safetensors", allow_download=allow_download)
    mean_deltas_raw = load_hf_json(f"decoders/{dataset}/mean_delta_global.json", allow_download=allow_download)

    state_dict = safetensors.torch.load_file(weights_path, device="cpu")
    torch_decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    torch_decoder.load_state_dict(state_dict)
    torch_decoder.eval()

    # 1. Ordered uppercase gene vocabulary
    controls = controls_all[dataset]
    genes = [g.upper() for g in controls["genes"]]
    genes_path = out_dir / f"{dataset}_genes.json"
    genes_bytes = write_compact_json(genes_path, genes)

    # 2. Compact browser-ready decoder JSON (rounded to 5 decimals)
    decoder_payload = build_decoder_payload(dataset, cfg, state_dict)
    decoder_path = out_dir / f"{dataset}_decoder.json"
    decoder_bytes = write_compact_json(decoder_path, decoder_payload)

    # 3. Control cell 0 expression + baseline vector (rounded to 4 decimals)
    cell0 = controls["cells"][0]
    ctrl_expr = np.asarray(cell0["expression"], dtype=np.float32)
    mean_deltas = {k.upper(): float(v) for k, v in mean_deltas_raw.items()}
    mean_vec = np.asarray([mean_deltas[g] for g in genes], dtype=np.float32)
    baseline = np.maximum(0.0, ctrl_expr + mean_vec)

    baseline_payload = {
        "dataset": dataset,
        "cell_index": 0,
        "cell_id": cell0.get("cell_id", f"{dataset}_0"),
        "n_genes": len(genes),
        "ctrl_expr": round_nested(ctrl_expr.tolist(), 4),
        "baseline": round_nested(baseline.tolist(), 4),
    }
    baseline_path = out_dir / f"{dataset}_baseline_0.json"
    baseline_bytes = write_compact_json(baseline_path, baseline_payload)

    parity = None
    if verify:
        parity = verify_decoder_parity(dataset, torch_decoder, decoder_payload, baseline, tolerance=1e-4)

    return {
        "dataset": dataset,
        "n_genes": len(genes),
        "files": {
            genes_path.name: genes_bytes,
            decoder_path.name: decoder_bytes,
            baseline_path.name: baseline_bytes,
        },
        "parity": parity,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Export compact CellGemma browser static assets (CPU-only).")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output directory for JSON assets.")
    parser.add_argument("--offline", action="store_true", help="Fail if any file is missing from local HF cache.")
    parser.add_argument("--no-verify", action="store_true", help="Skip PyTorch numerical parity check.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    controls_all = load_hf_json("controls_sample.json", allow_download=not args.offline)

    summaries = []
    total_bytes = 0
    for dataset in DATASETS:
        res = export_dataset(
            dataset=dataset,
            controls_all=controls_all,
            out_dir=args.out_dir,
            allow_download=not args.offline,
            verify=not args.no_verify,
        )
        summaries.append(res)
        total_bytes += sum(res["files"].values())

    # Export additional official CellGemma ExpressionDecoder JSON weights (rpe1, hepg2, jurkat)
    ref_baseline = np.asarray(controls_all["k562"]["cells"][0]["expression"], dtype=np.float32)
    for dataset in DECODER_ONLY_DATASETS:
        res = export_decoder_only(
            dataset=dataset,
            reference_baseline=ref_baseline,
            out_dir=args.out_dir,
            allow_download=not args.offline,
            verify=not args.no_verify,
        )
        summaries.append(res)
        total_bytes += sum(res["files"].values())

    elapsed = time.perf_counter() - t0
    print(f"Exported CellGemma static assets to {args.out_dir} in {elapsed:.2f}s (total {total_bytes:,} bytes):")
    for res in summaries:
        ds = res["dataset"]
        gene_info = f"n_genes={res['n_genes']}" if res["n_genes"] is not None else "decoder-only"
        print(f"  [{ds}] {gene_info}")
        for fname, nbytes in res["files"].items():
            print(f"    - {fname}: {nbytes:,} bytes ({nbytes / 1024:.1f} KB)")
        if res["parity"] is not None:
            p = res["parity"]
            print(
                f"    - Parity vs PyTorch ({p['n_genes_tested']} genes): "
                f"max_abs_err={p['max_abs_err']:.2e}, mean_abs_err={p['mean_abs_err']:.2e}, "
                f"eval={p['exported_eval_ms']} ms [PASS < 1e-4]"
            )


if __name__ == "__main__":
    main()
