"""Send any Sage-SciPerception projector's scientific inputs to a matching vLLM server.

Supports all ten published task configurations via `evalkit.glm_prompt_embeds.GlmProjectorSession`:
single or multi-object payloads, `atom_numbering` / `payload_labels`, `discrete` channels
(e.g. `spectra/qm9s`), and `side` / `counts` channels (e.g. `rna/ncrna`, `protein-seq/mpbind`,
`sc-rna/hpancreas`).

Inputs can be passed either as prepared tensor files (`--features`, optional `--discrete` and
`--side`) or directly from a `sage-training-data-v1` directory (`--sample-dir`, such as a slice
downloaded from `internlm/Sage-SciPerception-Training`).
"""

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np
from safetensors.torch import load_file
import torch

from evalkit import generation
from evalkit.glm_prompt_embeds import GlmProjectorSession
from trainkit.dataset import feature_cache, read_rows, split_files

DEFAULT_PROJECTOR_CODE = Path(__file__).resolve().parents[1] / "modeling_projector.py"


def load_tensor(path: Path, key: str | None = None) -> torch.Tensor:
    """Load a tensor from `.pt`/`.pth`, `.npy`, `.npz`, or `.safetensors`."""
    suffix = path.suffix.lower()
    if suffix in {".pt", ".pth"}:
        loaded = torch.load(path, map_location="cpu", weights_only=True)
        if isinstance(loaded, dict):
            return _pick_from_mapping(loaded, path, key)
        return torch.as_tensor(loaded)
    if suffix == ".npy":
        return torch.from_numpy(np.load(path))
    if suffix == ".npz":
        with np.load(path) as archive:
            return torch.from_numpy(_pick_from_mapping(dict(archive), path, key))
    if suffix == ".safetensors":
        return _pick_from_mapping(load_file(str(path)), path, key)
    raise ValueError(f"unsupported tensor format {path.suffix!r} for {path}")


def _pick_from_mapping(mapping: dict[str, Any], path: Path, key: str | None) -> Any:
    if key is not None:
        if key not in mapping:
            raise KeyError(f"key {key!r} not found in {path}; available: {sorted(mapping)}")
        return mapping[key]
    if "features" in mapping:
        return mapping["features"]
    if len(mapping) == 1:
        return next(iter(mapping.values()))
    raise ValueError(f"{path} holds multiple arrays {sorted(mapping)}; pass --feature-key")


def parse_payload_tokens(raw: str | None) -> int | list[int] | None:
    """Parse `--payload-tokens` such as `'110'` or `'3,5'`."""
    if raw is None:
        return None
    parts = [int(item.strip()) for item in raw.split(",") if item.strip()]
    if not parts:
        raise ValueError("--payload-tokens must contain at least one positive integer")
    return parts[0] if len(parts) == 1 else parts


def parse_payload_labels(raw: str | None) -> list[list[Any]] | None:
    """Parse JSON per-object labels such as `'[[1, 2, 3]]'`."""
    if raw is None:
        return None
    parsed = json.loads(raw)
    if not isinstance(parsed, list) or not all(isinstance(group, list) for group in parsed):
        raise ValueError("--payload-labels must be a JSON list of per-object label lists")
    return parsed


def load_sample_inputs(sample_dir: Path, split: str, row_index: int) -> dict[str, Any]:
    """Load one row and its sliced arrays from a `sage-training-data-v1` directory."""
    manifest = sample_dir / "dataset.json"
    rows: list[dict[str, Any]] = []
    for path in split_files(manifest, split):
        rows.extend(read_rows(path))
    if row_index < 0 or row_index >= len(rows):
        raise IndexError(f"row {row_index} out of range for split {split!r} ({len(rows)} rows)")
    row = rows[row_index]
    cache = feature_cache(manifest)
    indices = [int(index) for index in row["array_index"]]
    features = torch.from_numpy(np.concatenate([cache.states(index) for index in indices], axis=0))
    discrete = (
        torch.from_numpy(np.concatenate([cache.discrete(index) for index in indices], axis=0)).long()
        if cache.has_discrete
        else None
    )
    side = (
        torch.from_numpy(np.concatenate([cache.side(index) for index in indices], axis=0))
        if cache.has_side
        else None
    )
    return {
        "features": features,
        "discrete": discrete,
        "side": side,
        "counts": None,
        "payload_tokens": cache.lengths(row),
        "payload_labels": row.get("payload_labels"),
        "question": str(row["question"]),
    }


def load_direct_inputs(args: argparse.Namespace) -> dict[str, Any]:
    """Load prepared tensor inputs passed explicitly via CLI flags."""
    if not args.question:
        raise ValueError("--question is required when using --features")
    features = load_tensor(args.features, key=args.feature_key)
    if features.ndim != 2:
        raise ValueError(f"expected 2D features [rows, feature_dim], got {tuple(features.shape)}")
    discrete = load_tensor(args.discrete).long() if args.discrete is not None else None
    side = load_tensor(args.side).float() if args.side is not None else None
    counts = load_tensor(args.counts).long() if args.counts is not None else None
    return {
        "features": features,
        "discrete": discrete,
        "side": side,
        "counts": counts,
        "payload_tokens": parse_payload_tokens(args.payload_tokens),
        "payload_labels": parse_payload_labels(args.payload_labels),
        "question": args.question,
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--component", type=Path, required=True, help="projector directory with config.json")
    parser.add_argument("--projector-code", type=Path, default=DEFAULT_PROJECTOR_CODE)
    parser.add_argument("--base-model", type=Path, required=True, help="matching GLM tokenizer/embeddings dir")
    parser.add_argument("--embedding-rows", type=Path, help="optional cached embed_tokens safetensors")

    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--features", type=Path, help="prepared 2D feature tensor (.pt/.npy/.npz/.safetensors)")
    source.add_argument("--sample-dir", type=Path, help="sage-training-data-v1 sample directory")

    parser.add_argument("--feature-key", help="array key when loading dict/npz/safetensors --features")
    parser.add_argument("--discrete", type=Path, help="optional discrete column tensor [rows, cols]")
    parser.add_argument("--side", type=Path, help="optional side feature tensor [rows, side_dim]")
    parser.add_argument("--counts", type=Path, help="optional object row counts tensor")
    parser.add_argument("--payload-tokens", help="per-object token counts, e.g. '110' or '3,5'")
    parser.add_argument("--payload-labels", help="JSON per-object payload labels for numbered prompts")
    parser.add_argument("--split", default="train", help="split name when reading --sample-dir")
    parser.add_argument("--row", type=int, default=0, help="0-based row index inside --sample-dir")
    parser.add_argument("--question", help="override or supply the task question")

    parser.add_argument("--api-base", default="http://127.0.0.1:8000/v1")
    parser.add_argument("--model", default="sage-sciperception")
    parser.add_argument("--max-tokens", type=int, default=4096)
    parser.add_argument("--temperature", type=float, default=0.0)
    parser.add_argument("--timeout", type=float, default=600.0)
    parser.add_argument("--dry-run", action="store_true", help="project on CPU and print prompt summary only")
    return parser


def run(args: argparse.Namespace) -> dict[str, Any]:
    """Assemble prompt embeddings on CPU and optionally run vLLM completions."""
    inputs = (
        load_sample_inputs(args.sample_dir, args.split, args.row)
        if args.sample_dir is not None
        else load_direct_inputs(args)
    )
    if args.question:
        inputs["question"] = args.question

    session = GlmProjectorSession(
        args.base_model,
        args.component,
        args.projector_code,
        embedding_rows=args.embedding_rows,
    )
    features = inputs["features"]
    payload_tokens = int(features.shape[0]) if inputs["payload_tokens"] is None else inputs["payload_tokens"]
    ids, spans, lengths, prompt_text = session.prompt_spec(
        inputs["question"],
        payload_tokens,
        payload_labels=inputs["payload_labels"],
    )
    body = session.body(
        features,
        question=inputs["question"],
        payload_tokens=payload_tokens,
        payload_labels=inputs["payload_labels"],
        discrete=inputs["discrete"],
        side=inputs["side"],
        counts=inputs["counts"],
        model=args.model,
        max_tokens=args.max_tokens,
        temperature=args.temperature,
    )
    if args.dry_run:
        return {
            "task": session.config.get("task"),
            "prompt_tokens": len(ids),
            "payload_lengths": lengths,
            "payload_spans": spans,
            "has_discrete": inputs["discrete"] is not None,
            "has_side": inputs["side"] is not None,
            "prompt_text": prompt_text,
        }
    response = generation.completion(args.api_base, body, args.timeout)
    if response["status"] == "api_error":
        raise RuntimeError(response.get("error") or f"vLLM request failed (HTTP {response.get('http_status')})")
    return response


def main() -> None:
    args = build_parser().parse_args()
    result = run(args)
    if args.dry_run:
        print(json.dumps(result, indent=2, ensure_ascii=False))
    else:
        print(result["content"])


if __name__ == "__main__":
    main()
