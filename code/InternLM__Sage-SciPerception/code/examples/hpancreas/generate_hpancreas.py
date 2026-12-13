"""Generate hPancreas answers from extracted scGPT features via vLLM `--enable-prompt-embeds`."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
import torch

from evalkit import generation
from evalkit.datasets.hpancreas import CLASSES, HPancreas, load_hpancreas
from evalkit.glm_prompt_embeds import GlmProjectorSession, file_sha256
from trainkit.dataset import FeatureCache

SEEN_CLASSES = tuple(label for label in CLASSES if label != "MHC class II")
DEFAULT_PROJECTOR_CODE = Path(__file__).resolve().parents[2] / "modeling_projector.py"
QUESTION = (
    "Classify this human pancreas cell using the supplied single-cell expression profile and scientific readout. "
    "Choose exactly one of these cell type labels: acinar, alpha, beta, delta, ductal, endothelial, epsilon, mast, "
    "MHC class II, PP, PSC. Give brief reasoning and put the cell type in <answer>label</answer>."
)


def _load_eval_ids(features_dir: Path) -> list[str]:
    ids_path = features_dir / "ids.npy"
    if ids_path.exists():
        raw_ids = [str(cell_id) for cell_id in np.load(ids_path)]
    else:
        index_path = features_dir / "index.jsonl"
        if not index_path.exists():
            raise FileNotFoundError(f"Expected ids.npy or index.jsonl in {features_dir}")
        raw_ids = [
            str(json.loads(line)["source_object"])
            for line in index_path.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
    return [cell_id if cell_id.startswith("hpancreas:") else f"hpancreas:{cell_id}" for cell_id in raw_ids]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--features", type=Path, required=True, help="extracted scGPT feature directory")
    parser.add_argument("--projector", type=Path, required=True, help="projector directory with config.json")
    parser.add_argument("--projector-code", type=Path, default=DEFAULT_PROJECTOR_CODE)
    parser.add_argument("--base-model", type=Path, required=True, help="matching GLM tokenizer/embeddings directory")
    parser.add_argument("--embedding-rows", type=Path, help="optional cached embed_tokens safetensors")
    parser.add_argument("--query", type=Path, help="optional demo_test.h5ad to verify frozen query split and order")
    parser.add_argument("--api-base", help="OpenAI-compatible vLLM base URL (required unless --dry-run)")
    parser.add_argument("--model", default="sage-sciperception", help="served model name")
    parser.add_argument("--out", type=Path, help="output responses JSONL (required unless --dry-run)")
    parser.add_argument("--limit", type=int, help="process only the first N cells")
    parser.add_argument("--max-tokens", type=int, default=256)
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--timeout", type=float, default=180.0)
    parser.add_argument("--dry-run", action="store_true", help="project one cell on CPU and print summary JSON")
    return parser


def run(args: argparse.Namespace) -> dict[str, Any]:
    """Validate hPancreas features/projector alignment and run dry-run or full generation."""
    torch.set_num_threads(1)
    side_path = args.features / "side.npy"
    features = FeatureCache(args.features, side_features=side_path, side_per_object=True)
    eval_ids = _load_eval_ids(args.features)
    if args.query is not None:
        refs = load_hpancreas(args.query)
        if eval_ids != [ref.eval_id for ref in refs]:
            raise ValueError("Feature IDs differ from official EvalKit hPancreas query order")

    adapter = GlmProjectorSession(
        args.base_model,
        args.projector,
        args.projector_code,
        embedding_rows=args.embedding_rows,
    )
    scientific_inputs = adapter.config.get("scientific_inputs") or []
    expected_encoder = scientific_inputs[0].get("encoder", {}).get("checkpoint_sha256") if scientific_inputs else None
    feature_encoder = features.spec.get("encoder_sha256")
    if expected_encoder and feature_encoder and feature_encoder != expected_encoder:
        raise ValueError(f"Feature encoder SHA-256 {feature_encoder} != projector expected {expected_encoder}")
    side_classes = features.spec.get("side_classes")
    if side_classes is not None and side_classes != list(SEEN_CLASSES):
        raise ValueError("Feature side_classes order differs from B0 seen-class order")

    _ = features.states(0), features.side(0)
    if args.dry_run:
        states = torch.from_numpy(features.states(0).copy())
        side = torch.from_numpy(features.side(0))
        ids, spans, lengths, prompt_text = adapter.prompt_spec(QUESTION, int(states.shape[0]))
        _ = adapter.body(
            states,
            question=QUESTION,
            side=side,
            model=args.model,
            max_tokens=args.max_tokens,
            temperature=0.0,
        )
        return {
            "task": HPancreas.name,
            "protocol": HPancreas.protocol,
            "rows": len(eval_ids),
            "first_eval_id": eval_ids[0],
            "prompt_tokens": len(ids),
            "payload_lengths": lengths,
            "payload_spans": spans,
            "states_shape": list(states.shape),
            "side_shape": list(side.shape),
            "prompt_text": prompt_text,
        }

    if not args.api_base or args.out is None:
        raise ValueError("--api-base and --out are required unless --dry-run is set")

    digests = {
        name: file_sha256(args.features / name)
        for name in ("nodes.npy", "offsets.npy", "side.npy", "features.json")
    }
    digest = hashlib.sha256(json.dumps(digests, sort_keys=True).encode()).hexdigest()
    decoding = {"temperature": 0.0, "max_tokens": args.max_tokens}
    identity = {
        "task": HPancreas.name,
        "protocol": HPancreas.protocol,
        "question": QUESTION,
        "inputs": generation.input_binding(eval_ids, features.rows, digest),
        "model": adapter.identity(),
        "service": generation.service_identity(args.api_base, args.model),
        "decoding": decoding,
    }
    indices = {eval_id: row for row, eval_id in enumerate(eval_ids)}

    def generate(eval_id: str) -> dict[str, Any]:
        idx = indices[eval_id]
        states = torch.from_numpy(features.states(idx).copy())
        side = torch.from_numpy(features.side(idx))
        body = adapter.body(states, question=QUESTION, side=side, model=args.model, **decoding)
        return generation.completion(args.api_base, body, timeout=args.timeout)

    selected = eval_ids[: args.limit] if args.limit else eval_ids
    return generation.run(selected, generate, args.out, identity, workers=args.workers)


def main() -> None:
    args = build_parser().parse_args()
    print(json.dumps(run(args), indent=2 if args.dry_run else None, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
