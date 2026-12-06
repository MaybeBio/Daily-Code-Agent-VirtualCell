#!/usr/bin/env python3
"""Step 3D (Apple Silicon 16 GB Mac): Option 3 Bit-Exact BF16 Batched CellGemma Runner.

Runs full unquantized `google/cellgemma-e4b` (`bfloat16`) locally on a 16 GB Apple Silicon Mac:
- NVMe `mmap` Per-Layer Embedding (saves 6.07 GB GPU RAM)
- NVMe `mmap` input embedding + ~20K gene-pruned `lm_head` (saves 1.34 GB GPU RAM & bandwidth)
- Left-padded chunked prefill + batched Metal decode (`--batch-size 8`)
- Resume-safe JSONL checkpointing + automatic HF snapshot download (uses HF_TOKEN if logged in)
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

from huggingface_hub import snapshot_download
from tokenizers import Tokenizer

from cisprotect.engine.mlx_bf16_engine import BatchedCellGemmaEngine, PrunedCellGemmaModel
from cisprotect.prompts.cellgemma_prompt import parse_residual_genes, wrap_gemma4_turn


def load_completed_ids(path: Path) -> set[str]:
    if not path.exists():
        return set()
    done: set[str] = set()
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                try:
                    done.add(str(json.loads(line)["prompt_id"]))
                except Exception:
                    pass
    return done


def ensure_model_downloaded(model_id: str, local_dir: Path | None = None) -> Path:
    """Download official BF16 shards (config, tokenizer, 3 safetensors shards, index) resumably."""
    if local_dir and (local_dir / "config.json").exists() and (local_dir / "model-00002-of-00003.safetensors").exists():
        return local_dir
    allow = [
        "config.json",
        "generation_config.json",
        "model.safetensors.index.json",
        "model-*.safetensors",
        "tokenizer.json",
        "tokenizer_config.json",
    ]
    kwargs: dict = {"repo_id": model_id, "allow_patterns": allow}
    if local_dir is not None:
        kwargs["local_dir"] = str(local_dir)
    if os.environ.get("HF_TOKEN"):
        kwargs["token"] = os.environ["HF_TOKEN"]
    path = snapshot_download(**kwargs)
    return Path(path)


def main() -> None:
    parser = argparse.ArgumentParser(description="Option 3: Bit-Exact BF16 Batched CellGemma on 16 GB Apple Silicon.")
    parser.add_argument("--input-jsonl", type=str, required=True, help="Input prompt manifest JSONL")
    parser.add_argument("--output-jsonl", type=str, required=True, help="Output predictions JSONL (resume-safe)")
    parser.add_argument("--model-id", type=str, default="google/cellgemma-e4b")
    parser.add_argument("--model-dir", type=str, default=None, help="Optional local directory with downloaded shards")
    parser.add_argument("--batch-size", type=int, default=1, help="Concurrent prompts per Metal batch (default: 1 for 16 GB Macs; try 4 with apps closed)")
    parser.add_argument("--prefill-step-size", type=int, default=512, help="Prefill chunk size (default: 512)")
    parser.add_argument("--max-tokens", type=int, default=768, help="Max Stage 1 residual DEG tokens per prompt")
    parser.add_argument("--temperature", type=float, default=0.7)
    parser.add_argument("--full-vocab", action="store_true", help="Disable 20K gene lm_head pruning (debug/ablation)")
    parser.add_argument("--limit", type=int, default=None, help="Optional max pending prompts to run")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    in_path = Path(args.input_jsonl)
    out_path = Path(args.output_jsonl)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    done_ids = load_completed_ids(out_path)
    with in_path.open("r", encoding="utf-8") as fh:
        records = [json.loads(line) for line in fh if line.strip()]
    pending = [r for r in records if str(r["prompt_id"]) not in done_ids]
    if args.limit is not None:
        pending = pending[: args.limit]
    print(f"[Option 3 BF16] {in_path.name}: total={len(records)} | done={len(done_ids)} | pending={len(pending)}")
    if not pending:
        return

    model_path = ensure_model_downloaded(args.model_id, Path(args.model_dir) if args.model_dir else None)
    print(f"[Option 3 BF16] Using model shards at: {model_path}")

    tok = Tokenizer.from_file(str(model_path / "tokenizer.json"))
    eos_id = tok.token_to_id("<eos>") or 1
    eot_id = tok.token_to_id("<turn|>") or 106
    pad_id = tok.token_to_id("<pad>") or 0
    eos_ids = tuple(sorted({int(eos_id), int(eot_id)}))

    print(
        f"[Option 3 BF16] Loading exact BF16 backbone + NVMe mmap PLE "
        f"(prune_vocab={not args.full_vocab})..."
    )
    model = PrunedCellGemmaModel.from_pretrained(
        model_dir=model_path,
        prune_vocab=not args.full_vocab,
        eos_token_ids=eos_ids,
        mmap_ple=True,
        mmap_input_embed=True,
    )
    print(
        f"[Option 3 BF16] Loaded! Active lm_head rows: {len(model.allowed_ids_np):,} / {model.args.vocab_size:,}"
    )

    engine = BatchedCellGemmaEngine(
        model=model,
        eos_token_ids=eos_ids,
        pad_token_id=pad_id,
        prefill_step_size=args.prefill_step_size,
    )

    with out_path.open("a", encoding="utf-8") as out_fh:
        for start in range(0, len(pending), args.batch_size):
            batch = pending[start : start + args.batch_size]
            token_batches = [
                tok.encode(wrap_gemma4_turn(r["prompt"]), add_special_tokens=False).ids
                for r in batch
            ]
            gen_id_lists, stats = engine.generate_batch(
                prompt_token_batches=token_batches,
                max_new_tokens=args.max_tokens,
                temperature=args.temperature,
                seed=args.seed + start,
            )

            per_prompt_sec = round(stats["total_sec"] / max(len(batch), 1), 2)
            for rec, gen_ids in zip(batch, gen_id_lists):
                text = tok.decode(gen_ids, skip_special_tokens=True).strip()
                up, down = parse_residual_genes(text)
                row = {k: v for k, v in rec.items() if k != "prompt"}
                row.update(
                    {
                        "model_id": args.model_id,
                        "engine": "option3_mlx_mmap_ple_pruned_bf16",
                        "quant_mode": "bfloat16_exact",
                        "generated_text": text,
                        "up_genes": up,
                        "down_genes": down,
                        "n_up": len(up),
                        "n_down": len(down),
                        "gen_tokens": len(gen_ids),
                        "inference_sec": per_prompt_sec,
                    }
                )
                out_fh.write(json.dumps(row) + "\n")
            out_fh.flush()

            print(
                f"  [{start + len(batch)}/{len(pending)}] batch={len(batch)} | "
                f"prefill={stats['prefill_tok_per_sec']} tok/s | "
                f"decode={stats['decode_eff_tok_per_sec']} eff. tok/s | "
                f"overall={stats['overall_eff_tok_per_sec']} eff. tok/s | "
                f"peak_metal={stats['peak_metal_gb']} GB",
                flush=True,
            )

    print(f"[Option 3 BF16] Completed -> {out_path}")


if __name__ == "__main__":
    main()
