#!/usr/bin/env python3
"""Step 3B (Apple Silicon Mac — M1/M2/M3/M4): Local resume-safe CellGemma Stage 1 inference via MLX.

Uses `joeynyc/CellGemma-E4B-MLX-6bit-Mixed` (~8.4 GB weights, ~8.6 GiB peak RAM,
0.942 signed-rank Spearman & 99.97% sign agreement vs upstream BF16 google/cellgemma-e4b).
"""

from __future__ import annotations

import argparse
import gc
import json
import time
from pathlib import Path

import mlx.core as mx
from mlx_lm import load
from mlx_lm.generate import stream_generate
from mlx_lm.sample_utils import make_sampler

from cisprotect.prompts.cellgemma_prompt import parse_residual_genes, wrap_gemma4_turn


def load_completed_ids(output_jsonl: Path) -> set[str]:
    if not output_jsonl.exists():
        return set()
    done: set[str] = set()
    with output_jsonl.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
                if "prompt_id" in rec:
                    done.add(str(rec["prompt_id"]))
            except json.JSONDecodeError:
                continue
    return done


def main() -> None:
    parser = argparse.ArgumentParser(description="Run local Apple Silicon MLX inference for CellGemma E4B.")
    parser.add_argument("--input-jsonl", type=str, required=True, help="Input prompt manifest JSONL")
    parser.add_argument("--output-jsonl", type=str, required=True, help="Output predictions JSONL (resume-safe)")
    parser.add_argument(
        "--model-id",
        type=str,
        default="joeynyc/CellGemma-E4B-MLX-6bit-Mixed",
        help="MLX-converted CellGemma Hugging Face repo or local directory",
    )
    parser.add_argument("--temperature", type=float, default=0.7)
    parser.add_argument("--max-tokens", type=int, default=1024, help="Max Stage 1 residual DEG tokens per prompt")
    parser.add_argument("--limit", type=int, default=None, help="Optional cap on pending prompts to run")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    in_path = Path(args.input_jsonl)
    out_path = Path(args.output_jsonl)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    done_ids = load_completed_ids(out_path)
    with in_path.open("r", encoding="utf-8") as fh:
        all_records = [json.loads(line) for line in fh if line.strip()]

    pending = [r for r in all_records if str(r["prompt_id"]) not in done_ids]
    if args.limit is not None:
        pending = pending[: args.limit]

    print(
        f"[MLX] Manifest {in_path.name}: {len(all_records)} total | "
        f"{len(done_ids)} completed | {len(pending)} pending"
    )
    if not pending:
        return

    print(f"[MLX] Loading {args.model_id} onto Apple Silicon Metal GPU...")
    t_load = time.perf_counter()
    model, tokenizer = load(
        args.model_id,
        tokenizer_config={"trust_remote_code": False},
        trust_remote_code=False,
    )
    tokenizer.add_eos_token("<turn|>")
    print(f"[MLX] Model loaded in {time.perf_counter() - t_load:.1f}s")

    sampler = make_sampler(temp=args.temperature)

    with out_path.open("a", encoding="utf-8") as out_fh:
        for idx, rec in enumerate(pending, start=1):
            mx.random.seed(args.seed + idx)
            t0 = time.perf_counter()
            wrapped = wrap_gemma4_turn(rec["prompt"])
            prompt_ids = tokenizer.encode(wrapped, add_special_tokens=False)

            pieces: list[str] = []
            gen_tokens = 0
            finish_reason = "length"
            for resp in stream_generate(
                model,
                tokenizer,
                prompt_ids,
                max_tokens=args.max_tokens,
                sampler=sampler,
            ):
                pieces.append(resp.text)
                gen_tokens += 1
                if resp.finish_reason is not None:
                    finish_reason = str(resp.finish_reason)

            text = "".join(pieces).strip()
            up_genes, down_genes = parse_residual_genes(text)
            elapsed = round(time.perf_counter() - t0, 2)
            tps = round(gen_tokens / max(elapsed, 1e-3), 1)

            result = {k: v for k, v in rec.items() if k != "prompt"}
            result.update(
                {
                    "model_id": args.model_id,
                    "generated_text": text,
                    "up_genes": up_genes,
                    "down_genes": down_genes,
                    "n_up": len(up_genes),
                    "n_down": len(down_genes),
                    "gen_tokens": gen_tokens,
                    "finish_reason": finish_reason,
                    "inference_sec": elapsed,
                    "tokens_per_sec": tps,
                }
            )
            out_fh.write(json.dumps(result) + "\n")
            out_fh.flush()

            # Keep unified memory clean between prompts on 16 GB Macs
            mx.clear_cache()
            if idx % 10 == 0:
                gc.collect()

            print(
                f"  [{idx}/{len(pending)}] {rec['prompt_id']} | "
                f"+{len(up_genes)} / -{len(down_genes)} genes | "
                f"{gen_tokens} tok in {elapsed}s ({tps} tok/s) | {finish_reason}",
                flush=True,
            )

    print(f"[MLX] Finished batch -> {out_path}")


if __name__ == "__main__":
    main()
