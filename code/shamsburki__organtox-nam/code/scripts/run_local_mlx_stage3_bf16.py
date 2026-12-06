#!/usr/bin/env python3
"""Resume-safe local Apple Silicon exact bfloat16 (Option 3 MLX) Stage 3 runner.

Runs Kidney (233) + Bone Marrow (260) + Brain (288) = 781 FDA drug prompts in parallel with Colab L4,
using identical hyperparameters (exact bfloat16, greedy temperature=0.0, max_new_tokens=256).
"""

from __future__ import annotations

import argparse
import gc
import json
import time
from pathlib import Path

import mlx.core as mx
from transformers import AutoTokenizer

from cisprotect.engine.mlx_bf16_engine import BatchedCellGemmaEngine, PrunedCellGemmaModel
from cisprotect.prompts.cellgemma_prompt import parse_residual_genes, wrap_gemma4_turn

ROOT = Path(__file__).resolve().parents[2]
OX_ROOT = Path(__file__).resolve().parents[1]


def load_done_ids(path: Path) -> set[str]:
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


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input-jsonl",
        default=str(OX_ROOT / "data" / "prompts" / "stage3_all5organs_plus_ablation_1950_prompts.jsonl"),
    )
    parser.add_argument(
        "--output-jsonl",
        default=str(OX_ROOT / "data" / "predictions" / "stage3_local_781_preds.jsonl"),
    )
    parser.add_argument("--organs", default="kidney,marrow,brain")
    parser.add_argument("--batch-size", type=int, default=2)
    parser.add_argument("--max-new-tokens", type=int, default=256)
    parser.add_argument("--temperature", type=float, default=0.0)
    args = parser.parse_args()

    target_organs = {o.strip() for o in args.organs.split(",") if o.strip()}
    in_path = Path(args.input_jsonl)
    out_path = Path(args.output_jsonl)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    all_recs = [json.loads(l) for l in in_path.open("r", encoding="utf-8") if l.strip()]
    recs = [r for r in all_recs if r["organ"] in target_organs and not r.get("is_name_blinded")]
    done_ids = load_done_ids(out_path)
    pending = [r for r in recs if str(r["prompt_id"]) not in done_ids]

    print(
        f"LOCAL_MLX_START: organs={sorted(target_organs)} | total={len(recs)} | done={len(done_ids)} | "
        f"pending={len(pending)} | bs={args.batch_size} | max_new_tokens={args.max_new_tokens}",
        flush=True,
    )
    if not pending:
        print("LOCAL_MLX_COMPLETE", flush=True)
        return

    model_dir = ROOT / "models" / "cellgemma-e4b"
    tokenizer = AutoTokenizer.from_pretrained(str(model_dir))
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = tuple(tid for tid in (tokenizer.eos_token_id, eot_id) if tid is not None)
    pad_id = tokenizer.pad_token_id if tokenizer.pad_token_id is not None else 0

    t_load = time.perf_counter()
    model = PrunedCellGemmaModel.from_pretrained(
        model_dir=model_dir,
        prune_vocab=True,
        eos_token_ids=eos_ids,
        mmap_ple=True,
        mmap_input_embed=True,
    )
    engine = BatchedCellGemmaEngine(
        model=model,
        eos_token_ids=eos_ids,
        pad_token_id=pad_id,
        prefill_step_size=512,
    )
    print(f"Loaded Option 3 BF16 MLX engine in {time.perf_counter() - t_load:.1f}s", flush=True)

    t_all = time.perf_counter()
    done_n = 0
    with out_path.open("a", encoding="utf-8") as fh:
        for start in range(0, len(pending), args.batch_size):
            batch = pending[start : start + args.batch_size]
            tok_batches = [
                tokenizer.encode(wrap_gemma4_turn(r["prompt"]), add_special_tokens=False)
                for r in batch
            ]
            gen_lists, stats = engine.generate_batch(
                prompt_token_batches=tok_batches,
                max_new_tokens=args.max_new_tokens,
                temperature=args.temperature,
                seed=42,
            )
            per_item = round(stats["total_sec"] / len(batch), 2)
            s0 = 0
            for i, (rec, gids) in enumerate(zip(batch, gen_lists)):
                text = tokenizer.decode(gids, skip_special_tokens=True).strip()
                up, down = parse_residual_genes(text)
                if i == 0:
                    s0 = len(up) + len(down)
                row = {k: v for k, v in rec.items() if k != "prompt"}
                row.update({
                    "model_id": "google/cellgemma-e4b",
                    "quant_mode": "bfloat16_mlx_option3",
                    "max_new_tokens": args.max_new_tokens,
                    "gpu_name": "Apple M1 Pro (MLX BF16)",
                    "generated_text": text,
                    "up_genes": up,
                    "down_genes": down,
                    "n_up": len(up),
                    "n_down": len(down),
                    "inference_sec": per_item,
                })
                fh.write(json.dumps(row) + "\n")
            fh.flush()
            done_n += len(batch)
            eta_min = ((len(pending) - done_n) * ((time.perf_counter() - t_all) / done_n)) / 60.0
            if done_n % (args.batch_size * 5) == 0 or done_n == len(pending) or done_n <= args.batch_size * 2:
                print(
                    f"  [{done_n}/{len(pending)}] ({batch[-1]['organ']}) {stats['total_sec']:.1f}s "
                    f"({per_item:.1f}s/p, dec={stats['decode_eff_tok_per_sec']:.1f}tok/s, "
                    f"peak={stats['peak_metal_gb']:.2f}GB, sample={s0}g, ETA={eta_min:.1f}m)",
                    flush=True,
                )
            if done_n % 20 == 0:
                mx.clear_cache()
                gc.collect()

    print(f"LOCAL_MLX_COMPLETE: {done_n} prompts in {(time.perf_counter() - t_all)/60.0:.1f}m -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
