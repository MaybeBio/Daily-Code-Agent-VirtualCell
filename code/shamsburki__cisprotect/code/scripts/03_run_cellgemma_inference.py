#!/usr/bin/env python3
"""Step 3 (Google Colab L4/A100 or CUDA GPU): Resume-safe Stage 1 inference with google/cellgemma-e4b."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import torch
from tqdm import tqdm
from transformers import AutoModelForCausalLM, AutoTokenizer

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
    parser = argparse.ArgumentParser(description="Run resume-safe google/cellgemma-e4b Stage 1 GPU inference.")
    parser.add_argument("--input-jsonl", type=str, required=True, help="Input prompt manifest JSONL")
    parser.add_argument("--output-jsonl", type=str, required=True, help="Output predictions JSONL (append/resume)")
    parser.add_argument("--model-id", type=str, default="google/cellgemma-e4b")
    parser.add_argument("--temperature", type=float, default=0.7)
    parser.add_argument("--max-new-tokens", type=int, default=4096)
    parser.add_argument("--limit", type=int, default=None, help="Optional cap on prompts to process in this run")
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
    print(f"Loaded {len(all_records)} prompts; {len(done_ids)} already completed; running {len(pending)} pending.")
    if not pending:
        return

    print(f"Loading {args.model_id} in bfloat16...")
    tokenizer = AutoTokenizer.from_pretrained(args.model_id)
    model = AutoModelForCausalLM.from_pretrained(
        args.model_id,
        device_map="auto",
        torch_dtype=torch.bfloat16,
    ).eval()
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [tok_id for tok_id in (tokenizer.eos_token_id, eot_id) if tok_id is not None]

    with out_path.open("a", encoding="utf-8") as out_fh:
        for rec in tqdm(pending, desc="CellGemma Stage 1"):
            t0 = time.perf_counter()
            wrapped = wrap_gemma4_turn(rec["prompt"])
            inputs = tokenizer(
                wrapped,
                return_tensors="pt",
                add_special_tokens=False,
            ).to(model.device)
            with torch.no_grad():
                outputs = model.generate(
                    **inputs,
                    max_new_tokens=args.max_new_tokens,
                    do_sample=args.temperature > 0.0,
                    temperature=args.temperature if args.temperature > 0.0 else None,
                    pad_token_id=tokenizer.pad_token_id,
                    eos_token_id=eos_ids,
                )
            gen_ids = outputs[0, inputs["input_ids"].shape[1] :]
            text = tokenizer.decode(gen_ids, skip_special_tokens=True).strip()
            up_genes, down_genes = parse_residual_genes(text)
            elapsed = round(time.perf_counter() - t0, 2)

            result = {k: v for k, v in rec.items() if k != "prompt"}
            result.update(
                {
                    "generated_text": text,
                    "up_genes": up_genes,
                    "down_genes": down_genes,
                    "n_up": len(up_genes),
                    "n_down": len(down_genes),
                    "inference_sec": elapsed,
                }
            )
            out_fh.write(json.dumps(result) + "\n")
            out_fh.flush()

    print(f"Saved predictions to {out_path}")


if __name__ == "__main__":
    main()
