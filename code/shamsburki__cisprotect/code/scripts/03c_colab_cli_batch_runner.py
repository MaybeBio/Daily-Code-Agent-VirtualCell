#!/usr/bin/env python3
"""Fast, resume-safe batched Stage 1 inference for google/cellgemma-e4b via `colab` CLI (L4/A100/T4).

Auto-selects full `bfloat16` on >=22 GB VRAM (L4/A100) and `4-bit NF4` on <22 GB (T4),
with left-padded batched generation for ~3-5x higher throughput.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import torch
from transformers import AutoModelForCausalLM, AutoTokenizer, BitsAndBytesConfig


def parse_residual_genes(text: str) -> tuple[list[str], list[str]]:
    up, down, seen_u, seen_d = [], [], set(), set()
    for raw in text.split():
        tok = raw.strip().rstrip(",;.")
        if len(tok) < 2:
            continue
        s, g = tok[0], tok[1:].upper()
        if s == "+" and g not in seen_u:
            seen_u.add(g)
            up.append(g)
        elif s == "-" and g not in seen_d:
            seen_d.add(g)
            down.append(g)
    return up, down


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


def run_manifest(
    model,
    tokenizer,
    eos_ids: list[int],
    quant_mode: str,
    gpu_name: str,
    model_id: str,
    input_jsonl: Path,
    output_jsonl: Path,
    batch_size: int = 4,
    temperature: float = 0.7,
    max_new_tokens: int = 768,
) -> None:
    done_ids = load_done_ids(output_jsonl)
    with input_jsonl.open("r", encoding="utf-8") as fh:
        records = [json.loads(line) for line in fh if line.strip()]
    pending = [r for r in records if str(r["prompt_id"]) not in done_ids]
    print(
        f"[{input_jsonl.name}] total={len(records)} | done={len(done_ids)} | "
        f"pending={len(pending)} | batch_size={batch_size} | max_new_tokens={max_new_tokens}",
        flush=True,
    )
    if not pending:
        return

    output_jsonl.parent.mkdir(parents=True, exist_ok=True)
    with output_jsonl.open("a", encoding="utf-8") as out_fh:
        for start in range(0, len(pending), batch_size):
            batch = pending[start : start + batch_size]
            t0 = time.perf_counter()
            wrapped = [f"<bos><|turn>user\n{r['prompt']}<turn|>\n<|turn>model\n" for r in batch]
            inputs = tokenizer(
                wrapped,
                return_tensors="pt",
                padding=True,
                add_special_tokens=False,
            ).to(model.device)
            prompt_len = inputs["input_ids"].shape[1]

            with torch.no_grad():
                out = model.generate(
                    **inputs,
                    max_new_tokens=max_new_tokens,
                    do_sample=temperature > 0.0,
                    temperature=temperature if temperature > 0.0 else None,
                    pad_token_id=tokenizer.pad_token_id,
                    eos_token_id=eos_ids,
                )

            elapsed = round(time.perf_counter() - t0, 2)
            per_item_sec = round(elapsed / len(batch), 2)

            for i, rec in enumerate(batch):
                gen_ids = out[i, prompt_len:]
                text = tokenizer.decode(gen_ids, skip_special_tokens=True).strip()
                up, down = parse_residual_genes(text)
                row = {k: v for k, v in rec.items() if k != "prompt"}
                row.update(
                    {
                        "model_id": model_id,
                        "quant_mode": quant_mode,
                        "gpu_name": gpu_name,
                        "generated_text": text,
                        "up_genes": up,
                        "down_genes": down,
                        "n_up": len(up),
                        "n_down": len(down),
                        "inference_sec": per_item_sec,
                    }
                )
                out_fh.write(json.dumps(row) + "\n")
            out_fh.flush()
            done_so_far = start + len(batch)
            sample_up = len(parse_residual_genes(tokenizer.decode(out[0, prompt_len:], skip_special_tokens=True))[0])
            print(
                f"  [{done_so_far}/{len(pending)}] batch={len(batch)} in {elapsed}s "
                f"({per_item_sec}s/prompt, sample +{sample_up} genes)",
                flush=True,
            )
            if done_so_far % (batch_size * 4) == 0:
                torch.cuda.empty_cache()

    print(f"COMPLETED -> {output_jsonl}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model-id", default="google/cellgemma-e4b")
    parser.add_argument("--phase1-in", default="/content/phase1_ood_benchmark.jsonl")
    parser.add_argument("--phase1-out", default="/content/phase1_ood_benchmark_preds.jsonl")
    parser.add_argument("--phase2-in", default="/content/phase2_curated_onconephrology.jsonl")
    parser.add_argument("--phase2-out", default="/content/phase2_curated_onconephrology_preds.jsonl")
    parser.add_argument("--batch-size", type=int, default=4)
    parser.add_argument("--temperature", type=float, default=0.7)
    parser.add_argument("--max-new-tokens", type=int, default=768)
    args = parser.parse_args()

    assert torch.cuda.is_available(), "CUDA GPU not detected!"
    gpu_name = torch.cuda.get_device_name(0)
    vram_gb = torch.cuda.get_device_properties(0).total_memory / (1024**3)
    print(f"GPU: {gpu_name} ({vram_gb:.1f} GB VRAM)", flush=True)

    tokenizer = AutoTokenizer.from_pretrained(args.model_id)
    tokenizer.padding_side = "left"
    if tokenizer.pad_token_id is None:
        tokenizer.pad_token_id = tokenizer.eos_token_id

    if vram_gb >= 22.0:
        print("Loading google/cellgemma-e4b in official bfloat16...", flush=True)
        model = AutoModelForCausalLM.from_pretrained(
            args.model_id,
            device_map="auto",
            torch_dtype=torch.bfloat16,
        ).eval()
        quant_mode = "bfloat16"
    else:
        print("Loading google/cellgemma-e4b in 4-bit NF4...", flush=True)
        bnb_cfg = BitsAndBytesConfig(
            load_in_4bit=True,
            bnb_4bit_quant_type="nf4",
            bnb_4bit_use_double_quant=True,
            bnb_4bit_compute_dtype=torch.float16,
        )
        model = AutoModelForCausalLM.from_pretrained(
            args.model_id,
            device_map="auto",
            quantization_config=bnb_cfg,
        ).eval()
        quant_mode = "nf4_4bit"

    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [tid for tid in (tokenizer.eos_token_id, eot_id) if tid is not None]
    print(f"Model loaded ({quant_mode}) on {model.device}", flush=True)

    p1_in = Path(args.phase1_in)
    if p1_in.exists():
        run_manifest(
            model, tokenizer, eos_ids, quant_mode, gpu_name, args.model_id,
            p1_in, Path(args.phase1_out),
            batch_size=args.batch_size,
            temperature=args.temperature,
            max_new_tokens=args.max_new_tokens,
        )

    p2_in = Path(args.phase2_in)
    if p2_in.exists():
        run_manifest(
            model, tokenizer, eos_ids, quant_mode, gpu_name, args.model_id,
            p2_in, Path(args.phase2_out),
            batch_size=args.batch_size,
            temperature=args.temperature,
            max_new_tokens=args.max_new_tokens,
        )

    print("ALL_CISPROTECT_RUNS_COMPLETE", flush=True)


if __name__ == "__main__":
    main()
