#!/usr/bin/env python3
"""Fast, resume-safe batched exact bfloat16 runner for google/cellgemma-e4b on Colab L4/A100.

Supports greedy deterministic decoding (temperature=0.0, do_sample=False), left-padded batching
(batch_size=8 on 22 GB L4 VRAM), and line-flushed progress logging for colab CLI streaming.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import torch
from transformers import AutoModelForCausalLM, AutoTokenizer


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


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model-id", default="google/cellgemma-e4b")
    parser.add_argument("--input-jsonl", required=True)
    parser.add_argument("--output-jsonl", required=True)
    parser.add_argument("--batch-size", type=int, default=8)
    parser.add_argument("--temperature", type=float, default=0.0)
    parser.add_argument("--max-new-tokens", type=int, default=512)
    args = parser.parse_args()

    assert torch.cuda.is_available(), "CUDA GPU not detected!"
    torch.backends.cuda.matmul.allow_tf32 = True
    gpu_name = torch.cuda.get_device_name(0)
    vram_gb = torch.cuda.get_device_properties(0).total_memory / (1024**3)
    print(f"GPU: {gpu_name} ({vram_gb:.1f} GB VRAM)", flush=True)

    tokenizer = AutoTokenizer.from_pretrained(args.model_id)
    tokenizer.padding_side = "left"
    if tokenizer.pad_token_id is None:
        tokenizer.pad_token_id = tokenizer.eos_token_id

    print(f"Loading {args.model_id} in exact bfloat16 (SDPA)...", flush=True)
    model = AutoModelForCausalLM.from_pretrained(
        args.model_id,
        device_map="auto",
        torch_dtype=torch.bfloat16,
        attn_implementation="sdpa",
    ).eval()
    alloc_gb = torch.cuda.memory_allocated(0) / (1024**3)
    print(f"Model loaded: {alloc_gb:.2f} GB VRAM allocated ({vram_gb - alloc_gb:.2f} GB free for KV cache)", flush=True)

    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [tid for tid in (tokenizer.eos_token_id, eot_id) if tid is not None]
    print(f"Model ready on {model.device} (eos_ids={eos_ids})", flush=True)

    in_path = Path(args.input_jsonl)
    out_path = Path(args.output_jsonl)
    done_ids = load_done_ids(out_path)
    records = [json.loads(l) for l in in_path.open("r", encoding="utf-8") if l.strip()]
    pending = [r for r in records if str(r["prompt_id"]) not in done_ids]
    print(
        f"[{in_path.name}] total={len(records)} | done={len(done_ids)} | "
        f"pending={len(pending)} | batch_size={args.batch_size} | max_new_tokens={args.max_new_tokens} | temp={args.temperature}",
        flush=True,
    )
    if not pending:
        print("ORGANTOX_RUN_COMPLETE", flush=True)
        return

    out_path.parent.mkdir(parents=True, exist_ok=True)
    t_all = time.perf_counter()
    cur_bs = args.batch_size
    start = 0
    done_n = 0
    with out_path.open("a", encoding="utf-8") as out_fh:
        while start < len(pending):
            batch = pending[start : start + cur_bs]
            t0 = time.perf_counter()
            wrapped = [f"<bos><|turn>user\n{r['prompt']}<turn|>\n<|turn>model\n" for r in batch]
            inputs = tokenizer(wrapped, return_tensors="pt", padding=True, add_special_tokens=False).to(model.device)
            prompt_len = inputs["input_ids"].shape[1]

            gen_kwargs = {
                "max_new_tokens": args.max_new_tokens,
                "do_sample": args.temperature > 0.0,
                "pad_token_id": tokenizer.pad_token_id,
                "eos_token_id": eos_ids,
                "use_cache": True,
            }
            if args.temperature > 0.0:
                gen_kwargs["temperature"] = args.temperature

            try:
                with torch.inference_mode():
                    out = model.generate(**inputs, **gen_kwargs)
            except torch.cuda.OutOfMemoryError:
                del inputs
                torch.cuda.empty_cache()
                if cur_bs <= 1:
                    raise
                cur_bs = max(1, cur_bs // 2)
                print(f"  [OOM] Halving batch_size -> {cur_bs} and retrying...", flush=True)
                continue

            elapsed = time.perf_counter() - t0
            per_item = round(elapsed / len(batch), 2)
            sample_tot = 0
            for i, rec in enumerate(batch):
                gen_ids = out[i, prompt_len:]
                text = tokenizer.decode(gen_ids, skip_special_tokens=True).strip()
                up, down = parse_residual_genes(text)
                if i == 0:
                    sample_tot = len(up) + len(down)
                row = {k: v for k, v in rec.items() if k != "prompt"}
                row.update({
                    "model_id": args.model_id,
                    "quant_mode": "bfloat16",
                    "gpu_name": gpu_name,
                    "generated_text": text,
                    "up_genes": up,
                    "down_genes": down,
                    "n_up": len(up),
                    "n_down": len(down),
                    "inference_sec": per_item,
                })
                out_fh.write(json.dumps(row) + "\n")
            out_fh.flush()
            start += len(batch)
            done_n = start
            eta_min = ((len(pending) - done_n) * ((time.perf_counter() - t_all) / done_n)) / 60.0
            organ_tag = batch[-1].get("organ", "")
            print(
                f"  [{done_n}/{len(pending)}] ({organ_tag}, bs={cur_bs}) {elapsed:.1f}s ({per_item:.2f}s/prompt, sample={sample_tot}g, ETA={eta_min:.1f}m)",
                flush=True,
            )
            del out, inputs
            if done_n % (cur_bs * 4) == 0:
                torch.cuda.empty_cache()

    print(f"ORGANTOX_RUN_COMPLETE in {(time.perf_counter() - t_all)/60.0:.2f}m -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
