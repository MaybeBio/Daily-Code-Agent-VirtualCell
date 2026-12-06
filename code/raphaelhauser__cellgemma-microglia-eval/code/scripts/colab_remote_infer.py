"""Self-contained CellGemma bfloat16 inference script executed on Colab Pro GPU."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import torch
import transformers
from huggingface_hub import hf_hub_download
from transformers import AutoModelForCausalLM, AutoTokenizer

MODEL_ID = "google/cellgemma-e4b"
TASKS_PATH = Path("/content/inference_tasks.jsonl")
OUTPUT_PATH = Path("/content/raw_predictions.jsonl")


def parse_genes(text: str, gene_to_idx: dict[str, int]) -> tuple[list[str], list[str], int]:
    """Parse ranked +GENE / -GENE tokens preserving first-occurrence order."""
    up, down, seen_up, seen_down, n_inv = [], [], set(), set(), 0
    for tok in text.strip().split():
        if tok.startswith("+") and len(tok) > 1:
            g = tok[1:].upper()
            if g in gene_to_idx:
                if g not in seen_up:
                    up.append(g)
                    seen_up.add(g)
            else:
                n_inv += 1
        elif tok.startswith("-") and len(tok) > 1:
            g = tok[1:].upper()
            if g in gene_to_idx:
                if g not in seen_down:
                    down.append(g)
                    seen_down.add(g)
            else:
                n_inv += 1
        else:
            n_inv += 1
    return up, down, n_inv


def main() -> None:
    assert torch.cuda.is_available(), "No CUDA GPU available"
    gpu_name = torch.cuda.get_device_name(0)
    vram_gb = torch.cuda.get_device_properties(0).total_memory / 1e9
    print(f"[env] GPU={gpu_name} | VRAM={vram_gb:.1f} GB | transformers={transformers.__version__}", flush=True)
    assert vram_gb >= 20.0, f"Need >=20 GB VRAM for native bfloat16, got {vram_gb:.1f} GB"

    with open(TASKS_PATH, encoding="utf-8") as f:
        tasks = [json.loads(line) for line in f if line.strip()]
    print(f"[tasks] Loaded {len(tasks)} tasks from {TASKS_PATH}", flush=True)

    done_ids = set()
    if OUTPUT_PATH.exists():
        with open(OUTPUT_PATH, encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    done_ids.add(json.loads(line)["run_id"])
    remaining = [t for t in tasks if t["run_id"] not in done_ids]
    print(f"[resume] Already done={len(done_ids)}, remaining={len(remaining)}", flush=True)
    if not remaining:
        return

    with open(hf_hub_download(MODEL_ID, "controls_sample.json"), encoding="utf-8") as f:
        controls_all = json.load(f)
    dec_gene_idx: dict[str, dict[str, int]] = {}
    for dec in ["tahoe", "parse", "k562"]:
        if dec in controls_all:
            glist = [g.upper() for g in controls_all[dec]["genes"]]
        else:
            with open(hf_hub_download(MODEL_ID, f"decoders/{dec}/mean_delta_global.json"), encoding="utf-8") as f:
                glist = [k.upper() for k in json.load(f).keys()]
        dec_gene_idx[dec] = {g: i for i, g in enumerate(glist)}

    t_load = time.perf_counter()
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    if tokenizer.pad_token_id is None:
        tokenizer.pad_token_id = 0
    tokenizer.padding_side = "left"

    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID,
        device_map="auto",
        dtype=torch.bfloat16,
    ).eval()
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [i for i in [tokenizer.eos_token_id, eot_id] if i is not None and i >= 0]
    stop_set = set(eos_ids) | {tokenizer.pad_token_id}
    print(f"[model] Loaded {MODEL_ID} in bfloat16 in {time.perf_counter() - t_load:.1f}s (eos_ids={eos_ids})", flush=True)

    # Separate smoke tests (run first at batch_size=1) and remaining tasks (sorted by prompt len for minimal padding)
    smoke_tasks = [t for t in remaining if t["experiment"] == "smoke_test"]
    other_tasks = sorted([t for t in remaining if t["experiment"] != "smoke_test"], key=lambda x: len(x["wrapped_prompt"]))

    def run_batch(batch: list[dict], out_f) -> float:
        torch.manual_seed(batch[0]["seed"])
        torch.cuda.manual_seed_all(batch[0]["seed"])
        enc = tokenizer(
            [b["wrapped_prompt"] for b in batch],
            return_tensors="pt",
            padding=True,
            add_special_tokens=False,
        ).to(model.device)
        prompt_len = enc["input_ids"].shape[1]
        t0 = time.perf_counter()
        with torch.no_grad():
            outputs = model.generate(
                **enc,
                max_new_tokens=4096,
                do_sample=True,
                temperature=0.7,
                pad_token_id=tokenizer.pad_token_id,
                eos_token_id=eos_ids,
            )
        elapsed = time.perf_counter() - t0
        per_item = elapsed / len(batch)

        for j, task in enumerate(batch):
            gen_ids = outputs[j, prompt_len:].tolist()
            cut = len(gen_ids)
            for pos, tid in enumerate(gen_ids):
                if tid in stop_set:
                    cut = pos
                    break
            gen_ids = gen_ids[:cut]
            text = tokenizer.decode(gen_ids, skip_special_tokens=True).strip()
            up, down, n_inv = parse_genes(text, dec_gene_idx[task["decoder"]])
            p_tok = int(enc["attention_mask"][j].sum().item())
            rec = {
                "run_id": task["run_id"],
                "experiment": task["experiment"],
                "perturbation_id": task["perturbation_id"],
                "modality": task["modality"],
                "decoder": task["decoder"],
                "cell_state": task["cell_state"],
                "concentration": task["concentration"],
                "masked_name": task["masked_name"],
                "seed": task["seed"],
                "prompt_tokens": p_tok,
                "gen_tokens": len(gen_ids),
                "elapsed_sec": round(per_item, 3),
                "raw_text": text,
                "up_genes": up,
                "down_genes": down,
                "n_valid_up": len(up),
                "n_valid_down": len(down),
                "n_invalid_tokens": n_inv,
            }
            out_f.write(json.dumps(rec) + "\n")
            if task["experiment"] == "smoke_test":
                tot_tok = len(up) + len(down) + n_inv
                vr = (len(up) + len(down)) / max(1, tot_tok)
                print(
                    f"[SMOKE] {task['run_id']} | p_tok={p_tok} g_tok={len(gen_ids)} "
                    f"({per_item:.2f}s) | +up={len(up)} -down={len(down)} inv={n_inv} "
                    f"valid={vr:.3f} | top_up={up[:6]} top_down={down[:6]}",
                    flush=True,
                )
                assert vr >= 0.85 and (len(up) + len(down)) >= 5, f"Smoke test failed: {rec}"
        out_f.flush()
        return elapsed

    if vram_gb >= 75.0:
        batch_size = 12
    elif vram_gb >= 38.0:
        batch_size = 8
    elif vram_gb >= 22.0:
        batch_size = 2
    else:
        batch_size = 1
    print(f"[batch] Initial batch_size={batch_size}", flush=True)

    start_wall = time.perf_counter()
    completed = 0
    total_rem = len(smoke_tasks) + len(other_tasks)

    with open(OUTPUT_PATH, "a", encoding="utf-8") as out_f:
        for st in smoke_tasks:
            run_batch([st], out_f)
            completed += 1

        idx = 0
        while idx < len(other_tasks):
            cur_bs = min(batch_size, len(other_tasks) - idx)
            batch = other_tasks[idx : idx + cur_bs]
            try:
                elapsed_b = run_batch(batch, out_f)
                idx += cur_bs
                completed += cur_bs
                rate = completed / max(time.perf_counter() - start_wall, 1e-6)
                eta_min = (total_rem - completed) / max(rate, 1e-6) / 60.0
                print(
                    f"[progress] {completed}/{total_rem} | batch={cur_bs} in {elapsed_b:.1f}s "
                    f"({elapsed_b/cur_bs:.2f}s/item) | ETA={eta_min:.1f} min",
                    flush=True,
                )
            except torch.cuda.OutOfMemoryError:
                torch.cuda.empty_cache()
                if batch_size == 1:
                    raise
                batch_size = max(1, batch_size // 2)
                print(f"[oom] Reducing batch_size -> {batch_size} and retrying...", flush=True)

    print(f"[done] Finished {total_rem} tasks in {(time.perf_counter() - start_wall)/60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
