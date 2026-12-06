"""High-throughput native bfloat16 CellGemma inference on Colab GPU using vLLM."""

from __future__ import annotations

import json
import os
import time
from pathlib import Path

os.environ.setdefault("VLLM_WORKER_MULTIPROC_METHOD", "spawn")

import torch
import vllm
from huggingface_hub import hf_hub_download
from transformers import AutoTokenizer
from vllm import LLM, SamplingParams

MODEL_ID = "google/cellgemma-e4b"
TASKS_PATH = Path(os.environ.get("CELLGEMMA_TASKS_PATH", "/content/inference_tasks.jsonl"))
OUTPUT_PATH = Path(os.environ.get("CELLGEMMA_OUTPUT_PATH", "/content/raw_predictions.jsonl"))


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
    print(f"[env] GPU={gpu_name} | VRAM={vram_gb:.1f} GB | vllm={vllm.__version__}", flush=True)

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

    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [i for i in [tokenizer.eos_token_id, eot_id] if i is not None and i >= 0]
    print(f"[tok] eos_ids={eos_ids}", flush=True)

    # Pre-encode prompts without adding duplicate <bos>
    prompt_token_map: dict[str, list[int]] = {}
    max_p_tok = 0
    for t in remaining:
        pids = tokenizer.encode(t["wrapped_prompt"], add_special_tokens=False)
        assert pids[0] == 2 and pids.count(2) == 1, f"BOS error in {t['run_id']}"
        prompt_token_map[t["run_id"]] = pids
        max_p_tok = max(max_p_tok, len(pids))
    print(f"[tok] Encoded {len(remaining)} prompts, max_prompt_tokens={max_p_tok}", flush=True)

    max_num_seqs = 64 if vram_gb >= 38.0 else 24
    max_model_len = 8192 if vram_gb < 38.0 else max(8704, max_p_tok + 2048 + 64)
    max_out_tokens = 2048
    max_batched = 512 if vram_gb < 38.0 else 8192
    t_load = time.perf_counter()
    llm = LLM(
        model=MODEL_ID,
        dtype="bfloat16",
        max_model_len=max_model_len,
        max_num_batched_tokens=max_batched,
        gpu_memory_utilization=0.97 if vram_gb < 38.0 else 0.92,
        max_num_seqs=max_num_seqs,
        enforce_eager=(vram_gb < 38.0),
    )
    print(f"[vllm] Loaded {MODEL_ID} in {time.perf_counter() - t_load:.1f}s (max_num_seqs={max_num_seqs}, max_batched={max_batched})", flush=True)

    smoke_tasks = [t for t in remaining if t["experiment"] == "smoke_test"]
    other_tasks = [t for t in remaining if t["experiment"] != "smoke_test"]

    def run_chunk(chunk: list[dict], out_f) -> float:
        prompts = [{"prompt_token_ids": prompt_token_map[t["run_id"]]} for t in chunk]
        sparams = []
        for t in chunk:
            temp = float(t.get("temperature", 0.7))
            if temp <= 0.0:
                sparams.append(
                    SamplingParams(
                        temperature=0.0,
                        max_tokens=max_out_tokens,
                        stop_token_ids=eos_ids,
                    )
                )
            else:
                sparams.append(
                    SamplingParams(
                        temperature=temp,
                        top_p=0.95,
                        top_k=64,
                        max_tokens=max_out_tokens,
                        stop_token_ids=eos_ids,
                        seed=int(t["seed"]),
                    )
                )
        t0 = time.perf_counter()
        outputs = llm.generate(prompts, sampling_params=sparams, use_tqdm=True)
        elapsed = time.perf_counter() - t0
        per_item = elapsed / len(chunk)

        for task, out in zip(chunk, outputs):
            out_ids = list(out.outputs[0].token_ids)
            text = tokenizer.decode(out_ids, skip_special_tokens=True).strip()
            up, down, n_inv = parse_genes(text, dec_gene_idx[task["decoder"]])
            p_tok = len(prompt_token_map[task["run_id"]])
            rec = {
                "run_id": task["run_id"],
                "experiment": task["experiment"],
                "perturbation_id": task["perturbation_id"],
                "modality": task["modality"],
                "decoder": task["decoder"],
                "cell_state": task["cell_state"],
                "concentration": task["concentration"],
                "masked_name": task["masked_name"],
                "temperature": float(task.get("temperature", 0.7)),
                "seed": task["seed"],
                "prompt_tokens": p_tok,
                "gen_tokens": len(out_ids),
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
                    f"[SMOKE] {task['run_id']} | p_tok={p_tok} g_tok={len(out_ids)} "
                    f"| +up={len(up)} -down={len(down)} inv={n_inv} valid={vr:.3f} "
                    f"| top_up={up[:6]} top_down={down[:6]}",
                    flush=True,
                )
                assert vr >= 0.85 and (len(up) + len(down)) >= 5, f"Smoke test failed: {rec}"
        out_f.flush()
        return elapsed

    start_wall = time.perf_counter()
    completed = 0
    total_rem = len(smoke_tasks) + len(other_tasks)

    with open(OUTPUT_PATH, "a", encoding="utf-8") as out_f:
        if smoke_tasks:
            e_s = run_chunk(smoke_tasks, out_f)
            completed += len(smoke_tasks)
            print(f"[smoke] Done {len(smoke_tasks)} smoke tasks in {e_s:.1f}s", flush=True)

        chunk_size = 64 if vram_gb >= 38.0 else 24
        for i in range(0, len(other_tasks), chunk_size):
            chunk = other_tasks[i : i + chunk_size]
            e_c = run_chunk(chunk, out_f)
            completed += len(chunk)
            rate = completed / max(time.perf_counter() - start_wall, 1e-6)
            eta_min = (total_rem - completed) / max(rate, 1e-6) / 60.0
            print(
                f"[progress] {completed}/{total_rem} | chunk={len(chunk)} in {e_c:.1f}s "
                f"({e_c/len(chunk):.2f}s/item) | ETA={eta_min:.1f} min",
                flush=True,
            )

    print(f"[done] Finished {total_rem} tasks in {(time.perf_counter() - start_wall)/60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
