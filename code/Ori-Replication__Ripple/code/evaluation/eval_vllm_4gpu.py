"""4-GPU Data-Parallel vLLM Evaluator for Full-Census Benchmark Suite (N = 3,045).

Spawns N_GPUS completely independent OS subprocesses (each bound to one GPU via
CUDA_VISIBLE_DEVICES) to avoid nested multiprocessing.spawn deadlocks with vLLM EngineCore.
"""

from __future__ import annotations

import argparse
import gc
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any


def run_single_shard(args: argparse.Namespace) -> None:
    os.environ["VLLM_USE_FLASHINFER_SAMPLER"] = "0"
    import torch
    from transformers import AutoTokenizer
    from vllm import LLM, SamplingParams

    t0 = time.time()
    shard_items = [json.loads(l) for l in Path(args.shard_in).read_text(encoding="utf-8").splitlines() if l.strip()]
    tok = AutoTokenizer.from_pretrained(args.model_path, trust_remote_code=False)
    prompts = [
        tok.apply_chat_template(item["messages"], tokenize=False, add_generation_prompt=True)
        for item in shard_items
    ]
    llm_kwargs: dict[str, Any] = {
        "model": args.model_path,
        "tensor_parallel_size": 1,
        "gpu_memory_utilization": args.gpu_mem_util,
        "max_num_seqs": args.max_num_seqs,
        "max_model_len": args.max_model_len,
        "dtype": "bfloat16",
        "seed": args.seed,
    }
    cfg_p = Path(args.model_path) / "config.json"
    cfg_txt = cfg_p.read_text(encoding="utf-8", errors="ignore") if cfg_p.exists() else ""
    if "qwen3_5" in cfg_txt or "linear_attention" in cfg_txt:
        try:
            llm = LLM(**llm_kwargs, gdn_prefill_backend="triton")
        except TypeError:
            llm = LLM(**llm_kwargs)
    else:
        llm = LLM(**llm_kwargs)

    sp = SamplingParams(
        temperature=args.temperature,
        top_p=1.0 if args.temperature == 0.0 else args.top_p,
        max_tokens=args.max_tokens,
        seed=args.seed,
    )
    try:
        outputs = llm.generate(prompts, sp)
        with open(args.shard_out, "w", encoding="utf-8") as fout:
            for item, o in zip(shard_items, outputs):
                gen_text = o.outputs[0].text if o.outputs else ""
                full_text = (
                    f"<think>\n{gen_text}"
                    if ("</think>" in gen_text and "<think>" not in gen_text)
                    else gen_text
                )
                rec = {
                    "_orig_idx": item["_orig_idx"],
                    "_suite_tag": item["_suite_tag"],
                    "cell_line": item["cell_line"],
                    "gene_target": item.get("gene_target", item.get("drug_name", "")),
                    "gene_split": item.get("gene_split", "all"),
                    "generalization_quadrant": item.get("generalization_quadrant", "all"),
                    "size_bucket": item.get("size_bucket", "all"),
                    "in_kd": item.get("in_kd", False),
                    "finish_reason": o.outputs[0].finish_reason if o.outputs else "",
                    "n_tokens": len(o.outputs[0].token_ids) if o.outputs else 0,
                    "raw_content": full_text,
                }
                fout.write(json.dumps(rec, ensure_ascii=False) + "\n")
        print(
            f"[GPU {os.environ.get('CUDA_VISIBLE_DEVICES')}] Done {len(shard_items)} prompts in {time.time()-t0:.1f}s",
            flush=True,
        )
    finally:
        del llm
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()


def run_coordinator(args: argparse.Namespace) -> None:
    gpu_list = [g.strip() for g in args.gpus.split(",") if g.strip()]
    n_gpus = len(gpu_list)
    args.out_root.mkdir(parents=True, exist_ok=True)

    all_items: list[dict[str, Any]] = []
    suite_counts: dict[str, int] = {}
    for spec in args.suites:
        tag, path_s = spec.split("=", 1)
        rows = [json.loads(l) for l in Path(path_s).read_text(encoding="utf-8").splitlines() if l.strip()]
        suite_counts[tag] = len(rows)
        for i, r in enumerate(rows):
            r["_orig_idx"] = i
            r["_suite_tag"] = tag
            all_items.append(r)

    print(
        f"[4gpu_vllm] model={args.model_path} total_prompts={len(all_items)} "
        f"suites={suite_counts} gpus={gpu_list} T={args.temperature} seed={args.seed}",
        flush=True,
    )

    shards: list[list[dict[str, Any]]] = [[] for _ in range(n_gpus)]
    for k, item in enumerate(all_items):
        shards[k % n_gpus].append(item)

    procs = []
    tmp_in_files = []
    tmp_out_files = []
    log_handles = []
    t_start = time.time()
    for si, gid in enumerate(gpu_list):
        if not shards[si]:
            continue
        fin = args.out_root / f"_shard_in_{si}.jsonl"
        fout = args.out_root / f"_shard_out_{si}.jsonl"
        flog = args.out_root / f"_shard_{si}_gpu{gid}.log"
        with fin.open("w", encoding="utf-8") as f:
            for item in shards[si]:
                f.write(json.dumps(item, ensure_ascii=False) + "\n")
        tmp_in_files.append(fin)
        tmp_out_files.append(fout)

        env = os.environ.copy()
        env["CUDA_VISIBLE_DEVICES"] = str(gid)
        env["VLLM_USE_FLASHINFER_SAMPLER"] = "0"
        cmd = [
            sys.executable,
            __file__,
            "--worker",
            "--model_path", args.model_path,
            "--shard_in", str(fin),
            "--shard_out", str(fout),
            "--temperature", str(args.temperature),
            "--top_p", str(args.top_p),
            "--seed", str(args.seed),
            "--max_tokens", str(args.max_tokens),
            "--max_model_len", str(args.max_model_len),
            "--max_num_seqs", str(args.max_num_seqs),
            "--gpu_mem_util", str(args.gpu_mem_util),
        ]
        lh = flog.open("w", encoding="utf-8")
        log_handles.append(lh)
        p = subprocess.Popen(cmd, env=env, stdout=lh, stderr=subprocess.STDOUT)
        procs.append((si, gid, p, flog))

    failed = []
    for si, gid, p, flog in procs:
        rc = p.wait()
        if rc != 0:
            failed.append((si, gid, rc, flog))
    for lh in log_handles:
        lh.close()

    if failed:
        for si, gid, rc, flog in failed:
            print(f"[ERROR] shard {si} GPU {gid} exited {rc}. Tail of {flog}:", flush=True)
            print("\n".join(flog.read_text(errors="ignore").splitlines()[-30:]), flush=True)
        raise RuntimeError(f"Worker(s) failed: {[(s, g, r) for s, g, r, _ in failed]}")

    by_suite: dict[str, list[tuple[int, dict[str, Any]]]] = {t: [] for t in suite_counts}
    for fout in tmp_out_files:
        for line in fout.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            r = json.loads(line)
            oi = r.pop("_orig_idx")
            st = r.pop("_suite_tag")
            by_suite[st].append((oi, r))
        fout.unlink(missing_ok=True)
    for fin in tmp_in_files:
        fin.unlink(missing_ok=True)

    for tag, items in by_suite.items():
        items.sort(key=lambda x: x[0])
        assert len(items) == suite_counts[tag], f"Mismatch for {tag}: {len(items)} != {suite_counts[tag]}"
        out_dir = args.out_root / tag
        out_dir.mkdir(parents=True, exist_ok=True)
        with (out_dir / "predictions.jsonl").open("w", encoding="utf-8") as fout:
            for _, r in items:
                fout.write(json.dumps(r, ensure_ascii=False) + "\n")

    meta = {
        "model_path": args.model_path,
        "total_prompts": len(all_items),
        "suites": suite_counts,
        "gpus": gpu_list,
        "temperature": args.temperature,
        "top_p": args.top_p,
        "seed": args.seed,
        "elapsed_sec": round(time.time() - t_start, 2),
    }
    (args.out_root / "run_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"[4gpu_vllm] ALL DONE in {meta['elapsed_sec']}s -> {args.out_root}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--worker", action="store_true")
    ap.add_argument("--model_path", type=str, required=True)
    ap.add_argument("--suites", nargs="*", default=[])
    ap.add_argument("--out_root", type=Path, default=Path("."))
    ap.add_argument("--shard_in", type=str, default="")
    ap.add_argument("--shard_out", type=str, default="")
    ap.add_argument("--gpus", type=str, default="4,5,6,7")
    ap.add_argument("--temperature", type=float, default=0.6)
    ap.add_argument("--top_p", type=float, default=0.95)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--max_tokens", type=int, default=3584)
    ap.add_argument("--max_model_len", type=int, default=6144)
    ap.add_argument("--max_num_seqs", type=int, default=96)
    ap.add_argument("--gpu_mem_util", type=float, default=0.82)
    args = ap.parse_args()
    if args.worker:
        run_single_shard(args)
    else:
        run_coordinator(args)


if __name__ == "__main__":
    main()
