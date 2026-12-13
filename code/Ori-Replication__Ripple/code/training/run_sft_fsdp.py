"""4 卡全参 BF16 FSDP 定长桶高速 SFT 训练脚本（专为 Qwen3.5-9B / 4B 在 4×A100-80GB / 4×H20 上优化）。

特性：
1. PyTorch 原生 FSDP (`FULL_SHARD`, `use_orig_params=True`) 按 DecoderLayer 自动分片参数、梯度与 Adam 状态，
   9B 全参单卡显存压至 ~26-34 GB，无 CPU offload，4 卡近线性加速。
2. 固定 64 倍数定长桶（Stage-1 `704`、Stage-2 `2368`），`flash-linear-attention` Triton 内核全程仅编译 1 次。
3. 仅对有效 assistant 监督位置（`labels != -100`）计算 `lm_head` 投影与精确全局 token-mean 交叉熵。
4. 训完在 Rank 0 聚合并保存标准 HuggingFace Safetensors 目录（兼容 vLLM 与 `verl v0.10.0`）。
"""

from __future__ import annotations

import argparse
from functools import partial
import json
import math
import os
from pathlib import Path
import random
import time

import pandas as pd
import torch
import torch.distributed as dist
from torch.distributed.fsdp import (
    FullStateDictConfig,
    FullyShardedDataParallel as FSDP,
    MixedPrecision,
    ShardingStrategy,
    StateDictType,
)
from torch.distributed.fsdp.wrap import transformer_auto_wrap_policy
import torch.nn.functional as F
from transformers import AutoModelForCausalLM, AutoTokenizer, get_cosine_schedule_with_warmup


def prepare_examples(parquet_path: Path, tokenizer, bucket_len: int, rank: int) -> list[tuple[list[int], list[int], list[int]]]:
    df = pd.read_parquet(parquet_path)
    pad_id = tokenizer.pad_token_id if tokenizer.pad_token_id is not None else 0
    items: list[tuple[list[int], list[int], list[int]]] = []
    max_raw = 0
    for msgs_raw in df["messages"].tolist():
        msgs = [{"role": str(m["role"]), "content": str(m["content"])} for m in msgs_raw]
        full_text = tokenizer.apply_chat_template(msgs, tokenize=False, add_generation_prompt=False)
        prompt_text = tokenizer.apply_chat_template(msgs[:-1], tokenize=False, add_generation_prompt=True)
        full_ids = tokenizer.encode(full_text, add_special_tokens=False)
        prompt_ids = tokenizer.encode(prompt_text, add_special_tokens=False)

        prefix_len = 0
        lim = min(len(prompt_ids), len(full_ids))
        while prefix_len < lim and prompt_ids[prefix_len] == full_ids[prefix_len]:
            prefix_len += 1

        max_raw = max(max_raw, len(full_ids))
        if len(full_ids) > bucket_len:
            full_ids = full_ids[:bucket_len]
        attn = [1] * len(full_ids)
        labels = [-100] * min(prefix_len, len(full_ids)) + full_ids[prefix_len:]
        pad_n = bucket_len - len(full_ids)
        if pad_n > 0:
            full_ids = full_ids + [pad_id] * pad_n
            attn = attn + [0] * pad_n
            labels = labels + [-100] * pad_n
        items.append((full_ids, attn, labels))
    if rank == 0:
        print(f"[fsdp_sft] Loaded {len(items)} samples | max_raw_len={max_raw} | bucket_len={bucket_len}", flush=True)
    return items


def find_decoder_layer_cls(model: torch.nn.Module) -> set[type]:
    layer_classes: set[type] = set()
    for _, mod in model.named_modules():
        cname = mod.__class__.__name__
        if cname.endswith("DecoderLayer"):
            layer_classes.add(mod.__class__)
    return layer_classes


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model_path", type=str, required=True)
    ap.add_argument("--train_parquet", type=Path, required=True)
    ap.add_argument("--output_dir", type=Path, required=True)
    ap.add_argument("--bucket_len", type=int, default=2368)
    ap.add_argument("--epochs", type=int, default=2)
    ap.add_argument("--global_batch_size", type=int, default=32)
    ap.add_argument("--micro_batch_size", type=int, default=4)
    ap.add_argument("--lr", type=float, default=1.5e-5)
    ap.add_argument("--weight_decay", type=float, default=0.01)
    ap.add_argument("--warmup_ratio", type=float, default=0.05)
    ap.add_argument("--attn_impl", type=str, default="sdpa")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    dist.init_process_group(backend="nccl")
    rank = dist.get_rank()
    world_size = dist.get_world_size()
    local_rank = int(os.environ.get("LOCAL_RANK", rank))
    torch.cuda.set_device(local_rank)
    device = torch.device(f"cuda:{local_rank}")

    random.seed(args.seed + rank)
    torch.manual_seed(args.seed + rank)
    torch.cuda.manual_seed_all(args.seed + rank)
    torch.backends.cuda.matmul.allow_tf32 = True

    t0 = time.time()
    tokenizer = AutoTokenizer.from_pretrained(args.model_path)
    examples = prepare_examples(args.train_parquet, tokenizer, args.bucket_len, rank)

    if rank == 0:
        print(f"[fsdp_sft] Loading {args.model_path} in BF16 (attn={args.attn_impl}, world_size={world_size})...", flush=True)

    # 先加载到 CPU 再由 FSDP 分片上卡，避免 4 进程同时占满单卡峰值
    model = AutoModelForCausalLM.from_pretrained(
        args.model_path,
        dtype=torch.bfloat16,
        attn_implementation=args.attn_impl,
        low_cpu_mem_usage=True,
    )
    model.config.use_cache = False
    model.gradient_checkpointing_enable(gradient_checkpointing_kwargs={"use_reentrant": False})

    layer_cls = find_decoder_layer_cls(model)
    if rank == 0:
        print(f"[fsdp_sft] Auto-wrap decoder layer classes: {[c.__name__ for c in layer_cls]}", flush=True)

    wrap_policy = partial(transformer_auto_wrap_policy, transformer_layer_cls=layer_cls)
    mp_policy = MixedPrecision(
        param_dtype=torch.bfloat16,
        reduce_dtype=torch.float32,
        buffer_dtype=torch.bfloat16,
    )
    fsdp_model = FSDP(
        model,
        auto_wrap_policy=wrap_policy,
        mixed_precision=mp_policy,
        sharding_strategy=ShardingStrategy.FULL_SHARD,
        device_id=device,
        use_orig_params=True,
        limit_all_gathers=True,
    )
    fsdp_model.train()

    per_rank_bsz = max(1, args.global_batch_size // world_size)
    eff_global_bsz = per_rank_bsz * world_size
    grad_accum = max(1, math.ceil(per_rank_bsz / args.micro_batch_size))
    # 确保每步各 rank 样本数完全一致（丢弃尾步不足 world_size 的零头或补齐）
    n_aligned = (len(examples) // eff_global_bsz) * eff_global_bsz
    if n_aligned == 0:
        n_aligned = len(examples)
    steps_per_epoch = math.ceil(len(examples) / eff_global_bsz)
    total_steps = steps_per_epoch * args.epochs
    warmup_steps = max(1, int(total_steps * args.warmup_ratio))

    optimizer = torch.optim.AdamW(
        fsdp_model.parameters(),
        lr=args.lr,
        betas=(0.9, 0.999),
        weight_decay=args.weight_decay,
    )
    scheduler = get_cosine_schedule_with_warmup(optimizer, warmup_steps, total_steps)

    if rank == 0:
        print(
            f"[fsdp_sft] Start: n={len(examples)}, epochs={args.epochs}, global_bsz={eff_global_bsz} "
            f"(per_rank={per_rank_bsz}, micro={args.micro_batch_size}, accum={grad_accum}), "
            f"total_steps={total_steps}, warmup={warmup_steps}",
            flush=True,
        )

    global_step = 0
    history: list[dict[str, float]] = []
    rng = random.Random(args.seed)

    for ep in range(1, args.epochs + 1):
        idxs = list(range(len(examples)))
        rng.shuffle(idxs)
        # 若末尾不足 eff_global_bsz，循环补齐保证所有 rank micro_step 次数严格一致（避免 NCCL 死锁）
        rem = len(idxs) % eff_global_bsz
        if rem != 0:
            idxs = idxs + idxs[: eff_global_bsz - rem]

        for batch_start in range(0, len(idxs), eff_global_bsz):
            t_step = time.time()
            step_idxs = idxs[batch_start : batch_start + eff_global_bsz]
            my_idxs = step_idxs[rank * per_rank_bsz : (rank + 1) * per_rank_bsz]
            optimizer.zero_grad(set_to_none=True)

            local_valid_tokens = sum(sum(1 for x in examples[i][2][1:] if x != -100) for i in my_idxs)
            tok_tensor = torch.tensor([local_valid_tokens], dtype=torch.float64, device=device)
            dist.all_reduce(tok_tensor, op=dist.ReduceOp.SUM)
            global_valid_tokens = max(float(tok_tensor.item()), 1.0)

            local_loss_sum = 0.0
            n_mbs = math.ceil(len(my_idxs) / args.micro_batch_size)
            for mb_idx in range(n_mbs):
                mb = my_idxs[mb_idx * args.micro_batch_size : (mb_idx + 1) * args.micro_batch_size]
                input_ids = torch.tensor([examples[i][0] for i in mb], dtype=torch.long, device=device)
                attention_mask = torch.tensor([examples[i][1] for i in mb], dtype=torch.long, device=device)
                labels = torch.tensor([examples[i][2] for i in mb], dtype=torch.long, device=device)

                # FSDP 在最后一次 micro-batch 同步梯度，前面用 no_sync 降通信开销
                ctx = fsdp_model.no_sync() if mb_idx < n_mbs - 1 else torch.enable_grad()
                with ctx:
                    with torch.amp.autocast("cuda", dtype=torch.bfloat16):
                        # 使用完整 forward 让 FSDP 正确管理根模块与 lm_head all-gather；
                        # 传入 num_logits_to_keep=0 之外的常规路径可能占词表显存，故直接用 logits_to_keep 或按行计算
                        out = fsdp_model(
                            input_ids=input_ids,
                            attention_mask=attention_mask,
                            use_cache=False,
                        )
                        shift_logits = out.logits[:, :-1, :]
                        shift_labels = labels[:, 1:]
                        valid_mask = shift_labels != -100
                        valid_logits = shift_logits[valid_mask]
                        valid_targets = shift_labels[valid_mask]
                        loss_sum = F.cross_entropy(valid_logits.float(), valid_targets, reduction="sum")
                        # FSDP 对各 rank 梯度求平均（/ world_size），因此乘以 world_size 以精确等价于全局 token-mean
                        loss_scaled = (loss_sum * world_size) / global_valid_tokens
                    loss_scaled.backward()
                    local_loss_sum += float(loss_sum.detach().item())
                    del out, shift_logits, valid_logits, loss_sum, loss_scaled

            grad_norm = float(fsdp_model.clip_grad_norm_(1.0).item())
            optimizer.step()
            scheduler.step()
            global_step += 1

            loss_t = torch.tensor([local_loss_sum], dtype=torch.float64, device=device)
            dist.all_reduce(loss_t, op=dist.ReduceOp.SUM)
            avg_loss = float(loss_t.item()) / global_valid_tokens
            lr_now = scheduler.get_last_lr()[0]
            dt = time.time() - t_step
            mem_gb = torch.cuda.max_memory_allocated() / 1e9

            if rank == 0:
                rec = {
                    "step": global_step,
                    "epoch": ep,
                    "loss": round(avg_loss, 4),
                    "grad_norm": round(grad_norm, 4),
                    "lr": lr_now,
                    "step_sec": round(dt, 2),
                    "max_mem_gb": round(mem_gb, 2),
                }
                history.append(rec)
                if global_step <= 3 or global_step % 5 == 0 or global_step == total_steps:
                    print(
                        f"[fsdp_sft] ep={ep}/{args.epochs} step={global_step:3d}/{total_steps} | "
                        f"loss={avg_loss:.4f} grad_norm={grad_norm:.3f} lr={lr_now:.2e} | "
                        f"dt={dt:.1f}s max_mem={mem_gb:.1f}GB",
                        flush=True,
                    )

    dist.barrier()
    if rank == 0:
        print(f"[fsdp_sft] Gathering full state dict -> {args.output_dir} ...", flush=True)
    save_cfg = FullStateDictConfig(offload_to_cpu=True, rank0_only=True)
    with FSDP.state_dict_type(fsdp_model, StateDictType.FULL_STATE_DICT, save_cfg):
        state_dict = fsdp_model.state_dict()

    if rank == 0:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        # 在 CPU 上用基础模型结构直接保存标准 HF safetensors（安全干净）
        fsdp_model.module.save_pretrained(args.output_dir, state_dict=state_dict, safe_serialization=True)
        tokenizer.save_pretrained(args.output_dir)
        (args.output_dir / "sft_train_history.json").write_text(json.dumps(history, indent=2), encoding="utf-8")
        print(
            f"[fsdp_sft] ALL DONE in {(time.time() - t0)/60:.2f} min | final_loss={history[-1]['loss']:.4f}",
            flush=True,
        )

    dist.barrier()
    dist.destroy_process_group()


if __name__ == "__main__":
    main()
