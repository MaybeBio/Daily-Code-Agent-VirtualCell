"""Native-context WP4 fine-tuning for Geneformer-4096 and scGPT-1200.

This script runs on CPU.  It keeps each cell's full token sequence (up to the
model's native context ceiling), uses bfloat16 autocast for transformer matmuls,
and accumulates gradients to retain an effective batch size of 32.
"""

from __future__ import annotations

import argparse
import gc
import json
import pathlib
import random
import sys
import time

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score
from sklearn.model_selection import StratifiedShuffleSplit
from torch import nn
from transformers import BertForMaskedLM


ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "work" / "wp4" / "native_context"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "work" / "external" / "scGPT-main"))
sys.path.insert(0, str(ROOT / "work" / "scripts"))

from wp4_finetune_models import (  # noqa: E402
    GF_MODEL,
    SC_MODEL,
    collate_gf,
    collate_sc,
    geneformer_sequences,
    load_x_obs_var,
    metrics,
    scgpt_sequences,
    seed_everything,
)


def build_model(model_name: str, n_classes: int, precision: str):
    if model_name == "geneformer":
        model = BertForMaskedLM.from_pretrained(GF_MODEL, local_files_only=True)
        body = model.bert
        head = nn.Sequential(nn.Dropout(0.1), nn.Linear(768, n_classes))
        params = list(body.parameters()) + list(head.parameters())
        return model, body, head, params

    from wp2_scgpt_embed import instantiate_model

    vocab = json.load(open(SC_MODEL / "vocab.json", encoding="utf-8"))
    margs = json.load(open(SC_MODEL / "args.json", encoding="utf-8"))
    model = instantiate_model(vocab, margs)
    head = nn.Sequential(nn.Dropout(0.1), nn.Linear(512, n_classes))
    params = (
        list(model.encoder.parameters())
        + list(model.value_encoder.parameters())
        + list(model.transformer_encoder.parameters())
        + list(head.parameters())
    )
    return model, None, head, params


def gf_hidden(body, ids, att):
    return body(input_ids=ids, attention_mask=att).last_hidden_state


def gf_pool(hidden, lengths):
    mask = torch.zeros(
        hidden.shape[:2], dtype=torch.bool, device=hidden.device
    )
    for row, length in enumerate(lengths.long()):
        mask[row, 1 : 1 + length] = True
    return (hidden * mask.unsqueeze(-1)).sum(1) / mask.sum(
        1, keepdim=True
    ).clamp(min=1)


def forward_logits(model_name, model, body, head, ids, second, lengths):
    if model_name == "geneformer":
        hidden = gf_hidden(body, ids, second)
        pooled = gf_pool(hidden, lengths)
        return head(pooled)
    return head(
        model._encode(
            ids, second, src_key_padding_mask=ids.eq(PAD_GLOBAL["scgpt"])
        )[:, 0, :]
    )


def evaluate(model_name, model, body, head, seqs, vals, labels, idx, pad_id, microbatch):
    model.eval()
    head.eval()
    preds = []
    with torch.inference_mode():
        for start in range(0, len(idx), microbatch):
            batch_idx = idx[start : start + microbatch]
            if model_name == "geneformer":
                ids, att, lengths, _ = collate_gf(
                    batch_idx, seqs, labels, pad_id, 0
                )
                logits = forward_logits(
                    model_name, model, body, head, ids, att, lengths
                )
            else:
                ids, values, _ = collate_sc(
                    batch_idx, seqs, vals, labels, pad_id, 0
                )
                logits = forward_logits(
                    model_name, model, body, head, ids, values, None
                )
            preds.append(logits.argmax(1).cpu().numpy())
    return np.concatenate(preds)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", choices=["geneformer", "scgpt"], required=True)
    parser.add_argument("--budgets", default="all")
    parser.add_argument("--seeds", default="0")
    parser.add_argument("--epochs", type=int, default=3)
    parser.add_argument("--micro-batch", type=int, default=1)
    parser.add_argument("--accumulate", type=int, default=32)
    parser.add_argument("--lr", type=float, default=2e-5)
    parser.add_argument("--precision", choices=["fp32", "bf16"], default="bf16")
    parser.add_argument("--threads", type=int, default=24)
    parser.add_argument("--compile", action="store_true")
    parser.add_argument("--tag", default="native")
    parser.add_argument("--benchmark-steps", type=int, default=0)
    args = parser.parse_args()

    torch.set_num_threads(min(args.threads, torch.get_num_threads()))
    seed_everything(0)
    x, obs, var = load_x_obs_var()
    classes = sorted(obs["cell_type"].astype(str).unique())
    class_map = {name: idx for idx, name in enumerate(classes)}
    labels = obs["cell_type"].astype(str).map(class_map).to_numpy()

    if args.model == "geneformer":
        seqs, pad_id = geneformer_sequences(x, var, 4094)
        vals = None
    else:
        seqs, vals, pad_id = scgpt_sequences(x, var, 1200)
    PAD_GLOBAL[args.model] = pad_id

    budgets = [
        part if part == "all" else int(part) for part in args.budgets.split(",")
    ]
    seeds = [int(part) for part in args.seeds.split(",")]
    rows = []
    suffix = f"_{args.tag}" if args.tag else ""

    for seed in seeds:
        splitter = StratifiedShuffleSplit(1, test_size=0.30, random_state=seed)
        pool, test = next(splitter.split(np.zeros(len(labels)), labels))
        rng = np.random.default_rng(seed)
        for budget in budgets:
            seed_everything(seed)
            if budget == "all":
                chosen = np.asarray(pool)
            else:
                pieces = []
                for cls in range(len(classes)):
                    cls_pool = pool[labels[pool] == cls]
                    pieces.append(
                        rng.choice(
                            cls_pool,
                            size=min(int(budget), len(cls_pool)),
                            replace=False,
                        )
                    )
                chosen = np.concatenate(pieces)

            model, body, head, params = build_model(
                args.model, len(classes), args.precision
            )
            if args.compile:
                if args.model == "geneformer":
                    body = torch.compile(
                        body, mode="max-autotune-no-cudagraphs", dynamic=False
                    )
                else:
                    model = torch.compile(
                        model, mode="max-autotune-no-cudagraphs", dynamic=False
                    )
            optimizer = torch.optim.AdamW(params, lr=args.lr, weight_decay=0.01)
            criterion = nn.CrossEntropyLoss(label_smoothing=0.05)
            started = time.time()
            processed = 0
            micro_steps = 0
            print(
                json.dumps(
                    {
                        "event": "run_start",
                        "model": args.model,
                        "seed": seed,
                        "budget": budget,
                        "n_train": len(chosen),
                        "n_test": len(test),
                        "max_train_tokens": max(len(seqs[i]) for i in chosen),
                        "mean_train_tokens": float(
                            np.mean([len(seqs[i]) for i in chosen])
                        ),
                        "precision": args.precision,
                        "micro_batch": args.micro_batch,
                        "accumulate": args.accumulate,
                    }
                ),
                flush=True,
            )

            for epoch in range(args.epochs):
                model.train()
                head.train()
                order = np.asarray(chosen).copy()
                rng.shuffle(order)
                optimizer.zero_grad(set_to_none=True)
                accum_count = 0
                losses = []
                for start in range(0, len(order), args.micro_batch):
                    idx = order[start : start + args.micro_batch]
                    if args.model == "geneformer":
                        ids, att, lengths, targets = collate_gf(
                            idx, seqs, labels, pad_id, len(classes)
                        )
                        second = att
                    else:
                        ids, second, targets = collate_sc(
                            idx, seqs, vals, labels, pad_id, len(classes)
                        )
                        lengths = None

                    with torch.autocast(
                        device_type="cpu",
                        dtype=torch.bfloat16,
                        enabled=args.precision == "bf16",
                    ):
                        logits = forward_logits(
                            args.model,
                            model,
                            body,
                            head,
                            ids,
                            second,
                            lengths,
                        )
                        loss = criterion(logits, targets)
                    (loss / args.accumulate).backward()
                    losses.append(float(loss.detach()))
                    accum_count += 1
                    processed += len(idx)
                    micro_steps += 1
                    step_now = start + args.micro_batch >= len(order)
                    if accum_count >= args.accumulate or step_now:
                        torch.nn.utils.clip_grad_norm_(params, 1.0)
                        optimizer.step()
                        optimizer.zero_grad(set_to_none=True)
                        accum_count = 0
                    if args.benchmark_steps and micro_steps >= args.benchmark_steps:
                        break
                elapsed = time.time() - started
                print(
                    json.dumps(
                        {
                            "event": "epoch_end",
                            "model": args.model,
                            "seed": seed,
                            "budget": budget,
                            "epoch": epoch + 1,
                            "mean_loss": float(np.mean(losses)),
                            "micro_steps": micro_steps,
                            "elapsed_s": round(elapsed, 1),
                            "cells_processed": processed,
                        }
                    ),
                    flush=True,
                )
                if args.benchmark_steps and micro_steps >= args.benchmark_steps:
                    break

            if not args.benchmark_steps:
                prediction = evaluate(
                    args.model,
                    model,
                    body,
                    head,
                    seqs,
                    vals,
                    labels,
                    test,
                    pad_id,
                    args.micro_batch,
                )
                scores = metrics(labels[test], prediction)
                row = {
                    "model": args.model,
                    "seed": seed,
                    "budget_per_class": str(budget),
                    "n_train": len(chosen),
                    "n_test": len(test),
                    "epochs": args.epochs,
                    "max_context": 4096 if args.model == "geneformer" else 1200,
                    "mean_train_tokens": float(
                        np.mean([len(seqs[i]) for i in chosen])
                    ),
                    "max_train_tokens": max(len(seqs[i]) for i in chosen),
                    "precision": args.precision,
                    "micro_batch": args.micro_batch,
                    "accumulate": args.accumulate,
                    "effective_batch_cap": args.micro_batch * args.accumulate,
                    "lr": args.lr,
                    "elapsed_s": time.time() - started,
                    **scores,
                }
                rows.append(row)
                pd.DataFrame(rows).to_csv(
                    OUT / f"native_finetune_{args.model}{suffix}_runs.csv",
                    index=False,
                )
                torch.save(
                    head.state_dict(),
                    OUT / f"{args.model}{suffix}_budget{budget}_seed{seed}_head.pt",
                )
            del model, head, optimizer
            gc.collect()

    if rows:
        pd.DataFrame(rows).to_csv(
            OUT / f"native_finetune_{args.model}{suffix}_runs.csv", index=False
        )


# scGPT's padding mask is passed into forward_logits.  It is set after collate.
PAD_GLOBAL = {"geneformer": 0, "scgpt": 1}


if __name__ == "__main__":
    main()
