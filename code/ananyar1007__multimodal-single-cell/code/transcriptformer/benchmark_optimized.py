"""Benchmark mixed precision and physical batching."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
import torch

from train_scaling import (
    SEED,
    CellLoader,
    BatchData,
    load_embeddings,
    build_model,
    compute_loss,
)

from transcriptformer.model.losses import compute_log_norm


def make_multi_batch(loader, records, device):
    """Combine individual cells into one physical batch."""

    cells = [
        loader.make_batch(record, torch.device("cpu"))
        for record in records
    ]

    return BatchData(
        gene_token_indices=torch.cat(
            [cell.gene_token_indices for cell in cells],
            dim=0,
        ).to(device),
        gene_counts=torch.cat(
            [cell.gene_counts for cell in cells],
            dim=0,
        ).to(device),
        aux_token_indices=None,
    )


def batched_loss(model, batch):
    """Preserve the original equal weighting of cells."""

    output = model(batch)

    # Compute numerically sensitive count loss in FP32.
    mu = output["mu"].float()
    counts = output["input_counts"].float()
    mask = output["mask"]

    criterion = model.criterion

    counts_clamped = torch.clamp(
        counts,
        min=criterion.eps,
        max=criterion.max_counts,
    )

    nll = -counts_clamped * torch.log(
        mu + criterion.eps
    )

    nll = nll + compute_log_norm(
        mu + criterion.eps,
        criterion.softplus_approx,
    )

    nll = nll + torch.lgamma(counts_clamped + 1)

    if mask is not None:
        nll = nll.masked_fill(mask, 0)

        count_loss = (
            nll.sum(dim=1) / (~mask).sum(dim=1)
        ).mean()
    else:
        count_loss = nll.mean()

    gene_loss = model.gene_id_criterion(
        output["gene_logit"],
        batch.gene_token_indices,
        mask,
    )

    return count_loss + gene_loss


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--precision",
        choices=["fp32", "bf16"],
        required=True,
    )

    parser.add_argument(
        "--batch-size",
        type=int,
        choices=[1, 2, 4, 8],
        required=True,
    )

    parser.add_argument(
        "--warmup", type=int, default=16
    )

    parser.add_argument(
        "--cells", type=int, default=128
    )

    args = parser.parse_args()

    effective_batch = 8
    accumulation = effective_batch // args.batch_size

    assert args.warmup % effective_batch == 0
    assert args.cells % effective_batch == 0

    torch.manual_seed(SEED)
    torch.cuda.manual_seed_all(SEED)

    rng = np.random.default_rng(SEED)
    device = torch.device("cuda")

    use_amp = args.precision == "bf16"

    if use_amp and not torch.cuda.is_bf16_supported():
        raise RuntimeError("BF16 is not supported")

    print("GPU:", torch.cuda.get_device_name(0))
    print("Precision:", args.precision)
    print("Physical batch:", args.batch_size)
    print("Gradient accumulation:", accumulation)
    print("Effective batch:", effective_batch)

    with open(
        "scaling_manifests/qc_cells_100000.json"
    ) as f:
        training = json.load(f)["training"]

    vocab, matrix = load_embeddings("esm")
    loader = CellLoader(vocab)
    model = build_model(vocab, matrix, device)

    optimizer = torch.optim.AdamW(
        [p for p in model.parameters()
         if p.requires_grad],
        lr=1.5e-5,
        betas=(0.9, 0.95),
        weight_decay=0.1,
    )

    # Use identical sampled cells across configurations.
    chunks = {}

    for index, (path, row_index) in enumerate(training):
        key = (path, int(row_index) // 1000)
        chunks.setdefault(key, []).append(index)

    groups = list(chunks.values())
    indices = []

    total = args.warmup + args.cells

    while len(indices) < total:
        group = groups[rng.integers(len(groups))]

        count = min(
            16, len(group), total - len(indices)
        )

        selected = rng.choice(
            group, size=count, replace=False
        )

        indices.extend(selected.tolist())

    records = [training[i] for i in indices]

    def run_cells(records):
        model.train()
        optimizer.zero_grad(set_to_none=True)

        running_loss = 0.0
        updates = 0

        for start in range(
            0, len(records), args.batch_size
        ):
            batch = make_multi_batch(
                loader,
                records[start:start + args.batch_size],
                device,
            )

            with torch.autocast(
                device_type="cuda",
                dtype=torch.bfloat16,
                enabled=use_amp,
            ):
                loss = batched_loss(model, batch)

            if not torch.isfinite(loss):
                raise RuntimeError("Nonfinite loss")

            (loss / accumulation).backward()

            running_loss += (
                loss.item() * args.batch_size
            )

            microstep = start // args.batch_size + 1

            if microstep % accumulation == 0:
                grad_norm = torch.nn.utils.clip_grad_norm_(
                    model.parameters(),
                    1.0,
                    error_if_nonfinite=True,
                )

                optimizer.step()
                optimizer.zero_grad(set_to_none=True)

                updates += 1

        return running_loss / len(records), updates

    try:
        # Check batching preserves the original FP32 loss.
        model.eval()

        with torch.no_grad():
            check_records = records[:args.batch_size]

            reference = torch.stack([
                compute_loss(
                    model,
                    loader.make_batch(record, device),
                )
                for record in check_records
            ]).mean()

            combined = batched_loss(
                model,
                make_multi_batch(
                    loader, check_records, device
                ),
            )

            print("Reference loss:", reference.item())
            print("Batched loss:", combined.item())

            torch.testing.assert_close(
                combined,
                reference,
                rtol=1e-3,
                atol=1e-4,
            )

        print("LOSS EQUIVALENCE PASSED", flush=True)

        print("Starting warmup", flush=True)

        run_cells(records[:args.warmup])

        torch.cuda.synchronize()
        torch.cuda.reset_peak_memory_stats()

        print("Starting benchmark", flush=True)

        start = time.perf_counter()

        loss, updates = run_cells(
            records[args.warmup:]
        )

        torch.cuda.synchronize()

        elapsed = time.perf_counter() - start

        results = {
            "precision": args.precision,
            "batch_size": args.batch_size,
            "accumulation": accumulation,
            "effective_batch": effective_batch,
            "cells": args.cells,
            "optimizer_updates": updates,
            "elapsed_seconds": elapsed,
            "cells_per_second": args.cells / elapsed,
            "mean_loss": loss,
            "peak_allocated_gib":
                torch.cuda.max_memory_allocated() / 2**30,
            "peak_reserved_gib":
                torch.cuda.max_memory_reserved() / 2**30,
        }

        print(json.dumps(results, indent=2))

        outdir = Path("benchmark_results")
        outdir.mkdir(exist_ok=True)

        name = (
            f"{args.precision}_"
            f"batch{args.batch_size}.json"
        )

        with (outdir / name).open("w") as f:
            json.dump(results, f, indent=2)

        print("BENCHMARK COMPLETED", flush=True)

    finally:
        loader.close()


if __name__ == "__main__":
    main()
