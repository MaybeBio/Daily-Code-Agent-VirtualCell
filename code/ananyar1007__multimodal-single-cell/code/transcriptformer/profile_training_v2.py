"""Profile the existing TranscriptFormer training pipeline."""

import json
import time
from pathlib import Path
from collections import defaultdict

import numpy as np
import torch

from torch.profiler import (
    profile,
    record_function,
    ProfilerActivity,
)

from train_scaling import (
    SEED,
    CellLoader,
    load_embeddings,
    build_model,
    compute_loss,
)

WARMUP = 16
MEASURED = 32
PROFILED = 2
ACCUMULATION = 8


def main():
    torch.manual_seed(SEED)
    torch.cuda.manual_seed_all(SEED)
    rng = np.random.default_rng(SEED)

    device = torch.device("cuda")

    print("GPU:", torch.cuda.get_device_name(0))
    print("PyTorch:", torch.__version__)
    print("CUDA:", torch.version.cuda)

    with open("scaling_manifests/qc_cells_100000.json") as f:
        training = json.load(f)["training"]

    vocab, matrix = load_embeddings("esm")
    loader = CellLoader(vocab)
    model = build_model(vocab, matrix, device)

    model.train()

    optimizer = torch.optim.AdamW(
        [p for p in model.parameters() if p.requires_grad],
        lr=1.5e-5,
        betas=(0.9, 0.95),
        weight_decay=0.1,
    )

    # Preserve the existing chunk-based sampling strategy.
    chunks = {}

    for index, (path, row_index) in enumerate(training):
        key = (path, int(row_index) // 1000)
        chunks.setdefault(key, []).append(index)

    groups = list(chunks.values())
    indices = []

    total = WARMUP + MEASURED + PROFILED

    while len(indices) < total:
        group = groups[rng.integers(len(groups))]
        count = min(16, len(group), total - len(indices))

        selected = rng.choice(
            group, size=count, replace=False
        )

        indices.extend(selected.tolist())

    # Inspect the input to attention modules.
    seen = set()
    handles = []

    def shape_hook(name):
        def hook(module, inputs):
            if name not in seen:
                seen.add(name)

                shapes = [
                    (tuple(x.shape), str(x.dtype))
                    for x in inputs
                    if isinstance(x, torch.Tensor)
                ]

                print("Attention input:", name, shapes,
                      flush=True)

        return hook

    for name, module in model.named_modules():
        if name.endswith("self_attn"):
            handles.append(
                module.register_forward_pre_hook(
                    shape_hook(name)
                )
            )

    optimizer.zero_grad(set_to_none=True)

    timings = defaultdict(list)

    def train_cell(i, measure=False):

        def stage(name, fn):
            if measure:
                torch.cuda.synchronize()
                start = time.perf_counter()

            with record_function(name):
                result = fn()

            if measure:
                torch.cuda.synchronize()
                timings[name].append(
                    time.perf_counter() - start
                )

            return result

        batch = stage(
            "data_loading_and_transfer",
            lambda: loader.make_batch(
                training[int(indices[i])], device
            ),
        )

        if i == 0:
            print("Token shape:",
                  batch.gene_token_indices.shape)
            print("Count shape:",
                  batch.gene_counts.shape)
            print("Non-padding tokens:",
                  (batch.gene_token_indices !=
                   vocab["[PAD]"]).sum().item())

        loss = stage(
            "forward_and_loss",
            lambda: compute_loss(model, batch),
        )

        def check_loss():
            if not torch.isfinite(loss):
                raise RuntimeError("Nonfinite loss")

        stage("finite_loss_check", check_loss)

        stage(
            "backward",
            lambda: (loss / ACCUMULATION).backward(),
        )

        stage("loss_logging_sync", loss.item)

        if (i + 1) % ACCUMULATION == 0:

            def update():
                torch.nn.utils.clip_grad_norm_(
                    model.parameters(), 1.0
                )
                optimizer.step()
                optimizer.zero_grad(set_to_none=True)

            stage("optimizer_update", update)

    try:
        print("\n=== WARMUP ===", flush=True)

        for i in range(WARMUP):
            train_cell(i)
            print(f"Warmup {i+1}/{WARMUP}", flush=True)

        for handle in handles:
            handle.remove()

        torch.cuda.synchronize()
        torch.cuda.reset_peak_memory_stats()

        print("\n=== TIMING ===", flush=True)

        start = time.perf_counter()

        for i in range(WARMUP, WARMUP + MEASURED):
            train_cell(i, measure=True)

        torch.cuda.synchronize()
        elapsed = time.perf_counter() - start

        print("\n=== TIMING RESULTS ===")

        for name, values in timings.items():
            duration = sum(values)

            print(
                f"{name:30s} "
                f"total={duration:.4f}s "
                f"mean={duration/len(values):.4f}s "
                f"calls={len(values)} "
                f"share={100*duration/elapsed:.2f}%"
            )

        print("Total measured seconds:", elapsed)
        print("Cells per second:", MEASURED / elapsed)

        print(
            "Peak allocated GPU memory (GiB):",
            torch.cuda.max_memory_allocated() / 2**30
        )

        print(
            "Peak reserved GPU memory (GiB):",
            torch.cuda.max_memory_reserved() / 2**30
        )

        print("\n=== PYTORCH PROFILER ===", flush=True)

        with profile(
            activities=[
                ProfilerActivity.CPU,
                ProfilerActivity.CUDA,
            ],
            record_shapes=False,
            profile_memory=False,
        ) as prof:

            for i in range(
                WARMUP + MEASURED,
                total,
            ):
                train_cell(i)
                prof.step()

            torch.cuda.synchronize()

        print("\n=== TOP GPU OPERATIONS ===")

        print(
            prof.key_averages().table(
                sort_by="self_cuda_time_total",
                row_limit=30,
            )
        )

        print("\n=== TOP CPU OPERATIONS ===")

        print(
            prof.key_averages().table(
                sort_by="self_cpu_time_total",
                row_limit=30,
            )
        )

        outdir = Path("profiling_results")
        outdir.mkdir(exist_ok=True)

        prof.export_chrome_trace(
            str(outdir / "esm_baseline_trace.json")
        )

        print("\nPROFILING FINISHED", flush=True)

    finally:
        loader.close()


if __name__ == "__main__":
    main()
