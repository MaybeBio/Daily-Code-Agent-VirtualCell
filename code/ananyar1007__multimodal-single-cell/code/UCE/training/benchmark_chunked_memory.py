import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from torch.utils.data import DataLoader

sys.path.insert(0, str(Path.home() / "projects/UCE/late_fusion_experiment"))
import train_uce4_chunked as uce


def report_memory(label):
    with open("/proc/self/status") as f:
        fields = {}
        for line in f:
            if line.startswith(("VmRSS:", "VmHWM:")):
                key, value = line.split(":", 1)
                fields[key] = value.strip()

    print(
        f"{label}: current={fields.get('VmRSS')} "
        f"peak={fields.get('VmHWM')}",
        flush=True,
    )


args = SimpleNamespace(
    manifest="training/uce_training_files.txt",
    max_cells=500000,
    num_datasets=249,
    seed=42,
    expression_source="auto",
)

start = time.time()

print("Building 500K dataset...", flush=True)
gene_map, md = uce.gene_map_and_metadata()

lf_indices = np.load(
    "late_fusion_experiment/matched_token_indices.npy"
)
matched = set(map(int, lf_indices))

dataset = uce.build_dataset(args, gene_map, md, matched)
report_memory("After initialization")

sampler = uce.ChunkBatchSampler(
    dataset, batch_size=12, chunk_size=1000, seed=42
)

loader = DataLoader(
    dataset,
    batch_sampler=sampler,
    num_workers=0,
    collate_fn=uce.collate,
)

print("Starting actual chunked batch reading...", flush=True)

for step, batch in enumerate(loader, start=1):
    if step % 250 == 0:
        report_memory(f"Batch {step}")

    if step >= 3000:
        break

report_memory("Final")
print(f"SUCCESS: Read {step} real batches", flush=True)
print(f"Elapsed seconds: {time.time()-start:.1f}", flush=True)
