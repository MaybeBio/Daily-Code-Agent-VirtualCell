"""Test full-scale data access before GPU training."""

import json
import time
import resource
from pathlib import Path

import torch

from train_scaling import CellLoader, load_embeddings

start = time.monotonic()

path = Path("scaling_manifests/qc_cells_500000.json")

with path.open() as f:
    manifest = json.load(f)

training = manifest["training"]
validation = manifest["validation"]

assert len(training) == 500000
assert len(validation) == 10000

train_set = {tuple(record) for record in training}
val_set = {tuple(record) for record in validation}

assert len(train_set) == 500000
assert len(val_set) == 10000
assert not train_set.intersection(val_set)

vocab, matrix = load_embeddings("esm")
del matrix

loader = CellLoader(vocab)
device = torch.device("cpu")

# Group records by dataset and chunk for efficient reading.
records = sorted(
    training + validation,
    key=lambda record: (
        record[0],
        int(record[1]) // 1000,
        int(record[1])
    )
)

print("Total cells:", len(records), flush=True)

try:
    for i, record in enumerate(records, start=1):
        batch = loader.make_batch(record, device)

        if i % 10000 == 0:
            elapsed = time.monotonic() - start
            memory = resource.getrusage(
                resource.RUSAGE_SELF
            ).ru_maxrss / 1024**2

            print(
                f"Checked {i}/{len(records)} cells | "
                f"{i/elapsed:.2f} cells/sec | "
                f"Peak RAM: {memory:.2f} GB",
                flush=True
            )
finally:
    for data, *_ in loader.datasets.values():
        data.file.close()

print("PREFLIGHT PASSED", flush=True)
print("Total seconds:", time.monotonic() - start)
