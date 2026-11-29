"""Build deterministic cell-selection manifests for TF-Sapiens scaling."""

import json
from pathlib import Path

import h5py
import numpy as np

from scaling_data import DATA_ROOT

SEED = 42
TARGETS = (10000, 100000, 500000)
VALIDATION_SIZE = 10000

EXCLUDE = {
    "3966ba97-beb8-4d0b-9954-d3775cd2cd61",
    "a19d1667-a7b5-4556-9e5f-f9bfa690c0f1",
}


def main():
    rng = np.random.default_rng(SEED)
    datasets = []

    for path in sorted(DATA_ROOT.glob("**/full.h5ad")):
        dataset_id = path.parent.name
        if dataset_id in EXCLUDE:
            continue

        with h5py.File(path, "r") as f:
            index_name = f["obs"].attrs["_index"]
            n_cells = len(f["obs"][index_name])

        datasets.append((dataset_id, str(path), n_cells))

    # Construct a deterministic ordering across all datasets.
    # Each (dataset, row) pair uniquely identifies a source observation.
    all_cells = [
        (dataset_id, path, row)
        for dataset_id, path, n_cells in datasets
        for row in range(n_cells)
    ]

    rng.shuffle(all_cells)

    required = max(TARGETS) + VALIDATION_SIZE
    if len(all_cells) < required:
        raise RuntimeError("Not enough cells for requested experiments")

    validation = all_cells[:VALIDATION_SIZE]
    training = all_cells[VALIDATION_SIZE:]

    output = Path("scaling_manifests")
    output.mkdir(exist_ok=True)

    for size in TARGETS:
        manifest = {
            "seed": SEED,
            "training_size": size,
            "training": training[:size],
            "validation": validation,
        }

        destination = output / f"cells_{size}.json"
        with destination.open("w") as f:
            json.dump(manifest, f)

        print(f"Created {destination}")


if __name__ == "__main__":
    main()
