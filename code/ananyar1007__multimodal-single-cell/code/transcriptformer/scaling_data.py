"""Shared dataset utilities for TF-Sapiens scaling experiments."""

from pathlib import Path

import h5py


DATA_ROOT = Path("/orcd/scratch/orcd/008/anishar/tf_sapiens_data")


def discover_datasets(root=DATA_ROOT):
    """Find readable CELLxGENE H5AD files without loading expression matrices."""
    datasets = []

    for path in sorted(Path(root).glob("**/full.h5ad")):
        try:
            with h5py.File(path, "r") as f:
                n_cells = f["obs"].shape[0] if hasattr(f["obs"], "shape") else len(
                    f["obs"][f["obs"].attrs["_index"]]
                )
                n_genes = len(f["var"][f["var"].attrs["_index"]])

            datasets.append({
                "dataset_id": path.parent.name,
                "path": str(path),
                "n_cells": n_cells,
                "n_genes": n_genes,
            })
        except (OSError, KeyError, ValueError) as exc:
            print(f"Skipping {path.parent.name}: {exc}", flush=True)

    return datasets


if __name__ == "__main__":
    datasets = discover_datasets()
    print(f"Readable datasets: {len(datasets)}")
    print(f"Total cells: {sum(d['n_cells'] for d in datasets):,}")
