#!/bin/bash
#SBATCH --job-name=tf_qc_scaling
#SBATCH --partition=mit_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=qc_scaling_%j.out
#SBATCH --error=qc_scaling_%j.err

set -euo pipefail

cd /orcd/scratch/orcd/008/anishar/tf_sapiens_pilot

source /orcd/software/core/001/pkg/miniforge/26.7.2-0/etc/profile.d/conda.sh
conda activate /home/anishar/.conda/envs/transcriptformer

python -u - <<'PY'
import json
from pathlib import Path
from collections import defaultdict, Counter

import h5py
import numpy as np
import anndata as ad

from train_scaling import load_embeddings

ROOT = Path("/orcd/scratch/orcd/008/anishar/tf_sapiens_data")
OUT = Path("scaling_manifests")

rng = np.random.default_rng(42)

excluded = {
    "3966ba97-beb8-4d0b-9954-d3775cd2cd61",
    "a19d1667-a7b5-4556-9e5f-f9bfa690c0f1",
}

# Use the exact shared vocabulary from the training script.
vocab, matrix = load_embeddings("esm")
del matrix

with (OUT / "cells_500000.json").open() as f:
    manifest = json.load(f)

validation = manifest["validation"]
training = manifest["training"]

records = validation + training

# Track QC outcomes.
stats = Counter()


def check_records(records):
    """Check cells using the same criteria as the trainer."""

    grouped = defaultdict(list)

    for index, (path, row) in enumerate(records):
        grouped[path].append((index, row))

    passed = np.zeros(len(records), dtype=bool)

    # Group by dataset to reduce random disk access.
    for path, entries in grouped.items():

        data = ad.read_h5ad(path, backed="r")

        try:
            source = data.raw if data.raw is not None else data

            mask = np.array([
                gene in vocab for gene in source.var_names
            ], dtype=bool)

            for index, row_index in sorted(
                entries, key=lambda x: x[1]
            ):
                row = source.X[int(row_index), :]

                if hasattr(row, "toarray"):
                    counts = row.toarray().ravel()
                else:
                    counts = np.asarray(row).ravel()

                stats["checked"] += 1

                if not np.all(np.isfinite(counts)):
                    stats["nonfinite"] += 1

                elif np.any(counts < 0):
                    stats["negative"] += 1

                elif not np.allclose(
                    counts, np.rint(counts),
                    rtol=0, atol=1e-5
                ):
                    stats["noninteger"] += 1

                elif np.count_nonzero(counts[mask] > 0) < 200:
                    stats["insufficient_genes"] += 1

                else:
                    passed[index] = True
                    stats["passed"] += 1

                if stats["checked"] % 10000 == 0:
                    print(dict(stats), flush=True)

        finally:
            data.file.close()

        print(
            "Finished dataset:",
            Path(path).parent.name,
            flush=True
        )

    # Preserve the original randomized ordering.
    return [
        record for record, valid in zip(records, passed)
        if valid
    ]


print("Checking original candidate manifests", flush=True)

valid = check_records(records)

original_validation = {
    tuple(record) for record in validation
}

qc_validation = [
    record for record in valid
    if tuple(record) in original_validation
]

qc_training = [
    record for record in valid
    if tuple(record) not in original_validation
]

print("Valid training cells:", len(qc_training))
print("Valid validation cells:", len(qc_validation))


def values(group, name):
    """Read ordinary or categorical H5AD metadata."""

    obj = group[name]

    if isinstance(obj, h5py.Group):
        categories = obj["categories"][:]
        codes = obj["codes"][:]
        return categories, codes

    return None, obj[:]


# Find replacement candidates if any original cells fail QC.
needed = (
    500000 - len(qc_training)
    + 10000 - len(qc_validation)
)

if needed > 0:

    print("Replacement cells needed:", needed, flush=True)

    used = defaultdict(set)

    for path, row in records:
        used[path].add(row)

    reserve = []

    for path in sorted(ROOT.glob("**/full.h5ad")):

        if path.parent.name in excluded:
            continue

        with h5py.File(path, "r") as f:

            obs = f["obs"]

            primary_categories, primary = values(
                obs, "is_primary_data"
            )

            assay_categories, assay = values(
                obs, "assay_ontology_term_id"
            )

            if primary_categories is not None:
                primary = primary_categories[primary]

            primary = np.asarray(primary).astype(bool)

            if assay_categories is not None:
                assay = assay_categories[assay]

            assay = np.asarray(assay).astype(str)

            keep = primary & ~np.isin(
                assay, ["EFO:0010961"]
            )

            for row in np.flatnonzero(keep):

                if int(row) not in used[str(path)]:
                    reserve.append([str(path), int(row)])

    print("Reserve candidates:", len(reserve), flush=True)

    order = rng.permutation(len(reserve))
    cursor = 0

    while needed > 0 and cursor < len(order):

        # Oversample replacements to account for QC failures.
        batch_size = max(10000, needed * 2)

        indices = order[cursor:cursor + batch_size]
        cursor += len(indices)

        candidates = [
            reserve[int(index)] for index in indices
        ]

        replacements = check_records(candidates)

        # Restore the held-out validation set first.
        val_needed = 10000 - len(qc_validation)

        qc_validation.extend(replacements[:val_needed])

        train_needed = 500000 - len(qc_training)

        qc_training.extend(
            replacements[val_needed:val_needed + train_needed]
        )

        needed = (
            500000 - len(qc_training)
            + 10000 - len(qc_validation)
        )

        print("Remaining replacements:", needed, flush=True)


# Verify exact sizes and absence of duplicate or overlapping cells.
assert len(qc_training) == 500000
assert len(qc_validation) == 10000

train_set = set(map(tuple, qc_training))
val_set = set(map(tuple, qc_validation))

assert len(train_set) == 500000
assert len(val_set) == 10000
assert train_set.isdisjoint(val_set)

# Save nested QC-validated training subsets.
for size in (10000, 100000, 500000):

    filename = OUT / f"qc_cells_{size}.json"

    with filename.open("w") as f:
        json.dump({
            "seed": 42,
            "training_size": size,
            "training": qc_training[:size],
            "validation": qc_validation,
        }, f)

    print("Created", filename, flush=True)

with (OUT / "qc_summary.json").open("w") as f:
    json.dump(dict(stats), f, indent=2)

print("Final QC statistics:", dict(stats), flush=True)
print("SCALING QC FINISHED", flush=True)

PY
