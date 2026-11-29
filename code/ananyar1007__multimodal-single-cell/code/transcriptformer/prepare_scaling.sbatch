#!/bin/bash
#SBATCH --job-name=tf_prepare_scaling
#SBATCH --partition=mit_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=prepare_scaling_%j.out
#SBATCH --error=prepare_scaling_%j.err

set -euo pipefail
cd /orcd/scratch/orcd/008/anishar/tf_sapiens_pilot
source /orcd/software/core/001/pkg/miniforge/26.7.2-0/etc/profile.d/conda.sh
conda activate /home/anishar/.conda/envs/transcriptformer

python -u - <<'PY'
from pathlib import Path
import json
import h5py
import numpy as np

root = Path("/orcd/scratch/orcd/008/anishar/tf_sapiens_data")
out = Path("scaling_manifests")
out.mkdir(exist_ok=True)

excluded = {
    "3966ba97-beb8-4d0b-9954-d3775cd2cd61",
    "a19d1667-a7b5-4556-9e5f-f9bfa690c0f1",
}

rng = np.random.default_rng(42)
eligible = []

def values(group, name):
    obj = group[name]
    if isinstance(obj, h5py.Group):
        categories = obj["categories"][:]
        codes = obj["codes"][:]
        return categories, codes
    data = obj[:]
    return None, data

for path in sorted(root.glob("**/full.h5ad")):
    if path.parent.name in excluded:
        continue

    with h5py.File(path, "r") as f:
        obs = f["obs"]
        primary_categories, primary = values(obs, "is_primary_data")
        assay_categories, assay = values(obs, "assay_ontology_term_id")

        if primary_categories is not None:
            primary = primary_categories[primary]

        primary = np.asarray(primary).astype(bool)

        if assay_categories is not None:
            assay_values = assay_categories[assay]
        else:
            assay_values = assay

        assay_values = np.asarray(assay_values).astype(str)

        # Exclude explicitly identified spatial assays.
        spatial_terms = {
            "EFO:0010961",  # Visium Spatial Gene Expression
        }
        keep = primary & ~np.isin(assay_values, list(spatial_terms))

        rows = np.flatnonzero(keep)
        if len(rows):
            selected = np.column_stack((
                np.full(len(rows), len(eligible), dtype=np.int64),
                rows
            ))
            eligible.append((str(path), rows))

        print(f"{path.parent.name}: {len(rows):,} candidate cells", flush=True)

total = sum(len(rows) for _, rows in eligible)
print(f"Total candidate cells: {total:,}", flush=True)

if total < 510000:
    raise RuntimeError("Fewer than 510,000 candidate cells")

# Sample without constructing a list of every cell tuple.
chosen = rng.choice(total, size=510000, replace=False)
offsets = np.cumsum([0] + [len(rows) for _, rows in eligible])
dataset_indices = np.searchsorted(offsets[1:], chosen, side="right")

records = []
for index, dataset_index in zip(chosen, dataset_indices):
    path, rows = eligible[int(dataset_index)]
    row = int(rows[int(index - offsets[dataset_index])])
    records.append([path, row])

validation = records[:10000]
training = records[10000:]

for size in (10000, 100000, 500000):
    filename = out / f"cells_{size}.json"
    with filename.open("w") as f:
        json.dump({
            "seed": 42,
            "training_size": size,
            "training": training[:size],
            "validation": validation
        }, f)
    print(f"Created {filename}", flush=True)
PY
