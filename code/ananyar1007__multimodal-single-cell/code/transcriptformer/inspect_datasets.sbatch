#!/bin/bash
#SBATCH --job-name=tf_data_check
#SBATCH --partition=mit_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data_check_%j.out
#SBATCH --error=data_check_%j.err

set -e
cd /orcd/scratch/orcd/008/anishar/tf_sapiens_pilot
source /orcd/software/core/001/pkg/miniforge/26.7.2-0/etc/profile.d/conda.sh
conda activate /home/anishar/.conda/envs/transcriptformer

python -u - <<'PY'
from pathlib import Path
import h5py

root = Path("/orcd/scratch/orcd/008/anishar/tf_sapiens_data")
excluded = {
    "3966ba97-beb8-4d0b-9954-d3775cd2cd61",
    "a19d1667-a7b5-4556-9e5f-f9bfa690c0f1",
}

for p in sorted(root.glob("**/full.h5ad")):
    if p.parent.name in excluded:
        continue
    try:
        with h5py.File(p, "r") as f:
            obs = f["obs"]
            n = len(obs[obs.attrs["_index"]])
            columns = set(obs.keys())
            print(
                f"{p.parent.name}: cells={n}, "
                f"primary={'is_primary_data' in columns}, "
                f"assay={'assay_ontology_term_id' in columns}, "
                f"raw={'raw' in f}",
                flush=True,
            )
    except Exception as e:
        print(f"ERROR {p.parent.name}: {e}", flush=True)
PY
