"""Export unique perturbations, targets, and perturbation→target mapping as JSON.

Run: python scripts/export_sciplex_drugs.py
"""

import json
import scanpy as sc
import pandas as pd


# ── Path ───────────────────────────────────────────────────────────────
PROCESSED_PATH = "path/to/sciplex3_processed.h5ad"
OUTPUT_PATH = "path/to/sciplex_drugs.json"


def main():
    print("Loading processed SciPlex3...")
    adata = sc.read_h5ad(PROCESSED_PATH)

    # Perturbation → target mapping with cell counts
    mapping = {}
    for pert in sorted(adata.obs["perturbation"].unique()):
        mask = adata.obs["perturbation"] == pert
        target = adata.obs.loc[mask, "target"].iloc[0]
        n_cells = int(mask.sum())
        mapping[pert] = {
            "target": target,
            "n_cells": n_cells,
        }

    output = {
        "n_perturbations": len(mapping),
        "n_cell_lines": adata.obs["cell_line"].nunique(),
        "cell_lines": sorted(adata.obs["cell_line"].unique().tolist()),
        "perturbations": mapping,
    }

    with open(OUTPUT_PATH, "w") as f:
        json.dump(output, f, indent=2)

    print(f"Saved {len(mapping)} perturbations to:\n  {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
