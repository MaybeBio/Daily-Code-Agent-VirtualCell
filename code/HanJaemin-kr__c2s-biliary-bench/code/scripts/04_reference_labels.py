"""Add marker-based reference labels to a dataset without author labels.

Writes the labelled .h5ad and a table with one row per cluster showing the
marker scores behind each label, so the labelling can be checked by eye.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad

from c2s_biliary import reference


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data/gse201425.h5ad"))
    parser.add_argument("--out", type=Path, default=Path("data/gse201425_labelled.h5ad"))
    parser.add_argument("--table", type=Path, default=Path("results/gse201425_clusters.csv"))
    parser.add_argument("--resolution", type=float, default=1.0)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    adata = ad.read_h5ad(args.data)
    print(f"{adata.n_obs} cells before filtering")
    labelled, table = reference.add_reference_labels(adata, args.resolution, args.seed)
    print(f"{labelled.n_obs} cells after filtering, {len(table)} clusters")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.table.parent.mkdir(parents=True, exist_ok=True)
    labelled.write_h5ad(args.out)
    table.to_csv(args.table)

    print()
    print(table[["cells", "label", "best_signature", "best_score", "margin"]].to_string())
    print()
    counts = labelled.obs.groupby(["cancer_type", "cell_type"], observed=True).size()
    print(counts.unstack(fill_value=0).to_string())
    print(f"\nWrote {args.out} and {args.table}")


if __name__ == "__main__":
    main()
