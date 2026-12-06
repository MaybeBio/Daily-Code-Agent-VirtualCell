"""Command line: ``pyscprior simulate --config configs/prior/cellular.yaml --datasets 2 --out sim.h5ad``."""
from __future__ import annotations

import argparse
import sys

import numpy as np

from pyscprior.bank import CELLS, CLASSES, DONORS, generate_bank
from pyscprior.config import load_prior
from pyscprior.tasks import BLOCK, TaskSchedule


def _column(values):
    """Numeric columns stay numeric; text (lane, cell type, categorical metadata) becomes str."""
    values = np.concatenate(values)
    if values.dtype != object:
        return values
    try:
        return values.astype(float)
    except (TypeError, ValueError):
        return values.astype(str)


def simulate(config, datasets, out, first_dataset=0, seed=15113, root_start=31010000):
    """Simulate ``datasets`` datasets (8 donors x 8 cell types x 256 cells each) as in the training stream and write
    their counts with cell type, donor and donor metadata (.h5ad with anndata, else .npz with obs_<column> arrays).

    Datasets follow the parent policy without early-biology retention: 8,192 genes, no wide-gene tail or study-scale
    block, and for datasets 5,000-11,999 of the baseline prior the early flag of the runs with fixed-half retention
    can differ (exact training banks: ``generate_bank(prior, load_run(run).schedule.bank_spec(task_index))``)."""
    from scipy import sparse
    prior = load_prior(config)
    schedule = TaskSchedule(seed=seed, root_start=root_start)
    blocks, columns = [], {}
    for dataset in range(first_dataset, first_dataset + datasets):
        spec = schedule.spec((dataset // 4) * BLOCK + dataset % 4)
        bank = generate_bank(prior, spec)
        counts = np.asarray(bank.counts).reshape(-1, bank.counts.shape[-1])
        cells = counts.shape[0]
        donor, cell_type, _ = np.unravel_index(np.arange(cells), (DONORS, CLASSES, CELLS))
        obs = {"dataset": np.full(cells, dataset), "root": np.full(cells, spec.root),
               "lane": np.full(cells, bank.lane, dtype=object), "donor": donor,
               "cell_type": np.array([f"type_{t}" for t in cell_type], dtype=object),
               "dominant_metadata_field": np.full(cells, bank.registry[spec.dominant_metadata_index]["name"],
                                                  dtype=object)}
        for entry in bank.registry:
            obs[entry["name"]] = bank.public_metadata[donor, entry["index"]]
        if columns and list(obs) != list(columns):
            raise ValueError("datasets of one prior must share their metadata fields")
        for name, values in obs.items():
            columns.setdefault(name, []).append(values)
        blocks.append(sparse.csr_matrix(counts.astype(np.int32)))
        print(f"dataset {dataset}: root {spec.root}, lane {bank.lane}, {cells} cells x {counts.shape[1]} genes",
              file=sys.stderr)
    obs = {name: _column(values) for name, values in columns.items()}
    matrix = sparse.vstack(blocks).tocsr()
    genes = np.array([f"gene_{g:05d}" for g in range(matrix.shape[1])])
    if str(out).endswith(".h5ad"):
        import anndata
        import pandas as pd
        frame = pd.DataFrame(obs, index=[f"cell_{i}" for i in range(matrix.shape[0])])
        anndata.AnnData(X=matrix, obs=frame, var=pd.DataFrame(index=genes)).write_h5ad(out)
    else:
        np.savez_compressed(out, data=matrix.data, indices=matrix.indices, indptr=matrix.indptr,
                            shape=np.asarray(matrix.shape), genes=genes,
                            **{f"obs_{name}": values for name, values in obs.items()})


def main(argv=None):
    parser = argparse.ArgumentParser(prog="pyscprior", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    sim = commands.add_parser("simulate", help="simulate datasets of a prior (parent policy, 8,192 genes)")
    sim.add_argument("--config", required=True, help="prior YAML (configs/prior/*.yaml)")
    sim.add_argument("--datasets", type=int, default=1, help="number of consecutive datasets")
    sim.add_argument("--first-dataset", type=int, default=0, help="dataset index of the training stream")
    sim.add_argument("--seed", type=int, default=15113, help="task-stream seed")
    sim.add_argument("--root-start", type=int, default=31010000, help="root seed of dataset 0")
    sim.add_argument("--out", required=True, help=".h5ad (needs anndata) or .npz")
    args = parser.parse_args(argv)
    if args.command == "simulate":
        simulate(args.config, args.datasets, args.out, args.first_dataset, args.seed, args.root_start)


if __name__ == "__main__":
    main()
