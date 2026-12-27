"""Prepare one dataset for UCE.

This runs UCE's own preprocessing. (The ORA background genes are written by
the embedding jobs, from the genes they actually embed; see get_token_embds.py.)

Run once per dataset, before any embedding generation job (CPU only). Steps:
  1. Write UCE's input .h5ad: raw counts, gene symbols as gene names (UCE looks
     genes up by symbol), each gene's Ensembl id kept in var["ensembl_id"], and
     each cell's condition in obs["condition"].
  2. Run UCE's AnndataProcessor on it, exactly as UCE's eval_single_anndata.py
     does (preprocess_anndata, then generate_idxs). This keeps only genes with an
     ESM2 protein embedding, saves the counts, and saves each gene's token
     number, chromosome and genome position.
  3. Write prepare_params.json last, as the "finished" marker the submit script
     checks.

Must run from inside the UCE checkout with it on PYTHONPATH; see uce_common.py.

Usage:
  python -m token_embedding.uce.prepare \\
      --input_h5ad      /path/to/kang_2018_for_geneformer.h5ad \\
      --gene_symbol_col gene_symbol \\
      --condition_key   label \\
      --dataset_name    kang_2018 \\
      --uce_dir         /path/to/UCE \\
      --output_dir      /path/to/uce_prepared/kang_2018
"""

import argparse
import json
import shutil
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from accelerate import Accelerator

# isort: split
# UCE's own modules, from the UCE checkout on PYTHONPATH (not packages of ours).
import evaluate as uce_evaluate

from token_embedding.uce.uce_common import build_uce_args


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Prepare one dataset for UCE.")
    parser.add_argument(
        "--input_h5ad",
        required=True,
        help="Raw-count .h5ad, one row per cell.",
    )
    parser.add_argument(
        "--gene_symbol_col", required=True, help="var column holding gene symbols."
    )
    parser.add_argument(
        "--condition_key",
        required=True,
        help="obs column storinng each cell's condition label.",
    )
    parser.add_argument(
        "--dataset_name",
        required=True,
        help="Name for UCE's prepared files, e.g. 'kang_2018'.",
    )
    parser.add_argument(
        "--uce_dir",
        required=True,
        help="Folder storing UCE model. See envs/uce/fetch_uce.sh.",
    )
    parser.add_argument(
        "--output_dir", required=True, help="Folder for UCE's prepared files."
    )
    return parser


def all_counts_are_integers(counts) -> bool:
    """True if every count is a whole number. UCE expects raw counts."""
    values = counts.data if sp.issparse(counts) else np.asarray(counts)
    return bool(np.all(values == np.round(values)))


def keep_one_gene_per_symbol(adata: ad.AnnData, gene_symbol_col: str) -> ad.AnnData:
    """Keep one gene per symbol: the first by sorted Ensembl id.

    UCE looks genes up by upper-cased symbol, so two Ensembl genes with the same
    symbol would get the same token, and nothing could tell their rows apart.
    Which one to keep is arbitrary -- they are different genes -- so this uses
    the same rule as the scGPT preprocessing notebook
    (code/notebooks/k562_essential/scgpt_preprocessing.ipynb): the first by
    sorted Ensembl id.
    """
    upper_symbols = adata.var[gene_symbol_col].astype(str).str.upper()
    duplicated = upper_symbols.duplicated(keep=False)
    for symbol in sorted(upper_symbols[duplicated].unique()):
        ensembl_ids = sorted(adata.var_names[upper_symbols == symbol])
        print(
            f"  symbol {symbol} is on {len(ensembl_ids)} genes {ensembl_ids}; keeping {ensembl_ids[0]}",
            flush=True,
        )

    kept_ensembl_ids = (
        pd.Series(adata.var_names, index=upper_symbols.to_numpy())
        .sort_values()
        .groupby(level=0)
        .first()
    )
    return adata[:, adata.var_names.isin(kept_ensembl_ids)].copy()


def write_uce_input(args, uce_input_path: Path) -> int:
    """Write the .h5ad UCE preprocesses. Returns the number of cells."""
    adata = ad.read_h5ad(args.input_h5ad)
    if not all_counts_are_integers(adata.X):
        raise ValueError(
            f"{args.input_h5ad} holds non-integer values; UCE needs raw counts."
        )

    adata = keep_one_gene_per_symbol(adata, args.gene_symbol_col)

    uce_input = ad.AnnData(
        X=adata.X,
        obs=pd.DataFrame(
            {"condition": adata.obs[args.condition_key].astype(str).to_numpy()},
            index=adata.obs_names,
        ),
        var=pd.DataFrame(
            {"ensembl_id": adata.var_names.to_numpy()},
            index=adata.var[args.gene_symbol_col].astype(str).to_numpy(),
        ),
    )
    uce_input_path.parent.mkdir(parents=True, exist_ok=True)
    uce_input.write_h5ad(uce_input_path)
    print(
        f"Before UCE preprocessing: {uce_input.n_obs:,} cells x {uce_input.n_vars:,} genes -> {uce_input_path}",
        flush=True,
    )
    return uce_input.n_obs


def cleanup_prev_runs(params_path: Path, uce_files_dir: Path) -> None:
    """Delete files from earlier prepare run of this dataset.

    - params_path (prepare_params.json): written last, so its existence tells
      submit_pipeline that prepare finished. Removing it first means a run that
      fails partway leaves no file saying prepare is done.
    - uce_files_dir: the folder UCE writes all its own files into. UCE's
      generate_idxs() reuses its files whenever they exist, so the folder is
      emptied to make UCE remake them from the new input. Nothing of ours is in
      it (see build_uce_args for the layout).
    """
    params_path.unlink(missing_ok=True)
    if uce_files_dir.exists():
        shutil.rmtree(uce_files_dir)
    uce_files_dir.mkdir(parents=True)


def main() -> None:
    args = build_arg_parser().parse_args()
    output_dir = Path(args.output_dir)
    params_path = output_dir / "prepare_params.json"
    uce_args = build_uce_args(Path(args.uce_dir), output_dir, args.dataset_name)

    cleanup_prev_runs(params_path, uce_files_dir=Path(uce_args.dir))

    n_cells = write_uce_input(args, Path(uce_args.adata_path))

    # UCE's AnndataProcessor.
    processor = uce_evaluate.AnndataProcessor(uce_args, Accelerator(cpu=True))
    processor.preprocess_anndata()
    processor.generate_idxs()

    params_path.write_text(
        json.dumps(
            {
                "input_h5ad": args.input_h5ad,
                "gene_symbol_col": args.gene_symbol_col,
                "condition_key": args.condition_key,
                "n_cells": n_cells,
                # Where UCE put its prepared files (its own names), so the
                # embedding jobs can read them without rebuilding UCE's naming.
                "uce_files": {
                    "name": processor.name,
                    "pe_idx_path": processor.pe_idx_path,
                    "chroms_path": processor.chroms_path,
                    "starts_path": processor.starts_path,
                    "shapes_dict_path": processor.shapes_dict_path,
                    "proc_h5_path": processor.proc_h5_path,
                },
            },
            indent=2,
        )
    )
    print(f"Done. Prepared files in {output_dir}", flush=True)


if __name__ == "__main__":
    main()
