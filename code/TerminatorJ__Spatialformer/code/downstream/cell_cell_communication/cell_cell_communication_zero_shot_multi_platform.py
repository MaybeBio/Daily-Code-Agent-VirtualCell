"""Cell-cell co-localisation prediction on a new slide (zero-shot or fine-tuned).

Pairs of cells closer than ``--radius`` are positives; the same number of
distant pairs are sampled as negatives (``GetPairs``). The script evaluates
the pretrained model (``--fine_tune_mode zero_shot``) or fine-tunes it
(``probe`` / ``lora`` / ``full_tune``) and reports accuracy, recall,
specificity, precision, F1 and AUC.

Example (Vizgen MERFISH lung cancer, LoRA)::

    python cell_cell_communication_zero_shot_multi_platform.py \\
        --fine_tune_mode lora --rank 64 --lora_alpha 128 --radius 30 \\
        --cell_by_gene_path HumanLungCancerPatient1_cell_by_gene.csv \\
        --cell_meta_path HumanLungCancerPatient1_cell_metadata.csv \\
        --sample_name MERFISH_Lung --tissue Lung --condition Disease \\
        --checkpoint pair_input_checkpoint_5k --max_cells 10000

The input matrix may be a 10x ``cell_feature_matrix.h5`` (with
``cells.parquet`` metadata) or a Vizgen ``cell_by_gene.csv`` (with
``cell_metadata.csv``). The public datasets used in the paper are available
from https://www.10xgenomics.com/datasets and
https://vizgen.com/data-release-program/.
"""
import argparse
import os

import numpy as np
import pandas as pd
import scanpy as sc

import spatialformer as sp
from spatialformer.checkpoint import load_config
from spatialformer.finetune import FineTune
from spatialformer.utils import GetPairs, get_adj


def load_slide(cell_by_gene_path, cell_meta_path, max_cells, seed=42):
    """Load a count matrix and its cell metadata into an AnnData with ``obsm['spatial']``."""
    if cell_by_gene_path.endswith(".h5"):
        adata = sc.read_10x_h5(cell_by_gene_path)
    elif cell_by_gene_path.endswith(".csv"):
        adata = sc.read_csv(cell_by_gene_path, first_column_names=True)
    else:
        raise ValueError("cell_by_gene_path must be a 10x .h5 or a cell-by-gene .csv file")
    adata.var_names_make_unique()

    if cell_meta_path.endswith(".parquet"):
        cell_meta = pd.read_parquet(cell_meta_path)
        spatial_cols = ["x_centroid", "y_centroid"]
    elif cell_meta_path.endswith(".csv"):
        cell_meta = pd.read_csv(cell_meta_path, index_col=0)
        spatial_cols = ["center_x", "center_y"]
    else:
        raise ValueError("cell_meta_path must be a .parquet or .csv file")
    if len(cell_meta) != adata.n_obs:
        raise ValueError(f"Metadata has {len(cell_meta)} rows but the matrix has {adata.n_obs} cells")

    rng = np.random.default_rng(seed)
    if max_cells and max_cells < adata.n_obs:
        keep = np.sort(rng.choice(adata.n_obs, size=max_cells, replace=False))
        adata = adata[keep].copy()
        cell_meta = cell_meta.iloc[keep]
    adata.obsm["spatial"] = cell_meta[spatial_cols].to_numpy()
    adata.var["gene_name"] = adata.var_names
    return adata


def pair_loader(adata, radius, tissue, condition, assay, batch_size, num_workers):
    """Positive/negative cell pairs of a slide as a DataLoader (labels included)."""
    sparse_adj, _ = get_adj(sample_dataset=None, anndata=adata, radius=radius, plot=False, sym=True)
    pairs = GetPairs(sparse_adj, num_workers=num_workers)  # 1:1 negatives to positives
    all_pairs, all_labels = pairs.all_pairs, pairs.all_labels
    print(f"{adata.n_obs} cells -> {all_pairs.shape[0]} pairs ({int(sum(all_labels))} positives)")
    return sp.tl.embed_data(
        adata,
        tissue=tissue,
        condition=condition,
        assay=assay,
        method="gene",
        batch_size=batch_size,
        mode="pair",
        only_loader=True,
        left_cell=adata.obs.index[all_pairs[:, 0]],
        right_cell=adata.obs.index[all_pairs[:, 1]],
        pair_label=all_labels,
        num_workers=num_workers,
    )


def main(cell_by_gene_path, cell_meta_path, radius=30, sample_name="breast_cancer",
         fine_tune_mode="zero_shot", config_path=None, checkpoint=None, tissue="Breast",
         condition="Disease", assay="Xenium", max_cells=100000, batch_size=4, rank=8,
         lora_alpha=16, output_dir="results", num_workers=8, use_wandb=False):
    config = load_config(config_path)
    if checkpoint is not None:
        config["resume_from_local_checkpoint"] = checkpoint
    if not config.get("resume_from_local_checkpoint"):
        raise ValueError("Provide --checkpoint (or set resume_from_local_checkpoint in the config).")
    os.makedirs(output_dir, exist_ok=True)

    adata = load_slide(cell_by_gene_path, cell_meta_path, max_cells)

    # 70 / 15 / 15 random split of the cells
    rng = np.random.default_rng(42)
    indices = rng.permutation(adata.n_obs)
    n_test, n_val = int(adata.n_obs * 0.15), int(adata.n_obs * 0.15)
    adata_test = adata[indices[:n_test]].copy()
    adata_val = adata[indices[n_test:n_test + n_val]].copy()
    adata_train = adata[indices[n_test + n_val:]].copy()
    print(f"Train: {adata_train.n_obs}, Val: {adata_val.n_obs}, Test: {adata_test.n_obs}")

    finetune = FineTune(config=config, sample_name=sample_name, radius=radius,
                        fine_tune_mode=fine_tune_mode, wandb=use_wandb, rank=rank,
                        lora_alpha=lora_alpha, output_dir=output_dir)

    test_loader = pair_loader(adata_test, radius, tissue, condition, assay, batch_size, num_workers)
    if fine_tune_mode != "zero_shot":
        train_loader = pair_loader(adata_train, radius, tissue, condition, assay, batch_size, num_workers)
        val_loader = pair_loader(adata_val, radius, tissue, condition, assay, batch_size, num_workers)
        finetune.train(None, train_loader, val_loader)
    results = finetune.test(test_loader)

    if use_wandb:
        import wandb
        wandb.finish()
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Cell-cell co-localisation: zero-shot evaluation or fine-tuning.')
    parser.add_argument('--fine_tune_mode', type=str, default='zero_shot',
                        choices=['zero_shot', 'probe', 'lora', 'full_tune'],
                        help='Evaluate the pretrained model (zero_shot) or fine-tune it.')
    parser.add_argument('--rank', type=int, default=8, help="LoRA rank (lora mode).")
    parser.add_argument('--lora_alpha', type=int, default=16, help="LoRA alpha (lora mode).")
    parser.add_argument('--radius', type=int, nargs='+', default=[30],
                        help='Distance threshold(s) defining neighbouring (positive) cell pairs.')
    parser.add_argument('--cell_by_gene_path', type=str, required=True,
                        help='10x cell_feature_matrix.h5 or a cell-by-gene .csv (cells x genes).')
    parser.add_argument('--cell_meta_path', type=str, required=True,
                        help='10x cells.parquet (x_centroid/y_centroid) or a .csv (center_x/center_y).')
    parser.add_argument('--sample_name', type=str, default='breast_cancer', help='Name used in output files.')
    parser.add_argument('--checkpoint', type=str, default=None,
                        help='Pretrained (pair-input) or LoRA fine-tuned SpatialFormer checkpoint: released name '
                             '(e.g. pair_input_checkpoint_5k, lora_merfish_lung_10k) or .ckpt path.')
    parser.add_argument('--config_path', type=str, default=None,
                        help="Fine-tuning configuration (default: the packaged _config_fine_tune_probe.json).")
    parser.add_argument('--tissue', type=str, default="Breast", help='Tissue token, e.g. Breast, Lung, Colon.')
    parser.add_argument('--condition', type=str, default="Disease", help='Disease or Healthy.')
    parser.add_argument('--assay', type=str, default="Xenium", help='Xenium, Merfish or CosMx.')
    parser.add_argument('--max_cells', type=int, default=100000, help='Randomly sub-sample this many cells.')
    parser.add_argument('--batch_size', type=int, default=4)
    parser.add_argument('--num_workers', type=int, default=8)
    parser.add_argument('--output_dir', type=str, default="results",
                        help='Directory for checkpoints, predictions and result tables.')
    parser.add_argument('--wandb', action='store_true', help='Log to Weights & Biases.')
    args = parser.parse_args()

    if args.config_path is None:
        args.config_path = os.path.join(os.path.dirname(sp.__file__), "config", "_config_fine_tune_probe.json")

    rows = []
    for r in args.radius:
        print(f"Running {args.fine_tune_mode} for radius {r}")
        results = main(cell_by_gene_path=args.cell_by_gene_path, cell_meta_path=args.cell_meta_path,
                       radius=r, sample_name=args.sample_name, fine_tune_mode=args.fine_tune_mode,
                       config_path=args.config_path, checkpoint=args.checkpoint, tissue=args.tissue,
                       condition=args.condition, assay=args.assay, max_cells=args.max_cells,
                       batch_size=args.batch_size, rank=args.rank, lora_alpha=args.lora_alpha,
                       output_dir=args.output_dir, num_workers=args.num_workers, use_wandb=args.wandb)
        rows.append({**results[0], "radius": r})

    df_results = pd.DataFrame(rows)
    print(df_results)
    os.makedirs(args.output_dir, exist_ok=True)
    out = os.path.join(args.output_dir, f"{args.sample_name}_{args.fine_tune_mode}_{args.max_cells}cells.csv")
    df_results.to_csv(out, index=False)
    print(f"Saved {out}")
