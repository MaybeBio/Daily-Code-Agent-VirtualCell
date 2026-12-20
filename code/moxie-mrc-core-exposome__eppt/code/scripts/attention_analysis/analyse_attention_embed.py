"""Stage 1: Compute scGPT embeddings on GPU and save to disk.

Run this on the GPU server, then transfer the output file to your Mac.
The main analyse_attention.py script loads it via --scgpt-embeddings.

Run: python scripts/analyse_attention_embed.py
      python scripts/analyse_attention_embed.py --max-cells 5000
"""

import argparse
import gc
import json
import os
import sys

import numpy as np
import scanpy as sc
import torch

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from eppt.sc_model.gen_embeddings import ModelConfig, scGPTmodel
from eppt.utils import compute_lfc_targets


# ── Defaults ─────────────────────────────────────────────────────────
H5AD_PATH = "path/to/sciplex3_processed.h5ad"
GENELIST_DIR = "datasets/ctd_genelists_renamed"
SPLIT_JSON = "datasets/sciplex_drug_split.json"


def main():
    parser = argparse.ArgumentParser(description="Compute scGPT embeddings (GPU stage)")
    parser.add_argument("--h5ad", default=H5AD_PATH)
    parser.add_argument("--genelist-dir", default=GENELIST_DIR)
    parser.add_argument("--split-json", default=SPLIT_JSON)
    parser.add_argument("--output", default="attention_analysis/scgpt_embeddings.pt")
    parser.add_argument("--batch-size", type=int, default=1)
    parser.add_argument(
        "--max-cells",
        type=int,
        default=5000,
        help="Subsample cells (0 = use all).",
    )
    args = parser.parse_args()

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}")

    # ── 1. Load data ─────────────────────────────────────────────────
    print("\n[1/3] Loading data...")
    adata = sc.read_h5ad(args.h5ad)
    print(f"  Full shape: {adata.shape}")

    scgpt_h5ad = args.h5ad
    adata_sub_idx = None
    if args.max_cells > 0 and adata.shape[0] > args.max_cells:
        rng_sub = np.random.default_rng(42)
        idx = []
        for cl in adata.obs["cell_line"].dropna().unique():
            for drug in adata.obs["perturbation"].unique():
                mask = (adata.obs["cell_line"] == cl) & (
                    adata.obs["perturbation"] == drug
                )
                available = np.where(mask)[0]
                if len(available) > 0:
                    n = max(1, int(len(available) * args.max_cells / adata.shape[0]))
                    n = min(n, len(available))
                    idx.extend(rng_sub.choice(available, n, replace=False))
        adata_sub_idx = np.array(sorted(idx))
        tmp_h5ad = os.path.join(os.path.dirname(args.output), "_tmp_subsampled.h5ad")
        adata[adata_sub_idx].copy().write_h5ad(tmp_h5ad)
        scgpt_h5ad = tmp_h5ad
        print(f"  Subsampled to {len(adata_sub_idx)} cells")
    else:
        print(f"  Using all {adata.shape[0]} cells")

    # ── 2. Run scGPT ─────────────────────────────────────────────────
    print(f"\n[2/3] Computing scGPT embeddings (batch_size={args.batch_size})...")
    sc_config = ModelConfig(anndata_path=scgpt_h5ad, cell_batch_size=args.batch_size)
    sc_model = scGPTmodel(sc_config)
    sc_embeddings, embedding_dim, _ = sc_model.run_model()
    print(f"  Embeddings: {sc_embeddings.shape}")
    del sc_model
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()

    # ── 3. Save ──────────────────────────────────────────────────────
    print(f"\n[3/3] Saving to {args.output}...")

    # Reconstruct gene names (same logic as analyse_attention.py)
    import csv

    with open(args.split_json) as f:
        split = json.load(f)
    all_drugs = split["all_active_drugs"]

    all_genes = set()
    for f_name in os.listdir(args.genelist_dir):
        if not f_name.endswith("_genelist.csv"):
            continue
        with open(os.path.join(args.genelist_dir, f_name)) as fh:
            for row in csv.DictReader(fh):
                gene = row.get("Gene Symbol", "").strip()
                if gene:
                    all_genes.add(gene)
    gene_names = sorted(gene.lower() for gene in all_genes)

    # Aligned adata obs for downstream analysis
    if adata_sub_idx is not None:
        adata_aligned = adata[adata_sub_idx].copy()
        del adata
        gc.collect()
        # Clean up temp file
        tmp_path = os.path.join(os.path.dirname(args.output), "_tmp_subsampled.h5ad")
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
    else:
        adata_aligned = adata
        del adata
        gc.collect()

    # Compute LFC targets for ablation test in analyse_attention.py
    print("  Computing LFC targets...")
    cell_y_lfc = compute_lfc_targets(
        adata=adata_aligned,
        condition_col="perturbation",
        control_value="control",
        perturbed_value=list(all_drugs),
        sample_col="plate",
        celltype_col="cell_line",
    )
    print(f"  LFC targets: {cell_y_lfc.shape}")

    # Extract metadata before freeing adata
    save_n_genes = adata_aligned.n_vars
    save_cell_line = adata_aligned.obs["cell_line"].values
    save_perturbation = adata_aligned.obs["perturbation"].values
    del adata_aligned
    gc.collect()

    torch.save(
        {
            "sc_embeddings": sc_embeddings,  # [n_cells, embedding_dim]
            "embedding_dim": embedding_dim,
            "n_genes": save_n_genes,
            "gene_names": np.array(gene_names),
            "cell_line": save_cell_line,
            "perturbation": save_perturbation,
            "cell_y_lfc": cell_y_lfc,  # [n_cells, n_genes] real LFC targets
        },
        args.output,
    )
    size_mb = os.path.getsize(args.output) / 1e6
    print(f"  Saved {size_mb:.0f} MB")
    print(f"\nDone. Copy {args.output} to your Mac and run:")
    print(f"  python scripts/analyse_attention.py --scgpt-embeddings {args.output}")


if __name__ == "__main__":
    main()
