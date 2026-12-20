"""Convert per-cell-line BulkFormer .npz files to the format expected by load_gnn_bulk.

Input format:  embeddings (n_samples, n_genes, emb_dim), samples, genes
Output format: {gene_symbol: (emb_dim,)} per key — averaged across samples

Run: python scripts/convert_bulkformer_npz.py
"""

import numpy as np
from pathlib import Path

CELL_LINES = ["A549", "K562", "MCF7"]
INPUT_DIR = Path("datasets/bulk_models/bulkformer_cell_line_features/by_cell_line")
OUTPUT_DIR = Path("datasets/bulk_models/bulkformer_weights/by_cell_line")

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

for cl in CELL_LINES:
    input_path = INPUT_DIR / f"{cl}_gene_embeddings.npz"
    output_path = OUTPUT_DIR / f"{cl}_gene_embeddings.npz"

    print(f"Processing {cl}...")
    obj = np.load(input_path, allow_pickle=False)

    embeddings = obj["embeddings"]  # (n_samples, n_genes, emb_dim)
    genes = obj["genes"]  # (n_genes,)
    samples = obj["samples"]  # (n_samples,)

    print(
        f"  Raw shape: {embeddings.shape}, samples={samples.shape}, genes={genes.shape}"
    )

    # Average across samples → (n_genes, emb_dim)
    avg_embeddings = embeddings.mean(axis=0).astype(np.float32)
    print(f"  Averaged shape: {avg_embeddings.shape}")

    # Build gene→vector dict and save as .npz
    save_dict = {
        gene.strip().lower(): avg_embeddings[i] for i, gene in enumerate(genes)
    }
    np.savez(output_path, **save_dict)
    print(f"  Saved {len(save_dict)} genes to {output_path}")

print("\nDone. Files are now compatible with _load_bulkformer_embeddings.")
