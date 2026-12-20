"""Filter raw CTD interaction CSVs to human-only deduplicated gene lists.

Takes raw CTD export files (with all organisms and interaction types) and
produces clean gene lists matching the format used by GNNBulkEmbedding:
  - Filter to Homo sapiens only
  - Extract unique Gene Symbol values
  - Save as CSV with 'Gene Symbol' column

Run: python scripts/sciplex_etl/filter_ctd_genelists.py
"""

import os
import pandas as pd


# ── Paths ──────────────────────────────────────────────────────────────
RAW_DIR = "path/to/ctd_files"
OUTPUT_DIR = "path/to/ctd_files_filtered"

# GNN gene set for overlap checking (loaded lazily)
GNN_GENES = None


def load_gnn_genes():
    """Load the GNN gene union from STRING + TRRUST embeddings."""
    global GNN_GENES
    if GNN_GENES is not None:
        return GNN_GENES

    import numpy as np

    string_npz = "path/to/final_embeddings.npz"
    trrust_npz = "path/to/final_embeddings.npz"

    genes = set()
    for path in [string_npz, trrust_npz]:
        obj = np.load(path, allow_pickle=False)
        genes.update(k.strip().lower() for k in obj.files)

    GNN_GENES = genes
    return GNN_GENES


def filter_ctd_csv(input_path, output_path):
    """Filter a raw CTD CSV to human-only unique gene symbols."""
    df = pd.read_csv(input_path)

    # Filter to human genes
    if "Organisms" in df.columns:
        human_mask = df["Organisms"].str.contains("Homo sapiens", na=False)
        df = df[human_mask]

    # Extract unique gene symbols
    if "Gene Symbol" not in df.columns:
        print(f"  ⚠️  No 'Gene Symbol' column in {input_path}")
        return 0

    unique_genes = df["Gene Symbol"].dropna().unique()
    n_raw = len(df)
    n_unique = len(unique_genes)

    # Check GNN overlap
    gnn_genes = load_gnn_genes()
    gene_set = {g.strip().lower() for g in unique_genes}
    overlap = gene_set & gnn_genes
    overlap_pct = len(overlap) / len(gene_set) * 100 if gene_set else 0

    # Save filtered gene list
    out_df = pd.DataFrame({"Gene Symbol": sorted(unique_genes)})
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    out_df.to_csv(output_path, index=False)

    print(
        f"  {os.path.basename(input_path)}: "
        f"{n_raw} rows → {n_unique} unique genes "
        f"(GNN overlap: {len(overlap)}/{n_unique} = {overlap_pct:.0f}%)"
    )

    if overlap_pct < 50:
        print("    ⚠️  Low overlap — may not provide useful attention guidance")

    return n_unique


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    print("Filtering CTD gene lists to human-only unique symbols\n")
    print(f"Input:  {RAW_DIR}")
    print(f"Output: {OUTPUT_DIR}\n")

    csv_files = sorted(f for f in os.listdir(RAW_DIR) if f.endswith(".csv"))
    print(f"Found {len(csv_files)} CSV files\n")

    for fname in csv_files:
        input_path = os.path.join(RAW_DIR, fname)
        output_path = os.path.join(OUTPUT_DIR, fname)
        filter_ctd_csv(input_path, output_path)

    print(f"\nDone. Filtered files saved to:\n  {OUTPUT_DIR}")
    print("\nUpdate GENELIST_DIR in eval_sciplex2.py to point to this directory.")


if __name__ == "__main__":
    main()
