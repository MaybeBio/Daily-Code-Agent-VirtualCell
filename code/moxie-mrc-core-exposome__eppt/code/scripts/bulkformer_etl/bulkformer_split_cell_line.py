import numpy as np
import pandas as pd
from pathlib import Path

input_file = Path("path/to/bulkformer_gene_embeddings.npz")

gene_info_file = Path("path/to/bulkformer_gene_info.csv")

output_dir = input_file.parent / "by_cell_line"
output_dir.mkdir(parents=True, exist_ok=True)


# Load embeddings

data = np.load(input_file, allow_pickle=True)

embeddings = data["embeddings"]
samples = data["samples"].astype(str)
ensembl_ids = data["genes"].astype(str)

print("Input embedding shape:", embeddings.shape)


# Load Ensembl-to-symbol mapping

gene_info = pd.read_csv(gene_info_file, dtype=str)

gene_info["ensg_id"] = (
    gene_info["ensg_id"]
    .str.strip()
    .str.replace(r"\.\d+$", "", regex=True)
)

ensembl_ids = np.array([
    gene.strip().split(".")[0]
    for gene in ensembl_ids
])

gene_info = gene_info.set_index("ensg_id").reindex(ensembl_ids)

if gene_info["gene_symbol"].isna().any():
    missing = ensembl_ids[
        gene_info["gene_symbol"].isna().to_numpy()
    ]

    raise ValueError(
        f"{len(missing)} genes could not be mapped. "
        f"First missing IDs: {missing[:5].tolist()}"
    )

gene_symbols = gene_info["gene_symbol"].astype(str).to_numpy()


# Merge duplicated gene symbols

symbol_to_indices = {}

for index, symbol in enumerate(gene_symbols):
    symbol_to_indices.setdefault(symbol, []).append(index)

unique_symbols = np.array(list(symbol_to_indices))

merged_embeddings = np.empty(
    (
        embeddings.shape[0],
        len(unique_symbols),
        embeddings.shape[2],
    ),
    dtype=embeddings.dtype,
)

for output_index, symbol in enumerate(unique_symbols):
    input_indices = symbol_to_indices[symbol]

    merged_embeddings[:, output_index, :] = embeddings[
        :, input_indices, :
    ].mean(axis=1)

print("Merged embedding shape:", merged_embeddings.shape)
print("Original genes:", len(gene_symbols))
print("Unique symbols:", len(unique_symbols))
print("Merged duplicate rows:", len(gene_symbols) - len(unique_symbols))


# Split by cell line

cell_lines = ["A549", "K562", "MCF7"]

for cell_line in cell_lines:
    mask = np.array([
        sample.startswith(cell_line)
        for sample in samples
    ])

    cell_embeddings = merged_embeddings[mask]
    cell_samples = samples[mask]

    if len(cell_samples) == 0:
        raise ValueError(
            f"No samples found for {cell_line}"
        )

    output_file = (
        output_dir /
        f"{cell_line}_gene_embeddings.npz"
    )

    np.savez_compressed(
        output_file,
        embeddings=cell_embeddings,
        samples=cell_samples,
        genes=unique_symbols,
    )

    print(
        f"{cell_line}: "
        f"{cell_embeddings.shape} -> {output_file}"
    )