
import numpy as np
import pandas as pd
import torch
import anndata as ad
from pathlib import Path

BASE = Path.home() / "orcd/pool/optimuskg"
UCE = Path.home() / "projects/UCE"

# Load Late Fusion embeddings and gene IDs
lf_dir = BASE / "shared_single_cell_embeddings/late_fusion"
lf_embeddings = np.load(lf_dir / "gene_embeddings.npy")
lf_ids = (lf_dir / "gene_ids.txt").read_text().splitlines()

assert lf_embeddings.shape == (len(lf_ids), 256)

# Load Ensembl ID -> gene symbol mapping from Hao
adata = ad.read_h5ad(
    BASE / "data/hao_pbmc/uce/hao_30k_uce_input.h5ad",
    backed="r"
)

mapping = adata.var[["ensembl_id", "gene_symbol"]].copy()
adata.file.close()

mapping["ensembl_id"] = mapping["ensembl_id"].astype(str)
mapping["gene_symbol"] = mapping["gene_symbol"].astype(str).str.upper()

ensembl_to_symbol = dict(
    zip(mapping["ensembl_id"], mapping["gene_symbol"])
)

# Load original UCE human gene ordering
esm2_path = (
    UCE / "model_files/protein_embeddings/"
    "Homo_sapiens.GRCh38.gene_symbol_to_embedding_ESM2.pt"
)

esm2 = torch.load(
    esm2_path, map_location="cpu", weights_only=True
)

human_offset = 13466

symbol_to_token = {
    symbol.upper(): human_offset + i
    for i, symbol in enumerate(esm2.keys())
}

# Match Late Fusion genes to original UCE token rows
matched_rows = []
matched_tokens = []

for i, ensembl_id in enumerate(lf_ids):
    symbol = ensembl_to_symbol.get(ensembl_id)

    if symbol in symbol_to_token:
        matched_rows.append(i)
        matched_tokens.append(symbol_to_token[symbol])

matched_rows = np.array(matched_rows, dtype=np.int64)
matched_tokens = np.array(matched_tokens, dtype=np.int64)

assert len(matched_rows) == len(matched_tokens)
assert len(set(matched_tokens)) == len(matched_tokens)

# Save only the mapping and corresponding 256D vectors
np.save("matched_lf_embeddings.npy", lf_embeddings[matched_rows])
np.save("matched_token_indices.npy", matched_tokens)

print("Total Late Fusion genes:", len(lf_ids))
print("Matched genes:", len(matched_rows))
print("Unmatched genes:", len(lf_ids) - len(matched_rows))
print("Matched embeddings shape:", lf_embeddings[matched_rows].shape)
print("Token indices shape:", matched_tokens.shape)
print("First five token indices:", matched_tokens[:5])

