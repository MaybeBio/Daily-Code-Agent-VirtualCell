"""Zero-shot GenePT-w cell embedding extraction using official GenePT gene embeddings."""

import argparse
import json
import pickle
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "work" / "eval_deps"),
    str(ROOT / "work" / "gpu_deps"),
    str(ROOT / "work" / "pilot_deps"),
]

import anndata as ad
import numpy as np
from scipy import sparse

DEFAULT_PICKLE = ROOT / "work" / "genept_assets" / "GenePT_emebdding_v2" / "GenePT_gene_embedding_ada_text.pickle"


def normalize_log1p(adata: ad.AnnData) -> sparse.csr_matrix:
    """Return log1p(CP10K) sparse CSR matrix matching Scanpy normalize_total + log1p."""
    counts = adata.X.tocsr().astype(np.float32) if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X, dtype=np.float32)
    totals = np.asarray(counts.sum(axis=1)).ravel()
    totals = np.where(totals > 0, totals, 1.0)
    normalized = counts.multiply(10000.0 / totals[:, None]).tocsr()
    normalized.data = np.log1p(normalized.data)
    return normalized


def build_genept_w_embeddings(adata: ad.AnnData, gene_embeddings: dict) -> tuple[np.ndarray, dict]:
    """Compute official GenePT-w expression-weighted average gene embeddings per cell."""
    sample_vec = np.asarray(next(iter(gene_embeddings.values())), dtype=np.float32).ravel()
    embed_dim = int(sample_vec.shape[0])

    gene_names = [str(g) for g in adata.var_names]
    lookup_embed = np.zeros((len(gene_names), embed_dim), dtype=np.float32)
    matched_exact = 0
    matched_upper = 0
    for i, gene in enumerate(gene_names):
        if gene in gene_embeddings:
            lookup_embed[i, :] = np.asarray(gene_embeddings[gene], dtype=np.float32).ravel()
            matched_exact += 1
        else:
            upper_gene = gene.upper()
            if upper_gene in gene_embeddings:
                lookup_embed[i, :] = np.asarray(gene_embeddings[upper_gene], dtype=np.float32).ravel()
                matched_upper += 1

    log1p_csr = normalize_log1p(adata)
    # Official GenePT-w averages weighted embeddings across total gene count.
    cell_emb = (log1p_csr @ lookup_embed) / float(len(gene_names))
    cell_emb = np.asarray(cell_emb, dtype=np.float32)
    if not np.isfinite(cell_emb).all():
        raise ValueError("Non-finite values encountered in GenePT cell embeddings.")

    matched_total = matched_exact + matched_upper
    stats = {
        "embed_dim": embed_dim,
        "n_genes": len(gene_names),
        "matched_exact": matched_exact,
        "matched_upper_fallback": matched_upper,
        "matched_total": matched_total,
        "match_rate": round(matched_total / max(len(gene_names), 1), 4),
    }
    return cell_emb, stats


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--gene-embeddings", default=str(DEFAULT_PICKLE))
    args = parser.parse_args()

    t0 = time.perf_counter()
    print(f"Loading GenePT gene dictionary from {args.gene_embeddings}...", flush=True)
    with open(args.gene_embeddings, "rb") as fh:
        gene_embeddings = pickle.load(fh)

    print(f"Reading dataset {args.input}...", flush=True)
    adata = ad.read_h5ad(args.input)
    cell_emb, stats = build_genept_w_embeddings(adata, gene_embeddings)
    elapsed = round(time.perf_counter() - t0, 3)

    out_adata = ad.AnnData(X=cell_emb, obs=adata.obs.copy())
    out_adata.uns["genept_meta"] = json.dumps({
        **stats,
        "gene_embeddings_path": str(args.gene_embeddings),
        "input_path": str(args.input),
        "elapsed_seconds": elapsed,
    })
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_adata.write_h5ad(out_path)
    print(
        f"Saved {out_path}: shape={out_adata.shape}, matched={stats['matched_total']}/{stats['n_genes']} "
        f"({stats['match_rate']*100:.1f}%), elapsed={elapsed}s",
        flush=True,
    )


if __name__ == "__main__":
    main()
