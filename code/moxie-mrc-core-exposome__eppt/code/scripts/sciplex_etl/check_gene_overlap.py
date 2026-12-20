"""Check gene overlap between scGPT vocabulary and SciPlex dataset.

Converts Ensembl IDs → gene symbols via mygene, then checks scGPT coverage.

Run: python scripts/check_gene_overlap.py
"""

import numpy as np
import mygene
import scanpy as sc
from tdc.utils.load import pd_load, download_wrapper


# ── Paths ──────────────────────────────────────────────────────────────
SCIPLEX_PATH = "path/to/SrivatsanTrapnell2020_sciplex3.h5ad"


def convert_ensembl_to_symbols(adata):
    """Convert Ensembl IDs in adata.var['ensembl_id'] to gene symbols.

    Drops genes that fail to map. Sets gene symbols as var_names.
    """
    ensembl_ids = adata.var["ensembl_id"].tolist()

    # Strip version suffixes (ENSG00000000003.1 → ENSG00000000003)
    clean_ids = [
        eid.split(".")[0] if isinstance(eid, str) and eid.startswith("ENS") else eid
        for eid in ensembl_ids
    ]

    print(f"  Querying mygene for {len(clean_ids)} Ensembl IDs...")
    mg = mygene.MyGeneInfo()
    results = mg.querymany(
        clean_ids,
        scopes="ensembl.gene",
        fields="symbol",
        species="human",
        verbose=False,
    )

    # Build mapping: ensembl_id → symbol
    id_to_symbol = {}
    for r in results:
        if "symbol" in r:
            id_to_symbol[r["query"]] = r["symbol"]

    # Map using original (versioned) IDs via clean IDs
    symbols = []
    mapped = 0
    for orig_id, clean_id in zip(ensembl_ids, clean_ids):
        if clean_id in id_to_symbol:
            symbols.append(id_to_symbol[clean_id])
            mapped += 1
        else:
            symbols.append(None)

    print(
        f"  Mapped: {mapped}/{len(ensembl_ids)} ({mapped / len(ensembl_ids) * 100:.1f}%)"
    )
    print(f"  Unmapped: {len(ensembl_ids) - mapped}")

    # Add gene_symbol column, drop unmapped, set as var_names
    adata.var["gene_symbol"] = symbols
    keep_mask = adata.var["gene_symbol"].notna()
    n_dropped = (~keep_mask).sum()
    adata = adata[:, keep_mask].copy()
    adata.var_names = adata.var["gene_symbol"].tolist()
    adata.var_names_make_unique()

    print(f"  Dropped {n_dropped} unmapped genes")
    print(f"  Remaining: {adata.shape[1]} genes\n")
    return adata


def main():
    # 1. Load scGPT vocabulary
    print("Loading scGPT vocabulary...")
    download_wrapper("scgpt_vocab", "./data", ["scgpt_vocab"])
    vocab_map = pd_load("scgpt_vocab", "./data")
    scgpt_genes = set(vocab_map.keys())
    print(f"  scGPT vocabulary: {len(scgpt_genes)} genes\n")

    # 2. Load SciPlex dataset
    print(f"Loading SciPlex dataset from:\n  {SCIPLEX_PATH}")
    adata = sc.read_h5ad(SCIPLEX_PATH)
    print(f"  Raw shape: {adata.shape}")
    print(f"  Cell lines: {adata.obs['cell_line'].dropna().unique().tolist()}")
    print(f"  Perturbations: {adata.obs['perturbation'].nunique()}")
    print(f"  Targets: {adata.obs['target'].nunique()}")
    print(f"  Doses (nM): {sorted(adata.obs['dose_value'].dropna().unique().tolist())}")
    print(f"  Plates: {adata.obs['plate'].nunique()}")
    print()

    # 3. Convert Ensembl IDs → gene symbols
    print("Converting Ensembl IDs to gene symbols...")
    adata = convert_ensembl_to_symbols(adata)
    dataset_genes = set(adata.var_names)

    # 3. Overlap analysis
    overlap = scgpt_genes & dataset_genes
    only_in_dataset = dataset_genes - scgpt_genes
    only_in_scgpt = scgpt_genes - dataset_genes

    print("=" * 60)
    print("GENE OVERLAP REPORT")
    print("=" * 60)
    print(f"  scGPT vocabulary:       {len(scgpt_genes):>6} genes")
    print(f"  Dataset genes:          {len(dataset_genes):>6} genes")
    print(f"  Overlap:                {len(overlap):>6} genes")
    print(f"  Coverage of dataset:    {len(overlap) / len(dataset_genes) * 100:>6.1f}%")
    print(f"  Lost (mapped to UNK):   {len(only_in_dataset):>6} genes")
    print(f"  scGPT genes not in set: {len(only_in_scgpt):>6} genes")
    print()

    # 4. Sample lost genes
    if only_in_dataset:
        lost_list = sorted(only_in_dataset)
        print("Sample lost genes (first 30):")
        for g in lost_list[:30]:
            print(f"  - {g}")
        if len(lost_list) > 30:
            print(f"  ... and {len(lost_list) - 30} more")
        print()

    # 5. Check if any perturbation-related genes are lost
    #    (genes with high variance across conditions are likely important)
    print("Checking expression variance of lost genes...")
    if only_in_dataset:
        lost_idx = [i for i, g in enumerate(adata.var_names) if g in only_in_dataset]
        kept_idx = [i for i, g in enumerate(adata.var_names) if g in overlap]

        # Subsample cells for speed (800k x 110k is too large for dense)
        rng = np.random.default_rng(42)
        n_sample = min(50000, adata.n_obs)
        sample_idx = rng.choice(adata.n_obs, n_sample, replace=False)
        sample_idx.sort()

        X_sub = adata.X[sample_idx]
        if hasattr(X_sub, "toarray"):
            X_sub = X_sub.toarray()
        X_sub = np.array(X_sub, dtype=np.float32)

        lost_var = np.var(X_sub[:, lost_idx], axis=0).mean() if lost_idx else 0
        kept_var = np.var(X_sub[:, kept_idx], axis=0).mean() if kept_idx else 0

        print(f"  (computed on {n_sample} subsampled cells)")
        print(f"  Mean variance of LOST genes:  {lost_var:.4f}")
        print(f"  Mean variance of KEPT genes:  {kept_var:.4f}")
        if kept_var > 0:
            print(f"  Ratio (lost/kept):            {lost_var / kept_var:.2f}x")
        print()

        if lost_var > kept_var:
            print("  ⚠️  Lost genes have HIGHER variance on average —")
            print("     they may carry important perturbation signal.")
        else:
            print("  ✅ Lost genes have lower variance — likely less informative.")
    print()

    # 6. Summary
    print("=" * 60)
    coverage = len(overlap) / len(dataset_genes) * 100
    if coverage > 95:
        print("✅ COVERAGE > 95% — Safe to proceed.")
    elif coverage > 85:
        print("⚠️  COVERAGE 85-95% — Workable, but check lost genes.")
    else:
        print("❌ COVERAGE < 85% — Significant risk. Consider alternatives.")
    print("=" * 60)


if __name__ == "__main__":
    main()
