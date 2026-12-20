"""Preprocess SciPlex2 sciRNA-seq data for scGPT embedding.

Adapted from preprocess_sciplex.py for SciPlex2, which differs in:
  - Gene names are already symbols (no Ensembl conversion needed)
  - Doses are in µM (not nM)
  - Control cells have dose_value == NaN (not 0)
  - Only A549 cell line
  - No 'plate' column — use 'well' as sample grouping
  - 4 drugs: BMS, Dex, Nutlin, SAHA

Steps:
  1. Load raw SciPlex2 h5ad
  2. Filter to highest dose (100µM) and keep controls
  3. Drop NaN cell lines
  4. Filter to scGPT vocabulary
  5. Filter low-quality cells (min genes)
  6. Normalize (total counts → 1e4, log1p)
  7. Save processed h5ad for scGPT input

Run: python scripts/preprocess_sciplex2.py
"""

import scanpy as sc


# ── Paths ──────────────────────────────────────────────────────────────
RAW_PATH = "path/to/SrivatsanTrapnell2020_sciplex2.h5ad"
OUTPUT_DIR = "path/to/files_for_sciplex2_test"
OUTPUT_PATH = f"{OUTPUT_DIR}/sciplex2_processed.h5ad"

# ── Parameters ─────────────────────────────────────────────────────────
DOSE_THRESHOLD = 100.0  # µM — highest dose only
MIN_GENES_PER_CELL = 300  # filter sparse sciRNA-seq cells


def load_scgpt_vocab():
    """Load scGPT gene vocabulary and return as a set of gene symbols."""
    import json

    with open("path/to/scgpt_vocab.json") as f:
        vocab_map = json.load(f)
    # Remove special tokens
    return {k for k in vocab_map.keys() if not k.startswith("<")}


def main():
    # ── 1. Load raw data ───────────────────────────────────────────────
    print(f"Loading raw SciPlex2 from:\n  {RAW_PATH}")
    adata = sc.read_h5ad(RAW_PATH)
    print(f"  Raw: {adata.shape[0]} cells × {adata.shape[1]} genes")
    print(f"  Cell lines: {adata.obs['cell_line'].dropna().unique().tolist()}")
    print(f"  Perturbations: {adata.obs['perturbation'].nunique()}")
    print(f"  Doses (µM): {sorted(adata.obs['dose_value'].dropna().unique().tolist())}")
    print()

    # ── 2. Filter dose: highest only, keep controls ────────────────────
    # Controls have dose_value == NaN and perturbation == "control"
    print(f"Filtering to dose ≥ {DOSE_THRESHOLD} µM + controls...")
    is_control = adata.obs["perturbation"] == "control"
    is_high_dose = adata.obs["dose_value"].astype(float) >= DOSE_THRESHOLD
    dose_mask = is_control | is_high_dose
    adata = adata[dose_mask].copy()
    n_control = is_control[dose_mask].sum()
    n_treated = is_high_dose[dose_mask].sum()
    print(f"  Control cells: {n_control}")
    print(f"  Treated cells (≥{DOSE_THRESHOLD} µM): {n_treated}")
    print(f"  Remaining: {adata.shape[0]} cells\n")

    # ── 3. Drop NaN cell lines ─────────────────────────────────────────
    print("Dropping cells with NaN cell_line...")
    n_before = adata.shape[0]
    adata = adata[adata.obs["cell_line"].notna()].copy()
    print(f"  Dropped {n_before - adata.shape[0]} cells → {adata.shape[0]} remaining\n")

    # ── 4. Gene names are already symbols — skip Ensembl conversion ────
    # Verify var_names look like gene symbols
    sample_genes = list(adata.var_names[:5])
    print(f"  Gene names already symbols (sample: {sample_genes})")
    print("  Skipping Ensembl → gene symbol conversion\n")

    # ── 5. Filter to scGPT vocabulary ──────────────────────────────────
    print("Filtering to scGPT vocabulary...")
    scgpt_genes = load_scgpt_vocab()
    overlap = set(adata.var_names) & scgpt_genes
    n_before = adata.shape[1]
    adata = adata[:, list(overlap)].copy()
    print(
        f"  {len(overlap)}/{n_before} genes in scGPT vocab → {adata.shape[1]} remaining\n"
    )

    # ── 6. Filter low-quality cells ────────────────────────────────────
    print(f"Filtering cells with < {MIN_GENES_PER_CELL} genes...")
    n_before = adata.shape[0]
    sc.pp.filter_cells(adata, min_genes=MIN_GENES_PER_CELL)
    print(f"  Dropped {n_before - adata.shape[0]} cells → {adata.shape[0]} remaining\n")

    # ── 7. Normalize ───────────────────────────────────────────────────
    print("Normalizing (total counts → 1e4, log1p)...")
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    print("  Done.\n")

    # ── 8. Summary ─────────────────────────────────────────────────────
    print("=" * 60)
    print("PROCESSED DATASET SUMMARY")
    print("=" * 60)
    print(f"  Shape:          {adata.shape[0]} cells × {adata.shape[1]} genes")
    print(f"  Cell lines:     {adata.obs['cell_line'].unique().tolist()}")
    print(f"  Perturbations:  {adata.obs['perturbation'].nunique()}")
    print(f"  Dose:           ≥{DOSE_THRESHOLD} µM + control")
    print()

    # Cell counts per perturbation
    print("  Cells per perturbation:")
    for p in sorted(adata.obs["perturbation"].unique()):
        n = (adata.obs["perturbation"] == p).sum()
        print(f"    {p}: {n:,}")
    print()

    # ── 9. Save ────────────────────────────────────────────────────────
    import os

    os.makedirs(os.path.dirname(OUTPUT_PATH), exist_ok=True)
    adata.write_h5ad(OUTPUT_PATH)
    print(f"Saved processed data to:\n  {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
