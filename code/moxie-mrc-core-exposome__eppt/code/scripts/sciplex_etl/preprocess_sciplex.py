"""Preprocess SciPlex3 sciRNA-seq data for scGPT embedding.

Steps:
  1. Load raw SciPlex3 h5ad
  2. Filter to highest dose (10μM) and keep DMSO controls
  3. Drop excluded drugs (no CRD gene lists)
  4. Drop NaN cell lines
  5. Convert Ensembl IDs → gene symbols via mygene
  6. Drop unmapped genes and genes outside scGPT vocabulary
  7. Filter low-quality cells (min genes)
  8. Normalize (total counts → 1e4, log1p)
  9. Save processed h5ad for scGPT input

Run: python scripts/preprocess_sciplex.py
"""

import scanpy as sc
import mygene
from tdc.utils.load import pd_load, download_wrapper


# ── Paths ──────────────────────────────────────────────────────────────
RAW_PATH = "path/to/SrivatsanTrapnell2020_sciplex3.h5ad"
OUTPUT_PATH = "path/to/sciplex3_processed.h5ad"

# ── Parameters ─────────────────────────────────────────────────────────
DOSE_THRESHOLD = 10000.0  # nM — highest dose only
MIN_GENES_PER_CELL = 300  # filter sparse sciRNA-seq cells

# Drugs excluded from training
# Reason 1: No CTD gene lists available (query returned no results)
# Reason 2: <50% of drug gene list overlaps with STRING/TRRUST GNN embeddings
EXCLUDED_DRUGS = {
    # ── No CTD gene list ──────────────────────────────────────────────
    "A-366",
    "AZ 960",
    "Altretamine",
    "Aurora A Inhibitor I",
    "BMS-265246",
    "BMS-911543",
    "CUDC-101",
    "CYC116",
    "Carmofur",
    "Cediranib (AZD2171)",
    "Cerdulatinib (PRT062070, PRT2070)",
    "Clevudine ",
    "Cyclocytidine HCl",
    "Danusertib (PHA-739358)",
    "EED226",
    "ENMD-2076",
    "ENMD-2076 L-(+)-Tartaric acid ",
    "Filgotinib (GLPG0634)",
    "G007-LK",
    "GSK J1",
    "GSK-LSD1 2HCl",
    "GSK1070916",
    "Givinostat (ITF2357)",
    "Glesatinib?(MGCD265)",
    "Hesperadin",
    "IOX2",
    "ITSA-1 (ITSA1)",
    "Iniparib (BSI-201)",
    "Ivosidenib (AG-120)",
    "JNJ-26854165 (Serdemetan)",
    "JNJ-7706621",
    "KW-2449",
    "Ki8751",
    "Linifanib (ABT-869)",
    "MK-0752",
    "MK-5108 (VX-689)",
    "MLN8054",
    "Meprednisone",
    "Motesanib Diphosphate (AMG-706)",
    "PCI-34051",
    "PFI-1 (PF-6405761)",
    "PHA-680632",
    "Quisinostat (JNJ-26481585) 2HCl",
    "Resminostat",
    "SGI-1776 free base",
    "SNS-314",
    "SRT2104 (GSK2245840)",
    # ── <50% overlap with STRING/TRRUST GNN embeddings ────────────────
    "AG-14361",  # 33% overlap — only 1/3 CTD genes in GNN
    "Sorafenib Tosylate",  # 49% overlap — CTD returned 10k+ entries (mostly non-human)
    "TAK-901",
    "TG101209",
    "TMP195",
    "Tazemetostat (EPZ-6438)",
    "Tie2 kinase inhibitor",
    "Tucidinostat (Chidamide)",
    "UNC0631",
    "UNC1999",
    "WHI-P154",
}


def load_scgpt_vocab():
    """Load scGPT gene vocabulary and return as a set of gene symbols."""
    download_wrapper("scgpt_vocab", "./data", ["scgpt_vocab"])
    vocab_map = pd_load("scgpt_vocab", "./data")
    # Remove special tokens
    return {k for k in vocab_map.keys() if not k.startswith("<")}


def convert_ensembl_to_symbols(adata):
    """Convert Ensembl IDs in adata.var['ensembl_id'] to gene symbols via mygene.

    Drops genes that fail to map. Sets gene symbols as var_names.
    Returns the filtered AnnData.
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

    # Build mapping: clean_id → symbol
    id_to_symbol = {}
    for r in results:
        if "symbol" in r:
            id_to_symbol[r["query"]] = r["symbol"]

    # Map using clean IDs
    symbols = []
    mapped = 0
    for clean_id in clean_ids:
        if clean_id in id_to_symbol:
            symbols.append(id_to_symbol[clean_id])
            mapped += 1
        else:
            symbols.append(None)

    print(
        f"  Mapped: {mapped}/{len(ensembl_ids)} ({mapped / len(ensembl_ids) * 100:.1f}%)"
    )

    # Add gene_symbol column, drop unmapped, set as var_names
    adata.var["gene_symbol"] = symbols
    keep_mask = adata.var["gene_symbol"].notna()
    n_dropped = (~keep_mask).sum()
    adata = adata[:, keep_mask].copy()
    adata.var_names = adata.var["gene_symbol"].tolist()
    adata.var_names_make_unique()

    print(f"  Dropped {n_dropped} unmapped genes → {adata.shape[1]} genes remaining")
    return adata


def main():
    # ── 1. Load raw data ───────────────────────────────────────────────
    print(f"Loading raw SciPlex3 from:\n  {RAW_PATH}")
    adata = sc.read_h5ad(RAW_PATH)
    print(f"  Raw: {adata.shape[0]} cells × {adata.shape[1]} genes")
    print(f"  Cell lines: {adata.obs['cell_line'].dropna().unique().tolist()}")
    print(
        f"  Doses (nM): {sorted(adata.obs['dose_value'].dropna().unique().tolist())}\n"
    )

    # ── 2. Filter dose: highest only, keep DMSO as control ─────────────
    print(f"Filtering to dose ≥ {DOSE_THRESHOLD} nM...")
    # Keep DMSO (dose_value == 0) as control AND highest dose as perturbed
    dose_mask = (adata.obs["dose_value"] == DOSE_THRESHOLD) | (
        adata.obs["dose_value"] == 0.0
    )
    # Drop rows with NaN dose (non-cell rows)
    dose_mask = dose_mask & adata.obs["dose_value"].notna()
    adata = adata[dose_mask].copy()
    n_dmso = (adata.obs["dose_value"] == 0.0).sum()
    n_treated = (adata.obs["dose_value"] == DOSE_THRESHOLD).sum()
    print(f"  DMSO control cells: {n_dmso}")
    print(f"  Treated cells ({DOSE_THRESHOLD} nM): {n_treated}")
    print(f"  Remaining: {adata.shape[0]} cells\n")

    # ── 3. Drop excluded drugs (no CRD gene lists) ─────────────────────
    print(f"Excluding {len(EXCLUDED_DRUGS)} drugs without CRD gene lists...")
    n_before = adata.shape[0]
    # Keep control cells + treated cells NOT in excluded list
    keep_mask = (adata.obs["dose_value"] == 0.0) | (
        ~adata.obs["perturbation"].isin(EXCLUDED_DRUGS)
    )
    adata = adata[keep_mask].copy()
    n_removed = n_before - adata.shape[0]
    print(f"  Removed {n_removed:,} cells → {adata.shape[0]:,} remaining")
    remaining_perts = sorted(adata.obs["perturbation"].unique().tolist())
    n_drugs = len([p for p in remaining_perts if p != "control"])
    print(f"  Remaining perturbations: {n_drugs} drugs + control\n")

    # ── 4. Drop NaN cell lines ─────────────────────────────────────────
    print("Dropping cells with NaN cell_line...")
    n_before = adata.shape[0]
    adata = adata[adata.obs["cell_line"].notna()].copy()
    print(f"  Dropped {n_before - adata.shape[0]} cells → {adata.shape[0]} remaining\n")

    # ── 5. Convert Ensembl → gene symbols ──────────────────────────────
    print("Converting Ensembl IDs to gene symbols...")
    adata = convert_ensembl_to_symbols(adata)
    print()

    # ── 6. Filter to scGPT vocabulary ──────────────────────────────────
    print("Filtering to scGPT vocabulary...")
    scgpt_genes = load_scgpt_vocab()
    overlap = set(adata.var_names) & scgpt_genes
    n_before = adata.shape[1]
    adata = adata[:, list(overlap)].copy()
    print(
        f"  {len(overlap)}/{n_before} genes in scGPT vocab → {adata.shape[1]} remaining\n"
    )

    # ── 7. Filter low-quality cells ────────────────────────────────────
    print(f"Filtering cells with < {MIN_GENES_PER_CELL} genes...")
    n_before = adata.shape[0]
    sc.pp.filter_cells(adata, min_genes=MIN_GENES_PER_CELL)
    print(f"  Dropped {n_before - adata.shape[0]} cells → {adata.shape[0]} remaining\n")

    # ── 8. Normalize ───────────────────────────────────────────────────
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
    print(f"  Targets:        {adata.obs['target'].nunique()}")
    print(f"  Dose:           {DOSE_THRESHOLD} nM + DMSO control")
    print(f"  Plates:         {adata.obs['plate'].nunique()}")
    print()

    # Cell counts per cell line
    print("  Cells per cell line:")
    for cl in sorted(adata.obs["cell_line"].unique()):
        n = (adata.obs["cell_line"] == cl).sum()
        print(f"    {cl}: {n:,}")
    print()

    # ── 9. Save ────────────────────────────────────────────────────────
    print(f"Saving to:\n  {OUTPUT_PATH}")
    adata.write_h5ad(OUTPUT_PATH)
    print("  Done.")


if __name__ == "__main__":
    main()
