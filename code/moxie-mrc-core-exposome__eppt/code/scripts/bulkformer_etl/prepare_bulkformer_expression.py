"""Prepare bulk RNA-seq expression data for BulkFormer.

Reads expression data (raw TPM or raw counts) and BulkFormer gene info,
reindexes to the authoritative BulkFormer gene order (zero-filling missing
genes), applies natural-log log1p(TPM), and writes aligned outputs plus QC.

When starting from raw counts, TPM is computed as:
    rpk = counts / (gene_length_kb)
    tpm = rpk / rpk.sum(axis=1) * 1e6

Gene identifiers can be Ensembl IDs (default) or gene symbols.  When
using gene symbols, they are mapped to Ensembl IDs via
bulkformer_gene_info.csv; ambiguous symbols are summed.

Run: python scripts/prepare_bulkformer_expression.py
"""

from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path("path/to/data")
EXPR_TPM = ROOT / "bulkformer_expression_tpm_ensembl.csv"
EXPR_COUNTS = (
    None  # Set to a Path to convert raw counts → TPM (e.g. ROOT / 'raw_counts.csv')
)
EXPR_LOG = ROOT / "bulkformer_expression_log1p_tpm_ensembl.csv"
GENE_INFO = ROOT / "bulkformer_gene_info.csv"

# Column identifier type: "ensembl" (default) or "symbol".
# When "symbol", columns are mapped to Ensembl IDs via bulkformer_gene_info.csv.
ID_TYPE = "ensembl"

# BulkFormer vocabulary and authoritative model order.
gi = pd.read_csv(GENE_INFO, dtype=str)
required = {"gene_symbol", "ensg_id"}
if not required.issubset(gi.columns):
    raise ValueError(f"Missing columns: {required - set(gi.columns)}")
gi["ensg_id"] = gi["ensg_id"].str.strip().str.replace(r"\.\d+$", "", regex=True)
gi["gene_symbol"] = gi["gene_symbol"].fillna("").str.strip()
gi.insert(0, "bulkformer_gene_index", np.arange(len(gi), dtype=int))

if gi["ensg_id"].isna().any() or gi["ensg_id"].eq("").any():
    raise ValueError("Blank Ensembl IDs in BulkFormer gene information")
if gi["ensg_id"].duplicated().any():
    dups = gi.loc[gi["ensg_id"].duplicated(False), "ensg_id"].tolist()
    raise ValueError(f"Duplicate BulkFormer Ensembl IDs: {dups[:10]}")


def counts_to_tpm(counts: pd.DataFrame, gene_info: pd.DataFrame) -> pd.DataFrame:
    """Convert raw counts matrix to TPM using gene lengths from BulkFormer gene info.

    Parameters
    ----------
    counts : pd.DataFrame
        Raw counts matrix (samples × genes), columns are Ensembl IDs.
    gene_info : pd.DataFrame
        BulkFormer gene info with 'ensg_id' and 'gene_length' columns.

    Returns
    -------
    pd.DataFrame
        TPM-normalised matrix.
    """
    lengths = gene_info.set_index("ensg_id")["gene_length"].astype(float)
    # Align gene lengths to the counts columns.
    lengths = lengths.reindex(counts.columns)
    missing = lengths.isna()
    if missing.any():
        n = int(missing.sum())
        print(f"  Warning: {n} genes missing from gene_info — assigning length 1")
        lengths = lengths.fillna(1.0)

    gene_lengths_kb = lengths.values / 1000.0
    rpk = counts.values / gene_lengths_kb[np.newaxis, :]
    scale = rpk.sum(axis=1, keepdims=True)
    scale[scale == 0] = 1.0  # avoid division by zero for all-zero samples
    tpm_values = rpk / scale * 1e6
    return pd.DataFrame(tpm_values, index=counts.index, columns=counts.columns)


# ── Load expression matrix ────────────────────────────────────────────
if EXPR_COUNTS is not None:
    # Starting from raw counts — convert to TPM.
    print(f"Loading raw counts from {EXPR_COUNTS}")
    raw_counts = pd.read_csv(EXPR_COUNTS, index_col=0)
    raw_counts.columns = pd.Index(
        raw_counts.columns.astype(str).str.strip()
    ).str.replace(r"\.\d+$", "", regex=True)

    if ID_TYPE == "symbol":
        print("  Mapping gene symbols → Ensembl IDs")
        sym_to_ens = (
            gi[["gene_symbol", "ensg_id"]]
            .drop_duplicates(subset="gene_symbol")
            .set_index("gene_symbol")["ensg_id"]
        )
        mapped = sym_to_ens.reindex(raw_counts.columns)
        unmapped = mapped.isna()
        if unmapped.any():
            n = int(unmapped.sum())
            print(f"  Warning: {n} symbols could not be mapped — dropping")
            raw_counts = raw_counts.loc[:, ~unmapped]
            mapped = mapped.dropna()
        raw_counts.columns = mapped.values
        # Sum duplicate Ensembl IDs.
        if raw_counts.columns.duplicated().any():
            raw_counts = raw_counts.T.groupby(level=0).sum().T
            print(
                f"  Aggregated duplicate Ensembl IDs → {raw_counts.shape[1]} unique genes"
            )

    print(
        f"Converting counts → TPM ({raw_counts.shape[0]} samples, {raw_counts.shape[1]} genes)"
    )
    tpm = counts_to_tpm(raw_counts, gi)

    # Validate against existing log matrix if provided.
    if EXPR_LOG is not None and EXPR_LOG.exists():
        log_src = pd.read_csv(EXPR_LOG, index_col=0)
        log_src.columns = pd.Index(log_src.columns.astype(str)).str.replace(
            r"\.\d+$", "", regex=True
        )
        common_cols = tpm.columns.intersection(log_src.columns)
        common_rows = tpm.index.intersection(log_src.index)
        if len(common_cols) > 0 and len(common_rows) > 0:
            tpm_sub = tpm.loc[common_rows, common_cols].to_numpy()
            log_sub = log_src.loc[common_rows, common_cols].to_numpy()
            if np.allclose(log_sub, np.log1p(tpm_sub), rtol=2e-7, atol=1e-7):
                print("  ✓ Existing log matrix is consistent with computed log1p(TPM)")
            else:
                print(
                    "  ⚠ Existing log matrix does NOT match computed log1p(TPM) — using computed values"
                )
else:
    # Starting from existing TPM matrix.
    print(f"Loading TPM from {EXPR_TPM}")
    tpm = pd.read_csv(EXPR_TPM, index_col=0)
    tpm.columns = pd.Index(tpm.columns.astype(str)).str.replace(
        r"\.\d+$", "", regex=True
    )

    if ID_TYPE == "symbol":
        print("  Mapping gene symbols → Ensembl IDs")
        sym_to_ens = (
            gi[["gene_symbol", "ensg_id"]]
            .drop_duplicates(subset="gene_symbol")
            .set_index("gene_symbol")["ensg_id"]
        )
        mapped = sym_to_ens.reindex(tpm.columns)
        unmapped = mapped.isna()
        if unmapped.any():
            n = int(unmapped.sum())
            print(f"  Warning: {n} symbols could not be mapped — dropping")
            tpm = tpm.loc[:, ~unmapped]
            mapped = mapped.dropna()
        tpm.columns = mapped.values
        if tpm.columns.duplicated().any():
            tpm = tpm.T.groupby(level=0).sum().T
            print(f"  Aggregated duplicate Ensembl IDs → {tpm.shape[1]} unique genes")

    # Validate against existing log matrix.
    if EXPR_LOG is not None and EXPR_LOG.exists():
        log_src = pd.read_csv(EXPR_LOG, index_col=0)
        log_src.columns = pd.Index(log_src.columns.astype(str)).str.replace(
            r"\.\d+$", "", regex=True
        )
        if tpm.columns.duplicated().any():
            raise ValueError("Duplicate source Ensembl columns after version stripping")
        if list(tpm.index) != list(log_src.index) or list(tpm.columns) != list(
            log_src.columns
        ):
            raise ValueError("TPM and log matrices are not aligned")
        if not np.allclose(
            log_src.to_numpy(), np.log1p(tpm.to_numpy()), rtol=2e-7, atol=1e-7
        ):
            raise ValueError("Existing logged matrix is not natural-log log1p(TPM)")
    else:
        print("  No log matrix provided — skipping validation")

if tpm.columns.duplicated().any():
    raise ValueError("Duplicate Ensembl ID columns in final TPM matrix")

model_genes = gi["ensg_id"].tolist()
present = gi["ensg_id"].isin(tpm.columns)

# Reindex directly to exact BulkFormer row order. Missing model genes are explicitly zero-filled.
ready_tpm = tpm.reindex(columns=model_genes, fill_value=0.0)
ready_log = np.log1p(ready_tpm)
ready_tpm.index.name = "sample_id"
ready_log.index.name = "sample_id"

# Mapping for attaching identifiers to model outputs at the same positional index.
map_cols = [
    c
    for c in [
        "bulkformer_gene_index",
        "gene_symbol",
        "ensg_id",
        "gene_type",
        "gene_length",
        "ensp_id",
        "protein_length",
    ]
    if c in gi.columns
]
output_map = gi[map_cols].copy()
output_map["present_in_expression_atlas"] = present.to_numpy()
output_map["input_missing_filled_zero"] = ~present.to_numpy()
output_map["gene_symbol_missing"] = output_map["gene_symbol"].eq("")
output_map["gene_symbol_duplicated"] = output_map["gene_symbol"].ne("") & output_map[
    "gene_symbol"
].duplicated(False)

# A one-to-one symbol map for downstream GNN node labels; keeps the authoritative BulkFormer index.
unique_symbol_map = output_map.loc[
    ~output_map.gene_symbol_missing & ~output_map.gene_symbol_duplicated
].copy()

ready_tpm.to_csv(ROOT / "bulkformer_ready_tpm.csv", float_format="%.8g")
ready_log.to_csv(ROOT / "bulkformer_ready_log1p_tpm.csv", float_format="%.8g")
output_map.to_csv(ROOT / "bulkformer_gene_order_and_symbols.csv", index=False)
unique_symbol_map.to_csv(ROOT / "bulkformer_gene_order_unique_symbols.csv", index=False)

sample_md = pd.read_csv(ROOT / "sample_metadata_complete.csv")
sample_md = sample_md[sample_md["sample_id"].isin(ready_tpm.index)].copy()
sample_md["bulkformer_row_index"] = sample_md["sample_id"].map(
    {s: i for i, s in enumerate(ready_tpm.index)}
)
sample_md = sample_md.sort_values("bulkformer_row_index")
sample_md.to_csv(ROOT / "bulkformer_ready_sample_metadata.csv", index=False)

qc = pd.DataFrame(
    {
        "sample_id": ready_tpm.index,
        "cell_line": [
            sample_md.set_index("sample_id").loc[s, "cell_line"]
            for s in ready_tpm.index
        ],
        "n_model_genes": ready_tpm.shape[1],
        "n_nonzero_model_genes": (ready_tpm > 0).sum(axis=1).to_numpy(),
        "zero_fraction_model_genes": (ready_tpm == 0).mean(axis=1).to_numpy(),
        "sum_tpm_over_model_genes": ready_tpm.sum(axis=1).to_numpy(),
    }
)
qc.to_csv(ROOT / "bulkformer_ready_qc.csv", index=False)

summary = {
    "samples": int(ready_tpm.shape[0]),
    "bulkformer_genes": int(ready_tpm.shape[1]),
    "model_genes_present_in_source": int(present.sum()),
    "model_genes_missing_zero_filled": int((~present).sum()),
    "model_gene_coverage_percent": round(float(present.mean() * 100), 4),
    "unique_gene_symbols_for_gnn": int(len(unique_symbol_map)),
    "duplicated_symbol_rows": int(output_map["gene_symbol_duplicated"].sum()),
    "missing_symbol_rows": int(output_map["gene_symbol_missing"].sum()),
    "cell_line_counts": sample_md.groupby("cell_line").size().to_dict(),
    "expression_scale": "natural log1p(TPM)",
    "gene_order_source": "bulkformer_gene_info.csv row order",
}
(ROOT / "bulkformer_ready_summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
