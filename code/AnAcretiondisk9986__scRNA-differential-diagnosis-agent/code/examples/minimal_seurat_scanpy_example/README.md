# Minimal Reproducible Seurat & Scanpy Example (`scddx-guardrail`)

This folder provides a minimal, self-contained example demonstrating how to run the standalone deterministic Stage-1 abstention layer (`tools/run_guardrail_standalone.py`) directly on filtered differential-expression exports from **Seurat** (`FindAllMarkers`) or **Scanpy** (`rank_genes_groups`), together with an independent assayed feature list (`--features`).

## Files

| File | Description |
|---|---|
| `seurat_findallmarkers_example.csv` | Top-50 positive differential markers per cluster (`cluster, gene, avg_log2FC, pct.1, pct.2, p_val_adj`) for 4 PBMC 3k clusters (`Clean_B_Cell`, `Clean_Naive_CD4T`, `Doublet_CD4T_B`, `Artifact_HighMT`). |
| `scanpy_rank_genes_groups_example.csv` | Identical 4 clusters exported in Scanpy `sc.get.rank_genes_groups_df(..., pts=True)` column format (`group, names, logfoldchanges, pct_nz_group, pct_nz_reference, pvals_adj`). |
| `pbmc3k_hg19_features.txt` | Full 13,714-gene assayed feature list for PBMC 3k (10x Genomics hg19 reference; notably lacks Blood panel genes `JCHAIN`, `SDC1`, `CCR3` as well as `TRAC`). |

## Why `--features` Matters (Three-Way Missingness Semantics)

Filtered DE tables omit measured genes that did not pass `only.pos`, `min.pct`, `logfc.threshold`, FDR, or Top-N truncation. Passing `--features` ensures the CLI strictly distinguishes:

1. **`NOT_IN_DATASET_GENOME`** — absent from `--features` (e.g., `JCHAIN`, `SDC1`, `CCR3` in hg19 PBMC 3k).
2. **`UNEXPORTED_IN_CSV_TABLE`** — present in `--features`, but omitted from a cluster's filtered DE table (e.g., `CD79A` in `Clean_Naive_CD4T`). Never mislabeled as `NOT_IN_DATASET_GENOME`.
3. **`ABSENT`** (`MEASURED_ZERO` / `MEASURED_ABSENT`) — explicitly measured at zero or below the expression floor in the CSV (or omitted from an explicit `--input-mode full_matrix` export).

## Exporting from Your Own Seurat or Scanpy Object

**Seurat (R):**
```r
markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.20, logfc.threshold = 0.25)
write.csv(markers, "seurat_markers.csv", row.names = FALSE)
writeLines(rownames(seu), "features.txt")
```

**Scanpy (Python):**
```python
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon", pts=True)
df = sc.get.rank_genes_groups_df(adata, group=None)
df.to_csv("scanpy_markers.csv", index=False)
adata.var_names.to_series().to_csv("features.txt", index=False, header=False)
```

## Running the Reproducible Example

```bash
# Seurat FindAllMarkers input
python tools/run_guardrail_standalone.py screen-csv \
  --csv examples/minimal_seurat_scanpy_example/seurat_findallmarkers_example.csv \
  --features examples/minimal_seurat_scanpy_example/pbmc3k_hg19_features.txt \
  --tissue Blood \
  --db benchmark_v2/bio_sandbox_v2.sqlite \
  --out-csv alerts_seurat.csv

# Scanpy rank_genes_groups input
python tools/run_guardrail_standalone.py screen-csv \
  --csv examples/minimal_seurat_scanpy_example/scanpy_rank_genes_groups_example.csv \
  --features examples/minimal_seurat_scanpy_example/pbmc3k_hg19_features.txt \
  --tissue Blood \
  --db benchmark_v2/bio_sandbox_v2.sqlite \
  --out-csv alerts_scanpy.csv
```

## Expected Deterministic Alerts

| Cluster | Expected Action | Alerts | Key Interpretation |
|---|---|---|---|
| `Artifact_HighMT` | `GATE_ABSTAIN_NO_LINEAGE_OR_ARTIFACT` | `no_specific_lineage_alert=true` | QC-rejected high-MT PBMC cells (`percent.mt >= 5%`) lacking any coherent lineage compartment |
| `Clean_B_Cell` | `ROUTE_TO_STAGE2_SUBTYPING` | None | Single coherent `B_lineage` compartment |
| `Clean_Naive_CD4T` | `ROUTE_TO_STAGE2_SUBTYPING` | None | Single coherent `T_lineage` compartment (`JCHAIN`/`SDC1`/`CCR3` flagged `NOT_IN_DATASET_GENOME`; unexported assayed markers like `CD79A` flagged `UNEXPORTED_IN_CSV_TABLE`) |
| `Doublet_CD4T_B` | `GATE_ABSTAIN_CONFLICT_OR_DOUBLET` | `doublet_conflict_alert=true` | Mutually exclusive `T_lineage` + `B_lineage` hallmarks co-detected |
