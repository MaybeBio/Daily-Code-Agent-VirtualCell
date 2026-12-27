# Kang 2018 PBMC pilot data

- `kang_2018.h5ad`: 24,673 cells × 15,706 genes; downloaded from the [pertpy/scverse Kang data mirror](https://ndownloader.figshare.com/files/34464122). SHA-256: `e6a5adac64dcdeb36eaba27db49b63e0c64bb0ed4a64c6705971506b41c39830`.
- `hgnc_complete_set.txt`: [official HGNC complete gene table](https://hgnc.genenames.org/download/). SHA-256: `3944cdad7affce5bc2c7d63d7079d7e68762ed28ef414fc287cc0f57c4b0d78f`.
- `kang_pilot_500.h5ad`: deterministic 500-cell technical subset. `kang_pilot_500_manifest.csv` contains cell IDs, published cell-type labels, donor IDs, condition, and raw count totals. `kang_pilot_500_summary.json` records selection details and mapping coverage.

The source matrix contains nonnegative integer-valued raw counts in `X`. The pilot excludes the 132-cell Megakaryocytes class and samples 500 cells with random seed 42. It is for checking model installation and representation extraction. Do not use performance on this small subset as the report's final comparison.

The source uses gene symbols. Exact approved-symbol matches against HGNC map 12,523 of 15,706 genes, covering about 95.9% of the source UMI counts. This provisional mapping is **not yet a validated Geneformer input**. Verify Ensembl IDs against the selected Geneformer tokenizer and its vocabulary before extracting embeddings; document unmapped and duplicate IDs. Do not substitute normalized or highly variable gene-only input for Geneformer.

To recreate the local pilot, run `work/prepare_kang_pilot.py` with `anndata`, `numpy`, and `pandas` installed. The matching Colab notebook is `colab/00_kang_pilot.ipynb`.
