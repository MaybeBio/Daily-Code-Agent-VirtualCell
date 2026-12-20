# Gene ranking along the NV-Rep vulnerability axis (RGC)

These notebooks rank genes by how strongly they drive the NV-Rep vulnerability axis in the four RGC types C28, C33, C36 and C43 (351 cells), and reproduce the gene-ranking figure panels B to E. Run them from this folder.

| Notebook | What it does | Inputs | Outputs |
|---|---|---|---|
| `01_full_gene_matrix_extraction.ipynb` | Extracts the 351 annotated cells from the full GSE137398 control count matrix (40,790 genes), so the ranking is not limited to 2,000 variable genes | `RGC_43283633.h5ad`; `GSE137398/GSE137398_ONCRGCs_control_count_mat.csv.gz` (from `../04_tf_analysis/01_download_GEO.py`, copy or link the `GSE137398/` folder here) | `full_gene_rgc_outputs/` |
| `02_target_focused_ranking.ipynb` | Trains the sparse gated decoder on full-gene expression to predict the NV-Rep vulnerability score and ranks genes, including predefined therapeutic candidates | output of notebook 1; `nvrep_rgc_outputs/gene_ranking_sparse_gated_decoder/RGC_NVRep_vulnerability_score.npy` | `full_gene_rgc_outputs/` |
| `03_reproduce_fig6_panels_BCDE.ipynb` | Redraws panels B (decoder prediction), C (top-ranked genes), D (expression dot plot) and E (Hallmark concept model) from the saved decoder weights and ranking tables, without retraining | `RGC_43283633.h5ad`; `nvrep_rgc_outputs/` | `panel_BCDE_reproduction/` |

`nvrep_rgc_outputs/` (the NV-Rep RGC embedding `RGC_NVRep_Z.npy`, the trained 2,000-gene decoder, the Hallmark concept coefficients and the four-component gene ranking `ranking_05_combined_primary_score.csv`, which the transcription factor analysis in `../04_tf_analysis` builds on) is held back from this release and will be added on publication. `README_handoff_panels_BCDE.md` describes how the panel notebook was verified against the published figure. Package versions are in `requirements_panel_BCDE.txt`.

`RGC_43283633.h5ad` (351 cells, 2,000 variable genes, type and susceptibility labels) is derived from GEO GSE137398 and is available from the authors.

Not yet included. The code that produced `nvrep_rgc_outputs/` (the vulnerability score `RGC_NVRep_vulnerability_score.npy`, training of the 2,000-gene decoder, the in-silico perturbation, the Hallmark concept model and the combined four-component ranking) was written separately and will be added here. Until then, notebook 2 needs `RGC_NVRep_vulnerability_score.npy` from the authors, and notebook 3 and the transcription factor analysis need `nvrep_rgc_outputs/`.
