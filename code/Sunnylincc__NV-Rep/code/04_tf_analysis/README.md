# Transcription factor analysis of susceptible and resilient RGC types

These scripts identify transcription factors associated with the selective vulnerability of retinal ganglion cell (RGC) types after optic nerve crush, and select candidates for an in vivo sgRNA knockdown. They extend the NV-Rep gene ranking (`../03_gene_ranking`) from the four RGC types used there (C28, C33, C36, C43) to all 43 types in the Tran et al. (2019) atlas and to the full crush time course.

Each script starts with a docstring that states its question, inputs, outputs and usage. Run every step from this folder. Paths are set in `_paths.py` and can be overridden with environment variables (`RGC_TF_ROOT`, `NVREP_HANDOFF`, `ARIAL_DIR`). All figures use Arial; a script stops if Arial cannot be found.

## Data

| Source | Content | How it is obtained |
|---|---|---|
| GEO GSE137398 | 10x RGCs, control and 12 h, 1 d, 2 d, 4 d, 1 wk and 2 wk after crush (raw UMI counts) | `python 01_download_GEO.py --download` |
| GEO GSE133382 | Adult RGC atlas | same |
| Single Cell Portal SCP509 | RGC type labels for every cell (`RGC_ONC_metadata.txt`) | download manually into `data/SCP509/` (free account required) |
| CollecTRI (mouse) | TF to target network | written to `data/collectri_mouse.csv` by step 4 through decoupler |
| TRRUST v2 (mouse), AnimalTFDB mouse TF list, `mm_tfs.txt` (pySCENIC) | included in `data/` and this folder | |
| `data/tf_literature_direction.csv` | curated literature direction for candidate factors | included; written by step 20 on first run and edited by hand |
| NV-Rep outputs | `RGC_43283633.h5ad` and `nvrep_rgc_outputs/` | `../03_gene_ranking/` (the .h5ad is available from the authors; `nvrep_rgc_outputs/` will be added on publication) |
| Enrichr gene set libraries | GO BP 2023, Reactome 2022, MSigDB Hallmark 2020 (mouse) | fetched into `data/gene_sets/` by step 33 through gseapy |

## Run order

| Steps | Script | What it does |
|---|---|---|
| Data | `01_download_GEO.py`, `02_build_and_match.py`, `03_attach_labels.py` | Download, convert to .h5ad, match the 351 NV-Rep cells, attach SCP509 type labels, estimate the two-week survival of each type |
| Activity and regulons | `04_tf_activity.py`, `04b_plot_volcano.py`, `04t_trrust_mouse.py`, `05_rgc_regulons.py`, `05b_sensitivity.py`, `05c_regulons_all_timepoints.py` | TF activity (CollecTRI and TRRUST) and RGC-specific regulons correlated with survival across types, with pre-specified sensitivity settings |
| pySCENIC | `06a_prepare_scenic.py`, then `bash 06b_run_pyscenic.sh` (Linux or WSL), then `06c_scenic_survival.py`, `28_regulon_specificity.py` | Regulons from motif enrichment, survival test, regulon specificity scores |
| Injury response | `07_fig7_panels.py`, `07b_nvrep_gene_timecourse.py`, `08_injury_induced_tfs.py` | Early panels, time courses of NV-Rep genes, TFs induced more in types that die |
| Virtual knockout | `bash 09_run_celloracle.sh` (Linux or WSL), then `09b_plot_knockout.py` | CellOracle in silico knockout with promoter-motif, CollecTRI and scATAC base networks |
| Tables and markers | `10_supp_tables.py`, `11_type_markers.py` | Supplementary workbook, marker genes for staining |
| Subtype-specific candidates (C28, C36) | `12_subtype_tfs.py`, `13_injury_tfs_subtype.py`, `14_injury_tfs_strict.py`, `15_tf_network_figure.py`, `16_candidate_figures.py`, `20_candidate_table.py`, `26_timecourse_from_ranking.py` | TFs enriched or induced in a vulnerable type, restricted to genuine TFs, network and candidate figures, the decision table |
| Graph models | `17_gene_embeddings.py`, `18_gat_tf_ranking.py`, `19_gat_v2.py`, `21_gat_knockout_matrix.py`, `22_gat_gene_level.py` | scGPT gene embeddings with a graph attention network. Step 19 benchmarks it against simpler models; these models did not pass their own validation and are not used for the conclusions |
| Atlas-scale tests | `23_association_scan.py`, `29_corplot_43types.py`, `30_promoter_motif_enrichment.py`, `32_quick_tf_activity.py` | Association of every TF with survival across 43 types, correlation plots, promoter motifs, decoupleR activity |
| NV-Rep ranking restricted to TFs | `24_tf_ranking_nvrep.py`, `25_panels_BE_tf.py` | The four-component NV-Rep ranking renormalized among TFs, and the decoder retrained on TFs |
| Published programmes and pathways | `27_published_comparison.py`, `33_pathway_enrichment.py`, `34_gsea_label_permutation.py`, `35_gsea_classic_plots.py` | Published TF programmes scored across types; GSEA with a null that permutes survival across types rather than gene labels |

Step 31 was not kept. Outputs go to `results/<step>/`. Result tables are held back from this release and will be added on publication.

## Results used in the manuscript

The transcription factor section of the Results and Extended Data rests on steps 3, 24, 26, 27, 29, 33 and 34.
