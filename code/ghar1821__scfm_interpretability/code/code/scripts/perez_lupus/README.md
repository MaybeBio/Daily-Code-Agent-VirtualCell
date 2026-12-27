# Perez lupus cluster scripts (Gadi / PBS)

Perez et al. lupus PBMCs, processing cohort 4, Asian donors only. SLE is compared with healthy (`normal`) within each cell type. Only the pretrained models are run, with no negative controls.

These scripts are a copy of `code/scripts/k562_essential/` with the dataset-specific values changed. The stages and how to submit them are the same as for K562.

What differs from K562:

| Script | Change |
|---|---|
| `geneformer/tokenise.pbs.sh` | Input `data/perez_lupus_batch4_asian_geneformer.h5ad`. `OBS_MAP` carries `disease` into the dataset's `condition` column |
| `scgpt/tokenise.pbs.sh` | Input `data/perez_lupus_batch4_asian_scgpt_preprocessed.h5ad`. `--condition_key disease`, `--gene_symbol_col feature_name` |
| `geneformer/embed.pbs.sh`, `scgpt/embed.pbs.sh` | `--condition_key condition` |
| `uce/prepare.pbs.sh` | Input `data/perez_lupus_batch4_asian_geneformer.h5ad` (raw counts). `--gene_symbol_col feature_name`, `--condition_key disease` |
| `uce/embed.pbs.sh`, `uce/submit_pipeline.pbs.sh` | Layers 11 and 32. No negative controls |
| `interpret_sae/merge_and_score.pbs.sh` | `--control_label normal` and `--compare_within author_cell_type`, using `data/perez_lupus_batch4_asian_cell_metadata.csv`. No gene list |
| `interpret_sae/pathway_analysis.pbs.sh` | Ensembl-to-symbol map `ensembl_to_symbol_perez_lupus.csv` |
| everything | Output root `.../perez_lupus`, logs in `pbs_log/perez_lupus/`, job names `perez_*` |

The inputs are written by `code/notebooks/perez_lupus/preprocess_perez_data.ipynb` into `output/`. Copy them to `/g/data/gz33/beyond_gene_ontology/data/` before submitting.

**Resources.** A Geneformer layer holds 106M tokens (about 390GB). A UCE layer holds about 191M tokens (about 0.78TB), so check scratch has room for every layer you submit. The extraction jobs cannot resume, so their walltimes are generous. Keep `N_JOBS` in `aggregate_activations.pbs.sh` in step with its `-J` range.

The SLE and healthy cells come from different donors. A feature that tracks donor identity can therefore score a high AUROC. Comparing within cell types removes composition effects, but not donor effects.

The Geneformer and scGPT submitters still accept `RANDOM_INIT_SEED` and `SCRAMBLE_SEED`, as for K562, but this dataset does not use them.

## Feature annotation

1. ORA runs on Gadi. First, `qsub pbs/<geneformer|scgpt>/extract_background_genes.pbs.sh` writes the model's background genes: the genes it was given for this dataset. It needs the tokenised dataset to still be on scratch. For UCE, `uce/embed.pbs.sh` writes the background genes itself. Then `bash pbs/<geneformer|scgpt|uce>/submit_pathway_analysis.pbs.sh` submits one ORA job per finished run. Each writes `<layer dir>/pathway_analysis/ora_top{50,100,200}/annotations.csv`.
2. ORA maps Ensembl ids to gene symbols with `data/judge_feature_annotation/ensembl_to_symbol_perez_lupus.csv`. It is written from `var["feature_name"]` of `output/perez_lupus_batch4_asian_geneformer.h5ad` by `interpret_sae/judge_feature_annotation/export_ensembl_map.py`. Copy it to `/g/data/gz33/beyond_gene_ontology/data/judge_feature_annotation/`.
3. LLM annotation and the SapBERT comparison with ORA run on a Mac, for the selective features of every run: `judge_feature_annotation/llm_annotate_selective_features.sh`, then `judge_feature_annotation/sapbert_score_selective_features.sh`. Both read each run's results from a local copy of the run folder, set at the top of each script.
