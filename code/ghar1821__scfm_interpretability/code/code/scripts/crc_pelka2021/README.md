# Pelka colorectal cancer cluster scripts (Gadi / PBS)

Pelka et al. 2021 colorectal cancer, restricted to sequencing flowcell HG2HCCCXY and unsorted samples. It has 31,318 cells: 22,408 from tumour (colon adenocarcinoma) and 8,910 from normal colon. Tumour is compared with normal within each cell type. Only the pretrained models are run, with no negative controls.

These scripts are a copy of `code/scripts/perez_lupus/` with the dataset-specific values changed. The stages and how to submit them are the same.

What differs from Perez:

| Script | Change |
|---|---|
| `geneformer/tokenise.pbs.sh` | Input `data/pelka_crc_HG2HCCCXY_geneformer.h5ad` |
| `geneformer/embed.pbs.sh` | Model `Geneformer-V2-104M_CLcancer`, the cancer-tuned Geneformer: 12 layers of 768 dims, with the same gene dictionaries as V2-316M |
| `geneformer/submit_pipeline.pbs.sh`, `geneformer/submit_pathway_analysis.pbs.sh` | Layers 4 and 11 of 12: a third of the way through, and the second-to-last. The default is 11 |
| `train_sae/train_sae.pbs.sh` | Geneformer reads `train_sae/config_geneformer_cancer.json`, which sets `activation_dim` to 768. With `dict_size` 16 the SAE has 12,288 features |
| `scgpt/tokenise.pbs.sh`, `scgpt/embed.pbs.sh` | Model `scGPT_pancancer`. It has the same shape as `scGPT_human` (12 layers, 512 dims, `max_seq_len` 1200, 51 bins), so `MAX_LEN=1200` and `train_sae/config_scgpt.json` are unchanged. Input `data/pelka_crc_HG2HCCCXY_scgpt_preprocessed.h5ad` |
| `uce/prepare.pbs.sh` | Input `data/pelka_crc_HG2HCCCXY_geneformer.h5ad` (raw counts). UCE has no cancer model, so it uses the same model as Perez |
| `interpret_sae/merge_and_score.pbs.sh` | `--control_label normal` and `--compare_within comparison_cell_type`, using `data/pelka_crc_HG2HCCCXY_cell_metadata.csv` |
| `interpret_sae/pathway_analysis.pbs.sh`, `judge_feature_annotation/llm_annotate_selective_features.sh` | Ensembl-to-symbol map `ensembl_to_symbol_crc_pelka2021.csv` |
| everything | Output root `.../crc_pelka2021`, logs in `pbs_log/crc_pelka2021/`, job names `pelka_*` |

This dataset also has scripts that run the pipeline in fewer, longer jobs, for when the GPU queues are busy:

- `<model>/submit_pipeline_cpu.sh` runs every stage on the CPU-only normal queue.
- `scgpt/submit_pipeline_one_gpu_job.sh` and `uce/submit_pipeline_one_gpu_job.sh` run embedding, SAE training and aggregation in one GPU job.

Both write to the same paths as `submit_pipeline.pbs.sh`.

The inputs are written by `code/notebooks/crc_pelka2021/preprocess_pelka_data.ipynb` into `output/`. Copy them to `/g/data/gz33/beyond_gene_ontology/data/` before submitting. Download the cancer Geneformer on Gadi first with `envs/geneformer/download_model_data.py`, and copy `scGPT_pancancer` to `/g/data/gz33/beyond_gene_ontology/data/`.

**Resources.** The walltime, memory and CPU requests are the same as for Perez. Pelka is smaller on every count, so they are generous: 31,318 cells against 186,037, and about 32M UCE tokens per layer against 191M.

On this flowcell, tumour libraries were sequenced on lanes 1–7 and normal libraries on lane 8. Comparing within cell types removes composition effects, but not patient or lane effects.

## Feature annotation

This works as for Perez (see `code/scripts/perez_lupus/README.md`).

1. ORA runs on Gadi. `qsub pbs/<geneformer|scgpt>/extract_background_genes.pbs.sh` writes each model's background genes. For UCE, `uce/embed.pbs.sh` writes them itself. Then run `bash pbs/<geneformer|scgpt|uce>/submit_pathway_analysis.pbs.sh`.
2. ORA maps Ensembl ids to gene symbols with `data/judge_feature_annotation/ensembl_to_symbol_crc_pelka2021.csv`. It is written from `var["feature_name"]` of `output/pelka_crc_HG2HCCCXY_geneformer.h5ad` by `interpret_sae/judge_feature_annotation/export_ensembl_map.py`. Copy it to `/g/data/gz33/beyond_gene_ontology/data/judge_feature_annotation/`.
3. LLM annotation and the SapBERT comparison run on a Mac: `judge_feature_annotation/llm_annotate_selective_features.sh`, then `judge_feature_annotation/sapbert_score_selective_features.sh`. Both read each run's results from a local copy of the run folder, set at the top of each script.
