# scfm_interpretability

Using Sparse autoencoders (SAEs) to decompose and interpret token embeddings of single-cell foundation models.

The pipeline in brief:

1. Runs inferrence using pretrained Geneformer, scGPT and UCE on a single-cell dataset and saves the embedding of every token.
2. Trains a BatchTopK SAE on those embeddings (`dictionary_learning`, 16× expansion, k = 80).
3. Scores how well each SAE feature separates a biological group from a control group using AUROC.
4. Extract gene set constituting each feature and annotate them using GO and KEGG over-representation analysis (ORA) and LLM.
5. Compare LLM's annotations against ORA terms using SapBERT text embeddings.

## Datasets

| Dataset | Comparison | Models | Scripts |
|---|---|---|---|
| K562 essential-gene Perturb-seq (Replogle et al. 2022) | Each CRISPRi perturbation against the non-targeting cells | Geneformer V2-316M, scGPT human, UCE | `code/scripts/k562_essential/` |
| Perez et al. 2022 lupus PBMCs (cohort 4, Asian donors) | SLE against healthy, within each cell type | Geneformer V2-316M, scGPT human, UCE | `code/scripts/perez_lupus/` |
| Pelka et al. 2021 colorectal cancer (flowcell HG2HCCCXY, unsorted samples) | Tumour against normal, within each cell type | Geneformer V2-104M CLcancer, scGPT pan-cancer, UCE | `code/scripts/crc_pelka2021/` |

For K562, the model runs are accompanied with two negative controls: the same model with untrained weights, and the real SAE embeddings with the shuffled token metadata.

### Data sources

- **K562:** raw-count h5ad (`K562_essential_raw_singlecell_01.h5ad`) from the processed datasets released with Replogle et al. 2022. 
`data/perturbation_map.csv` maps each perturbation to its target gene, extracted from the paper's supplementary table.
- **Perez lupus:** the CELLxGENE release of Perez et al. 2022.
- **Pelka CRC:** the CELLxGENE release of Pelka et al. 2021, plus its SRA run table, which gives the flowcell of each 10x channel.

## Layout

```
code/
  token_embedding/            tokenisation and token-embedding extraction, one folder per model
    common.py                 module shared by all three models
  extract_background_genes/   module for extracting background genes for ORA
  train_sae/                  SAE training, SAE health checks, and one config per model
  interpret_sae/              SAE embedding aggregation, AUROC calculation, and gene sets extraction
    judge_feature_annotation/ ORA, LLM annotation, and SapBERT scoring
  notebooks/                  data preprocessing for each dataset
  scripts/<dataset>/
    pbs/                      PBS job scripts for every stage (written for NCI Gadi)
    judge_feature_annotation/ scripts for calling LLM annotation and SapBERT scoring
envs/                         one uv environment per stage
data/perturbation_map.csv     K562 perturbation-to-gene map
```

Each dataset has its own full copy of the cluster scripts. The Perez and Pelka folders have a README listing what differs from the dataset they were copied from.

## Environments

Each stage has its own [uv](https://docs.astral.sh/uv/) environment because the three models require different versions of pytorch and Python.

| Environment | Venv | Used for |
|---|---|---|
| `pyproject.toml` (repo root) | `.venv` | notebooks, LLM annotation, SapBERT scoring |
| `envs/geneformer/` | `.venv-geneformer` | Geneformer tokenisation and embedding extraction |
| `envs/scgpt/` | `.venv-scgpt` | scGPT tokenisation and embedding extraction |
| `envs/uce/` | `.venv-uce` | UCE preparation and embedding extraction |
| `envs/sae/` | `.venv-sae` | SAE training, `interpret_sae`, ORA |

```bash
uv sync                          # root environment, .venv
bash envs/geneformer/setup.sh    # Linux only
bash envs/scgpt/setup.sh         # Linux with CUDA; on a Mac use envs/scgpt/setup_mac.sh
bash envs/uce/setup.sh
bash envs/uce/fetch_uce.sh <dest_dir>   # UCE's code and model files, about 15GB
bash envs/sae/setup.sh
```

To download the pretrained models, use the following::

- Geneformer: `envs/geneformer/download_model_data.py`.
- scGPT: download the `scGPT_human` or `scGPT_pancancer` see google drive checkpoint folder from the scGPT repository.
- UCE: `envs/uce/fetch_uce.sh`.

Run each module with its own venv's Python, for example `.venv-sae/bin/python -m train_sae.train_sae --help`, with `code/` on `PYTHONPATH`.

LLM annotation requires `ANTHROPIC_API_KEY` from the environment or from a `.env` file at the repo root.

### Tests

```bash
bash envs/run_tests.sh
```

This runs each environment's tests in its own venv and skips any venv that has not been built.

## Running the pipeline

The job scripts are written for PBS on NCI Gadi. Paths, project code and the queues are set at the top of each script, so change those if you need to run this on a different system or project.

For one model and one or more layers, `pbs/<model>/submit_pipeline.pbs.sh` submits all the stages as a series of dependent jobs:

1. **tokenise** (UCE: **prepare**): prepare the h5ad file into model inputs. Runs once per dataset.
2. **embed**: extract every token's embedding at a chosen layer. Store output into `embeddings.zarr`.
3. **train_sae**: train SAE on that embedding.
4. **eval_sae**: SAE health checks (`dictionary_learning`'s `evaluate()`) on 10% to 100% of the samples in the embedding.
5. **aggregate_activations**: aggregate each feature's activations per cell and per gene as an 8-task array job.
6. **merge_and_score**: merge the array tasks and compute each feature's AUROC for each biological group.
7. **build_gene_sets**: per-gene statistics for every feature, from which each feature's top genes are extracted.

```bash
bash code/scripts/k562_essential/pbs/geneformer/submit_pipeline.pbs.sh 17
# restrict where to stop the pipeline
STOP_AFTER=eval_sae bash code/scripts/k562_essential/pbs/geneformer/submit_pipeline.pbs.sh 17
```

Each stage is skipped if its output already exists. 
After a failure, fix the problem and run the same command again.
Delete the previous output files if necessary.

Feature annotation can only be run after after the pipeline:

1. `qsub pbs/<model>/extract_background_genes.pbs.sh` extracts ORA background genes.
2. `bash pbs/<model>/submit_pathway_analysis.pbs.sh` runs GO and KEGG ORA on every feature's top 50, 100 and 200 genes.
3. On a local computer, annotate features with Claude, then score each annotation against the feature's ORA terms with SapBERT. The scripts are in `code/scripts/<dataset>/judge_feature_annotation/`: each `llm_annotate_*.sh` writes the annotations for one set of features, and the matching `sapbert_score_*.sh` scores them. Set the input and output paths at the top of each script before running it.

## Acknowledgement

The authors acknowledge the provision of computing and data resources provided by the Australian BioCommons Leadership Share (ABLeS) program. This program is co-funded by Bioplatforms Australia (enabled by NCRIS), the National Computational Infrastructure and Pawsey Supercomputing Research Centre.
