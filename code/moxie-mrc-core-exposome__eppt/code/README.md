# EPPT: Exposome Perturbation Post-Trainer

![Overview of the EPPT architecture.](https://github.com/moxie-mrc-core-exposome/eppt/raw/HEAD/resources/Figure_1.png)

EPPT is a multimodal cross-attention framework for predicting single-cell transcriptomic log fold-change (LFC) responses to chemical perturbations, including held-out compounds.

For more details:
* [Paper](https://doi.org/10.64898/2026.12.11.773245)
* [Data, Embeddings, and Checkpoints (Zenodo)](https://doi.org/10.5281/zenodo.24528756)

## Abstract
Accurate prediction of the cellular response to chemical perturbation is an open problem. Methods, ranging from task methods to fine-tuned single cell foundation models (FMs), have seen increasing success but continue to inaccurately infer gene expression following perturbation. Biological priors can improve perturbation response prediction, yet their integration with single cell FMs remains underexplored. The Exposome, the sum of environmental exposures an individual experiences over their life-course, poses a complex prediction challenge as it encapsulates multifactorial, dose varying, and temporarily sensitive chemical perturbations. Despite this, cellular chemical exposure lends itself towards perturbation modelling techniques. Here we introduce Exposome Post-Trainer (EPPT), a cell type and perturbation-aware model-fusion trainable framework designed to predict gene level expression log2 fold changes at the single cell level. Our results show that EPPT delivers state-of-the-art unseen-drug perturbation prediction across distinct cellular contexts, surpassing machine learning baselines as well as established and current state-of-the-art chemical perturbation prediction methods. EPPT’s attribution analysis provides a proof of concept for examining how grouped perturbation information contributes to predicted gene expression responses. Together, EPPT provides a computational foundation for future single cell studies of the chemical exposome, with the potential to identify exposure-associated genes and cellular responses for experimental investigation.

## Installation

EPPT requires Python 3.10+ (pinned to 3.10 in [`.python-version`](https://github.com/moxie-mrc-core-exposome/eppt/blob/HEAD/.python-version)). We recommend [`uv`](https://docs.astral.sh/uv/) to reproduce the environment in [`uv.lock`](https://github.com/moxie-mrc-core-exposome/eppt/blob/HEAD/uv.lock):

```bash
git clone https://github.com/moxie-mrc-core-exposome/eppt.git
cd eppt
uv sync
```

Alternatively, install into a standard virtual environment with `pip`:

```bash
python3.10 -m venv .venv
source .venv/bin/activate
pip install torch torch-geometric performer-pytorch captum decoupler networkx pandas pytdc shap wandb pytest
```

Verify the installation by running the unit tests from the repository root:

```bash
PYTHONPATH=.:src .venv/bin/pytest tests/
```

## Data and Embeddings

Preprocessed single-cell datasets (`Sci-Plex-3` and `D-SPIN`), precomputed `scGPT`, `BulkFormer`, `STRING` GNN, and `TRRUST` GNN embeddings, curated CTD gene lists, split files, and trained checkpoints are available on [Zenodo](https://doi.org/10.5281/zenodo.24528756).

Scripts use either CLI flags or top-of-file path constants initialized to `path/to/...` placeholders (or repository-relative `datasets/` and `model_output/` paths). Run all commands from the repository root with `PYTHONPATH=.:src`.

## Training

Core model and training modules are in `src/eppt/`. Training entry-points are in `scripts/training_scripts/`. Training scripts log to Weights & Biases (`wandb`); set `WANDB_MODE=disabled` or pass `--dry-run` to run without logging.

**Sci-Plex-3 LODO** (`scripts/training_scripts/sciplex-3_run_lodo.py`):

```bash
# Verify fold cell counts without training
PYTHONPATH=.:src .venv/bin/python scripts/training_scripts/sciplex-3_run_lodo.py --dry-run

# Train selected held-out drug folds (omit --drugs for all default folds)
PYTHONPATH=.:src .venv/bin/python scripts/training_scripts/sciplex-3_run_lodo.py \
    --drugs "(+)-JQ1" "Resveratrol" "MC1568" \
    --epochs-phase1 15 \
    --epochs-phase2 10 \
    --batch-size 64
```

**D-SPIN PBMC LODO** (`scripts/training_scripts/d-spin_run_lodo.py`):

```bash
PYTHONPATH=.:src .venv/bin/python scripts/training_scripts/d-spin_run_lodo.py \
    --split-mode cell \
    --epochs 25 \
    --batch-size 64 \
    --checkpoint-dir model_output/dspin_lodo
```

## Baseline and SOTA Benchmarking

Code to evaluate EPPT against ML baselines (`no_change`, `context_mean`, `scgpt_knn`, `pca_knn`, `random_knn`, `string_gnn`) and perturbation models (`scBalFlow`, `chemCPA`, `CellGemma`) can be found in `scripts/model_result_comparison/`.

```bash
# LODO ML baseline comparison
PYTHONPATH=.:src .venv/bin/python scripts/model_result_comparison/compare_lodo_baselines.py \
    --h5ad path/to/d-spin_processed.h5ad \
    --lodo-dir path/to/lodo_checkpoints \
    --output-csv model_output/baseline_comparison/lodo_baseline_summary.csv

# Unified LODO SOTA comparison (scBalFlow & chemCPA)
PYTHONPATH=.:src .venv/bin/python scripts/model_result_comparison/compare_lodo_sota_models.py \
    --output-dir model_output/baseline_comparison/lodo_sota_comparison \
    --resume
```

Scripts for the D-SPIN 3-suite CellGemma comparison (`cellgemma_dspin_3suite_lib.py`, `run_cellgemma_dspin_lodo.py`, `score_cellgemma_dspin_3suites.py`) are in `scripts/model_result_comparison/helpers/`.

Changed-gene tail metrics (`|LFC| > 1.0`), tail AUPRC, and paired significance tests are in `scripts/changed_metrics/`:

```bash
PYTHONPATH=.:src .venv/bin/python scripts/changed_metrics/changed_metrics_by_tail.py \
    --gene-dir model_output/baseline_comparison/per_cell_gene_lfc \
    --out model_output/baseline_comparison/changed_tail_metrics.csv
```

## Interpretability and MoA Stratification

Code for cross-attention analysis, attention ablation, and drug-level SHAP attribution can be found in `scripts/attention_analysis/`. Mechanism-of-action (MoA) stratification analysis and the curated `drug_moa.csv` table (for our Sci-Plex-3 example) are in `scripts/drug_stratification_analysis/`:

```bash
PYTHONPATH=.:src .venv/bin/python scripts/drug_stratification_analysis/analyse_moa_stratification.py \
    --per-drug-csv path/to/lodo_per_drug_metrics.csv \
    --output-dir model_output/drug_stratification_comparison
```

## Data Preprocessing and Context Embeddings

To rebuild upstream inputs from raw public sources instead of using the Zenodo artifacts:
* **SciPlex-3 ETL and CTD filtering:** `scripts/sciplex_etl/`
* **D-SPIN PBMC ETL and CTD alignment:** `scripts/d-spin_etl/`
* **BulkFormer feature extraction:** `scripts/bulkformer_etl/` and [BulkFormer 147M](https://github.com/KangBoming/BulkFormer/blob/main/README.md)
* **STRING / TRRUST GNN pretraining:** `src/eppt/string_graph/` and [GenBio's train_gnn](https://github.com/genbio-ai/foundation-models-perturbation)
* **LFC tail-compression calibration:** `scripts/training_scripts/calculate_erhard_LFC.py`


## License

Provided under the [Apache License 2.0](https://github.com/moxie-mrc-core-exposome/eppt/blob/HEAD/LICENSE).

## Reference

Please consider citing our paper:

```bibtex
@article{eppt2026,
  title={{EPPT}: Combining foundation models with database knowledge to predict the cellular effect of chemical perturbations},
  author={Daw, Rufus H and Rattray, Magnus},
  journal={bioRxiv},
  year={2026},
  elocation-id={2026.12.11.773245},
  doi={10.64898/2026.12.11.773245},
  url={https://www.biorxiv.org/content/10.64898/2026.12.11.773245v1}
}
```
