# Ripple: Post-Training Language Models to Predict Genetic and Chemical Perturbation Responses as Gene Sets

Official code, training datasets, and benchmark splits for **Ripple**, a three-stage post-training framework for closed-book, single-pass generation of directional differentially expressed gene (DEG) sets with mechanistic reasoning across CRISPRi and small-molecule perturbation screens.

<p align="center">
  <img src="https://github.com/Ori-Replication/Ripple/raw/HEAD/assets/fig1_overview.png" width="100%" alt="Ripple Overview" />
</p>

## Overview

Given a cell-line context (tissue, driver mutations, top-200 control-expressed genes) and a perturbation (CRISPRi target gene or small-molecule drug), **Ripple-9B** reasons inside `<think>` and generates ranked **upregulated** and **downregulated** official HGNC gene sets in a single pass—without per-gene querying or inference-time retrieval.

**Three-stage post-training recipe (from `Qwen/Qwen3.5-9B`):**
1. **Stage 1 — Relational biological knowledge SFT** (`11,604` examples, 2 epochs): Regulons, organelle-to-sensor causal bridges, genotype epistasis context rules, anti-hub specificity contrasts, and linked gene/drug entity cards.
2. **Stage 2 — Dual-modality reasoning-trace SFT** (`4,076` examples, 1 epoch): Genetic + chemical perturbation reasoning traces combined with Stage-1 knowledge replay.
3. **Stage 3 — Unified DAPO reinforcement learning** (`3,785` training perturbations, 60 steps in `verl`): Specificity-aware directional set reward combining `Dir-IDF-F1`, `SpecF1`, `UP-IDF-F1`, `Dir-F1`, and `NDCG@20` with validity and anti-hub frequency penalties.

## Repository Structure

```text
Ripple/
├── assets/
│   └── fig1_overview.png               # Framework overview figure
├── data/
│   ├── sft/
│   │   ├── sft_stage1_world_knowledge.parquet   # Stage 1 relational knowledge (11,604 examples)
│   │   ├── sft_stage2_dual_modality.parquet     # Stage 2 traces + replay (4,076 examples)
│   │   └── dataset_audit.json                   # Dataset audit summary
│   ├── rl/
│   │   ├── train_unified_gene_drug.parquet      # Stage 3 RL pool (1,849 CRISPRi + 1,936 drug)
│   │   └── val_unified_gene120_drug60.parquet   # Online validation set
│   ├── benchmark/                               # Full evaluation suite (3,045 test + 120 val)
│   │   ├── val_hct116_120.jsonl                 # HCT116 validation (120)
│   │   ├── test_hct116_160.jsonl                # HCT116 test (160)
│   │   ├── ood_rpe1_full_903.jsonl              # RPE1 OOD cell line (903)
│   │   ├── ood_jurkat_full_878.jsonl            # Jurkat OOD cell line (878)
│   │   ├── drug_unseen_full_400.jsonl           # 50 unseen drugs × 8 training lines (400)
│   │   ├── drug_ood_cl_full_584.jsonl           # 292 drugs × A549 & HT-29 (584)
│   │   └── census_manifest.json
│   ├── train_denoised/                          # Denoised training DEG tables (gzip JSONL)
│   │   ├── v3_gene_train_denoised.jsonl.gz      # 1,849 CRISPRi perturbations
│   │   └── v3_drug_train_denoised.jsonl.gz      # 1,936 Tahoe-100M drug perturbations
│   └── metadata/                                # Frequency priors, control top-200, HGNC table
├── src/
│   ├── hgnc.py                         # Official HGNC symbol & alias loader
│   ├── parsing.py                      # Structured DEG JSON & <think> parser
│   └── prompts.py                      # Prompt builders for genetic & chemical screens
├── training/
│   ├── run_sft_fsdp.py                 # 4-GPU PyTorch FSDP BF16 SFT trainer
│   ├── run_stage1_sft.sh               # Stage 1 launcher
│   ├── run_stage2_sft.sh               # Stage 2 launcher
│   ├── run_stage3_dapo.sh              # Stage 3 unified DAPO launcher
│   ├── run_dapo_core.sh                # verl DAPO runner
│   └── reward_ripple.py                # Specificity-aware directional set reward
├── data_synthesis/                     # Teacher synthesis & dataset construction scripts
│   ├── anchors.py
│   ├── synth_world_knowledge.py
│   ├── synth_entity_cards.py
│   ├── synth_stage2_cot.py
│   └── build_sft_datasets.py
├── evaluation/
│   ├── metrics.py                      # Dir-IDF-F1, SpecF1, P@20, NDCG@20, DirAcc, Wilcoxon+Holm
│   ├── go_enrichment_eval.py           # Fisher exact test + BH-FDR GO ORA
│   ├── eval_vllm_4gpu.py               # vLLM batched inference across all 6 tracks
│   ├── run_fair_baselines.py           # Prompt-aligned K=22 Random / Global / Ridge / scVI-Latent
│   ├── analyze_results.py              # Full metric & significance aggregation
│   └── run_go_ora.py                   # Pathway-level GO agreement runner
└── paper/
    ├── paper_numbers.json              # Verified paper metrics
    ├── build_tables.py                 # Reproduce all LaTeX tables
    └── make_figures.py                 # Reproduce Figures 2–4
```

## Installation

```bash
git clone https://github.com/Ori-Replication/Ripple.git
cd Ripple
pip install -r requirements.txt
```

> Stage 3 RL uses [`verl`](https://github.com/volcengine/verl) (`v0.10.0`) with `vllm`. If `verl` is installed from a local checkout rather than site-packages, set `export VERL_REPO=/path/to/verl`.

## Quickstart

### 1. Three-Stage Post-Training (4 × A100-80GB)

```bash
# Stage 1: Relational biological knowledge SFT (2 epochs, ~11.6k examples)
BASE_MODEL=Qwen/Qwen3.5-9B bash training/run_stage1_sft.sh

# Stage 2: Dual-modality reasoning-trace SFT + knowledge replay (1 epoch, ~4.1k examples)
STAGE1_MODEL=outputs/ripple_9b_stage1 bash training/run_stage2_sft.sh

# Stage 3: Unified dual-modality DAPO (60 steps, 8 rollouts/prompt)
MODEL_PATH=outputs/ripple_9b_stage2 bash training/run_stage3_dapo.sh
```

### 2. Evaluation & Prompt-Aligned Baselines

```bash
# Run prompt-aligned, budget-matched (K=22) tabular baselines (Random, Global frequency, Ridge)
python evaluation/run_fair_baselines.py --no_scvi

# Evaluate a trained checkpoint across all 3,045 test + 120 val perturbations with vLLM
python evaluation/eval_vllm_4gpu.py --model outputs/ripple_9b_stage3/<run>/actor/huggingface
```

> To also train the `scVI-Latent` baseline (`--no_scvi` omitted), download the Arc Institute PIE pseudobulk DE parquet tables for Replogle–Nadig, X-Atlas/Orion, and Tahoe-100M into `data/{xatlas,replogle,tahoe}_pie_v3/de/`.

### 3. Reproduce Paper Tables & Figures

```bash
python paper/build_tables.py   # Writes LaTeX tables to paper/tables/
python paper/make_figures.py   # Writes Figures 2–4 to paper/figures/
```

## Main Results Summary

Prompt-aligned, budget-matched ($K=22$, 100% coverage) results across generalization groups (Dir-IDF-F1 / SpecF1, $\times 100$):

| Method | Gene ID-S | Gene ID-U | Gene OOD-CL | **Gene D-OOD** | Drug ID-U | Drug OOD-CL | **Drug D-OOD** |
|---|---:|---:|---:|---:|---:|---:|---:|
| Global frequency | 1.08 / 0.00 | 0.75 / 0.00 | 1.47 / 0.00 | 1.86 / 0.00 | 1.92 / 0.00 | 1.42 / 0.00 | **1.52** / 0.00 |
| scVI-Latent | 1.12 / 0.83 | 0.85 / 0.91 | 1.31 / 0.23 | 1.41 / 0.20 | 1.57 / 0.15 | 1.05 / **0.21** | 0.62 / 0.17 |
| Ridge | **6.82** / **4.87** | **2.35** / **2.62** | **2.95** / **0.65** | **1.98** / 0.00 | **2.27** / **0.69** | **2.69** / 0.19 | 1.27 / 0.01 |
| **Ripple-9B (SFT)** | 2.45 / 1.76 | 0.41 / 0.36 | 1.07 / 0.25 | 1.27 / **0.22** | 0.40 / 0.16 | 0.37 / 0.14 | 0.35 / 0.16 |
| **Ripple-9B (RL)** | 2.83 / 2.04 | 0.94 / 0.88 | 1.24 / 0.15 | 1.61 / 0.10 | 0.63 / 0.19 | 0.59 / 0.17 | 0.56 / **0.20** |

## Citation

```bibtex
@article{hong2026ripple,
  title={Ripple: Post-Training Language Models to Predict Genetic and Chemical Perturbation Responses as Gene Sets},
  author={Hong, Mutian},
  journal={arXiv preprint},
  year={2026}
}
```

## License

This project is released under the [MIT License](https://github.com/Ori-Replication/Ripple/blob/HEAD/LICENSE). Source differential-expression tables are derived from public single-cell perturbation atlases (Replogle–Nadig, X-Atlas/Orion, Tahoe-100M via Arc Institute PIE) and HGNC; please follow their respective data licenses.
