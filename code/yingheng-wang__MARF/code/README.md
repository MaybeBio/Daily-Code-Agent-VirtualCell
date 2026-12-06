# MARF: Mapping Whole-Slide Gene Expression from H&E Histology with Morphology-Anchored Anisotropic Bridge Flow

[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776ab.svg)](https://www.python.org/)
[![PyTorch 2.1+](https://img.shields.io/badge/PyTorch-2.1%2B-ee4c2c.svg)](https://pytorch.org/)
[![Dataset: HEST-1k](https://img.shields.io/badge/HuggingFace_🤗-HEST--1k_Benchmark-orange)](https://huggingface.co/datasets/MahmoodLab/hest-bench)
[![Encoder: UNI](https://img.shields.io/badge/HuggingFace_🤗-UNI_Weights-yellow)](https://huggingface.co/MahmoodLab/UNI)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

Predicting whole-slide spatial transcriptomics (ST) from routine H&E histology is challenging because gene expression reflects both local cellular morphology and anisotropic cell–cell interactions across histological compartments. Existing whole-slide flow matching models transport from uninformative blind priors and allow each spot to read its own noisy state at high flow time *t*, causing multi-step ODE refinement to collapse and blurring sharp tissue boundaries. ***MARF*** (Morphology-Anchored Anisotropic Bridge Flow) decomposes spatial gene expression into a cell-intrinsic morphology baseline and a strictly neighbor-driven anisotropic spatial flow. By anchoring the prior distribution near the image-predicted baseline, blocking self-state leakage (`j != i`), gating local message passing by morphological similarity, and coupling spots through an *O*(*N*·*R*) global niche bridge, MARF turns multi-step ODE integration into genuine iterative spatial refinement across all 10 HEST-1k cancer cohorts while running cleanly within 10 GB VRAM on slides with over 20,000 spots.

In this repo, we provide:

* **MARF**
    1. **Morphology-Anchored Conditional Bridge**: anchors the flow prior at *x*₀ ~ 𝒩(sg(*μ*(*I*)), diag((*α*·*σ*ᵣ)²)) with EMA-calibrated per-gene residual scales and directly predicts full expression *X*₁, shortening transport distance without additive bias lock-in.
    2. **Neighbor-Only Anti-Self-Copy Flow (`j != i`)**: removes spot *i*'s own noisy state *x*ₜ[*i*] from its self-token and edge contrast so spatial updates flow strictly from neighbors, unlocking constructive multi-step ODE refinement (25× higher ΔODE gain).
    3. **Strictly *E*(2)- and Scale-Invariant Anisotropic Hierarchical Manifold**: combines median-spacing-normalized distance RBFs (*d*ᵢⱼ/*d*₀), learnable per-head morphological conductivity gates, an *O*(*N*·*R*) whole-slide niche bridge, multi-scale per-layer readouts, and low-rank gene–gene co-expression refinement.
    4. **Structure-Preserving Objective**: jointly optimizes flow-matching MSE, morphology anchor loss, differentiable per-slide per-gene Pearson correlation, and local k-NN spatial gradient consistency.
* **Evaluation**: per-gene PCC, median *L*₂ / *R*², single-sample Euler and NFE=1 comparisons, multi-step ODE refinement gain (ΔODE), plus mechanistic biology diagnostics (Moran's *I* MAE, gene–gene co-expression correlation, top-25% boundary PCC, and multi-sample uncertainty calibration).
* **Reproduction**: named YAML presets covering Full MARF and every component ablation, plus `reproduce.py` for the 10-cohort HEST-1k benchmark and 3-seed statistical study.
* **Data & Checkpoints**: scripts and direct links to download the public [HEST-1k benchmark](https://huggingface.co/datasets/MahmoodLab/hest-bench) and pathology foundation encoders ([UNI](https://huggingface.co/MahmoodLab/UNI), [Prov-GigaPath](https://huggingface.co/prov-gigapath/prov-gigapath)); raw datasets and checkpoints are excluded from git (see [Getting Started](#getting-started)).

## Main Results

All experiments follow the official HEST-1k patient-stratified K-fold splits using frozen UNI (`uni_v1_official`, 1024-d) patch embeddings and the top 50 highly variable genes (`var_50genes.json`, `log1p`-normalized).

### 10-Cohort HEST-1k Benchmark (72 Whole-Slide Images)

Comparison between the STFlow baseline and **MARF** (`marf_full` preset, 5-step ODE) across all 10 HEST-1k cancer cohorts. ΔODE denotes 5-step PCC minus 1-step (NFE=1) PCC.

| Cohort | Organ | STFlow PCC (↑) | **MARF PCC (↑)** | Δ PCC | STFlow Bnd PCC (↑) | **MARF Bnd PCC (↑)** | STFlow ΔODE | **MARF ΔODE** |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `LUNG` | Lung | 0.6059 | **0.6138** | +0.0079 | 0.6656 | **0.6700** | -0.0010 | **+0.0005** |
| `HCC` | Liver | 0.1196 | **0.1387** | +0.0191 | 0.1610 | **0.1863** | +0.0004 | **+0.0146** |
| `COAD` | Colon | 0.3194 | **0.3423** | +0.0229 | 0.3149 | **0.3604** | +0.0028 | **+0.0064** |
| `SKCM` | Melanoma | 0.7117 | **0.7143** | +0.0026 | **0.7246** | 0.7239 | -0.0038 | **+0.0012** |
| `PAAD` | Pancreas | 0.4922 | **0.4948** | +0.0026 | 0.5453 | **0.5516** | +0.0001 | **+0.0009** |
| `READ` | Rectum | 0.2325 | **0.2602** | +0.0277 | 0.2707 | **0.3267** | +0.0001 | **+0.0050** |
| `LYMPH_IDC` | Lymph Node | 0.2923 | **0.3246** | +0.0323 | 0.2935 | **0.3381** | -0.0006 | **+0.0147** |
| `IDC` | Breast | 0.5904 | **0.6009** | +0.0105 | 0.6097 | **0.6216** | -0.0007 | **+0.0037** |
| `PRAD` | Prostate | 0.3969 | **0.4222** | +0.0253 | 0.3458 | **0.3772** | +0.0079 | **+0.0381** |
| `CCRCC` | Kidney | **0.3215** | 0.3042 | -0.0173 | 0.1968 | **0.2034** | -0.0005 | **+0.0394** |
| **10-Cohort Mean** | **All 10** | **0.4082** | **0.4216** | **+0.0134** | **0.4128** | **0.4359** | **+0.0005** | **+0.0124** |

Across all 10 cohorts, MARF improves mean spatial PCC by **+0.0134** (9/10 wins, paired *t* = 2.805, *p* = 0.0205; Wilcoxon *p* = 0.0195), boundary PCC by **+0.0231** (9/10 wins, paired *t* = 3.603, *p* = 0.0057; Wilcoxon *p* = 0.0039), and achieves strictly positive multi-step ODE refinement on **10/10 cohorts** (+0.0124 vs. +0.0005).

### 3-Seed Statistical Reproducibility (6 Core Cohorts)

Means ± standard deviations across three independent training seeds (`seed = 1, 2, 3`) on `LUNG`, `HCC`, `COAD`, `SKCM`, `PAAD`, and `READ`:

| Cohort | STFlow (3 seeds) | **MARF (3 seeds)** | Δ PCC |
|---|---:|---:|---:|
| `LUNG` | 0.6065 ± 0.0011 | **0.6152 ± 0.0012** | +0.0087 |
| `HCC` | 0.1135 ± 0.0044 | **0.1373 ± 0.0031** | +0.0239 |
| `COAD` | 0.3157 ± 0.0028 | **0.3420 ± 0.0079** | +0.0263 |
| `SKCM` | 0.7058 ± 0.0068 | **0.7134 ± 0.0023** | +0.0076 |
| `PAAD` | 0.4956 ± 0.0031 | **0.5001 ± 0.0037** | +0.0045 |
| `READ` | 0.2325 ± 0.0114 | **0.2542 ± 0.0060** | +0.0217 |
| **6-Cohort Mean** | **0.4116 ± 0.0015** | **0.4270 ± 0.0003** | **+0.0154** |

### Component Ablation Study (6-Cohort Mean)

| Configuration | Preset | Spatial PCC (↑) | 1-Sample Euler (↑) | ΔODE | Boundary PCC (↑) | Gene Co-exp (↑) |
|---|---|---:|---:|---:|---:|---:|
| STFlow Baseline | — | 0.4135 | 0.4131 | -0.0002 | 0.4470 | 0.5382 |
| Anisotropic Manifold (w/ self-state, ZINB) | `marf_self_zinb` | 0.4131 | 0.4081 | +0.0010 | 0.4486 | 0.5185 |
| + Neighbor-Only Flow (`j != i`), pure MSE | `marf_pure_mse` | 0.4207 | 0.4207 | +0.0029 | 0.4566 | 0.5254 |
| + Structure Loss (w/o Global Niche) | `marf_no_niche` | 0.4251 | 0.4247 | +0.0044 | 0.4620 | 0.5194 |
| + Global Niche Bridge (ZINB prior) | `marf_neighbor_only` | 0.4240 | 0.4232 | +0.0044 | 0.4686 | 0.5361 |
| **Full MARF (+ Conditional Bridge)** | **`marf_full`** | **0.4273** | **0.4270** | **+0.0048** | **0.4698** | **0.5589** |

<a name="code-organization"></a>
## Code Organization

1. `train.py`: Preset-driven K-fold training CLI with resumable splits and hyperparameter overrides
2. `evaluate.py`: Standalone checkpoint evaluator reporting multi-step ODE, 1-sample Euler, NFE=1, ΔODE, and mechanistic metrics
3. `sample.py`: Whole-slide gene expression and predictive uncertainty generator from precomputed `.h5` embeddings
4. `reproduce.py`: Experiment suite launcher for the 10-cohort benchmark, 3-seed study, and ablations
5. `marf/`: Core package:
   - `config.py`: Typed configuration dataclasses and YAML preset inheritance resolver
   - `geometry.py`: Chunked exact *k*-NN graph builder, scale-normalized distances, radial encoding, Gaussian RBFs
   - `attention.py`: `MorphologyGatedLocalAttention` (`j != i` firewall) and *O*(*N*·*R*) `NicheContextBridge`
   - `backbone.py`: `SinusoidalTimeEncoder`, AdaLN `ManifoldLayer`, and `TissueManifoldNetwork`
   - `bridge.py`: `MorphologyBaseline`, `ResidualScaleTracker`, ZINB/Gaussian priors, Euler/Heun ODE integrators, and top-level `MARF` module
   - `objectives.py`: Flow-matching MSE, differentiable per-slide PCC loss, and spatial gradient consistency loss
   - `metrics.py`: Per-gene PCC/*L*₂/*R*², Moran's *I* MAE, gene co-expression, boundary PCC, uncertainty calibration, and K-fold aggregation
   - `data.py`: Standalone HEST-1k slide reader, spatial crop sampler, and explicit-mask batch collation
   - `engine.py`: Deterministic seeding, checkpointing, fold training loop, and multi-budget evaluation
6. `configs/`: Named model presets (`presets.yaml`) and HEST-1k cohort/encoder registry (`cohorts.yaml`)
7. `scripts/`: Public dataset/encoder downloader (`download_data.py`), standalone `timm` patch embedding extractor (`extract_embeddings.py`), and a parameterized Slurm template (`slurm/train.sbatch`)
8. `tests/`: CPU unit tests verifying exact *E*(2) + scale invariance, the strict `j != i` anti-self-copy firewall, and an end-to-end synthetic training/evaluation pipeline
9. `docs/`: [Data preparation guide](https://github.com/yingheng-wang/MARF/blob/HEAD/docs/DATA.md) and [reproduction guide](https://github.com/yingheng-wang/MARF/blob/HEAD/docs/REPRODUCING.md)

<a name="getting-started"></a>
## Getting Started

Create an environment (Python 3.10+, PyTorch 2.1+) and verify the installation with the CPU test suite:

```bash
conda create --name marf python=3.10 -y
conda activate marf
pip install -r requirements.txt
pip install -e . --no-deps
python -m unittest discover -s tests -v
```

### Datasets & Pretrained Encoders

Raw datasets and pathology foundation weights are not included in this repository. Download them directly from their official Hugging Face sources (see [docs/DATA.md](https://github.com/yingheng-wang/MARF/blob/HEAD/docs/DATA.md) for access terms and directory layout):

| Resource | Source | Purpose |
|---|---|---|
| **HEST-1k Benchmark** | [MahmoodLab/hest-bench](https://huggingface.co/datasets/MahmoodLab/hest-bench) | 10 cancer cohorts, AnnData (`adata/*.h5ad`), H&E patches (`patches/*.h5`), `var_50genes.json`, official K-fold splits |
| **UNI Encoder** (default) | [MahmoodLab/UNI](https://huggingface.co/MahmoodLab/UNI) | 1024-dim pathology ViT-L/16 foundation model |
| **Prov-GigaPath** (optional) | [prov-gigapath/prov-gigapath](https://huggingface.co/prov-gigapath/prov-gigapath) | 1536-dim pathology ViT-G/14 foundation model |

```bash
# Authenticate once with Hugging Face (required for gated MahmoodLab repos)
huggingface-cli login

# Download HEST-1k benchmark cohorts and UNI weights
python scripts/download_data.py --source-root data/hest --weights-root weights --encoders uni

# Extract UNI patch embeddings into data/embeddings/<COHORT>/uni_v1_official/fp32/<SLIDE>.h5
python scripts/extract_embeddings.py \
  --source-root data/hest \
  --embed-root data/embeddings \
  --cohorts all \
  --encoder uni_v1_official \
  --weights weights/uni/pytorch_model.bin
```

### Checkpoints

Trained MARF checkpoints are excluded from git due to file size.
- **Pretrained MARF checkpoints**: *(Link to be added upon public release — place downloaded `.pt` files under `checkpoints/<cohort>/fold_<k>/best.pt`.)*

Once downloaded (or after training locally), evaluate or generate whole-slide expression maps directly:

```bash
# Evaluate a checkpoint on a held-out fold
python evaluate.py \
  --ckpt checkpoints/LUNG/fold_0/best.pt \
  --cohort LUNG --fold 0 \
  --source-root data/hest --embed-root data/embeddings \
  --steps 5 --solver euler --num-samples 5

# Generate whole-slide expression & uncertainty maps (.npz)
python sample.py \
  --ckpt checkpoints/LUNG/fold_0/best.pt \
  --embed-h5 data/embeddings/LUNG/uni_v1_official/fp32/NCBI783.h5 \
  --out samples/NCBI783_pred.npz \
  --steps 5 --num-samples 5
```

## Reproducing Experiments

All model configurations are registered in [`configs/presets.yaml`](https://github.com/yingheng-wang/MARF/blob/HEAD/configs/presets.yaml) and can be launched via `train.py` or [`reproduce.py`](https://github.com/yingheng-wang/MARF/blob/HEAD/reproduce.py). See [docs/REPRODUCING.md](https://github.com/yingheng-wang/MARF/blob/HEAD/docs/REPRODUCING.md) for full details.

### Training

```bash
# Inspect all available presets
python train.py --list-presets

# Train Full MARF on a single cohort
python train.py \
  --preset marf_full \
  --cohorts LUNG \
  --source-root data/hest \
  --embed-root data/embeddings \
  --output-dir runs \
  --seed 1

# Train on all 10 HEST-1k cohorts (note: use --batch-size 1 for IDC on <=16GB GPUs)
python reproduce.py run hest10_full --source-root data/hest --embed-root data/embeddings
```

| Preset | Flow Mode | Neighbor-Only (`j != i`) | Global Niche | Loss (`pcc` / `grad`) |
|---|---|:---:|:---:|---|
| `marf_full` | `conditional_bridge` | ✓ | ✓ | `0.20` / `0.10` |
| `marf_neighbor_only` | `direct` (ZINB) | ✓ | ✓ | `0.20` / `0.10` |
| `marf_strong_grad` | `conditional_bridge` | ✓ | ✓ | `0.35` / `0.25` |
| `marf_no_niche` | `direct` (ZINB) | ✓ | ✗ | `0.20` / `0.10` |
| `marf_pure_mse` | `direct` (ZINB) | ✓ | ✓ | `0.00` / `0.00` |
| `marf_self_bridge` | `conditional_bridge` | ✗ | ✓ | `0.25` / `0.10` |
| `marf_self_zinb` | `direct` (ZINB) | ✗ | ✓ | `0.25` / `0.10` |

### Reproduction Suites & Slurm

```bash
# List all paper benchmark and ablation suites
python reproduce.py list

# Preview exact commands without executing
python reproduce.py run core6_multiseed --dry-run

# Submit on a Slurm GPU cluster
PRESET=marf_full COHORTS="LUNG HCC COAD" sbatch scripts/slurm/train.sbatch
```

If a multi-fold job hits a wall-time limit, pass `--resume-dir runs/<existing_run>` to skip completed folds automatically.

## Acknowledgements

Our evaluation benchmark uses the [HEST-1k](https://github.com/mahmoodlab/HEST) dataset and official K-fold splits, with pathology patch features extracted via [UNI](https://huggingface.co/MahmoodLab/UNI) and [Prov-GigaPath](https://huggingface.co/prov-gigapath/prov-gigapath). Baseline comparisons follow the HEST-1k whole-slide flow matching benchmark protocol introduced by [STFlow](https://github.com/Graph-and-Geometric-Learning/STFlow).

## License

This codebase is released under the MIT License; see [LICENSE](https://github.com/yingheng-wang/MARF/blob/HEAD/LICENSE). The HEST-1k dataset and pretrained pathology foundation encoders (UNI, Prov-GigaPath) are distributed separately under their respective licenses and terms of use on Hugging Face.
