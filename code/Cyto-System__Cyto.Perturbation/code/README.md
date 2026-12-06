<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/cyto_banner_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/cyto_banner_light.svg">
    <img alt="Cyto.Perturbation (RELAY) — Beijing Zhongguancun Academy & BGI Research" src="https://github.com/Cyto-System/Cyto.Perturbation/raw/HEAD/assets/cyto_banner_light.svg" width="84%">
  </picture>
</p>

<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/cyto_logo_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/cyto_logo_light.svg">
    <img alt="Cyto" src="https://github.com/Cyto-System/Cyto.Perturbation/raw/HEAD/assets/cyto_logo_light.svg" width="28" align="absmiddle">
  </picture>
  &nbsp;Cyto.Perturbation (RELAY)
</h1>

<p align="center">
  <strong>English</strong> &nbsp;|&nbsp; <a href="https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/README_zh.md">简体中文</a>
</p>

<p align="center">
  <strong><a href="https://arxiv.org/abs/2611.37414">Transferring Dense Response Contrasts to Distinguish Unseen Perturbations</a></strong>
</p>

<p align="center">
  <strong>Jointly developed by Beijing Zhongguancun Academy &amp; BGI Research</strong><br>
  <sub>Perturbation-Prediction Module of the <strong>Cyto</strong> Spatiotemporal Cell Model Family</sub>
</p>

<p align="center">
  <a href="https://arxiv.org/abs/2611.37414"><img src="https://img.shields.io/badge/arXiv-2611.37414-b31b1b.svg" alt="arXiv:2611.37414"></a>
  <a href="https://cyto-system.github.io/#model-perturbation"><img src="https://img.shields.io/badge/Website-cyto--system.github.io-059669.svg" alt="Project Website"></a>
  <a href="https://github.com/Cyto-System/Cyto.Perturbation"><img src="https://img.shields.io/badge/Institution-Beijing%20Zhongguancun%20Academy%20%7C%20BGI%20Research-2f7d68.svg" alt="Beijing Zhongguancun Academy | BGI Research"></a>
  <a href="https://huggingface.co/KassdinZheng/Cyto.Perturbation"><img src="https://img.shields.io/badge/HuggingFace-KassdinZheng%2FCyto.Perturbation-yellow.svg" alt="Hugging Face Weights"></a>
  <a href="https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/LICENSE"><img src="https://img.shields.io/badge/Code%20License-Apache--2.0-blue.svg" alt="Apache-2.0"></a>
  <a href="https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/MODEL_LICENSE.md"><img src="https://img.shields.io/badge/Weights%20License-CC%20BY--NC%204.0-lightgrey.svg" alt="CC BY-NC 4.0"></a>
  <a href="https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/pyproject.toml"><img src="https://img.shields.io/badge/Python-3.10%2B-green.svg" alt="Python 3.10+"></a>
  <a href="#quick-start"><img src="https://img.shields.io/badge/Inference-CPU--Only%20(~7.6s)-brightgreen.svg" alt="CPU-Only Inference"></a>
</p>

---

## Overview

**Cyto.Perturbation (RELAY)** is the perturbation-prediction module of the **Cyto** spatiotemporal cell model family, jointly developed by **Beijing Zhongguancun Academy** and **BGI Research**. It predicts differential expression (**DE**), direction of change (**DIR**), joint three-class calls (**`non_de` / `down` / `up`**), and full-transcriptome continuous response profiles for **unseen genetic knockdowns and small-molecule compounds** — **without a language model** and running entirely on **CPU**.

<table>
  <tr>
    <td width="62%" align="center" valign="middle">
      <img src="https://github.com/Cyto-System/Cyto.Perturbation/raw/HEAD/assets/relay_teaser.png" alt="Comparison of perturbation prediction paradigms" width="100%">
      <br><sub><strong>(a) Paradigm comparison</strong>: mechanistic reasoning, sparse label retrieval, continuous neural decoders, and RELAY's anchored dense contrast transfer.</sub>
    </td>
    <td width="38%" align="center" valign="middle">
      <img src="https://github.com/Cyto-System/Cyto.Perturbation/raw/HEAD/assets/relay_pareto.png" alt="Global Macro-F1 vs Within-Gene Balanced Accuracy on PerturbQA" width="100%">
      <br><sub><strong>(b) Global vs. within-gene performance on PerturbQA</strong>: RELAY outperforms the gene prior and every evaluated baseline on both global Macro-F1 and within-gene WG-BAcc.</sub>
    </td>
  </tr>
</table>

### Why RELAY?

Post-perturbation gene expression changes combine two distinct components: **(1) each target gene's typical baseline response across perturbations** and **(2) the perturbation-specific contrast on that same target gene**.

- A training-only **gene prior** (predicting each target gene's majority training label) already reaches **0.8814 DE Macro-F1** on PerturbQA, surpassing every LLM and deep continuous predictor globally while remaining at **0.5000** (chance) within each target gene.
- **Mechanistic reasoning LLMs** (e.g., AROMA) agree with the gene prior on 96.77% of DE queries and stay near chance within genes (0.5169 WG-BAcc).
- **Label-retrieval LLMs** (e.g., SUMMER) retrieve sparse binary outcomes, improving within-gene discrimination at a 12.5-point cost in DE Macro-F1 (0.7560) while leaving dense continuous profiles unused.
- **Direct continuous predictors** (e.g., GEARS, STATE, PerturbDiff) misestimate gene-level means or overshoot contrast amplitudes ($\eta \gg \rho$), leaving held-out profile MSE worse than the training gene means.
- **Similarity-based response transfer** (e.g., PertOmni) lowers profile error and achieves the strongest baseline within-gene accuracy, yet directly thresholding its predicted magnitude still falls 7.9 DE Macro-F1 points below the gene prior.

**RELAY** solves this global vs. within-gene trade-off with a transparent, lightweight three-stage pipeline:

<p align="center">
  <img src="https://github.com/Cyto-System/Cyto.Perturbation/raw/HEAD/assets/relay_overview.png" alt="RELAY response-transfer architecture" width="92%">
</p>

1. **Mean-anchored contrast decomposition**: Centers training responses $R$ and magnitudes $|R|$ around per-gene training means $\mu(g), \nu(g)$ so opposite-signed pathway neighbors do not cancel (Proposition 1).
2. **Five-source biological knowledge kernel + kernel ridge transfer**: Encodes perturbations as source-balanced unsigned TF-IDF vectors across **GO, Reactome, CORUM, STRING, and BioPlex** (and target-pooled protein tokens for compounds) and transfers dense signed and magnitude contrasts via regularized kernel ridge regression (Proposition 2).
3. **Calibrated task-specific readouts**: Uses an analytic gene-anchored readout $s_{\mathrm{DIR}} = \tanh((\widehat{d}+\mu)/\tau)$ for DIR and a 3-seed **6,434-parameter** PCA-contextualized MLP (optionally refined by transferred $(F, \mathrm{SE})$ measurement precision) for DE.

---

## Key Benchmark Results

### 1. PerturbQA Same-Cell Unseen CRISPRi Knockdowns

Equal-cell mean across **K562, HepG2, Jurkat, and RPE1** (116,041 DE / 16,208 DIR test queries). All paired improvements over every baseline have 95% bootstrap confidence intervals excluding zero; RELAY improves within-gene WG-BAcc by **+4.65** (DE) and **+4.41** (DIR) percentage points over the strongest baseline (PertOmni).

| Method | Paradigm | DE Macro-F1 | DE WG-BAcc | DE pgAUROC | DIR Macro-F1 | DIR WG-BAcc | DIR pgAUROC |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Gene prior | Empirical prior | .8814 | .5000 | .5000 | .7973 | .5000 | .5000 |
| AROMA | Mechanistic reasoning | .8618 | .5169 | .5152 | .7265 | .6029 | .5526 |
| SUMMER | Label retrieval | .7560 | .5827 | .5891 | .8215 | .7019 | .6637 |
| GEARS | Continuous expression | .7202 | .5119 | .5143 | .7085 | .5109 | .5462 |
| STATE | Continuous expression | .6795 | .5559 | .5452 | .7414 | .6171 | .6584 |
| PerturbDiff | Continuous diffusion | .7370 | .5433 | .5336 | .7792 | .6445 | .6788 |
| PertOmni | Contrastive kNN transfer | .8021 | .6109 | .6479 | .8441 | .7231 | .8020 |
| CORE-Voting\* | Label retrieval | ≈.8859 | — | .7025 | — | — | — |
| **RELAY (ours)** | **Knowledge-kernel transfer** | **.8941** | **.6574** | **.7732** | **.8722** | **.7672** | **.8611** |

<sub>\*CORE-Voting is listed with its reported DE values. RELAY without auxiliary $(F,\mathrm{SE})$ statistics already attains **0.9045** DE Macro-F1, **0.6228** DE WG-BAcc, **0.7672** DE pgAUROC, and identical DIR performance. Under a matched-readout control (*PertOmni kNN in RELAY*), PertOmni improves to **0.8850** DE Macro-F1 and **0.6278** DE WG-BAcc (**0.8417 / 0.7241** DIR), while full RELAY still significantly outperforms it across all metrics.</sub>

### 2. Continuous Response-Profile Error Decomposition

Equal-cell mean across 1,264 held-out test perturbations ($\mathrm{MSE}\times 10^3 = \text{Gene-level} + \text{Amplitude} + \text{Unexplained}$):

| Predictor | MSE ($\times 10^3$) $\downarrow$ | Gene-level $\downarrow$ | Amplitude $\downarrow$ | Unexplained $\downarrow$ | Slope (ideal 1) | $\rho \uparrow$ | $\eta$ | Per-pert $r \uparrow$ | Per-gene $r \uparrow$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Zero response | 7.905 | 1.784 | 0.000 | 6.120 | 0.000 | — | 0.000 | — | — |
| Gene means | 6.154 | 0.033 | 0.000 | 6.120 | 1.000 | — | 0.000 | .4190 | — |
| GEARS | 6.851 | 0.570 | 0.341 | 5.940 | 0.829 | .119 | .362 | .3019 | .0535 |
| STATE | 6.504 | 0.430 | 0.434 | 5.640 | 0.569 | .257 | .479 | .3335 | .1811 |
| PerturbDiff | 6.322 | 0.138 | 0.586 | 5.599 | 0.946 | .289 | .594 | .4064 | .1904 |
| PertOmni | 5.160 | 0.032 | 0.062 | 5.066 | 1.078 | .415 | .481 | .4924 | .2781 |
| **RELAY (ours)** | **4.849** | **0.023** | **0.053** | **4.772** | **1.053** | **.470** | **.512** | **.5165** | **.3141** |

### 3. Held-Out Cell Line (Zero-Shot RPE1) & Unseen Compounds (GeneTAK)

- **Held-out RPE1** (37,942 queries; RPE1 contributes only unperturbed controls): **0.7597** 3-class Macro-F1 (ND `0.9566`, Up `0.6243`, Down `0.6980`) vs. AROMA `0.73` and source gene prior `0.6843`; **0.5933** DE WG-BAcc and **0.7333** DIR WG-BAcc.
- **GeneTAK unseen compounds** (5 Tahoe-100M cell lines: C32, HepG2/C3A, HOP62, Hs 766T, PANC-1; 284 train / 95 held-out compounds; 166,202 DE / 85,832 DIR queries):

| Method | DE Macro-F1 | DE WG-BAcc | DE pgAUROC | DIR Macro-F1 | DIR WG-BAcc | DIR pgAUROC |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Gene prior | **.9196** | .5000 | .5000 | **.7894** | .5000 | .5000 |
| STATE | .8298 | .5113 | .5254 | .6475 | .5337 | .5561 |
| PertOmni | .8671 | .5013 | .5422 | .7790 | .5049 | .5335 |
| VCWorld | .6988 | .5282 | .5297 | .5949 | .5179 | .5140 |
| **RELAY (ours)** | .9179 | **.5463** | **.6138** | .7828 | **.5574** | **.6284** |

---

## Pretrained Checkpoints

Two strictly scoped, SHA-256 verified **compact `float32`** checkpoints are hosted on Hugging Face at [`KassdinZheng/Cyto.Perturbation`](https://huggingface.co/KassdinZheng/Cyto.Perturbation) under **CC BY-NC 4.0** (see [`MODEL_LICENSE.md`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/MODEL_LICENSE.md)). Both achieve **0 decision mismatches** against archival `float64` across all sealed test queries:

| Subdirectory | Domain | Cell Lines | Size (`float32`) | Full-Suite CPU Speed (8 threads) | Parity vs. `float64` |
| :--- | :--- | :--- | :---: | :---: | :--- |
| `perturbqa-samecell-v1` | Unseen CRISPRi gene knockdowns | `k562`, `hepg2`, `jurkat`, `rpe1` | ~633 MB | **~7.6 s** (116,041 pairs) | `0` DE / `0` ternary mismatches (max diff `7.8e-6`) |
| `genetak-compounds-v1` | Unseen small-molecule compounds | `c32`, `hop62`, `hepg2_c3a`, `hs_766t`, `panc-1` | ~39 MB | **~11.5 s** (166,202 DE + 85,832 DIR) | `0` DE / `0` DIR mismatches (max diff `6.7e-7`) |

> **Zero-leakage & zero-pickle guarantee**: Sealed test reference predictions and gold labels are stripped from all released checkpoints (`reference_stripped: true`). Every `.npy`/`.npz` loads with `allow_pickle=False`, every `.pt` head loads with `weights_only=True`, and `RelayEngine` verifies all SHA-256 digests in `manifest.json` on load.

---

## Quick Start

### 1. Installation (CPU-Only Recommended)

```bash
git clone https://github.com/Cyto-System/Cyto.Perturbation.git
cd Cyto.Perturbation

python3 -m venv .venv && source .venv/bin/activate

# Install CPU-only PyTorch (no CUDA required)
pip install torch==2.10.0 --index-url https://download.pytorch.org/whl/cpu

# Install RELAY with Hugging Face Hub download support
pip install -e ".[hub]"
```

For exact verified runtime pins (`numpy==2.2.6`, `scipy==1.15.3`, `scikit-learn==1.7.2`), see [`requirements-lock.txt`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/requirements-lock.txt) and run `bash scripts/00_env_check.sh`.

### 2. Python API (Auto-Download from Hugging Face)

```python
from relay import RelayEngine

# 1) Unseen CRISPRi gene perturbations (PerturbQA)
pq = RelayEngine.from_pretrained("perturbqa-samecell-v1", threads=8)
rows, warnings = pq.predict("k562", [("MYC", "CDKN1A"), ("TP53", "MDM2")])
print(rows[0])
# {'perturbation': 'MYC', 'gene': 'CDKN1A', 'de_score': ..., 'dir_score': ...,
#  'is_de': ..., 'direction': 'up'|'down', 'label': 'non_de'|'down'|'up'}

# 2) Full-transcriptome continuous response profile prediction (r_hat = mu + d_hat)
profiles = pq.predict_profiles("k562", ["MYC", "TP53"])
print(profiles["signed_profile"].shape)  # (2, 8248)

# 3) Unseen small-molecule compounds (GeneTAK / Tahoe-100M)
gt = RelayEngine.from_pretrained("genetak-compounds-v1", threads=8)
rows, warnings = gt.predict("c32", [("AFATINIB", "CDKN1A")])
```

> If `KassdinZheng/Cyto.Perturbation` is accessed while private, set `HF_TOKEN=hf_...` or pass `token="hf_..."`.

### 3. Command-Line Interface (`relay`)

```bash
# Download & SHA-256 verify a checkpoint
relay download --checkpoint perturbqa-samecell-v1 --output ./weights
relay verify-manifest --model-root ./weights/perturbqa-samecell-v1

# Run batch inference from CSV (columns: perturbation|pert, gene) or JSON
relay predict \
  --model-root ./weights/perturbqa-samecell-v1 \
  --cell k562 \
  --input pairs.csv \
  --output predictions.csv \
  --threads 8

# Evaluate any predictions CSV against gold labels (with Gene Prior & 2,000-rep bootstrap)
relay evaluate \
  --gold data/PerturbQA/official_k562_de_test.csv \
  --pred predictions.csv \
  --train data/PerturbQA/official_k562_de_train.csv \
  --task de \
  --bootstrap 2000 \
  --output eval_k562_de.json
```

---

## Reproduction & Evaluation Scripts

See [`scripts/README.md`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/README.md) for the full table-by-table reproduction guide.

### One-Command Reproduction of Table 1 & Table A2 (~10 s on CPU)

```bash
bash scripts/06_reproduce_from_hf.sh
```

This fetches the official PerturbQA splits (`Genentech/PerturbQA`) and the `perturbqa-samecell-v1` checkpoint, verifies all SHA-256 digests, runs inference over all 116,041 DE + 16,208 DIR queries, computes the empirical Gene Prior + 2,000-replicate paired bootstrap 95% CIs, and asserts parity with Table 1.

### Script Index

| Script | Purpose | Manuscript Reference |
| :--- | :--- | :--- |
| [`scripts/00_env_check.sh`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/00_env_check.sh) | Validate Python, PyTorch, NumPy, SciPy, scikit-learn, and CPU thread configuration | Environment setup |
| [`scripts/01_download_public_data.sh`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/01_download_public_data.sh) | Download official PerturbQA benchmark splits and SHA-256 verified Hugging Face checkpoints | Section 2 / Appendix A |
| [`scripts/02_eval_perturbqa.py`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/02_eval_perturbqa.py) | End-to-end 4-cell PerturbQA evaluation (`Macro-F1`, `WG-BAcc`, `pgBAcc`, `pgAUROC`, 3-class `F1`, Gene Prior, 2,000-rep paired bootstrap CIs) | Table 1, Table A1, Table A2 |
| [`scripts/03_eval_genetak.py`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/03_eval_genetak.py) | End-to-end 5-cell GeneTAK compound evaluation + shared-compound cluster paired bootstrap CIs | Table 6, Table A4 |
| [`scripts/04_eval_predictions.py`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/04_eval_predictions.py) | Model-agnostic multi-cell evaluator for comparing **any** predictor's CSV outputs (RELAY, GEARS, STATE, PerturbDiff, PertOmni, AROMA, SUMMER, custom) | Section 3.1, Appendix D.1 |
| [`scripts/05_eval_profile_decomposition.py`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/05_eval_profile_decomposition.py) | Continuous response-profile orthogonal MSE decomposition ($\mathrm{MSE} = \text{Gene-level} + \text{Amplitude} + \text{Unexplained}$, slope, $\rho$, $\eta$, per-pert / per-gene $r$) | Section 3.4 (Eq. 3), Tables 4 & 5 |
| [`scripts/06_reproduce_from_hf.sh`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/06_reproduce_from_hf.sh) | One-command external reproduction of Table 1 & Table A2 on CPU | Table 1, Table A2 |

### Evaluation Library in Python

```python
from relay import (
    compute_binary_metrics,
    compute_three_class_metrics,
    compute_profile_decomposition,
    fit_gene_prior,
    paired_bootstrap_perturbqa,
)

# 1) Global Macro-F1 + WG-BAcc (Eq. 2) + pgBAcc + pgAUROC
metrics = compute_binary_metrics(y_true, de_scores, de_preds, target_genes)

# 2) Continuous response-profile orthogonal MSE decomposition (Eq. 3)
decomp = compute_profile_decomposition(observed_R, predicted_R, train_gene_means=mu_train)
assert decomp["decomposition_residual"] < 1e-12
```

### Running Unit Tests

Self-contained CPU unit tests verify PerturbQA & GeneTAK inference, SHA-256 tamper & path-escape rejection, `WG-BAcc` & Eq. 3 MSE decomposition math, paired bootstrap CIs, and CLI contracts:

```bash
pip install -e ".[dev]"
pytest
```

---

## Output Semantics & Scope Boundaries

- **`de_score` and `dir_score`** lie in `[-1, 1]` and are calibrated readout scores, **not** posterior probabilities.
- **Joint three-class calls**: Use `label` (`non_de`, `down`, `up`), which applies the DE gate (`de_score > t_de`) before assigning direction (`dir_score > t_dir`).
- **Unannotated perturbations**: Queries with zero active knowledge tokens fall back cleanly to training gene means ($\widehat{d}=0, \widehat{a}=0$) and emit `zero_knowledge_fallback:<PERTURBATION>` in `warnings`.
- **Unknown readout genes**: Target genes outside a cell line's frozen axis raise `ValueError` rather than fabricating outputs.
- **Strict domain isolation**: Never substitute `perturbqa-samecell-v1` (same-cell CRISPRi, including same-cell RPE1) for held-out zero-shot RPE1 transfer or small-molecule compounds (`genetak-compounds-v1`).

---

## Repository Structure

```text
Cyto.Perturbation/
├── LICENSE                          # Apache License 2.0 (source code)
├── MODEL_LICENSE.md                 # CC BY-NC 4.0 + upstream database attribution (weights)
├── CITATION.cff                     # GitHub citation metadata
├── README.md                        # English documentation
├── README_zh.md                     # Chinese documentation
├── pyproject.toml                   # Package config & `relay` CLI entrypoint
├── requirements-lock.txt            # Verified CPU reference package pins
├── assets/                          # Cyto logo/banner SVGs & publication figures
├── .github/workflows/ci.yml         # CPU-only GitHub Actions CI
├── src/relay/
│   ├── engine.py                    # Unified CPU inference engine (DE/DIR/3-class + profiles)
│   ├── hub.py                       # Hugging Face Hub checkpoint downloader + SHA-256 check
│   ├── metrics.py                   # Macro-F1, WG-BAcc, pgAUROC, Gene Prior, bootstrap, Eq. 3 MSE
│   └── cli.py                       # `relay` CLI (`download`, `verify-manifest`, `predict`, `evaluate`)
├── scripts/                         # Benchmark split download, inference, and evaluation scripts
├── tools/                           # Numerical regression verifier for released checkpoints
└── tests/                           # Self-contained inference unit tests + real-checkpoint contract tests
```

---

## Institutions

**Cyto.Perturbation (RELAY)** is jointly developed by:
- **Beijing Zhongguancun Academy**
- **BGI Research**

---

## License & Upstream Data Attribution

- **Source Code**: Licensed under the **[Apache License 2.0](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/LICENSE)**.
- **Pretrained Checkpoints**: Licensed under **[CC BY-NC 4.0](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/MODEL_LICENSE.md)** (`KassdinZheng/Cyto.Perturbation`).
- Raw third-party datasets and knowledge graphs are **not** redistributed in this repository. Upstream resources include:
  - **PerturbQA & Five-Source KG (`kg.zip`)**: Wu et al. (2025), Zenodo DOI [`10.5281/zenodo.14915312`](https://doi.org/10.5281/zenodo.14915312) (GO, Reactome, CORUM, STRING, BioPlex).
  - **CRISPRi Perturb-seq & Effect Statistics**: Replogle et al. (2022), *Cell*; Nadig et al. (2025), Figshare DOI [`10.6084/m9.figshare.29498366.v1`](https://doi.org/10.6084/m9.figshare.29498366.v1) (CC BY 4.0).
  - **Small-Molecule Perturbations**: Tahoe-100M (Zhang et al., 2025); GeneTAK / VCWorld (Wei et al., 2026); PrimeKG (Chandak et al., 2023).

---

## Citation

Paper: [Transferring Dense Response Contrasts to Distinguish Unseen Perturbations](https://arxiv.org/abs/2611.37414) ([arXiv:2611.37414](https://arxiv.org/abs/2611.37414) · [PDF](https://arxiv.org/pdf/2611.37414)).

If you use **Cyto.Perturbation (RELAY)**, our checkpoints, or our WG-BAcc / MSE decomposition evaluation tools in your research, please cite:

```bibtex
@article{zheng2026transferring,
  title         = {Transferring Dense Response Contrasts to Distinguish Unseen Perturbations},
  author        = {Haoran Zheng and Sheng Yin and Yunlong Bie and Qiuyi Li and Yuan He and Yong Zhang and Yan Gao and Ziqing Deng and Tao Qin and Yuxiang Li and Haiguang Liu and Qijin Yin and Shaoshuai Li},
  journal       = {arXiv preprint arXiv:2611.37414},
  year          = {2026},
  eprint        = {2611.37414},
  archivePrefix = {arXiv},
  primaryClass  = {cs.LG},
  url           = {https://arxiv.org/abs/2611.37414}
}
```
