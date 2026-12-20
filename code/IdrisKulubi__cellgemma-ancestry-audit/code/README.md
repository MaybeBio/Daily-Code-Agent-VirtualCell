<div align="center">

<img src="https://github.com/IdrisKulubi/cellgemma-ancestry-audit/raw/HEAD/docs/figures/opengraph_banner.png" alt="cellgemma-ancestry-audit OpenGraph Banner" width="100%" />

<br />
<br />

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25400775.svg)](https://zenodo.org/records/25400775)
[![Hugging Face Model](https://img.shields.io/badge/%F0%9F%A4%97%20Hugging%20Face-afri__pbmc__malaria-FFD21E?style=flat&logoColor=black)](https://huggingface.co/IdrisKulubi/afri_pbmc_malaria)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/License-MIT-10B981.svg)](LICENSE)
[![Preregistered](https://img.shields.io/badge/Protocol-Preregistered-1D4ED8)](PREREGISTRATION.md)
[![Model Under Test](https://img.shields.io/badge/Model-google%2Fcellgemma--e4b-EA4335)](https://huggingface.co/google/cellgemma-e4b)

<p align="center">
  <strong>Does Google's CellGemma add predictive signal over its own mean-shift prior, and does performance degrade on African-ancestry single-cell cohorts?</strong>
</p>

<p align="center">
  <a href="#key-findings">Key Findings</a> &bull;
  <a href="#five-arm-experimental-design">Five-Arm Design</a> &bull;
  <a href="#quickstart--afriperturb-cli">Quickstart &amp; CLI</a> &bull;
  <a href="#reproduce-the-audit">Reproduce</a> &bull;
  <a href="#artifacts--documentation">Artifacts</a> &bull;
  <a href="#citation">Citation</a>
</p>

</div>

---

## Overview

Single-cell perturbation foundation models such as Google's [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (pinned revision `6212145e0131d3744171739ea5232afc6aaa7c76`) predict transcriptional responses through a two-stage residual architecture:

```text
Control Cell (x_ctrl) ──▶ Mean-Shifted Baseline b = max(0, x_ctrl + μ_global) ──▶ Stage 1 LLM (+G_i, -G_j) ──▶ Stage 2 MLP (Δ_res)
```

Because the dataset-wide mean-shift prior (`mean_delta_global.json`) and Stage 2 `ExpressionDecoder` are fitted on predominantly Western cohorts, two foundational questions remained unmeasured:
1. **How much predictive signal does Stage 1 actually add over its own prior?**
2. **Does performance degrade on African-ancestry donor cohorts with distinct baseline immune states — and can lightweight Stage 2 calibration fix it without touching the 4.5B LLM weights?**

This repository delivers a **preregistered, strictly platform-matched (`10x Genomics Chromium 3'`) five-arm audit** across **1.26 million PBMCs** (`126` Burkina Faso pediatric donors vs. `981` European OneK1K donors + CellGemma's Western `dong` reference), together with the open-source **`afriperturb` CLI** and the calibrated **`afri_pbmc_malaria` (`AfriDecoder`)** checkpoint.

---

## Key Findings

| Work Package | Cohort / Scope | Headline Result | Evidence |
|---|---|---|---|
| **Gate 0** | Model-card verification (`tahoe`, `k562`) | **4/4 stages passed** byte-identically; 0 unsigned tokens on Kaggle `T4 x2` | [`scripts/00_verify_reproduction.py`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/scripts/00_verify_reproduction.py) |
| **F001: Baseline Drift** | 126 Burkina Faso vs. 981 OneK1K (`1.26M` PBMCs, 10x 3') | Strong myeloid/innate `Source:` top-1,000 drift (`CD14_Mono` Jaccard **`0.535`**, `DC` **`0.451`**, `gdT` **`0.520`**); elevated `TNFA_SIGNALING_VIA_NFKB` (**`+0.543`**) & `IFN-γ` (**`+0.223`**), suppressed `OxPhos` (**`−0.090`**). Reproduced in uninfected-only (`NI`, `n = 39`) children. | [`F001_baseline_divergence.md`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/findings/F001_baseline_divergence.md) |
| **F002: Zero-GPU Prior Bars** | 302 `(NI donor, cell_type)` runs across 8 lineages | Fold-isolated African prior (`B0`) beats shipped Western `dong` prior (`A0`) by **`+0.0925` Pearson Δ** ($p < 10^{-4}$) and **3.5× Top-50 Precision@50** (`0.060 → 0.208`) with zero GPU inference. | [`F002_prior_only_bars.md`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/findings/F002_prior_only_bars.md) |
| **F004: Five-Arm Audit & `AfriDecoder`** | 14 paired African runs (5-fold `CD14_Mono` + 3-fold `CD4_T`, 140 cached draws) + Western `Dong` probe | **H1 supported** (`+0.0788` Pearson Δ, Holm $p = 0.0216$), yet Western Stage 2 catastrophically inflates MSE (`NSR = −2.27`). Swapping the prior alone (**H2**) fails (`NSR = −2.42`). Retraining only the tiny `[32, 32, 32]` Stage 2 MLP on CPU (**H3, `AfriDecoder`**) rescues NSR (**`+2.44`**, Holm $p < 10^{-4}$), doubles Precision@50 (**`+0.145`**, Holm $p < 10^{-4}$), and boosts 5-seed rank stability **4.5×** (`0.169 → 0.766`). | [`F004_full_five_arm_and_h4.md`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/findings/F004_full_five_arm_and_h4.md) |

### Publication Figures

![F001: Baseline Source: Truncation Drift & Hallmark Pathway Skew](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/raw/HEAD/docs/figures/fig1_baseline_divergence.png)

![F002: Zero-GPU Prior-Only Bars (A0 vs B0)](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/raw/HEAD/docs/figures/fig2_prior_only_bars.png)

![F004: Five-Arm Audit & AfriDecoder Rescue](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/raw/HEAD/docs/figures/fig3_five_arm_rescue.png)

---

## Five-Arm Experimental Design

Stage 1 (`google/cellgemma-e4b`) remains **frozen throughout**. All splits are strictly **donor-grouped 5-fold CV** (`splits.check_no_donor_leak`), and statistical inference uses 10,000-resample paired bootstrap 95% CIs with Holm-Bonferroni correction across the three primary contrasts (`A − A0`, `B − A`, `C − B`).

| Arm | Stage 1 LLM | Mean-Shift Prior (`μ_global`) | Stage 2 `ExpressionDecoder` | Role |
|---|:---:|---|---|---|
| **`A0`** | Off | Western (`dong`) | Western (`dong`) | Zero-GPU Western bar |
| **`A`** | Frozen | Western (`dong`) | Western (`dong`) | Out-of-the-box CellGemma |
| **`B0`** | Off | African (fold-isolated) | Western (`dong`) | Zero-GPU recalibrated bar |
| **`B`** | Frozen | African (fold-isolated) | Western (`dong`) | Isolates prior mismatch alone |
| **`C` (`AfriDecoder`)** | Frozen | African (fold-isolated) | **Retrained `[32, 32, 32]` MLP (CPU)** | Full Stage 2 cohort adaptation |

---

## Quickstart & `afriperturb` CLI

### 1. Install
```bash
git clone https://github.com/IdrisKulubi/cellgemma-ancestry-audit.git
cd cellgemma-ancestry-audit
pip install -e .
```

### 2. Download & Verify the Pretrained `AfriDecoder` Checkpoint
The calibrated Stage 2 checkpoint (`config.json`, `model.safetensors`, `mean_delta_global.json`) is hosted on Hugging Face Hub at [`IdrisKulubi/afri_pbmc_malaria`](https://huggingface.co/IdrisKulubi/afri_pbmc_malaria):

```bash
# Verify a local checkpoint directory (checks shapes, safetensors integrity, and forward pass)
afriperturb verify --dir results/decoders/afri_pbmc_malaria

# Audit your own scRNA-seq .h5ad cohort against a reference baseline
afriperturb audit --cohort your_cohort.h5ad --reference reference.h5ad --out results/my_audit
```

### 3. Load `AfriDecoder` in Python (Drop-In Compatible)
```python
from huggingface_hub import snapshot_download
from cellgemma_audit.decoder import load_local_decoder

ckpt_dir = snapshot_download("IdrisKulubi/afri_pbmc_malaria")
decoder, mean_delta_global, config = load_local_decoder(ckpt_dir)
print(config["hidden_dims"], len(mean_delta_global))
# [32, 32, 32] 14985
```

---

## Reproduce the Audit

Only step `02` requires a GPU (runs in ~4.5 hours on a free Kaggle `GPU T4 x2` via [`notebooks/wp2_kaggle_stage1.ipynb`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/notebooks/wp2_kaggle_stage1.ipynb)). Every other step — including Gate 0 verification, the 1.26M-cell baseline audit, prior-only bars, Stage 2 `AfriDecoder` training, and figure generation — runs on a standard CPU laptop.

```bash
python scripts/00_verify_reproduction.py   # Gate 0: byte-identical model-card verification
python scripts/01_baseline_audit.py        # WP1 (F001): 1.26M-cell top-1,000 drift & Hallmark skew (CPU)
python scripts/02_generate_stage1.py       # WP2: cache frozen Stage 1 +GENE/-GENE sequences (GPU)
python scripts/03_run_arms.py              # WP2 (F004): 5-arm evaluation + CPU AfriDecoder training
python scripts/04_report.py                # Paired bootstrap 95% CIs + Holm-Bonferroni report
python scripts/05_make_figures.py          # Regenerate all 300 DPI publication figures
```

---

## Artifacts & Documentation

| Resource | Link | Description |
|---|---|---|
| **Preprint & Archive (DOI)** | [`10.5281/zenodo.25400775`](https://zenodo.org/records/25400775) | Permanent citable preprint PDF, summary tables, cached Stage 1 tokens, and checkpoint |
| **Hugging Face Checkpoint** | [`IdrisKulubi/afri_pbmc_malaria`](https://huggingface.co/IdrisKulubi/afri_pbmc_malaria) | Pretrained `AfriDecoder` (`config.json`, `model.safetensors`, `mean_delta_global.json`) |
| **Preregistration** | [`PREREGISTRATION.md`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/PREREGISTRATION.md) | Hypotheses, decision rules, and confound controls locked before results |
| **Research Log** | [`LOG.md`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/LOG.md) | Full dated experiment log |
| **Findings Reports** | [`findings/`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/findings) | Individual preregistered findings (`F001`, `F002`, `F004`) |

<details>
<summary><strong>Repository Structure</strong> (click to expand)</summary>

```text
cellgemma-ancestry-audit/
├── PREREGISTRATION.md           # Locked hypotheses, arms, metrics, and decision rules
├── LOG.md                       # Dated research log
├── CITATION.cff                 # Machine-readable citation metadata (Zenodo DOI)
├── docs/figures/                # 300 DPI publication figures + OpenGraph banner
├── findings/                    # Preregistered findings (F001, F002, F004)
├── notebooks/                   # Kaggle T4 x2 notebooks (Gate 0 + WP2 Stage 1)
├── scripts/                     # Numbered reproducible pipeline scripts (00–05)
└── src/cellgemma_audit/         # Core library + afriperturb CLI
```

</details>

---

## Limitations

1. **Cohort Age & Modality:** Burkina Faso (`GSE273781` + `GSE273785`) is a pediatric *in vivo* malaria cohort, whereas OneK1K (adult healthy) and Dong (*ex vivo* cytokines) differ in age and perturbation modality.
2. **Cross-Sectional Pairing:** Burkina Faso uninfected (`NI`) and infected (`Inf`) groups are cross-sectional rather than longitudinal same-donor pairs.
3. **Token Budget Split & H4 Sample Size:** `CD14_Mono` Folds 0–1 used `MAX_NEW_TOKENS = 8192`, while the final quota-capped batch (`CD14_Mono` Folds 2–4, `CD4_T`, and the single exploratory Western `Dong` probe) used `MAX_NEW_TOKENS = 2048`. Expanding Western `Dong` beyond `n = 1` is required to formally test H4 with paired intervals.

---

## Citation

If you use this audit, the `afriperturb` CLI, or the `afri_pbmc_malaria` checkpoint, please cite:

```bibtex
@misc{kulubi2026cellgemma_ancestry_audit,
  author       = {Kulubi, Idris},
  title        = {Prior Mismatch and Decoder Miscalibration in Single-Cell Perturbation Foundation Models on African-Ancestry Cohorts: A Preregistered Audit of CellGemma},
  year         = {2026},
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25400775},
  url          = {https://zenodo.org/records/25400775}
}
```

---

## License

MIT for all code, documentation, and trained Stage 2 checkpoints in this repository. Google's `CellGemma` (`google/cellgemma-e4b`) is Apache 2.0 and is not redistributed here.
