# POMA: Probabilistic Output-Space Multimodal Alignment for Biological Foundation Models

[![arXiv](https://img.shields.io/badge/arXiv-2611.40569-b31b1b.svg)](https://arxiv.org/abs/2611.40569)
[![Zenodo Data](https://img.shields.io/badge/Zenodo%20Data-10.5281%2Fzenodo.24673082-blue.svg)](https://doi.org/10.5281/zenodo.24673082)
[![PyPI](https://img.shields.io/badge/PyPI-poma--bio%20v1.0.0-3775A9.svg)](https://pypi.org/project/poma-bio/)
[![Manuscript](https://img.shields.io/badge/Manuscript-PDF-red.svg)](https://github.com/AI-SysBio/POMA/blob/main/manuscript/POMA_manuscript.pdf)
[![Companion: LogiCA](https://img.shields.io/badge/LogiCA-AI--SysBio%2FLogiCA-purple.svg)](https://github.com/AI-SysBio/LogiCA)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://github.com/AI-SysBio/POMA/blob/main/pyproject.toml)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](https://github.com/AI-SysBio/POMA/blob/main/LICENSE)

<p align="center">
  <img src="https://raw.githubusercontent.com/AI-SysBio/POMA/main/figures/POMA_Figure1.png" width="96%" alt="POMA: Probabilistic Output-Space Multimodal Alignment for Biological Foundation Models"/>
</p>

**POMA** (*Probabilistic Output-Space Multimodal Alignment*) generalizes the conditional likelihood objective underlying masked language modeling (MLM) to native continuous biological measurements. Rather than replacing calibrated sequence likelihoods with pointwise MSE regression, numerical tokenization, or representation-only latent projections, POMA equips pretrained discrete and continuous biological foundation models with **structured predictive densities in their native output spaces**, connected through **unit-invariant, context-matched likelihood-ratio alignment**.

Because one learned statistical object preserves calibrated densities directly over native observables, **the same probabilistic interface** supports:
- **Probabilistic Adaptation & Uncertainty Quantification** across nine structured output density families (`LowRankMVN`, heavy-tailed `LowRankMVT`, multimodal `CoupledGMM`, zero-inflated `HurdleContinuous`, `CoupledTobit`, `BandedLowRank`, `Gaussian`, `Kumaraswamy`, `ZINB`);
- **Multimodal Output-Space Alignment** via reference-centered and context-matched mixture-reference likelihood ratios, adaptive bidirectional weighting, and optional contrastive supervision;
- **Zero-Retraining Analytical Conditional Inference** via exact Woodbury/Schur conditioning (`76.5×–751.8×` per-update speedup on frozen `scGPT`, `3.85×–3.98×` cumulative over 4 rounds, with sequential-vs-joint numerical coherence);
- **Continuous & Cross-Modal Dependency Maps** extracting exact Woodbury precision / partial-correlation matrices and cross-modal KL perturbation maps;
- **Bayesian Epistemic Closure & Experimental Design** (`POMA-Laplace`, Rao-Blackwellized joint feasibility, and cost-budgeted `EVSI/cost` & `VOI/cost` acquisition);
- **Exact-Target Property-Conditioned Generation** (`Exact Local MH`, `Factor-Augmented MH`, and `Coordinate Gibbs`) preserving $\pi_\beta(x) \propto p_0(x)\exp(\beta U(x))$.

---

## Core Experimental Validation

<p align="center">
  <img src="https://raw.githubusercontent.com/AI-SysBio/POMA/main/figures/POMA_Figure2.png" width="96%" alt="Core experimental validation of POMA across scGPT adaptation, MassSpecGym alignment, unified ChemBERTa-DreaMS checkpoint, and mask-matched conditioning"/>
</p>

| Evaluation Pillar | Benchmark & Protocol | POMA Result | Key Reference Baseline |
| :--- | :--- | :--- | :--- |
| **Probabilistic Adaptation** | Frozen `scGPT`, unseen Site 4 BMMC (32 masked genes, 3 seeds) | **Coupled POMA: `0.088` J-NLL**, `0.245` CRPS, `0.325` MAE, `95.5%` Cov95 | Frozen mean + heterosc. var (`0.128` J-NLL) / global var (`4.033`) |
| **Native Output-Space Alignment** | `MassSpecGym` (500 unique test molecules, 5 seeds, `ChemBERTa` $\leftrightarrow$ MS Transformer) | **Adaptive Bidir. POMA: `30.3%` Hit@1**, `0.432` MRR (`+19.9 pp` vs. CLIP, 95% CI `[16.4, 23.6]`) | Latent CLIP (`10.4%` H@1), MLM + Latent InfoNCE (`8.6%`), Uncentered LL (`2.8%`) |
| **Context-Matched Alignment** | `ChemBERTa-77M` $\leftrightarrow$ `DreaMS-117M` (300 fresh unique molecules, 3 seeds) | **Context-matched InfoNCE: `36.6%` Hit@1**, `57.0%` Hit@5, `0.464` MRR, `+0.090` global pair gain (`[0.055, 0.124]`) | Conventional output InfoNCE (`12.2%` H@1, `0.222` MRR); within-formula gain remains modest (`+0.006`) |
| **Unified Single Checkpoint** | Same `ChemBERTa-77M` $\leftrightarrow$ `DreaMS-117M` checkpoint across all tasks (200 unique molecules, 3 seeds) | **Output contrast:** `26.7%` H@1, **`0.572` Spec. NLL**, `95.3%` Cond. Cov95; **Latent contrast:** **`35.2%` H@1**, `+0.194` pair gain, `0.591` NLL | Masked likelihood only (`12.3%` H@1, `0.618` NLL, `+0.029` pair gain) |
| **Analytical Conditioning** | Mask-matched frozen `scGPT` (`0% -> 75%` revealed, 3 seeds) | **Analytical Schur:** `-0.784` NLL, `0.160` MAE, **`76.5× / 453.2× / 751.8×`** per-update speedup (`B=1/32/128`) | Mask-matched neural reconditioning (`-0.779` NLL, `0.166` MAE); on `QM9S`, mask-specialized nonlinear MLPs remain more accurate (`0.345` vs. `1.129` NLL) |
| **Multi-Domain Breadth** | `GDPa1` (4-shot), 27 `MTLMPO` proteins, `QM9S`, `MassSpecGym`, `CITE-seq`, `lentiMPRA` | `1.596` NLL (`6.7 ms`), `0.159` Joint Brier, `-0.430` `QM9S` J-NLL, `0.134` Tobit NLL, `0.854` `CITE-seq` J-NLL, `0.222` `lentiMPRA` J-NLL | `NTK-BLL` (`1.606`, `69 ms`), `5×` Ensemble (`0.166` Brier, `1.150` J-NLL), `totalVI`-style cVAE (`0.993`), Indep. Gauss (`1.068`) |
| **Discovery & Generation** | `AIntibody` screening, 23 `PMO` tasks, 5 `FLAb` libraries, 256-state exact MH | **`0.692`** leads/100u (`EVSI/cost`), **`0.681`** PMO top-10 AUC (`22/23` tasks), **`30.2%`** `FLAb` hit rate, **`0.307`** Factor-Aug. MH TV | `MOGP-cKG` (`0.546`), `Graph GA` (`0.628`), `MOGP`/`BOAT` (`26.1%`/`25.1%`), Uncorrected Gibbs (`0.492` TV) |

Complete benchmark tables, statistical significance intervals, and failure-mode analyses are provided in [`manuscript/POMA_manuscript.pdf`](https://github.com/AI-SysBio/POMA/blob/HEAD/manuscript/POMA_manuscript.pdf) and [`results/BENCHMARK_RESULTS_SUMMARY.md`](https://github.com/AI-SysBio/POMA/blob/HEAD/results/BENCHMARK_RESULTS_SUMMARY.md).

### Biological Applications Across Domains

<p align="center">
  <img src="https://raw.githubusercontent.com/AI-SysBio/POMA/main/figures/POMA_FigureS1.png" width="96%" alt="Biological applications of POMA across spectroscopy, 27 protein systems, CITE-seq multi-omics, dependency maps, regulatory genomics, antibody transfer, FLAb design, PMO molecular optimization, and Bayesian experimental screening"/>
</p>

---

## Repository Structure

```text
POMA/
├── src/poma/                            # Modular Python library (`pip install poma-bio` / `pip install -e .`)
│   ├── __init__.py                      # Clean top-level exports (`POMA`, `CrossModalPOMA`, `BayesianPOMA`, ...)
│   ├── backbones.py                     # Universal wrappers for discrete (HF MLM) & continuous (DreaMS, scGPT, custom) BioFMs
│   ├── model.py                         # Unified `POMA` (9 density families + Schur conditioning) & `CrossModalPOMA`
│   ├── bayesian.py                      # `BayesianPOMA` (last-layer Laplace, uncertainty decomposition, joint feasibility, EVSI/cost)
│   ├── dependency.py                    # `DependencyMapper` (Woodbury precision/partial-corr & cross-modal KL maps)
│   ├── generation.py                    # `POMAGenerator` (Exact Local MH & Coordinate Gibbs sequence design)
│   ├── logica_bridge.py                 # Drop-in `LogiCAPOMABridge` for AI-SysBio/LogiCA backbones
│   ├── config.py                        # Benchmark & path configuration loader
│   ├── models/                          # Core density heads, spectral heads, bioFM alignment blocks & losses
│   ├── data/                            # Public dataset fetchers, coordinate transforms & PMO oracle wrappers
│   └── metrics/                         # Proper scoring rules, calibration, retrieval & ranking evaluators
├── configs/
│   └── poma_benchmark.yaml              # Shared benchmark configuration & oracle definitions
├── example/                             # Quickstart + all manuscript reproduction scripts (Main & Supp. E1–E15)
│   ├── quickstart.py                    # End-to-end runnable showcase of all 6 POMA capabilities
│   ├── README.md                        # Complete mapping from manuscript tables/experiments to scripts
│   └── 01_download_datasets.py .. 53_run_e15_unified_checkpoint.py
├── manuscript/                          # Latest compiled manuscript PDF, standalone LaTeX source & figures
│   ├── POMA_manuscript.pdf              # Full compiled manuscript + supplementary (107 pages)
│   ├── main.tex                         # Standalone LaTeX source
│   ├── iclr2027_conference.sty          # Style file for standalone compilation
│   └── figures/                         # Graphical abstract PNG, POMA_Figure2.pdf, POMA_FigureS1.pdf
├── lean/                                # Lean 4 formalization of the manuscript theorems (see `lean/README.md`)
├── figures/                             # Top-level rendered figures (POMA_Figure1.png, POMA_Figure2.png, POMA_FigureS1.png)
├── results/                             # Aggregated benchmark JSONs, data audits & summary tables
└── tests/                               # 59-test unit suite covering the library API, heads, Bayes & samplers
```

---

## Installation

Python 3.10 or later is recommended. Install directly from [PyPI](https://pypi.org/project/poma-bio/):

```bash
# Core library (`import poma`)
pip install poma-bio

# Optional domain extras
pip install "poma-bio[chem]"        # RDKit, SELFIES, Parquet/Excel
pip install "poma-bio[singlecell]"  # AnnData for single-cell multi-omics
pip install "poma-bio[antibody]"    # AbLang2, KaggleHub
pip install "poma-bio[logica]"      # AI-SysBio/LogiCA bridge
pip install "poma-bio[all]"         # All optional extras + pytest
```

Or install from source in editable mode (recommended for running the reproduction suite in `example/`):

```bash
git clone https://github.com/AI-SysBio/POMA.git
cd POMA
pip install -e ".[all]"

# Run the unit test suite & end-to-end quickstart
pytest tests/ -v
python example/quickstart.py
```

---

## Quickstart: Using the Modular `poma` Library

### 1. Plug in Any Pretrained Discrete or Continuous Foundation Model

```python
import torch
from poma import ContinuousBackbone, CrossModalPOMA, DiscreteBackbone, POMA

# Discrete BioFM (any Hugging Face Masked LM: ChemBERTa, ESM-2, SELFormer, Nucleotide Transformer)
mol_fm = DiscreteBackbone.from_pretrained("DeepChem/ChemBERTa-77M-MLM", freeze=True)

# Continuous BioFM (official 117M DreaMS, frozen scGPT, or any custom PyTorch encoder)
spec_fm = ContinuousBackbone.from_dreams(num_tokens=8, freeze=True)
# scgpt_fm, gene_vocab = ContinuousBackbone.from_scgpt(freeze=True)

# Cross-modal output-space alignment with shortcut-resistant context-matched PMI
aligner = CrossModalPOMA(
    primary_dim=mol_fm.hidden_dim,
    partner_dim=spec_fm.hidden_dim,
    adapter_dim=128,
    num_heads=4,
)
# Contrastive loss using context-matched mixture reference log(q(x|y) / E_{y'}[q(x|y')])
loss = aligner.alignment_loss(ll_x_given_y, ll_y_given_x, temperature=0.15, context_matched=True)
```

### 2. Probabilistic Prediction & Zero-Retraining Analytical Conditioning

```python
from poma import POMA

# Choose from: "mvn", "mvt", "gmm", "hurdle", "tobit", "banded_lowrank", "gaussian", "kumaraswamy", "zinb"
model = POMA(hidden_dim=64, distribution="mvn", rank=3)

h = torch.randn(16, 6, 64)                  # (batch, K coordinates/assays, hidden_dim)
y = torch.randn(16, 6)                      # continuous measurements
obs_mask = torch.rand(16, 6) > 0.25         # arbitrary missingness pattern
obs_mask[:, 0] = True

# Exact O(|S| r^2 + r^3) Woodbury masked negative log-likelihood
loss = model.nll(h, y, obs_mask=obs_mask)
pred = model.predict(h[:4])                 # pred.mean, pred.variance, pred.lower95, pred.upper95

# Exact analytical Schur conditioning given newly observed coordinates (zero retraining!)
triage_mask = torch.tensor([[False, False, True, True, True, True]] * 4)
cond = model.condition(h[:4], y[:4], triage_mask)
```

### 3. Bayesian Epistemic Uncertainty, Dependency Maps & Exact-Target Generation

```python
from poma import BayesianPOMA, DependencyMapper, POMAGenerator

# Closed-form last-layer Laplace epistemic uncertainty, joint feasibility & EVSI/cost
bayes = BayesianPOMA(model, prior_precision=3.0).fit(h, y, obs_mask=obs_mask)
unc = bayes.decompose_uncertainty(h[:4])    # aleatoric_var, epistemic_var, total_var
feas = bayes.joint_feasibility(h[:4], lower=torch.full((6,), -1.0), upper=torch.full((6,), 1.0))
evsi = bayes.evsi_per_cost(
    h[:4],
    lower=torch.full((6,), -1.0),
    upper=torch.full((6,), 1.0),
    assay_costs=torch.tensor([10.0, 8.0, 1.0, 1.0, 2.0, 2.0]),
)

# Continuous covariance, correlation, exact Woodbury precision & partial-correlation dependency maps
dep = DependencyMapper.continuous_dependency_map(model, h[:2])
# dep.covariance, dep.correlation, dep.precision, dep.partial_correlation

# Property-conditioned discrete sequence generation preserving pi_beta(x) propto p_0(x) exp(beta U(x))
generator = POMAGenerator(log_prior_fn=prior_fn, log_utility_fn=utility_fn, beta=1.0)
gen_out = generator.sample_exact_local_mh(init_seq="ACDEFGH", editable_positions=[1, 2, 3, 4], n_steps=100)
```

---

## Manuscript Reproduction (`example/`) & Formal Verification (`lean/`)

- **Reproducing Manuscript Results:** See [`example/README.md`](https://github.com/AI-SysBio/POMA/blob/HEAD/example/README.md) for the complete index of all scripts reproducing every main-text benchmark and supplementary validation experiment (**E1–E15**), including calibration-matched `scGPT` adaptation, 500-unique-molecule `MassSpecGym` retrieval, context-matched `ChemBERTa-77M` $\leftrightarrow$ `DreaMS-117M` alignment, representation leakage audits, mask-matched neural vs. analytical Schur conditioning, and unified single-checkpoint evaluation.
- **Companion Zenodo Archive (Code, Scripts & All Benchmark Datasets):** All benchmark datasets, scripts, Lean proofs, and verified result tables are archived in one place on Zenodo ([`10.5281/zenodo.24673082`](https://doi.org/10.5281/zenodo.24673082)).
- **Lean 4 Formalization:** Complete machine-checked proofs of the manuscript's theoretical statements and reusable Mathlib extensions are provided in [`lean/`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/README.md).

---

## Related Repositories

- **[AI-SysBio/LogiCA](https://github.com/AI-SysBio/LogiCA)**: Discrete native-logit contrastive alignment toolbox for biological language models. **POMA** generalizes LogiCA's output-space likelihood-ratio principle from discrete token vocabularies to native continuous measurement densities, and couples directly with any `LogiCA` backbone via [`LogiCAPOMABridge`](https://github.com/AI-SysBio/POMA/blob/HEAD/src/poma/logica_bridge.py) (`pip install "poma-bio[logica]"`).
- **[AI-SysBio/AbRank](https://github.com/AI-SysBio/AbRank)**: Zero-leakage 3-state antibody–antigen and nanobody affinity ranking benchmark ([Kaggle](https://www.kaggle.com/datasets/aurlienplissier/abrank)), used to evaluate unified discrete–continuous `LogiCA-POMA` scoring jointly across unseen-antigen affinity and clinical developability.

---

## Citation

```bibtex
@article{pelissier2026poma,
  title         = {Probabilistic Output-Space Multimodal Alignment for Biological Foundation Models},
  author        = {P{\'e}lissier, Aur{\'e}lien},
  journal       = {arXiv preprint arXiv:2611.40569},
  year          = {2026},
  eprint        = {2611.40569},
  archivePrefix = {arXiv},
  primaryClass  = {cs.LG},
  doi           = {10.48550/arXiv.2611.40569},
  url           = {https://arxiv.org/abs/2611.40569}
}
```

For the companion Zenodo dataset & reproducibility archive (code, scripts, Lean 4 proofs, and all benchmark datasets), cite DOI [`10.5281/zenodo.24673082`](https://doi.org/10.5281/zenodo.24673082).
