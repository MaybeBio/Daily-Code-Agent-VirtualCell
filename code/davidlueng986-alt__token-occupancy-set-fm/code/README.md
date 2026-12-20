# Beyond Rank-1 and Truncation: Short-Step Token-Occupancy De-Quantization and Cross-Domain Calibration for Autoregressive Set Foundation Models

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Paper PDF](https://img.shields.io/badge/Paper-PDF-red.svg)](paper/main.pdf)
[![Release](https://img.shields.io/badge/Release-v2.0.0-brightgreen.svg)](#)

> **Anonymous Double-Blind Release (v2.0.0)** — Official code, verified experimental outputs, unit tests, automated JSON-to-LaTeX numeric verifier (`286/286` checks), publication figures, and arXiv/Zenodo-ready LaTeX source for *"Beyond Rank-1 and Truncation: Short-Step Token-Occupancy De-Quantization and Cross-Domain Calibration for Autoregressive Set Foundation Models"*.

## Overview

Autoregressive Set Foundation Models (ASFMs)—causal language models that serialize high-cardinality continuous or discrete sets as ordered token sequences, exemplified by single-cell perturbation models such as **CellGemma-E4B** and **C2S-Scale-Gemma-2-2B** alongside instruction-tuned multi-label LLMs such as **Qwen2.5-3B-Instruct**—suffer from three structural inference failures:

1. **Step-1 Rank-Shadowing & Branch Saturation:** Single-step ($m=1$) logit readouts collapse when upstream items conditionally suppress downstream targets or when step-0 sign branches saturate ($p_0(+) \approx 1.00$).
2. **Finite-Horizon Truncation & Structural Wrong-Sign Drift:** Standard autoregressive decoding ($K \ll V$ tokens) leaves $>95\%$ of a $V \approx 20{,}000$ vocabulary unvisited while emitting $26.5\%\text{--}50.9\%$ wrong-sign tokens—even under deterministic greedy decoding ($T=0$, $26.5\%\text{--}29.4\%$) and multi-draw averaging ($M=4$, $29.2\%$, $814.7\text{\,s}$/condition on T4).
3. **Per-Domain Readout Lock-In:** Dataset-specific decoder MLPs cannot transfer zero-shot across unseen cell lines, assays, or perturbation modalities (CRISPRi $\leftrightarrow$ CRISPRa).

We introduce an **architecture-agnostic two-module framework**:
- **Module 1 — Short-Step Token-Occupancy De-Quantization** (`src/token_occupancy/occupancy.py`): Integrates exact `float32` full-vocabulary conditional probabilities over a short $m \le 32$ rollout via $O(1)$-token KV-cache rollback (dual-branch `+/-` for signed ASFMs; constrained $\mathcal{V}\cup\{\text{EOS}\}$ greedy or exact Proposition 2 importance-sampled survival occupancy `IS-Surv` for variable-cardinality sets), paired with Bayesian $\mathrm{Beta}(\varepsilon, \varepsilon)$ log-odds shrinkage and predictable Doob-compensator rollouts ($2.22\times$ empirical variance reduction on CellGemma-E4B).
- **Module 2 — Universal Residual Readout + Pre-Projection `ScaleNorm` & Control-Set FiLM** (`src/token_occupancy/film_readout.py`): Replaces per-dataset decoders with a single gene-agnostic residual readout applying dimensionless prior-scale normalization (`ScaleNorm`, $\kappa=0.35$, control-scale fallback $0.15\,\mathrm{std}(c)$ at $\Delta_{\text{prior}}\equiv 0$) *before* smooth non-negativity projection ($b_v + \hat{\Delta}_{\text{res}, v} \ge -1.01\times 10^{-6}$ guaranteed identically), with optional Control-Set FiLM conditioned solely on 12 distributional summaries $\mathbf{c}_{\text{assay}} \in \mathbb{R}^{12}$ of *unlabeled* target control cells.

---

## Headline Empirical Results (v2.0.0)

| Benchmark / Experiment | Key Result (Verified 286/286 JSON-to-LaTeX Checks) | Verified Artifact |
| :--- | :--- | :--- |
| **CellGemma-E4B Master Wilcoxon** ($N=215$, 5 splits, 3 cell lines) | **210/215 (97.7%)** Total-DEG wins over Step-1; **18/18** Wilcoxon+BH tests significant ($p_{\text{BH}} \le 1.95\times 10^{-3}$, down to $3.22 \times 10^{-15}$); $m=1\to 64$ monotonic saturation ($98\%$ by $m=32$); $B=4$ Doob compensator cuts variance **$2.22\times$** (`0.4502`, 83.14% of genes) | [`results/final_3assay_loao_and_wilcoxon.json`](https://github.com/davidlueng986-alt/token-occupancy-set-fm/blob/HEAD/results/final_3assay_loao_and_wilcoxon.json), [`results/hepg2_multidraw_and_doob.json`](https://github.com/davidlueng986-alt/token-occupancy-set-fm/blob/HEAD/results/hepg2_multidraw_and_doob.json) |
| **Official Multi-Draw ($M=4$), Greedy ($T=0$), & 256t Head-to-Head** (HepG2 $N=10/15/20$, Jurkat $N=5$) | **22.1× faster than $M=4$** (`36.8s` vs `814.7s`): LOAO `+SN` beats $M=4$ ($P_\Delta$ `0.6426` vs `0.5890`, two-sided $p=3.91\times 10^{-3}$; `PR_res` `+56%`), beats `M=4+SignClamp`, beats Greedy $T=0$ on **15/15** ($p=6.10\times 10^{-5}$; 26.5% wrong signs), and beats 256t on **18/20** ($p=8.20\times 10^{-5}$) | [`results/hepg2_matched20_loao_vs_official.json`](https://github.com/davidlueng986-alt/token-occupancy-set-fm/blob/HEAD/results/hepg2_matched20_loao_vs_official.json), [`results/jurkat_matched5_headtohead.json`](https://github.com/davidlueng986-alt/token-occupancy-set-fm/blob/HEAD/results/jurkat_matched5_headtohead.json) |
| **True 3-Assay Leave-One-Assay-Out** ($N=169$, K562 / HepG2 / Jurkat, 3 seeds) | Fixed pre-projection `+SN` beats Prior, in-domain 4-fold **Control-PCA Ridge**, Train-Mean, and $m=1$ Module 2 on **3/3 unseen cell lines** ($p \le 1.28 \times 10^{-17}$); beats In-Domain CV Oracles on $P_\Delta$ on **2/3**; under strictly non-transductive `no PMI`, FiLM beats No-FiLM on **3/3** (**140/169**, $p=4.92\times 10^{-16}$); strong zero-prior ($\Delta_{\text{prior}}\equiv 0$) recovery (`PR_res` $41\text{--}47\times$ random) | [`results/sa_cpu_strong_accept_audit.json`](https://github.com/davidlueng986-alt/token-occupancy-set-fm/blob/HEAD/results/sa_cpu_strong_accept_audit.json) |
| **Negative Result: Valid-Anchor Source-TTA & Output-Side Tent** ($N=20$ OOD) | Valid disjoint anchor (`AUC_res=0.9214`): `Source:` TTA yields zero OOD gain (all two-sided $p \ge 0.084$); output-side **Tent** slashes entropy **86–97%** (`4.4→0.13 nats`) yet **significantly degrades OOD accuracy** (`-0.0128`, $p=0.0371$ on Norman; `-0.0119`, $p=0.0273$ on HepG2) by re-inducing Rank-Shadowing | [`results/tta_fixed_anchor_and_tent.json`](https://github.com/davidlueng986-alt/token-occupancy-set-fm/blob/HEAD/results/tta_fixed_anchor_and_tent.json) |
| **Cross-Architecture Generalization** (`C2S-Scale` $N=100$, `Qwen2.5-3B` $N=500$) | **C2S-Scale-Gemma-2-2B** ($N=100$): beats $M=4$ (**13.8× slower**), Greedy 256t, and Step-1 on **100/100 cells** ($\rho=0.4165$ vs `0.0794`, $p=3.90\times 10^{-18}$). **Qwen2.5-3B XMLC** ($N=500$): Greedy Surv & Prop 2 `IS-Surv` ($B=4$) prevent GoEmotions post-EOS collapse (`+0.034` AUPRC, $p=1.46\times 10^{-5}$) and beat $M=8$ on EUR-LEX-50 at **6.3× speedup** (`PR` $p=8.79\times 10^{-30}$) | [`results/sa_tier5_scale_summary.json`](https://github.com/davidlueng986-alt/token-occupancy-set-fm/blob/HEAD/results/sa_tier5_scale_summary.json), [`results/sa_nlp_xmlc_fixed.json`](https://github.com/davidlueng986-alt/token-occupancy-set-fm/blob/HEAD/results/sa_nlp_xmlc_fixed.json) |

---

## Repository Structure

```text
token-occupancy-set-fm/
├── src/token_occupancy/       # Core architecture-agnostic Python package (v2.0.0)
│   ├── occupancy.py           # Module 1: KV-cropped dual-branch, constrained survival, & Prop 2 IS-Surv
│   ├── film_readout.py        # Module 2: Control-Set FiLM + Pre-Projection ScaleNorm universal readout
│   └── metrics.py             # Paired Wilcoxon/BH-FDR, directional AUROC/AUPRC, r²@K, NDCG
├── tests/                     # Automated unit tests (incl. analytical Prop 2 unbiasedness & ScaleNorm)
│   └── test_token_occupancy.py
├── experiments/               # Reproducible scripts for Tiers 1–5, figure generator & numeric auditor
│   ├── tier1_synthetic_theory.py
│   ├── tier2_cellgemma_{norman,hepg2,hepg2_official2048,jurkat}.py
│   ├── tier3_loao_3assay_and_wilcoxon.py
│   ├── tier4_tta_negative_ablation.py
│   ├── tier5_cross_architecture.py
│   ├── generate_figures.py    # Regenerates all 5 vector PDF + 300-DPI PNG figures from results/
│   └── verify_paper_numbers.py # Automated 286-check JSON-to-LaTeX numeric verifier
├── results/                   # Complete verified JSON outputs from all 5 experimental tiers
├── figures/                   # 5 publication-ready figures (.pdf + .png)
├── paper/                     # Strict 8-page ICML main body + References + Appendices A–D
│   ├── main.pdf
│   ├── main.tex
│   ├── references.bib
│   └── icml_arxiv.sty
├── reviews/                   # Independent zero-context blind ICML review logs
├── Makefile                   # One-command build: figures, paper, arXiv & Zenodo archives
├── pyproject.toml             # Editable pip installation metadata
├── .zenodo.json               # Zenodo deposit metadata
└── LICENSE                    # MIT License
```

---

## Quickstart

### 1. Install Package & Run Unit Tests + Numeric Audit
```bash
pip install -e .
PYTHONPATH=src python3 -m unittest discover -s tests || PYTHONPATH=src pytest -v
python3 experiments/verify_paper_numbers.py   # Verifies 286/286 numbers in paper/main.tex
```

### 2. Regenerate All Figures & Compile Paper PDF
```bash
make figures   # Regenerates all 5 PDF/PNG figures from verified JSONs in results/
make paper     # Compiles paper/main.pdf via pdflatex + bibtex (strict 8-page main body)
```

### 3. Build arXiv & Zenodo Submission Archives
```bash
make arxiv     # Creates dist/arxiv_submission.tar.gz (ready for direct arXiv upload)
make zenodo    # Creates dist/zenodo_release.tar.gz (full reproducible artifact bundle)
```

### 4. Re-Run Fast CPU Theory & LOAO Experiments
```bash
python3 experiments/tier1_synthetic_theory.py
python3 experiments/tier3_loao_3assay_and_wilcoxon.py
```

GPU scripts run directly on a single 15\,GB T4 GPU (using host-RAM Per-Layer Embedding offloading and 1,024-token chunked prefill for exact unquantized `bfloat16` `google/cellgemma-e4b`).

---

## License

Released under the [MIT License](https://github.com/davidlueng986-alt/token-occupancy-set-fm/blob/HEAD/LICENSE).
