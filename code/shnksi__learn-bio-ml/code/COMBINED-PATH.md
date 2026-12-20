# Study biology and ML together

Complete **Learn Genomics** and **Biological Machine Learning** in a smooth, zero-backtracking sequence where **every ML unit runs in order (`01 → 16`)** and every statistics chapter (`S1–S7`) lands right before both the biology chapters and the ML units that use it.

![Six-phase synchronized curriculum interlocking Learn Genomics (Ch 00–58, D1–D5, S1–S7) with Frontier Bio-AI (Units 01–16 and all 6 from-scratch PyTorch builders).](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-00-combined-roadmap.svg)

## Why this order works better

1. **Finish Bio Part 0–1 first (`Ch 00–08`):** Build real molecular intuition (DNA, RNA, proteins) without context-switching into ML on day one.
2. **Pair Phase 1 ML (`01–03`) with Statistics `S1–S4`:** `S1–S2` warms up probability right before **ML 01–02**, and `S3–S4` warms up estimation and error right before **ML 03** (`Builder 1: trainer`).
3. **Run ML `04 → 16` strictly in order during Phase 2:** No jumping ahead to Unit 09 before Units 07–08; every ML model lands immediately after the exact biology chapters and shared datasets (`1000G chr22`, `yeast snf2Δ`, `*E. coli* REL606`, `10x PBMC3k`) it builds on.

---

## Stage 1 · Molecular foundations & ML fundamentals

| Step | Learn Genomics (Bio + Stats) | Biological Machine Learning | Why here |
|---:|---|---|---|
| 1 | [00–01 · Orientation & cell primer](../learn-genomics/reader-prototype/dist/ch-00-the-whole-story.html), then [02–08 · Molecular foundations](../learn-genomics/reader-prototype/dist/ch-02-dna-structure.html) *(optional: [D1](../learn-genomics/reader-prototype/dist/ch-D1-neurons-and-the-cerebellum.html)–[D2](../learn-genomics/reader-prototype/dist/ch-D2-kinases-phosphatases-and-pp2a.html))* | — | Build the full DNA → RNA → protein mental map cleanly before adding ML. |
| 2 | [S1 · Probability](../learn-genomics/reader-prototype/dist/s-S1-probability.html) & [S2 · Distributions](../learn-genomics/reader-prototype/dist/s-S2-distributions.html) | [ML 01 · Count the animals](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#01-experimental-unit), then [ML 02 · Differentiate a prediction](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#02-gradients) | Probability & Bernoulli likelihood from `S1–S2` feed directly into splits, log loss, and logistic gradients. |
| 3 | [09–11 · Transmission genetics](../learn-genomics/reader-prototype/dist/ch-09-mitosis-and-meiosis.html), then [S3 · Sampling](../learn-genomics/reader-prototype/dist/s-S3-sampling-and-estimation.html) & [S4 · Hypothesis testing](../learn-genomics/reader-prototype/dist/s-S4-hypothesis-testing.html) | [ML 03 · Make a network learn on purpose](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#03-training) *(Builder 1: `trainer`)* | Estimation error & finite-sample uncertainty from `S3–S4` frame neural capacity vs. generalization. |
| 4 | [12–15 · Mapping & pedigrees](../learn-genomics/reader-prototype/dist/ch-12-probability-and-testing.html), [16–20A · Genome instability](../learn-genomics/reader-prototype/dist/ch-16-mutation.html), [21–25A · Gene regulation](../learn-genomics/reader-prototype/dist/ch-21-bacterial-regulation.html) | — | Pure biology momentum through classical genetics, mutation, and regulation; ML fundamentals are already locked in. |

---

## Stage 2 · Frontier bio-AI modalities (strict lockstep, ML `04 → 16`)

| Step | Learn Genomics (Bio + Stats + Labs) | Biological Machine Learning | Shared data / handoff |
|---:|---|---|---|
| 5 | [26–27](../learn-genomics/reader-prototype/dist/ch-26-hardy-weinberg.html), [S5](../learn-genomics/reader-prototype/dist/s-S5-variance-and-regression.html), [S7](../learn-genomics/reader-prototype/dist/s-S7-high-dimensional-data.html), [28–29](../learn-genomics/reader-prototype/dist/ch-28-structure-and-inbreeding.html) + `lab-07` | [ML 04 · When ancestry confounds the predictor](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#04-ancestry-shift) | **Shared 1000G chr22 AFR/EUR genotypes** — LD, PCA & cross-ancestry shift. |
| 6 | [30–31](../learn-genomics/reader-prototype/dist/ch-30-quantitative-traits.html), [S6](../learn-genomics/reader-prototype/dist/s-S6-likelihood-and-bayes.html), [32](../learn-genomics/reader-prototype/dist/ch-32-mapping-quantitative-traits.html) + `lab-06` | [ML 05 · Model how a count was observed](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#05-counts) | **Shared Yeast *snf2Δ* RNA-seq** — biological overdispersion & NB offsets. |
| 7 | [33–35 & 35A · Molecular evolution](../learn-genomics/reader-prototype/dist/ch-33-neutral-theory-and-selection-tests.html) + `lab-10` | [ML 06 · Sequence transformers & zero-shot VEP](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#06-sequence-transformer) *(Builder 2: `transformer`)* | Purifying selection → RoPE protein MLM & zero-shot $\Delta\text{LLR}$. |
| 8 | [36–38 · Experimental methods](../learn-genomics/reader-prototype/dist/ch-36-core-molecular-methods.html), then [39–45 · Genomics & sequence](../learn-genomics/reader-prototype/dist/ch-39-genome-landscapes.html) + `lab-01`–`lab-05` | [ML 07 · Regulatory DNA, RC-CNNs & ISM](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#07-regulatory-dna) *(Builder 3: `dnacnn`)* → [ML 08 · Keep training correct at scale](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#08-systems) | **Shared *E. coli* REL606 DNA** — strand symmetry, Shine–Dalgarno ISM, `bf16` & SDPA. |
| 9 | *(Uses Ch 36–38 microscopy & Ch 08 protein backbones)* | [ML 09 · Conditional flow matching & denoising](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#09-flow-matching) | Generative 3D PDB backbones & 2D microscopy restoration right after scaling foundations. |
| 10 | [46–50 · Functional genomics](../learn-genomics/reader-prototype/dist/ch-46-variant-calling.html) + `lab-09` | [ML 10 · Single-cell CountVAE](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#10-single-cell) *(Builder 4: `countvae`)* → [ML 11 · Spatial graphs](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#11-graphs) → [ML 12 · Contrastive alignment](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#12-contrastive) | **Shared 10x PBMC3k UMI counts** — mini-scVI, perturbation baselines, spatial GNNs & InfoNCE. |
| 11 | Revisit [08 · Proteins](../learn-genomics/reader-prototype/dist/ch-08-proteins-and-gene-function.html) *(optional: [D1](../learn-genomics/reader-prototype/dist/ch-D1-neurons-and-the-cerebellum.html)–[D2](../learn-genomics/reader-prototype/dist/ch-D2-kinases-phosphatases-and-pp2a.html) PP2A)* | [ML 13 · 3D protein geometry & SE(3) EGNN](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#13-structure-egnn) *(Builder 5: `egnn`)* | Unites graphs (`ML 11`) + 3D backbones (`ML 09`) into exact SE(3) equivariant message passing. |
| 12 | [51–54 · Human & statistical genomics](../learn-genomics/reader-prototype/dist/ch-51-gwas.html) + `lab-08` *(optional: [D3](../learn-genomics/reader-prototype/dist/ch-D3-repeat-expansion-disorders.html) + `lab-11`)* | [ML 14 · Adapt pretrained models with LoRA](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#14-lora-transfer) *(Builder 6: `lora` + optional `esm2_probe.py`)* | Homology-split transfer learning & calibration under scarce assay labels. |
| 13 | [55–56 · Clinical interpretation & cancer](../learn-genomics/reader-prototype/dist/ch-55-clinical-variant-interpretation.html) | [ML 15 · Calibration, abstention & active wet-lab design](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#15-calibration-active) | ACMG cost thresholds, rare-prevalence PR & closed-loop UCB discovery. |
| 14 | [57–58 · Practice & ethics](../learn-genomics/reader-prototype/dist/ch-57-genomics-in-practice.html) *(optional: [D4](../learn-genomics/reader-prototype/dist/ch-D4-sca12-from-repeat-to-phenotype.html)–[D5](../learn-genomics/reader-prototype/dist/ch-D5-sca12-population-clinic-therapy.html) + `lab-12` + `ps-17`)* | [ML 16 · Freeze a model & defend the study](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html#16-capstone) | Preregistered frozen checkpoint, Model Card & Frontier / SCA12 Capstone Track. |

---

## Optional SCA12 specialization thread (Part D)

If you want to weave the optional **SCA12 (*PPP2R2B* CAG repeat expansion)** track into the sequence above:
1. **At Step 1 (after Ch 08) or Step 11 (before ML 13):** Read `D1`–`D2` (cerebellar Purkinje vulnerability & PP2A B55β structure).
2. **At Step 8 (after ML 07):** Note how single-base ISM behaves on point mutations vs. tandem repeat expansions in the *PPP2R2B* 5′ UTR.
3. **At Step 12 (after Ch 54 / before ML 14):** Read `D3` + `lab-11` (repeat genotyping).
4. **At Step 14 (after Ch 58 / with ML 16):** Read `D4`–`D5` + `lab-12` + `ps-17`, then run **Frontier Track 1 (Genomics & SCA12)** in [STUDY-GUIDE.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/STUDY-GUIDE.md).

All biology links resolve automatically in both the live local ML server (`/biology/...`) and offline when `learn-genomics` sits beside `learn-bio-ml`.
