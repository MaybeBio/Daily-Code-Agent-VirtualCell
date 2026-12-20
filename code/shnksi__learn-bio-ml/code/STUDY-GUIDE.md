# Study guide · Frontier Bio-AI Track

You already know how to ship software. Use that discipline to make every experiment reproducible, then spend your study energy on the questions that separate real bio-AI researchers from tutorial followers: **Which observations are truly independent? What symmetry or likelihood encodes the physics of this assay? Which simple baseline must my neural network beat before I trust it? And what result would make me drop the model?**

For the two-phase combined sequence with *Learn Genomics*, open [COMBINED-PATH.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/COMBINED-PATH.md).

## A weekly rhythm

Budget **60–85 hours** for the 16 units (including all 6 from-scratch PyTorch builders and hand-ins), plus **6–10 weeks** afterward for your **Frontier Portfolio Sprint** on cloud GPUs. Default local runs take 0.03–5.5 seconds on Apple Silicon MPS so you can iterate rapidly on ablations.

For every unit:
1. **Predict before running:** write down the expected direction of an ablation or failure mode first.
2. **Check the math:** work the small numerical contract in `practice/learner.py` (`python practice/check.py N`).
3. **Build when assigned:** on units `03, 06, 07, 10, 13, 14`, implement the PyTorch primitive from scratch in `practice/builders.py` and pass `python practice/build.py <project>`.
4. **Interrogate the reference:** run the lab, change one variable at a time, and write the hand-in while the surprise is fresh.

## Entry check

1. Given a `[32, 77]` matrix and a `[77, 48]` matrix, state the output shape and what entry `(i, j)` means.
2. An animal has 15 technical replicates. Name the split and pooling rule for predicting a brand-new animal.
3. For positive label $y = 1$ with predicted $p = 0.8$, compute Brier loss and negative log-likelihood.
4. Why does changing two variables between runs destroy experimental attribution?

*(Answers: `[32, 48]` with hidden response `j` for sample `i`; whole-animal split with one pooled probability per mouse; `0.04` and `0.223` nats; confounding between main effects and their interaction.)*

## The 6 from-scratch PyTorch frontier builders

Completing all six in [practice/builders.py](https://github.com/shnksi/learn-bio-ml/blob/HEAD/practice/builders.py) gives you a verified, clean portfolio of the core primitives underlying modern bio-AI:

| Builder | Unit | Command | What it proves |
|---|---|---|---|
| `trainer` | 03 | `python practice/build.py trainer` | Exact sample-weighted minibatch loop & autograd hygiene |
| `transformer` | 06 | `python practice/build.py transformer` | Multi-head RoPE/SDPA sequence Transformer & batch independence |
| `dnacnn` | 07 | `python practice/build.py dnacnn` | Exact reverse-complement invariant dilated 1D DNA ConvNet |
| `countvae` | 10 | `python practice/build.py countvae` | Mini-scVI exposure-offset count VAE (NB/Poisson ELBO) |
| `egnn` | 13 | `python practice/build.py egnn` | Exact SE(3)-equivariant 3D coordinate & invariant node updates |
| `lora` | 14 | `python practice/build.py lora` | Frozen base + zero-init rank-r LoRA residual adapter |

## Three assessment gates

**Gate 1 (after Unit 05):** Reconstruct `logistic_gradient`, `stable_loss`, and `train_epoch` without looking at solutions; explain why 1000G chr22 PCs confound shifted ancestry cohorts and why real yeast RNA-seq breaks Poisson variance assumptions.

**Gate 2 (after Unit 13):** Present your six builders' reference comparisons (`transformer`, `dnacnn`, `countvae`, `egnn`). Trace every tensor shape in a forward pass, show zero-shot Δ-LLR, Shine–Dalgarno ISM attribution, the PBMC perturbation baseline audit (where linear transfer beats naive VAE arithmetic!), and exact SE(3) coordinate equivariance (`< 1e-4 Å`).

**Gate 3 (at Unit 16 Capstone):** Freeze a model on the mouse study with preregistered selection, separate calibration split, SHA-256 verification, fresh-process CSV replay, and a completed [MODEL-CARD.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/MODEL-CARD.md). Defend the result — especially if the prevalence baseline wins!

---

## Frontier Portfolio Sprint (6–10 weeks after finishing both courses)

Finishing `learn-genomics` + `learn-bio-ml` makes you fluent across biology, statistics, and core bio-AI primitives. To stand out immediately to **Chai Discovery, Anthropic/OpenAI Bio, or Lila Sciences** — and build toward curing **SCA12** — ship **one open-ended public project on real messy data** using the exact preregistration, homology-split, baseline, and model-card discipline from Unit 16.

Pick the track that matches your immediate target (or combine Track 1 + Track 3 for SCA12):

### Track 1 · Genomics, Regulatory AI & SCA12 (*PPP2R2B*)
- **Target labs:** Anthropic/OpenAI Bio, Arc Institute, clinical genomics AI teams — and directly advances **SCA12** research.
- **Project:** Build a reproducible regulatory & variant-effect evaluation pipeline combining *Learn Genomics* Part D (`D1`–`D5`, `lab-11`, `lab-12`) with Units 06, 07, 14, and 15. Benchmark zero-shot foundation scores (e.g. `esm2_t6_8M` / Evo 2 / SpliceAI / AlphaGenome API) plus a calibrated LoRA head on a real ClinVar or DMS benchmark under **strict gene/homology splits** — and write a quantitative evidence audit evaluating what current regulatory models can and cannot establish for the *PPP2R2B* 5′ UTR CAG repeat expansion across cerebellar transcripts.
- **Key papers:** [AlphaGenome (DeepMind)](https://deepmind.google/blog/alphagenome-ai-for-better-understanding-the-genome/), [SpliceAI (*Cell* 2019)](https://doi.org/10.1016/j.cell.2018.12.015), [ProteinGym (*NeurIPS* 2023)](https://proteingym.org/).

### Track 2 · Virtual Cells & Perturbation Biology
- **Target labs:** Arc Institute (Virtual Cell Challenge), Recursion, Insitro, biotech therapeutics teams.
- **Project:** Take a real multi-donor or multi-cell-line Perturb-seq dataset (Replogle / Norman / Virtual Cell Challenge), enforce **strict unseen-donor or unseen-perturbation × unseen-cell-context splits**, and benchmark `control-mean`, `linear ridge Δ`, `scVI` NB-VAE, and an explicitly perturbation-conditioned architecture. Publish both your code and an honest failure analysis of where nonlinear models beat linear baselines and where they do not.
- **Key papers:** [scVI (*Nature Methods* 2018)](https://www.nature.com/articles/s41592-018-0229-2), [scGPT (*Nature Methods* 2024)](https://www.nature.com/articles/s41592-024-02201-0), [Ahlmann-Eltze et al. (*Nature Methods* 2025)](https://www.nature.com/articles/s41592-025-02772-6).

### Track 3 · 3D Biomolecular Structure, Co-Folding & Active Wet-Lab Design
- **Target labs:** Chai Discovery, Boltz/MIT, EvolutionaryScale, Isomorphic Labs, Lila Sciences.
- **Project:** Start from `tools/esm2_probe.py` + your `EGNNLayer` (Unit 13) + UCB active learning (Unit 15). Train and evaluate a homology-clustered (MMseqs2 ≤30% identity) stability/binding predictor on a real ProteinGym or PDBbind/PP2A-family benchmark comparing physical baselines, frozen ESM-2 embeddings, LoRA, and 3D equivariant features — then wrap it in a calibrated **closed-loop active-learning simulator** demonstrating sample-efficient batch discovery under realistic assay noise.
- **Key papers:** [ESM-2 (*Science* 2023)](https://www.science.org/doi/10.1126/science.ade2574), [AlphaFold 3 (*Nature* 2024)](https://www.nature.com/articles/s41586-024-07487-w), [EGNN (Satorras et al. 2021)](https://arxiv.org/abs/2102.09844), [Chinchilla scaling laws](https://arxiv.org/abs/2203.15556).

---

## Graduation rubric & lab-interview rehearsal

| Dimension | Points | Evidence required |
|---|---:|---|
| Data, biology & split integrity | 20 | Allowed inputs, inference moment, source/license, independent unit, leakage audit (animal/donor/homology/fold/ancestry) |
| Mathematical & symmetry mastery | 20 | Exact gradients/likelihoods, shape trace, numerical/symmetry check (`RC`, `SE(3)`, `LoRA` step-0 identity) |
| Experimental rigor & baselines | 25 | Strong simple baseline (4-mer, 1-distance, control-mean, linear, prevalence), matched budgets, controlled ablations |
| Systems & reproducibility | 20 | Recorded environment & seed, memory/compute accounting, reloadable SHA-256 artifact, fresh-process replay |
| Uncertainty, safety & decisions | 15 | Unit-level metrics with denominators, calibration, abstention or UCB acquisition, honest failure analysis & next wet-lab experiment |

Target **80/100** minimum. Any leakage exposing final test units or a non-reloadable checkpoint fails automatically until repaired.

**Interview rehearsal (for Chai, Anthropic/OpenAI Bio, Lila):** Give a 5-minute cold walkthrough of one project — covering the biological unit, the split that could have leaked, the simple baseline you tried to beat, **one negative result that surprised you**, and the exact wet-lab or independent-cohort experiment that would resolve your biggest open uncertainty — without opening your code.
