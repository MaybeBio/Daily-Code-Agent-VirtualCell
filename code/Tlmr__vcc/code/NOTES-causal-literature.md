# Literature notes — causal structure for perturbation prediction

Working notes for the VCC analytic track and the rejuvenation-target line.
Claims below are attributed to the papers; anything marked *[our test]* comes
from the synthetic benchmark in `lyapunov_test.py`, not from the literature.

---

## 1. MRA as multilinear regression (Borg, Colinge, Ravel)

- Bioinformatics 39(4), btad166, April 2023 — https://doi.org/10.1093/bioinformatics/btad166
- Preprint: bioRxiv 2022.08.11.503572 — https://www.biorxiv.org/content/10.1101/2022.08.11.503572v1
- Code (R): https://github.com/J-P-Borg/BioInformatics
- Group: Montpellier (contact Patrice.ravel@umontpellier.fr)

**Problem.** Classical Modular Response Analysis solves a linear system to infer
local connectivity from global perturbation responses. It is sensitive to noise
and to perturbation intensities; noise propagation makes networks of 10+ nodes
difficult.

**Their contribution.** Reformulate MRA as a multilinear regression. This lets
all replicates and additional perturbations enter one larger, over-determined
and more stable system. Competitive performance up to 1000 nodes. Confidence
intervals on network parameters become meaningful.

**Key detail for us.** Prior knowledge integrated as *known null edges* further
improves results. This is the same support constraint that makes the Lyapunov
fit identifiable — two independent routes arriving at the same requirement.

**Theory recap.** Steady state + implicit function theorem gives a first-order
approximation of f in dX/dt = f(X) without knowing f. Per node i, with the
normalisation r_ii = -1:

    sum_j r_ij R_jk = 0   for all k != i

where R is the measured global response matrix and r the local connectivity.
The regression version stacks these equations over replicates.

**Why this matters now.** MRA's historical limitation was experimental: it needs
systematic single-node perturbation of every node. Genome-wide Perturb-seq *is*
that design, at a scale that did not exist when the method was developed.
CRISPRi hits one node cleanly, and replicates exist.

**Open questions before committing.**
- Scale: 1000 nodes demonstrated, we need ~5000. Sparsity prior should carry it
  but this must be measured.
- r_ii = -1 normalisation makes amplitudes relative. Fine for perturbation
  discrimination, not for absolute logFC.
- Steady-state assumption vs. CRISPRi kinetics (Replogle measures day 5-8).
- Code is R; reformulation is simple enough to port to numpy, keep theirs as a
  reference implementation for validation on their synthetic networks.

---

## 2. Causal Differential Networks / CDN (Wu, Padia, Murphy, Barzilay, Jaakkola)

- ICML 2025 (PMLR 267) — arXiv:2410.03380 — https://arxiv.org/abs/2410.03380
- Code: https://github.com/rmwu/cdn
- MIT CSAIL

**Problem, and note the direction.** *Inverse* of the VCC task: given an
observational and an interventional dataset, identify which variables were
intervened upon. This is the formal statement of the rejuvenation-target
problem — given "old" and "young" states, find the intervention. The authors
name cellular reprogramming as a motivating application.

**Method.** Two jointly trained modules: an amortized causal structure learner
(architecture based on SEA, Wu et al. 2025) mapping each dataset to a putative
graph, and a differential network classifier mapping the pair of graph
representations to intervention targets. Input features are pairwise
correlation (global) plus local FCI estimates on random subsets of k=5
variables, T=100 times. No external knowledge graph is used.

### 2.1 The negative result on deep learning baselines

On five Perturb-seq datasets, no other deep learning method exceeds simple
statistical tests. From their Table 1 (normalised rank of true target, seen
cell lines; 0.5 = chance, 1 = perfect):

| Model      | K562 gw | RPE1 | HepG2 | Jurkat |
|------------|---------|------|-------|--------|
| GEARS      | 0.56    | 0.45 | 0.48  | 0.50   |
| GENEPT     | 0.52    | 0.42 | 0.41  | 0.51   |
| PDGrapher  | 0.54    | 0.49 | 0.49  | 0.52   |
| DGE (Wilcoxon) | 0.82 | 0.89 | 0.79  | 0.84   |
| CDN        | 0.92    | 0.95 | 0.92  | 0.98   |

GEARS (Gene Ontology backbone), GENEPT (LLM gene embeddings) and PDGrapher
(Human Reference Interactome backbone) all sit near chance while a Wilcoxon
rank-sum test does well. Supporting citations they give: Ahlmann-Eltze et al.
2024, "Deep learning-based predictions of gene perturbation effects do not yet
outperform simple linear methods" (bioRxiv 2024.09.16.613342); Kernfeld et al.
2023 (bioRxiv 2023.07.28.551039); Märtens et al. 2024.

**Read this as support for the analytic-first plan, not as proof that learning
cannot work.** The failing methods are specifically knowledge-graph-backed
neural models — which is the design we already moved away from.

### 2.2 The reproducibility ceiling

Citing Nadig et al. 2024 (bioRxiv 2024.07.03.601903, GSE220095): the median
correlation in log-fold change of genes under the same perturbation, across two
experiments in the same cell line, by the same lab, was **0.16**.

This bounds what any model can achieve against held-out measurements. A model
reporting substantially higher correlation on held-out perturbations is either
measuring something else or leaking. Calibrate VCC expectations against this
number, not against intuition.

### 2.3 Analytic identification rule (their Appendix C)

For soft "scale" interventions f(x_i) <- c_i f(x_i):

    Corr(c*x, y) = Corr(x, y)        correlation unchanged at the target
    Cov (c*x, y) = c * Cov(x, y)     covariance changes at the target

So Sigma - Sigma' is nonzero at the target *and* its descendants, while
R - R' is nonzero only at the descendants. **The target is the index where the
covariance differs but the correlation does not.**

Purely analytic, no training. Directly runnable as a rejuvenation-target
detector, and testable on Replogle where the answer is known.

### 2.4 Stated limitations

- No cyclic or feedback relationships; no time-resolved dynamics. They suggest
  future work would need simulators that sample from the steady state of cyclic
  systems, or architectures predicting SDE parameters directly.
- Assumes causal sufficiency (no unmeasured confounders), which they call
  unrealistic in biology.
- Domain shift between synthetic training data and real biology.

**Complementarity.** Feedback loops are exactly what -J^{-1} handles natively,
since matrix inversion sums all path lengths including cycles. Our line is
strong where theirs is explicitly weak.

### 2.5 Transfer finding

Minimal performance drop between seen and unseen cell lines, which they read as
evidence that the functional characteristics of genetic perturbations are
highly transferable even across different data distributions. Encouraging for
the zero-shot framing.

---

## 3. Stationary diffusions (Lorch, Krause, Schölkopf)

- "Causal modeling with stationary diffusions", AISTATS 2024, PMLR 238:1927-1935
- Cited by CDN; not yet read.

Formally the same idea as the Lyapunov route: represent a causal model through
the stationary distribution of a diffusion process. Read before investing
further in the covariance-to-Jacobian direction — likely already answers
identifiability questions we would otherwise rediscover.

---

## 4. What our own synthetic test added *[our test]*

From `lyapunov_test.py` — linear SDE ground truth, Jacobian recovered from
control covariance under a corrupted structural skeleton, never seeing J_true.

- **Unsigned diffusion is worthless here.** Heat kernel on the symmetrised
  skeleton: column correlation ~0.00, perturbation discrimination ~0.45 against
  0.5 for chance. This contradicts the Stage 1 recommendation in `PLAN.md`.
- **Edge signs carry almost all the signal.** True signs give pdisc ~0.05;
  randomised signs 0.47-0.53; all-positive 0.35-0.45. Implication: CollecTRI and
  SIGNOR matter more than STRING despite lower coverage.
- **Split of labour.** Lyapunov recovery from covariance improves profile shape
  (col-corr 0.48 vs 0.31 for structure-only Neumann) but structure-only wins on
  discrimination (pdisc 0.05 vs 0.11). Amplitude vs. direction — keep both.
- **Precision matrix is worse than chance** (pdisc ~0.87, systematically
  anti-correlated). C^{-1} ∝ J only for symmetric J; in a directed system the
  sign inverts. Graphical lasso as a network estimator actively hurts here.
- **Sample size saturates at ~2000 cells.** No improvement from 2k to 50k.
  Skeleton quality is the binding constraint: degrading it from -20%/+20% to
  -45%/+45% drops Lyapunov from 0.48 to 0.21.
- **Noise covariance D barely matters** — full misspecification moved col-corr
  from 0.48 to 0.52.

**Caveat.** The synthetic system is linear, stationary, and the skeleton has
correct signs wherever an edge exists. Real databases get signs wrong, and the
ablation says that is the most expensive error available. Add a run with
10-20% flipped signs before trusting any of this.

---

## 5. Synthesis to test

```
step 1: MRA-regression on Replogle K562          -> J_source
        interventional, well-posed, gives support + signs + amplitudes

step 2: target cell line, no perturbations, only control cells
        fix supp(J) and signs from J_source
        re-fit amplitudes only, via Lyapunov on C_target

step 3: R_target = -J_target^{-1}
        columns = per-knockdown predictions, context-specific by construction
```

Interventional data supplies what covariance cannot (direction and sign);
target-line covariance supplies what K562 cannot (context). Consistent with the
split of labour measured in section 4.

---

## 6. Strategic note

CDN's results suggest the two directions have very different difficulty:
finding the target works well (rank 0.9+), predicting the response profile does
not (all methods near baseline). If the end goal is rejuvenation targets, the
inverse problem may be the more productive one, with VCC serving as a way to
build the data pipeline and the modelling machinery rather than as the
objective itself.
