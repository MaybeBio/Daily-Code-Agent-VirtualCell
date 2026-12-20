# E01 — The pretext budget: how much of masked-expression pretraining is about cell identity?

Status: complete (first iteration). Results and conclusions: sections 7–9.
Writing style: ASD-STE100 (short sentences, active voice).

---

## 1. Why this question

Earlier work in this repository (`Notebooks/06`–`09`) found three facts:

1. Masked-value pretraining did not improve the cell embedding over the same
   network with random weights.
2. During training the embedding learned sequencing depth (depth R² rose).
3. The model trailed PCA by a large margin on held-out donors.

Changes to tokenization, attention and loss did not fix this. That pattern
points away from architecture and towards the training signal itself.

**Intuition.** In language, the context of a masked word removes most of the
uncertainty about it. In single-cell counts, the value of a masked gene is
mostly count-sampling noise (negative binomial). No context can predict that
noise. Only a small part of the loss depends on the cell at all. Inside that
small part, cell identity competes with technical factors (depth, batch). If
identity gets a small share of a small budget, a model that minimizes the
loss has little reason to encode identity. The constraint is then the
**information budget of the pretext task**, not model size or architecture.

## 2. Research questions

- **RQ1 — Measurement.** How large is the cell-dependent part of the
  masked-value loss? How does it divide between depth, batch and cell type?
- **RQ2 — Dependence.** How does this budget change with data properties
  (depth level, depth variation, strength of identity programs, batch
  strength)? Does the identity budget predict the gain from pretraining
  (pretrained minus untrained probe F1) across data regimes?
- **RQ3 — Intervention.** Can a change to the pretext target give identity a
  larger budget, and does the embedding improve when it does? Two
  interventions: (a) depth equalization by binomial thinning, (b) gene-module
  ("metagene") tokens that pool counts and so reduce sampling noise.

## 3. Hypotheses (written before the sweep)

- **H1.** The cell-dependent part is below 10 % of the gene-only loss at
  10x-like depth. Cell type gets less than one third of it.
- **H2.** Across regimes, the pretraining gain rises with the identity
  budget (Spearman ρ > 0.6).
- **H3a.** Thinning removes the depth share, but also removes counts. The
  identity budget in nats does not increase, so the gain does not improve.
- **H3b.** Module tokens increase the identity budget per token and the gain
  from pretraining.

## 4. Goals and objectives

Goal: decide if the weak result of masked-value pretraining is a property of
the pretext signal, and find a target that removes the constraint.

| # | Objective | Output |
|---|---|---|
| O1 | Build an estimator of the pretext budget. Check its bias. | `lib/budget.py`, notebook 01 |
| O2 | Measure the budget on the default simulator and on real PBMC3k. | notebook 01 |
| O3 | Generate 9 data regimes with the repo simulator. Measure budget and pretraining gain (2 seeds). | notebook 02 |
| O4 | Implement thinning and module tokens as registered components. Measure budget and gain on simulated and real data. | notebook 03 |
| O5 | Confirm the main result once on held-out **test** donors with the repo's own `evaluate()` (mandatory baselines, donor-level intervals). | notebook 04 |

## 5. Method

**Budget estimator (oracle).** For each token we know the gene, the target
bin, and the cell's depth, batch and type. We fit a predictor
`p(bin | gene, S)` for every subset `S` of {depth, batch, type} on training
tokens and score cross-entropy (CE) on held-out tokens. `CE(gene only) −
CE(S)` is the loss reduction that `S` makes available. A Shapley
decomposition gives each factor a share that does not depend on the order of
entry. Two predictors: smoothed count tables (non-parametric, biased low for
large `S`) and a small MLP (primary). No neural foundation model is involved;
the oracle describes the task, not a model.

**Context ratio.** `(CE(gene only) − CE(all factors)) / CE(gene only)`. This
is the fraction of the loss that the cell can explain.

**Ladder.** We place the trained model's validation loss on the oracle
levels. If the model reaches `CE(depth+batch)` but not `CE(all)`, it learned
the nuisance first.

**Representation gain.** Linear-probe macro-F1 on frozen embeddings of
validation donors: pretrained minus the same architecture untrained. PCA is
reported beside it.

**Data.**
- Simulated: `src/data/synthetic` (negative-binomial counts, depth and batch
  effects, donors nested in batches). 9 regimes in `lib/regimes.py`, each
  moving one axis from the default. 3,000 cells, 1,000 genes, 12 donors,
  donor-held-out splits.
- Real: 10x PBMC 3k (one healthy donor, 2,638 cells, 8 annotated types).
  Raw UMI counts are recovered exactly from the public cellxgene example
  file (`scripts/prepare_pbmc3k.py`, maximum deviation from integers 6e-5).
  One donor means a random split; every real-data number is labelled so.
- Data hosts for Census / 10x / GEO were blocked from this sandbox; GitHub
  was reachable, which is why PBMC3k comes from the cellxgene repository.

**Model.** Repo defaults scaled for CPU: expression stem + set transformer,
d=64, 2 layers, 4 heads, 21 per-cell bins, up to 256 tokens per cell,
masked-value classification head, 10 epochs, lr 1e-3.

**New components (no change to `src/`).**
- `lib/thinning.py` — registered source `thinned`: binomial thinning of every
  cell to the 10th-percentile depth.
- `lib/module_tokenizer.py` — registered tokenizer `module_binned`: genes
  k-means-clustered on training cells into 32 modules; tokens are module sums.
- `lib/global_tokenizer.py` — registered tokenizer `global_binned`: bin edges
  fitted once on pooled training values (added after the shortcut finding).
- `lib/presence_stem.py` — registered stem `presence`: sees detected genes,
  no value bins. Causal control for the shortcut (added after the finding).

## 6. Layout

```
README.md            this file: question, design, results, conclusions
LAB_NOTEBOOK.md      dated log: observations, decisions, problems
BIBLIOGRAPHY.md      sources for the ideas used here
lib/                 budget estimator, regimes, thinning source, module tokenizer, run helpers
scripts/             prepare_pbmc3k.py, run_budget.py, run_sweep.py (resumable)
notebooks/           00 design and data, 01 budget, 02 regime sweep, 03 interventions,
                     04 test-donor confirmation, 05 synthesis
results/             budget.jsonl, sweep.jsonl, confirmation.json, logs
figures/             PNG exports of the main charts
data/pbmc3k_counts.h5ad
```

Reproduce (from this folder, after `pip install -r ../../requirements.txt`):

```bash
python scripts/prepare_pbmc3k.py <cellxgene pbmc3k.h5ad> data/pbmc3k_counts.h5ad
python scripts/run_budget.py
python scripts/run_sweep.py
jupyter nbconvert --to notebook --execute --inplace notebooks/*.ipynb
```

---

## 7. Results

Numbers are validation donors, mean of 2 seeds, unless marked "test".
Simulated = default regime unless named. Full tables in the notebooks.

**RQ1 — the budget is small (H1 supported).**

| data | CE(gene) | biological budget | % of CE(gene) | depth / batch / type share |
|---|---|---|---|---|
| simulated, default | 2.39 | 0.136 nats | 5.7 % | 45 / 27 / 27 % |
| simulated, 9 regimes | 2.32–2.49 | 0.11–0.20 | 4.6–8.2 % | type 14–85 % |
| PBMC3k (real) | 2.24 | 0.272 | 12.1 % | 42 / – / 58 % |

Count noise is 75–95 % of the per-gene loss in every configuration.
A prediction in notebook 00 (smaller budget on real data) was falsified:
PBMC types differ more than simulated types.

**Unplanned finding — a within-cell shortcut.** The trained model's loss
(2.14) went *below* the oracle that knows depth, batch and type (2.29 at
masked positions). An oracle given only the gene and the histogram of the
cell's *visible* bins reaches 2.06. Per-cell equal-frequency bins fix each
cell's bin histogram, so visible bins tell which bins the masked tokens
fill. The shortcut is worth 0.15–0.44 nats, 1.1–3.7× the full biological
budget, in every regime and on PBMC3k. Cell type adds 0.005–0.07 nats
beyond it.

**RQ2 — the budget does not predict the gain (H2 not supported).**
Pretraining *lowered* the probe F1 in all 9 regimes (−0.09 to −0.20, both
seeds negative everywhere). Spearman(gain, identity budget) = −0.33,
p = 0.38. Depth R² of the embedding rose in every regime. Exploratory:
the identity budget correlates with how much identity *survives*
(retention ρ = 0.63, p = 0.07).

**RQ3 — interventions.**

| arm | sim gain | PBMC3k gain | shortcut (sim / real, nats) | note |
|---|---|---|---|---|
| per-cell bins (repo default) | −0.132 | −0.126 | 0.34 / 0.44 | |
| thinned to 10th-pct depth | −0.161 | −0.227 | 0.43 / 0.48 | depth gone, shortcut larger (H3a supported) |
| global bins | −0.156 | −0.210 | 0.40 / 0.67 | depth channel opens (H3c not supported) |
| modules (32, k-means) | −0.004 | −0.052 | 0.00 / 0.00 | no shortcut, but modules lose identity (H3b not supported) |
| **presence-only stem** | **+0.039** | **+0.038** | closed | 4 of 4 runs positive |

PBMC3k probe F1: presence-only 0.79, repo default 0.57, PCA 0.89.

**Test donors (repo `evaluate()`, seed 0, 3 donors).**

| arm | pretrained − untrained | donor-level 95 % interval | vs scaled PCA |
|---|---|---|---|
| per-cell bins | −0.105 | −0.141 to −0.055 | 0.236 vs 0.869 |
| presence-only | −0.002 | −0.017 to +0.028 | 0.416 vs 0.869 |
| modules (32) | −0.003 | −0.016 to +0.028 | 0.309 vs 0.869 |

## 8. Conclusions

1. The masked-value pretext task gives little reward for identity: the
   cell explains 5–12 % of the per-gene loss and identity a part of that.
   Count noise dominates the target.
2. Per-cell quantile binning adds a shortcut that is larger than all
   biology together. The model learns it, and its loss drops below what
   biology alone allows.
3. The shortcut, not the size of the budget, sets the sign of the
   pretraining gain. With the shortcut, pretraining destroys identity
   information (confirmed on test donors). Without it (same data, same
   target), the gain is positive on validation and neutral on test.
4. Removing depth (thinning) or changing the bin edges (global) moves the
   shortcut rather than removing it.
5. Lower pretext loss went with worse embeddings. The pretext loss is not
   a model-selection signal for this objective.
6. Even without the shortcut no model approached PCA. The small identity
   budget is the remaining ceiling.

Earlier repository results ("pretraining does not help") are therefore
partly caused by the default tokenizer/objective pair, not only by scale.

**Limits.** Small models, 10 epochs, 2 seeds; simulated per-gene counts
are higher than real data; PBMC3k is one donor (random split); the oracle
is a lower bound on usable information.

## 9. Future studies

1. Shortcut-free targets: count likelihood (NB) on raw counts with depth
   as an offset, with the masked genes' values fully hidden.
2. Depth as an input token, not something to infer; check that embedding
   depth R² falls.
3. Better pooled tokens: NMF or pathway modules; sweep module count.
4. Scale: embedding-quality scaling curves (not loss curves) for
   presence-only vs binned models on Census with many donors.
5. Audit published objectives (scGPT-, Geneformer-style) with the oracle
   ladder on real corpora.
6. Add the oracle ladder (CE gene / biology / histogram) to `src/eval` as a
   standard training diagnostic.

## 10. Repository runs done for this study

- `pytest tests/`: 114 passed.
- `run.py +experiment=smoke_test`: completes; verdict "does NOT beat
  scaled_pca" (0.378 vs 0.841).
- `run.py +experiment=pretrain_synthetic` (repo reference: d=128, 4 layers,
  512 tokens, 6,000 cells, 20 epochs, ~1M parameters): pretrained probe F1
  0.203, untrained 0.350, scaled PCA 0.893; depth R² 0.92 vs 0.83 untrained.
  **This independently replicates the E01 pattern at 15× the parameters and
  2× the training length**: pretraining with per-cell bins removed identity
  information and added depth information.
- `run.py +experiment=leakage_ablation` (same model, random cell split):
  pretrained 0.190, untrained 0.375, PCA 0.902; depth R² 0.93 vs 0.84.
  The random split did not rescue the model (0.190 vs 0.203 donor-held-out)
  and inflated PCA only slightly (0.902 vs 0.881). At this scale the
  pretraining loss of identity is larger than any split leakage effect.
- Artifacts: `results/repo_runs/{smoke,pretrain_synthetic,leakage_ablation}`.
