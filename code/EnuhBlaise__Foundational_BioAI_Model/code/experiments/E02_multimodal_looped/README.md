# E02 — Multimodal pretext budget (RNA + surface protein) and looped transformers

Status: complete (first iteration). Results and conclusions: sections 7–9.
Writing style: ASD-STE100 (short sentences, active voice).
Follows E01 (`../E01_pretext_identity_budget/`). Read E01's README first.

---

## 1. Why this question

E01 found two constraints on masked-value pretraining of RNA:

1. **A small biological budget.** The cell explains 5–12 % of the per-gene
   loss; cell identity gets a part of that. Count noise dominates.
2. **A within-cell histogram shortcut.** Per-cell quantile bins let the
   model predict masked bins from the visible bins. The shortcut is worth
   more than all biology. With it, pretraining *removed* identity
   information.

Surface-protein counts (CITE-seq ADT) differ from RNA in the two ways that
matter. Counts are large (hundreds for a positive cell), so sampling noise
per token is small. A panel of ~50 antibodies is chosen to mark cell
identity. **Intuition:** a protein token should carry a larger identity
budget, and a pretext task built on proteins should escape E01's
constraints.

The second question is architectural. A **looped transformer** applies one
block several times with shared weights (Yang et al. 2024; Saunshi et al.
2025). It buys depth without parameters. Iterative refinement could help
when the signal per token is weak: each pass can pool more evidence. The
literature reports gains on algorithmic and reasoning tasks; nobody has
tested it on single-cell pretraining.

## 2. Research questions

- **RQ1 — Budget per modality.** How large is the cell-dependent part of the
  masked-value loss for protein tokens compared with RNA tokens? What share
  is identity? How much of a protein's value can the cell's RNA predict? Is
  the histogram shortcut present for protein tokens?
- **RQ2 — Objective.** Does a pretext task that includes proteins improve
  the cell embedding, where RNA-only pretraining did not? Which design:
  mask both modalities, mask only proteins (cross-modal prediction), or
  protein-only?
- **RQ3 — Looped transformer.** At equal parameters and at equal compute,
  does a looped transformer give a better embedding, better masked-protein
  prediction, or less depth leakage than a standard transformer? Does it
  improve with more loops at test time than it was trained with?

## 3. Hypotheses (written before the sweep)

- **H1.** Protein tokens have a larger budget and a larger identity share
  than RNA tokens. With per-protein bins the protein histogram shortcut is
  smaller than the protein biological budget.
- **H2.** Arms that mask proteins (B, C, D, E) have a positive pretraining
  gain; the RNA-only arm (A) is negative as in E01. Per-cell protein bins
  (F) bring the shortcut back and lower the gain.
- **H3a.** Looped (1 block × 4) beats a 1-layer transformer of equal
  parameters.
- **H3b.** Looped approaches a 4-layer transformer of equal compute (Saunshi
  et al. 2025), with 1/4 of the parameters.
- **H3c.** More loops at test time than in training does not improve the
  embedding (no extrapolation without training for it).

## 4. Goals and objectives

Goal: decide whether a multimodal pretext task removes the E01 constraints,
and whether looping is a useful architectural lever for this kind of data.

| # | Objective | Output |
|---|---|---|
| O1 | Get real CITE-seq data; build a calibrated CITE-seq simulator as a separate module | `scripts/prepare_eccite.py`, `mmlib/citeseq_sim.py`, notebook 00 |
| O2 | Build a multimodal data path on the repo's own data module | `mmlib/mm_data.py` |
| O3 | Measure the budget per modality, cross-modal information and the shortcut | `mmlib/budget2.py`, notebook 01 |
| O4 | Train six objective arms (2 seeds) on simulated and real data | notebook 02 |
| O5 | Implement a looped backbone; compare with iso-parameter and iso-compute transformers; test loop extrapolation | `mmlib/models.py`, notebook 03 |
| O6 | Confirm the main results once on held-out test groups with the repo's `evaluate()` | notebook 04 |

## 5. Method

**Real data.** ECCITE-seq PBMC control sample (Mimitou et al. 2019), the
500-cell subset shipped with the CiteFuse R package (GitHub). RNA (19,521
genes), ADT (49 antibodies incl. 2 isotypes), HTO (4 hashtags). Larger
CITE-seq sets (Zenodo, ExperimentHub, 10x, GEO) were blocked from the
workspace. Hashtag demultiplexing gives 4 samples; 39 doublets removed;
461 cells. Splits hold out whole samples (2 train / 1 val / 1 test).
Labels: Leiden clusters on RNA only, protein only, and both (joint); the
joint clusters are named from markers. All probes are reported against all
three label sets, because labels derived from one modality favour it
(agreement: ARI 0.43–0.68).

**Simulated data.** `mmlib/citeseq_sim.py` adds an ADT matrix to the repo
simulator's RNA (same cells, same latent programmes): 24 type markers, 12
lineage markers, 11 weak antibodies, 2 isotypes; on/off (sigmoid) protein
programmes, non-specific and ambient background, log-normal ADT capture
correlated with RNA depth, per-batch protein shifts, NB counts. Calibrated
to the real data (ADT library percentiles, zero fraction, marker and
isotype ranges, RNA–ADT depth correlation; notebook 00). 3,000 cells,
12 donors, donor-held-out splits.

**Data path.** `MultimodalDataModule` subclasses the repo's
`SingleCellDataModule`: the parent does QC, splitting, leakage audit, HVGs,
vocabulary and RNA tokenization (fitted on train); the subclass appends 49
protein tokens per cell (ids after the RNA vocabulary), bins them per
protein (or per cell, arm F) with edges fitted on train, and masks the
chosen modality. The repo's `pretrain()`, `embed_split()` and `evaluate()`
run on it unchanged.

**Model.** Stem `mm_expression` (gene/protein + value bin + modality + mask
flag; RNA values can be switched off = E01's presence control). Masked-value
classification head (repo). d = 64, 4 heads, 10 epochs simulated / 70 epochs
real (both ~140 optimizer steps), lr 1e-3.

**Arms (RQ2, backbone std2).**

| arm | tokens | RNA values | masked |
|---|---|---|---|
| A_rna_only | RNA | per-cell bins | RNA |
| B_both_values | RNA + protein | per-cell bins | both |
| C_rnapres_maskadt | RNA + protein | hidden (presence) | protein only |
| D_rnapres_maskboth | RNA + protein | hidden | both |
| E_adt_only | protein | – | protein |
| F_adt_percell | RNA + protein (per-cell protein bins) | per-cell bins | both |
| G_bound_maskadt *(added)* | as C, value-scaled ("bound") embeddings | hidden | protein |
| H_bound_adt_only *(added)* | as E, bound | – | protein |
| I_rnapres_to_all_adt *(added)* | RNA + protein | hidden | ALL proteins |
| J_rnavals_to_all_adt *(added)* | RNA + protein | per-cell bins | ALL proteins |

Arms G–J were added during the study; the reason for each is in
LAB_NOTEBOOK (05:50, 08:12).

**Backbones (RQ3, on arms B and C).**

| name | structure | backbone params | passes |
|---|---|---|---|
| std1 | 1 layer | 49.9k | 1 |
| looped1x4 | 1 shared layer × 4, input injection | 49.9k | 4 |
| std2 | 2 layers (RQ2 reference) | 99.7k | 2 |
| std4 | 4 layers | 199.3k | 4 |

Looped models are also scored at 1, 2, 3, 4, 6, 8, 12 loops after training.

**Outcomes.** Linear-probe macro-F1 of the frozen embedding (identity);
pretraining gain = pretrained − same architecture untrained; masked-token
CE per modality (prediction quality); RNA and ADT depth R² (leakage).
Baselines: PCA of RNA, PCA of protein (CLR), joint PCA.

## 6. Layout

```
README.md  LAB_NOTEBOOK.md  BIBLIOGRAPHY.md
mmlib/     citeseq_sim.py (simulator) · mm_data.py (data module, source) ·
           models.py (stem, looped backbone) · budget2.py (RQ1 oracles) · runlib.py
scripts/   prepare_eccite.py · run_budget.py · run_sweep.py (resumable)
notebooks/ 00 data · 01 budget · 02 objectives · 03 looped · 03b cross-modal route + training length ·
           04 test confirmation · 05 synthesis
results/   budget.jsonl · sweep.jsonl · baselines.jsonl · confirmation.json
figures/   PNG exports
data/      eccite_pbmc.h5ad (461 cells, RNA + ADT + HTO, three label sets)
tests/     test_e02_components.py
```

---

## 7. Results

Validation groups, mean of 2 seeds unless marked. Sim = calibrated
simulator; real = ECCITE-seq (461 cells).

**RQ1 — budget per modality (H1 supported).**

| tokens | budget (nats) sim / real | % of per-token loss | identity (nats) sim / real | shortcut vs biology at masked positions (sim) |
|---|---|---|---|---|
| RNA (per-cell bins) | 0.14 / 0.12 | 5.8 / 5.1 % | 0.04 / 0.07 | 0.38 vs 0.11 (shortcut wins) |
| protein, per-protein bins | **0.29 / 0.18** | 12.2 / 8.0 % | **0.20 / 0.10** | 0.13 vs 0.25 (biology wins) |
| protein, per-cell bins | 0.21 / 0.06 | 7.4 / 2.5 % | 0.21 / 0.07 | **0.63 vs 0.20** (shortcut 3×) |

The cell's RNA explains 67 % (sim) / 62 % (real) of the protein budget.

**RQ2 — objectives, 10 epochs (H2 not supported).** Gains: A (RNA only)
−0.09 sim / −0.10 real; B −0.06 / −0.02; C −0.04 / −0.07; D +0.00 / +0.02;
E −0.04 / +0.03; F (per-cell protein bins) −0.12 / −0.13; G +0.01 / −0.07;
H −0.13 / −0.20; I +0.04 / −0.02; J −0.01 / −0.06. All far below PCA
(sim: RNA 0.80, protein 0.96, joint 0.95; real: joint 0.89).

**New finding — binding.** With a fixed protein panel every cell has the
same tokens; additive embeddings + mean pooling keep only the bin
histogram. Protein-only untrained probe F1 0.36 → 0.89 (sim) and 0.30 →
0.58 (real) with value-scaled embeddings.

**New finding — readout.** At 10 epochs, the protein profile imputed from
RNA alone is worse after training than before (sim 0.10–0.13 vs 0.30–0.32).

**Training length (simulated, 40 epochs).**

| arm | 10 ep gain | 40 ep gain |
|---|---|---|
| A RNA only | −0.05, −0.13 | +0.03 (1 seed) |
| **C 25 % proteins masked** | −0.01, −0.08 | **+0.14, +0.11** |
| I all proteins masked | +0.07, +0.01 | +0.11, +0.03 |

**RQ3 — looped transformer (10 epochs).** Looped − std1 (equal parameters):
probe F1 −0.016 to +0.002, masked-protein CE −0.002 to +0.007 → **H3a not
supported**. Looped − std4 (equal compute): +0.01 to +0.04 → H3b holds only
because std4 is no better than std1. Output at 1 vs 12 loops differs by
≤ 0.02 probe F1 and ≤ 0.01 nats → **H3c supported**: the model barely uses
its loops. Looped and std4 cost 3–4× the time of std1.

**Test groups (notebook 04, seed 0, simulated, repo `evaluate()`).** A
−0.114 [−0.177, −0.069]; D +0.016 [−0.010, +0.027]; G std2 / looped / std1
+0.003 / +0.006 / +0.007 (intervals span 0). Every verdict "does NOT beat"
scaled PCA (0.869). Real test sample: A 0.63 vs 0.70 untrained; D 0.78 vs
0.78; joint PCA 0.94.

## 8. Conclusions

1. Protein tokens give a pretext target with ~2× the biological budget of
   RNA, mostly identity, and less shortcut than biology — **if** they are
   binned per protein. Per-cell bins bring the E01 shortcut back at 3×.
2. Fixed-panel modalities need value binding to reach a pooled embedding.
3. At ~140 steps no objective improved the embedding. With 4× the training,
   masking proteins (C) gave +0.11 to +0.14 — the largest gains in E01 +
   E02 — while RNA-only gave +0.03. The constraint moved from the signal
   (RNA) to optimization (protein).
4. The looped transformer did not improve identity, protein prediction or
   depth leakage, and used ~1 effective pass. Depth was not the bottleneck.
5. No model reached PCA. The best transformer (sim 0.59) is far from
   protein PCA (0.96) on data where protein carries most of the identity.

## 9. Future studies

1. Training-length curves (10–160 epochs) for every arm, with the embedding
   probe as the primary curve; repeat RQ3 at the saturated length.
2. Looping with random loop counts in training and harder targets
   (rare-type proteins, perturbation response).
3. Count-likelihood protein targets with isotype-based background
   (totalVI / dsb style).
4. A large, many-donor real CITE-seq set (e.g. Hao et al. 2021).
5. Binding by design: value-scaled embeddings vs attention pooling vs [CLS].
6. Report the imputed-profile readout beside the embedding probe for every
   cross-modal objective.

## 10. Repository runs for this study

- Repo `pytest tests/`: 114 passed. E02 tests
  (`tests/test_e02_components.py`): 9 passed.
- `run.py +experiment=smoke_test`: runs; same verdict as E01.
- No change to `src/`; all new components register through the registry.
- The E01 full reference runs (`pretrain_synthetic`, `leakage_ablation`)
  were not repeated: `src/` is unchanged since E01, so they would reproduce
  E01's numbers exactly.
