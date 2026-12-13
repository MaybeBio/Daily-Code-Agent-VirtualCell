# Preregistration

**Commit this file, with its hash and date, before running any analysis script beyond `00_verify_reproduction.py`.**
Do not edit it afterwards. Changes go in an `## Amendments` section at the bottom, dated, with the reason.

- Preregistered on: 2026-12-10
- Model revision under test: `6212145e0131d3744171739ea5232afc6aaa7c76` (`google/cellgemma-e4b`)
- Author: Idris Kulubi

---

## 1. Question

Does CellGemma Stage 1 add predictive signal over its own mean-shift prior, and does the size of
that contribution differ between African-ancestry and Western donor cohorts?

## 2. Hypotheses

- **H1.** Arm A (frozen Stage 1, Western prior, Western decoder) outperforms Arm A0 (prior only,
  no model) on African-ancestry data.
  - *Null:* no difference in Pearson Δ beyond sampling error.
- **H2.** Arm B (African prior) outperforms Arm A, i.e. part of the cross-ancestry error is pure
  prior mismatch.
- **H3.** Arm C (African prior + retrained decoder) outperforms Arm B, i.e. decoder retraining
  contributes beyond fixing the prior.
- **H4.** The A-vs-A0 gap is smaller on African-ancestry data than on platform-matched
  Western data, i.e. the model's contribution is ancestry-dependent.

Each hypothesis is two-sided. We report the direction we find, including when it is the opposite
of the one stated.

## 3. Arms

Stage 1 weights are frozen in every arm in which it runs. No fine-tuning of Stage 1 is performed.

| Arm | Stage 1 | Mean-shift prior | Decoder |
|-----|---------|------------------|---------|
| A   | frozen  | shipped (Western) | shipped (Western) |
| A0  | not run | shipped (Western) | shipped (Western) |
| B   | frozen  | recomputed on African cohort | shipped (Western) |
| B0  | not run | recomputed on African cohort | shipped (Western) |
| C   | frozen  | recomputed on African cohort | retrained on African cohort |

**Note on Arm B prompt coupling:** Because CellGemma's mean-shift prior enters *both* the Stage 1
prompt (`Mean Global prediction:`) and the Stage 2 decoder baseline (`max(0, control + mean_delta)`),
swapping the prior in Arm B changes Stage 1's input as well as the Stage 2 reconstruction. Arm B
therefore uses fresh Stage 1 generations built from the fold-isolated African prior rather than
reusing Arm A's cached Stage 1 outputs.

## 4. Metrics

**Primary:** Pearson Δ, computed to match CellGemma's own reported benchmark so that numbers are
comparable to the published table.

**Secondary, all prespecified:**
- Directional (sign) accuracy per gene.
- Normalised signal recovery against the mean-shift baseline.
- Top-50 differentially expressed gene precision@K.
- GSEA pathway concordance (MSigDB Hallmark).

No metric is added after results are seen. If an unplanned metric turns out to be necessary, it is
reported as exploratory and labelled as such.

## 5. Statistical procedure

- Unit of analysis: the **run** (one prompt, one perturbation, one donor group), not the gene.
  Gene-level units are pseudoreplicated and will inflate significance.
- Uncertainty: bootstrap 95% confidence intervals over runs, 10,000 resamples, seed fixed in
  `src/cellgemma_audit/config.py`.
- Contrast tests: paired bootstrap for continuous metrics; McNemar for sign accuracy.
- Significance threshold: α = 0.05, with Holm correction across the three primary contrasts
  (A vs A0, B vs A, C vs B).
- A result whose confidence interval crosses zero is reported as "no resolution", never as a null
  result and never as a trend.

## 6. Cross-validation

- **Donor-grouped K-fold**, K = 5. Cells from one donor never appear in both train and test.
  Random cell splits are not used at any point.
- The African mean-shift prior is **recomputed inside each fold** from training donors only.
  A prior fitted on all donors has seen the test set.
- Decoder retraining (Arm C) likewise happens inside the fold.

## 7. Sampling

Stage 1 generates at temperature 0.7. We draw **N = 5** samples per prompt, fixed in advance.
Reported metrics are the mean across samples; we additionally report rank stability (mean pairwise
Jaccard of the top-50 across samples) so that sampling noise is visible and is not mistaken for a
calibration effect.

## 8. Inclusion and exclusion

- A cell type is analysed only if it has **≥ 20 donors per condition**. Cell types below that
  threshold are dropped, and the drop is reported.
- Any run whose prompt does not validate against the model card's template is excluded and counted.
- Cohorts that differ from their comparison cohort in **both** ancestry and sequencing platform are
  not used for the primary contrasts. Platform is a known source of decoder miscalibration and
  would confound the result. Such comparisons, if reported at all, are labelled exploratory.

**Verified cohorts and roles:**

| Cohort | Accession / Source | Platform | Donors | Role |
|--------|--------------------|----------|--------|------|
| Burkina Faso Malaria PBMCs (`PMC11947175`) | GEO `GSE273781` (Batch 1), `GSE273785` (Batch 2); Zenodo `10.5281/zenodo.14719257` | 10x Chromium 3' | 126 | Primary African cohort |
| OneK1K European PBMCs | CZ CELLxGENE `dde06e0f-ab3b-46be-96a2-a8082383c4a1` | 10x Chromium 3' | 982 | Primary Western baseline (`01_baseline_audit.py`) |
| Dong PBMC Cytokine Screen | Dryad `10.5061/dryad.4xgxd25g1` (CellGemma `dong` decoder) | 10x Chromium | 3 | Primary platform-matched Western decoder |
| Parse 10M PBMC Cytokine Screen | Figshare `10.6084/m9.figshare.28589774` / HF `slaf-project/Parse-10M` (`parse` decoder) | Parse Evercode | 12 | Exploratory (platform confound vs. 10x) |
| Ethiopia HIV / Leishmania PBMCs | CZ CELLxGENE `126afc71-47fb-4e9d-8aaf-9d9f61e0ac77` | 10x Chromium 5' | 2 / group | Exploratory (< 20 donors/condition) |
| South Africa FRESH Acute HIV | Broad Single Cell Portal / controlled-access dbGaP/EGA | Seq-Well | 4 | Exploratory (platform confound & < 20 donors) |

## 9. Decision rules

| If | Then |
|----|------|
| H1 rejected (A ≈ A0 or worse) on African data | This becomes the headline finding. Report it, and test whether it also holds on Western data before claiming it is ancestry-specific. |
| H1 supported, H2 supported | Calibration matters. Release the recalibrated prior as the primary artefact. |
| H2 supported, H3 not | The prior carries it; decoder retraining is unnecessary. Say so — it makes the fix cheaper and more portable. |
| All nulls | Report that the Western prior transfers adequately to this cohort. A negative result, published as one. |

## 10. What would make us abandon the project

- `00_verify_reproduction.py` cannot reproduce the model card's published examples.
- No available cohort pair differs in ancestry alone (section 8 confound rule).
- Fewer than two cell types clear the donor-count threshold.

In any of those cases we publish the reason, in `findings/`, rather than quietly stopping.

## Amendments

_(none yet — dated entries with reasons go here, never edits above)_
