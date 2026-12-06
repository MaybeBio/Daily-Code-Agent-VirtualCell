# Knockdown from natural variation — result and recommendation

**Verdict: the method as specified does not beat what we already submit, and
should not be developed in this form. One specific change — denoising the
regressor — is the only version worth a second attempt, and the reason is
measured, not guessed.**

Everything here is in `experiments/natvar/`; nothing outside it was modified
except three additive flags on `src/stage10_submission.py`
(`--natvar`, `--natvar-weight`) used to score the output with the competition's
own metrics.

## How this was adapted to the 2026 challenge

The brief was written for the 2025 task (H1 hESC). The 2026 task gives three
anonymised contexts with **control cells only** — no perturbations at all — so
the method can be *applied* there but not *evaluated* there. Evaluation
therefore runs on the Nadig 2024 **Jurkat** CRISPRi screen, which supplies both
the control population the method reads and the measured knockdowns to score
against, and which is the line behind context A.

Data facts checked rather than assumed:

| | value |
|---|---|
| file | `data/raw/scperturb/NadigOConner2024_jurkat.h5ad`, 262,956 × 8,882 |
| target column | `perturbation` (2,394 values) |
| control label | **`control`** — not `non-targeting` — 12,013 cells |
| `X` | raw integer counts (verified), 10–13k UMI per cell |

Two further changes to match the 2026 task: evaluation is restricted to the
**least-essential 30%** of Jurkat's targets, because the challenge's 300 targets
are non-essential (DepMap median +0.099) while the screen's best-covered genes
are the opposite; and the decisive metric is `cell-eval2 --preset vcc2026`
against a reference bundle built from the same line, not a correlation.

## Applicability — the one clearly positive finding

The estimator needs the target to vary in the control population (≥5% of cells
non-zero). On the challenge's own control cells:

| context | usable targets | of the 31 the K562 lookup cannot cover | median non-zero fraction |
|---|---|---|---|
| A (Jurkat) | **299 / 300** | **31 / 31** | 64.4% |
| B (HeLa) | 297 / 300 | 29 / 31 | 53.5% |
| C (CAL-33) | 298 / 300 | 30 / 31 | 55.8% |

So the method is applicable almost everywhere, including every target where our
current submission falls back to a weak trained model. That is its only
structural advantage.

## Intrinsic quality — 1,096 targets, Pearson on the top-200 DE genes

Every number below is from the corrected code (see *Three errors found on
review*). The baseline — the leave-one-out mean delta over the other targets —
is 0.430 in every row.

| how the confounders are handled | natvar | best mixture with the baseline |
|---|---|---|
| **residualized, depth + 5 PC + cycle** | **−0.018** | α=0.40 → 0.444 |
| residualized, depth + cycle, **no PCA** | +0.042 | α=0.20 → 0.459 |
| **stratified**, 4 depth bins × 3 phases, no PCA | +0.042 | α=0.20 → 0.460 |
| stratified, 6 depth bins × 3 phases | +0.044 | α=0.20 → 0.460 |
| **nothing removed** | **+0.091** | α=0.20 → **0.462** |
| 10 PC instead of 5 | −0.009 | α=0.30 → 0.439 |
| 15 / 60 bins | −0.015 / −0.019 | α=0.40 → 0.443 / 0.444 |
| kd_frac 0.1 / 0.3 | −0.018 / −0.018 | — |

The ordering is monotone in how much is removed: **every form of confounder
correction costs signal, and the more it removes the more it costs.** The
stratified estimator, which conditions on depth and phase instead of projecting
them out and uses no PCA at all, recovers most of the loss (−0.018 → +0.042)
but still does not beat leaving the data alone (+0.091).

The diagnostics move the same way. In the corrected variants the per-gene
quality tracks the target's control expression (ρ 0.27–0.33), the spread of its
binned values (0.21–0.23) and the fraction of cells where it was detected at all
(0.27–0.33); under PCA residualization all three collapse to ~0.04.

Two steps of the brief are inert by construction and were confirmed flat:
Pearson is invariant to positive scaling, so the leave-one-out calibration
cannot change it (only MAE), and `kd_frac` only scales the prediction.

## Under the competition metric (dispersion-0 emission, least-essential 30%)

| member | lookup ×1 | natvar alone | natvar alone, no-resid | lookup + natvar 0.3 | + no-resid 0.3 | + no-resid 0.6 |
|---|---|---|---|---|---|---|
| pds | **0.8009** | 0.0202 | 0.0890 | 0.7861 | 0.7744 | 0.7923 |
| nmae | 0.3481 | −0.1400 | −0.0842 | 0.3506 | **0.3727** | 0.3657 |
| fid | 0.8400 | 0.5336 | 0.5350 | 0.8339 | **0.8556** | 0.8552 |
| reach | 0.3939 | −0.0780 | −0.0540 | **0.4060** | 0.4030 | 0.3981 |
| jac | −0.6369 | −0.8138 | −0.7940 | −0.6383 | −0.6354 | −0.6367 |
| **overall** | **0.2910** | −0.0797 | −0.0514 | 0.2897 | 0.2950 | **0.2958** |

Alone, the predictor is **worse than predicting the context mean** (which is 0
on this scale): `pds` 0.02–0.09 means its profiles barely distinguish one
target from another. Blended with the lookup it adds **+0.005** at best — a
margin this project has learned not to trust, since three local gains of this
size and larger have failed to reproduce on the leaderboard.

## Three errors found on review

Re-reading the implementation after the first result turned up three
deviations, all now fixed and all re-run; none changes the headline, because
none of them can affect a correlation.

1. **The knockdown point.** The brief's `log1p(0.15 · mean(expm1(x)))` was
   implemented as `log1p(0.15 · expm1(mean(x)))` — `expm1` of the mean rather
   than the mean of `expm1`. It enters as one scalar multiplying the whole
   delta, so Pearson is untouched, but magnitudes — and therefore the log2FC
   export scored by the competition metric — were wrong.
2. **The ≥5% detection rule was applied to the residuals**, which are signed, so
   `x > 0` no longer meant "detected". In practice it excluded nothing
   (2,163 of 2,163 targets passed), so it was permissive rather than
   restrictive, but it was not the stated rule.
3. **A field reported as the regression's R² actually held `sxx`**, the weighted
   spread of the binned regressor. The diagnostic quoted in the first version of
   this report as "quality correlates with R²" should read "correlates with the
   spread of the binned target expression".

## Diagnosis: noise in x, and specifically dropout

The two candidate explanations were confounders and noise in the regressor. The
measurements separate them cleanly.

- **Extrapolation distance is not the problem.** The binned target expression
  spans a median of 1.48 log1p units, and the 85%-knockdown point sits only
  **0.23 spans** below the control mean. The regression is read just outside
  the range it was fitted on, not far beyond it.
- **The regressor is mostly dropout.** A median of **48.3%** of control cells
  have zero counts for the target gene. The variation the method regresses on
  is therefore dominated by whether that gene was sampled at all, not by how
  much of it the cell really had.
- **That is why residualizing kills the signal.** Depth and cell state are the
  axes along which a zero-inflated count co-varies with everything else. Remove
  them and what remains in x is close to pure Poisson noise, whose slope
  against other genes is zero — hence −0.018. Keep them and the slope inherits
  real co-expression along with the artefact — hence +0.091. The confounders
  are not a nuisance sitting beside the signal; in this construction they *are*
  most of it.
- Consistent with that, in the no-residualize variant the per-gene quality
  correlates with the target's control expression (ρ 0.266) and with the
  regression's own R² (ρ 0.206); in the residualized variant both correlations
  vanish (0.043, −0.102). Where the gene is measured well, the method works
  better — which is the signature of measurement noise, not of confounding.

## Recommendation

**Do not develop the specified form further.** The ceiling is set by the
regressor, not by the model fitted on top of it: a multivariate regression over
a noisy, 48%-zero x will inherit the same attenuation.

If it is revisited, the one change that addresses the measured cause is to
**replace x with a denoised estimate of the target's expression** — a kNN- or
latent-smoothed rate (scVI's decoded rate, MAGIC-style pooling, or simply the
mean over each cell's neighbours), so that the variation being regressed on is
the cell's actual level of the gene rather than its sampling. That is worth one
day if a day is free, and its own success criterion should be the same one used
here: the blend must beat the lookup under `cell-eval2 --preset vcc2026` by
more than 0.01 on the least-essential proxy, on two lines, before it earns a
submission slot.

A second, cheaper idea from the same measurement: the method's unique value is
the 31 targets the K562 screen never perturbed, where we currently fall back to
a trained model. Even a weak line-specific predictor could beat that fallback
on those 31 alone, and that comparison — natvar versus the model, restricted to
uncovered targets — was not run here and is the one remaining question worth
answering before the method is closed for good.

## Files

| path | what |
|---|---|
| `natvar.py` | the estimator, the evaluation and the ablation flags |
| `export_profiles.py` | converts the log1p deltas to log2FC profiles for the scorer |
| `applicability.py` | the ≥5% check on the challenge's own control cells |
| `results_*.csv`, `summary_*.json`, `log_*.txt` | per-gene results and run logs |
