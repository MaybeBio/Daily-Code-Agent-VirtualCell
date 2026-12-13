# Preregistration — does Norman's CRISPRa raise its own target gene?

**Written 6 Dec 2026 at 04:40, before computing anything about Norman in this direction.**

## Why

The whole night has rested on a vector we built ourselves from Norman 2019
(`results/mean_delta_global_norman_ours.json`): with it we measured the reproducibility ceiling
(median r_tot +0.819), validated the pipeline against Google's `norman` decoder (rho = +0.935) and
judged the sign the model emits (71 % against its prior's 79 %). If that vector were badly built,
all three would fall at once.

The hardest and cheapest referee is the **target gene**: Norman is **CRISPRa**, activation, so every
perturbation has to **raise** the gene it activates. That is the opposite direction to the control
already done on Tian (CRISPRi, which lowers its target), which is why it counts as an independent
check and not a repeat.

## What is measured

For each perturbation p with target(s) d (combined ones, `A_B`, contribute both genes):

    delta_d = normalised_mean(p)[d] − normalised_mean(control)[d]
    percentile_d = percentile of delta_d among the deltas of ALL expressed genes of that p

**Control of the control, in the same script:** the same statistic with a random gene (fixed seed 0)
in place of the target, one draw per perturbation.

## The criterion, calibrated against the control and not against an invented number

> **It passes if the target's percentile is above the random gene's percentile with p < 0.05 (paired
> sign test, two-tailed) and the median target percentile exceeds the median random one.**

No absolute threshold ("percentile > 0.9") is fixed, deliberately: the three calibration errors of
this night all came from inventing a number without looking at what the control gives. The random
control sets the scale.

## What it decides

- **If it passes:** the Norman vector is alive and the group-means pipeline does what it says. It
  does not prove that every perturbation has a broad transcriptomic response, only that the
  manipulation reached its target.
- **If it does not:** `medias_por_grupo` has to be reviewed, and a warning added to the three reports
  that depend on that vector before citing any of them.

A **negative** result (the target going DOWN) would be an anomaly and would go in as it is, without
interpretation.
