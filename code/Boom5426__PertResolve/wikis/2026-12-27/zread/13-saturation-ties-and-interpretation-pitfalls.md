

The resolution diagnostics in `pertresolve/resolution/` produce numbers whose *failure modes* are as important as their values. This page documents the three ways those numbers become uninterpretable — **saturation** (a score that physically cannot separate predictors), **ties** (exact-equality collapse that reads as systematic failure), and the surrounding **statistical pitfalls** (negative estimates, floored geometric means, non-monotone recovery curves). Each pitfall is not hypothetical: every one is either guarded by a dedicated test or surfaced as an explicit flag in the report API.

```mermaid
graph TD
    A["Cosine discrimination score<br/>scale-blind by construction"] --> B["Saturation<br/>every graded weight scores alike"]
    A --> C["Adjacent-pair ties<br/>only top predictors collapse"]
    B --> D["saturated flag<br/>SATURATION_TOL = 1e-3"]
    C --> E["tied_adjacent_pairs flag"]
    B --> F["Misread #1:<br/>'benchmark is broken'"]
    C --> G["Misread #2:<br/>'p = 0.00 means always wrong'<br/>actually: strict > over exact ties"]
    D --> H["Correct reading:<br/>ordering is not assessable"]
    E --> H
    A --> I["Tie-aware mid-rank in tie_aware_pds<br/>degenerate prediction → chance (0.5)"]
```

## Saturation: When the Cosine Cannot See Scale

The discrimination score underlying all ordering diagnostics is a cosine, and a cosine is blind to changes of magnitude. This has a direct consequence for the graded-predictor construction used to measure model-ranking resolution: predictors interpolate `(1 − w) · wrong + w · build` with increasing weights `w`, and if the "wrong answer" is chosen poorly, every positive weight produces a vector almost collinear with the right one — so every weight scores identically. The repository's own history demonstrates this: with `toward="panel_mean"` interpolation, "measured on a resolvable benchmark, the seven weights returned 0.500 followed by six values of 1.000." The gradient only appears when the panel mean happens to be large relative to the perturbation-specific part — a property of the dataset, not the predictors, meaning the construction silently measured different things on different data.

Sources: [recovery.py](pertresolve/resolution/recovery.py#L1-L36)

The released default fixes this by interpolating toward **another perturbation's profile** under a fixed derangement (`toward="shuffled"`, implemented as `np.roll(build, 1, axis=0)`). The wrong answer is then wrong in *direction* — which is exactly what a cosine responds to — while carrying the same magnitude and covariance as the right answer, so the mixing weight is the only thing that varies. A cyclic shift is a derangement for any `n ≥ 2`, so no perturbation is ever handed its own profile, and the construction needs no random state.

Sources: [recovery.py](pertresolve/resolution/recovery.py#L137-L156), [recovery.py](pertresolve/resolution/recovery.py#L23-L30)

| Property | `toward="panel_mean"` (superseded) | `toward="shuffled"` (default) |
|---|---|---|
| Wrong answer's error type | Scale (near-zero mean → collinear with truth) | Direction (different perturbation's profile) |
| Cosine visibility | Invisible when panel mean ≈ 0 | Always visible |
| Dataset dependence | Silent — measures different things per dataset | None — weight is the only varying quantity |
| Observed failure | `0.500` then six `1.000`s | Not observed on resolvable benchmarks |
| Random state required | No | No (cyclic shift = guaranteed derangement) |

Sources: [recovery.py](pertresolve/resolution/recovery.py#L23-L30), [recovery.py](pertresolve/resolution/recovery.py#L137-L156)

## Two Levels of Tie Detection: `saturated` and `tied_adjacent_pairs`

Saturation is detected at two granularities, because it manifests in two distinct ways. The **full-range** case is flagged by `RecoveryResult.saturated`: the spread of mean scores (`max − min`) across all seven graded predictors falls below `SATURATION_TOL = 1e-3` — a tolerance chosen as the resolution of a score averaged over a few dozen perturbations, well under any difference a benchmark could act on. In this regime no predictor is distinguishable from any other.

Sources: [recovery.py](pertresolve/resolution/recovery.py#L44-L57)

The **partial** case is the common one at high resolution, and the naive flag misses it: only the *top* predictors collapse together (both are near the split-half reference and genuinely indistinguishable), while the wrong answer at weight 0 still scores far below. The full range stays wide, `saturated` stays `False` — but `p_correct_order` and `p_correct_winner` are `0.00` because the comparison is a **strict `>` over exact ties**. The docstring is unambiguous about the misread: this "reads as the benchmark systematically choosing wrong when it is in fact unable to choose at all." `tied_adjacent_pairs` catches exactly this, listing indices `k` whose predictors `k` and `k+1` score alike within `SATURATION_TOL`.

Sources: [recovery.py](pertresolve/resolution/recovery.py#L92-L104)

Critically, ties are read from the **observed means, not the bootstrap**: "a pair that scores identically on the data scores identically in every resample, so the bootstrap cannot distinguish 'always ordered wrong' from 'never ordered at all.'" The bootstrap over perturbations (`ordering_recovery`) answers a different question — whether another panel from the same assay would reproduce the order — and can quantify uncertainty only where the observed scores differ at all.

Sources: [recovery.py](pertresolve/resolution/recovery.py#L240-L247)

> [!TIP]
> The human-readable `describe()` method deliberately reports the tie note *before* the probabilities, with the comment: "a tie is the reason for them rather than a caveat on them: a reader who sees 0.00 first has already misread it." When consuming `RecoveryResult` programmatically, check `tied_adjacent_pairs` before interpreting `p_correct_order` — a zero probability over a tied pair carries no evidence in either direction.

Sources: [recovery.py](pertresolve/resolution/recovery.py#L106-L125)

## Tie-Aware Ranking Inside the Score Itself

Ties are not only an ordering-recovery concern; they are handled inside the mean discrimination score. `tie_aware_pds` ranks each query profile against every truth profile by cosine distance, and **ties take the mid-rank**: `1.0 − (less + (eq − 1)/2.0) / denominator`. A degenerate prediction (e.g., a zero vector, or a prediction equidistant from all truths) therefore scores **chance (0.5)** rather than winning or losing by an arbitrary sort order. Two tolerance bands implement the tie test: competitors strictly closer are counted with `row < target − 1e-12`, exact ties with `|row − target| ≤ 1e-12`.

Sources: [scaling.py](pertresolve/resolution/scaling.py#L436-L483)

The score is kept **per perturbation** in `_per_perturbation_pds` (the graded-predictor path) so ordering recovery can bootstrap over perturbations rather than over a single averaged scalar. When a `candidate_mask` restricts each query's competitor set, the rank denominator follows the row — a score under a candidate set of size K is a rank among K, not among n — and the query's own truth is always forced into its allowed set.

Sources: [scaling.py](pertresolve/resolution/scaling.py#L436-L455), [recovery.py](pertresolve/resolution/recovery.py#L176-L201)

## Reading Negative Estimates: No Clipping, No Flooring

The signal/noise estimator returns `delta2 = pair2 − 2·eta2/H`, an unbiased estimate of a non-negative quantity. Its docstring states the pitfall outright: **"It can be negative, and that is not an error"** — when the true signal is at or below the noise, a negative estimate is the expected outcome roughly half the time. Clipping at zero "converts an estimate that straddles zero into an exact zero, which reads as certainty about a quantity the data did not resolve, and destroys the axis for precisely the datasets where the question is live." Nothing in the module clips; the sign is preserved and the bootstrap interval is reported alongside.

Sources: [scaling.py](pertresolve/resolution/scaling.py#L26-L33), [scaling.py](pertresolve/resolution/scaling.py#L104-L116)

This decision is enforced by a dedicated test, `test_clipping_at_zero_would_bias_upward_and_erase_the_axis`, which asserts on synthetic no-signal data that the raw estimate is centred on zero, that clipping biases the mean upward beyond 3 standard errors, and that clipping collapses **more than 40% of estimates onto exactly zero**. A companion test reproduces the *other* historical defect: estimating noise from profiles with independent references while measuring signal from profiles sharing one biases `delta2` down by `2·eta2_ref/H` — "the defect that put 13 of 16 real points at exactly zero." The interface contract is: pass profiles that all share one reference, or none at all.

Sources: [tests/test_resolution_scaling.py](tests/test_resolution_scaling.py#L82-L113), [scaling.py](pertresolve/resolution/scaling.py#L35-L42)

The same discipline extends to derived summaries. The geometric mean of nearest-competitor separations is undefined once any separation debiases below zero — flooring those at a small positive value "prints as a small positive number that looks like a measurement" — so `summarise_separations` returns `NaN` for `nn_geomean` and exposes the count as `n_nonpositive` plus the fraction `frac_above_noise` instead. Relatedly, `frac_above_noise` must be **averaged per split, never computed from averaged separations**: the zero-crossing threshold sits on a quantity whose noise shrinks with averaging, so on data with exactly zero separation the fraction reads 0.52 from single splits but 0.59 once six are averaged — the discrepancy is pure artifact. The median has no such problem.

Sources: [scaling.py](pertresolve/resolution/scaling.py#L400-L418), [scaling.py](pertresolve/resolution/scaling.py#L421-L433)

## Near-Ties in Competitor Choice: Cross-Seed Churn

A subtler tie failure lives in the nearest-competitor identification estimator. `nearest_neighbour_rho2` cross-fits *within* a seed — the competitor is chosen on one measurement and evaluated on another, removing the downward selection bias — but it does not cross-fit *across* seeds, so each seed re-chooses the competitor. "When several competitors are near-tied the choice churns between seeds. That churn is then charged to the measurement's noise, where it is indistinguishable from a genuinely unstable separation." Measured on this project's own data, `median(spread)/median(separation)` is **3.587 for Norman and 4.303 for Adamson against 1.094** for a Gaussian synthetic matched on `rho2_nn` and pool size.

Sources: [scaling.py](pertresolve/resolution/scaling.py#L312-L323), [scaling.py](pertresolve/resolution/scaling.py#L247-L251)

`cross_seed_separations` separates the two effects: for each fold, the competitor is fixed once from the mean of the selection seeds' distance matrices, then evaluated only on seeds that took no part in choosing it. It is reported *beside* the released quantity, never in place of it (`cross_seed=True` requires at least four seeds, split into two disjoint folds).

Sources: [scaling.py](pertresolve/resolution/scaling.py#L324-L344), [report.py](pertresolve/resolution/report.py#L267-L270)

```mermaid
flowchart TD
    R["RecoveryResult"] --> Q1{"saturated == True?"}
    Q1 -- Yes --> A1["All 7 weights score alike.<br/>Ordering is NOT assessable.<br/>Do not read p_correct_order."]
    Q1 -- No --> Q2{"tied_adjacent_pairs non-empty?"}
    Q2 -- Yes --> A2["Top predictors are exact ties.<br/>p = 0.00 means 'cannot choose',<br/>not 'chooses wrong'."]
    Q2 -- No --> Q3{"smallest_resolved_gap is NaN?"}
    Q3 -- Yes --> A3["No adjacent pair ordered with<br/>P > 0.9. Benchmark cannot<br/>resolve even the coarsest gap."]
    Q3 -- No --> A4["Report the resolved gap in<br/>synthetic-weight units, with tie<br/>note checked and P(full order)."]
```

## Interpretation Pitfalls Beyond Ties

Three further readings are guarded in the code because intuition inverts them. **Ordering recovery is not monotone in benchmark quality.** At the floor, no predictor is distinguishable; at high resolution, the best two predictors are both near the split-half reference and become indistinguishable again, so recovery *falls*. Measured on dialled configurations, it "peaks around a reference level of 0.705 and declines after. Nothing here should be inverted into a design target without checking which side of that peak the data sit on."

Sources: [recovery.py](pertresolve/resolution/recovery.py#L31-L36)

Second, reference quantities are not bounds. The split-half reproducibility reference is "an empirical reference for interpreting model scores, not a hard ceiling or bound," and the report's module docstring insists the four axes stay separate: "Detection is not a logical precondition for identification, the split-half value is not a hard bound, and no single reference value is used to label a dataset as suitable for model ranking." A dataset can pass detection — every perturbation departs from control — while its perturbations remain mutually indistinguishable, leaving identification (which a discrimination score actually requires) with nothing to reward.

Sources: [report.py](pertresolve/resolution/report.py#L1-L8), [report.py](pertresolve/resolution/report.py#L55-L62), [window.py](pertresolve/resolution/window.py#L9-L14)

Third, the API refuses to emit a number where none is estimable: identification is `NaN` below three cell splits ("say so rather than fall back to a weaker test that would read as the same quantity"), `signal_noise` raises for `h < 2` ("one measurement cannot separate sampling noise from between-perturbation signal"), and `rho2` is `NaN` when `eta2` is zero rather than infinite.

Sources: [report.py](pertresolve/resolution/report.py#L299-L304), [scaling.py](pertresolve/resolution/scaling.py#L119-L122)

| Symptom | What it actually means | Where it is flagged / guarded |
|---|---|---|
| All graded predictors score ~identically | Cosine saturation; scale-blind score, not a benchmark defect | `saturated` flag; `SATURATION_TOL = 1e-3` |
| `p_correct_order = 0.00` | Strict `>` over exact ties → unable to choose, not choosing wrong | `tied_adjacent_pairs`; tie note printed first in `describe()` |
| `delta2 < 0` | Unbiased estimate of a non-negative quantity below noise; expected ~half the time | Never clipped; bootstrap interval reported |
| Many separations ≤ 0 after debiasing | Genuine below-noise separations | `n_nonpositive`; `nn_geomean = NaN` (no flooring) |
| `frac_above_noise` differs when splits averaged | Threshold on shrinking-noise quantity — artifact | Must average fractions per split (docstring warning) |
| Identification spread unstable across seeds | Competitor churn between near-tied competitors | `cross_seed_separations` (fold-fixed competitor) |
| Recovery declines on better data | Non-monotone: top predictors converge at reference | Docstring: peak ≈ 0.705 reference; not a design target |
| `identification_fraction = NaN` | Fewer than 3 splits; spread not estimable | Explicit `notes` entry, no fallback test |
| `rho2 = NaN` | Zero estimated noise → ratio undefined | `signal_noise` returns NaN, not ∞ |

Sources: [recovery.py](pertresolve/resolution/recovery.py#L44-L125), [scaling.py](pertresolve/resolution/scaling.py#L104-L122), [scaling.py](pertresolve/resolution/scaling.py#L400-L433), [report.py](pertresolve/resolution/report.py#L299-L341)

## How These Flags Surface in the Report API

`ResolutionReport` carries the model-ranking result as a nested `RecoveryResult`, and its JSON-serialisable `to_dict()` exports `graded_predictors_saturated` and `tied_adjacent_pairs` alongside the probabilities — with a code comment warning that the scalar conveniences (`p_correct_order`, `smallest_resolved_gap`) are "explicitly model-ranking quantities, not a combined verdict." Non-gating caveats travel in the `notes` tuple (e.g., "detection was not computed", "identification needs at least three cell splits to estimate its spread"). The per-dataset unrankable fractions recorded in the canonical artifact `results/unrankable_canonical.json` follow the same discipline: each dataset stores the fraction with `ci_lo`/`ci_hi` bounds and sample size, under a frozen definition string ("native max-depth + all perturbations + direct split-half energy distance (PCA space)"), with a `matched_n50` variant for pool-size-matched comparison — provenance attached to the number rather than interpretation substituted for it.

Sources: [report.py](pertresolve/resolution/report.py#L127-L163), [report.py](pertresolve/resolution/report.py#L337-L341), [unrankable_canonical.json](results/unrankable_canonical.json#L1-L77)

> [!TIP]
> When building analysis tables from `to_dict()`, treat the exported scalars as *one axis's* evidence. The four measurement axes (detection, identification, split-half reference, model-ranking resolution) answer different empirical questions, and the repository's own benchmark conclusions depend on never collapsing them into a single suitability verdict.

## Where to Go Next

The machinery described here sits on top of the estimators detailed in [Unbiased Signal & Noise Estimation](11-unbiased-signal-and-noise-estimation) and the construction whose failure modes are catalogued here in [Graded Predictors & Ordering Recovery](12-graded-predictors-and-ordering-recovery). The tie-aware score's full definition and its role in model evaluation continue in [Perturbation Discrimination Score](14-perturbation-discrimination-score), while the empirical reference that the top tied predictors converge toward is covered in [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference).