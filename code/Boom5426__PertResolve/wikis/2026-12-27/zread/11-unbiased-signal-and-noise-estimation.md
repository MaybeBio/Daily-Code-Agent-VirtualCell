

Every resolution diagnostic in PertResolve ultimately reduces to one comparison: how far apart two perturbations' true profiles are, relative to how far apart two *repeated measurements of the same* perturbation land by chance. Neither quantity is directly observable, and naive estimators of the first are contaminated by the second. This page documents `pertresolve/resolution/scaling.py` — the module that estimates both terms without bias, refuses to sanitize its output, and derives everything from a single Gram matrix so that resampling and permutation are index operations rather than recomputations. It sits between [Energy Distance Between Cell Sets](10-energy-distance-between-cell-sets), which characterizes within-perturbation separation, and [Graded Predictors & Ordering Recovery](12-graded-predictors-and-ordering-recovery), which consumes these estimates to test whether a predictor ordering survives the measurement.

Sources: [scaling.py](/pertresolve/resolution/scaling.py#L1-L12), [__init__.py](/pertresolve/resolution/__init__.py#L1-L14)

## The Statistical Model: Two Unobservable Quantities

The module fixes a generative model up front. Each perturbation `v` is measured `H` times on disjoint cells, yielding profiles `S[v, h] = mu[v] + e[v, h]` with `E||e||² = eta2`, where `eta2` is the per-profile sampling noise and `mu[v]` the noise-free profile. The quantity that governs discrimination is the mean squared separation over all pairs, `delta2 = mean_{i<j} ||mu[i] − mu[j]||²`. Crucially, the module states explicitly that it estimates both terms *without assuming either is larger* — the estimator must behave correctly precisely in the regime where signal is buried under noise, which is where measurement-limited datasets live.

Sources: [scaling.py](/pertresolve/resolution/scaling.py#L13-L30)

Only two sample quantities are observable, and both are unbiased. The within-perturbation scatter isolates the noise:

- `eta2_hat = mean_v Σ_h ||S[v,h] − S[v]||² / (H − 1)` — the scatter of repeated measurements around their own mean, normalized by the `H − 1` degrees of freedom, is unbiased for `eta2`.
- `pair2_hat = mean_{i<j} ||S[i] − S[j]||²` (with `S[v]` the mean over the `H` measurements) has expectation `delta2 + 2·eta2 / H`: the between-mean distance carries two means' worth of noise, each contributing `eta2 / H`.

Subtracting the contamination yields the unbiased point estimator `delta2_hat = pair2_hat − 2·eta2_hat / H`, and the dimensionless ratio `rho2 = delta2 / (2·eta2)` summarizes signal against noise on a scale where 1 means "separation equals sampling noise."

| Quantity | Role | Estimator | Expectation |
|---|---|---|---|
| `eta2` | per-profile sampling noise | `mean_v Σ_h ‖S[v,h] − S[v]‖² / (H−1)` | unbiased |
| `pair2` | observed mean pairwise separation | `mean_{i<j} ‖S[i] − S[j]‖²` | `delta2 + 2·eta2/H` |
| `delta2` | true mean squared separation | `pair2_hat − 2·eta2_hat/H` | unbiased; **may be negative** |
| `rho2` | dimensionless signal-to-noise | `delta2_hat / (2·eta2)` | NaN when `eta2 = 0` |

Sources: [scaling.py](/pertresolve/resolution/scaling.py#L31-L44)

```mermaid
flowchart TD
    A["pair2_hat<br/>observable: squared distances<br/>between profile means"]
    B["eta2_hat<br/>observable: within-perturbation<br/>scatter / (H−1)"]
    C["delta2_hat = pair2_hat − 2·eta2_hat / H<br/>unbiased for the true separation"]
    D["rho2 = delta2 / (2·eta2)<br/>dimensionless signal-to-noise"]
    A -->|"carries + 2·eta2/H of noise"| C
    B -->|"supplies the subtraction term"| C
    C --> D
    B -.->|"same eta2 in denominator"| D
```

## The Gram-Matrix Pipeline: One Factorization, Every Statistic

The module's computational substrate is a deliberate constraint: *"Everything is computed from the Gram matrix of the pooled profiles, so a bootstrap resample or a permutation is an index operation rather than a recomputation."* The pipeline has exactly three stages. `gram_of` flattens an `(n, H, K)` profile array to `(n·H, K)` rows (indexed `p = v·H + h`) and returns the `(n·H, n·H)` inner-product matrix. `stats_from_gram` then extracts, purely by reshaping and slicing that matrix, the two statistics above: `ssw`, the per-perturbation within-scatter `Σ_h ||S[v,h] − S[v]||²`, and `d2`, the `(n, n)` matrix of squared distances between profile means. `signal_noise` turns those into `eta2`, `pair2`, `delta2`, and `rho2`.

| Function | Input | Output | Key contract |
|---|---|---|---|
| `gram_of` | `(n, H, K)` profiles | `(n·H, n·H)` Gram matrix | index `p = v·H + h` |
| `stats_from_gram` | Gram matrix, `n`, `h` | `ssw (n,)`, `d2 (n, n)` | pure slicing, no arithmetic on profiles |
| `signal_noise` | `ssw`, `d2`, `h`, optional `index` | `eta2, pair2, delta2, rho2` | raises `ValueError` if `h < 2` |
| `bootstrap_delta2` | `ssw`, `d2` (optionally split-stacked), `h` | finite `delta2` resamples | resamples perturbations (and splits) |
| `permutation_null_delta2` | list of Gram matrices, `n`, `h` | one null `delta2` per permutation | permutes Gram rows/columns |
| `nearest_neighbour_rho2` | `(n, h, K)` profiles, `eta2` | per-unit cross-fitted separations | needs `h ≥ 2` for cross-fitting |
| `cross_seed_separations` | per-seed `(n, 2, K)` signals, `eta2` | `(n_seeds, n)` separations | folds must partition the seeds |
| `summarise_separations` | separations, `eta2` | median/geomean, `rho2_nn_*` | geomean NaN if any value ≤ 0 |

The optional `index` argument to `signal_noise` is what makes bootstrap resampling free: passing a resampled perturbation index recomputes both statistics by gather operations on `ssw` and `d2`. One subtlety is guarded in that path — pairs drawn from the *same* resampled perturbation are excluded from the between-perturbation mean, because their distance is zero by construction and keeping them would pull the estimate toward zero for a reason unrelated to the data. The `h < 2` guard is equally deliberate: a single measurement per perturbation leaves noise and signal algebraically unidentifiable, so the function refuses rather than returning a noise-free-looking answer.

Sources: [scaling.py](/pertresolve/resolution/scaling.py#L49-L47), [scaling.py](/pertresolve/resolution/scaling.py#L100-L140)

```mermaid
flowchart TD
    X[("X (n_cells, K) + labels")] --> GP["group_profiles (profiles.py)<br/>4 disjoint groups, one shuffle,<br/>shared control reference"]
    GP --> SIG["signal profiles [:, 2:4]<br/>(n, 2, K) per seed"]
    SIG --> GRAM["gram_of<br/>(2n × 2n) Gram matrix"]
    GRAM --> SFG["stats_from_gram<br/>ssw (n,), d2 (n, n)"]
    SFG --> ACC["accumulate over n_seeds,<br/>divide by n_seeds"]
    ACC --> SN["signal_noise<br/>eta2, pair2, delta2, rho2"]
    SN --> NN["nearest_neighbour_rho2<br/>per-split cross-fitted separations"]
    NN --> SS["summarise_separations<br/>after averaging across splits"]
    SN --> BOOT["bootstrap_delta2<br/>two-level resampling"]
    SN --> PERM["permutation_null_delta2<br/>exchangeability null"]
    SS --> REP["ResolutionReport (report.py)"]
    BOOT --> REP
    PERM --> REP
```

## Design Decision 1 — Never Clip delta2 at Zero

`delta2` is non-negative by definition, but its *unbiased estimator* is not, and when the true signal is at or below the noise a negative estimate is the expected outcome roughly half the time. The module's reasoning is explicit: clipping at zero converts an estimate that straddles zero into an exact zero, *"which reads as certainty about a quantity the data did not resolve, and destroys the axis for precisely the datasets where the question is live."* Nothing clips; the sign is preserved and the uncertainty interval is reported alongside.

The test suite guards this decision by simulating the exact failure mode. On zero-signal synthetic data, the unclipped estimate must be centred on zero; clipping must demonstrably bias the mean upward (beyond 3 standard errors) and collapse more than 40% of values onto exactly zero — the property that *"made the superseded table unusable for the datasets of interest."* The semantics a reader must internalize: a negative `delta2` or `rho2` is not an error or a failure of the measurement, it is evidence that the between-perturbation separation is below what sampling noise alone produces.

> [!TIP]
> A negative `rho2` is information, not corruption. If your downstream code assumes non-negativity, you have re-introduced the upward bias the estimator was designed to eliminate — treat the sign as a signed distance to the noise floor, and propagate intervals instead of point estimates.

Sources: [scaling.py](/pertresolve/resolution/scaling.py#L36-L44), [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L80-L91)

## Design Decision 2 — One Reference for Every Profile

The second invariant is a data-construction constraint that the estimator *cannot* self-correct. Profiles are formed by subtracting a control mean (see [Detection & Identification Windows](9-detection-and-identification-windows) for the grouping machinery). If profiles share one reference, that reference's noise cancels between them; if they use different references, it does not. Estimating `eta2` from profiles with independent references while forming `pair2` from profiles with a shared reference counts the reference noise in one term only — biasing `delta2_hat` *downward* by twice the reference noise, which is *"enough to drive a real signal below zero."* The interface therefore demands profiles that all share one reference, or none at all.

| Convention | Reference noise in `eta2_hat` | Reference noise in `pair2_hat` | Effect on `delta2_hat` |
|---|---|---|---|
| Shared reference (required) | correctly absent | correctly absent | unbiased |
| Independent references | includes reference noise | cancels | biased down by `2·eta2_ref / H` |

This is not a hypothetical defect. The test `test_independent_reference_means_bias_the_signal_downward` builds synthetic data both ways with the reference noise set so the predicted deficit is exactly `2·eta2_ref/H = 1.0`, asserts the shared-reference estimate stays centred on the truth, and asserts the independent-reference deficit lands between 0.8 and 1.2 — with the docstring stating plainly that it *"reproduces the defect that put 13 of 16 real points at exactly zero."* The enforcement lives upstream in `group_profiles`: a single shuffle per perturbation guarantees disjoint groups, and `shared_reference=True` (the default) gives every group in a comparison the same control mean, with the choice recorded on the returned `GroupedProfiles` object.

Sources: [scaling.py](/pertresolve/resolution/scaling.py#L45-L47), [profiles.py](/pertresolve/resolution/profiles.py#L1-L16), [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L93-L110)

## Quantifying Uncertainty: the Two-Level Bootstrap and the Permutation Null

`bootstrap_delta2` resamples perturbations because they are *"the unit of generalisation"*: the question is whether another panel of perturbations from the same assay would give the same answer. But the function's most consequential design choice is its optional second level. When `ssw` and `d2` are supplied as `(n_splits, n)` and `(n_splits, n, n)` stacks, the resample draws splits too, averages the drawn splits, and then resamples perturbations within that average. The rationale: a point estimate averaged over several random splits is less variable than any single split, so *"an interval that ignores which splits were drawn understates the uncertainty, and can exclude zero for a quantity that cannot be negative"* — an internally contradictory result on real data. A test enforces that the two-level interval is strictly wider than the perturbation-only interval and maintains coverage; another verifies 95% percentile intervals contain the true `delta2` at the correct rate on synthetic data with known signal.

Sources: [scaling.py](/pertresolve/resolution/scaling.py#L146-L198), [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L133-L172)

The complementary instrument, `permutation_null_delta2`, answers a different question: what would `delta2_hat` look like if no between-perturbation signal existed? Under the null, every perturbation shares one mean profile, so the `H` measurements of one perturbation are exchangeable with any other's. Re-partitioning the pooled measurements keeps the real noise, dimension, and perturbation count while removing the signal — and because the operation is a permutation of Gram-matrix rows and columns, no profile arithmetic is repeated. When statistics come from multiple independent cell splits, each permutation is applied to all of them and the results averaged, matching exactly how the observed estimate was formed. The calibration test requires the null P-value to be uniform under no signal (mean between 0.35 and 0.65, rejection rate below 0.13) while achieving above 95% rejection power against a real signal.

Sources: [scaling.py](/pertresolve/resolution/scaling.py#L200-L231), [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L112-L131)

## The Nearest-Competitor Extension: Cross-Fitting and Debiasing

The pair-mean statistic has a documented blind spot. `delta2` averages squared separation over *all* pairs, but discrimination is a nearest-neighbour question — only a perturbation's closest competitor can spoil it. The two diverge whenever separations are not concentrated: a configuration collapsed onto a low-dimensional subspace, or one with a few widely separated perturbations and the rest tightly packed, can have a large mean while its nearest neighbours sit in the noise. The module quantifies this with synthetic configurations of known geometry: the mean ranks the attainable discrimination score at Spearman 0.31, the nearest-neighbour quantity at 0.93 — *"so it is the mean that fails to describe discrimination."* A dedicated test constructs two configurations with *identical* mean squared separation (one on a line, one spread over many directions) and requires the nearest-neighbour median to separate them by more than an order of magnitude.

Sources: [scaling.py](/pertresolve/resolution/scaling.py#L236-L246), [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L174-L207)

Measuring that nearest-competitor distance introduces a new bias, which the estimator removes by cross-fitting. Choosing the nearest competitor and evaluating its distance on the same measurement biases the result downward, because *"the chosen pair is the one whose noise happened to be most negative."* `nearest_neighbour_rho2` therefore selects the competitor on measurement `h = 0` and evaluates on measurement `h = 1`, averaging both directions. The debiasing term is `2·eta2` — two *single* measurements, not two means — because each side is one raw profile rather than an average over `H`. The optional `candidate_mask` lets each query be scored against its own fixed-size candidate set while the profiles are formed exactly once, so a candidate-set effect cannot be confounded with a change of profiles or representation.

| Step | Operation | Bias removed |
|---|---|---|
| 1. Select | nearest competitor `j(i)` chosen from `h = 0`'s squared-distance matrix | — (selection happens here) |
| 2. Evaluate | `‖S_j(i) − S_i‖²` measured on `h = 1`, plus the mirrored direction | selection-induced downward bias |
| 3. Debias | subtract `2·eta2` (two single measurements) | upward contamination by sampling noise |
| 4. Average order | per-split separations averaged *first*, summarised after | over-subtraction from averaged profiles |

Sources: [scaling.py](/pertresolve/resolution/scaling.py#L247-L276), [scaling.py](/pertresolve/resolution/scaling.py#L303-L309)

Step 4 in that table is the easiest to get wrong and the one the code comments defend most forcefully. Nearest-competitor separations must be formed *per split* against that split's own noise and then averaged across splits; forming them from averaged profiles over-subtracts, *"because averaged profiles carry a fraction of the noise the debiasing term describes."* The same discipline applies to the above-noise fraction: it thresholds a quantity whose noise shrinks as splits are averaged, so averaging first pushes the count toward the sign of the mean — on data with exactly zero separation the fraction reads 0.52 from single splits but 0.59 once six are averaged, meaning any residual bias ends up determining the answer. The median is exempt (averaging moves it toward the unbiased mean), which is why `summarise_separations` reports median, fraction, and a count of nonpositive separations, while the geometric mean is reported as undefined — NaN — whenever any debiased separation lands at or below zero, rather than floored into a small positive number *"that looks like a measurement."*

> [!TIP]
> When averaging `nearest_neighbour_rho2` over multiple cell splits, stack the `separations` arrays, average them, and call `summarise_separations` once — never average the profiles and call the estimator once. The module even documents the seed-level extension: `cross_seed_separations` fixes each unit's competitor on a disjoint half of the seeds before evaluating, eliminating the seed-to-seed competitor churn that real data exhibits (median spread / median separation of 3.587 on Norman and 4.303 on Adamson, versus 1.094 for a matched Gaussian synthetic).

Sources: [scaling.py](/pertresolve/resolution/scaling.py#L400-L433), [scaling.py](/pertresolve/resolution/scaling.py#L312-L332)

## Consumption: Where These Estimates Enter the Resolution Report

The estimator is not a stand-alone curiosity; it is the noise scale for the whole diagnostic suite. In `resolution_profiles`, each seed cuts **four** disjoint groups per perturbation: groups 0 and 1 become the build/truth pair scored by split-half reproducibility and graded predictors, while groups 2 and 3 form the `(n, 2, K)` signal profiles fed through `gram_of → stats_from_gram`. The per-seed `ssw` and `d2` are accumulated and averaged, and a single `signal_noise` call over the cohort produces the `eta2` that every downstream debiasing uses. Keeping the scoring groups and the signal-estimating groups disjoint is what stops one noise realisation from setting both the measurement statistic and the score it is compared against.

Two integration decisions deserve attention. First, `eta2` is a within-perturbation quantity and is deliberately estimated on the whole scored cohort rather than per candidate set, *"so the noise scale a separation is debiased against does not move when the candidate set does."* Second, `score_profiles` recomputes nearest-competitor separations per split against that split's profiles, averages the separations, and only then summarizes — plus reports the split-to-split 2.5–97.5% spread as the identification margin, with `cross_seed_separations` supplied as an additional two-fold reference when at least four seeds exist. The report surfaces `rho2` alongside `rho2_nn_median` with an honest caveat: `rho2` is reported *"because Methods names it, and known not to govern discrimination on its own"* — the module map states that at a fixed mean separation the attainable score varies widely with configuration geometry, and it is `rho2_nn_median` that matters for model-ranking resolution.

Sources: [report.py](/pertresolve/resolution/report.py#L206-L248), [report.py](/pertresolve/resolution/report.py#L276-L308), [report.py](/pertresolve/resolution/report.py#L188-L204), [report.py](/pertresolve/resolution/report.py#L27-L46), [__init__.py](/pertresolve/resolution/__init__.py#L41-L45)

## Verification Contract: Known-Answer Simulation Tests

Because every claim the estimator makes concerns a quantity that cannot be observed directly, the test file builds data where the answer is fixed by construction and checks recovery. Tolerances are stated in standard errors of the simulation rather than round numbers, so *"a tightening of the estimator does not silently loosen the test,"* and the checks are seeded so failures are reproducible rather than flaky.

| Test | Property protected | Defect it would catch |
|---|---|---|
| `test_delta2_is_unbiased_across_signal_regimes` | centred on truth at `delta_scale ∈ {0, 0.3, 1, 3}` | wrong noise subtraction; fails hardest at zero signal |
| `test_eta2_is_unbiased` | noise mean equals truth at both signal extremes | noise absorbing signal |
| `test_clipping_at_zero_would_bias_upward_and_erase_the_axis` | unclipped centring; clipping biases and collapses | sanitizing negatives into false certainty |
| `test_independent_reference_means_bias_the_signal_downward` | deficit ≈ `2·eta2_ref/H` | mixed reference conventions |
| `test_permutation_null_is_calibrated_and_powered` | uniform null P, >95% power | miscalibrated significance |
| `test_bootstrap_interval_covers_the_truth` | ~95% coverage | miscalibrated intervals |
| `test_two_level_bootstrap_is_wider...` | split-level interval strictly wider | understated uncertainty |
| `test_nearest_neighbour_separates_configurations_the_mean_cannot` | 10× separation of line vs spread geometry | trusting the pair-mean statistic |
| `test_geometric_mean_is_undefined_rather_than_floored` | NaN, median, fraction semantics | floored geomeans that look like measurements |
| `test_single_measurement_is_refused` / `...rejects_a_single_measurement` | `ValueError` on `h = 1` | unidentifiable noise treated as answerable |

Sources: [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L1-L22), [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L54-L110), [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L210-L244)

## Reading Progression

The estimation layer you have just read supplies the noise scale used everywhere else in the diagnostics core. To see how the same disjoint-grouping discipline produces the per-perturbation detection axis, continue to [Detection & Identification Windows](9-detection-and-identification-windows); to see how the `rho2_nn_median` quantity you met here drives ordering-recovery probabilities, continue to [Graded Predictors & Ordering Recovery](12-graded-predictors-and-ordering-recovery). For how the tie-aware discrimination score co-located in this module (which the report averages into its split-half reference) behaves under degenerate predictions, see [Perturbation Discrimination Score](14-perturbation-discrimination-score) and [Saturation, Ties & Interpretation Pitfalls](13-saturation-ties-and-interpretation-pitfalls). The verification philosophy summarized in the table above is part of a broader repository pattern documented in [Tests as Repository Contracts](25-tests-as-repository-contracts).
