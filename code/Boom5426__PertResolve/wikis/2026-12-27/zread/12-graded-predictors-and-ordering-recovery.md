

The fourth axis of PertResolve's resolution diagnostics answers a question no model run can answer: **could this benchmark have told a better predictor from a worse one?** The `resolution/recovery.py` module builds a family of synthetic predictors whose true quality order is fixed by construction, scores them through the benchmark, and measures how reliably the observed scores reproduce the order that was built in. This page explains the construction, the scoring path, the bootstrap statistics, and the interpretation guards that keep the resulting numbers honest.
Sources: [recovery.py](pertresolve/resolution/recovery.py#L1-L11), [report.py](pertresolve/resolution/report.py#L3-L12), [\_\_init\_\_.py](pertresolve/resolution/__init__.py#L3-L7)

## What Ordering Recovery Measures

The premise is a property of the *measurement*, not of any model: a model score is only interpretable if the benchmark could have detected a better model. That property can be established without running a single model — build predictors whose relative quality is fixed by construction, score them through the benchmark, and ask how often the observed scores reproduce the order that was built in. Any departure from that order is the benchmark failing, not the predictors. Within the report's four independent axes, this is the `model-ranking resolution` axis, alongside [Detection & Identification Windows](9-detection-and-identification-windows) and the [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference).
Sources: [recovery.py](pertresolve/resolution/recovery.py#L1-L11), [report.py](pertresolve/resolution/report.py#L3-L12), [\_\_init\_\_.py](pertresolve/resolution/__init__.py#L22-L24)

The data flow through three stages — profile construction, family scoring, and bootstrap inference — with a strict disjointness invariant at the first stage:

```mermaid
flowchart LR
    subgraph GROUPS["group_profiles: 4 disjoint cell groups per perturbation"]
        direction LR
        G0["builds<br/>profiles[:, 0]"]
        G1["truths<br/>profiles[:, 1]"]
        G2["signals<br/>profiles[:, 2:4]"]
    end
    G0 -- "wrong-answer source + mixing base" --> GPS["graded_predictor_scores<br/>toward='shuffled' (np.roll)<br/>or 'panel_mean'"]
    G1 -- "disjoint scoring target" --> GPS
    GPS -- "(len(weights), n)<br/>tie-aware cosine PDS" --> OR["ordering_recovery<br/>bootstrap over perturbations<br/>n_boot=1000, confidence=0.9"]
    OR --> RR["RecoveryResult<br/>p_correct_order · p_correct_winner<br/>smallest_resolved_gap<br/>saturated · tied_adjacent_pairs"]
    RR -- "seed-averaged scores" --> REPORT["ResolutionReport<br/>model_ranking_resolution"]
```

Sources: [report.py](pertresolve/resolution/report.py#L213-L216), [report.py](pertresolve/resolution/report.py#L224-L228), [recovery.py](pertresolve/resolution/recovery.py#L127-L175), [recovery.py](pertresolve/resolution/recovery.py#L204-L259)

## The Graded-Predictor Family

Each predictor in the family is a convex mix between a **wrong answer** and the perturbation's **own measured profile from the build cells**:

$$\text{pred}_w = (1 - w) \cdot \text{wrong} + w \cdot \text{build}$$

Quality rises monotonically with the mixing weight `w` by construction, so the true ranking is known without any ground-truth model. The default ladder is `DEFAULT_WEIGHTS = (0.0, 0.5, 0.7, 0.85, 0.925, 0.96, 1.0)`, spaced so the gaps narrow toward the top — exactly where telling predictors apart is hardest.
Sources: [recovery.py](pertresolve/resolution/recovery.py#L9-L11), [recovery.py](pertresolve/resolution/recovery.py#L59-L61)

| Weight | Adjacent gap | What the predictor is |
|---|---|---|
| 0.0 | — | Pure wrong answer (deranged neighbour, by default) |
| 0.5 | 0.5 | Half wrong, half perturbation-specific |
| 0.7 | 0.2 | Increasingly aligned with the build profile |
| 0.85 | 0.15 | |
| 0.925 | 0.075 | |
| 0.96 | 0.035 | Fine gap near the ceiling |
| 1.0 | 0.04 | The build profile itself |

Sources: [recovery.py](pertresolve/resolution/recovery.py#L59-L61)

The `build` and `truth` profiles come from **disjoint cells** — `resolution_profiles` cuts four groups per perturbation, and only `profiles[:, 0]` (build) and `profiles[:, 1]` (truth) feed the recovery stage. This disjointness is what makes the best predictor's score interpretable relative to an *empirical* split-half reproducibility reference rather than a perfect-score assumption: a predictor built from the cells it is scored against would score 1.0 by matching its own noise and would say nothing. The docstring is explicit that this controlled family is a diagnostic construction, not the paper's six-head by three-feature-space model grid.
Sources: [recovery.py](pertresolve/resolution/recovery.py#L29-L33), [report.py](pertresolve/resolution/report.py#L213-L216), [report.py](pertresolve/resolution/report.py#L224-L234)

## Choosing the Wrong Answer: Direction, Not Scale

**What the wrong answer is matters, and the obvious choice does not work.** The earlier analysis in this repository interpolated toward the panel mean: `(1 - w) * panel_mean + w * build`. Where the panel mean is near zero this is almost collinear with `build` for every positive weight, and the discrimination score is a cosine, which cannot see a change of scale. Measured on a resolvable benchmark, the seven weights returned **0.500 followed by six values of 1.000** — the gradient only appears when the panel mean is large relative to the perturbation-specific part, which is a property of the dataset, so the construction silently measured different things on different data.
Sources: [recovery.py](pertresolve/resolution/recovery.py#L13-L21)

The default instead interpolates toward **another perturbation's profile under a fixed derangement**: `np.roll(build, 1, axis=0)`. A cyclic shift is a derangement for any `n >= 2` — no perturbation is handed its own profile as the wrong answer — and it needs no random state. The wrong answer is then wrong in *direction* rather than in scale, which is what the cosine score responds to, and it carries the same magnitude and covariance as the right one, so the weight is the only thing that changes. `toward="panel_mean"` remains available to reproduce the earlier construction for comparison.
Sources: [recovery.py](pertresolve/resolution/recovery.py#L23-L27), [recovery.py](pertresolve/resolution/recovery.py#L162-L169)

| Property | `toward="shuffled"` (default) | `toward="panel_mean"` |
|---|---|---|
| Wrong answer | Another perturbation's profile (cyclic shift) | Panel mean, broadcast |
| Error mode | Wrong in direction | Wrong in scale only |
| Cosine visibility | Distinguishes all weights | Blind when panel mean ≈ 0 |
| Observed failure | Resolves finer gaps | Flatlines at 0.500, then 1.000 ×6 |
| Magnitude/covariance | Matches the right answer | Depends on dataset geometry |
| Random state | None (deterministic derangement) | None |

Sources: [recovery.py](pertresolve/resolution/recovery.py#L13-L27), [recovery.py](pertresolve/resolution/recovery.py#L162-L169), [tests/test_resolution_report.py](tests/test_resolution_report.py#L155-L187)

A regression test guards this choice directly: `test_interpolating_toward_a_wrong_direction_resolves_finer_gaps_than_toward_the_mean` asserts the panel-mean scores flatline above weight 0 (`|Δ| < 0.01` for every adjacent pair above zero), that the shuffled construction still climbs after weight 0.5, and that `smallest_resolved_gap` is strictly smaller for the shuffled construction. An unrecognised `toward` value raises `ValueError` — silently picking a construction would change what the number means.
Sources: [tests/test_resolution_report.py](tests/test_resolution_report.py#L155-L187), [tests/test_resolution_report.py](tests/test_resolution_report.py#L190-L198)

> [!TIP]
> The discrimination score is a cosine and therefore **scale-blind**: weight gaps in the ladder are not quality gaps in score space. Any statement of the form "the benchmark resolves a quality gap of X" must quote the realized score gap the weight difference actually buys.

## Scoring the Family: Tie-Aware Cosine PDS per Perturbation

`graded_predictor_scores(build, truth, weights, *, toward="shuffled", candidate_mask=None)` validates its inputs (matching shapes, at least two perturbations, a recognised interpolation target) and returns a `(len(weights), n)` matrix of per-perturbation scores. The per-perturbation arithmetic in `_per_perturbation_pds` normalizes both matrices, forms `1.0 - P_n @ T_n.T`, and converts each row's distances into a **tie-aware rank statistic**: `1.0 - (less + (eq - 1) / 2.0) / denominator`, where ties contribute half a rank. This is the same tie-aware family as `tie_aware_pds` in `scaling.py`, but kept per perturbation rather than averaged — the averaging happens only at the bootstrap stage.
Sources: [recovery.py](pertresolve/resolution/recovery.py#L127-L175), [recovery.py](pertresolve/resolution/recovery.py#L178-L201)

The optional `candidate_mask` — an `(n, n)` boolean where row `i` names the truths that prediction `i` is ranked against — matters here for a structural reason: the ordering-recovery probability is a **rank statistic** and is therefore candidate-set dependent, in exactly the same way the split-half reference is. A matched candidate analysis has to pass the same mask here; `None` ranks against every truth, which is the released behaviour. In `score_profiles`, the same mask governs the split-half reference, the nearest-competitor separation and the ordering recovery, because masking only one of them would be measuring three different candidate sets at once.
Sources: [recovery.py](pertresolve/resolution/recovery.py#L141-L145), [report.py](pertresolve/resolution/report.py#L261-L267)

## Bootstrap Ordering Statistics

`ordering_recovery(per_predictor, weights, *, n_boot=1000, seed=0, confidence=0.9)` bootstrap-resamples **perturbations** — they are what another run of the same benchmark would draw differently, so the question is whether this benchmark, on another panel from the same assay, would still order the predictors correctly. Each resample recomputes per-predictor means and counts (a) adjacent pairs ordered right, (b) resamples where all adjacent pairs are right, and (c) resamples where the best predictor scores highest.
Sources: [recovery.py](pertresolve/resolution/recovery.py#L207-L237)

Three quantities summarize the run:

- **`p_correct_order`** — bootstrap probability that every adjacent pair is ordered right (full-order recovery).
- **`p_correct_winner`** — bootstrap probability that the last predictor (weight 1.0) scores highest.
- **`smallest_resolved_gap`** — the smallest adjacent quality gap ordered correctly with probability above `confidence` (0.9), or NaN if none is. It is a Δ*alpha*-like construction gap in the units of the supplied synthetic weights — **not** an observed ΔPDS between paper models.
Sources: [recovery.py](pertresolve/resolution/recovery.py#L69-L76), [recovery.py](pertresolve/resolution/recovery.py#L239-L252)

> [!TIP]
> "The best predictor wins" is the wrong invariant to demand. The top weights are deliberately close together, so once several reach the score ceiling the argmax is a coin flip among near-ties — low `p_correct_winner` can reflect the family design, not benchmark failure. What a working benchmark must do is **resolve some gap**: the contract test asserts `smallest_resolved_gap` is finite and ≤ 0.5 on a resolvable synthetic benchmark.

Sources: [tests/test_resolution_report.py](tests/test_resolution_report.py#L234-L259)

## Interpreting RecoveryResult: Ties, Saturation, and describe()

| Field | Meaning |
|---|---|
| `weights` | Mixing weights used, in increasing true quality |
| `mean_score` | Benchmark score of each predictor, averaged over perturbations |
| `p_correct_order` | Bootstrap P(every adjacent pair ordered right) |
| `p_correct_winner` | Bootstrap P(best predictor scores highest) |
| `smallest_resolved_gap` | Smallest adjacent gap ordered right with P > 0.9; NaN if none |
| `saturated` | Whole score range collapsed within `SATURATION_TOL` (1e-3) |
| `tied_adjacent_pairs` | Indices `k` where predictors `k`, `k+1` tie within `SATURATION_TOL` |
| `n_perturbations`, `n_boot` | Sample sizes behind the probabilities |

Sources: [recovery.py](pertresolve/resolution/recovery.py#L54-L61), [recovery.py](pertresolve/resolution/recovery.py#L65-L103)

Two distinct tie states need separating. `saturated` fires only when the **whole** range collapses — the common failure of the panel-mean construction, where every weight scores alike because the mixed prediction stays collinear with the unmixed one. The subtler case is `tied_adjacent_pairs`: at high resolution only the *top* predictors collapse together while the wrong answer at weight 0 still scores far below, so the full range is wide and `saturated` stays False — yet `p_correct_order` and `p_correct_winner` are exactly 0.00, because the comparison is a strict `>` over exact ties, which reads as the benchmark systematically choosing wrong when it is in fact unable to choose at all. Ties are read off the observed means rather than the bootstrap, since a pair that scores identically on the data scores identically in every resample — the bootstrap cannot distinguish "always ordered wrong" from "never ordered at all".
Sources: [recovery.py](pertresolve/resolution/recovery.py#L77-L90), [recovery.py](pertresolve/resolution/recovery.py#L242-L246)

`describe()` exists so a bare 0.00 is never reported as a naked number: it leads with the tie note before the probabilities ("a reader who sees 0.00 first has already misread it"), and returns an explicit "ordering is not assessable" line when `saturated` fires. The contract test `test_a_zero_ordering_probability_is_always_explained` asserts that whenever `p_correct_order == 0.0`, the description contains one of the three explanations, and `test_exact_ties_are_reported_as_ties_and_not_as_failure` verifies a top-collapsed ladder yields `tied_adjacent_pairs == (3, 4, 5)` with `saturated` False while a genuinely separated set yields no ties. Both tie states and their downstream misreadings are treated at length in [Saturation, Ties & Interpretation Pitfalls](13-saturation-ties-and-interpretation-pitfalls).
Sources: [recovery.py](pertresolve/resolution/recovery.py#L105-L124), [tests/test_resolution_report.py](tests/test_resolution_report.py#L138-L152), [tests/test_resolution_report.py](tests/test_resolution_report.py#L262-L282)

| Observation | Likely cause | Correct reading |
|---|---|---|
| `saturated == True`, all scores equal | Scale-collinearity (e.g. panel-mean construction, separated perturbations) | Ordering not assessable — not a benchmark failure |
| `p_correct_order == 0.0`, `tied_adjacent_pairs` non-empty | Top predictors tie; wrong answer still scores low | Limited by the tie; not systematic inversion |
| `p_correct_order == 0.0`, no ties | Benchmark genuinely cannot order | Real negative result |
| `smallest_resolved_gap` finite | Benchmark orders at least one adjacent pair | The working case; quote the gap in weight units |

Sources: [recovery.py](pertresolve/resolution/recovery.py#L105-L124), [tests/test_resolution_report.py](tests/test_resolution_report.py#L138-L152)

## The Resolution Curve Is Non-Monotone

Ordering recovery is **not monotone in benchmark quality, and that is not a defect**. At the floor no predictor is distinguishable from another. At high resolution the best two are both near the split-half reference and are again indistinguishable, so recovery falls. Measured on dialled configurations it peaks around a reference level of **0.705** and declines after — nothing here should be inverted into a design target without checking which side of that peak the data sit on.
Sources: [recovery.py](pertresolve/resolution/recovery.py#L35-L40)

This is why the report deliberately exposes `rho2_nn_median` (nearest-competitor separation) rather than the mean pairwise `rho2` as the quantity useful for interpreting model-ranking resolution: at a fixed mean separation the attainable score varies widely with the geometry of the configuration.
Sources: [\_\_init\_\_.py](pertresolve/resolution/__init__.py#L26-L31)

## Integration: Report, CLI, and the Paper's Calibration Arm

`ResolutionReport` holds the recovery result as the optional `model_ranking_resolution` field. `score_profiles` computes per-seed graded-predictor scores over the disjoint `(builds, truths)` pairs, averages them across seeds, and passes the seed-averaged matrix to `ordering_recovery` with the report's `n_boot` and seed. `summary()` appends the one-line `describe()` output; `to_dict()` serializes `p_correct_order`, `p_correct_winner`, `smallest_resolved_gap`, `graded_predictors_saturated` and `tied_adjacent_pairs` — including top-level scalar conveniences that are explicitly labelled model-ranking quantities, *not* a combined verdict. The CLI exposes this as `--n-boot` (default 1000, "bootstrap resamples for the recovery probabilities").
Sources: [report.py](pertresolve/resolution/report.py#L276-L279), [report.py](pertresolve/resolution/report.py#L332), [report.py](pertresolve/resolution/report.py#L104-L118), [cli.py](pertresolve/resolution/cli.py#L69-L71)

```mermaid
classDiagram
    class RecoveryResult {
        +tuple~float~ weights
        +ndarray mean_score
        +float p_correct_order
        +float p_correct_winner
        +float smallest_resolved_gap
        +bool saturated
        +tuple~int~ tied_adjacent_pairs
        +describe() str
    }
    class ResolutionReport {
        +RecoveryResult model_ranking_resolution
        +summary() str
        +to_dict() dict
    }
    class graded_predictor_scores {
        <<function>>
        +toward : str
        +candidate_mask
    }
    class ordering_recovery {
        <<function>>
        +n_boot : int
        +confidence : float
    }
    class score_profiles {
        <<function>>
        +candidate_mask : matched
    }
    score_profiles ..> graded_predictor_scores : per seed
    score_profiles ..> ordering_recovery : seed-averaged scores
    ordering_recovery ..> RecoveryResult : returns
    ResolutionReport o-- RecoveryResult
```

Sources: [report.py](pertresolve/resolution/report.py#L276-L279), [report.py](pertresolve/resolution/report.py#L332), [report.py](pertresolve/resolution/report.py#L343-L353)

The paper's calibration arm (`scripts/analysis/controlled_predictors.py`, labelled "1C: KEYSTONE") applies the same construction to allele-specific prediction: synthetic predictors indexed by `alpha ∈ [0, 1]` with `pred(v, alpha) = (1-alpha) * gene_mean_build + alpha * build_delta[v]`, where `build_delta` comes from a BUILD subsample and the evaluation truth from an independent **disjoint** subsample. It bootstraps the held-out variant set and reports `P_correct_order = P(no inversions)`, `P_winner = P(argmax == alpha=1)` and `mean_tau` (mean Kendall tau), against the empirical split-half reference — with `PDS(alpha=1)` explicitly documented as the alpha-family's within-depth reference, not a universal bound.
Sources: [controlled_predictors.py](scripts/analysis/controlled_predictors.py#L4-L22)

A companion audit (`alpha_ladder_audit.py`) checks two things that can go wrong with a family whose quality is fixed by construction. **Saturation**: a tied ladder is indistinguishable from a wrongly ordered one in `P_correct_order` when inversions count `>=`, so a recovery probability of 0 would mean "tied", not "inverted" — the audit copies `SATURATION_TOL` straight from `recovery.py` so the audit and the packaged guard agree on what "the same score" means. **Gap mislabelling**: `gap_resolution` in the committed JSONs is keyed on the *weight* difference, not on the realized PDS gap it buys — a weight gap of 0.035 buys a PDS gap of about 0.002 in Replogle — so any resolution claim has to quote the realized gap.
Sources: [alpha_ladder_audit.py](scripts/analysis/alpha_ladder_audit.py#L8-L20), [alpha_ladder_audit.py](scripts/analysis/alpha_ladder_audit.py#L37-L41)

## Where to Go Next

Recovery sits at the end of the diagnostics pipeline, consuming the disjoint profiles built by the earlier axes. For the noise scale that the disjoint-cell design protects against, read [Unbiased Signal & Noise Estimation](11-unbiased-signal-and-noise-estimation); for the tie states and score-ceiling behaviour in full depth, continue to [Saturation, Ties & Interpretation Pitfalls](13-saturation-ties-and-interpretation-pitfalls). The cosine rank statistic scored here per perturbation is the same discrimination quantity used for real models in [Perturbation Discrimination Score](14-perturbation-discrimination-score), and the disjoint build/truth profiles are the same split-half construction documented in [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference).
