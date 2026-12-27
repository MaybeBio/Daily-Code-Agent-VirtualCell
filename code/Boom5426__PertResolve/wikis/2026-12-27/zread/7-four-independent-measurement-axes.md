

This page explains the conceptual core of PertResolve's measurement layer: the four resolution axes that `resolution_report` computes for any perturbation dataset, and the architectural decisions that keep them independent. It sits between the [Architecture Overview](6-architecture-overview) and the six deep-dive pages of the Resolution Diagnostics Core, and it is deliberately a **why-and-what** document — each axis has its own dedicated page for the mathematical and implementation detail.

The framework's premise is that "can this benchmark resolve perturbations?" is not one question but four, and that collapsing them into a single score is what makes benchmark conclusions uninterpretable:

![Figure 1: detection and identification are measurement questions; prediction is a model question](https://github.com/Boom5426/PertResolve/blob/main/assets/fig1_overview.png?raw=true)

## Four Questions, One Measurement Framework

The module docstring of `report.py` declares the contract explicitly: the public report keeps four questions separate — **detection** (each perturbation against the control), **identification** (each perturbation against its closest competitor), **split-half reproducibility** (an empirical reference from disjoint measurements), and **model-ranking resolution** (recovery of a known graded predictor ordering). The docstring then states the three independence claims that the rest of the package is engineered around: detection is *not* a logical precondition for identification, the split-half value is *not* a hard bound, and no single reference value is used to label a dataset as suitable for model ranking (Sources: [report.py](pertresolve/resolution/report.py#L1-L12)).

Each axis answers a different empirical question, with a different comparison, a different estimator, and a different failure mode when misread:

| Axis | Question answered | What is compared | Report field | Misread as |
| :--- | :--- | :--- | :--- | :--- |
| **1 · Detection** | Does the perturbation separate from its reference? | Perturbation cells vs control cells (energy distance) | `detection_fraction` | "The perturbation is identifiable" |
| **2 · Identification** | Does it separate from its nearest competitor? | Cross-fitted nearest-competitor separation vs its 95% split spread | `identification_fraction` | "Models can discriminate here" |
| **3 · Split-half reference** | Would two disjoint measurements of *the same* perturbation be told apart? | Disjoint cell halves via tie-aware PDS | `split_half_reproducibility_reference` | "A hard ceiling on model scores" |
| **4 · Model-ranking resolution** | Could this benchmark have detected a better model? | Known-order graded predictors vs observed ordering | `model_ranking_resolution` | "A model quality score" |

Sources: [report.py](pertresolve/resolution/report.py#L1-L12), [window.py](pertresolve/resolution/window.py#L1-L19), [recovery.py](pertresolve/resolution/recovery.py#L1-L7)

One reconciliation is worth making early: the README presents "five outputs" — detection, identification, split-half reference, **local response geometry**, and model-ranking resolution. The fifth item is not a fifth question but the continuous evidence behind questions 2 and 4: `rho2_nn_median` (median nearest-competitor separation relative to noise) and `eta2` (per-profile sampling noise). The `ResolutionReport` docstring is precise about their status: `rho2` — the mean squared separation over all pairs — is reported only because the Methods name it and is "known not to govern discrimination on its own", while `rho2_nn_median` is "the quantity that is useful for interpreting model-ranking resolution" (Sources: [README.md](README.md#L88-L96), [report.py](pertresolve/resolution/report.py#L37-L61)).

## How One Pipeline Produces All Four Axes

The public entry point `resolution_report(X, labels, control=..., depth=...)` is a thin orchestrator: it delegates to `resolution_profiles` (the expensive cell-cutting step) and then to `score_profiles` (the scoring step). The split is deliberate — separating the two lets a candidate-set sweep vary only the scoring, so the sweep cannot change the profiles, the cells, or the representation by accident, and it does not repeat the expensive step once per candidate set (Sources: [report.py](pertresolve/resolution/report.py#L119-L170)).

The heart of the construction is the **four-group cut**: for every perturbation and every one of `n_seeds` random splits, `group_profiles` cuts the perturbation's cells into four disjoint groups of `depth` cells each. Groups 0 and 1 become the *build* and *truth* profiles (the prediction-side and target-side halves that drive the split-half reference and the graded predictors); groups 2 and 3 become the *signal* profiles that estimate between-perturbation separation. The comment in the code states the invariant plainly: keeping the groups disjoint "is what stops one noise realisation from setting both the measurement statistic and the score it is compared against". A perturbation therefore needs `4 × depth` cells to be included — at the default `depth=50`, that is 200 cells per perturbation (Sources: [report.py](pertresolve/resolution/report.py#L205-L247), [report.py](pertresolve/resolution/report.py#L119-L170), [README.md](README.md#L150-L152)).

```mermaid
flowchart TB
    X["X (cells × K) + labels + control"] --> GP["group_profiles<br/>4 disjoint groups × n_seeds seeds"]
    X --> W["detection_window<br/>energy distance on raw cells"]
    GP --> BT["builds / truths<br/>groups 0 and 1"]
    GP --> SIG["signal profiles<br/>groups 2 and 3"]
    BT --> SH["tie_aware_pds per seed<br/>→ Axis 3: split-half reference"]
    BT --> GR["graded_predictor_scores<br/>→ ordering_recovery<br/>→ Axis 4: model-ranking resolution"]
    SIG --> NN["nearest_neighbour_rho2<br/>cross-fitted, per split, then averaged"]
    NN --> ID["seps vs 95% split spread<br/>→ Axis 2: identification"]
    NN --> GEO["rho2_nn_median and eta2<br/>local response geometry"]
    W --> DET["rankable_fraction<br/>→ Axis 1: detection"]
    SH --> R["ResolutionReport"]
    ID --> R
    DET --> R
    GR --> R
    GEO --> R
```

The cutting itself is where the mistakes live, so `profiles.py` enforces three rules rather than leaving them to the caller: **groups come from one shuffle** (disjointness is a property of the construction, since independent shuffles leave groups overlapping by chance and any overlap between signal-estimating and scored cells inflates the answer); **every profile in one comparison subtracts the same control reference** (mixing conventions biases the signal-minus-noise difference by twice the control noise, enough to drive a real signal below zero); and **perturbations that cannot supply the groups are named, not dropped** — the `excluded` dict records who was left out and why (Sources: [profiles.py](pertresolve/resolution/profiles.py#L1-L26), [profiles.py](pertresolve/resolution/profiles.py#L81-L162)).

## Axis 1 — Detection: Separation from the Control

Detection asks the coarsest question: is a perturbation distinguishable from the control condition at all? The comparison is between the distance between two halves of the same perturbation's cells (`d_self`, the reproducibility floor) and the distance from that perturbation to the control (`d_null`). If the two are comparable, the perturbation's own sampling variation is as large as its effect and nothing can be said about it (Sources: [window.py](pertresolve/resolution/window.py#L1-L19)).

The `WindowResult` carries the full per-perturbation evidence, not just a boolean:

| Quantity | Definition | Role |
| :--- | :--- | :--- |
| `d_self` | Median energy distance between two halves of the same perturbation | The reproducibility floor |
| `d_null` | Median energy distance from the perturbation to the control | The effect's apparent size |
| `ratio` | `d_self / d_null` | Near 1 the window is closed; well below 1 it is open |
| `signal` | `d_null − d_self` | The margin the effect clears its own noise by |
| `width` | 95% spread of `d_self` across splits | The margin a perturbation must clear to be called reproducibly detectable |
| `rankable` | `signal > width` | Detection verdict per perturbation; **not** an identification or model-ranking verdict |

Sources: [window.py](pertresolve/resolution/window.py#L46-L79)

Two properties make this axis robust. First, distances are the **energy distance** — `2·E|A−B| − E|A−A'| − E|B−B'|` — which responds to differences in spread and shape, so a perturbation that changes the variability of a programme without moving its average is not scored as absent. Second, the energy distance is computed **on cells, not on averaged profiles**, so a detection result does not depend on averaging having preserved the difference. The cost is quadratic in sample size, which is why callers subsample to a fixed `depth` — a declared parameter, since a shallower comparison detects less (Sources: [window.py](pertresolve/resolution/window.py#L30-L45), [window.py](pertresolve/resolution/window.py#L92-L156)). The report's `detection_fraction` is simply `window.rankable_fraction`, the share of perturbations whose effect clears their own replicate noise (Sources: [window.py](pertresolve/resolution/window.py#L76-L79), [report.py](pertresolve/resolution/report.py#L250-L330)). The per-perturbation rows are also saved as `resolution_window.csv` by the CLI for cell-level inspection (Sources: [README.md](README.md#L150-L152)).

## Axis 2 — Identification: Separation from the Nearest Competitor

Identification is a **separate empirical axis**, computed from the nearest-competitor separation and its split-to-split spread; the code states it is "not gated on the control comparison". A perturbation is counted as identifiable when its cross-fitted nearest-competitor separation exceeds the 95% spread of that separation across cell splits — the same margin detection is judged on. With fewer than three splits the spread is not estimable, and the report says so with a `NaN` plus a note rather than falling back to a weaker test that would read as the same quantity (Sources: [report.py](pertresolve/resolution/report.py#L289-L303), [report.py](pertresolve/resolution/report.py#L37-L61)).

The choice of *nearest* competitor over a mean separation is an empirical finding, not a stylistic one. `nearest_neighbour_rho2`'s docstring explains that `delta2` averages the squared separation over all pairs, but a discrimination score asks whether a perturbation's own measurement is nearer than *every* competitor — which only its closest competitor can spoil. On synthetic configurations of known geometry, the mean ranks the attainable score at Spearman 0.31 while the nearest-competitor quantity ranks it at 0.93: "it is the mean that fails to describe discrimination" (Sources: [scaling.py](pertresolve/resolution/scaling.py#L234-L283)). The estimator is also **cross-fitted**: the competitor is chosen on one measurement and evaluated on another, removing the downward bias of selecting the pair whose noise happened to be most negative. Per-split separations are averaged across seeds *before* summarising — averaging the profiles first would over-subtract noise, because averaged profiles carry only a fraction of the noise the debiasing term describes (Sources: [scaling.py](pertresolve/resolution/scaling.py#L234-L283), [report.py](pertresolve/resolution/report.py#L250-L330)).

> [!TIP]
> When you restrict the candidate pool, pass the same `candidate_mask` to every scorer. The released code applies one `(n, n)` mask to the split-half reference, the nearest-competitor separation, and the ordering recovery together, "because all three are candidate-set dependent and a matched analysis that masked only one of them would be measuring three different candidate sets at once". The profiles, meanwhile, are formed once — `eta2` is estimated on the whole cohort precisely so the noise scale a separation is debiased against does not move when the candidate set does.

An optional companion estimator, `cross_seed_separations`, fixes each perturbation's competitor from one fold of seeds and evaluates it only on seeds that took no part in choosing it — addressing the churn that occurs when several competitors are near-tied and every seed re-chooses. On the project's own data, `median(spread)/median(separation)` was 3.587 for Norman and 4.303 for Adamson against 1.094 for a Gaussian synthetic matched on `rho2_nn` and pool size, making that churn indistinguishable from genuine measurement instability. It is reported beside the released quantity, never in place of it, and requires at least four seeds (Sources: [scaling.py](pertresolve/resolution/scaling.py#L305-L366), [report.py](pertresolve/resolution/report.py#L119-L170)). The continuous identification evidence (`rho2_nn` per perturbation, fraction above the noise scale of 1) is exposed in the report's `details` so callers can compare the detection and identification vectors without re-running (Sources: [report.py](pertresolve/resolution/report.py#L250-L330)).

## Axis 3 — The Split-Half Reproducibility Reference

The third axis is the framework's interpretive anchor: the tie-aware perturbation discrimination score (`tie_aware_pds`) computed between `builds` and `truths` — profiles built from disjoint cell halves of the same perturbations — and averaged over seeds. It answers: *if the same metric and candidate set are applied to two disjoint measurements of one perturbation, how often does the measurement identify that perturbation?* The `ResolutionReport` docstring fixes its epistemic status: it is "an empirical reference for interpreting model scores, not a hard ceiling or bound" (Sources: [scaling.py](pertresolve/resolution/scaling.py#L435-L483), [report.py](pertresolve/resolution/report.py#L250-L330), [report.py](pertresolve/resolution/report.py#L37-L61)).

> [!TIP]
> `tie_aware_pds` gives ties the mid-rank, so a degenerate prediction scores **0.5 (chance)** rather than winning or losing by an arbitrary sort order — and the score is a rank among the candidate set's size `K`, not among all `n` perturbations, when a mask is supplied. Read 0.5 as "cannot choose", not "chose wrong".

This axis is why the model-ranking construction in Axis 4 is calibrated at all: because the best graded predictor is built from cells disjoint from those it is scored against, its score is "interpreted relative to an empirical split-half reproducibility reference rather than a perfect-score assumption" — a predictor built from the cells it is scored against would score 1.0 by matching its own noise and would say nothing (Sources: [recovery.py](pertresolve/resolution/recovery.py#L29-L33)). The noise scale beneath both axes comes from the unbiased estimator in `scaling.py`: `eta2_hat` (within-perturbation scatter), `pair2_hat` (between-perturbation distances), and `delta2_hat = pair2_hat − 2·eta2_hat/H`. That estimator can legitimately go negative — clipping at zero would convert an estimate that straddles zero into false certainty and "destroys the axis for precisely the datasets where the question is live" — and it requires every compared profile to share one control reference (Sources: [scaling.py](pertresolve/resolution/scaling.py#L9-L30), [scaling.py](pertresolve/resolution/scaling.py#L34-L48)).

## Axis 4 — Model-Ranking Resolution

The fourth axis establishes, without running any real model, whether the benchmark could have detected a better one. `graded_predictor_scores` builds a family of predictors whose relative quality is fixed by construction: each interpolates between a deliberately wrong answer and the perturbation's own measured effect, with mixing weights `DEFAULT_WEIGHTS = (0.0, 0.5, 0.7, 0.85, 0.925, 0.96, 1.0)` spaced so gaps narrow toward the top, where telling predictors apart is hardest. Quality rises monotonically with the weight, so any departure from that order in the observed scores is the benchmark failing, not the predictors (Sources: [recovery.py](pertresolve/resolution/recovery.py#L1-L11), [recovery.py](pertresolve/resolution/recovery.py#L52-L58)).

The design detail that makes the family work is *what the wrong answer is*. The earlier panel-mean interpolation fails silently: where the panel mean is near zero it is almost collinear with the build profile for every positive weight, and a cosine score cannot see a change of scale — on a resolvable benchmark, seven weights returned 0.500 followed by six values of 1.000. The default instead interpolates toward **another perturbation's profile under a fixed derangement** (`np.roll`), so the wrong answer is wrong in *direction*, carries the same magnitude and covariance as the right one, and leaves the weight as the only thing that changes (Sources: [recovery.py](pertresolve/resolution/recovery.py#L13-L27)).

`ordering_recovery` then bootstraps over perturbations — the unit of generalisation, since another run of the same benchmark would draw a different panel — and reports three quantities: `p_correct_order` (probability every adjacent pair is ordered right), `p_correct_winner` (probability the best predictor scores highest), and `smallest_resolved_gap` (the smallest adjacent quality gap ordered correctly with probability above 0.9, in Δα mixing-weight units). Ties are read off the observed means rather than the bootstrap, because a pair that scores identically on the data scores identically in every resample — the bootstrap cannot distinguish "always ordered wrong" from "never ordered at all" (Sources: [recovery.py](pertresolve/resolution/recovery.py#L200-L260)).

One calibration result should reframe your expectations: **ordering recovery is not monotone in benchmark quality, and that is not a defect.** At the floor no predictor is distinguishable; at high resolution the best two are both near the split-half reference and again indistinguishable. Measured on dialled configurations, recovery peaks around a reference level of 0.705 and declines after — so nothing here should be inverted into a design target without checking which side of that peak the data sit on (Sources: [recovery.py](pertresolve/resolution/recovery.py#L35-L40)). Saturation and tie states are surfaced explicitly (`saturated`, `tied_adjacent_pairs`) because a cosine score is blind to scale and exact ties make strict-`>` comparisons read as systematic failure when the benchmark is in fact unable to choose at all (Sources: [recovery.py](pertresolve/resolution/recovery.py#L60-L101), [recovery.py](pertresolve/resolution/recovery.py#L103-L119)).

## What Keeps the Axes Independent

The independence of the four axes is not a documentation claim; it is enforced by mechanical separations in the code, each traceable to a specific confound it prevents:

| Guarantee | Mechanism | Confound prevented |
| :--- | :--- | :--- |
| No shared noise realisation | Build/truth groups (0, 1) are disjoint from signal groups (2, 3), cut from one shuffle | The same cells setting both a statistic and the score it is compared against |
| Detection independent of candidate set | `detection_window` runs against the control alone and is computed once on the full cohort | A candidate-set effect leaking into the detection fraction |
| One noise scale everywhere | `eta2` estimated on the whole cohort in `resolution_profiles`, reused by all scorers | The debiasing reference moving when the candidate pool changes |
| Matched candidate sets | A single `candidate_mask` governs split-half, nearest-competitor, and ordering recovery | Three axes silently measuring three different pools |
| Reference convention fixed | All profiles in one comparison subtract the same control mean | Signal biased below zero by reference-noise mismatch |
| Non-gating reportage | Unavailable axes become `NaN` plus a `note`, never a weaker proxy | A fallback reading as the same quantity |

Sources: [report.py](pertresolve/resolution/report.py#L205-L247), [report.py](pertresolve/resolution/report.py#L250-L330), [profiles.py](pertresolve/resolution/profiles.py#L1-L26), [scaling.py](pertresolve/resolution/scaling.py#L34-L48)

```mermaid
graph LR
    A["Axis 1<br/>Detection<br/>perturbation vs control"] -.->|"does NOT imply"| B["Axis 2<br/>Identification<br/>perturbation vs nearest competitor"]
    C["Axis 3<br/>Split-half reference<br/>half vs half, same perturbation"] -->|"noise scale eta2 debiases separations"| B
    C -->|"reference for interpreting the best predictor"| D["Axis 4<br/>Model-ranking resolution<br/>known-order predictors vs benchmark"]
    B -->|"rho2_nn_median is the continuous evidence"| D
```

The package `__init__` summarises the module boundaries in the same terms — `profiles` cuts the cells, `window` handles detection, `scaling` handles noise/signal and their ratio, `recovery` handles predictor ordering, and `report` assembles the independent axes — and adds the one calibration finding every reader should carry: at a fixed mean separation the attainable score varies widely with configuration geometry, so `rho2_nn_median` rather than `rho2` is what bears on model-ranking resolution (Sources: [\_\_init\_\_.py](pertresolve/resolution/__init__.py#L1-L33)).

## Reading a ResolutionReport

`report.summary()` renders the four axes in fixed order, with notes appended for anything non-estimable. The following is the output format with illustrative values (not biological results):

```text
resolution report
  98 perturbations at 50 cells per group, 3 excluded
  detection        72.4% of perturbations clear their split-half noise
  identification   61.2% are separable from their closest competitor
  split-half ref   0.705 empirical reproducibility reference
  rho2         +0.0142 over pairs, +0.2831 nearest competitor
  model-ranking resolution  orders predictors differing by 0.150 in quality
                            (P(full order) = 0.94, P(best chosen) = 0.99)
```

Sources: [report.py](pertresolve/resolution/report.py#L77-L98)

The dataclass keeps structured access aligned with the same four questions, and `to_dict()` adds scalar conveniences that are explicitly labelled "model-ranking quantities, not a combined verdict":

| Field | Meaning |
| :--- | :--- |
| `detection_fraction` | Share of perturbations whose effect clears their split-half noise |
| `identification_fraction` | Share whose nearest-competitor separation exceeds its own 95% split spread; `NaN` below three splits |
| `split_half_reproducibility_reference` | Discrimination between disjoint measurements of the same perturbation — a reference, not a bound |
| `rho2` / `rho2_nn_median` / `eta2` | Mean pair separation, median nearest-competitor separation (both relative to noise), and per-profile sampling noise |
| `window` / `model_ranking_resolution` | Full per-perturbation detection result and graded-predictor result, when computed |
| `excluded` / `notes` / `details` | Named exclusions with reasons, non-gating notes, and raw per-perturbation vectors |

Sources: [report.py](pertresolve/resolution/report.py#L37-L61), [report.py](pertresolve/resolution/report.py#L99-L121)

For sweeps, construct `resolution_profiles` once and call `score_profiles` once per candidate set — this is the supported path for varying the scored pool without varying the cells, the representation, or the noise scale (Sources: [report.py](pertresolve/resolution/report.py#L119-L170), [report.py](pertresolve/resolution/report.py#L156-L247)).

## Interpretation Boundaries at a Glance

Before moving to the axis-specific pages, hold onto the three caveats the codebase repeats most insistently. Detection and identification answer different comparisons and are not sequential pass/fail gates; the split-half reference is a within-experiment empirical estimate of cell-sampling reproducibility at a given depth, not a mathematical upper bound; and no single reference value labels a dataset as suitable for model ranking (Sources: [report.py](pertresolve/resolution/report.py#L1-L12), [README.md](README.md#L199-L216)). Each sub-page of the Resolution Diagnostics Core expands one boundary condition: [Saturation, Ties & Interpretation Pitfalls](13-saturation-ties-and-interpretation-pitfalls) covers the cases where scores read as failure when the benchmark is merely unable to choose, and [Unbiased Signal & Noise Estimation](11-unbiased-signal-and-noise-estimation) covers the estimator properties (negativity, shared references, Gram-matrix bootstrapping) assumed throughout this page.

## Where to Go Next

The natural progression from here is axis-first, in the order the report prints them: [Detection & Identification Windows](9-detection-and-identification-windows) and [Energy Distance Between Cell Sets](10-energy-distance-between-cell-sets) for Axes 1–2, [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference) for Axis 3, and [Graded Predictors & Ordering Recovery](12-graded-predictors-and-ordering-recovery) for Axis 4. To see the same quantities consumed downstream — PDS as a model-facing discrimination score built on the same candidate-set discipline — continue to [Perturbation Discrimination Score](14-perturbation-discrimination-score), or return to [Architecture Overview](6-architecture-overview) for how the resolution layer connects to the evaluation and benchmark layers.