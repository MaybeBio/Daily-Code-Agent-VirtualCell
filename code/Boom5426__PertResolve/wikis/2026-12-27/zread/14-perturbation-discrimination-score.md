

Perturbation Discrimination Score (PDS) is the allele-identification metric of the PertResolve-Eval battery. Where direction metrics ask *did the prediction move genes the way the real perturbation did*, PDS asks a strictly harder question: given only the prediction, can the evaluator recover which variant produced it from a pool of measured candidates? This page documents the packaged scorer (`pds_score`), its tie-aware ranking arithmetic, its guarded degenerate inputs, the scale invariants that make scores comparable across genes, and the integration surface that tests and paper scripts pin down.

Sources: [pds.py](pertresolve/evaluation/pds.py#L1-L8), [README.md](README.md#L200-L216)

## What PDS Measures

PDS scores one held-out variant per query. The model supplies a predicted shift vector `pred_delta` for the target variant; the evaluator supplies `all_real_deltas`, the measured responses of every candidate variant of the same gene. The scorer computes the distance from the prediction to each measured candidate, sorts the candidates, locates the target, and converts its rank into a score: **PDS = 1.0 means the target is nearest (rank 1 of n), PDS = 0.5 is chance**, and PDS approaches 0.0 as the target falls to the bottom of the ranking. The module docstring fixes this contract in three lines, and the same contract governs all three supported distances (cosine, L1, L2).

Sources: [pds.py](pertresolve/evaluation/pds.py#L1-L8), [pds.py](pertresolve/evaluation/pds.py#L79-L99)

The question PDS answers is **allele specificity**, and the repository states this division of labor explicitly: *"PDS tests allele specificity; Pearson-δ tests response direction."* A predictor can reproduce the transcriptional programme a gene shares across all its variants and still fail PDS, because that shared component is nearly equidistant from every candidate in the pool. This is why PDS and direction metrics are returned as separate keys (`PDS_cos` alongside `pearson_delta`) rather than merged into a single number.

Sources: [README.md](README.md#L200-L216), [metrics.py](pertresolve/metrics.py#L47-L51)

```mermaid
flowchart LR
    M["Predictor"] -->|"pred_delta (n_genes)"| PDS["pds_score"]
    subgraph Pool["Same-gene candidate pool, n variants"]
        T["target variant — held out"]
        C["competitors 1 .. n-1"]
    end
    Pool -->|"measured deltas"| PDS
    PDS --> R["target's tie-aware mid-rank"]
    R --> S["PDS = 1 - rank / (n - 1)<br/>1.0 best · 0.5 chance · 0.0 worst"]
```

## The Scoring Pipeline

`pds_score` is a deliberately small function whose behavior is fully determined by five sequential steps. First, it rejects non-finite predictions with a `ValueError` that reports how many of the `n_genes` entries are unusable. Second, it short-circuits to chance (0.5) when the prediction vector has effectively zero norm, because a zero prediction carries no direction information and ranking it would be arbitrary. Third, it computes the chosen distance from the prediction to every candidate's measured delta. Fourth, it sorts candidates by distance ascending and finds the target's index. Fifth, it applies the tie-aware normalization.

Sources: [pds.py](pertresolve/evaluation/pds.py#L114-L130), [pds.py](pertresolve/evaluation/pds.py#L141-L142)

The final normalization is the load-bearing arithmetic. All candidates whose distance lies within `1e-12` of the target's distance form a tied block, and the target receives the **average rank of that block** rather than its dictionary-order position. The score is then `1.0 - avg_rank / (n - 1)`; when the pool has at most one candidate, the function returns 0.5 instead of dividing by zero. Mid-rank averaging is what makes ties order-independent: a fully tied pool yields `(n-1)/2` as the average index, hence exactly 0.5.

Sources: [pds.py](pertresolve/evaluation/pds.py#L132-L139), [pds.py](pertresolve/evaluation/pds.py#L141-L142)

```mermaid
flowchart TD
    A["pred_delta"] --> B{"all values finite?"}
    B -->|"no"| X["raise ValueError<br/>report, do not score"]
    B -->|"yes"| C{"norm < 1e-12?"}
    C -->|"yes"| Z["return 0.5 — chance"]
    C -->|"no"| D["distance to each candidate<br/>cos | L1 | L2"]
    D --> E["sort ascending"]
    E --> F["find target index"]
    F --> G["average ranks of entries<br/>within 1e-12 of target distance"]
    G --> H{"n > 1?"}
    H -->|"yes"| I["return 1 - avg_rank / (n - 1)"]
    H -->|"no"| J["return 0.5"]
```

## Distance Functions

Three distance functions are registered in a single dispatch table, selected by the `distance` string parameter (`"cos"`, `"L1"`, `"L2"`). They answer different geometric questions about the same ranking problem, and `evaluate_variant` computes all three so callers can see whether a conclusion depends on the choice of geometry.

| Key | Function | Formula | Zero-norm handling | Geometry question |
| :--- | :--- | :--- | :--- | :--- |
| `"cos"` | `_cosine_dist` | `1 - (a·b)/(‖a‖·‖b‖)` | either vector ≈ 0 → returns `1.0` (maximum distance) | direction/shape only, magnitude-blind |
| `"L1"` | `_l1_dist` | `Σ abs(a - b)` | none — plain summation | total absolute error across genes |
| `"L2"` | `_l2_dist` | `sqrt(Σ (a - b)²)` | none | magnitude-sensitive, large errors dominate |

Sources: [pds.py](pertresolve/evaluation/pds.py#L12-L27), [metrics.py](pertresolve/metrics.py#L61-L65)

Note the distinction between two separate zero-norm guards. The cosine distance function guards both arguments because its formula divides by the norms; the package resolves the degenerate case as maximal distance rather than crashing. The zero-vector guard inside `pds_score` is a different decision made earlier in the pipeline: an uninformative *prediction* is scored as chance rather than ranked against candidates at all.

Sources: [pds.py](pertresolve/evaluation/pds.py#L13-L16), [pds.py](pertresolve/evaluation/pds.py#L123-L124)

## Degenerate Inputs and the Refusal Contract

The scorer is explicit about what it will not do: it refuses to score rather than producing a plausible-looking number from broken input. Four degenerate conditions have pinned behaviors, each verified by a dedicated test.

| Input condition | Behavior | Guard location | Rationale |
| :--- | :--- | :--- | :--- |
| Non-finite prediction (`NaN`, `±inf`) | `ValueError` raised | [L117-L121](pertresolve/evaluation/pds.py#L117-L121) | every distance comparison evaluates `False`, leaving no tied block and silently producing a value outside [0, 1] |
| Zero-norm prediction | returns `0.5` | [L123-L124](pertresolve/evaluation/pds.py#L123-L124) | no direction information; ranking would be arbitrary |
| Single candidate (`n = 1`) | returns `0.5` | [L141-L142](pertresolve/evaluation/pds.py#L141-L142) | avoids division by zero; nothing to discriminate against |
| Fully tied distances | returns exactly `0.5` | [L136-L139](pertresolve/evaluation/pds.py#L136-L139) | mid-rank of the tied block is order-independent |

Sources: [test_pds.py](tests/test_pds.py#L156-L172), [pds.py](pertresolve/evaluation/pds.py#L106-L113)

The non-finite refusal is the most consequential guard, and the test file records why it exists: under an unguarded implementation, **scVIDR's non-finite JAK1 predictions scored 1.020 on a 26-candidate pool** — above the theoretical maximum — because non-finite distances corrupt the sort-and-tie arithmetic instead of raising. Small pools make this failure likelier, since one unscorable entry is a larger share of the ranking. The design decision is that a model which cannot produce a finite prediction must be reported as such, not scored.

> [!TIP]
> When integrating a new predictor, do not catch the PDS `ValueError` and substitute a sentinel score — the out-of-[0,1] values it prevents are exactly the kind of anomaly that survives downstream averaging unnoticed. Let the refusal propagate and count refusals as model failures.

Sources: [test_pds.py](tests/test_pds.py#L1-L27), [test_pds.py](tests/test_pds.py#L156-L162)

## Scale Invariants: Why PDS Is Comparable Across Genes

Three properties, all pinned by `tests/test_pds.py`, are what allow a PDS number computed on one gene's pool to be interpreted alongside a PDS number computed on another's. The test module's docstring calls these "load-bearing well beyond the function itself," because every "at chance" interpretation in the study compares against 0.50 across pools of 26 to 255 competitors.

| Property | How it is pinned | What it licenses |
| :--- | :--- | :--- |
| Chance is 0.5 at every candidate-set size | 3,000 random predictions per pool size k ∈ {2, 5, 10, 26, 50, 100}; mean within ±0.02 | "at chance" comparisons valid across genes with different pool widths |
| Uniform candidate subsampling does not move the expected score | full pool vs. subsamples of size 5–120; full-pool mean forced into (0.60, 0.85); spread must be < 0.05 | candidate-matched comparisons (e.g., a 26-variant pool vs. a 255-variant pool) are meaningful |
| Variance falls as the candidate set grows | standard deviation at k=5 must exceed standard deviation at k=80 | uncertainty about a model's rank depends on pool size, even though the mean does not |

Sources: [test_pds.py](tests/test_pds.py#L1-L27), [test_pds.py](tests/test_pds.py#L97-L150)

The subsampling property deserves emphasis because it is the premise separating *"the pool is smaller"* from *"the pool is easier"*. PDS is the share of competitors ranked worse than the target, so a uniform random subsample of the pool estimates the same share — shrinking the pool changes only the resolution of the estimate, never its expectation. This is registered as preregistered claim **P1** in `docs/PREREG_CANDIDATE_AND_POWER_v1.md`, and the test deliberately keeps the simulated predictor in the middle of the scale (PDS ≈ 0.70) because a saturated geometry at PDS 1.0 could never reveal a drift even if the invariant broke.

Sources: [test_pds.py](tests/test_pds.py#L107-L134), [test_pds.py](tests/test_pds.py#L11-L14)

## Integration Surface

PDS does not float free in the package; it is wired into three layers with a single implementation of record. The `evaluate_variant` adapter in `pertresolve/metrics.py` is the paper-facing entry point: it loops over the three distances and returns `PDS_cos`, `PDS_L1`, and `PDS_L2` in one result dict alongside direction and differential-expression metrics. Its `Notes` block pins the query discipline: `candidate_variants` is the **full same-gene candidate pool and must include `target_variant`**, and the query may be held out from model fitting while its measured response is still used by the evaluator as the scoring target.

Sources: [metrics.py](pertresolve/metrics.py#L14-L24), [metrics.py](pertresolve/metrics.py#L53-L65)

On the production side, the paper's canonical scoring runs through `scripts/analysis/score_definitive.py`, which restates the mid-rank formula in a vectorized "counting form" — `1 - (less + (eq - 1) / 2) / (n - 1)` — rather than the packaged averaged-index form. The companion scripts `candidate_matched_pds.py` and `regenerate_canonical_pds.py` handle pool-matched comparisons and canonical-number regeneration respectively. An adjacent wrapper, `residual_pds_score`, re-scores predictions after subtracting a caller-supplied gene-shared mean; it is deliberately a separate function, not an option, because its `shared_mean` argument must be computed from training variants only to avoid leakage.

Sources: [test_pds.py](tests/test_pds.py#L42-L50), [pds.py](pertresolve/evaluation/pds.py#L30-L76)

```mermaid
flowchart LR
    subgraph Scripts["scripts/analysis — paper analyses"]
        SD["score_definitive.py<br/>vectorised counting form"]
        CMP["candidate_matched_pds.py"]
        RC["regenerate_canonical_pds.py"]
    end
    subgraph Pkg["pertresolve package"]
        EV["metrics.evaluate_variant"]
        PS["evaluation.pds.pds_score"]
        RS["evaluation.pds.residual_pds_score"]
    end
    subgraph Contract["tests/test_pds.py"]
        T["property pins"]
    end
    EV -->|"PDS_cos / PDS_L1 / PDS_L2"| PS
    RS -->|"residual deltas"| PS
    SD -.->|"same mid-rank<br/>restated, not imported"| PS
    T -->|"contract"| PS
    T -.->|"agreement ≤ 1e-12"| SD
```

The repository carries **nine copies of the mid-rank formula in two algebraic forms**, and the test suite pins the packaged and vectorized forms against each other over 200 randomized trials — with ties forced into a third of the cases — requiring agreement to within `1e-12`. The vectorized form is *restated* in the test rather than imported deliberately: importing the analysis module would build a candidate pool from a compute workspace that the test must not depend on. This is a containment decision, not duplication by accident — the algebraic equivalence is itself part of the contract.

> [!TIP]
> If you ever change the tie tolerance (`1e-12`) or the mid-rank formula in `pds.py`, the two-forms-agree test and the `score_definitive.py` restatement must be updated together — the repository treats formula drift between them as a silent benchmark invalidation, not a refactor.

Sources: [test_pds.py](tests/test_pds.py#L1-L27), [test_pds.py](tests/test_pds.py#L77-L91)

## Interpreting a PDS Number Correctly

Three rules follow from the verified contract. First, retain the **full same-gene candidate pool** including the target and both training and held-out candidates — subsampling is statistically safe for the *mean* (property P1) but paper-style evaluation retains everything, and candidate selection changes what "rank 1" means. Second, respect the hold-out discipline: the predictor must never see the target's measured response, while the evaluator legitimately uses it as the ranking target. Third, report all three distance variants; a model that discriminates under cosine but not L2 is telling you something about magnitude versus direction that a single geometry would hide.

Sources: [README.md](README.md#L200-L216), [metrics.py](pertresolve/metrics.py#L53-L57)

The extreme ends of the scale also carry meaning that the end-to-end tests document. A perfect prediction of one candidate's measured vector scores exactly 1.0, while a prediction that coincides with a *different* candidate does not score 0.0 — it scores in `(0, 0.5)`, because the remaining orthogonal candidates tie behind it and the target takes the mid-rank of the winning block. Saturation is treated as a testability hazard in this repository: the subsampling test explicitly rejects geometries where the full-pool mean leaves the (0.60, 0.85) band, on the grounds that at PDS 1.0 there is no room for any drift to show.

Sources: [test_pds.py](tests/test_pds.py#L60-L74), [test_pds.py](tests/test_pds.py#L129-L134)

If your prediction reproduces only the gene-shared programme and you need to ask the allele-level question directly, that is the **residual axis** — a PDS variant computed after subtracting a training-only shared mean, with its own empirical behavior and leakage rules. It is documented separately on [Residual PDS for Allele Specificity](15-residual-pds-for-allele-specificity) and is an additional axis, not a replacement for `pds_score`.

Sources: [pds.py](pertresolve/evaluation/pds.py#L38-L48), [test_pds.py](tests/test_pds.py#L178-L186)

## Where to Go Next

PDS is the first of the prediction-evaluation metrics; the natural reading order from here is:

- [Residual PDS for Allele Specificity](15-residual-pds-for-allele-specificity) — the residual variant for allele-level questions
- [Direction & Differential-Expression Metrics](16-direction-and-differential-expression-metrics) — the complementary response-direction battery (`pearson_delta`, DE overlap)
- [evaluate_variant Metric Adapter](17-evaluate_variant-metric-adapter) — the single-query adapter that assembles PDS with the other metric families
- [Benchmark Metadata & Split Design](18-benchmark-metadata-and-split-design) — where the candidate pools and splits that define PDS queries come from

For measurement-side context on why identification difficulty must be separated from model quality, see [Four Independent Measurement Axes](7-four-independent-measurement-axes) and [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference).