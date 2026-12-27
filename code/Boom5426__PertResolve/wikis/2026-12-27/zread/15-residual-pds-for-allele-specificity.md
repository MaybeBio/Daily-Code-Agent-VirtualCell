

Residual PDS is a second scoring axis built on top of the [Perturbation Discrimination Score](14-perturbation-discrimination-score). Where base PDS asks whether a model ranks the correct variant's *full* measured response first among its same-gene candidates, Residual PDS asks the harder, allele-level question: does the model rank the correct variant's *allele-specific residual structure* first, after the gene programme every sibling variant shares has been removed? This page covers the mathematical definition, the API contract, the leak controls that shaped it, the permutation null that calibrates it, and the canonical results it produced. It is an additive axis: nothing in this page changes how base PDS is computed.

Sources: [pds.py](pertresolve/evaluation/pds.py#L30-L48), [residual_axis.py](scripts/analysis/residual_axis.py#L1-L13)

## What the residual axis measures

The motivating observation is an accounting problem in the measured data itself: most of a variant's measured response is the transcriptional programme its gene shares with all its sibling variants, and only a smaller component is allele-specific. A prediction that reproduces only the shared programme is *right about the gene and silent about the allele* — yet on plain PDS it can still rank well, because the shared programme dominates every candidate profile it is compared against. The manuscript's Discussion already argued predictors "should be judged on whether they recover allele-specific residual structure, not the gene-shared response that dominates direction-based scores"; Residual PDS is the scorer that operationalises that statement.

Sources: [residual_axis.py](scripts/analysis/residual_axis.py#L1-L9), [pds.py](pertresolve/evaluation/pds.py#L38-L44)

```mermaid
flowchart TB
    M["Measured response of variant v<br/>(real_delta_v)"]
    M --> S["Gene-shared programme<br/>dominates every sibling's profile"]
    M --> A["Allele-specific residual<br/>small, variant-specific structure"]
    P["Predicted response<br/>(pred_delta)"] --> Q1["Base PDS<br/>ranks full profiles in the candidate pool"]
    S -.->|"a gene-programme-only prediction<br/>can still win plain PDS"| Q1
    G["g = mean measured delta over<br/>TRAINING variants only"]
    G --> R1["r_pred = pred_delta − g"]
    G --> R2["r_v = real_v − g<br/>for every candidate"]
    R1 --> RP["Residual PDS<br/>base PDS rerun on residuals"]
    R2 --> RP
    A -.->|"gene-programme-only prediction<br/>collapses to zero → 0.5 chance"| RP
```

The design constraint is stated explicitly in both the library docstring and the generator: **the residual axis is added, never substituted**. Both axes are computed for every method from the same predictions, the same held-out variants and the same candidate sets; no model is retrained and no existing definition changes.

Sources: [pds.py](pertresolve/evaluation/pds.py#L43), [residual_axis.py](scripts/analysis/residual_axis.py#L11-L13)

## API contract: `residual_pds_score`

The packaged scorer lives in `pertresolve/evaluation/pds.py` alongside the base `pds_score`:

```python
def residual_pds_score(
    pred_delta: np.ndarray,        # (n_genes,) prediction for the target variant
    target_variant: str,           # variant being scored
    all_real_deltas: dict,         # {variant_name: measured delta}
    candidate_variants: list,      # ranking pool, includes the target
    shared_mean: np.ndarray,       # REQUIRED: gene-shared component to remove
    distance: str = "cos",
) -> float
```

Computationally it is a thin wrapper: it subtracts `shared_mean` from the prediction and from *every* candidate's measured delta, then delegates to `pds_score` on the residual profiles. The result is a PDS in [0, 1] with chance at 0.5.

| Parameter | Type | Constraint | Role |
|---|---|---|---|
| `pred_delta` | array (n_genes,) | finite values | Prediction for the target variant |
| `target_variant` | str | must appear in candidates | Variant being scored |
| `all_real_deltas` | dict {variant: array} | keys cover the candidates | Measured responses |
| `candidate_variants` | list[str] | includes `target_variant` | Same pool the base PDS ranked against |
| `shared_mean` | array (n_genes,) | **required**; must come from training variants only; length must match profiles | Component removed from every profile |
| `distance` | `"cos"` \| `"L1"` \| `"L2"` | default `"cos"` | Distance inherited from base PDS |

Sources: [pds.py](pertresolve/evaluation/pds.py#L30-L76), [pds.py](pertresolve/evaluation/pds.py#L12-L27)

Two contract details matter for advanced users. First, the shape guard: if `shared_mean` does not match the profile length, a `ValueError` is raised before any scoring happens. Second, the placement of the zero-prediction check: because the shared component is subtracted *before* delegation, a prediction equal to the gene mean produces a zero *residual* prediction, which base PDS scores as exact chance (0.5) rather than ranking arbitrarily. This is not an edge case — it is the designed behaviour that makes the axis refuse to credit gene-level knowledge.

Sources: [pds.py](pertresolve/evaluation/pds.py#L65-L76), [pds.py](pertresolve/evaluation/pds.py#L123-L124)

Note the export boundary: `residual_pds_score` is importable from `pertresolve.evaluation.pds` directly, but the package's `__init__` exports only `pds_score`, and the [evaluate_variant Metric Adapter](17-evaluate_variant-metric-adapter) computes `PDS_cos/L1/L2` without a residual variant. The residual axis is deliberately a separate analysis axis, not part of the single-query convenience API.

```python
import numpy as np
from pertresolve.evaluation.pds import residual_pds_score

# Training variants of this split define the component — nothing else may.
gene_mean = np.mean([all_real_deltas[f"{gene}__{v}"] for v in train_variants], axis=0)
score = residual_pds_score(
    pred_delta=pred,                   # (n_genes,) held-out prediction
    target_variant="R175H",
    all_real_deltas=all_real_deltas,
    candidate_variants=candidates,     # same pool base PDS used
    shared_mean=gene_mean,             # training-only, required
    distance="cos",
)
```

Sources: [evaluation/\_\_init\_\_.py](pertresolve/evaluation/__init__.py#L1-L5), [metrics.py](pertresolve/metrics.py#L59-L66)

## The training-only gene mean: a leak-control requirement

> [!TIP]
> `shared_mean` being a **required argument** is the leak control. The API does not compute the mean internally precisely so that the caller has to say which variants went into it — the signature makes the leakage question impossible to skip silently.

The requirement is not stylistic; it was paid for with an incident. An earlier decomposition (preserved as `results/reviewer_controls/residual_decomp_*.csv`, behind Fig. 2d of the manuscript) centred on a mean that included the variants being scored. That produced two distinct defects: on the measurement side, the mean ran over *every* variant, so each variant's residual lost a 1/n share of its own signal and the residuals acquired a spurious mutual anti-correlation that a ranking statistic benefits from; on the model side, the mean ran over the *test variants alone*, so the definition of the residual saw the held-out set. Neither was fatal at these sample sizes, but neither is defensible in a table a reader will treat as a model score — so the corrected generator computes the mean over each split's training variants and nothing else.

Sources: [residual_axis.py](scripts/analysis/residual_axis.py#L24-L31), [canonical/README.md](results/canonical/README.md#L70-L71)

The generator also records provenance per scored row: the `n_train_in_mean` column states how many training variants defined the gene mean, and a split is skipped entirely unless at least two training variants and three candidates are present.

Sources: [residual_axis.py](scripts/analysis/residual_axis.py#L126-L134), [residual_axis.py](scripts/analysis/residual_axis.py#L153-L161)

## Inherited mechanics of the base scorer

Residual PDS inherits every load-bearing property of `pds_score`, because it *is* `pds_score` after an affine shift of all inputs:

| Property | `pds_score` | `residual_pds_score` |
|---|---|---|
| Question answered | Ranks the target's full measured response | Ranks the target's allele-specific residual |
| Input profiles | Raw deltas | Deltas minus `shared_mean` |
| Distances | cosine, L1, L2 | same three, same defaults |
| Tie handling | tie-aware mid-rank (average of tied indices) | identical, via delegation |
| Non-finite prediction | `ValueError`, refused | refused (after subtraction) |
| Zero prediction | 0.5 chance | 0.5 chance (e.g., a gene-mean predictor) |
| Single-candidate pool | 0.5, no division by zero | inherited |
| Status | base metric | additional axis, never a replacement |

Sources: [pds.py](pertresolve/evaluation/pds.py#L79-L143), [pds.py](pertresolve/evaluation/pds.py#L73-L76)

The non-finite refusal encodes a real incident rather than defensive style. Under an unguarded counting formula, a non-finite prediction makes every distance comparison `False`, so `less` and `eq` are both zero and the formula returns `1 + 0.5/(n−1)` — a value above the metric's range that *reads as a perfect score*. That is exactly how scVIDR's non-finite JAK1 predictions scored 1.020 on 26 candidates and lifted its pooled PDS to 0.540. The packaged scorer raises `ValueError`; the analysis script returns `NaN` and carries the refusal count into the summary as `n_nonfinite`.

Sources: [residual_axis.py](scripts/analysis/residual_axis.py#L92-L100), [test_pds.py](tests/test_pds.py#L14-L18), [pds.py](pertresolve/evaluation/pds.py#L104-L121)

## The permutation null: chance is not 0.5 on this axis

> [!TIP]
> Removing a large shared component changes the geometry a cosine sees. On the residual axis the *null itself* drifts above 0.5 — e.g. `null_residual_pds = 0.537` for KNN-esm+theta against an observed 0.553. Comparing a residual score to 0.5 instead of to its own permutation null produces false positives; the repository's rule is that a score is informative only where it exceeds the null, not merely where it exceeds chance.

The generator therefore builds a null on the same axis: predictions are permuted across the held-out variants of each gene — a derangement attempted over up to 20 shuffles so no prediction is scored against itself — destroying the prediction–target correspondence while preserving every marginal property of both. The whole scoring is then repeated, default 50 permutations per method. Permutation p-values use the standard +1 correction: `p = (#{null ≥ observed} + 1) / (B + 1)`. Under the null, each held-out variant is scored against another held-out variant's prediction; every prediction and every truth is unchanged, only the pairing moves.

Sources: [residual_axis.py](scripts/analysis/residual_axis.py#L15-L22), [residual_axis.py](scripts/analysis/residual_axis.py#L138-L150), [residual_axis.py](scripts/analysis/residual_axis.py#L292-L303)

The packaged docstring draws the empirical conclusion directly: on the four allele datasets the residual axis makes the models look worse rather than better, which is why it cannot launder a null result — and the empirical reproducibility reference rises for JAK1 while staying at chance for TP53 and KRAS, widening the gap to the best model rather than closing it.

Sources: [pds.py](pertresolve/evaluation/pds.py#L44-L48)

## The canonical generator: `scripts/analysis/residual_axis.py`

The paper-scale analysis scores every method on both axes and is the confirmed generator behind Fig. 2e. Its pipeline:

```mermaid
flowchart TD
    A["Load real_deltas.npz and<br/>per-method prediction archives"] --> B["Per gene and split:<br/>candidates = training + held-out variants<br/>skip unless ≥3 candidates, ≥2 training variants"]
    B --> C["g = mean measured delta<br/>over training variants only"]
    C --> D["Score each held-out variant on both axes:<br/>PDS on full profiles, residual PDS on profiles − g"]
    D --> E["Average a variant's repeated scores<br/>across splits before intervals"]
    D --> F["Permutation null: derange predictions across<br/>held-out variants, recompute both axes"]
    E --> G["Bootstrap 95% CI over variants<br/>(--n-boot, default 2000)"]
    F --> H["Corrected p = (count of nulls ≥ observed + 1) / (B + 1)<br/>(--n-perm, default 50)"]
    G --> I["residual_axis_models.csv<br/>residual_axis_per_gene.csv<br/>residual_axis_per_variant.csv"]
    H --> I
    J["Split-half measurement reference:<br/>15 seeds, identical candidate set,<br/>identical training-only g"] --> K["residual_axis_ceiling.csv"]
```

Sources: [residual_axis.py](scripts/analysis/residual_axis.py#L117-L161), [residual_axis.py](scripts/analysis/residual_axis.py#L164-L222), [residual_axis.py](scripts/analysis/residual_axis.py#L272-L315)

Two design details deserve attention. The candidate set is the split's *training and held-out variants together*, matching the convention every other score in the study uses, so the residual axis is like-for-like comparable with the base axis. And the empirical reference (`oracle_rows`) is a split-half measurement reference — two disjoint pseudobulk halves of the same variants over 15 seeds — run through the *identical* candidate set and *identical* training-only gene mean, so model-versus-reference comparison is fair on each axis.

Sources: [residual_axis.py](scripts/analysis/residual_axis.py#L121-L124), [residual_axis.py](scripts/analysis/residual_axis.py#L164-L170)

| Output file | Content |
|---|---|
| `residual_axis_ceiling.csv` | Split-half reproducibility reference on both axes, per gene |
| `residual_axis_models.csv` | Per-method summary: both axes, CIs, nulls, permutation p-values, crosses-chance flags |
| `residual_axis_per_gene.csv` | Per-(method, gene) means, with `n_refused` separating absent genes from refused predictions |
| `residual_axis_per_variant.csv` | Raw per-(gene, split, variant) rows with `n_candidates` and `n_train_in_mean` |

Sources: [residual_axis.py](scripts/analysis/residual_axis.py#L334-L345), [residual_axis.py](scripts/analysis/residual_axis.py#L322-L327)

CLI cost control: `--methods` accepts a subset because the permutation cost is linear in the number of methods — raising `--n-perm` high enough to resolve a corrected threshold is affordable only for the few methods that came close to it.

Sources: [residual_axis.py](scripts/analysis/residual_axis.py#L64-L73)

## Committed canonical results

The frozen split-half reference on both axes (Fig. 2e inputs):

| Gene | n scored | Reference PDS [95% CI] | Reference residual-PDS [95% CI] |
|---|---|---|---|
| TP53 | 84 | 0.473 [0.445, 0.499] | 0.509 [0.488, 0.531] |
| KRAS | 67 | 0.492 [0.450, 0.537] | 0.518 [0.487, 0.551] |
| GATA1 | 308 | 0.581 [0.560, 0.602] | 0.576 [0.557, 0.596] |
| JAK1 | 59 | 0.779 [0.730, 0.826] | 0.839 [0.792, 0.883] |

Sources: [residual_axis_ceiling.csv](results/canonical/residual_axis_ceiling.csv#L1-L5)

The measurement reference tells the structural story: for TP53 and KRAS even a second measurement of the same cells barely clears chance on the residual axis, while JAK1's residual structure is strongly reproducible. A model claiming allele-specific skill on JAK1 therefore has something to be measured against — and the gap to that reference is what the axis exposes.

Selected rows from the 25-method summary (`n_perm` = 50, except scGen and Biolord at 1000):

| Method | n variants | PDS | Residual PDS [CI] | Null residual | Perm p (residual) | Residual CI crosses 0.5 |
|---|---|---|---|---|---|---|
| KNN-esm+theta | 305 | 0.476 | 0.553 [0.524, 0.582] | 0.537 | 0.157 | No |
| PerturbNet | 303 | 0.537 | 0.539 [0.510, 0.571] | 0.529 | 0.216 | No |
| scGen | 308 | 0.483 | 0.528 [0.498, 0.558] | 0.517 | 0.002 | Yes |
| Biolord | 308 | 0.497 | 0.521 [0.491, 0.551] | 0.503 | 0.008 | Yes |
| Gene-mean | 308 | 0.447 | 0.500 [0.500, 0.500] | 0.500 | 1.000 | Yes |
| scVIDR | 282 (26 refused) | 0.496 | 0.514 [0.481, 0.547] | 0.509 | 0.118 | Yes |

Sources: [residual_axis_models.csv](results/canonical/residual_axis_models.csv#L1-L26)

Read this table through the two criteria, because they deliberately disagree. KNN-esm+theta's residual interval excludes 0.5, but its observed 0.553 barely exceeds its own permutation null of 0.537 — the geometry effect, not allele knowledge. Conversely, scGen and Biolord beat their own nulls (P = 0.002 and 0.008) while their intervals still cross chance. The Gene-mean row is the built-in sanity anchor: a predictor that outputs the gene mean has a *zero* residual by construction and scores exactly 0.500 on every variant. scVIDR's row is retained purely for provenance — its 26 non-finite predictions are refused and counted, never scored.

Sources: [residual_axis_models.csv](results/canonical/residual_axis_models.csv#L2-L24), [canonical/README.md](results/canonical/README.md#L128-L135)

## Contract tests

`tests/test_pds.py` pins the properties the study assumes, with the residual axis as a first-class member:

| Test | Property pinned |
|---|---|
| `test_the_residual_axis_removes_the_shared_component_it_is_given` | Real responses that share a large common component plus small noise, scored against a gene-programme-only prediction, average ≈ 0.5 on the residual axis |
| `test_chance_is_one_half_at_every_candidate_set_size` | Chance is 0.5 for pools of 2 to 100 candidates — the premise behind every "at chance" interval comparison |
| `test_uniform_candidate_subsampling_leaves_the_expected_score_alone` | P1 (preregistered): uniform subsampling changes variance, not the mean — the premise behind candidate-matched JAK1 comparisons |
| `test_a_non_finite_prediction_is_refused_rather_than_scored` | NaN/±inf refused — the scVIDR 1.020 incident guard |
| `test_a_zero_prediction_scores_chance_rather_than_ranking_arbitrarily` | Zero prediction → 0.5 |
| `test_the_two_live_mid_rank_forms_agree_including_on_ties` | The averaged-index form (package) and counting form (`score_definitive.py`) agree algebraically, ties included |

Sources: [test_pds.py](tests/test_pds.py#L1-L25), [test_pds.py](tests/test_pds.py#L178-L186), [test_pds.py](tests/test_pds.py#L97-L134)

The test module restates the vectorised mid-rank form used by `score_definitive.py` rather than importing it, because importing that module would build a candidate pool from a compute workspace the test must not need — the two algebraic forms are pinned equivalent by 200 randomised trials, one third with forced ties. See [Tests as Repository Contracts](25-tests-as-repository-contracts).

Sources: [test_pds.py](tests/test_pds.py#L19-L23), [test_pds.py](tests/test_pds.py#L77-L91)

## Correct usage and common pitfalls

| Pitfall | Consequence | Guard in the code |
|---|---|---|
| Gene mean computed over all variants or over held-out variants | Each residual loses a 1/n share of its own signal; spurious anti-correlation; the residual's definition sees the test set | `shared_mean` is a required argument; the generator uses the split's training variants only |
| Comparing residual PDS to 0.5 | Geometry shift inflates the null (up to 0.537 observed); false "above chance" claims | Permutation null on the same axis; +1-corrected permutation p-value |
| Treating residual PDS as a replacement for PDS | Redefines the benchmark and double-counts gene-level skill | Docstring contract: both axes always computed from the same inputs |
| Non-finite predictions | Unguarded formula returns 1 + 0.5/(n−1), above the metric's range | Packaged `ValueError`; script returns NaN, counts `n_nonfinite` |
| Expecting an error on a zero residual | Silent chance — correct, but easy to misread as a bug | Documented 0.5 return; Gene-mean row in the frozen table demonstrates it |

Sources: [residual_axis.py](scripts/analysis/residual_axis.py#L24-L31), [residual_axis.py](scripts/analysis/residual_axis.py#L276-L288), [pds.py](pertresolve/evaluation/pds.py#L43-L48)

## Where this fits in the catalog

This page extends the single-axis scorer defined in [Perturbation Discrimination Score](14-perturbation-discrimination-score); read that page first for the mid-rank algebra and tie semantics. The residual axis is one of several independent evaluation axes — the direction-fidelity companions are covered in [Direction & Differential-Expression Metrics](16-direction-and-differential-expression-metrics), and how the non-residual metrics are assembled into one query-time dict is the subject of [evaluate_variant Metric Adapter](17-evaluate-variant-metric-adapter). The committed tables behind Fig. 2e and the scVIDR provenance policy are indexed in [Canonical Results & Provenance](24-canonical-results-and-provenance), and the split-half reference used on both axes is described in [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference).
