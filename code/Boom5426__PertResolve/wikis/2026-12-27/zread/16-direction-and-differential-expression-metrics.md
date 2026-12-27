

Beyond the ranking-based Perturbation Discrimination Score, the PertResolve prediction-evaluation suite scores a predicted perturbation response on two complementary axes: **direction alignment** (does the predicted per-gene shift point the same way as the measured one?) and **differential-expression fidelity** (does the prediction recover the correct differentially expressed genes, their rank order, and their up/down signs?). This page documents the seven metric functions that implement these axes — four in `direction_metrics.py` and three in `de_metrics.py` — their shared input contract, their degenerate-case policies, and exactly how they are wired into the canonical 10-metric output.

## Architectural Position: Two Modules, One Contract

The two metric families live as sibling modules inside `pertresolve/evaluation/`, deliberately separated from PDS (`pds.py`) and from the paper-facing adapter (`pertresolve/metrics.py`). The evaluation package exports every function flatly, so downstream code imports `from pertresolve.evaluation import pearson_delta, de_overlap, ...` without touching module paths:

```mermaid
flowchart LR
    subgraph evaluation["pertresolve/evaluation/"]
        DM["direction_metrics.py<br/>pearson_delta · pearson_delta_top20<br/>delta_cosine · mae"]
        DEM["de_metrics.py<br/>compute_de_genes · de_overlap<br/>de_lfc_spearman · direction_agreement"]
        PDSM["pds.py<br/>pds_score"]
    end
    ADP["pertresolve/metrics.py<br/>evaluate_variant adapter"]
    RES["results/results_v4_10metrics.csv<br/>canonical 10-column schema"]

    DM --> ADP
    DEM --> ADP
    PDSM --> ADP
    ADP --> RES
```

The separation is a boundary you should respect: `direction_metrics.py` and `de_metrics.py` are pure, stateless NumPy/SciPy functions that know nothing about models, splits, or files — all orchestration happens one layer up in the adapter. The adapter imports the four direction functions and the three DE functions and assigns each to a named output key, alongside the three PDS variants it imports from `pds.py`.

Sources: [direction_metrics.py](pertresolve/evaluation/direction_metrics.py#L1-L2), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L1-L6), [__init__.py](pertresolve/evaluation/__init__.py#L1-L5), [metrics.py](pertresolve/metrics.py#L9-L11)

## The Shared Input Contract: Pseudobulk Δ

Every metric on this page takes one or both of `pred_delta` and `real_delta` — per-gene arrays of shape `(n_genes,)`. These are **pseudobulk deltas**: the predicted or measured shift of a variant relative to wild type. The canonical measured definition is implemented once in the evaluation harness (`pseudobulk_deltas`) and deliberately not reimplemented anywhere else: for each variant it draws up to `n_sub=300` cells with a fixed per-gene `RandomState` (seeded from `2024_0709 + gene_seed`), computes the variant-cell mean minus the wild-type-cell mean, and drops variants carrying fewer than five cells, since a mean that small cannot be supported.

This one-definition-per-repository discipline matters for you as a consumer: a `real_delta` computed by hand with a different cell draw will silently disagree with the canonical scores in `results/results_v4_10metrics.csv`. The fixed seed and sorted variant iteration guarantee the draw is independent of the order in which genes or methods are scored.

Sources: [harness.py](scripts/analysis/harness.py#L109-L147), [harness.py](scripts/analysis/harness.py#L44-L48)

## Direction-Alignment Metrics

The four functions in `direction_metrics.py` compare `pred_delta` against `real_delta` directly, gene-for-gene, with no set selection involved:

| Function | Formula (essence) | What it isolates | Range |
|---|---|---|---|
| `pearson_delta` | Pearson correlation of full vectors | Linear co-movement, invariant to scale and offset | [−1, 1] |
| `pearson_delta_top20` | Pearson on top-20 highest-variance genes | Same, restricted to informative genes (the SCALE-convention metric) | [−1, 1] |
| `delta_cosine` | Cosine similarity of full vectors | Orientation only, invariant to magnitude and offset-in-centering sense | [−1, 1] |
| `mae` | Mean absolute error | Absolute magnitude agreement — the only scale-sensitive metric here | [0, ∞) |

The contrast between `pearson_delta` and `delta_cosine` is the most instructive: Pearson centers both vectors at their means before correlating, so a prediction can score high on `pearson_delta` while being globally offset from the truth; cosine rewards agreement in raw orientation. Pairing them with `mae` — which alone penalizes systematic over- or under-shooting of effect sizes — gives three non-redundant views of the same prediction. Note the docstring anchors `pearson_delta_top20` explicitly to the SCALE metric convention, and its `top20_idx` argument is the top-20 highest-variance gene indices computed across the training deltas, not from the test variant.

Sources: [direction_metrics.py](pertresolve/evaluation/direction_metrics.py#L5-L22), [direction_metrics.py](pertresolve/evaluation/direction_metrics.py#L25-L35)

**Degenerate-case policy.** All three correlation/cosine functions guard against undefined inputs with the same explicit contract: if either vector is constant (`std < 1e-12`) or has zero norm, the function returns `0.0` rather than `NaN`. This is a deliberate design choice — a directionless prediction contributes a floor score to aggregation instead of silently contaminating means with missing values. `mae` has no guard because it is always defined. One subtlety: the constant-vector case returns `0.0` — the neutral point of a correlation — while a *perfect* prediction returns `1.0`, so an uninformative flat prediction is scored as anti-correlated-equivalent rather than excluded.

> [!TIP]
> When aggregating scores across variants, remember that `0.0` here means "undefined direction, floored," not "measured zero correlation." If your analysis needs to distinguish those, filter on input validity before calling the metric rather than after.

Sources: [direction_metrics.py](pertresolve/evaluation/direction_metrics.py#L7-L9), [direction_metrics.py](pertresolve/evaluation/direction_metrics.py#L20-L22), [direction_metrics.py](pertresolve/evaluation/direction_metrics.py#L28-L30)

## Differential-Expression Fidelity Metrics

The three DE metrics in `de_metrics.py` answer a different question than direction alignment: not "does the prediction match the measured shift?" but "does it recover the biologically salient part of the shift — the DEGs?" They evaluate the predicted perturbation response against a **ground-truth DE annotation** that must be generated first, via `compute_de_genes`:

```mermaid
flowchart TB
    X["X: cell × gene matrix<br/>variant_mask + wt_mask"] --> SUB["Subsample ≤ n_sub=300 cells per group<br/>abort if either group &lt; 5 cells"]
    SUB --> TT["Welch t-test per gene<br/>(equal_var=False)"]
    TT --> T["t_stats — selects the top-k real DEGs<br/>(by |t|)"]
    SUB --> LFC["lfc = variant mean − reference mean<br/>(signed effect size on input scale)"]
    T --> M1["de_overlap"]
    T --> M2["de_lfc_spearman"]
    T --> M3["direction_agreement"]
    LFC --> M2
    LFC --> M3
    PD["pred_delta"] --> M1
    PD --> M2
    PD --> M3
```

`compute_de_genes` runs a per-gene Welch t-test between variant cells and wild-type cells and returns three `(n_genes,)` arrays: `t_stats` (significance), `lfc` (signed effect size), and `p_vals`. Two robustness details are load-bearing for reproduction: cell draws are capped at `n_sub=300` per group via `np.random.choice(..., replace=False)`, and if either group has fewer than five cells the function returns `(None, None, None)` — the caller is expected to treat that as "no DE annotation available" rather than crash.

Sources: [de_metrics.py](pertresolve/evaluation/de_metrics.py#L14-L39)

**The `lfc` naming caveat.** Despite the name, `lfc` is *not* a log-fold-change unless the input matrix is already on a log scale — it is the variant mean minus the reference mean on whatever scale you passed in. The docstring states this explicitly, and it propagates into metric semantics: `DE_LFC_spearman` is a **rank** metric on the genes selected by `|t|`; it never assesses absolute effect-size calibration or magnitude error.

Sources: [de_metrics.py](pertresolve/evaluation/de_metrics.py#L17-L23)

With the ground truth in hand, the three metrics probe three different notions of fidelity:

| Metric | Real top-k defined by | Predicted quantity evaluated | Question answered |
|---|---|---|---|
| `de_overlap` | `\|t_stats\|` top-k | `\|pred_delta\|` top-k (set intersection / top_k) | "Does the prediction surface the right genes at all?" |
| `de_lfc_spearman` | `\|t_stats\|` top-k | Signed `pred_delta` values on those genes, Spearman-ranked against `lfc` | "On the true DEGs, does the prediction order effects correctly?" |
| `direction_agreement` | `\|t_stats\|` top-k | `sign(pred_delta)` vs `sign(lfc)` on those genes | "On the true DEGs, are up/down calls correct?" |

Two shared conventions worth internalizing. First, the top-k selection for `de_overlap` uses `np.argsort(np.abs(...))[-top_k:]` on *both* sides — real DEGs are selected by `|t|`, the predicted set by `|pred_delta|` — so the overlap fraction rewards a prediction that concentrates its largest magnitudes on the true DEGs, regardless of sign. Second, the two signed metrics share the identical selection index (`de_idx` from `|t_stats|`); they differ only in how they compare `pred_delta` to `lfc` on that fixed set, which makes them strictly decomposable: `de_lfc_spearman` failing while `direction_agreement` is high indicates a magnitude-ordering problem, not a sign problem.

> [!TIP]
> `de_lfc_spearman` returns `0.0` when either the real or predicted values on the top-k set are constant (`std < 1e-12`) — the same floored-degenerate policy as the direction metrics. Since Spearman operates on ranks, a constant prediction vector on a 50-gene set is far more likely in low-signal conditions than a zero-variance full vector, so watch this sentinel when debugging weak models.

Sources: [de_metrics.py](pertresolve/evaluation/de_metrics.py#L42-L60), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L63-L81), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L84-L94)

## Gating and the Canonical Output Schema

In the paper-facing adapter, these seven functions are wired into a single output dict with **explicit availability gating**: the three DE metrics run only when both `real_t_stats` and `real_lfc` are supplied; otherwise they are set to `np.nan` — unlike the direction metrics' `0.0` sentinel, this is a true missing-value marker. The direction metrics are unconditional, and `pearson_delta_top20` has a fallback: when `top20_idx` is not provided, it reports the full-vector `pearson_delta` value under the top20 key rather than failing.

| Output key | Producing function | Availability condition |
|---|---|---|
| `pearson_delta` | `pearson_delta` | always |
| `pearson_delta_top20` | `pearson_delta_top20` (falls back to `pearson_delta`) | `top20_idx=None` → fallback |
| `delta_cosine` | `delta_cosine` | always |
| `MAE` | `mae` | always |
| `DE_overlap` | `de_overlap` | requires `real_t_stats` and `real_lfc` |
| `DE_LFC_spearman` | `de_lfc_spearman` | requires `real_t_stats` and `real_lfc` |
| `direction_agreement` | `direction_agreement` | requires `real_t_stats` and `real_lfc` |

You can verify this wiring end-to-end against the committed canonical results: the header of `results/results_v4_10metrics.csv` is exactly `pearson_delta, delta_cosine, PDS_cos, PDS_L1, PDS_L2, DE_overlap, DE_LFC_spearman, direction_agreement, MAE, pearson_delta_top20` — the seven keys from this page plus the three PDS keys — confirming the adapter's dict order is the canonical column order of the paper's 10-metric table.

Sources: [metrics.py](pertresolve/metrics.py#L67-L85), [metrics.py](pertresolve/metrics.py#L49-L51), [results_v4_10metrics.csv](results/results_v4_10metrics.csv#L1-L2)

## Behavioral Guarantees and the Regression Contract

The repository pins this metric suite with a regression test in `tests/test_evaluation_contract.py`: feeding `evaluate_variant` a prediction identical to a real delta and the same delta present in the candidate pool must yield `PDS_cos == 1.0` **and** `pearson_delta == 1.0`. The test's four-gene arrays also exercise the `real_t_stats`/`real_lfc` gating path implicitly — with no DE arguments passed, the DE keys carry `NaN` and only the direction and PDS keys are asserted numeric.

A second, easy-to-miss guarantee lives in `de_metrics.py` itself: scipy is imported *inside* the functions that need it (`stats.ttest_ind`, `stats.spearmanr`), not at module import. The module-level comment explains why — this keeps the numpy-only resolution diagnostics installable and usable without scipy, and a missing dependency raises at the point of the offending call rather than breaking the whole package at import time. If you package or vendor these metrics, preserve this lazy-import pattern.

Sources: [test_evaluation_contract.py](tests/test_evaluation_contract.py#L1-L24), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L8-L11), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L25), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L80)

## Interpretation Boundaries

Three boundaries keep these metrics honest. First, `DE_LFC_spearman` is explicitly documented as *not* a calibration or magnitude-error metric — it is rank agreement only; magnitude questions belong to `MAE`. Second, `de_overlap` is symmetric by construction (intersection of two top-k sets over `top_k`), so a score of 0.32 means 32% of the top-50 real DEGs also appear in the predicted top-50 — read it as set recovery, not directional accuracy. Third, the direction metrics evaluate the *full* gene vector by default; only `pearson_delta_top20` restricts to the high-variance subset, which is why full-vector and top-20 Pearson can diverge substantially when a model is accurate on informative genes but noisy elsewhere — the committed canonical rows show exactly this pattern (e.g., `pearson_delta ≈ 0.73` with `pearson_delta_top20 ≈ 0.67` for the same variant).

Sources: [de_metrics.py](pertresolve/evaluation/de_metrics.py#L71-L73), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L58-L60), [results_v4_10metrics.csv](results/results_v4_10metrics.csv#L2)

## Where to Go Next

This page covered the seven direct-comparison metrics; the surrounding pieces of the evaluation stack are documented separately. For the ranking metric that shares the adapter's output dict — and its tie-aware mid-rank convention — see [Perturbation Discrimination Score](14-perturbation-discrimination-score), and for its allele-specificity variant see [Residual PDS for Allele Specificity](15-residual-pds-for-allele-specificity). For the full adapter API, parameter semantics of `real_t_stats`/`real_lfc`, and the exact key list it returns, continue to [evaluate_variant Metric Adapter](17-evaluate_variant-metric-adapter). If your goal is upstream context — how predictions and real deltas enter the evaluation at all — start from [Prediction Evaluation Walkthrough](5-prediction-evaluation-walkthrough).