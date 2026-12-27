

`evaluate_variant` is the single function you call when you have one held-out variant and one predicted response, and you want all ten PertResolve evaluation numbers back in a single dictionary. It is deliberately **not** a new model or a new benchmark protocol — it is a thin composition layer that gathers three existing metric families (ranking, direction, and differential-expression fidelity) behind one uniform call signature. This page explains what the adapter composes, how each underlying metric behaves at its edges, and how to call it correctly without accidentally creating a leak.

The adapter lives at the top of the package, in `pertresolve/metrics.py`, whose module docstring states its role plainly: *"the paper-facing single-query adapter"*. It imports every concrete metric from the `pertresolve.evaluation` subpackage and orchestrates them — nothing else. Understanding it therefore means understanding the three modules it wraps, which is exactly how we will proceed.

Sources: [metrics.py](pertresolve/metrics.py#L1-L11)

## Adapter Architecture: One Facade, Three Metric Families

The adapter follows a classic **facade composition** pattern: a caller provides one prediction vector and the surrounding measurement context once, and `evaluate_variant` fans that context out to ten concrete metric functions. Nothing is recomputed, nothing is reimplemented — each result key in the returned dictionary is delegated verbatim to a function in `pertresolve/evaluation/`.

```mermaid
graph TB
    subgraph Caller["Your code"]
        P["pred_delta (n_genes,)"]
        R["real_delta (n_genes,)"]
        C["all_real_deltas + candidate_variants<br/>(same-gene pool)"]
        D["optional: top20_idx, real_t_stats, real_lfc"]
    end

    subgraph Adapter["pertresolve/metrics.py"]
        EV["evaluate_variant()"]
    end

    subgraph Ranking["evaluation/pds.py"]
        PDS["pds_score × 3 distances<br/>cos · L1 · L2"]
    end

    subgraph Direction["evaluation/direction_metrics.py"]
        PD["pearson_delta"]
        PDT["pearson_delta_top20"]
        DC["delta_cosine"]
        MA["mae"]
    end

    subgraph DE["evaluation/de_metrics.py"]
        DO["de_overlap"]
        DS["de_lfc_spearman"]
        DA["direction_agreement"]
    end

    P --> EV
    R --> EV
    C --> EV
    D --> EV
    EV -->|PDS_cos, PDS_L1, PDS_L2| PDS
    EV -->|pearson_delta, delta_cosine, MAE| Direction
    EV -->|pearson_delta_top20| PDT
    EV -->|DE_overlap, DE_LFC_spearman,<br/>direction_agreement| DE
    EV --> OUT["dict with 10 keys"]
```

The `evaluation/` subpackage's `__init__.py` re-exports exactly the functions the adapter uses, so both import styles (`from pertresolve.metrics import evaluate_variant` or pulling individual metrics from `pertresolve.evaluation`) reach the same implementations.

Sources: [metrics.py](pertresolve/metrics.py#L8-L24), [__init__.py](pertresolve/evaluation/__init__.py#L1-L5)

## The Ten Output Keys at a Glance

The dictionary returned by `evaluate_variant` always contains exactly ten keys — no more, no fewer. Optional inputs do not remove keys; they fill them with fallback values instead, which keeps downstream result tables shape-stable. The table below is the complete contract.

| Key | Family | Underlying function | Range | Degenerate behavior |
|---|---|---|---|---|
| `PDS_cos` | Ranking | `pds_score(..., "cos")` | [0, 1] | Zero-vector prediction → 0.5 (chance); non-finite prediction → `ValueError` |
| `PDS_L1` | Ranking | `pds_score(..., "L1")` | [0, 1] | Same tie-aware rules as `PDS_cos` |
| `PDS_L2` | Ranking | `pds_score(..., "L2")` | [0, 1] | Same tie-aware rules as `PDS_cos` |
| `pearson_delta` | Direction | `pearson_delta` | [-1, 1] | Constant vector on either side → 0.0 |
| `pearson_delta_top20` | Direction | `pearson_delta_top20` | [-1, 1] | Falls back to `pearson_delta` value if no `top20_idx` given |
| `delta_cosine` | Direction | `delta_cosine` | [-1, 1] | Zero-norm on either side → 0.0 |
| `MAE` | Direction | `mae` | [0, ∞) | No special case — pure arithmetic |
| `DE_overlap` | DE fidelity | `de_overlap` | [0, 1] | `np.nan` when `real_t_stats`/`real_lfc` are absent |
| `DE_LFC_spearman` | DE fidelity | `de_lfc_spearman` | [-1, 1] | `np.nan` without DE inputs; 0.0 on constant inputs |
| `direction_agreement` | DE fidelity | `direction_agreement` | [0, 1] | `np.nan` without DE inputs |

Sources: [metrics.py](pertresolve/metrics.py#L46-L87), [direction_metrics.py](pertresolve/evaluation/direction_metrics.py#L1-L36), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L42-L94)

## The Call Signature, Parameter by Parameter

For a beginner, the trickiest part of the adapter is understanding that it takes **two kinds of target data**: the per-variant comparison target (`real_delta`) and the pool context (`all_real_deltas` + `candidate_variants`). The first is used by direction and DE metrics; the second is used only by PDS.

| Parameter | Type | Required | Feeds which metrics | Meaning |
|---|---|---|---|---|
| `pred_delta` | `np.ndarray (n_genes,)` | ✅ | All ten | Your model's predicted pseudobulk shift for the target variant |
| `real_delta` | `np.ndarray (n_genes,)` | ✅ | Direction metrics | The measured shift of the target variant itself |
| `target_variant` | `str` | ✅ | PDS only | Name of the variant being scored |
| `all_real_deltas` | `dict {variant: array}` | ✅ | PDS only | Measured deltas for every candidate in the pool |
| `candidate_variants` | `list of str` | ✅ | PDS only | The **full same-gene pool**, and it *must include `target_variant`* |
| `top20_idx` | `np.ndarray of int` | optional | `pearson_delta_top20` | Indices of top-20 highest-variance genes across *training* deltas (the SCALE convention) |
| `real_t_stats` | `np.ndarray` | optional | All three DE metrics | T-statistics from the variant-vs-reference DE test; used **only to select** the top-k gene set |
| `real_lfc` | `np.ndarray` | optional | `DE_LFC_spearman`, `direction_agreement` | Signed effect sizes (variant mean − reference mean on the input scale) |
| `de_top_k` | `int` | optional, default 50 | All three DE metrics | Size of the DEG set compared |

Two docstring notes deserve emphasis for correctness. First, `candidate_variants` being the full same-gene pool is what makes it a *paper-style PDS query*: the docstring explicitly allows the query variant to be held out from model fitting while its measured response still serves as the evaluation target — that is the benchmark's design, not leakage. Second, `real_t_stats` and `real_lfc` play different roles: t-statistics *select* genes, LFCs are the *effect-size target*; and `DE_LFC_spearman` is a rank-agreement metric, not a magnitude-calibration check.

Sources: [metrics.py](pertresolve/metrics.py#L25-L58)

> [!TIP]
> The most common integration mistake is passing a `candidate_variants` list that excludes the target variant or truncates the gene's pool. PDS measures rank against the *whole* sibling set — a filtered pool silently inflates the score because fewer candidates means an easier rank-1 win.

## Family 1: Ranking Metrics — Tie-Aware PDS

The three `PDS_*` keys come from `pds_score` in `evaluation/pds.py`. Conceptually, PDS asks: *when your prediction is compared by distance against the measured responses of every candidate variant, where does the true target land?* Rank 1 → PDS 1.0; chance → 0.5.

The implementation has three guard rails a beginner should know about:

1. **Non-finite predictions are rejected, not scored.** If `pred_delta` contains NaN or infinity, the function raises `ValueError`. The rationale in the docstring is precise: non-finite values make every distance comparison `False`, so instead of a silently wrong score you get a loud error — a model that cannot produce a finite prediction must be *reported* as such.
2. **A zero-vector prediction returns 0.5**, the chance value, rather than crashing. This is the "tie-aware" philosophy: the model said nothing, so it is scored as saying nothing.
3. **Ties take the average rank.** If several candidates are equidistant from the prediction (within `1e-12`), the target's rank is averaged across all tied positions before the score is mapped into [0, 1] via `1.0 - avg_rank / (n - 1)`.

```mermaid
flowchart TD
    A["pds_score(pred_delta, target, pool, dist)"] --> B{"all finite?"}
    B -- "No" --> X["raise ValueError"]
    B -- "Yes" --> C{"zero-norm prediction?"}
    C -- "Yes" --> Y["return 0.5 (chance)"]
    C -- "No" --> D["distance to every candidate"]
    D --> E["sort ascending by distance"]
    E --> F["find target's rank"]
    F --> G["average rank over all entries<br/>tied within 1e-12"]
    G --> H["1.0 - avg_rank / (n - 1)"]
```

Note that the distance functions themselves have one degenerate rule: `_cosine_dist` returns 1.0 (maximally far) if either vector has near-zero norm, while L1 and L2 need no special casing. Also be aware that `pds.py` contains a *second* public function, `residual_pds_score`, which scores PDS after subtracting a training-only shared gene mean — but **`evaluate_variant` does not call it**; the residual axis is a separate, additional evaluation (covered in [Residual PDS for Allele Specificity](15-residual-pds-for-allele-specificity)).

Sources: [pds.py](pertresolve/evaluation/pds.py#L1-L27), [pds.py](pertresolve/evaluation/pds.py#L79-L143)

## Family 2: Direction Metrics — Does the Prediction Point the Right Way?

The direction family in `evaluation/direction_metrics.py` is four small, dependency-free functions, each comparing `pred_delta` against `real_delta` element-wise across all genes:

- **`pearson_delta`** — plain Pearson correlation between prediction and measurement; returns 0.0 if either side is constant (std < 1e-12), so a flat prediction scores zero rather than crashing with NaN.
- **`pearson_delta_top20`** — the same correlation restricted to `top20_idx`, the top-20 highest-variance genes across training deltas; the docstring labels this the **SCALE metric**, i.e. the convention used by that prior benchmark.
- **`delta_cosine`** — cosine similarity, which ignores magnitude and measures pure orientation; zero-norm on either side returns 0.0.
- **`mae`** — mean absolute error; the only magnitude-sensitive metric in the whole set, and the only one whose optimum is 0 rather than 1.

The adapter wires these in an interesting order: `pearson_delta`, `delta_cosine`, and `MAE` always run, but `pearson_delta_top20` is conditional. If you don't pass `top20_idx`, the adapter fills the key with the full-gene `pearson_delta` value rather than NaN — a deliberate "graceful alias" so every row of a results table has all ten columns populated.

Sources: [direction_metrics.py](pertresolve/evaluation/direction_metrics.py#L1-L36), [metrics.py](pertresolve/metrics.py#L67-L75)

## Family 3: DE Fidelity Metrics — The t-stat/LFC Division of Labor

The DE family in `evaluation/de_metrics.py` evaluates whether the prediction recovers the *differentially expressed gene set*, their *effect-size ordering*, and their *signs*. All three functions are driven by the same top-k selection rule: take the `de_top_k` genes with the largest **`|real_t_stats|`**.

| Metric | Question answered | How it's computed |
|---|---|---|
| `DE_overlap` | "Did the model pick the same genes?" | Fraction of the real top-k DEG set also in the predicted top-k (by `\|pred_delta\|`) |
| `DE_LFC_spearman` | "Did the model order their effects correctly?" | Spearman correlation between `real_lfc` and `pred_delta` on the real top-k set |
| `direction_agreement` | "Did the model get the signs right?" | Fraction of the real top-k where `sign(real_lfc) == sign(pred_delta)` |

Two implementation details matter when feeding this family:

- **Where the DE statistics come from.** The module provides `compute_de_genes`, which runs a Welch t-test per gene between variant cells and WT cells (subsampled to ≤300 cells per group, requiring ≥5 cells per group). Its `lfc` output is the *variant mean minus reference mean on the input scale* — the docstring warns it is not a log-fold change unless your matrix is already logged.
- **Lazy scipy import.** The module imports `scipy.stats` inside the functions that need it, so the numpy-only metrics keep working in minimal installations; calling a scipy-dependent function without scipy fails at the call site with a clearer message than a failed package import.

Within the DE metrics, constant inputs also degrade gracefully: `de_lfc_spearman` returns 0.0 when either the real or predicted LFC vector has zero variance on the selected set. And as with `top20_idx`, the adapter fills the three DE keys with `np.nan` — not omits them — when `real_t_stats` or `real_lfc` are not supplied.

Sources: [de_metrics.py](pertresolve/evaluation/de_metrics.py#L1-L39), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L42-L94), [metrics.py](pertresolve/metrics.py#L77-L86)

## Calling It: A Working Example

The repository's own contract test is the smallest correct usage. Here a perfect prediction (the prediction *is* the measured delta) scores the maximum on every axis, using TP53 missense-style three-candidate pool:

```python
from pertresolve.metrics import evaluate_variant

real = {
    "R175H": np.array([1.0, -2.0, 0.5, 0.0]),
    "R273C": np.array([0.8, -1.5, 0.4, 0.1]),
    "R248W": np.array([-0.4, 0.3, 0.2, 0.2]),
}
result = evaluate_variant(
    pred_delta=real["R175H"],
    real_delta=real["R175H"],
    target_variant="R175H",
    all_real_deltas=real,
    candidate_variants=list(real),   # full pool, target included
)

assert result["PDS_cos"] == 1.0        # perfect rank-1 placement
assert result["pearson_delta"] == 1.0  # perfect direction alignment
```

Note what the test *doesn't* pass: no `top20_idx`, no `real_t_stats`, no `real_lfc`. The returned dictionary still has all ten keys — `pearson_delta_top20` aliases `pearson_delta`, and the three DE keys hold `np.nan`. This is the adapter's shape-stability guarantee in action, and it's why downstream CSV aggregation never has to handle missing columns.

Sources: [test_evaluation_contract.py](tests/test_evaluation_contract.py#L1-L24), [metrics.py](pertresolve/metrics.py#L59-L87)

## Where the Adapter Sits in the Repository

`evaluate_variant` is the library-level canonical scorer, but the repository keeps a deliberate second copy of the metric semantics inside the paper's production grid script. Understanding this two-layer arrangement prevents confusion when reading results tables:

```mermaid
graph LR
    subgraph Library["pertresolve package"]
        EV["metrics.evaluate_variant"]
        EV --> E["evaluation/<br/>pds · direction_metrics · de_metrics"]
    end

    subgraph PaperLayer["scripts/ (paper reproduction)"]
        RAS["run_all_splits.py<br/>score_variant (inline mirror)"]
        HAR["analysis/harness.py<br/>canonical pseudobulk + tie-aware PDS"]
    end

    subgraph Contracts["tests/"]
        TEC["test_evaluation_contract.py"]
    end

    TEC -->|regression-verifies| EV
    RAS -.->|"reimplements same 10-metric<br/>semantics for the grid"| E
    HAR -.->|"canonical objects: pseudobulk_deltas,<br/>canonical_pds_cos, split_vars"| RAS
```

The production script `scripts/run_all_splits.py` — the source of `results/results_v4_10metrics.csv` (20 methods × 5 splits × 4 genes × 10 metrics ≈ 10k rows) — carries an inline `score_variant` that reimplements the identical ten metrics, including the same tie-aware PDS rank averaging, the same zero-vector → 0.5 rule, and the same `NaN` fallbacks. Meanwhile, `scripts/analysis/harness.py` declares three canonical objects ("deliberately not reimplemented anywhere else"): the deterministic `pseudobulk_deltas` target, the tie-aware `canonical_pds_cos`, and `split_vars` read from the committed benchmark table — the last of which is what guarantees the pool fed to PDS cannot drift from the split design.

| Layer | Artifact | Role |
|---|---|---|
| Library adapter | `pertresolve/metrics.py::evaluate_variant` | Canonical single-query API, covered by contract tests |
| Concrete metrics | `pertresolve/evaluation/{pds,direction_metrics,de_metrics}.py` | Implementations shared by both layers |
| Production grid | `scripts/run_all_splits.py::score_variant` | Inline mirror with identical semantics, emits the paper's 10-metric table |
| Canonical objects | `scripts/analysis/harness.py` | Deterministic pseudobulk, tie-aware PDS, split definitions |
| Contract test | `tests/test_evaluation_contract.py` | Pins PDS=1.0 / Pearson=1.0 behavior for perfect predictions |

Sources: [run_all_splits.py](scripts/run_all_splits.py#L1-L18), [run_all_splits.py](scripts/run_all_splits.py#L109-L192), [harness.py](scripts/analysis/harness.py#L1-L31), [bench.py](pertresolve/bench.py#L20-L34)

> [!TIP]
> Because `score_variant` in `run_all_splits.py` is a hand mirror rather than an import of `evaluate_variant`, semantic drift between the two is a real risk when modifying metric behavior. The repository mitigates this with contract tests on the library side and committed canonical results on the script side — if you change any metric semantics, both layers and the pinned numbers in `results/` must move together (see [Canonical Results & Provenance](24-canonical-results-and-provenance)).

## Beginner Pitfall Checklist

Before integrating the adapter, walk this list — each item maps to a guard rail documented in the code itself:

1. **Always pass the full same-gene pool.** `candidate_variants` must include `target_variant`; filtering the pool makes rank-1 trivially easy and silently inflates PDS.
2. **Held-out from fitting ≠ held-out from scoring.** It is by design that the target's measured response enters the evaluator even when the variant was excluded from model training — the docstring calls this out explicitly so you don't "fix" it.
3. **Check finiteness before scoring.** NaN/inf predictions raise a `ValueError` in PDS rather than producing a score; treat this as a model-quality report, not a bug.
4. **Don't interpret `DE_LFC_spearman` as calibration.** It measures rank agreement on the t-stat-selected top-k set; magnitude accuracy belongs to `MAE`.
5. **Remember what `lfc` actually is.** `compute_de_genes` returns variant-mean − WT-mean on the *input* scale — it is a log-fold change only if your matrix was already logged.
6. **Expect ten keys always.** Missing optional inputs produce fallback values (alias or `np.nan`), never absent keys — so `pd.DataFrame([results])` won't lose columns across variants.

Sources: [metrics.py](pertresolve/metrics.py#L53-L58), [pds.py](pertresolve/evaluation/pds.py#L106-L124), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L14-L24)

## Where to Go Next

- To understand the headline ranking metric in full mathematical detail — including why 0.5 is chance and how ties interact with resampling — read [Perturbation Discrimination Score](14-perturbation-discrimination-score).
- For the allele-level residual variant of PDS (the shared-mean subtraction the adapter does *not* apply), see [Residual PDS for Allele Specificity](15-residual-pds-for-allele-specificity).
- For the direction and DE metrics in their graded-predictor context, continue to [Direction & Differential-Expression Metrics](16-direction-and-differential-expression-metrics).
- To see how the splits that define your `candidate_variants` pools are designed, move to [Benchmark Metadata & Split Design](18-benchmark-metadata-and-split-design).
- For a hands-on end-to-end run of prediction evaluation, follow [Prediction Evaluation Walkthrough](5-prediction-evaluation-walkthrough).