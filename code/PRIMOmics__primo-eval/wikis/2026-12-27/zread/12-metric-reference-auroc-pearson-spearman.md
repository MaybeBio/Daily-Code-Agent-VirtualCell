

This page is the authoritative reference for every scoring function that turns a PRIMO probe's predictions into a task score. The benchmark uses exactly three metric families — **AUROC** for classification targets, **Pearson correlation** for continuous clinical scores, and a **sample-wise Spearman** (in two centering variants) for perturbation response decoding. Each family has a precisely defined input contract, a deterministic tie-handling rule, and an explicit degenerate-case policy (raise, NaN, or zero). Understanding these contracts matters because the same functions run in two runtimes — the installable `primomics` package and the leaderboard Space — and their behavior is pinned by mirrored test suites. This page covers the metric definitions and their aggregation into category means; the protocols that *produce* the predictions (CV folds, transfer splits, leave-pair-out) are covered in [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol), [Cross-Validation Folds and Transfer Splits](9-cross-validation-folds-and-transfer-splits), and [Leave-Pair-Out Evaluation for Small Cohorts](10-leave-pair-out-evaluation-for-small-cohorts).

Sources: [metrics.py](src/primomics/metrics.py#L1-L5), [scoring.py](space/scoring.py#L1-L20)

## The Metric Registry at a Glance

Every task in the public task registry declares its metric by name — classification tasks declare `auroc`, regression tasks declare `pearson`, and perturbation tasks declare `centered_spearman`. The evaluation loop resolves these names through the `METRICS` registry, which maps exactly two names to their functions: `"auroc"` and `"pearson"` (`metrics.py` L100-103). The two Spearman variants deliberately live *outside* the registry because they are not generic metric names — they are computed by the dedicated perturbation scoring path, which calls them directly with an extra `training_mean` argument that the registry's two-argument signature cannot express. If a task declares an unknown metric name, `score_task` raises `EvaluatorError` before any computation begins (`evaluate.py` L619-620), and perturbation tasks are restricted to `{centered_spearman, residual_spearman}` by an explicit membership check (`evaluate.py` L610-615).

| Metric name | Function | Task type | `y_pred` shape | Constant-prediction behavior |
|---|---|---|---|---|
| `auroc` | `compute_auroc` | classification | `(n, n_classes)` probability matrix | ValueError if no mass on present classes |
| `pearson` | `compute_pearson` | regression | `(n,)` continuous vector | Returns NaN |
| `centered_spearman` | `compute_target_centered_sample_spearman` | perturbation | `(n_test, n_genes)` response matrix | Degenerate fold → `SubmissionError` |
| `residual_spearman` | `compute_residual_sample_spearman` | perturbation (default) | `(n_test, n_genes)` response matrix | Degenerate fold → `SubmissionError` |

Sources: [metrics.py](src/primomics/metrics.py#L100-L103), [evaluate.py](src/primomics/evaluate.py#L602-L620), [public_tasks.yaml](src/primomics/public_tasks.yaml#L2-L15), [public_tasks.yaml](src/primomics/public_tasks.yaml#L93-L101)

The dispatch flow from task declaration to leaderboard number is a straight line, with the metric chosen once and applied uniformly across every evaluation scheme:

```mermaid
flowchart TD
    A["Task registry entry<br/>metric: auroc / pearson / centered_spearman"] --> B{"score_task dispatch"}
    B -- "task_type == perturbation" --> C["Perturbation path<br/>centered or residual Spearman per fold"]
    B -- "metric in METRICS" --> D{"Evaluation scheme"}
    D -- "split column present" --> E["One transfer score<br/>METRICS&#91;metric&#93;(y_test, preds)"]
    D -- "binary auroc, < 30 subjects" --> F["Leave-pair-out<br/>ranked-pair fraction (= AUROC)"]
    D -- "otherwise" --> G["Repeated CV<br/>mean of per-fold METRICS&#91;metric&#93;"]
    C --> H["TaskScore<br/>score, repeat_scores"]
    E --> H
    F --> H
    G --> H
    H --> I["category_means<br/>plain mean within one metric"]
    I --> J["Board columns + sort_key"]
```

Sources: [evaluate.py](src/primomics/evaluate.py#L602-L664), [metrics.py](src/primomics/metrics.py#L106-L117)

## Prediction Contracts: What Each Metric Consumes

The metrics are only correct if the predictions they receive have the right shape, and that shape is produced by the fixed linear probe. For classification, `fit_predict` returns an `(n, n_classes)` matrix of probabilities whose **column order follows the `classes` array passed in** — it constructs the output by looking up each class's index in the fitted classifier's `classes_` mapping, so column *j* always belongs to `classes[j]` regardless of what sklearn's internal label ordering did (`probe.py` L156-163). This alignment is what makes the `classes` argument meaningful downstream. For regression, ridge returns an `(n,)` continuous vector, and for perturbation tasks the multi-output ridge returns an `(n_test, n_selected_genes)` response matrix. Notably, the probe's own inner penalty search already optimizes the outer metric — it selects `roc_auc` scoring for binary problems and `roc_auc_ovr_weighted` for multiclass, matching the outer metric's averaging scheme exactly (`probe.py` L145).

Sources: [probe.py](src/primomics/probe.py#L127-L163), [probe.py](src/primomics/probe.py#L142-L145)

## AUROC: Ranking Quality for Classification

The AUROC implementation is the most intricate of the three because it must survive a structural hazard of transfer evaluation: **a test cohort that does not contain every class the task defines**. When a transfer split's test side happens to hold, say, classes 0 and 2 but not 1, sklearn's `roc_auc_score` would refuse the input on a sum-to-one check, or worse, silently misalign columns if you passed the full probability matrix. The implementation resolves this in three steps: it computes a boolean mask of which task classes are actually present in `y_true`, drops the columns of absent classes, and renormalizes each row over the surviving columns so they sum to one again (`metrics.py` L26-34). The score therefore never reads a column belonging to another class — a property pinned by a test showing that reversing the three-column probability matrix drops the score from exactly 1.0 to exactly 0.0 (`test_metrics.py` L20-28). If a sample carries zero probability on *every* present class, renormalization would divide by zero, so the function raises a `ValueError` ("no probability on any class present in `y_true`"), which the evaluator's calling paths translate into a `SubmissionError` attributable to the submitter (`metrics.py` L30-33, `evaluate.py` L252-257).

> [!TIP]
> The absent-class renormalization is load-bearing for transfer splits, not defensive styling: without it, sklearn raises on the sum-to-one check for any cohort missing a class, which would make a large fraction of transfer tasks unscorable. The zero-column-then-renormalize strategy is what lets a 3-class task score a 2-class test cohort.

For the aggregation level, AUROC uses two regimes. With exactly two present classes it reduces to the classic binary form — `roc_auc_score(y_true, scores[:, 1])`, i.e., the probability of the positive class (`metrics.py` L36-37). With three or more present classes it uses one-vs-rest with **support-weighted averaging** over the kept labels: each class's per-class AUROC contributes in proportion to its sample count (`metrics.py` L38-42). The weighting is pinned numerically: a test where two classes are ranked perfectly and the third is a coin flip yields (2 + 1 + 0.5) / 4 = 0.875, not the unweighted 0.833 (`test_metrics.py` L95-101). Finally, there is a third computational path that never touches sklearn at all: for binary tasks with fewer than 30 subjects, the leave-pair-out evaluator computes the mathematically equivalent quantity — the fraction of positive-negative sample pairs ranked correctly, counting ties as half a correct pair (`evaluate.py` L351-356). This is the probabilistic definition of AUROC computed combinatorially, one held-out subject pair at a time; the protocol details belong to [Leave-Pair-Out Evaluation for Small Cohorts](10-leave-pair-out-evaluation-for-small-cohorts).

Sources: [metrics.py](src/primomics/metrics.py#L15-L42), [test_metrics.py](tests/test_metrics.py#L20-L49), [test_metrics.py](tests/test_metrics.py#L95-L101), [evaluate.py](src/primomics/evaluate.py#L330-L356)

## Pearson: Linear Calibration for Clinical Scores

Pearson is deliberately the plainest metric in the benchmark: `np.corrcoef(y_pred, y_true)[0, 1]`, the ordinary linear correlation between the predicted and true continuous values (`metrics.py` L45-51). Its edge-case policy is symmetric and strict: if either side has zero standard deviation — a constant prediction *or* a constant target — the function returns `NaN` rather than 0 (`metrics.py` L49-50). A constant embedding therefore does not coast through clinical-score tasks at chance; it produces a non-finite score that the outcome classifier explicitly rejects as "degenerate score (constant predictions)" (`evaluate.py` L742-748). Because Pearson is undefined, not zero, the submitter gets an `invalid` task outcome instead of a misleading mid-table number.

The distinction from rank-based correlation is pinned by a known-value test: predicting `[10, 3, 2, 1]` against truth `[1, 2, 3, 4]` scores −14/√250 ≈ −0.885 under Pearson, whereas Spearman would award the perfect −1.0 because the prediction is a monotone decreasing transform (`test_metrics.py` L81-84). This is the intended behavior — clinical scores are calibrated quantities, so a model that preserves order but distorts magnitude is genuinely penalized. Under repeated cross-validation, per-fold Pearson values are averaged; any non-finite fold value fails the whole scoring with a `SubmissionError` ("a CV fold produced a non-finite score"), so NaN never propagates silently into a task score through the CV path (`evaluate.py` L258-259).

Sources: [metrics.py](src/primomics/metrics.py#L45-L51), [test_metrics.py](tests/test_metrics.py#L52-L84), [evaluate.py](src/primomics/evaluate.py#L742-L748)

## Sample-Wise Spearman: Perturbation Response Beyond the Mean

Perturbation tasks flip the geometry of scoring: instead of one score per task, each held-out sample contributes a full **gene-vector** — the predicted response across 600 top differentially-expressed genes — and the metric asks how well each row's *rank profile* matches the truth's. The rank transform itself is hand-rolled for determinism: `_average_ranks` performs a stable sort and assigns tied values their average one-based rank (two tied values at positions 3–4 both receive rank 2.5), so results are reproducible across platforms regardless of sort-stability guarantees in underlying libraries (`metrics.py` L54-69). Each row's Spearman is then computed as Pearson on the rank vectors, and **degenerate rows score exactly 0.0** rather than NaN — a policy chosen so one flat prediction row cannot poison the whole fold's mean (`metrics.py` L72-78). Tie handling is not cosmetic: a test with one tied pair confirms the score is 3/√10, not the tie-naive 1.0 (`test_metrics.py` L87-92).

The two public variants differ only in what mean they subtract before ranking, and both exist to neutralize the same failure mode from opposite directions:

| Variant | Subtracts from truth and prediction | Failure mode neutralized | Pinned by |
|---|---|---|---|
| `residual_spearman` | The training-fold mean response, per gene | Copying the average perturbation effect scores 0.0, not 1.0 | Predicting the training mean yields exactly 0.0 (`test_metrics.py` L58-68) |
| `centered_spearman` | The target-cohort gene mean (axis 0), per side | A shared "human response" direction, and any fixed per-gene offset, costs nothing | A constant shared prediction scores 0.0; a truth plus fixed gene bias scores 1.0 (`test_metrics.py` L71-78, L104-108) |

At the fold level, both variants get two safety rails: the per-fold correlation is rejected outright as a `SubmissionError` if it is non-finite, and otherwise clipped into [−1, 1] before entering the repeat mean (`evaluate.py` L475-484). The public benchmark's perturbation tasks use `centered_spearman` (see task `t047` in the registry), and `residual_spearman` remains the default when a task omits the field (`public_tasks.yaml` L93-L101, `evaluate.py` L595). The leakage-safe protocol that selects the 600 genes and fits the response decoder is documented in [Perturbation Response Decoding](11-perturbation-response-decoding).

> [!TIP]
> The "which mean is subtracted" question is the entire difference between the two Spearman variants: residual centering removes the *train-side* mean so a model cannot win by echoing average effects, while target centering removes the *test-side* mean so a model cannot win by reproducing a cohort-level response direction shared by all samples.

Sources: [metrics.py](src/primomics/metrics.py#L54-L97), [test_metrics.py](tests/test_metrics.py#L58-L108), [evaluate.py](src/primomics/evaluate.py#L452-L484), [public_tasks.yaml](src/primomics/public_tasks.yaml#L93-L101)

## Aggregation Policy: One Metric per Category, Never Mixed

The path from `TaskScore` to a leaderboard number is governed by one invariant: **a category uses a single metric, so its aggregate is a plain mean of that metric — never a mix of AUROC, Pearson, and Spearman**. `category_means` groups scores by category, drops non-finite (degenerate) task scores from the mean while still counting them in `n_tasks`, and returns `{category: {metric, mean, n_tasks}}` (`metrics.py` L120-139). This is why the invariant is safe: the registry and task declarations guarantee, for example, that every `treatment_outcome` task is AUROC and every `clinical_scores` task is Pearson, so averaging within a category never mixes units (`public_tasks.yaml` L2-L58). The mirrored test suite pins the degenerate-drop semantics: a NaN Pearson task is excluded from the mean but reported in `n_tasks`, and an all-NaN category yields a NaN mean rather than crashing (`test_metrics.py` L131-L143).

```mermaid
flowchart LR
    subgraph "Metric layer (one per task)"
        A1["treatment_outcome<br/>auroc: 0.8, 0.6"]
        A2["clinical_scores<br/>pearson: 0.4, NaN→dropped"]
        A3["endotype<br/>auroc: 0.7"]
    end
    A1 --> B["category_means<br/>plain mean within ONE metric"]
    A2 --> B
    A3 --> B
    B --> C1["Board column<br/>treatment_outcome = 0.70"]
    B --> C2["Board column<br/>clinical_scores = 0.40"]
    B --> C3["Board column<br/>endotype = 0.70"]
    C1 & C2 & C3 --> D["sort_key<br/>mean of per-category means<br/>(the ONLY cross-metric average)"]
```

There is exactly one place where metrics from different categories touch: `sort_key`, the leaderboard ordering key, computes the mean of the per-category means. The Space-side implementation documents this as a deliberate compromise for producing a single order — it is rendered as a cross-metric `Mean` column so nobody mistakes it for a metric in its own right, while the per-category columns remain the numbers to compare on (`scoring.py` L7-L17, L157-171). Its degenerate-case policy is worth internalizing: an entry with *nothing finite* sorts last at `−inf`, not at zero, because a constant embedding scores NaN on every Pearson task and ranking "no score" above "a genuinely bad score" would be wrong (`scoring.py` L165-171). How these columns compose into boards is covered in [Board Composition and Coverage Rules](14-board-composition-and-coverage-rules), and the Elo-style ranking built on top of them in [Bradley-Terry Elo Ranking](13-bradley-terry-elo-ranking).

Sources: [metrics.py](src/primomics/metrics.py#L120-L139), [test_metrics.py](tests/test_metrics.py#L115-L147), [scoring.py](space/scoring.py#L157-L171)

## Failure Semantics: Raise, NaN, or Zero

Because the three families come from different statistical traditions, their degenerate-case policies differ — and each difference maps to a distinct downstream consequence. The table below is the complete decision surface for "what happens when the metric receives something degenerate":

| Condition | AUROC | Pearson | Sample-wise Spearman |
|---|---|---|---|
| Constant prediction | ValueError → `SubmissionError` (fold not scoreable) | NaN → task marked `invalid` | Degenerate rows score 0.0 inside the mean; fully degenerate fold → `SubmissionError` |
| Missing class in test cohort | Absent columns dropped, rows renormalized — scores normally | N/A (regression) | N/A |
| No probability mass on present classes | ValueError → `SubmissionError` | N/A | N/A |
| Tied values | Counted as half-correct pairs (leave-pair-out) | Ordinary linear behavior | Average rank 2.5-style, deterministic |
| Any non-finite per-fold value | Fails repeat with `SubmissionError` | Fails repeat with `SubmissionError` | Fold clipped to [−1, 1] or rejected if non-finite |

The design intent is visible in the error routing: metric-level `ValueError`s raised inside fold scoring and transfer scoring are caught and re-raised as `SubmissionError`, assigning blame to the submitter, while degenerate Pearson results flow into the outcome classifier as an `invalid` task outcome with the reason "degenerate score (constant predictions)" (`evaluate.py` L252-257, L637-640, L742-748). The error taxonomy itself — who caused which failure and what exit code results — is the subject of [Error Taxonomy and Exit Codes](23-error-taxonomy-and-exit-codes).

Sources: [evaluate.py](src/primomics/evaluate.py#L252-L259), [evaluate.py](src/primomics/evaluate.py#L637-L648), [evaluate.py](src/primomics/evaluate.py#L742-L748), [metrics.py](src/primomics/metrics.py#L26-L51)

## One Implementation, Two Runtimes: Package and Space Parity

Everything documented above exists twice by design: once in `src/primomics/metrics.py` for the installable package, and once in `space/scoring.py` for the leaderboard Space, which imports only `scoring.py`, `versions.py`, and its pinned requirements so it runs unchanged inside a public Hugging Face Space (`evaluator.py` L21-L23, L45-51). The two copies are not merely similar — `compute_auroc`, `compute_pearson`, `_average_ranks`, `_mean_sample_spearman`, both Spearman variants, `METRICS`, `TaskScore`, and `category_means` are line-for-line identical, and the Space even carries the extra `sort_key` function as the single cross-metric aggregation point (`scoring.py` L30-L154, L157-L171). Parity is enforced socially and mechanically: `space_tests/test_scoring.py` mirrors the package's `tests/test_metrics.py` case-for-case, including the exact-value AUROC column-reversal test and the Pearson known-value test, so any behavioral drift between runtimes breaks a test in at least one of the two suites (`space_tests/test_scoring.py` L20-L80). The broader rationale for this duplication-and-parity strategy is covered in [Package and Space Code Split](7-package-and-space-code-split) and [Code Parity Between Package and Space](25-code-parity-between-package-and-space).

Sources: [scoring.py](space/scoring.py#L30-L171), [evaluator.py](space/evaluator.py#L21-L51), [space_tests/test_scoring.py](space_tests/test_scoring.py#L20-L80)

## Where to Go Next

To see these metrics in their full protocol context, read the pages that produce their inputs in order: [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol) explains how the probability and ridge predictions are generated, [Cross-Validation Folds and Transfer Splits](9-cross-validation-folds-and-transfer-splits) explains the fold structures the per-fold metric calls run inside, and [Perturbation Response Decoding](11-perturbation-response-decoding) explains the leakage-safe gene selection that precedes the Spearman calls. Downstream of scoring, [Bradley-Terry Elo Ranking](13-bradley-terry-elo-ranking) covers how the per-category means feed the pairwise ranking model, and [Board Composition and Coverage Rules](14-board-composition-and-coverage-rules) explains how category columns compose into public boards.
