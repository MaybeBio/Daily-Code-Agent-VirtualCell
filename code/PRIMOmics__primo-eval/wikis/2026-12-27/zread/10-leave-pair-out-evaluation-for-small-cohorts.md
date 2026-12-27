

This page explains how the PRIMO evaluator scores **binary AUROC tasks whose cohorts are too small for stable fold-wise cross-validation**. It covers the exact eligibility gate, the pair-holding-out mechanics, the pooled ranking statistic that replaces per-fold AUROC, the leakage guards inherited from the fixed probe protocol, the execution and cost model, and how the result flows into the standard `TaskScore` schema. The logic lives twice — once in the installable package and once in the leaderboard Space — under a verified parity contract.

## Why Small Cohorts Break Fold-Based CV

The default protocol for non-transfer tasks is repeated, subject-grouped CV over frozen fold columns: fit on all folds except one, predict the held-out fold, compute the metric per fold, and average. This works only when each fold is scoreable, and the evaluator enforces that strictly — a fold holding a single label value is treated as a defect in *our* folds and raises an `EvaluatorError` rather than silently skewing the mean ([evaluate.py](src/primomics/evaluate.py#L236-L241)).

With fewer than 30 subjects, this contract becomes fragile. A binary cohort of, say, 12 subjects split across folds inevitably produces folds where one class is absent, or folds so small that a fold-level AUROC is a high-variance statistic built on a handful of subjects. The design answer is to stop averaging over folds entirely and instead extract one maximal amount of information per subject: hold out **pairs of subjects** and measure how well the trained probe orders their samples against each other. The threshold is a single constant, `MIN_CV_SUBJECTS = 30`, alongside the parallelism knobs at module top ([evaluate.py](src/primomics/evaluate.py#L61-L63)):

| Constant | Value | Role |
|---|---|---|
| `MIN_CV_SUBJECTS` | 30 | Cohorts below this are eligible for leave-pair-out |
| `OUTER_CV_JOBS` | `min(10, cpu_count())` | Worker ceiling for pair-level parallel fits |
| `OUTER_PARALLEL_MIN_SAMPLES` | 30 | Sample-count gate for outer parallelism (perturbation path) |
| `LOGREG_TOL`, `RANDOM_STATE` | `1e-3`, `0` | Determinism of the underlying logistic probe |

Sources: [evaluate.py](src/primomics/evaluate.py#L1-L8), [evaluate.py](src/primomics/evaluate.py#L61-L63), [evaluate.py](src/primomics/evaluate.py#L236-L241)

## The Eligibility Gate

Leave-pair-out is **never configured in the task manifest** — it is inferred. Every task in `public_tasks.yaml` declares only `task_type`, `metric`, and category metadata; there is no `evaluation: leave-pair-out` field ([public_tasks.yaml](src/primomics/public_tasks.yaml#L9-L15)). The decision happens inside `score_task`, after the transfer-split branch, in a strict precedence order: a `split` column wins, then the leave-pair-out gate, then repeated CV ([evaluate.py](src/primomics/evaluate.py#L628-L654)).

The gate, `_uses_leave_pair_out`, requires **all four** conditions ([evaluate.py](src/primomics/evaluate.py#L330-L340)):

| # | Condition | Code check | Rationale |
|---|---|---|---|
| 1 | AUROC metric | `metric == "auroc"` | LPO's pooled ranking statistic is an AUROC, so the substitution is exact only for this metric |
| 2 | Binary task | `len(np.unique(y)) == 2` | Pair ordering is defined for two classes only |
| 3 | Small cohort | `len(np.unique(groups)) < 30` | The instability threshold, counted in **subjects**, not samples |
| 4 | Unpaired labels | `Series(y).groupby(groups).nunique().max() == 1` | Subjects carrying both labels (paired designs) stay on CV |

Condition 4 is the subtle one, documented directly on the gate: *"Paired tasks, where a subject carries both labels, stay on CV"* ([evaluate.py](src/primomics/evaluate.py#L330-L340)). In a paired design each subject contributes samples under both labels, so holding out one positive and one negative subject would not leave the training side label-pure in the same sense, and fold-based scoring remains appropriate. Subject identity comes from the normalized `subject_id` column, validated up front for missing or empty values ([evaluate.py](src/primomics/evaluate.py#L145-L154)).

```mermaid
flowchart TD
    A[score_task: binary classification task] --> B{split column in labels?}
    B -- yes --> T[Transfer split: fit on train cohort, score test cohort]
    B -- no --> C{auroc metric AND 2 classes AND subjects < 30 AND one label per subject}
    C -- all true --> L[Leave-pair-out over subject pairs]
    C -- any false --> R[Repeated subject-grouped CV over frozen fold columns]
    T --> S[TaskScore]
    L --> S
    R --> S
```

Sources: [evaluate.py](src/primomics/evaluate.py#L602-L664), [evaluate.py](src/primomics/evaluate.py#L628-L654), [evaluate.py](src/primomics/evaluate.py#L330-L340), [public_tasks.yaml](src/primomics/public_tasks.yaml#L9-L15)

## Mechanics of the Leave-Pair-Out Loop

The implementation is three small functions with a strict division of labor.

**Step 1 — collapse to subject labels.** `_subject_labels` reduces the sample-level label vector to one label per subject via a groupby, and raises an `EvaluatorError` if any subject carries more than one label — a defensive recheck of gate condition 4 inside the LPO path itself ([evaluate.py](src/primomics/evaluate.py#L343-L348)).

**Step 2 — enumerate ordered subject pairs.** Using `itertools.product`, the code builds every (positive subject, negative subject) combination, where "positive" means the subject's label equals `classes[1]` (the second, i.e., larger class value from `np.unique`) ([evaluate.py](src/primomics/evaluate.py#L389-L395)). A cohort with 5 positive and 7 negative subjects yields 35 fits — the count grows multiplicatively, which is precisely why the protocol is confined to sub-30-subject cohorts.

**Step 3 — fit without the pair, rank its samples.** For each pair, `_pair_ranks` builds a boolean mask covering **both** held-out subjects with `np.isin(groups, [positive, negative])`, calls the shared `fit_predict("classification", ...)` on the remaining samples with `inner_cv_jobs=1` (the caller is already an outer worker), and takes column 1 of the returned probability matrix — the positive-class probability ([evaluate.py](src/primomics/evaluate.py#L359-L378)).

**Step 4 — count ordered sample pairs.** `_ranked_pairs` computes a Mann-Whitney U statistic per held-out pair: the number of (positive sample, negative sample) combinations whose score gaps are positive, with **ties counted as half credit**, pooled across the held-out samples ([evaluate.py](src/primomics/evaluate.py#L351-L356)). Non-finite fit outputs raise a `SubmissionError` — attributed to the submitter's embeddings, not the evaluator.

**Step 5 — pool into one number.** The final score is the global fraction `sum(correct) / sum(total)` across all subject pairs, not a mean of per-pair fractions. Larger held-out pairs therefore contribute proportionally more to the statistic, and no fold-mean approximation is involved ([evaluate.py](src/primomics/evaluate.py#L404-L406)).

```mermaid
flowchart TD
    A[labels.csv + aligned embedding matrix] --> B["_subject_labels: one label per subject"]
    B --> C["itertools.product: all (positive, negative) subject pairs"]
    C --> D["For each pair: hold out BOTH subjects"]
    D --> E["fit_predict on remaining subjects<br/>LogisticRegressionCV, inner StratifiedGroupKFold"]
    E --> F["Score held-out samples: positive-class probability"]
    F --> G["_ranked_pairs: Mann-Whitney U count, ties = 0.5"]
    G --> H{"More pairs?"}
    H -- yes --> D
    H -- no --> I["score = Σ correct / Σ total sample pairs"]
```

> [!TIP]
> The pooled fraction `Σ correct / Σ total` is exactly the AUROC you would obtain by concatenating every held-out pair's predictions and truth labels into one set and calling a standard AUROC on it. That equivalence — AUROC ≡ probability a random positive ranks above a random negative — is why the LPO score can drop into the same `metric == "auroc"` slot in `TaskScore` as a CV-scored task without any downstream reinterpretation.

Sources: [evaluate.py](src/primomics/evaluate.py#L343-L348), [evaluate.py](src/primomics/evaluate.py#L351-L356), [evaluate.py](src/primomics/evaluate.py#L359-L378), [evaluate.py](src/primomics/evaluate.py#L381-L406), [metrics.py](src/primomics/metrics.py#L15-L42)

## Leakage Guards and Inner-CV Continuity

Leave-pair-out inherits its leakage discipline from the [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol) rather than introducing its own. Three properties matter.

**Subject-grouped inner penalty search.** The probe is the same everywhere: standardize, then `LogisticRegressionCV` over 13 log-spaced `C` values, scored by `roc_auc`, with the inner split produced by `StratifiedGroupKFold` over **subjects** and fixed at `RANDOM_STATE = 0` ([probe.py](src/primomics/probe.py#L14-L21), [probe.py](src/primomics/probe.py#L100-L124)). The LPO docstring makes the continuity explicit: *"The probe is fit on every other subject, with its inner penalty search grouped by subject as in CV"* ([evaluate.py](src/primomics/evaluate.py#L381-L388)). Subject groups are threaded into every `fit_predict` call in `_pair_ranks`, so a subject's samples never sit on both sides of an inner hyperparameter split, even though the outer split is now a subject pair.

**Per-class subject support.** With only ~28 subjects available for training after holding out a pair, the inner splitter shrinks `n_splits` to `min(INNER_CV, per-class subject support)` and raises if fewer than two subjects per class remain ([probe.py](src/primomics/probe.py#L104-L110)). Degenerate pair hold-outs therefore fail loudly as an evaluator-side error instead of producing an ill-folded fit.

**Single evaluation assignment.** `load_labels` requires exactly one of *fold columns* or a *transfer split* in `labels.csv` ([evaluate.py](src/primomics/evaluate.py#L105-L125)). An LPO-scored task still carries frozen fold columns — they satisfy the schema and are used by the CV branch — but the LPO branch ignores them entirely; its resampling structure is derived from `subject_id` and `label` at scoring time.

Sources: [probe.py](src/primomics/probe.py#L14-L21), [probe.py](src/primomics/probe.py#L100-L124), [probe.py](src/primomics/probe.py#L127-L163), [evaluate.py](src/primomics/evaluate.py#L381-L388), [evaluate.py](src/primomics/evaluate.py#L105-L125)

## Result Shape, Error Taxonomy, and Downstream Semantics

The LPO branch writes `repeat_scores = (score,)` — a **single-element tuple** — whereas repeated CV writes one score per fold-column repeat and averages them ([evaluate.py](src/primomics/evaluate.py#L643-L644), [evaluate.py](src/primomics/evaluate.py#L646-L654)). Both land in the same frozen `TaskScore` dataclass (`score`, `n_samples`, `repeat_scores`, `diagnostics`), so every consumer of a task result — category means, leaderboard rows, rescore tooling — handles LPO tasks through the identical schema ([metrics.py](src/primomics/metrics.py#L106-L117)). For LPO, `n_samples` is the full labelled sample count of the task, matching the CV branch's convention.

Failure attribution follows the repository's [Error Taxonomy and Exit Codes](23-error-taxonomy-and-exit-codes) split, and `_task_outcome` maps it to per-task outcomes: a non-finite LPO fit score raises `SubmissionError`, which becomes a task outcome of `invalid` charged to the submitter; a degenerate final score (`"degenerate score (constant predictions)"`) is likewise `invalid`; anything on the evaluator's side, such as a subject carrying multiple labels, raises `EvaluatorError` and is never recorded against the submission ([evaluate.py](src/primomics/evaluate.py#L705-L749)). Once scored, an LPO task participates in per-category native-metric means exactly like any AUROC task — the aggregation in `category_means` filters only on finiteness and never needs to know which protocol produced the number ([metrics.py](src/primomics/metrics.py#L120-L139)).

Sources: [evaluate.py](src/primomics/evaluate.py#L643-L654), [metrics.py](src/primomics/metrics.py#L106-L139), [evaluate.py](src/primomics/evaluate.py#L705-L749)

## Execution and Cost Model

The loop is embarrassingly parallel over subject pairs, and the code exploits that. `workers = min(OUTER_CV_JOBS, len(pairs))` with `OUTER_CV_JOBS = min(10, cpu_count())`; when more than one worker is available, pairs are dispatched through joblib's `loky` backend under `parallel_backend("loky", inner_max_num_threads=1)`, with the sequential in-process path taken otherwise ([evaluate.py](src/primomics/evaluate.py#L396-L403)). The `inner_max_num_threads=1` cap and `inner_cv_jobs=1` in `_pair_ranks` together prevent nested parallelism — one BLAS/OpenMP thread per outer worker, so ten pair-level workers do not multiply into hundreds of contending threads.

The cost is the multiplicative pair count times the inner hyperparameter search: `n_positive × n_negative` fits, each a `LogisticRegressionCV` over 13 candidate `C` values × up to 5 inner grouped folds on `N − 2` subjects. Determinism holds end-to-end: the probe's solver settings, tolerance, and seed are fixed constants, and the fold columns are not consulted, so re-scoring the same submission yields the same pooled fraction. LPO tasks are also excluded from the repeated-CV *variance* story — there is one deterministic score, not a spread across repeats, which is why `repeat_scores` is length one.

Sources: [evaluate.py](src/primomics/evaluate.py#L396-L403), [evaluate.py](src/primomics/evaluate.py#L359-L378), [probe.py](src/primomics/probe.py#L14-L21)

## Package–Space Parity

The leaderboard Space re-implements this logic verbatim rather than importing the package, because the Space must run inside a sandboxed Gradio environment with only the pinned `requirements.txt` dependencies ([evaluator.py](space/evaluator.py#L7-L8), and see [Package and Space Code Split](7-package-and-space-code-split)). The Space's `evaluator.py` carries the identical `MIN_CV_SUBJECTS = 30` constant, the same `OUTER_CV_JOBS` formula, and the same gate/loop structure — its module docstring states the same rule: *"Binary tasks with fewer than 30 subjects use leave-pair-out over subject pairs instead"* ([evaluator.py](space/evaluator.py#L92-L98)). The probe chain (`fit_predict` → `LogisticRegressionCV` with `StratifiedGroupKFold`, `_ridge_predict` with the spectral grouped-CV alpha search) is line-for-line equivalent, so package-side local scores and leaderboard scores are computed by the same numerical procedure ([evaluator.py](space/evaluator.py#L683-L719), [evaluator.py](space/evaluator.py#L722-L755)).

Critically, LPO's threshold is part of the **checkpoint identity**. The Space persists per-task scoring results keyed by a fingerprint that hashes the protocol constants — including `"min_cv_subjects": MIN_CV_SUBJECTS` — together with the submission file digest and the `CHECKPOINT_PROTOCOL` string ([evaluator.py](space/evaluator.py#L164-L195)). Changing the small-cohort cutoff would silently invalidate every cached task result rather than serve stale scores under a new protocol. This is the mechanism that keeps the [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning) consistent when methodology constants evolve.

> [!TIP]
> When auditing parity between `src/primomics/evaluate.py` and `space/evaluator.py`, the fastest invariant to check is constant equality plus the checkpoint fingerprint field list. Any protocol-affecting change (thresholds, `Cs`, `INNER_CV`, `tol`) that appears in one copy but not the fingerprint of the other indicates a stale-cache bug, not merely a code divergence.

Sources: [evaluator.py](space/evaluator.py#L7-L8), [evaluator.py](space/evaluator.py#L92-L98), [evaluator.py](space/evaluator.py#L164-L195), [evaluator.py](space/evaluator.py#L683-L719), [evaluator.py](space/evaluator.py#L722-L755)

## Placing LPO Among the Benchmark Protocols

Leave-pair-out is the third leg of a three-way protocol dispatch, each leg solving a different data-shape problem:

| Dimension | Repeated subject-grouped CV | **Leave-pair-out (this page)** | Transfer split |
|---|---|---|---|
| Trigger | Default (no `split` column, gate fails) | Binary AUROC, < 30 unpaired subjects | `split` column present |
| Resampling unit | Frozen fold columns, repeated | (positive, negative) subject pairs | Fixed train/test cohorts |
| Train side | All folds except held-out | All subjects except the pair | Train cohort |
| Score aggregation | Mean of per-fold metrics per repeat; mean over repeats | Pooled Mann-Whitney fraction over all held-out pairs | Single metric on the test cohort |
| `repeat_scores` shape | One entry per repeat | One entry (deterministic) | One entry |
| Metric computed | Any task metric | AUROC-equivalent ranking statistic | Any task metric |
| Manifest visibility | Fold columns in `labels.csv` | Implicit — never in `public_tasks.yaml` | `split` column in `labels.csv` |

The empirical stakes are visible in the task catalog: a substantial share of the 20 public tasks are binary AUROC tasks across oncology, immunology, and infectious-disease datasets ([public_tasks.yaml](src/primomics/public_tasks.yaml#L9-L43)), and any of them whose private `labels.csv` carries fewer than 30 subjects with one label each flips to LPO at scoring time with no submitter-facing configuration change. Submissions are unaffected — the format and validation contract is protocol-agnostic ([Submission Format and Validation Checks](17-submission-format-and-validation-checks)).

```mermaid
flowchart LR
    subgraph Benchmark Methodology
        P8["Fixed Linear Probe<br/>(shared learner)"] --> P9["CV Folds & Transfer Splits<br/>(resampling backbone)"]
        P9 --> P10["Leave-Pair-Out<br/>(small-cohort override)"]
        P8 --> P11["Perturbation Response Decoding<br/>(matrix targets)"]
    end
    P9 --> M12["Metric Reference<br/>AUROC / Pearson / Spearman"]
    P10 -- "pooled U statistic ≡ AUROC" --> M12
    P10 --> R21["Results Ledger<br/>checkpoint fingerprint includes MIN_CV_SUBJECTS"]
```

Suggested reading path: understand the shared learner first in [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol), then the fold/transfer backbone it overrides in [Cross-Validation Folds and Transfer Splits](9-cross-validation-folds-and-transfer-splits), then the metric semantics of the pooled statistic in [Metric Reference: AUROC, Pearson, Spearman](12-metric-reference-auroc-pearson-spearman). For the other protocol specialization, continue to [Perturbation Response Decoding](11-perturbation-response-decoding); for how threshold changes propagate into board history, see [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning).
