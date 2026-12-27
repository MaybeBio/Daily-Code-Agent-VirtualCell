

Every task in PRIMO is scored with the **same estimator**: a linear probe fitted on a submission's embeddings. Nothing about the probe is tuned per model, per dataset, or per task — the grids, the fold structure, and the random seed are frozen constants of the benchmark. This page explains the protocol in detail: the estimator contract, the leakage controls inside it, the outer evaluation modes that drive it, the input contract it enforces, and the tests that pin it down byte-for-byte. Fold construction details, leave-pair-out mechanics, and perturbation decoding each have dedicated pages and are only outlined here.

## Why the Probe Is Fixed

The benchmark evaluates *representations*, not classifiers. As the repository's own description puts it: "A fixed probe, the same for every model, then predicts the target of each task from your embeddings, so the score measures the embedding." If one model were scored with a stronger head than another, differences on the leaderboard would confound representation quality with head capacity; freezing the head removes that confound by construction. Every scoreable task, regardless of type, flows through a single entry point — `fit_predict` in the probe module — which is the only place an estimator is ever fitted.

The package docstring states the contract compactly: standardize, then a logistic regression (classification) or a ridge (regression), with the penalty picked by an inner cross-validation grouped by patient so that the samples of one patient never sit on both sides of an inner split. That sentence contains the entire protocol: one preprocessing step, two linear model families, and one controlled piece of adaptivity.

Sources: [README.md](README.md#L1-L15), [probe.py](src/primomics/probe.py#L1-L6), [evaluate.py](src/primomics/evaluate.py#L602-L664)

## The Estimator Contract

`fit_predict(task_type, x_train, y_train, x_test, classes, groups_train)` is the probe's entire public surface. It first fits a `StandardScaler` **on the training side only** and applies it to both sides — test statistics never touch the scaler. For `classification`, it fits a `LogisticRegressionCV` with the frozen grid of inverse-penalty strengths; for regression, it delegates to `ridge_predict`, which selects a ridge α by grouped inner CV and then fits a plain `Ridge`. Every knob that could vary is a module-level constant:

| Constant | Value | Role |
|---|---|---|
| `RIDGE_ALPHAS` | `logspace(-6, 6, 25)` | Candidate penalties for regression |
| `LOGREG_CS` | `logspace(-6, 6, 13)` | Candidate inverse penalties for classification |
| `INNER_CV` | `5` | Maximum number of inner hyperparameter folds |
| `INNER_CV_JOBS` | `4` | Default parallel workers for the inner logistic search |
| `LOGREG_TOL` | `1e-3` | Logistic optimization tolerance |
| `MAX_ITER` | `5000` | Maximum lbfgs iterations |
| `RANDOM_STATE` | `0` | Seed for fold tie-break permutation and the solver |

The two model families share the shape of the protocol but differ in their inner search mechanics and scoring:

| Dimension | Classification | Regression |
|---|---|---|
| Model | `LogisticRegressionCV` (lbfgs) | `Ridge` |
| Grid | 13 values of `C` | 25 values of α |
| Inner splitter | `StratifiedGroupKFold` | `GroupKFold` |
| Selection metric | `roc_auc` (binary) or `roc_auc_ovr_weighted` (multiclass) | validation MSE |
| Selection cost | one CV fit per grid point | one SVD per fold covers the whole grid |
| Output | probability matrix aligned to the full `classes` vector | real-valued predictions |

Two output details matter for downstream metric computation. Probabilities are reordered into the column order of the full `classes` array, and any class absent from the training fold receives an explicit **zero probability column** while the remaining columns still sum to one — verified by test. A training fold holding a single class is rejected outright with an `EvaluatorError`.

Sources: [probe.py](src/primomics/probe.py#L15-L21), [probe.py](src/primomics/probe.py#L127-L163), [test_probe.py](tests/test_probe.py#L197-L210)

## Subject-Grouped Inner Hyperparameter Search

The one adaptive step in the protocol — penalty selection — is itself leakage-controlled. Both inner splitters take `groups_train` (normalized `subject_id` values from the task's labels) and guarantee that all samples of one subject fall entirely on one side of every inner split. Because omics datasets frequently carry several samples per patient, an ungrouped splitter would let the probe read a patient's phenotype from their own held-out samples and then overfit the penalty to that leakage.

The classification splitter is stricter: it is stratified and **class-complete**. The number of splits is `min(INNER_CV, minimum per-class subject support)`, and after splitting, every train and test fold must contain *every* class — otherwise the evaluator raises rather than scoring a silently degraded search. A subtle determinism device precedes splitting: group labels are relabelled through a seeded permutation (`RANDOM_STATE = 0`). `StratifiedGroupKFold` uses group ids to break assignment ties; relabelling reorders those tie-breaks reproducibly without moving any label counts between groups, so the same task data always yields the same inner folds. The regression path uses plain `GroupKFold` and rejects outer training sides with fewer than two subjects.

```mermaid
flowchart TD
    A[Outer train side<br/>fit_predict called] --> B[StandardScaler<br/>fit on train only]
    B --> C{task_type}
    C -->|classification| D["StratifiedGroupKFold<br/>min 5, class-complete folds<br/>grouped by subject_id"]
    C -->|regression| E["GroupKFold<br/>min 5 folds<br/>grouped by subject_id"]
    D --> F["Search 13 C values<br/>roc_auc scoring"]
    E --> G["One SVD per fold<br/>scores all 25 alphas at once"]
    F --> H[Pick best C]
    G --> I[Pick best alpha]
    H --> J[Refit on full outer train]
    I --> J
    J --> K[Predict outer test side]
    K --> L[Metric computed on held-out samples]
```

Note that the diagram's outer boundary is not drawn by the probe — it is imposed by the caller, and that is deliberate: the protocol's split structure is the benchmark's to freeze, never the probe's to invent.

Sources: [probe.py](src/primomics/probe.py#L24-L32), [probe.py](src/primomics/probe.py#L94-L124), [evaluate.py](src/primomics/evaluate.py#L145-L154)

## The Spectral Ridge: One SVD for Every Alpha

The regression side has an implementation subtlety worth understanding because it is load-bearing for reproducibility. For each inner fold, the centered training matrix is factorized **once** via SVD; the ridge closed form then evaluates validation MSE for all 25 α values simultaneously through the shrinkage factors `s/(s²+α)`, sharing the factorization across folds *and* across regression targets (multitarget y is handled in one pass). The selected α is the grid point minimizing the mean fold loss, and it is provably identical to what scikit-learn's `RidgeCV` would produce with the same grouped folds — a property pinned by an equivalence test, not asserted.

> [!TIP]
> The spectral path is not a micro-optimization; it is an exactness contract. Because the alpha search consumes one SVD per fold instead of one fit per (fold × alpha × target), the selected α is arithmetically identical across platforms and identical to `RidgeCV` — the test suite proves the equivalence numerically rather than trusting it.

Sources: [probe.py](src/primomics/probe.py#L35-L91), [test_probe.py](tests/test_probe.py#L25-L37)

## Where the Probe Runs: Three Outer Evaluation Modes

`score_task` routes each task to exactly one outer evaluation mode before the probe is ever invoked. The probe always sees a train/test partition of one task's samples; what varies between modes is *who drew the partition*:

| Condition | Mode | Probe invocation |
|---|---|---|
| `split` column present (no folds) | **Transfer split** | Fit once on the train cohort, predict the test cohort — no pooling; empty sides or a single-label test cohort are `EvaluatorError`s |
| Binary AUROC, exactly 2 classes, **fewer than 30 subjects**, each subject carries one label | **Leave-pair-out** | One probe fit per subject pair held out, with the grouped inner search intact |
| Otherwise (`fold`, `fold_1`, … columns) | **Repeated subject-grouped CV** | One probe fit per held-out fold, per repeat; the task score is the mean across folds of each repeat, then averaged over repeats |

Two protocol-wide rules hold in every mode. First, fold or split defects are attributed to the benchmark, not the submitter: a CV fold containing a single label value raises `EvaluatorError` ("the folds are ours to fix"), whereas a submission missing labelled samples or producing non-finite predictions raises `SubmissionError`. Second, the outer splits themselves are frozen artifacts shipped with the task labels — a labels file must carry exactly one evaluation assignment (fold columns *or* a transfer split), and fold columns are validated and ordered numerically.

The nested parallelism is managed deliberately: CV repeats run across loky workers with BLAS threads pinned to 1 and the inner search running single-threaded inside each worker, preventing oversubscription; when executed serially, the inner logistic search uses its default 4 workers.

> [!TIP]
> The 30-subject threshold (`MIN_CV_SUBJECTS`) is an anti-variance rule, not a convenience rule: with very small cohorts, one held-out fold can flip an AUROC drastically, so the protocol switches to scoring *every* positive-negative subject pair exactly once. Paired designs — where a subject carries both labels — deliberately stay on CV.

The full fold-generation rules, the leave-pair-out ranking arithmetic, and perturbation response decoding are documented on their own pages; the protocol's contribution there is simply that every fit goes through the same `fit_predict` with the same constants.

Sources: [evaluate.py](src/primomics/evaluate.py#L602-L664), [evaluate.py](src/primomics/evaluate.py#L330-L340), [evaluate.py](src/primomics/evaluate.py#L223-L260), [evaluate.py](src/primomics/evaluate.py#L409-L434)

## What the Probe Receives: The Input Contract

Before any task is scored, `score_all` normalizes the submission: columns declared as embedding representations are put on the unit sphere with an L2 row normalization, gene-space columns keep their scale, and an optional reference feature file is concatenated per sample with the joined rows re-normalized. This means the probe's `StandardScaler` operates on unit-norm rows (for embeddings), and the probe compares all models in a shared geometry. Alignment then proceeds in labels order: samples missing from the submission fail loudly with a `SubmissionError` listing the first offenders, and NaN/inf values anywhere in the aligned matrix are rejected. One dataset is embedded and normalized once, then reused across all tasks that reference it.

Sources: [evaluate.py](src/primomics/evaluate.py#L797-L826), [evaluate.py](src/primomics/evaluate.py#L180-L190), [evaluate.py](src/primomics/evaluate.py#L207-L220)

## Guard Rails: Degenerate Inputs Fail Loudly

The protocol refuses to produce a number it cannot defend. Each degenerate condition maps to a specific error with a message naming the cause:

| Condition | Raised as | Rationale |
|---|---|---|
| Training fold has a single class | `EvaluatorError` | No probe is defined |
| A class has fewer than two subjects on the train side | `EvaluatorError` | Inner stratified grouped folds are impossible |
| Regression train side has fewer than two subjects | `EvaluatorError` | No grouped inner folds possible |
| A CV fold contains a single label value | `EvaluatorError` | "The folds are ours to fix" |
| Inner folds cannot contain every class | `EvaluatorError` | Silent degradation rejected |
| Labelled sample missing from submission | `SubmissionError` | Submitter-side defect |
| Non-finite score or degenerate predictions | `SubmissionError` | Constant predictions cannot be ranked |

Sources: [probe.py](src/primomics/probe.py#L107-L110), [probe.py](src/primomics/probe.py#L143-L144), [evaluate.py](src/primomics/evaluate.py#L236-L259), [test_probe.py](tests/test_probe.py#L213-L239)

## Module Interaction Map

The protocol is a deliberate three-layer split: task *specifications* are data, evaluation *orchestration* is control flow, and the *probe* is the only component that fits a model. The metrics module consumes the probe's outputs but knows nothing of fitting; the error taxonomy enforces the ours-vs-submitters boundary at every seam.

```mermaid
flowchart LR
    subgraph Specs["Frozen specification layer"]
        Y["public_tasks.yaml<br/>task_type, metric, category"] --> R["tasks.py registry reader"]
        L["labels.csv<br/>subject_id, label, fold/split"]
    end
    subgraph Orchestration["Orchestration layer — evaluate.py"]
        R --> ST["score_task routing"]
        L --> ST
        ST --> AL["_align: labels order + finiteness"]
    end
    subgraph Probe["Protocol layer — probe.py"]
        ST --> FP["fit_predict"]
        FP --> SC["StandardScaler (train only)"]
        FP --> LR["LogisticRegressionCV<br/>grouped stratified inner CV"]
        FP --> RD["Spectral ridge alpha search<br/>+ Ridge refit"]
    end
    subgraph Scoring["Scoring layer"]
        FP --> M["metrics.METRICS<br/>AUROC / Pearson / Spearman"]
        M --> TS["TaskScore → per-category means"]
    end
```

Sources: [tasks.py](src/primomics/tasks.py#L15-L27), [public_tasks.yaml](src/primomics/public_tasks.yaml#L1-L110), [evaluate.py](src/primomics/evaluate.py#L24-L30), [probe.py](src/primomics/probe.py#L127-L163)

## Reproducibility: The Protocol Is Versioned by Tests

Because every score depends on the probe's exact configuration, the test suite treats the configuration itself as a public API. One test spies on the `LogisticRegressionCV` constructor and asserts the live keyword arguments — the Cs grid, `INNER_CV = 5`, `roc_auc` scoring, lbfgs, `tol = 1e-3`, `max_iter = 5000`, `random_state = 0` — under the docstring "The protocol is these numbers: changing one changes every score." Another reproduces the exact inner fold indices the live evaluator builds for a 12-patient cohort, for both splitters, down to the row index. The strongest guarantees are the **golden-score tests**: on a dataset generated from closed-form formulas (identical on every machine), the binary AUROC, multiclass AUROC, and regression Pearson of the live probe are asserted to within `1e-9` of hardcoded values. Any change to the grid, the splitters, the seed, or the solver shifts those numbers and fails CI — the protocol cannot drift silently. Complementing these, behavioral tests confirm a real signal is recovered and pure noise stays near chance.

Sources: [test_probe.py](tests/test_probe.py#L95-L119), [test_probe.py](tests/test_probe.py#L69-L92), [test_probe.py](tests/test_probe.py#L140-L163), [test_probe.py](tests/test_probe.py#L178-L194)

## Where to Go Next

The probe is the innermost layer of the methodology; the surrounding layers each deserve their own reading pass. Continue with [Cross-Validation Folds and Transfer Splits](9-cross-validation-folds-and-transfer-splits) for how the frozen fold columns and transfer cohorts are constructed, then [Leave-Pair-Out Evaluation for Small Cohorts](10-leave-pair-out-evaluation-for-small-cohorts) for the sub-30-subject regime, and [Perturbation Response Decoding](11-perturbation-response-decoding) for the third task type, which reuses `ridge_predict` with target-side selection rules. To see how probe outputs become leaderboard numbers, read [Metric Reference: AUROC, Pearson, Spearman](12-metric-reference-auroc-pearson-spearman). To run this protocol yourself against the public tasks, follow [Local Scoring of Public Tasks](4-local-scoring-of-public-tasks), and for how your embedding file must look before the probe ever sees it, see [Submission Format and Validation Checks](17-submission-format-and-validation-checks).