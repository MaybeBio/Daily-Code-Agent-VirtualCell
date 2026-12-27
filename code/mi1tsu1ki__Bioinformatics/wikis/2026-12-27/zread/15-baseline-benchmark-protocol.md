

This page documents the reproducible evaluation protocol that underpins every headline number in scBridge-FM: a shared data split contract, four classical/deep baselines running under identical conditions, a single unified metric function consumed by both baselines and the model, and atomic resumable reporting into `experiment_summary.json`. The entire protocol lives in three files — `src/scbridge_fm/baselines.py`, `src/scbridge_fm/data.py`, and `scripts/run_experiments.py` — with the model side of the protocol in `src/scbridge_fm/train.py`.

Sources: [baselines.py](/src/scbridge_fm/baselines.py#L1-L21), [run_experiments.py](/scripts/run_experiments.py#L1-L54)

## Why a Shared Protocol Exists

The protocol is built on one fairness principle: **every method — from a Scanpy-style kNN vote to the full transformer — is evaluated on the same aligned matrices, the same test cohort, and through the same metric function**. Rather than each implementation computing its own scores, both `run_all_baselines` and the model's fine-tuning engine import and call the identical `evaluate_predictions` function from `baselines.py`. This eliminates the most common class of benchmark bug: divergent metric implementations producing incomparable numbers.

Sources: [baselines.py](/src/scbridge_fm/baselines.py#L23-L62), [train.py](/src/scbridge_fm/train.py#L17)

The second principle is that the protocol measures **cross-cohort generalization, not random-split accuracy**. `build_benchmark_split` always takes a *separate* train file and a *separate* test file (different donors, platforms, or disease conditions), never a shuffled partition of one cohort. The test batch identities are joined into a common batch vocabulary with the training batches and carried through as tensors, so the domain shift is structurally baked into the split rather than approximated afterwards.

Sources: [data.py](/src/scbridge_fm/data.py#L290-L299), [data.py](/src/scbridge_fm/data.py#L319-L322)

## The Benchmark Data Contract: BenchmarkSplit

Everything the protocol touches flows through one dataclass, `BenchmarkSplit`, which carries aligned train/val/test tensors (`x`, `y`, `b`), the gene vocabulary, class names, batch names, and a co-expression prior matrix. Construction follows a strict five-step pipeline: normalization guarantee → closed-set filtering → vocabulary alignment → stratified validation carve-out → prior computation.

```mermaid
flowchart TD
    A["train .h5ad + test .h5ad"] --> B["load_normalized_h5ad<br/>CSR log1p normalization (no double log)"]
    B --> C["Closed-set filter<br/>keep only test cells whose labels exist in train"]
    C --> D["align_matrix_to_vocab<br/>project onto shared HVG vocabulary, zero-fill missing"]
    D --> E["Stratified 12% val split<br/>per-class shuffle, seed=42"]
    E --> F["compute_coexpression_prior<br/>from TRAIN cells only"]
    F --> G["BenchmarkSplit<br/>x/y/b × train/val/test + coexpr_bias"]
```

Sources: [data.py](/src/scbridge_fm/data.py#L272-L287), [data.py](/src/scbridge_fm/data.py#L290-L356)

Two details of this contract deserve attention. First, the normalization guard `_to_log1p_normalized` detects whether a matrix is raw counts or already scaled and normalizes exactly once, so mixed-provenance datasets cannot silently enter the benchmark double-transformed. Second, the vocabulary alignment projects each cohort's sparse expression matrix onto a shared `n_genes` panel selected by cross-dataset dispersion, with canonical markers guaranteed a capped priority slot (up to 1/5 of the panel) — meaning baselines and the transformer see literally the same input matrix.

Sources: [data.py](/src/scbridge_fm/data.py#L67-L93), [data.py](/src/scbridge_fm/data.py#L188-L234), [data.py](/src/scbridge_fm/data.py#L170-L185)

## Four Baselines Under Identical Conditions

`run_all_baselines` instantiates four classifiers spanning the classical-to-deep spectrum, each timed and scored through the shared metric function:

| Baseline | Algorithm | Key Hyperparameters | Protocol Role |
|---|---|---|---|
| PCA+kNN (Scanpy-style) | PCA ≤50 components → k=15 neighbors, cosine metric, distance-weighted | `n_jobs=-1` | Reproduces the standard Scanpy annotation workflow as the field-default reference |
| Logistic Regression | Multinomial L2 | C=0.5, `class_weight="balanced"`, 300 iterations | Linear separability floor |
| Linear SVM | Linear support vector classifier | C=0.2, `class_weight="balanced"`, 1500 iterations | The "single-cell gold classical baseline" per the code's own comment |
| Deep MLP | 2×256-unit MLP, LayerNorm + GELU, dropout 0.2/0.15 | AdamW lr=1.5e-3, wd=1e-2, cosine schedule, 25 epochs, batch 128 | Deep-learning control without any pretraining or architecture novelty |

Sources: [baselines.py](/src/scbridge_fm/baselines.py#L142-L182), [baselines.py](/src/scbridge_fm/baselines.py#L65-L82)

The Deep MLP is trained with the same class-balanced weighting machinery (`build_class_weights`) that the transformer uses, and applies best-checkpoint selection by validation macro-F1 — mirroring the model-side selection rule exactly. Its trained state is persisted (`baseline_mlp_hpancreas.pt`) so later interpretability comparisons (e.g., marker attribution against the MLP's input gradients) reuse the exact benchmarked weights rather than retraining.

Sources: [baselines.py](/src/scbridge_fm/baselines.py#L85-L139), [baselines.py](/src/scbridge_fm/baselines.py#L20), [run_experiments.py](/scripts/run_experiments.py#L347-L364)

## The Unified Metric Contract

`evaluate_predictions` returns ten fields in a fixed schema. The headline metrics and their exact definitions:

| Metric | Definition | Purpose |
|---|---|---|
| `accuracy` | Overall top-1 accuracy | Sanity-level aggregate |
| `macro_f1` | Macro-F1 computed over **classes present in the test cohort only** (explicitly annotated as the Nature Methods scGPT protocol) | The headline cross-platform number |
| `union_macro_f1` | Macro-F1 over *all* classes, including train-only classes absent from test | Honesty check against train-only classes |
| `weighted_f1` | Support-weighted F1 over present classes | Frequency-aware aggregate |
| `rare_recall` / `rare_f1` | Mean recall/F1 over the bottom ~30% of classes by training frequency (minimum 3 classes) that exist in test | Rare-subtype performance |
| `per_class_f1` / `per_class_recall` | Full per-class breakdown | Diagnostic drill-down |
| `n_present_test_classes`, `rare_classes` | Protocol metadata | Interpretation context |

Sources: [baselines.py](/src/scbridge_fm/baselines.py#L23-L62)

> [!TIP]
> The difference between `macro_f1` and `union_macro_f1` is diagnostic gold: a class with zero training-to-test presence (e.g., a cell type that simply does not occur in the test cohort) yields F1=0 under the union metric but is excluded from the scGPT-protocol macro-F1. Reading both numbers together separates "model failed on this class" from "this class cannot exist in this cohort" — a distinction single papers routinely blur.

The rare-class selection is frequency-driven, not label-driven: classes are ranked by *training* set counts, the bottom third (at least three) intersected with test-present classes become the rare set, and the metric records *which* classes were selected (`rare_classes` field). This makes rare-performance claims auditable rather than cherry-picked after the fact.

Sources: [baselines.py](/src/scbridge_fm/baselines.py#L38-L51)

## Model-Side Parity and Zero Label Leakage

The transformer enters the benchmark through `finetune_cross_platform`, which consumes the same `BenchmarkSplit` object, applies the same class-balanced weighted cross-entropy (with label smoothing 0.03), and — critically — calls the same `evaluate_predictions` for its final test metrics. Fine-tuning modes (`full` / `lora` / `linear`), alignment losses (CORAL / RBF-MMD / DANN), and the prototypical head are all variations *inside* this fixed harness, so ablations measure component deltas, not harness deltas.

Sources: [train.py](/src/scbridge_fm/train.py#L421-L507), [train.py](/src/scbridge_fm/train.py#L589-L616)

Domain alignment introduces the protocol's most important integrity constraint: alignment losses consume **unlabeled target-platform cells** streamed from `split.x_test` *without labels* ("Unlabeled target-platform cells for Unsupervised Domain Adaptation (zero target label leakage)", per the code comment). Test labels are only touched once, at final evaluation after best-checkpoint selection by validation macro-F1.

> [!TIP]
> The leakage boundary is worth internalizing: the target loader yields only `SingleCellTensorDataset(split.x_test)` — no `y` — and is disabled entirely when `alignment_mode="none"`. Any future alignment loss added to this harness must keep that contract, or every cross-cohort number in `experiment_summary.json` becomes invalid.

Sources: [train.py](/src/scbridge_fm/train.py#L518-L531), [train.py](/src/scbridge_fm/train.py#L638-L647)

## The Three-Cohort Benchmark Matrix

The orchestrator applies this protocol to three real human datasets, each stressing a different shift axis:

| Cohort | Train → Test Shift | Vocabulary | Reported Under |
|---|---|---|---|
| hPancreas | Cross-cohort pancreas (primary benchmark) | 1024-gene panel | `cross_platform_benchmarks["hpancreas"]` |
| Pan-Cancer Myeloid | 77 reference batches → 24 query batches, cross-cancer | Myeloid-specific 1024-gene panel | `cross_platform_benchmarks["myeloid"]` |
| MS CNS | Healthy donors → MS disease brain atlas, cross-condition | MS-specific 1024-gene panel | `cross_platform_benchmarks["ms"]` |

Sources: [run_experiments.py](/scripts/run_experiments.py#L338-L365), [run_experiments.py](/scripts/run_experiments.py#L444-L452), [run_experiments.py](/scripts/run_experiments.py#L514-L523)

Each cohort runs the complete protocol: all four baselines, the model fine-tuned from scratch, and the model fine-tuned from the corresponding pretrained checkpoint. The hPancreas cohort additionally hosts the 512/1024/2048-gene scaling-law reruns, which reuse the same split machinery with different vocabularies. Few-shot extensions (1%–100% label fractions) are driven by the same harness via `_subsample_stratified`, reserving the label-efficiency analysis for its own page.

Sources: [run_experiments.py](/scripts/run_experiments.py#L402-L442), [train.py](/src/scbridge_fm/train.py#L408-L418), [run_experiments.py](/scripts/run_experiments.py#L627-L653)

## Measured Snapshot: hPancreas

From the committed `outputs/summary/experiment_summary.json` (RTX 4060 Laptop, 8 GB VRAM), the hPancreas benchmark shows the protocol surfacing an honest and non-trivial result:

| Method | Accuracy | Macro-F1 | Rare Recall | Train Sec |
|---|---|---|---|---|
| Linear SVM | 0.9699 | 0.9058 | 0.9048 | 14.79 |
| Deep MLP | 0.9751 | 0.9281 | 1.0 | 4.76 |
| scBridge-FM (Scratch) | 0.9442 | 0.8153 | 0.7143 | 1213.49 |

Sources: [experiment_summary.json](/outputs/summary/experiment_summary.json#L603-L693), [experiment_summary.json](/outputs/summary/experiment_summary.json#L694-L754)

The scratch transformer underperforming the Deep MLP on macro-F1 is exactly what this protocol is designed to expose rather than hide. The mechanism is visible in the per-class records: the scratch run's `val_macro_f1` reaches 0.9416 while test macro-F1 is 0.8153 — a ~0.13 gap that quantifies the train→test cohort shift on identically aligned inputs. The union metric records F1=0.0 for `macrophage`, `schwann`, and `t_cell` (train-only classes with no test presence), while the scGPT-protocol macro-F1 correctly excludes them from the headline, with `n_present_test_classes: 10` recorded as metadata. The scratch entry also carries integration diagnostics (`bio_asw`, `batch_mixing`, `scib_composite`) alongside classification metrics, extending the protocol beyond accuracy into alignment quality.

Sources: [experiment_summary.json](/outputs/summary/experiment_summary.json#L694-L754), [experiment_summary.json](/outputs/summary/experiment_summary.json#L737-L740)

## Resumability and Atomic Reporting

The protocol is engineered for interruptible execution on consumer hardware. Summary writes go through `_save_summary`, which writes a `.json.tmp` file and atomically replaces the target — an interrupted run can never corrupt existing results. On startup, `_load_or_init_summary` merges any existing JSON over the schema template, so re-running `scripts/run_experiments.py` skips completed benchmarks (checked via summary keys plus checkpoint existence, e.g., the baseline MLP state file) and rebuilds only missing pieces.

Sources: [run_experiments.py](/scripts/run_experiments.py#L56-L84), [run_experiments.py](/scripts/run_experiments.py#L347-L365)

Model-side runs follow the same discipline: fine-tuning checkpoints are saved atomically after every epoch with optimizer, scheduler, and best-state snapshots, and a completed final checkpoint short-circuits directly to its stored `metrics` dict — which is why benchmark numbers are reproducible bit-for-bit across interrupted sessions.

Sources: [train.py](/src/scbridge_fm/train.py#L113-L118), [train.py](/src/scbridge_fm/train.py#L451-L461)

## Protocol Data Flow: Module Interaction

```mermaid
flowchart LR
    subgraph Orchestrator
        R["scripts/run_experiments.py<br/>Stage [3/6]"]
    end
    subgraph DataLayer["Data Layer"]
        D["data.build_benchmark_split<br/>→ BenchmarkSplit"]
    end
    subgraph Competitors
        B["baselines.run_all_baselines<br/>PCA+kNN / LR / SVM / MLP"]
        T["train.finetune_cross_platform<br/>scratch &amp; pretrained runs"]
    end
    subgraph Shared["Shared Contract"]
        E["baselines.evaluate_predictions<br/>single metric implementation"]
    end
    S[("outputs/summary/<br/>experiment_summary.json")]
    R --> D
    D --> B
    D --> T
    B --> E
    T --> E
    E --> S
    S --> F["scripts/generate_figures.py<br/>fig1_cross_platform_benchmarks"]
```

Every arrow into the metric function originates from either the baseline harness or the fine-tuning harness — never from ad-hoc evaluation code — and the summary JSON is the single sink from which figures and the web workbench benchmark tab render.

Sources: [run_experiments.py](/scripts/run_experiments.py#L29-L53), [baselines.py](/src/scbridge_fm/baselines.py#L142-L182), [train.py](/src/scbridge_fm/train.py#L17)

## Where to Go Next

The protocol documented here is the measurement foundation for the rest of the evaluation framework: component-level deltas built on this same harness are covered in [Ablation and Scaling Studies](16-ablation-and-scaling-studies), the shift axes of the Myeloid and MS cohorts are analyzed in [Cross-Cohort Boundary Analysis](17-cross-cohort-boundary-analysis), and the full set of rendered benchmark numbers and charts is presented in [Figures and Measured Results](29-figures-and-measured-results). To rerun the protocol end-to-end yourself, start from [Dataset and Weight Acquisition](27-dataset-and-weight-acquisition) and then follow [Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline); the class-balancing machinery shared by baselines and the model is detailed in [Rare Subtype Class Balancing](13-rare-subtype-class-balancing).