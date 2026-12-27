

This page documents how scBridge-FM defines, crosses, and scores the boundary between biological cohorts — the exact point where a model trained on one data source must prove its generalization on another. Rather than treating train/test separation as a random split, this repository treats the boundary as a first-class experimental object: three human cohorts with deliberately different boundary topologies (batch, cancer type, disease condition), an unsupervised domain-adaptation training loop that traverses the boundary without touching target labels, and a two-axis scoring rubric that measures both biological accuracy and domain mixing. All numbers reported here are read directly from the committed experiment summary.

## The Cohort Boundary Problem

The evaluation framework does not shuffle cells from one file into train and test pools. Instead, `DATASET_FILES` in the configuration registry declares six files across three benchmarks, each pairing a *source cohort* file (role `train`) with a *target cohort* file (role `test`) that originate from physically different acquisitions. The three boundary topologies are intentionally heterogeneous: **hpancreas** crosses sequencing platform and batch, **myeloid** crosses pan-cancer cohorts (the reference/query split of the scGPT myeloid benchmark), and **ms** crosses the healthy → Multiple Sclerosis disease condition in human brain/CNS tissue. This forces the model to generalize across the specific axis of variation that matters clinically, not across random cell-level noise.

Sources: [configs.py](src/scbridge_fm/configs.py#L78-L135), [run_experiments.py](scripts/run_experiments.py#L1-L11)

| Benchmark | Boundary Type | Source Cohort (train) | Target Cohort (test) |
|---|---|---|---|
| `hpancreas` | Cross-batch / cross-platform | `demo_train.h5ad` (128 MB) | `demo_test.h5ad` (51 MB) |
| `myeloid` | Pan-cancer cross-cohort (77 → 24 batches) | `reference_adata.h5ad` (121 MB) | `query_adata.h5ad` (43 MB) |
| `ms` | Healthy → MS cross-condition | `c_data.h5ad` (20 MB) | `filtered_ms_adata.h5ad` (47 MB) |

Sources: [configs.py](src/scbridge_fm/configs.py#L78-L135), [run_experiments.py](scripts/run_experiments.py#L445), [run_experiments.py](scripts/run_experiments.py#L515)

## Boundary Construction: the `build_benchmark_split` Protocol

The boundary is materialized by `build_benchmark_split`, whose docstring states the invariant explicitly: *"strict train-to-test cross-batch/cohort separation"*. The protocol performs five deterministic steps. First, the two cohort files are loaded independently and their expression matrices are projected onto a shared gene vocabulary via `align_matrix_to_vocab`. Second, a **closed-set filter** retains only target cells whose labels exist in the source label space — unseen target labels are excluded so the benchmark remains a closed-set classification problem (open-set behavior is measured separately, as covered in [Open-Set Cell Discovery](20-open-set-cell-discovery)). Third, batch identifiers from both cohorts are merged into one shared index space, which is what later allows batch-mixing metrics to see across the boundary. Fourth, a stratified 12% validation split is carved **exclusively from the source cohort** — validation therefore measures in-domain convergence, while the target cohort remains a pure held-out test set. Fifth, the co-expression prior (the graph bias used by BioGraph-ISAB) is computed on source-cohort cells only, or injected from the pan-organ pretraining corpus in the experiment suite.

Sources: [data.py](src/scbridge_fm/data.py#L290-L356), [data.py](src/scbridge_fm/data.py#L303-L311), [data.py](src/scbridge_fm/data.py#L319-L336)

```mermaid
flowchart TD
    A["Source file\nreference_adata.h5ad"] --> C["align_matrix_to_vocab\nshared gene vocab"]
    B["Target file\nquery_adata.h5ad"] --> C
    B --> D{"closed-set filter\nlabel ∈ train classes?"}
    D -->|keep| C
    D -->|drop| X["excluded from benchmark"]
    C --> E["shared batch index space\nunion of source+target batches"]
    A --> F["stratified 12% val split\nSOURCE ONLY"]
    A --> G["co-expression prior\lcomputed on source cells"]
    E --> H["BenchmarkSplit\nx/y/b × train, val, test"]
    F --> H
    G --> H
```

The result is a `BenchmarkSplit` dataclass carrying six tensors (`x/y/b` for train, val, test) plus `class_names`, `batch_names`, and the `coexpr_bias` matrix. Every downstream consumer — fine-tuning, baselines, ablations — receives the boundary pre-formed and cannot accidentally mix cohorts.

Sources: [data.py](src/scbridge_fm/data.py#L272-L287)

> [!TIP]
> The closed-set mask (`te_known_mask`) is the only place target cells are ever discarded. Everything else about the target cohort — its cells, batches, and labels — is preserved verbatim, which is why the scIB-style batch metrics computed later genuinely reflect source/target mixing rather than a filtered proxy.

## Crossing the Boundary: the Unsupervised Domain Adaptation Loop

`finetune_cross_platform` is the engine that crosses the boundary during Stage-2. It instantiates **two parallel data loaders**: a labeled source loader built from `split.x_train` (with labels and batch IDs) and an **unlabeled target loader** built from `SingleCellTensorDataset(split.x_test)` — a dataset constructed *without* the label array, making target label leakage structurally impossible rather than merely discouraged. The target batch size is deliberately set to half the source batch size so alignment statistics never dominate the classification signal.

Sources: [train.py](src/scbridge_fm/train.py#L421-L441), [train.py](src/scbridge_fm/train.py#L518-L531), [data.py](src/scbridge_fm/data.py#L408-L432)

Each optimization step forwards both cohorts through the model, concatenates their cell embeddings, and assigns synthetic domain IDs — **source = 0, target = 1** — producing an alignment loss selected by `alignment_mode`. The total loss is `(loss_cls + align_weight × loss_align) / grad_accum`, with `align_weight` defaulting to 0.12. The alignment modes and their boundary semantics:

Sources: [train.py](src/scbridge_fm/train.py#L600-L616), [train.py](src/scbridge_fm/train.py#L21-L27)

| Mode | Boundary Mechanics | Notes |
|---|---|---|
| `none` | Classification CE only; target loader disabled | Ablation floor — measures the raw boundary gap |
| `coral` | `coral_alignment_loss` on concatenated embeddings, domain-ID indexed | Default for all main benchmark runs |
| `mmd` | `rbf_mmd_alignment_loss` (RBF-kernel MMD) on same concatenated tensors | Kernel-based distribution matching |
| `dann` | Adversarial domain discriminator; embeddings pass through gradient reversal with `grl_lambda = min(1.0, epoch / (epochs/2))` | Adversarial signal ramps to full strength at the epoch midpoint |

Sources: [train.py](src/scbridge_fm/train.py#L608-L616), [train.py](src/scbridge_fm/train.py#L579)

```mermaid
flowchart LR
    subgraph Source["Source cohort (labeled)"]
        XS["x_train + y + batch"] --> LS["CrossEntropy\n(class-balanced weights,\llabel smoothing 0.03)"]
    end
    subgraph Target["Target cohort (unlabeled)"]
        XT["x_test — no labels"] --> LT["Embedding only"]
    end
    LS --> L["total loss =\lCE + 0.12 × align_loss"]
    LT --> AL{"alignment_mode"}
    AL -->|coral| L
    AL -->|mmd| L
    AL -->|dann| GR["GRL λ ramp\nep 1 → epochs/2"] --> L
    L --> M["best source-val macro-F1\ncheckpoint selection"]
```

Model selection during fine-tuning is deliberately boundary-conservative: the per-epoch validation metric (`val_macro_f1`) is computed on the **source** validation split, and only the best source-val state is restored before the single final target evaluation. This prevents the target cohort from ever influencing hyperparameter selection through a feedback channel.

Sources: [train.py](src/scbridge_fm/train.py#L638-L647), [train.py](src/scbridge_fm/train.py#L679-L693)

## Scoring the Boundary: Metric Rubric and Measured Evidence

After training completes, the model is evaluated on the target cohort exactly once, producing two metric families merged into a single result dict. The **classification family** comes from `evaluate_predictions` (shared with classical baselines): `accuracy`, `macro_f1`, `union_macro_f1`, `weighted_f1`, `rare_recall`, `rare_f1`, and full `per_class_f1`/`per_class_recall` maps, with rare-class identification for per-cohort rarity auditing. The **boundary-mixing family** is scIB-style: `compute_batch_bio_metrics` runs over the concatenation of source-val and target-test embeddings, reporting `bio_asw` (biology-preserving silhouette width), `batch_mixing`, and a `scib_composite` that quantifies the biology-vs-batch trade-off at the boundary.

Sources: [train.py](src/scbridge_fm/train.py#L686-L703), [train.py](src/scbridge_fm/train.py#L17-L20), [train.py](src/scbridge_fm/train.py#L705-L724)

> [!TIP]
> If the dataset's `obs['batch']` column collapses to a single string across both splits, the scorer synthesizes domain IDs — all source-val cells get 0, all target-test cells get 1 — so `batch_mixing` still measures true source-vs-target boundary mixing instead of silently degrading to a no-op. This fallback is what makes the metric trustworthy on cohorts that lack fine-grained batch annotations.

Sources: [train.py](src/scbridge_fm/train.py#L695-L703)

Measured evidence committed in `experiment_summary.json` illustrates both metric families in action. On the myeloid cross-cancer boundary, the pretrained CORAL-aligned run (8,578 source training cells) achieved a scIB composite of **0.5859** (bio_asw 0.5462, batch_mixing 0.6454) with source-val macro-F1 of 0.6305 and inference throughput of 590.5 target cells/sec on the RTX 4060 reference hardware. On the MS boundary, the closed-set filter reduced the target label space to 18 present classes, and the classical baselines quantify the raw boundary difficulty: PCA+kNN lands at macro-F1 0.5042 with rare-class recall of 0.3965, while logistic regression reaches macro-F1 0.6512 (rare_recall 0.5474) — the spread between these numbers is precisely the domain-shift penalty that the alignment losses are designed to recover.

Sources: [experiment_summary.json](outputs/summary/experiment_summary.json#L1500-L1517), [experiment_summary.json](outputs/summary/experiment_summary.json#L1582-L1598), [experiment_summary.json](outputs/summary/experiment_summary.json#L1641-L1647), [experiment_summary.json](outputs/summary/experiment_summary.json#L1-L15)

## Boundary Stress Tests: Label Scarcity and Model Scale

The framework stress-tests the same boundary under controlled perturbations, all routed through the identical `BenchmarkSplit` to keep comparisons exact. The **few-shot boundary probe** subsamples source labels to 1%, 5%, 10%, and 25% via stratified per-class sampling (`_subsample_stratified`, guaranteeing at least one example per class), while the target cohort remains fully unlabeled — isolating the effect of source-label scarcity on boundary crossing. Each fraction is run twice, scratch versus pretrained, and the summary records paired `accuracy`/`macro_f1`/`rare_recall` values. The **alignment ablation grid** re-runs the hpancreas boundary under `none`, `mmd`, and `dann` to attribute boundary performance to the alignment mechanism specifically. The **scale probe** fine-tunes Light (512 genes), Base (1024), and Large (2048) checkpoints across the identical hpancreas boundary, letting the scaling-law analysis answer whether larger gene vocabularies absorb more cross-platform variance.

Sources: [train.py](src/scbridge_fm/train.py#L408-L418), [run_experiments.py](scripts/run_experiments.py#L627-L646), [run_experiments.py](scripts/run_experiments.py#L609-L624), [run_experiments.py](scripts/run_experiments.py#L402-L442)

The visual artifacts of boundary analysis are committed in the repository: `fig4_umap_alignment_hpancreas.png` renders the aligned latent space around the hpancreas boundary (colored by cell type and batch), and `fig1_cross_platform_benchmarks.png` plots the three-boundary benchmark table. Both are regenerated from `experiment_summary.json` by the figure pipeline, so the plots can never drift from the measured numbers.

![Boundary-aligned UMAP (hPancreas)](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig4_umap_alignment_hpancreas.png?raw=true)

Sources: [experiment_summary.json](outputs/summary/experiment_summary.json#L1-L15), [run_experiments.py](scripts/run_experiments.py#L339-L344)

## Navigating Further

This page sits at the center of the Evaluation Framework group. To understand the mathematics inside the alignment losses listed above, continue to [Domain Alignment Losses](12-domain-alignment-losses); for the full baseline suite these numbers are compared against, see [Baseline Benchmark Protocol](15-baseline-benchmark-protocol). The ablation grid and scaling-law interpretation of the same boundary runs are covered in [Ablation and Scaling Studies](16-ablation-and-scaling-studies), while the class-imbalance mechanics behind `rare_recall` are detailed in [Rare Subtype Class Balancing](13-rare-subtype-class-balancing). For what happens when target cells carry labels *absent* from the source label space — the complement of the closed-set filter — proceed to [Open-Set Cell Discovery](20-open-set-cell-discovery). To reproduce every number cited here end-to-end, follow [Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline) and [Figures and Measured Results](29-figures-and-measured-results); dataset acquisition is documented in [Dataset and Weight Acquisition](27-dataset-and-weight-acquisition).