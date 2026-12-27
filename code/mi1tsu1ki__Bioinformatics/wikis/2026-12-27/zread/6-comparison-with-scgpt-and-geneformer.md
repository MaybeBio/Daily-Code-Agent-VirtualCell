

This page explains how scBridge-FM positions itself against the two gene-token foundation models that define the field's evaluation conventions — **scGPT** and **Geneformer**. Rather than re-implementing those models, this repository takes a different comparison strategy: it *adopts their published evaluation protocol and benchmark splits verbatim*, then counters their architectural assumption (dense O(G²) attention over gene tokens) with a linear-complexity alternative, and publishes every measured number — including the ones where it loses.

Sources: [README.md](README.md#L1-L25), [baselines.py](src/scbridge_fm/baselines.py#L1-L2), [configs.py](src/scbridge_fm/configs.py#L69-L130)

## Why scGPT and Geneformer Anchor the Comparison

The repository's own framing states the problem directly: existing single-cell gene Transformers face an **O(G²) VRAM bottleneck** on consumer GPUs (the README intro cites the 8 GB consumer-card constraint), which prices out most academic labs from pretraining gene-token foundation models. scBridge-FM's answer is not a bigger model — it is a structural redesign of the attention kernel plus a hardware-adaptive tier system (1.22M–20.07M parameters), so that the *entire* pretraining-plus-benchmark pipeline fits on one RTX 4060 Laptop.

The comparison is executed on three orthogonal axes, which the rest of this page walks through:

```mermaid
flowchart TB
    C["Comparison strategy against scGPT / Geneformer"] --> A["Axis 1: Data<br/>reuse scGPT's published Nature Methods<br/>cross-platform splits verbatim"]
    C --> B["Axis 2: Metrics<br/>implement the Nature Methods scGPT<br/>Macro-F1 counting protocol"]
    C --> D["Axis 3: Architecture<br/>replace O(G²) full attention with<br/>O(G·M) ISAB program bottleneck"]
    A --> E["configs.py DATASET_FILES<br/>(scgpt-* HuggingFace repos, SHA256-pinned)"]
    B --> F["baselines.py evaluate_predictions"]
    D --> G["model.py GraphBiasedSelfAttention"]
```

Sources: [README.md](README.md#L3-L17), [configs.py](src/scbridge_fm/configs.py#L69-L130), [baselines.py](src/scbridge_fm/baselines.py#L23-L62), [model.py](src/scbridge_fm/model.py#L37-L56)

## Shared Benchmark Cohorts: scGPT's Own Published Splits

The strongest form of comparability is identical test data. `configs.py` registers all three benchmark cohorts from HuggingFace repositories explicitly named after scGPT's Nature Methods release — `zjh3417/aivc-bench-dataset-scgpt-hpancreas`, `...-scgpt-mye`, and `...-scgpt-ms` — each pinned with SHA256 checksums and exact byte sizes. This means any scGPT paper reader can map scBridge-FM's results onto the same reference/query partitions without re-deriving splits.

| Cohort | Shift type | Reference → Query design | Source repo (scGPT split) |
| :--- | :--- | :--- | :--- |
| Human Pancreas | Cross-sequencing-platform | 10,600 cells / 13 classes → 4,218 cells (10 known + 1 unseen) | `aivc-bench-dataset-scgpt-hpancreas` |
| Pan-Cancer Myeloid | Cross-cohort tumor-infiltrating | 9,748 cells / 77 batches / 21 classes → 3,430 cells / 24 batches / 11 classes | `aivc-bench-dataset-scgpt-mye` |
| Multiple Sclerosis | Health → disease CNS migration | 7,844 cells / 18 classes → 13,468 cells / 18 classes | `aivc-bench-dataset-scgpt-ms` |

Sources: [configs.py](src/scbridge_fm/configs.py#L79-L130), [README.md](README.md#L19-L27)

## Evaluation Protocol: the Nature Methods scGPT Metric Family

`evaluate_predictions` implements the metric contract with an explicit in-code reference to the scGPT paper's protocol: **Macro-F1 is computed over all ground-truth classes present in the test cohort** (`labels=present_test`), not over the union of train+test classes. The function also returns `union_macro_f1` (the stricter union-counted variant) alongside it, so readers can see both the scGPT-conventional number and the harsher penalty for classes a model never predicts.

The rare-cell-type metric is defined deterministically: the **bottom 30% of classes ranked by training-set frequency** (minimum 3 classes, intersected with classes present in test), averaged per-class F1 and recall. This directly targets the failure mode of large pretraining models — collapsing minority populations — which is exactly where scBridge-FM claims its strongest advantage.

> [!TIP]
> Always read `macro_f1` together with `union_macro_f1` in the summary JSON. On cohorts with a held-out unseen class (e.g., the pancreas query set's 10-known + 1-unseen design), the two numbers diverge, and the scGPT-conventional `macro_f1` is the one plotted in all figures.

Sources: [baselines.py](src/scbridge_fm/baselines.py#L23-L62), [README.md](README.md#L19-L27)

## Architectural Divergence: O(G²) Full Attention → O(G·M) Bottleneck Attention

The core counter-design lives in `model.py`. Instead of dense gene-gene attention, `GraphBiasedSelfAttention` introduces `n_programs = 64` learnable **gene-regulatory-program tokens** and runs a two-stage Induced Set Attention Block (ISAB): Stage A lets the 64 programs read all gene tokens, Stage B lets every gene token query the updated programs. Attention cost drops from O(G²) to **O(G·M)** with M=64, which is why the Large tier (2,048 genes, 8 layers) peaks at only 3.63 GB VRAM.

```mermaid
flowchart TB
    subgraph PUBLISHED["Published gene Transformers: scGPT / Geneformer"]
        direction LR
        T1["CLS + G gene tokens"] <-->|"dense self-attention<br/>O(G²) memory & compute"| T1
    end
    subgraph SCBRIDGE["scBridge-FM: BioGraph-ISAB per block"]
        direction TB
        X["CLS + G gene tokens"] -->|"Stage A: programs aggregate genes"| P["M = 64 learnable<br/>regulatory program tokens"]
        P -->|"Stage B: genes query programs (SDPA)"| X
        ADJ["Sym-normalized Top-16<br/>co-expression graph (G×G)"] -->|"gated residual message passing<br/>gate init = 0.2"| X
    end
```

On top of the bottleneck, two biological priors differentiate scBridge-FM from its predecessors: a **symmetry-normalized Top-16 co-expression graph** whose message passing is injected into every block through a learnable scalar gate, and **rank-value gene encoding** (the `use_rank_encoding` flag) — a direct nod to Geneformer's rank-ordered tokenization, detailed on the dedicated page below. Adaptation is done via frozen-backbone **LoRA adapters** (`LoRALinear`, rank 8, α 16) or full fine-tuning with Deep CORAL domain alignment, rather than monolithic retraining.

> [!TIP]
> The benchmark split object carries its own graph prior: `run_experiments.py` binds `split.coexpr_bias = coexpr_1024` before fine-tuning. This guarantees Scratch and Pretrained variants attend through the *identical* co-expression graph during benchmarking, isolating the pretraining contribution from the graph-prior contribution in ablations.

| Dimension | scGPT (Nature Methods) | Geneformer | scBridge-FM (this repo) |
| :--- | :--- | :--- | :--- |
| Attention kernel | Dense over gene tokens | Dense over gene tokens | ISAB two-stage via M=64 program tokens |
| Attention complexity | O(G²) | O(G²) | O(G·M), M=64 |
| Gene tokenization | Continuous value embedding + binning | Rank-value encoding (expression rank order) | Rank encoding (`use_rank_encoding=True`) |
| Structural prior | None | None | Top-16 co-expression graph message passing per block |
| Pretraining objective | Masked gene modeling on 33M cells | Masked modeling on Genecorpus-30M | MGM + Pearson-r reconstruction + InfoNCE dual-view contrastive on 71,658 local cells |
| Adaptation | Fine-tune with new output head | Fine-tune | LoRA adapters (rank 8) or full + Deep CORAL |
| Hardware envelope | Multi-GPU cluster class | Multi-GPU cluster class | 8 GB consumer GPU / MPS / CPU (measured 1.7–3.6 GB peak) |

Sources: [model.py](src/scbridge_fm/model.py#L37-L56), [model.py](src/scbridge_fm/model.py#L87-L180), [model.py](src/scbridge_fm/model.py#L60-L83), [README.md](README.md#L8-L13), [experiment_summary.json](outputs/summary/experiment_summary.json#L2-L16)

## The Third Column: Classical Baselines

A foundation-model comparison is only credible if the "boring" baselines are present. `run_all_baselines` provides four: **Scanpy-style PCA(50) + cosine kNN(15)**, class-balanced **Logistic Regression**, **Linear SVM** (labeled in-code as the "single-cell gold classical baseline"), and a **Deep MLP** (2×256 hidden, LayerNorm + GELU, class-weighted cross-entropy, best-val-F1 checkpointing). All four are evaluated through the *same* `evaluate_predictions` function as the foundation model, so every cell in the results table shares one metric implementation.

This matters because the repository's own honest-boundary analysis concedes that on the extreme cohort shifts (Myeloid, MS), linear baselines still win closed-set Macro-F1 — the exact finding the scGPT and Geneformer papers themselves reported. The comparison is therefore not "foundation model beats everything," but "foundation model buys robustness where classical methods fail."

Sources: [baselines.py](src/scbridge_fm/baselines.py#L128-L183), [README.md](README.md#L174-L184), [run_experiments.py](scripts/run_experiments.py#L360-L423)

## Measured Results and the Honest Boundary

All numbers below are locally measured on the pinned scGPT splits, on a single RTX 4060 Laptop (8 GB), and persisted in `experiment_summary.json` for full reproducibility:

| Cohort | Method | Accuracy | Macro-F1 | Rare Recall | scIB composite |
| :--- | :--- | :---: | :---: | :---: | :---: |
| Human Pancreas | Deep MLP | 97.51% | 92.81% | 100.00% | — |
| Human Pancreas | scBridge-FM (Scratch) | 94.42% | 81.53% | 71.43% | 0.9150 |
| **Human Pancreas** | **scBridge-FM (Pan-Organ Base)** | **96.82%** | 91.65% | 85.71% | **0.9243** |
| **Human Pancreas** | **scBridge-FM (w/o Rank variant)** | 97.32% | **94.04%** | **90.48%** | 0.9199 |
| Pan-Cancer Myeloid | Logistic Regression | 61.28% | **64.57%** | 87.95% | — |
| **Pan-Cancer Myeloid** | **scBridge-FM (Pan-Organ Base)** | 58.72% | 59.84% | **84.65%** | **0.5859** |
| Multiple Sclerosis | Deep MLP | **76.94%** | **65.07%** | 56.81% | — |
| **Multiple Sclerosis** | **scBridge-FM (Pan-Organ Base)** | 57.57% | 48.41% | 43.74% | **0.7142** |

![Cross-Platform Benchmarks — fig1](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig1_cross_platform_benchmarks.png?raw=true)

Three patterns define the comparison's outcome. First, on the primary pancreas cross-platform benchmark, the pretrained model closes most of the Scratch gap and the rare-recall/scIB/batch-mixing metrics lead, while few-shot transfer shows the largest separation (+32.54 pp Macro-F1 at 5% labels, +50.20 pp at 10%). Second, under extreme cross-cohort shift, classical baselines retain a closed-set Macro-F1 advantage — reported as-is rather than hidden. Third, the resource footprint is the decisive differentiator against cluster-scale foundation models:

| Tier | Genes / Layers | Parameters | Peak VRAM (measured) | Pretrain throughput |
| :--- | :--- | :---: | :---: | :---: |
| Light | 512 / 4L | 1.22M | 1.736 GB | 675.2 cells/s |
| Base | 1024 / 6L | 6.83M | 2.098 GB | 72.1 cells/s |
| Large | 2048 / 8L | 20.07M | 3.631 GB | 17.0 cells/s |

Sources: [README.md](README.md#L141-L184), [experiment_summary.json](outputs/summary/experiment_summary.json#L20-L40), [experiment_summary.json](outputs/summary/experiment_summary.json#L226-L240), [experiment_summary.json](outputs/summary/experiment_summary.json#L318-L332), [generate_figures.py](scripts/generate_figures.py#L32-L73)

## Positioning in the Reproduction Stack

The comparison is not a static table — it is a reproducible pipeline. `run_experiments.py` section [3/6] builds each scGPT split, attaches the matching co-expression prior, runs all four classical baselines, then fine-tunes both the Scratch and Pan-Organ-Pretrained variants under identical hyperparameters (`alignment_mode="coral"`, same epochs and batch sizes), merging everything into the `cross_platform_benchmarks` key of the summary JSON. Downstream, `generate_figures.py` renders fig1 from those keys, and the web workbench's Tab 5 re-renders the same table with the `Pan-Organ` rows highlighted, so a reader browsing the repo never encounters a number that cannot be traced back to a checkpoint and a JSON field.

```mermaid
flowchart LR
    CFG["configs.py<br/>scGPT dataset registry + MODEL_TIERS"] --> DATA["data.py<br/>build_benchmark_split"]
    DATA --> BAS["baselines.py<br/>run_all_baselines (4 classical methods)"]
    DATA --> TRN["train.py<br/>finetune_cross_platform (Scratch vs Pretrained)"]
    RUN["run_experiments.py<br/>section [3/6] orchestration"] --> BAS
    RUN --> TRN
    BAS --> SUM["outputs/summary/<br/>experiment_summary.json<br/>(cross_platform_benchmarks)"]
    TRN --> SUM
    SUM --> FIG["generate_figures.py<br/>fig1 (Macro-F1 + Rare Recall bars)"]
    SUM --> APP["app.js Tab 5<br/>benchTables (row-highlighted)"]
```

![Benchmark dashboard — Tab 5](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab5_benchmarks.png?raw=true)

Sources: [run_experiments.py](scripts/run_experiments.py#L360-L423), [app.js](app/static/app.js#L549-L598), [generate_figures.py](scripts/generate_figures.py#L32-L73)

## Reading Progression

This page establishes *why and how* the comparison is run; the mechanics live on sibling pages. Continue with:

- [BioGraph-ISAB Linear Attention](7-biograph-isab-linear-attention) — the O(G·M) kernel mechanics introduced above
- [Gene Tokenization and Rank Encoding](8-gene-tokenization-and-rank-encoding) — the Geneformer-inspired tokenization flagged via `use_rank_encoding`
- [LoRA Adapters and Prototype Head](9-lora-adapters-and-prototype-head) — the frozen-backbone adaptation strategy
- [Two-Stage Pretraining Strategy](11-two-stage-pretraining-strategy) — how the Pan-Organ checkpoint used in every benchmark row is produced
- [Baseline Benchmark Protocol](15-baseline-benchmark-protocol) — full details of the metric implementation sketched here
- [Ablation and Scaling Studies](16-ablation-and-scaling-studies) — the 14-variant system behind "w/o Rank" and tier scaling
- [Cross-Cohort Boundary Analysis](17-cross-cohort-boundary-analysis) — deep dive into the Myeloid/MS rows where baselines win
- [Figures and Measured Results](29-figures-and-measured-results) — every figure traced to its JSON source