

This page documents the full reproduction path from a bare clone of the repository to the seven publication figures, centered on the master orchestration script `scripts/run_experiments.py`. It covers the six-stage execution order, the exact artifacts each stage produces, the three-layer resumability architecture that makes interruption safe, and the final figure-generation step. The reproduction pipeline is deliberately designed for consumer hardware (RTX 4060 8 GB / 32 GB RAM) and can be stopped at any point with `Ctrl+C` and resumed with zero lost progress — this claim is not aspirational but enforced by code at three distinct layers.

Sources: [run_experiments.py](scripts/run_experiments.py#L1-L11), [train.py](src/scbridge_fm/train.py#L113-L118)

## Pipeline at a Glance

The single command `python scripts/run_experiments.py` executes the entire suite. The script self-identifies as the "Master RTX 4060 experiment suite (Fully Epoch-Level & Stage-Level Resumable)" and enumerates six numbered stages in its docstring: multi-organ pretraining with scaling law, cross-platform benchmarks on three human organs, full architectural/alignment/fine-tuning ablations, few-shot label efficiency curve, biological validation (marker hit rate, in-silico knockout, open-set discovery), and curated demo `.h5ad` slice export for the Web Workbench. Internally, `main()` at line 119 executes these as sections labeled `[0/6]` through `[6/6]`, with a `_save_summary` call after every meaningful result so the intermediate `experiment_summary.json` is always current.

Sources: [run_experiments.py](scripts/run_experiments.py#L1-L11), [run_experiments.py](scripts/run_experiments.py#L119-L146)

```mermaid
flowchart TD
    A["python scripts/run_experiments.py"] --> B["[0/6] Export demo .h5ad slices<br/>(750/700/700 cells, seed=42)"]
    B --> C["[1/6] Load 5 atlases into RAM<br/>build HVG vocabs 512/1024/2048"]
    C --> D["[2/6] Stage-1 Pretraining<br/>Pan-Organ Base + MGM-Only + Single + Light + Large"]
    D --> E["[3/6] Cross-Platform Benchmarks<br/>hPancreas · Scaling Law · Myeloid · MS CNS"]
    E --> F["[4/6] Ablations + Few-Shot Curve<br/>1% / 5% / 10% / 25% label fractions"]
    F --> G["[5/6] Biological Validation<br/>Marker Hit@10 · KO Screen · Open-Set Holdout"]
    G --> H["[6/6] COMPLETE → outputs/summary/experiment_summary.json"]
    H --> I["python scripts/generate_figures.py<br/>→ outputs/figures/fig1..fig7"]
    D -.->|"Ctrl+C safe"| R["Re-run resumes<br/>from last epoch/stage"]
    R -.-> C
```

Sources: [run_experiments.py](scripts/run_experiments.py#L143-L146), [run_experiments.py](scripts/run_experiments.py#L148-L168), [run_experiments.py](scripts/run_experiments.py#L783)

## Prerequisites and Environment Preparation

The pipeline expects raw datasets under `data/raw/<dataset>/` in a fixed layout: `hpancreas/demo_train.h5ad` and `demo_test.h5ad`, `myeloid/reference_adata.h5ad` and `query_adata.h5ad`, `ms/c_data.h5ad` and `filtered_ms_adata.h5ad`, plus `lung/Lung.h5ad` and `pbmc10k/PBMC_10K.h5ad` atlases. These paths are hardcoded in `main()` at the top of the run and correspond exactly to the entries in `DATASET_FILES`, which carries per-file SHA-256 checksums and sizes — the acquisition step itself belongs to the preceding page. Integrity is therefore verifiable: every `.h5ad` the pipeline opens has a pinned hash in the config registry.

Sources: [run_experiments.py](scripts/run_experiments.py#L129-L137), [configs.py](src/scbridge_fm/configs.py#L78-L156)

Before anything runs, `configure_local_caches()` resolves the project root (overridable via the `SCBRIDGE_ROOT` environment variable, otherwise derived from the package location) and materializes a frozen `ProjectPaths` registry: `data/raw`, `data/processed`, `data/demo`, `checkpoints/`, `outputs/runs`, `outputs/summary`, `outputs/figures`, and `.cache`. Critically, it also redirects Torch, Matplotlib, Numba, HuggingFace, and XDG caches into the project-local `.cache` directory via `os.environ.setdefault`, guaranteeing that a reproduction run never writes outside the workspace. Hardware detection (`detect_hardware()`) then selects the device and prints the RAM/GPU banner that gates tier selection downstream.

Sources: [paths.py](src/scbridge_fm/paths.py#L23-L28), [paths.py](src/scbridge_fm/paths.py#L31-L61), [paths.py](src/scbridge_fm/paths.py#L64-L72), [run_experiments.py](scripts/run_experiments.py#L121-L127)

## Stage-by-Stage Execution Map

Stage `[0/6]` exports compact demo slices: `_export_demo_slice` reads each test `.h5ad`, subsamples to at most 750/700/700 cells with a fixed seed of 42, and writes gzipped copies into `data/demo/` — these are precisely the files the Web Workbench serves. Stage `[1/6]` loads all five atlases as sparse matrices into RAM at once and computes five deterministic HVG vocabularies (pan-organ 512/1024/2048, myeloid 1024, MS 1024) before freeing the matrices. The intermediate stages then proceed as summarized below.

Sources: [run_experiments.py](scripts/run_experiments.py#L87-L101), [run_experiments.py](scripts/run_experiments.py#L143-L168)

| Stage | Section Label | What It Runs | Key Artifacts |
|---|---|---|---|
| 0 | `[0/6]` | Demo slice export (seeded subsampling) | `data/demo/{hpancreas,myeloid,ms}_demo.h5ad` |
| 1 | `[1/6]` | Atlas loading + vocabulary selection (512/1024/2048 genes) | In-memory vocabs; co-expression priors |
| 2 | `[2/6]` | Stage-1 pretraining: Pan-Organ Base (Full + MGM-only), Single-Organ, Light 512, Large 2048 | `checkpoints/pretrain_*.pt` + summary blocks |
| 3 | `[3/6]` | Cross-platform benchmarks: 4 baselines vs Scratch vs Pretrained; scaling law; Myeloid; MS | `checkpoints/scbridge_*.pt`, `outputs/summary/…#cross_platform_benchmarks` |
| 4 | `[4/6]` | 9 systematic ablations + few-shot curve (Scratch vs Pretrained at 4 label fractions) | `outputs/runs/ablation_*.pt`, `fewshot_*.pt` |
| 5 | `[5/6]` | Marker Hit Rate@10, KO screens (beta/alpha/acinar), open-set delta holdout | `outputs/summary/…#{marker_attribution,in_silico_knockout,open_set_discovery}` |
| 6 | `[6/6]` | Wall-clock accumulation and completion banner | Finalized `experiment_summary.json` |

Sources: [run_experiments.py](scripts/run_experiments.py#L143-L146), [run_experiments.py](scripts/run_experiments.py#L584-L625), [run_experiments.py](scripts/run_experiments.py#L780-L783)

Stage 2 is the most expensive. It trains **five distinct pretrained checkpoints**, each gated by an existence check that prints `[RESUME-SKIP]` when the artifact is present: Pan-Organ Base (6 epochs, lr 1e-3) plus an MGM-only variant trained without contrastive loss for the alignment ablation, a Single-Organ (pancreas-only) counterpart, the Light tier over the full multi-organ corpus (8 epochs, lr 1.2e-3), and the Large tier (4 epochs, lr 8e-4, corpus capped at 1400 cells/file with a co-expression prior computed on 7000 cells). Each run's metrics are merged into `summary["pretraining"]` and persisted immediately. The Large checkpoint doubles as the scaling-law flagship — its docstring labels it the "RTX 4060 8GB Flagship Stress Run."

Sources: [run_experiments.py](scripts/run_experiments.py#L176-L235), [run_experiments.py](scripts/run_experiments.py#L237-L297), [run_experiments.py](scripts/run_experiments.py#L299-L329)

## Three-Layer Resumability Architecture

The resumability guarantee is the pipeline's defining engineering property, and it operates at three independent granularities. **Layer 1 — Summary JSON**: `_load_or_init_summary` re-reads `experiment_summary.json` at startup, merges it over a fresh base skeleton (whose keys enumerate all nine result domains), and `_save_summary` writes it atomically via a `.json.tmp` file followed by `replace()` — so even a kill mid-write cannot corrupt prior results. **Layer 2 — Stage-level**: every training block checks whether its final checkpoint file already exists; if so, it loads the checkpoint's embedded `summary` block and prints `[RESUME-SKIP]`, skipping straight to the next stage. **Layer 3 — Epoch-level**: inside `pretrain_foundation_model` and `finetune_cross_platform`, a rolling `<save_path>.resume.pt` checkpoint stores model, optimizer, scheduler, GradScaler state, loss history, cumulative elapsed time, cells seen, and peak VRAM after every completed epoch; the final completed checkpoint is written separately, and its mere existence triggers the fast-path return in subsequent runs.

Sources: [run_experiments.py](scripts/run_experiments.py#L56-L84), [train.py](src/scbridge_fm/train.py#L113-L118), [train.py](src/scbridge_fm/train.py#L146-L153), [train.py](src/scbridge_fm/train.py#L210-L228), [train.py](src/scbridge_fm/train.py#L310-L328)

```mermaid
flowchart TD
    S["Run started<br/>run_experiments.py"] --> T{"experiment_summary.json<br/>parseable?"}
    T -->|"yes"| U["Merge into base skeleton<br/>hardware overwritten fresh"]
    T -->|"corrupt"| V["[WARN] start fresh<br/>checkpoints still usable"]
    U --> W{"Stage final<br/>checkpoint exists?"}
    V --> W
    W -->|"yes"| X["[RESUME-SKIP]<br/>load ckpt summary → next stage"]
    W -->|"no"| Y{"<save_path>.resume.pt<br/>exists?"}
    Y -->|"yes"| Z["Restore model + opt + sched<br/>+ scaler + history + elapsed<br/>continue from epoch N+1"]
    Y -->|"no"| AA["Train from epoch 1"]
    Z --> AB["Save .resume.pt after<br/>each epoch (atomic)"]
    AA --> AB
    AB -->|"final epoch"| AC["Write final checkpoint<br/>(atomic replace)"]
    AB -->|"Ctrl+C / budget hit"| AD["Exit cleanly (code 75)<br/>nothing lost"]
```

Sources: [run_experiments.py](scripts/run_experiments.py#L63-L84), [train.py](src/scbridge_fm/train.py#L210-L232), [train.py](src/scbridge_fm/train.py#L315-L328)

Beyond interruption, two environment variables enable *planned* partial runs: `SCBRIDGE_STOP_AFTER_EPOCHS` caps the epoch count and `SCBRIDGE_TIME_BUDGET_SEC` caps wall-clock time, both checked by `_maybe_stop_for_budget` after a checkpoint has been saved — the process exits cleanly with status code 75 rather than dying mid-epoch, which is exactly why the resume file is always consistent. This turns the suite into a schedulable job: you can partition a multi-hour reproduction into, say, 30-minute slices across sessions on a shared machine.

Sources: [train.py](src/scbridge_fm/train.py#L33-L47)

> [!TIP]
> Layer 2 checks are *conjunction-aware* in subtle places: the Pan-Organ Base block skips only when both `pretrain_panorgan_base.pt` and `pretrain_panorgan_base_mgmonly.pt` exist, and the Myeloid/MS benchmark blocks require both a summary key and the matching fine-tuned `.pt`. If a run died between two paired artifacts, re-running re-executes only the missing half of the pair.

## Experiment Parameter Matrix

All three model tiers are declared as frozen dataclasses in `MODEL_TIERS` and translated into `ScBridgeConfig` objects by `_make_cfg` in the script, toggling `use_rank_encoding` and `use_graph_bias` for the architecture ablations. The tier dimensions (genes × width × depth) are what the scaling-law study sweeps: 512 genes/4 layers/d=128 (Light), 1024 genes/6 layers/d=256 (Base), and 2048 genes/8 layers/d=384, 20.07M parameters (Large).

Sources: [run_experiments.py](scripts/run_experiments.py#L104-L116), [configs.py](src/scbridge_fm/configs.py#L24-L64)

| Training Run | Tier | Epochs | LR | Batch/Accum | Alignment | Purpose |
|---|---|---|---|---|---|---|
| Pan-Organ Base pretrain | Base | 6 | 1e-3 | tier default | — | Foundation (MGM + InfoNCE) |
| Pan-Organ MGM-only pretrain | Base | 6 | 1e-3 | tier default | — | Ablation reference (no contrastive) |
| Single-Organ pretrain | Base | 6 | 1e-3 | tier default | — | Pretraining-source ablation |
| Light pretrain | Light | 8 | 1.2e-3 | tier default | — | Scaling law point (512 genes) |
| Large pretrain | Large | 4 | 8e-4 | tier default | — | Scaling law point (2048 genes) |
| hPancreas Scratch FT | Base | 10 | 5e-4 | 64 | CORAL | No-pretrain benchmark |
| hPancreas Pretrained FT | Base | 10 | 3.5e-4 | 64 | CORAL | Primary benchmark |
| hPancreas Light FT | Light | 12 | 4.5e-4 | 64 | CORAL | Scaling law FT |
| hPancreas Large FT | Large | 8 | 2.5e-4 | 32 × 2 | CORAL | Scaling law FT |
| Myeloid / MS Scratch & Pretrained FT | Base | 10 | 5e-4 / 3.5e-4 | 64 | CORAL | Cross-cohort benchmarks |
| Ablations (9 configs) | Base | 8 | 3.5e-4 (4e-4 for PEFT) | 64 | CORAL/MMD/DANN/none | Component attribution |
| Few-shot (1–25%) | Base | 12 | 5e-4 / 3.5e-4 | 48 | CORAL | Label-efficiency curve |

Sources: [run_experiments.py](scripts/run_experiments.py#L194-L209), [run_experiments.py](scripts/run_experiments.py#L367-L399), [run_experiments.py](scripts/run_experiments.py#L402-L435), [run_experiments.py](scripts/run_experiments.py#L592-L624), [run_experiments.py](scripts/run_experiments.py#L629-L639)

Stage 4's ablation loop wraps `finetune_cross_platform` in a small helper `_run_ablation` whose resume key is the human-readable label itself (e.g. `"w/o Domain Alignment (CE Only)"`); the slug form of that label names the per-run checkpoint under `outputs/runs/`. The nine variants isolate pretraining source (single-organ, MGM-only), alignment loss (none, RBF-MMD, DANN), architecture (graph bias off, rank encoding off), head design (linear instead of cosine-prototypical, no class-balanced weights), and parameter efficiency (linear probe, LoRA r=8, LoRA r=16 vs full fine-tuning). The 100% label row of the few-shot curve is *not* retrained — it reuses the Stage-3 scratch and pretrained metrics verbatim, guaranteeing consistency between the two figures that consume them.

Sources: [run_experiments.py](scripts/run_experiments.py#L592-L625), [run_experiments.py](scripts/run_experiments.py#L648-L653)

Stage 5 produces the biological claims. Marker attribution compares Mean Hit Rate@10 against the canonical marker knowledge base for Deep MLP, Scratch, and Full models; the in-silico knockout screen perturbs up to 120 test cells per pancreatic subtype (beta, alpha, acinar) with 25 random-gene control knockouts per gene to compute fold enrichment and a p-value; and the open-set experiment rebuilds a benchmark split with pancreatic `delta` cells completely removed from train/val, fine-tunes on the reduced class set, then evaluates novelty AUROC/AUPRC and top DEGs on the held-out subtype. Each sub-result is written to the summary JSON immediately after computation.

Sources: [run_experiments.py](scripts/run_experiments.py#L655-L698), [run_experiments.py](scripts/run_experiments.py#L700-L718), [run_experiments.py](scripts/run_experiments.py#L720-L778)

## Finalizing: From Summary JSON to Publication Figures

A completed run leaves a single canonical artifact: `outputs/summary/experiment_summary.json`, whose top-level keys (`hardware`, `pretraining`, `cross_platform_benchmarks`, `ablations_hpancreas`, `scaling_law_hpancreas`, `few_shot_hpancreas`, `marker_attribution`, `in_silico_knockout`, `open_set_discovery`, `total_wall_sec`) map one-to-one onto the figures. Running `python scripts/generate_figures.py` consumes this JSON read-only and emits the seven 300-DPI figures into `outputs/figures/` — for example, `fig1_cross_platform_benchmarks.py` renders Macro-F1 and Rare Recall grouped bars per organ from the `cross_platform_benchmarks` block. The separate `scripts/benchmark_gptcelltype_32b.py` produces the companion `gptcelltype_32b_benchmark.json` for the LLM naming study. Note that the fine-tuned checkpoints produced here are also what the serving side expects: `ScBridgePipeline.select_default_checkpoint` explicitly raises `FileNotFoundError` telling you to run either `download_weights.py` or `run_experiments.py` when `checkpoints/` is empty — reproduction and deployment share the same artifact namespace.

Sources: [run_experiments.py](scripts/run_experiments.py#L64-L74), [run_experiments.py](scripts/run_experiments.py#L780-L781), [generate_figures.py](scripts/generate_figures.py#L1-L23), [generate_figures.py](scripts/generate_figures.py#L44-L62), [pipeline.py](src/scbridge_fm/pipeline.py#L82-L85)

## Common Reproduction Scenarios

Because every unit of work is keyed by a filesystem or JSON check, most failure modes resolve by simply re-running the same command. The table below maps the symptoms you are most likely to encounter to their verified mechanisms.

| Scenario | What Happens on Re-Run | Relevant Mechanism |
|---|---|---|
| `Ctrl+C` mid-pretraining epoch | Restores epoch N+1 from `.resume.pt` including optimizer/scheduler state | [train.py#L210-L228](src/scbridge_fm/train.py#L210-L228) |
| Kill during summary write | `.json.tmp` discarded; prior JSON intact | [run_experiments.py#L56-L60](scripts/run_experiments.py#L56-L60) |
| Corrupted `experiment_summary.json` | `[WARN]` + fresh skeleton; finished checkpoints still recognized by Layer 2 | [run_experiments.py#L75-L84](scripts/run_experiments.py#L75-L84) |
| Ablation died after 3 of 9 variants | Recorded labels print `[RESUME-SKIP]` with their F1; only missing ones run | [run_experiments.py#L592-L595](scripts/run_experiments.py#L592-L595) |
| Shared machine, limited session | Set `SCBRIDGE_TIME_BUDGET_SEC`; exits with code 75 after a checkpoint save | [train.py#L33-L47](src/scbridge_fm/train.py#L33-L47) |
| Re-running demo export while slices exist | `[RESUME-SKIP]` per file; no re-subsampling | [run_experiments.py#L87-L90](scripts/run_experiments.py#L87-L90) |

> [!TIP]
> To force a clean re-execution of a single stage, delete only that stage's final checkpoint (e.g. `checkpoints/pretrain_panorgan_light.pt`) — but also remove the matching `.resume.pt` and the corresponding key inside `experiment_summary.json`, since Layers 1–3 are consulted independently and a leftover key would skip the recompute despite the deleted checkpoint.

## Suggested Reading Progression

To operate the pipeline you only need this page plus its two neighbors. Start with [Dataset and Weight Acquisition](27-dataset-and-weight-acquisition) to materialize the SHA-256-verified `data/raw/` layout that stage `[1/6]` requires. After a successful run, continue to [Figures and Measured Results](29-figures-and-measured-results) for the interpretation of the generated PNGs, and to [Testing Strategy](30-testing-strategy) to see how the pipeline's core modules are regression-guarded. For the design rationale behind what these stages measure, the natural next steps are [Resumable Budget Training](14-resumable-budget-training) for the checkpointing engine, [Baseline Benchmark Protocol](15-baseline-benchmark-protocol) for stage `[3/6]`, and [Ablation and Scaling Studies](16-ablation-and-scaling-studies) for stage `[4/6]`. If your goal is inference rather than reproduction, jump to [FastAPI Workbench Server](24-fastapi-workbench-server), which consumes the same `checkpoints/` artifacts through the `ScBridgePipeline` class.
