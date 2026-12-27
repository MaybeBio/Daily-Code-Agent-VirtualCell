

This page documents the **audited artifact layer** of scBridge-FM: the seven 300 DPI publication figures in `outputs/figures/` and the three raw measured-result ledgers in `outputs/summary/`. The guiding principle is zero fabrication — every bar, curve, and annotation in the figures is rendered programmatically from locally measured JSON produced by training and evaluation runs, never hand-typed numbers. This page explains how the artifact pipeline works, what each figure measures, and what the actual recorded values are, so you can verify or regenerate every claim in this documentation.

Sources: [generate_figures.py](/scripts/generate_figures.py#L1-L9), [README.md](/README.md#L38-L40), [run_experiments.py](/scripts/run_experiments.py#L1-L9)

## The Measured-Results Pipeline

The artifact pipeline is a strict **producer → ledger → renderer** chain. `scripts/run_experiments.py` executes the six-stage RTX 4060 experiment suite (pretraining, cross-platform benchmarks, ablations, scaling law, few-shot curves, biological validation) and writes everything into a single `experiment_summary.json` using an atomic write: it serializes to a `.json.tmp` file and then replaces the target, so an interrupted run can never leave a corrupted ledger. `scripts/benchmark_gptcelltype_32b.py` appends the `gptcelltype_32b` section into the same ledger, and `scripts/generate_figures.py` refuses to run at all if the summary is missing — figures are a pure function of measured data.

```mermaid
flowchart LR
    subgraph P["Producers"]
        INS["inspect_datasets.py"] --> DI["dataset_inventory.json"]
        RE["run_experiments.py<br/>stages 0–6, resumable"] --> ES["experiment_summary.json<br/>atomic .tmp → replace"]
        BM["benchmark_gptcelltype_32b.py<br/>offline KB + Ollama 32B"] --> ES
        BM --> GB["gptcelltype_32b_benchmark.json"]
    end
    subgraph R["Renderer"]
        GF["generate_figures.py<br/>7 panel functions"] --> FG["outputs/figures/<br/>fig1 … fig7 · 300 DPI PNG"]
    end
    ES --> GF
```

The renderer is deliberately defensive: each of the seven figure functions reads its section from the summary and returns silently if the section is absent, so a partially-completed experiment run still yields every figure whose data exists. Figures 4 and 5 are the exception — they load **live artifacts** (the `scbridge_hpancreas_base.pt` checkpoint and the raw `demo_train/demo_test.h5ad` splits) rather than JSON alone, because UMAP embedding and expression dot plots require model inference, not just recorded metrics.

Sources: [run_experiments.py](/scripts/run_experiments.py#L44-L48), [generate_figures.py](/scripts/generate_figures.py#L436-L453), [generate_figures.py](/scripts/generate_figures.py#L207-L216), [README.md](/README.md#L102-L115)

> [!TIP]
> The atomic `_save_summary` write (`.json.tmp` → `Path.replace`) combined with `_load_or_init_summary`'s merge-on-load behavior means you can Ctrl+C the multi-hour experiment suite at any epoch and re-run it; the ledger resumes with zero lost progress and never contains a half-written JSON.

## The Summary Ledger Schema

`experiment_summary.json` (8,545 lines in the committed version) uses a fixed top-level schema initialized by `_load_or_init_summary`, which makes the figure-to-data mapping explicit and auditable. A companion file, `dataset_inventory.json`, records per-atlas shape and class-distribution statistics — e.g., Human Pancreas train is 10,600 cells × 3,000 genes across 13 cell types (alpha: 3,136, beta: 2,966 … t_cell: 7), while the query split holds 11 types including an unseen `MHC class II` cluster — which is what makes the "10 known + 1 held-out" open-set framing verifiable.

| Ledger section | Contents | Figure consumer |
| :--- | :--- | :--- |
| `hardware` | Detected device, VRAM, recommended tier/batch | Context header |
| `pretraining` | Per-run config, VRAM, throughput, per-epoch history | fig2, fig3a |
| `cross_platform_benchmarks` | 6 methods × 3 organ cohorts, full per-class F1/recall | fig1 |
| `ablations_hpancreas` | 14 ablation variants incl. LoRA r=8/16 | fig2a |
| `scaling_law_hpancreas` | Light 512 / Base 1024 / Large 2048 metrics | fig2b |
| `few_shot_hpancreas` | Scratch vs. pretrained at 1–100% labels | fig3b |
| `marker_attribution` | Per-class Top-15 genes + marker hit validation | fig5a |
| `in_silico_knockout` | Single/double knockout shifts, enrichment, p-values | fig6 |
| `open_set_discovery` | Held-out delta AUROC/AUPRC + Wilcoxon DEGs | fig7a |
| `gptcelltype_32b` | LLM/offline naming accuracy per gene source | fig7b |

Sources: [run_experiments.py](/scripts/run_experiments.py#L50-L79), [experiment_summary.json](/outputs/summary/experiment_summary.json#L1-L15), [dataset_inventory.json](/outputs/summary/dataset_inventory.json#L1-L85), [generate_figures.py](/scripts/generate_figures.py#L436-L453)

## Figure Catalog: Benchmark and Training Panels

**Fig 1 — Cross-Platform Benchmarks** renders six methods (Scanpy-style PCA+kNN, LogReg, Linear SVM, Deep MLP, scBridge-FM Scratch, scBridge-FM Pan-Organ Full) as grouped bars across the three organ cohorts, with paired panels for Macro-F1 and rare-subtype recall. The committed rendering shows scBridge-FM reaching 91.7% Macro-F1 on hPancreas versus 92.8% for a from-scratch Deep MLP — an honest result where the foundation model's advantage appears on cross-cohort generalization (myeloid) and rare-recall robustness rather than in-distribution F1.

![Fig1 Cross-Platform Benchmarks](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig1_cross_platform_benchmarks.png?raw=true)

Sources: [generate_figures.py](/scripts/generate_figures.py#L45-L97), [experiment_summary.json](/outputs/summary/experiment_summary.json#L560-L602), [experiment_summary.json](/outputs/summary/experiment_summary.json#L818-L830)

**Fig 2 — Ablation and Scaling** combines a sorted horizontal ablation chart (Full runs teal, LoRA amber) with a dual-axis scaling panel: Macro-F1 and rare-recall lines over Light(512)→Base(1024)→Large(2048) tiers, overlaid with translucent amber bars for peak pretraining VRAM and a red dotted line marking the 8 GB RTX 4060 ceiling. The measured Large-tier entry records 20,076,234 parameters at 3.62 GB peak VRAM — comfortably inside the consumer-GPU envelope the project targets.

![Fig2 Ablation and Scaling](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig2_ablation_and_scaling.png?raw=true)

Sources: [generate_figures.py](/scripts/generate_figures.py#L100-L165), [experiment_summary.json](/outputs/summary/experiment_summary.json#L4000-L4059), [experiment_summary.json](/outputs/summary/experiment_summary.json#L3461-L3521)

**Fig 3 — Few-Shot and Pretraining Convergence** plots Stage-1 masked-gene imputation Pearson-r curves from each pretraining run's per-epoch `history` array (Pan-Organ Large/Base/Light plus Single-Organ Base) alongside the label-efficiency curve. The measured ledger quantifies the pretraining dividend precisely: at 10% labels, scratch training achieves 26.7% Macro-F1 while the pretrained model reaches 76.9% — a +50.2 point gap that narrows to +10.1 points at 100% labels.

| Labeled fraction | Scratch Macro-F1 | Pretrained Macro-F1 | Δ |
| :--- | :---: | :---: | :---: |
| 1% | 15.0% | 22.5% | +7.5 |
| 5% | 19.1% | 51.6% | +32.5 |
| 10% | 26.7% | 76.9% | +50.2 |
| 25% | 67.9% | 86.5% | +18.6 |
| 100% | 81.5% | 91.7% | +10.1 |

![Fig3 Few-Shot and Pretrain Curves](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig3_few_shot_and_pretrain_curves.png?raw=true)

Sources: [generate_figures.py](/scripts/generate_figures.py#L167-L204), [experiment_summary.json](/outputs/summary/experiment_summary.json#L4060-L4126), [experiment_summary.json](/outputs/summary/experiment_summary.json#L17-L101)

## Figure Catalog: Biological Validation Panels

**Fig 4 — UMAP Domain Alignment** is the only figure generated entirely from live inference: it loads the base checkpoint, samples 1,200 train + 1,200 test cells (seed 42), embeds both raw PCA-30 and model-latent space via UMAP, and renders a 2×2 grid colored by cell type and by platform domain. The before/after comparison makes the domain-alignment effect visually auditable — the same cells, same seed, same projection hyperparameters on both rows.

![Fig4 UMAP Alignment](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig4_umap_alignment_hpancreas.png?raw=true)

Sources: [generate_figures.py](/scripts/generate_figures.py#L207-L267)

**Fig 5 — Marker Attribution** pairs a Hit@10 bar chart ( Integrated-Gradients attribution vs. canonical marker knowledge base) with a classic single-cell dot plot of 14 canonical markers across 10 pancreatic subtypes. The measured attribution hit rates are 45.1% for the full scBridge-FM model against 36.8% for the Deep MLP input-gradient baseline and 33.0% for the scratch model — the headline interpretability claim of the README is literally the value in the ledger.

![Fig5 Marker Attribution and Dotplot](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig5_marker_attribution_and_dotplot.png?raw=true)

Sources: [generate_figures.py](/scripts/generate_figures.py#L270-L320), [experiment_summary.json](/outputs/summary/experiment_summary.json#L5418-L5423), [experiment_summary.json](/outputs/summary/experiment_summary.json#L4127-L4129), [README.md](/README.md#L16-L16)

**Fig 6 — In-Silico Knockout** contrasts canonical-marker knockout latent shifts against 25 random non-marker control genes per cell type, annotating each pair with fold-enrichment and p-value, then plots single-gene vs. double-gene (A+B) synergy shifts. **Fig 7** closes the loop on the open-set story: the left panel bar-plots the top-10 Wilcoxon DEGs of the held-out `delta` cluster (canonical delta markers such as SST, RBP4, HHEX highlighted in teal, with AUROC/AUPRC in the title), while the right panel compares zero-shot cell-type naming accuracy when the offline knowledge base is fed MLP-attributed vs. scBridge-attributed genes.

![Fig6 In-Silico Knockout and Synergy](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig6_in_silico_knockout_and_synergy.png?raw=true)
![Fig7 Open-Set and GPTCelltype 32B](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig7_openset_and_gptcelltype_32b.png?raw=true)

Sources: [generate_figures.py](/scripts/generate_figures.py#L323-L378), [generate_figures.py](/scripts/generate_figures.py#L381-L433)

> [!TIP]
> Because fig4 and fig5 read `data/raw/hpancreas/*.h5ad` and the `.pt` checkpoint directly (not just the JSON), regenerating the full figure set requires the checkpoint from [Dataset and Weight Acquisition](27-dataset-and-weight-acquisition) — the committed PNGs in `outputs/figures/` are the fallback if you only cloned the repository.

## Cross-Platform Benchmark: Verified Numbers

The benchmark ledger stores, for every method × cohort, the full metric suite including per-class F1/recall, scIB integration scores, wall-clock training time, peak VRAM, and inference throughput — enough to reconstruct any derived statistic without re-running. The values below are transcribed directly from the committed ledger; note the instructive failure mode it records: on the unseen-cohort myeloid task, classical baselines collapse to ~0.63 Macro-F1 with zero per-class F1 on more than half the macrophage subtypes, while rare-class recall stays high — exactly the failure signature the prototype head and class-balanced losses target.

| Cohort / Method | Macro-F1 | Rare Recall | Train time |
| :--- | :---: | :---: | :---: |
| hPancreas · PCA+kNN | 0.9263 | 1.000 | 0.48 s |
| hPancreas · Linear SVM | 0.9058 | 0.905 | 14.8 s |
| hPancreas · Deep MLP | 0.9281 | 1.000 | 4.8 s |
| hPancreas · scBridge (Scratch) | 0.8153 | 0.714 | 1,213 s |
| hPancreas · scBridge (Pan-Organ) | 0.9165 | 0.857 | full record |
| Myeloid · PCA+kNN | 0.6309 | 0.912 | 0.37 s |
| Myeloid · Logistic Regression | 0.6457 | 0.880 | — |

Sources: [experiment_summary.json](/outputs/summary/experiment_summary.json#L560-L693), [experiment_summary.json](/outputs/summary/experiment_summary.json#L818-L830), [experiment_summary.json](/outputs/summary/experiment_summary.json#L1055-L1150)

## Ablation and Scaling Telemetry

The ablation ledger is unusually complete for a course project: each of the 14 variants carries its full configuration fingerprint (`finetune_mode`, `alignment_mode`, `use_rank_encoding`, `params_trainable`…) plus per-epoch validation history. Two verified points illustrate the trade-off surface: LoRA r=8 reaches 0.7096 Macro-F1 while training only 89,607 parameters at 1.68 GB peak VRAM (versus 6.8 M trainable / 2.1 GB for full fine-tuning), and LoRA r=16 recovers to 0.7922. Pretraining telemetry is equally instrumented — the Base pan-organ run records 29,520 cells, 2.098 GB peak VRAM, 72.1 cells/s throughput, and a final held-out imputation Pearson r of 0.7682 with its six-epoch convergence curve.

Sources: [experiment_summary.json](/outputs/summary/experiment_summary.json#L3461-L3571), [experiment_summary.json](/outputs/summary/experiment_summary.json#L3573-L3600), [experiment_summary.json](/outputs/summary/experiment_summary.json#L17-L101)

## LLM Naming Benchmarks: Honest Failure Reporting

`gptcelltype_32b_benchmark.json` (1,288 lines) records the dual-mode naming evaluation over 10 pancreatic cell types with a synonym-tolerant semantic matcher. Three measured findings stand out. First, the offline marker knowledge base scores 90% (9/10) on scBridge-attributed genes, failing only on `delta` (predicted alpha) — the LLM-independence claim is backed, not asserted. Second, the committed per-query records include latency and full Chinese-language biological rationales from `deepseek-r1:32b` (per-query latencies of ~160–300 s), so LLM behavior is auditable, not just summarized. Third, and notably honest: the de-novo open-set naming of the held-out delta cluster **failed** — the 32B model answered "Pancreatic Exocrine Cells" (recorded as `correct: false` against truth `delta`), and this failure is preserved verbatim in both the benchmark JSON and the merged ledger rather than being quietly dropped.

Sources: [benchmark_gptcelltype_32b.py](/scripts/benchmark_gptcelltype_32b.py#L20-L37), [gptcelltype_32b_benchmark.json](/outputs/summary/gptcelltype_32b_benchmark.json#L2-L18), [experiment_summary.json](/outputs/summary/experiment_summary.json#L8330-L8470), [experiment_summary.json](/outputs/summary/experiment_summary.json#L8472-L8529)

## Reproducing Every Number on This Page

The full artifact chain is four commands, and the figures are the last, cheapest step. The experiment suite supports epoch-level and stage-level resume; the GPTCelltype benchmark caches per-cell-type predictions and writes incrementally after each query; and figure generation is deterministic given the ledger (fixed seeds 42, fixed palettes, fixed canonical-gene highlight sets). If you only want the pre-computed artifacts, the five convergent checkpoints and both summary JSONs are distributed via GitHub Release `v0.1.0` with SHA256 verification, and the committed figures match them.

```mermaid
flowchart TD
    A["download_datasets.py<br/>5 atlases + SHA256"] --> B["inspect_datasets.py<br/>→ dataset_inventory.json"]
    B --> C["run_experiments.py<br/>stages 0–6 · epoch-resumable"]
    C --> D["experiment_summary.json<br/>atomic .tmp → replace"]
    D --> E["benchmark_gptcelltype_32b.py<br/>optional · incremental save"]
    E --> F["generate_figures.py<br/>fig1–fig7 · 300 DPI"]
    F --> G["pytest -v<br/>verify core + API"]
```

Sources: [README.md](/README.md#L102-L115), [benchmark_gptcelltype_32b.py](/scripts/benchmark_gptcelltype_32b.py#L122-L162), [generate_figures.py](/scripts/generate_figures.py#L222-L239)

## Where to Go Next

The methodology behind each measured number is documented in its own deep-dive page: the benchmark protocol and cohort construction in [Baseline Benchmark Protocol](15-baseline-benchmark-pastice) — see instead [Baseline Benchmark Protocol](15-baseline-benchmark-protocol) and [Cross-Cohort Boundary Analysis](17-cross-cohort-boundary-analysis); the ablation design in [Ablation and Scaling Studies](16-ablation-and-scaling-studies); attribution and knockout methodology in [Integrated Gradients Attribution](18-integrated-gradients-attribution) and [In-Silico Knockout Engine](19-in-silico-knockout-engine); open-set detection in [Open-Set Cell Discovery](20-open-set-cell-discovery); and the LLM evaluation methodology in [LLM versus Offline Naming Benchmarks](23-llm-versus-offline-naming-benchmarks). To verify the serving path that exposes these artifacts through the Web workbench dashboard, continue to [FastAPI Workbench Server](24-fastapi-workbench-server), or proceed to [Testing Strategy](30-testing-strategy) to see how the correctness of this artifact chain is guarded by automated tests.
