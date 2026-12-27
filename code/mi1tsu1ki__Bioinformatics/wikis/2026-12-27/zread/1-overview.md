

This page introduces **scBridge-FM**, a cross-platform single-cell transcriptomic foundation model bundled with an interactive biological analysis workbench. Here you will learn what the project does, how its repository is organized, and where to go next in this documentation. Everything on this page is descriptive — no setup steps yet. When you are ready to install and run the system, continue to [Quick Start](2-quick-start).

Sources: [README.md](/README.md#L1-L6), [pyproject.toml](/pyproject.toml#L6-L17)

## What Is scBridge-FM?

scBridge-FM (version 0.1.0, MIT licensed) is a self-supervised gene-token foundation model for **cross-sequencing-platform scRNA-seq annotation, marker attribution, and in-silico perturbation**. In practical terms, the system can: automatically assign cell-type labels to single-cell RNA data collected from different sequencing platforms; explain *which genes* drove each prediction using Integrated Gradients attribution; simulate gene knockouts *in silico* to explore causal effects without wet-lab experiments; and optionally consult a local large language model (Ollama) to help name newly discovered cell populations.

A defining design constraint is **consumer-grade hardware**: the architecture targets 8 GB GPUs and Apple Silicon laptops by replacing the quadratic $O(G^2)$ attention over genes with a linear-complexity co-expression backbone ("BioGraph-ISAB"). It is a course-design research prototype — its biological outputs are demonstrations, not clinical advice.

Sources: [pyproject.toml](/pyproject.toml#L6-L11), [README.md](/README.md#L10-L16), [README.md](/README.md#L155-L157)

## Key Capabilities at a Glance

| Capability | What It Does | Primary Entry Point |
| :--- | :--- | :--- |
| **Cell Annotation** | Labels cells across organs/platforms with a cosine-prototype head (Light/Base/Large tiers) | `scbridge annotate` / Web Tab 1 |
| **Marker Attribution** | Ranks genes by Integrated Gradients importance per cell type | `scbridge attribute` / Web Tab 2 |
| **In-Silico Knockout** | Simulates single/double gene knockouts and measures latent-space drift | `scbridge perturb` / Web Tab 3 |
| **Open-Set Discovery** | Flags unseen cell populations via cosine + Mahalanobis novelty scores | Pipeline (auto-triggered DEG mining) |
| **GPTCelltype Naming** | Names clusters offline via a marker knowledge base, or via local Ollama 32B LLMs | `scbridge gptcelltype` / script |
| **Benchmark Dashboard** | Serves pre-measured experiment JSON results and 300 DPI figures | Web Tab 5 |
| **Hardware Adaptivity** | Auto-detects CUDA / Apple MPS / CPU and picks a safe model tier + precision | Automatic at startup |

Sources: [README.md](/README.md#L10-L16), [cli.py](/src/scbridge_fm/cli.py#L14-L48), [README.md](/README.md#L189-L197)

## How the Repository Is Organized

The repository follows a deliberate **three-layer separation**: *interfaces* (how you talk to the system), a *core library* (what the system computes), and *reproducibility assets* (how results are verified). A single class — `ScBridgePipeline` — acts as the shared engine behind every interface, so CLI results and Web results are produced by identical code paths.

```text
Bioinformatics/
├── app/                        # INTERFACE LAYER
│   ├── server.py               # FastAPI backend + auto browser launch
│   └── static/                 # Zero-CDN workbench (HTML/CSS/Canvas JS)
├── src/scbridge_fm/            # CORE LIBRARY
│   ├── pipeline.py             # ScBridgePipeline — shared inference engine
│   ├── model.py                # BioGraph-ISAB backbone, LoRA, prototype head
│   ├── train.py                # Two-stage training engine, resumable runs
│   ├── interpret.py            # Integrated Gradients + knockout engine
│   ├── markers.py              # Canonical marker knowledge base
│   ├── ollama_bio.py           # Local LLM client (32B text models)
│   ├── configs.py / hardware.py / paths.py / data.py / losses.py
│   └── baselines.py            # PCA+kNN, LogReg, SVM, Deep MLP
├── scripts/                    # REPRODUCIBILITY
│   ├── download_weights.py     # Pull 5 verified checkpoints (SHA256)
│   ├── download_datasets.py    # Fetch 5 public atlases (71,658 cells)
│   ├── run_experiments.py      # Re-run all experiments (resumable)
│   └── generate_figures.py     # Regenerate all 7 paper figures
├── data/demo/                  # 3 ready-to-use .h5ad demo slices
├── outputs/                    # 7 figures + measured JSON summaries
└── tests/                      # Unit tests + FastAPI integration tests
```

The `scbridge` command is registered in `pyproject.toml` as a console entry point, so after installation the CLI, the web server, and the test suite all consume the same `scbridge_fm` package — nothing is duplicated.

Sources: [README.md](/README.md#L33-L72), [pyproject.toml](/pyproject.toml#L16-L24), [server.py](/app/server.py#L45-L61)

## Architecture Overview

The diagram below shows how requests flow through the system. Both the CLI and the Web workbench delegate to the same `ScBridgePipeline`, which coordinates hardware detection, model loading, and interpretability modules.

```mermaid
flowchart TB
    subgraph IF["Interface Layer"]
        CLI["scbridge CLI<br/>(cli.py)"]
        WEB["FastAPI Web Workbench<br/>(app/server.py + static/)"]
    end

    subgraph CORE["Core Library (src/scbridge_fm)"]
        PIPE["ScBridgePipeline<br/>(pipeline.py)"]
        MODEL["ScBridgeFM<br/>BioGraph-ISAB model (model.py)"]
        INTERP["interpret.py<br/>IG attribution · knockout · open-set"]
        MARK["markers.py<br/>canonical marker KB"]
        LLM["ollama_bio.py<br/>local 32B LLM client"]
        HW["hardware.py<br/>CUDA / MPS / CPU detect"]
    end

    subgraph ASSETS["Reproducibility Assets"]
        CKPT["checkpoints (.pt)<br/>download_weights.py"]
        DEMO["data/demo/*.h5ad<br/>3 demo slices"]
        OUT["outputs/<br/>7 figures + measured JSON"]
    end

    CLI --> PIPE
    WEB --> PIPE
    PIPE --> HW
    PIPE --> MODEL
    PIPE --> INTERP
    PIPE --> MARK
    PIPE -.->|optional| LLM
    CKPT --> PIPE
    DEMO --> PIPE
    OUT --> WEB
```

A few principles visible in this diagram are worth anchoring early: **hardware adaptivity** happens first (the pipeline detects your device and selects a safe tier), **model loading is lazy** (checkpoints load on demand per dataset/tier), and **the LLM is optional** — all core functions work fully offline via the built-in marker knowledge base.

Sources: [pipeline.py](/src/scbridge_fm/pipeline.py#L49-L56), [pipeline.py](/src/scbridge_fm/pipeline.py#L31-L46), [cli.py](/src/scbridge_fm/cli.py#L51-L79), [server.py](/app/server.py#L26-L33)

## Supported Datasets and Model Tiers

The project ships with three lightweight demo slices in `data/demo/` so you can try every feature immediately, while the full experiments use five public human single-cell atlases (71,658 cells total):

| Public Atlas | Biological Task | Cells | Genes | Cross-Platform Split |
| :--- | :--- | :---: | :---: | :--- |
| **Human Pancreas** | Cross-platform islet annotation | 14,818 | 3,000 | 10,600 ref (13 types) → 4,218 query (10 known + 1 unseen) |
| **Pan-Cancer Myeloid** | Tumor-infiltrating myeloid immunity | 13,178 | 3,000 | 9,748 ref (77 batches) → 3,430 query (24 batches) |
| **Multiple Sclerosis** | Healthy CNS → lesion migration | 21,312 | 3,000 | 7,844 healthy → 13,468 MS lesions |
| Human Lung | Stage-1 pretraining only | 10,360 | 16,327 | 4 batches, unsupervised |
| PBMC 10K | Stage-1 pretraining only | 11,990 | 3,346 | 2 batches, unsupervised |

To match different hardware, three model tiers are pre-trained per organ. The `Light` tier is explicitly recommended for 8 GB Macs/CPU:

| Tier | Genes / Layers / Params | Checkpoint Size | Target Hardware |
| :--- | :--- | :---: | :--- |
| `Light` | 512 / 4 layers / 1.22M | 6.72 MB | 8 GB Apple MPS / CPU |
| `Base` | 1024 / 6 layers / 6.83M | 34 MB | MPS 16 GB+ / GPU |
| `Large` | 2048 / 8 layers / 20.07M | 108.85 MB | Discrete GPU |

Sources: [README.md](/README.md#L22-L28), [README.md](/README.md#L108-L114)

## See It in Action

The Web workbench renders UMAP cell atlases, attribution dot plots, knockout trajectories, and benchmark dashboards using native HTML5 Canvas — no external CDN, so it runs fully offline. These are real interface captures shipped in the repository:

![Web workbench UMAP tab](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab1_umap.png?raw=true)

![Marker attribution tab](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab2_markers.png?raw=true)

![In-silico knockout tab](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab3_knockout.png?raw=true)

![Benchmark dashboard tab](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab5_benchmarks.png?raw=true)

All headline numbers on the dashboard come from pre-measured JSON files in `outputs/summary/`, not from live recomputation — meaning the dashboard loads instantly and is fully reproducible.

Sources: [server.py](/app/server.py#L26-L33), [README.md](/README.md#L41-L44)

## Headline Measured Results

The README documents honest, locally measured benchmarks (RTX 4060 Laptop 8 GB). Two findings matter most for a newcomer's mental model. First, on the flagship Human Pancreas cross-platform task, the pre-trained **Pan-Organ Base** model reaches 96.82% accuracy with strong batch-mixing (0.9411), competitive with classical baselines while adding biological interpretability. Second, and more surprising, the ablation study shows the **co-expression graph prior is the single most load-bearing component**: removing it collapses Macro-F1 from 91.65% to 77.23% (−14.42 pp) and rare-cell recall from 85.71% to 47.62% (−38.09 pp). The project is also transparent about limits — on the harder Myeloid and MS cohorts, simple linear baselines can still win on closed-set Macro-F1 under this lightweight pretraining corpus.

> [!TIP]
> When reading any benchmark in this documentation, distinguish the *attribution* columns (Marker Hit@10: 45.11% for scBridge-FM vs 36.83% for Deep MLP) from *classification* columns — the model's clearest advantage is biological interpretability, not raw accuracy.

Sources: [README.md](/README.md#L168-L181), [README.md](/README.md#L183-L187)

## Where to Go Next

The recommended reading path for beginners, based on the catalog structure:

1. **[Quick Start](2-quick-start)** — install the environment, download a checkpoint, and run your first `scbridge annotate` command.
2. **[Web Workbench Tour](3-web-workbench-tour)** — a guided walkthrough of the four interface tabs shown above.
3. **[CLI Workflows](4-cli-workflows)** — scripted, reproducible analysis pipelines using the `scbridge` commands.
4. **[Architecture Overview](5-architecture-overview)** — a deeper look at how the interface, pipeline, and model layers interact.
5. **[Comparison with scGPT and Geneformer](6-comparison-with-scgpt-and-geneformer)** — how this project's design philosophy differs from mainstream single-cell foundation models.

If you prefer to go straight to the machinery, the **Model Core** section ([BioGraph-ISAB Linear Attention](7-biograph-isab-linear-attention), [Gene Tokenization and Rank Encoding](8-gene-tokenization-and-rank-encoding)) explains the backbone that produced the results above. For the fastest hands-on experience with zero downloads, the demo slices in `data/demo/` work with every CLI command out of the box.
