

This page maps the complete runtime and code architecture of **scBridge-FM** — a cross-platform single-cell transcriptomic foundation model with an in-silico gene perturbation workbench (`scbridge_fm` v0.1.0). It is written for intermediate developers who want a mental model of how the ~14 Python modules, the FastAPI server, and the zero-CDN web UI compose into one system before diving into individual subsystems.

Sources: [__init__.py](/src/scbridge_fm/__init__.py#L1-L4), [README.md](/README.md#L1-L8)

## Design Principles Behind the Architecture

Four verifiable constraints shaped every layer of this codebase. **Consumer-GPU budget**: the system explicitly targets 8 GB VRAM machines, which is why the attention core replaces dense $O(G^2)$ token attention with a program-bottleneck design and why the largest components carry gradient checkpointing flags. **Single composition root**: all business capability is funneled through one facade class, `ScBridgePipeline`, so that both frontends (CLI and web) share identical inference semantics. **Graceful degradation**: optional dependencies like the local Ollama LLM fall back to a deterministic offline knowledge base rather than failing. **Hermetic reproducibility**: all third-party caches are redirected into a project-local `.cache` directory, datasets carry SHA256 checksums, and long trainings can be suspended and resumed via exit-code contracts.

Sources: [model.py](/src/scbridge_fm/model.py#L15-L33), [pipeline.py](/src/scbridge_fm/pipeline.py#L49-L56), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L1-L7), [paths.py](/src/scbridge_fm/paths.py#L64-L72)

The practical consequence for readers: you can trace any user-facing capability (annotate, attribute, perturb, name) as a short path `frontend → ScBridgePipeline → domain module → model.py`. Nothing bypasses the facade.

Sources: [cli.py](/src/scbridge_fm/cli.py#L51-L80), [server.py](/app/server.py#L26-L33)

## System Layer Map

The repository follows a five-layer dependency discipline. Arrows below reflect **verified import statements** — `model.py` and `losses.py` are pure PyTorch leaves with zero internal imports, which keeps the numerical core portable and testable in isolation.

```mermaid
flowchart TB
    subgraph PRES["Presentation Layer"]
        CLI["cli.py<br/>scbridge subcommands"]
        SRV["app/server.py<br/>FastAPI REST + static mount"]
        STATIC["app/static/<br/>Canvas workbench UI"]
    end
    subgraph ORCH["Orchestration Layer"]
        PIPE["pipeline.py — ScBridgePipeline<br/>model cache / tier selection / checkpoint rebuild"]
    end
    subgraph DOMAIN["Domain Services"]
        INTERP["interpret.py<br/>Integrated Gradients · Knockout · Open-set"]
        MARK["markers.py<br/>Canonical marker KB (leaf)"]
        OLL["ollama_bio.py<br/>Ollama 32B client"]
        TRAIN["train.py<br/>Stage-1 / Stage-2 engines"]
        BASE["baselines.py<br/>PCA+kNN · LogReg · SVM · MLP"]
    end
    subgraph CORE["Model Core (pure leaves)"]
        MODEL["model.py<br/>ScBridgeFM · ISAB · LoRA · Proto head"]
        LOSS["losses.py<br/>MGM+PCC · InfoNCE · CORAL · MMD"]
    end
    subgraph INFRA["Infrastructure Layer"]
        HW["hardware.py<br/>CUDA / MPS / CPU probe"]
        PATHS["paths.py<br/>.cache isolation"]
        CONF["configs.py<br/>tiers + dataset registry"]
        DATA["data.py<br/>h5ad corpus + co-expression prior"]
    end
    CLI --> PIPE
    SRV --> PIPE
    STATIC -.->|HTTP fetch| SRV
    PIPE --> MODEL
    PIPE --> INTERP
    PIPE --> MARK
    PIPE --> OLL
    PIPE --> DATA
    PIPE --> HW
    PIPE --> PATHS
    TRAIN --> MODEL & LOSS & BASE & INTERP & DATA & HW
    BASE --> DATA & LOSS
    INTERP --> MODEL & MARK & HW
    OLL --> MARK
    DATA --> MARK
```

Sources: [cli.py](/src/scbridge_fm/cli.py#L9-L12), [server.py](/app/server.py#L26-L28), [pipeline.py](/src/scbridge_fm/pipeline.py#L15-L28), [train.py](/src/scbridge_fm/train.py#L17-L28), [baselines.py](/src/scbridge_fm/baselines.py#L19-L20), [interpret.py](/src/scbridge_fm/interpret.py#L15-L17), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L18), [data.py](/src/scbridge_fm/data.py#L15)

### Module Responsibility Matrix

| Module | Layer | Responsibility | Depends on |
| :--- | :--- | :--- | :--- |
| `model.py` | Core | `ScBridgeFM` transformer, ISAB attention, dual-channel encoder, LoRA, cosine prototype head | torch only |
| `losses.py` | Core | Masked reconstruction, InfoNCE, CORAL, RBF-MMD, class weights | torch only |
| `data.py` | Infrastructure | h5ad loading, RAM-resident corpus, gene-mask, co-expression graph | `markers` |
| `hardware.py` | Infrastructure | Device detection, VRAM probe, AMP context, batch-size recommendation | torch |
| `configs.py` | Infrastructure | Frozen `ModelTierConfig` registry, remote dataset manifest with SHA256 | — |
| `paths.py` | Infrastructure | Project root resolution, cache redirection into `.cache` | stdlib |
| `train.py` | Domain | Two-stage training, resumable budget stops, joint evaluation | core + domain |
| `baselines.py` | Domain | Classical benchmark methods and the shared scoring protocol | `data`, `losses` |
| `interpret.py` | Domain | Integrated Gradients, in-silico knockout, open-set novelty | `model`, `markers`, `hardware` |
| `markers.py` | Knowledge | Curated canonical marker dictionary + deterministic offline naming | — |
| `ollama_bio.py` | Knowledge | Optional local LLM naming with VRAM release and KB fallback | `markers`, httpx |
| `pipeline.py` | Orchestration | Facade: checkpoint loading, tier selection, all four capabilities | most modules |
| `cli.py` / `server.py` | Presentation | argparse entry / FastAPI entry over the same facade | `pipeline` |

Sources: [model.py](/src/scbridge_fm/model.py#L1-L12), [losses.py](/src/scbridge_fm/losses.py#L1-L8), [configs.py](/src/scbridge_fm/configs.py#L1-L7), [pipeline.py](/src/scbridge_fm/pipeline.py#L31-L46)

## Infrastructure Layer: The Fixed Foundation

`paths.py` resolves the project root from the `SCBRIDGE_ROOT` environment variable (falling back to a two-level-parents derivation from the file location) and constructs a frozen `ProjectPaths` record covering `data/raw`, `data/processed`, `data/demo`, `checkpoints`, `outputs/{runs,summary,figures}`, and `.cache`. Crucially, `configure_local_caches()` rewrites `TORCH_HOME`, `MPLCONFIGDIR`, `NUMBA_CACHE_DIR`, `HF_HOME`, and `XDG_CACHE_HOME` so no library writes outside the workspace — both entrypoints (`cli.py` line 15, `server.py` line 30) call it before anything else.

Sources: [paths.py](/src/scbridge_fm/paths.py#L23-L72), [cli.py](/src/scbridge_fm/cli.py#L14-L15), [server.py](/app/server.py#L30)

`hardware.py` produces a `HardwareProfile` dataclass describing OS, architecture, device (`cuda` / `mps` / `cpu`), VRAM, system RAM, BF16 support, and a **recommended tier** plus batch size. Detection follows a strict preference chain — explicit `prefer_device` override → CUDA → Apple MPS → CPU — with graceful downgrades when a preferred backend is unavailable. This single profile drives checkpoint tier selection and per-batch sizing throughout inference.

Sources: [hardware.py](/src/scbridge_fm/hardware.py#L16-L32), [hardware.py](/src/scbridge_fm/hardware.py#L70-L90)

`configs.py` declares the three frozen architecture tiers that the rest of the system references by name:

| Tier | Genes | d_model | Layers / Heads | Grad Checkpoint | Batch / Accum | Scale |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `light` | 512 | 128 | 4 / 4 | no | 64 / 1 | ~1.22M params — 8 GB Mac / CPU |
| `base` | 1024 | 256 | 6 / 8 | yes | 64 / 1 | ~6.83M params — 16 GB+ MPS / GPU |
| `large` | 2048 | 384 | 8 / 8 | yes | 32 / 2 | ~20.07M params — RTX 4060 8GB BF16 |

Sources: [configs.py](/src/scbridge_fm/configs.py#L9-L64), [README.md](/README.md#L108-L114)

The same file also embeds `DATASET_FILES`, a manifest of five public human single-cell atlases (pancreas, myeloid, MS, lung, PBMC-10K) annotated with HuggingFace repo IDs, local relative paths, and SHA256 hashes — this is what makes `scripts/download_datasets.py` verifiable and the reproducibility pages trustworthy.

Sources: [configs.py](/src/scbridge_fm/configs.py#L67-L150)

## Model Core: Pure PyTorch Leaves

`model.py` (495 lines) contains the entire neural stack and imports nothing from the rest of the package. Its component inventory:

| Component | Role |
| :--- | :--- |
| `ScBridgeConfig` | Frozen-by-convention dataclass: `n_genes`, `d_model`, `n_layers`, `n_programs=64`, `use_rank_encoding`, `use_graph_bias`, `cosine_scale_init=16` |
| `DualChannelGeneEncoder` | Per-gene tokens from learnable gene-ID embedding + sinusoidal continuous expression MLP + optional gated rank channel (GPU-side argsort rank features) |
| `GraphBiasedSelfAttention` | Two-stage ISAB: M program tokens aggregate all (CLS+G) gene tokens, then tokens query back — $O(G \cdot M)$ via native SDPA; residual co-expression graph message passing with a learned gate (init 0.2); exact CLS→gene attention rollout |
| `TransformerBlock` | Pre-norm (RMSNorm) residual wrapper with rounded SwiGLU FFN |
| `CosinePrototypicalHead` | L2-normalized prototypes with learnable log-scale (clamped 2–64); returns logits **and** raw cosine similarities for open-set scoring |
| `LoRALinear` | Wraps a frozen `nn.Linear` with rank-8 Kaiming-A / zero-B adapters |
| `grad_reverse` | Gradient-reversal hook used for adversarial batch discrimination (DANN) |

Sources: [model.py](/src/scbridge_fm/model.py#L15-L33), [model.py](/src/scbridge_fm/model.py#L81-L122), [model.py](/src/scbridge_fm/model.py#L202-L278), [model.py](/src/scbridge_fm/model.py#L296-L310), [model.py](/src/scbridge_fm/model.py#L281-L293)

> [!TIP]
> `ScBridgeFM` wires `program_tokens` as a learnable `nn.Parameter` shared across the batch and performs Stage A / Stage B with `F.scaled_dot_product_attention` — the linear-complexity claim rests on this bottleneck, and the class can additionally emit an *exact* CLS attention vector via the `(B,1,M) @ (B,M,G)` rollout, which is what the attribution feature consumes downstream.

Sources: [model.py](/src/scbridge_fm/model.py#L127-L171), [model.py](/src/scbridge_fm/model.py#L155-L161)

## Training and Evaluation Services

`losses.py` implements the objective families per training stage. Each function returns its scalar loss plus interpretable component metrics (e.g., separate `mse` and `corr` values), which `train.py` logs verbatim.

| Loss | Stage | Mechanism |
| :--- | :--- | :--- |
| `masked_gene_reconstruction_loss` | Stage-1 | Weighted MSE (non-expressed genes weighted ×2) + Pearson-correlation regularizer at 0.15 on masked tokens |
| `info_nce_contrastive_loss` | Stage-1 | Symmetric NT-Xent between two dropout-perturbed views, τ = 0.15 |
| `coral_alignment_loss` / `rbf_mmd_alignment_loss` | Stage-2 | Cross-platform feature alignment (covariance matching / kernel mean matching) |
| `build_class_weights` | Stage-2 | Rare-subtype rebalancing for the prototype head |

Sources: [losses.py](/src/scbridge_fm/losses.py#L10-L32), [losses.py](/src/scbridge_fm/losses.py#L35-L45), [train.py](/src/scbridge_fm/train.py#L21-L27)

`train.py` (754 lines) hosts the Stage-1 and Stage-2 engines plus two notable robustness mechanisms. **Resumable budgeting**: `_maybe_stop_for_budget` cleanly exits with code **75** when either `SCBRIDGE_STOP_AFTER_EPOCHS` or `SCBRIDGE_TIME_BUDGET_SEC` is reached — an external driver script can relaunch the process and continue from the saved checkpoint, enabling wall-clock-bounded long experiments. **Measured-gene masking**: `_sample_gene_mask` biases masking probability toward expressed genes (`nz_p ≤ 0.45`, `z_p ≥ 0.08`) and guarantees at least one masked position per cell, all vectorized on-GPU.

Sources: [train.py](/src/scbridge_fm/train.py#L33-L47), [train.py](/src/scbridge_fm/train.py#L50-L71)

`baselines.py` supplies the comparison classes (Scanpy PCA+kNN, Logistic Regression, Linear SVM, Deep MLP) and the shared `evaluate_predictions` scorer, which deliberately computes Macro-F1 **only over classes present in the test cohort** — documented as the Nature Methods scGPT protocol — and flags rare types as the bottom 30% by training frequency. All methods, including scBridge-FM itself, are scored through this one function, keeping benchmark pages comparable.

Sources: [baselines.py](/src/scbridge_fm/baselines.py#L1-L20), [baselines.py](/src/scbridge_fm/baselines.py#L23-L36)

## Interpretability and Knowledge Layer

`interpret.py` provides three analysis services that operate purely on a loaded `ScBridgeFM`: `compute_integrated_gradients_scbridge` accumulates gradients over 12 linearly-spaced interpolation alphas (plus CLS-attention accumulation), `run_in_silico_knockout` performs single/double gene ablation, and open-set discovery combines head outputs into novelty scores.

Sources: [interpret.py](/src/scbridge_fm/interpret.py#L1-L17), [interpret.py](/src/scbridge_fm/interpret.py#L20-L45)

The knowledge layer is split into a deterministic and an optional-probabilistic half. `markers.py` is a curated dictionary `CANONICAL_MARKERS` mapping normalized cell-type keys to authoritative human gene panels across pancreas, immune, and lung lineages — a **leaf module** with no internal dependencies, which is why `data.py` can safely import it for annotation-column heuristics. `ollama_bio.py` wraps a local Ollama server at `http://127.0.0.1:11434`, probing available models from a preferred list (`qwen2.5:32b`, `deepseek-r1:32b`, …), releasing VRAM with `keep_alive=0` after inference, and — per its module contract — degrading silently to the offline marker KB when the server is unreachable.

Sources: [markers.py](/src/scbridge_fm/markers.py#L1-L11), [data.py](/src/scbridge_fm/data.py#L15-L16), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L1-L27), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L30-L38)

## Orchestration: `ScBridgePipeline` as the Composition Root

`pipeline.py` (349 lines) is the single entrypoint both frontends consume. Its constructor fixes the environment in one shot: cache configuration, hardware detection, torch device, and a lazily-filled model cache keyed by `"{dataset}:{tier}"` so repeated web requests never re-load weights.

Sources: [pipeline.py](/src/scbridge_fm/pipeline.py#L49-L101)

Checkpoint handling is the most architecturally interesting part. `load_checkpoint` reconstructs a run from a single `.pt` payload: it rebuilds `ScBridgeConfig` from the stored dict, re-attaches the co-expression graph bias tensor, re-creates the prototypical head when `n_classes > 0`, and re-applies LoRA adapters **before** `load_state_dict` — meaning weights, architecture variant, and fine-tuning mode travel together in one file.

> [!TIP]
> This "rebuild-then-load" contract (with `strict=False`) is what allows the same lightweight checkpoint to run on CPU, MPS, and CUDA without serialization-side device pinning, and why `download_weights.py` can ship just five `.pt` files instead of full model definitions.

Sources: [pipeline.py](/src/scbridge_fm/pipeline.py#L31-L46)

Tier selection follows the hardware profile: a `recommended_tier` of `large` prefers `base → large → light`, otherwise `base → light` or `light → base`, and only then falls back to any matching checkpoint glob — ensuring the biggest model the machine can safely hold wins. The public capability methods (`system_status`, `annotate_h5ad`, `attribute_cell_type`, `perturb_genes`, `name_genes_gptcelltype`) form the complete surface both the CLI and REST API expose; annotation caps input at 2500 cells via even-spaced downsampling and batches forward passes at `hw.recommended_batch_size`.

Sources: [pipeline.py](/src/scbridge_fm/pipeline.py#L66-L101), [pipeline.py](/src/scbridge_fm/pipeline.py#L103-L130), [cli.py](/src/scbridge_fm/cli.py#L51-L80)

## Presentation Layer: Two Frontends, One Facade

The CLI (`cli.py`, 88 lines) is a thin argparse wrapper: after cache setup it instantiates one `ScBridgePipeline` per invocation and JSON-dumps results, stripping heavy fields like UMAP `points` for terminal readability.

| Command | Delegates to | Output trimming |
| :--- | :--- | :--- |
| `info` / `status` | `pipeline.system_status()` | none |
| `annotate` | `pipeline.annotate_h5ad` | drops `points` |
| `attribute` | `pipeline.attribute_cell_type` | none |
| `perturb` | `pipeline.perturb_genes` (`--use-llm` optional) | drops `umap_vectors` |
| `gptcelltype` | `pipeline.name_genes_gptcelltype` | none |

Sources: [cli.py](/src/scbridge_fm/cli.py#L14-L48), [cli.py](/src/scbridge_fm/cli.py#L51-L80)

The FastAPI server (`server.py`, 255 lines) mirrors the same five capabilities as REST endpoints, adds experiment-dashboard reads, and handles I/O concerns the facade deliberately ignores: a 100 MB upload guard, temp-file staging inside `.cache`, offloading blocking inference via `run_in_threadpool`, memoizing demo annotations in a keyed dict, and mounting `app/static` with explicit JS/CSS MIME overrides for Windows registries.

| Method | Path | Behavior |
| :--- | :--- | :--- |
| GET | `/` | Serves `index.html` with `Cache-Control: no-store` |
| GET | `/api/status` | Hardware status + per-dataset demo/checkpoint availability |
| GET | `/api/summary` | `outputs/summary/experiment_summary.json` + figure listing |
| GET | `/figures/{filename}` | Serves 300-DPI result PNGs from `outputs/figures` |
| POST | `/api/annotate` | Upload or demo h5ad → threadpool annotation + demo cache |
| POST | `/api/attribute` | IG attribution for a cell type |
| POST | `/api/perturb` | Knockout with optional `use_llm` / `ollama_model` |
| POST | `/api/gptcelltype` | Zero-shot naming from a gene list |

Sources: [server.py](/app/server.py#L45-L86), [server.py](/app/server.py#L103-L157), [server.py](/app/server.py#L160-L255)

The frontend itself is three static files (`index.html`, `app.js`, `style.css`) rendering with raw HTML5 Canvas — no external CDN — which is why the server can run fully offline. The workbench visualization layer looks like this in practice:

![Web Workbench UMAP tab](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab1_umap.png?raw=true)

Sources: [app/server.py](/app/server.py#L22-L24), [server.py](/app/server.py#L59-L63), [README.md](/README.md#L38)

## End-to-End Request Flow

The following trace shows a typical annotation request and how each layer participates — note that demo responses are memoized and uploads never touch `checkpoints` or `outputs`:

```mermaid
sequenceDiagram
    participant B as Browser (Canvas UI)
    participant S as FastAPI (server.py)
    participant P as ScBridgePipeline
    participant D as data.py
    participant M as ScBridgeFM (model.py)
    B->>S: POST /api/annotate (h5ad upload or demo key)
    S->>S: 100 MB guard, temp file staged in .cache
    S->>P: annotate_h5ad(...) via run_in_threadpool
    P->>P: get_model — tier auto-select, cached by dataset:tier
    P->>D: load_normalized_h5ad → align_matrix_to_vocab
    P->>M: batched forward (amp_context, recommended_batch_size)
    M-->>P: logits + cosine sims + CLS embeddings
    P-->>S: UMAP points, novelty, class names, matched-gene stats
    S-->>B: JSON response (demo results memoized per dataset/tier/max_cells)
```

Sources: [server.py](/app/server.py#L160-L209), [pipeline.py](/src/scbridge_fm/pipeline.py#L87-L130), [data.py](/src/scbridge_fm/data.py#L15-L16)

## Project Structure at a Glance

```text
Bioinformatics/
├── app/                     # Presentation: FastAPI + static Canvas UI
│   ├── server.py            #   8 endpoints over one global ScBridgePipeline
│   └── static/              #   index.html / app.js / style.css (zero CDN)
├── src/scbridge_fm/         # All Python logic (5-layer package)
├── scripts/                 # Reproduction drivers (download → run → figures)
├── data/demo/               # 3 bundled .h5ad demo slices
├── checkpoints/             # (created at runtime) downloaded .pt weights
├── outputs/
│   ├── figures/             # 7 measured 300-DPI result figures
│   └── summary/             # Raw benchmark / ablation / knockout JSON
├── tests/                   # test_core.py + test_api.py (pytest)
└── start_web.bat / .sh      # One-click launchers
```

Sources: [README.md](/README.md#L32-L72), [paths.py](/src/scbridge_fm/paths.py#L31-L61)

The `outputs/summary/` JSON files deserve architectural mention: the web dashboard reads them directly (`/api/summary`) rather than recomputing experiments, making the serving layer a *reporting* surface over artifacts produced by `scripts/run_experiments.py` — a clean producer/consumer split between the reproduction pipeline and the UI.

Sources: [server.py](/app/server.py#L137-L148), [README.md](/README.md#L43-L44)

## Where to Go Next

This overview established the layer map and composition rules. Recommended progression by depth:

- **Positioning first**: [Comparison with scGPT and Geneformer](6-comparison-with-scgpt-and-geneformer) situates these design choices against established gene-transformer baselines.
- **Model Core** (the `model.py` leaf you just met, dissected): [BioGraph-ISAB Linear Attention](7-biograph-isab-linear-attention), [Gene Tokenization and Rank Encoding](8-gene-tokenization-and-rank-encoding), [LoRA Adapters and Prototype Head](9-lora-adapters-and-prototype-head), [Model Tier Configuration](10-model-tier-configuration).
- **How training engines drive these layers**: [Two-Stage Pretraining Strategy](11-two-stage-pretraining-strategy) and [Resumable Budget Training](14-resumable-budget-training) expand on the exit-code-75 mechanism.
- **Presentation internals**: [FastAPI Workbench Server](24-fastapi-workbench-server), [Zero-CDN Canvas Visualization](25-zero-cdn-canvas-visualization), and [REST API Contract](26-rest-api-contract) detail everything summarized in the endpoint table above.

For a hands-on entry point before the deep dives, revisit [Quick Start](2-quick-start) and [CLI Workflows](4-cli-workflows).
