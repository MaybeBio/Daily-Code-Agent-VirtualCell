

This page is your hands-on field guide to driving scBridge-FM entirely from a terminal. The repository exposes **two complementary command layers**: the `scbridge` console command for instant, inference-oriented bioinformatics tasks (annotation, marker attribution, virtual gene knockout, cell-type naming), and a set of `scripts/*.py` orchestrators that reproduce the full research pipeline — from raw dataset acquisition through training, benchmarking, and publication figures. By the end of this page you will be able to run every documented command, understand where each one writes its outputs, and recover safely from the most common failure modes.

Sources: [cli.py](src/scbridge_fm/cli.py#L14-L20), [README.md](README.md#L45-L71)

## One Repository, Two Command Layers

scBridge-FM deliberately separates **interactive inference** from **batch reproduction**. The first layer is a single executable, `scbridge`, registered as a console entry point in `pyproject.toml` and implemented with Python's standard `argparse` library — no extra framework to learn. Every subcommand constructs a `ScBridgePipeline` object and delegates to one of its methods, then prints a clean JSON document to stdout, which makes the CLI composable with `jq`, pipes, or other scripts. The second layer lives in `scripts/`: plain Python files you invoke as `python scripts/<name>.py`, each handling one phase of the research workflow (downloading weights or datasets, inspecting data, running the full experiment suite, rendering figures, benchmarking LLMs).

```mermaid
flowchart TB
    subgraph L1["Layer 1 — scbridge console command (inference)"]
        C1["scbridge status"]
        C2["scbridge annotate"]
        C3["scbridge attribute"]
        C4["scbridge perturb"]
        C5["scbridge gptcelltype"]
    end
    subgraph L2["Layer 2 — python scripts/*.py (reproduction)"]
        S1["download_weights.py"]
        S2["download_datasets.py"]
        S3["inspect_datasets.py"]
        S4["run_experiments.py"]
        S5["generate_figures.py"]
        S6["benchmark_gptcelltype_32b.py"]
    end
    P["ScBridgePipeline"]
    CK[("checkpoints/*.pt")]
    SUM[("outputs/summary/*.json")]
    FIG[("outputs/figures/*.png")]
    C1 --> P
    C2 --> P
    C3 --> P
    C4 --> P
    C5 --> P
    P --> CK
    S1 --> CK
    S4 --> CK
    S2 --> RAW[("data/raw/")]
    S4 --> SUM
    S3 --> SUM
    SUM --> S5
    S5 --> FIG
    S6 --> SUM
```

A useful mental model: **Layer 2 produces the artifacts, Layer 1 consumes them.** `run_experiments.py` and `download_weights.py` both fill the `checkpoints/` directory; `scbridge` then auto-selects from it at inference time. The exception is `scbridge gptcelltype`, which works even with zero checkpoints because it operates purely on a gene list.

Sources: [pyproject.toml](pyproject.toml#L16-L17), [cli.py](src/scbridge_fm/cli.py#L49-L83), [pipeline.py](src/scbridge_fm/pipeline.py#L49-L56)

## Getting the `scbridge` Command onto Your PATH

After creating a virtual environment and installing dependencies, one command wires everything up:

```bash
pip install --no-deps -e .
```

The editable install (`-e`) reads the `[project.scripts]` table from `pyproject.toml`, which maps the name `scbridge` to the function `scbridge_fm.cli:main`. Because it is editable, any later edits to the source code are reflected immediately without reinstalling. Verify the installation by asking the CLI to report your machine's compute profile:

```bash
scbridge status
```

This runs the `info` subcommand (its alias), detects your hardware — NVIDIA CUDA GPU, Apple Silicon MPS, or plain CPU — recommends a model tier, and lists every fine-tuned checkpoint it can find, printed as indented JSON.

Sources: [README.md](README.md#L78-L98), [pyproject.toml](pyproject.toml#L16-L17), [cli.py](src/scbridge_fm/cli.py#L22-L23), [cli.py](src/scbridge_fm/cli.py#L51-L53)

## `scbridge` Command Reference

The table below is the complete surface of the inference CLI. Note that every subcommand shares the same pattern: options configure behavior, and the result is a JSON object on stdout. Two commands trim large fields from their output — `annotate` drops the UMAP point cloud and `perturb` drops raw UMAP vectors — so terminal output stays readable while the full data remains available through the Python API.

| Command | Purpose | Key Options | Pipeline Method |
| :--- | :--- | :--- | :--- |
| `scbridge status` (alias `info`) | Show detected hardware, adaptive tier, available checkpoints | — | `system_status()` |
| `scbridge annotate` | Annotate an `.h5ad` file with cell types, novelty scores, UMAP | `--input` (required), `--output`, `--dataset`, `--tier` | `annotate_h5ad()` |
| `scbridge attribute` | Integrated Gradients marker-gene attribution for one cell type | `--input`, `--cell-type`, `--dataset`, `--tier`, `--top-k` (default 15) | `attribute_cell_type()` |
| `scbridge perturb` | In-silico single/double gene knockout simulation | `--input`, `--cell-type`, `--genes` (one or more), `--dataset`, `--use-llm` | `perturb_genes()` |
| `scbridge gptcelltype` | Zero-shot cell-type naming from a marker gene list | `--genes`, `--tissue` (default "Human Pancreas"), `--model` | `name_genes_gptcelltype()` |

Sources: [cli.py](src/scbridge_fm/cli.py#L22-L48), [cli.py](src/scbridge_fm/cli.py#L51-L83), [pipeline.py](src/scbridge_fm/pipeline.py#L49-L56)

## Workflow 1: Annotate Your First Dataset

The fastest end-to-end run uses the demo slice that ships inside `data/demo/` — no downloads needed. The complete session looks like this:

```bash
# Step 1 — sanity check hardware + checkpoints
scbridge status

# Step 2 — annotate the bundled human pancreas demo
scbridge annotate --input data/demo/hpancreas_demo.h5ad --dataset hpancreas
```

The decision flow behind that second command is worth understanding, because it explains what happens when options are omitted:

```mermaid
flowchart TD
    A["scbridge annotate --input demo.h5ad"] --> B{"--tier given?"}
    B -- "yes (light/base/large)" --> C["Load scbridge_{dataset}_{tier}.pt"]
    B -- "no (default: auto)" --> D["Ask hardware profile for recommended tier"]
    D --> E["Probe checkpoints/ in tier-preference order<br/>large GPU → base, large, light<br/>otherwise → base, light (or light, base)"]
    C --> F["Load + cache model on detected device"]
    E --> F
    F --> G{"More than 2500 cells?"}
    G -- yes --> H["Uniformly subsample to 2500"]
    G -- no --> I["Use all cells"]
    H --> J["Align genes to model vocabulary →<br/>batched inference at hardware-safe batch size"]
    I --> J
    J --> K["JSON summary to stdout<br/>(UMAP points stripped for readability)"]
```

> [!TIP]
> The tier-preference ladder in `select_default_checkpoint()` is why `scbridge status` matters: on a machine detected as `large` (high-end GPU), the CLI prefers `base` checkpoints first, then `large`, then `light` — it treats `base` as the quality sweet spot even when a bigger file exists. Pass `--tier` explicitly to override this behavior, and remember the fallback chain ends with "any fine-tuned checkpoint for that dataset" before failing.

If no checkpoint exists at all, the pipeline raises a `FileNotFoundError` whose message tells you exactly which script to run next — see the [Troubleshooting](#troubleshooting) section below.

Sources: [README.md](README.md#L143-L145), [cli.py](src/scbridge_fm/cli.py#L24-L28), [pipeline.py](src/scbridge_fm/pipeline.py#L66-L85), [pipeline.py](src/scbridge_fm/pipeline.py#L87-L101), [pipeline.py](src/scbridge_fm/pipeline.py#L104-L124)

## Workflow 2: Attribute, Perturb, and Name Genes

Three follow-up commands turn an annotated dataset into biological insight. They chain naturally: `attribute` tells you *which* genes define a cell type, `perturb` simulates *what happens* when those genes are removed, and `gptcelltype` explains the gene list *in plain language*.

```bash
# Which genes drive beta cells? (Integrated Gradients, top 15)
scbridge attribute --input data/demo/hpancreas_demo.h5ad --cell-type beta --top-k 15

# Simulate knocking out IAPP and HADH in beta cells
scbridge perturb --input data/demo/hpancreas_demo.h5ad --cell-type beta --genes IAPP HADH

# Zero-shot naming of a cluster from its top marker genes
scbridge gptcelltype --genes INS IAPP ADCYAP1 HADH --tissue "Human Pancreas" --model offline_kb
```

| Option | Applies To | Default | Beginner Guidance |
| :--- | :--- | :--- | :--- |
| `--cell-type` | `attribute`, `perturb` | required | Must match a class name the checkpoint was trained on, e.g. `beta`, `alpha`, `acinar` |
| `--top-k` | `attribute` | 15 | Increase for pathway-level reviews, decrease for focused marker checks |
| `--genes` | `perturb`, `gptcelltype` | required | Space-separated gene symbols; `perturb` accepts 1 gene (single KO) or 2 (synergy KO) |
| `--use-llm` | `perturb` | off | Flag (no value); additionally asks a local Ollama model to interpret the knockout |
| `--model` | `gptcelltype` | auto / offline | An Ollama model name such as `qwen2.5:32b`; offline setups automatically fall back to the built-in marker knowledge base |
| `--dataset` | `annotate`, `attribute`, `perturb` | `hpancreas` | Switch to `myeloid` or `ms` when using those checkpoints |
| `--tier` | `annotate`, `attribute` | auto | Force `light` on constrained machines (CPU / 8 GB) |

Sources: [cli.py](src/scbridge_fm/cli.py#L30-L47), [cli.py](src/scbridge_fm/cli.py#L69-L83), [README.md](README.md#L145-L147)

## Workflow 3: Full Reproduction from Raw Data to Figures

When you want to reproduce the research results yourself rather than downloading ready-made weights, the scripts form a strict sequence. Two routes exist, and the repository treats them as equals:

| | **Route A — Download Converged Weights** | **Route B — Reproduce Experiments Locally** |
| :--- | :--- | :--- |
| Time cost | Minutes (network-bound) | Hours (GPU/CPU compute-bound) |
| Commands | `python scripts/download_weights.py --repo mi1tsu1ki/Bioinformatics --tag v0.1.0` | `python scripts/download_datasets.py` → `python scripts/inspect_datasets.py` → `python scripts/run_experiments.py` → `python scripts/generate_figures.py` |
| What you get | 5 SHA256-verified checkpoints in `checkpoints/` | Checkpoints **plus** your own `outputs/summary/experiment_summary.json` and 7 regenerated figures |
| Best for | Trying the CLI and Web Workbench quickly | Auditing, modifying, or extending the methodology |

```mermaid
flowchart TD
    RA["Route A<br/>python scripts/download_weights.py"] --> |"5 verified .pt files"| CK[("checkpoints/")]
    RB1["Route B, step 1<br/>python scripts/download_datasets.py<br/>(--datasets ..., --force)"] --> |"SHA256-verified .h5ad"| RAW[("data/raw/")]
    RAW --> RB2["step 2<br/>python scripts/inspect_datasets.py"]
    RB2 --> |"dataset_inventory.json"| INV[("outputs/summary/")]
    RB2 --> RB3["step 3<br/>python scripts/run_experiments.py<br/>6-stage suite, Ctrl+C-safe"]
    RB3 --> CK
    RB3 --> |"experiment_summary.json"| SUM[("outputs/summary/")]
    RB3 -.-> |"optional, needs local Ollama"| LLM["python scripts/benchmark_gptcelltype_32b.py"]
    SUM --> RB4["step 4<br/>python scripts/generate_figures.py"]
    RB4 --> |"7 figures at 300 DPI"| FIG[("outputs/figures/")]
    CK --> CLI["scbridge annotate / attribute / perturb"]
```

Each download script is defensive by design: `download_datasets.py` consults the `HF_ENDPOINT` environment variable first (handy behind regional mirrors), streams to a `.part` temporary file, verifies SHA256 before atomically replacing the destination, and skips files that are already present and verified unless you pass `--force`. `download_weights.py` applies the identical verify-then-skip logic against a hardcoded manifest of five checkpoints spanning the Light (6.72 MB), Base (~34 MB), and Large (108.85 MB) tiers. After running Route B's final step, you will have regenerated the same measurement figures shipped in the repository — for example, the cross-platform benchmark chart below.

![Cross-platform benchmark results](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig1_cross_platform_benchmarks.png?raw=true)

Sources: [README.md](README.md#L104-L128), [download_weights.py](scripts/download_weights.py#L21-L42), [download_weights.py](scripts/download_weights.py#L56-L80), [download_datasets.py](scripts/download_datasets.py#L44-L80), [download_datasets.py](scripts/download_datasets.py#L83-L99), [generate_figures.py](scripts/generate_figures.py#L1-L31)

> [!TIP]
> `run_experiments.py` takes no command-line arguments on purpose — its six stages are orchestrated internally and communicate only through files. Progress checkpoints are written under fixed names (`pretrain_panorgan_base.pt`, `scbridge_hpancreas_base.pt`, ...), and each stage begins by checking whether its target file already exists. This file-protocol design is exactly what makes the script interruptible: the filesystem itself is the resume log.

## Resumable Experiment Execution

`run_experiments.py` is described in its own header as *fully epoch-level and stage-level resumable*: you may interrupt with `Ctrl+C` at any moment and simply rerun `python scripts/run_experiments.py` to continue with zero lost progress. Two mechanisms cooperate here. First, at stage level, every training block checks `if checkpoint.exists()` before doing anything, printing `[RESUME-SKIP]` when the stage is already complete. Second, at epoch level, the underlying trainer receives `resume=True` so partially trained runs pick up from the last finished epoch rather than restarting. The experiment summary JSON is written through an atomic pattern — data goes to `experiment_summary.json.tmp`, then `tmp.replace(path)` — so an interruption can never leave a half-written summary behind. On startup, the script reloads any existing summary and merges it with fresh hardware information, announcing `[RESUME] Loaded existing experiment summary`.

The six stages, in execution order, are: **[0/6]** export compact demo `.h5ad` slices (750 / 700 / 700 cells, seed 42) into `data/demo/`; **[1/6]** load the five organ atlases and build 512/1024/2048-gene vocabularies; **[2/6]** Stage-1 self-supervised pretraining across pan-organ, MGM-only, single-organ, Light, and Large variants; **[3/6]** cross-platform benchmarks on the three real human organs; followed by ablations, few-shot scaling, and biological validation as declared in the script's docstring.

Sources: [run_experiments.py](scripts/run_experiments.py#L1-L11), [run_experiments.py](scripts/run_experiments.py#L56-L84), [run_experiments.py](scripts/run_experiments.py#L119-L146), [run_experiments.py](scripts/run_experiments.py#L176-L209), [run_experiments.py](scripts/run_experiments.py#L338-L341)

## Where Your Data and Outputs Live

Every command and script resolves paths through one shared registry, `ProjectPaths`, built relative to the repository root. If you need to relocate the whole tree, set the `SCBRIDGE_ROOT` environment variable instead of editing code. A side effect of any pipeline or script start is cache isolation: `configure_local_caches()` redirects Torch, Matplotlib, Numba, HuggingFace, and XDG caches into the project-local `.cache/` directory, keeping your home directory clean and results self-contained.

| Path | Role | Written By |
| :--- | :--- | :--- |
| `data/raw/` | Downloaded `.h5ad` atlases, per-dataset subfolders | `download_datasets.py` |
| `data/demo/` | Compact demo slices (shipped in-repo) | `run_experiments.py` stage [0/6] |
| `checkpoints/` | Fine-tuned `scbridge_*.pt` and pretrain `*.pt` files | `download_weights.py`, `run_experiments.py` |
| `outputs/summary/` | `experiment_summary.json`, `dataset_inventory.json`, benchmark JSONs | `run_experiments.py`, `inspect_datasets.py`, `benchmark_gptcelltype_32b.py` |
| `outputs/figures/` | Seven 300 DPI publication figures | `generate_figures.py` |
| `.cache/` | Isolated torch/matplotlib/numba/scanpy/hf caches | automatic on every run |

Sources: [paths.py](src/scbridge_fm/paths.py#L23-L43), [paths.py](src/scbridge_fm/paths.py#L64-L72), [inspect_datasets.py](scripts/inspect_datasets.py#L58-L60)

## Troubleshooting

| Symptom | Root Cause | Fix |
| :--- | :--- | :--- |
| `FileNotFoundError: No fine-tuned scBridge-FM checkpoint found in ...` | The `checkpoints/` directory is empty | Run `python scripts/download_weights.py` (fast) or `python scripts/run_experiments.py` (full) — the error message itself recommends both |
| `[WARN] Checksum mismatch for ...` followed by re-download | Partial or corrupted prior download | Nothing to do manually; the script detects the bad hash and re-fetches. Use `--force` to override a *valid* file deliberately |
| Download stalls behind a mirror | Network routing to HuggingFace | Set `HF_ENDPOINT` to a preferred mirror before running `download_datasets.py`; it is consulted before built-in endpoints |
| `scbridge` slow on a laptop | Auto-tier picked a heavyweight checkpoint | Pass `--tier light` — the Light tier is explicitly tuned for Mac 8 GB / CPU inference |
| `gptcelltype` answers without calling a local LLM | No Ollama server detected at `127.0.0.1:11434` | Expected behavior: the CLI silently falls back to the built-in offline marker knowledge base; pull a model first (e.g. `ollama pull qwen2.5:32b`) to enable LLM reasoning |
| VRAM stays occupied after LLM benchmarks | Model resident in Ollama memory | `benchmark_gptcelltype_32b.py` already unloads models with `keep_alive=0` after evaluation — rerun it rather than killing Ollama manually |

Sources: [pipeline.py](src/scbridge_fm/pipeline.py#L82-L85), [download_datasets.py](scripts/download_datasets.py#L42-L47), [download_datasets.py](scripts/download_datasets.py#L66-L68), [configs.py](src/scbridge_fm/configs.py#L25-L37), [README.md](README.md#L130-L136), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L1-L6)

## Suggested Reading Progression

You now know how to operate the project from a terminal. Continue with these catalog pages in a natural order: revisit [Quick Start](2-quick-start) if installation details need reinforcement, then study what happens under the hood of Route B in [Dataset and Weight Acquisition](27-dataset-and-weight-acquisition) and [Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline). To understand why the experiment suite resumes so cleanly, read [Resumable Budget Training](14-resumable-budget-training); to see how the benchmarks inside `experiment_summary.json` are designed, continue to [Baseline Benchmark Protocol](15-baseline-benchmark-protocol). Finally, when you prefer a graphical interface over the terminal, the same annotate/attribute/perturb capabilities are exposed through the browser in [Web Workbench Tour](3-web-workbench-tour) and formally specified in [REST API Contract](26-rest-api-contract).
