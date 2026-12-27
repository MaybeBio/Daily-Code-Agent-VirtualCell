

This page takes you from a clean machine to a working scBridge-FM setup in five verifiable steps: **install → download weights → verify → infer → launch the web workbench**. Every command below runs against the demo datasets already shipped inside the repository (`data/demo/*.h5ad`), so no external data is required for your first successful run.

```mermaid
flowchart LR
    A[Step 1<br/>Python 3.10+ venv<br/>+ pip install] --> B[Step 2<br/>Download 5 checkpoints<br/>SHA256-verified]
    B --> C[Step 3<br/>scbridge status<br/>+ pytest]
    C --> D[Step 4<br/>CLI inference on<br/>demo .h5ad files]
    D --> E[Step 5<br/>Web Workbench<br/>127.0.0.1:8000]
```

The single entry point that ties all steps together is the `scbridge` command, registered by the package installer as an executable script bound to `scbridge_fm.cli:main` — this is why `pip install --no-deps -e .` in Step 1 matters: it puts the CLI on your PATH.

Sources: [pyproject.toml](pyproject.toml#L17-L18), [README.md](README.md#L84), [cli.py](src/scbridge_fm/cli.py#L16-L17)

## Prerequisites and System Requirements

scBridge-FM is explicitly designed to run on consumer hardware. The CLI does not ask you to pick a device: on first run, a `HardwareProfile` probe detects your platform (CUDA GPU, Apple Silicon MPS, or plain CPU) and selects a **recommended model tier** and precision automatically. Your only real prerequisites are Python 3.10+ and, on Windows/Linux GPUs, a matching PyTorch CUDA wheel.

| Requirement | Minimum | Notes |
| :--- | :--- | :--- |
| Python | 3.10+ | Frozen lock file available for Python 3.12+ |
| OS | Windows / macOS / Linux | Apple Silicon MPS natively supported |
| GPU | None required | 8 GB VRAM supports the `Light` and `Large` tiers |
| Disk | < 1 GB for quick start | 5 checkpoints total ≈ 218 MB + demo data |
| Network | Needed once for weights | Optional: local Ollama for LLM features |

The three model tiers are pre-defined in a frozen configuration registry: `Light` (512 genes / 4 layers / 1.22M params) targets 8 GB Macs and CPUs, `Base` (1024 genes / 6 layers / 6.83M params) targets 16 GB+ MPS and mainstream GPUs, and `Large` (2048 genes / 8 layers / 20.07M params) targets BF16-capable GPUs. As a beginner you never configure these manually — the hardware probe maps your machine to the safe tier.

Sources: [requirements.txt](requirements.txt#L1-L3), [README.md](README.md#L75), [hardware.py](src/scbridge_fm/hardware.py#L16-L29), [configs.py](src/scbridge_fm/configs.py#L17-L56)

## Step 1: Install the Environment

Create an isolated virtual environment and install PyTorch first, then the pinned scientific stack, then the package itself in editable mode. The two-command split exists because on Windows/Linux NVIDIA GPUs, PyTorch must come from the CUDA 12.4 wheel index — installing it via `requirements.txt` would silently fall back to the CPU build.

**Windows (PowerShell):**

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install torch --index-url https://download.pytorch.org/whl/cu124
pip install -r requirements.txt
pip install --no-deps -e .
```

**macOS (Apple Silicon / Intel) or CPU-only Linux:**

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install torch
pip install -r requirements.txt
pip install --no-deps -e .
```

If your interpreter is Python 3.12+, you may substitute the second install with the exact frozen manifest `pip install -r requirements-lock.txt` for fully reproducible versions. The dependency stack spans four functional groups: deep learning (`torch`, `numpy`), the single-cell ecosystem (`anndata`, `scanpy`, `h5py`, `umap-learn`), the web layer (`fastapi`, `uvicorn`), and tooling (`pytest`, `tqdm`).

Sources: [README.md](README.md#L77-L95), [requirements.txt](requirements.txt#L5-L32)

## Step 2: Download Pre-Trained Weights

The fastest path skips training entirely: one command pulls all five converged checkpoints from the project's GitHub Release `v0.1.0`, verifies each file's SHA256 digest against a hard-coded manifest, and places them into the project-local `checkpoints/` directory. The script is idempotent — re-running it prints `[OK] already verified` for intact files instead of re-downloading.

```bash
python scripts/download_weights.py --repo mi1tsu1ki/Bioinformatics --tag v0.1.0
```

| Checkpoint | Scope | Size | Hardware Target |
| :--- | :--- | :---: | :--- |
| `scbridge_hpancreas_light.pt` | Pancreas, Light tier | 6.72 MB | Mac 8GB / CPU (beginner default) |
| `scbridge_hpancreas_base.pt` | Pancreas, Base tier | 34.20 MB | MPS 16GB+ / GPU |
| `scbridge_hpancreas_large.pt` | Pancreas, Large tier | 108.85 MB | GPU (BF16) |
| `scbridge_myeloid_base.pt` | Pan-Cancer Myeloid, Base | 34.38 MB | MPS 16GB+ / GPU |
| `scbridge_ms_base.pt` | Multiple Sclerosis CNS, Base | 34.33 MB | MPS 16GB+ / GPU |

> [!TIP]
> Use `--files scbridge_hpancreas_light.pt` to fetch only the 6.72 MB checkpoint if you just want to try the demo on a laptop — the CLI auto-selects it on 8 GB machines via the hardware probe, so the full 218 MB set is only needed for the other tiers and datasets.

If you prefer the full reproduction path instead (download all 5 raw atlases — 71,658 cells — then re-run pretraining, 14 ablations, and figure generation), that is a longer route documented on a dedicated page; see [Dataset and Weight Acquisition](27-dataset-and-weight-acquisition).

Sources: [download_weights.py](scripts/download_weights.py#L17-L55), [README.md](README.md#L97-L125), [paths.py](src/scbridge_fm/paths.py#L40)

## Step 3: Verify Your Installation

Two commands confirm everything is wired correctly. First, `scbridge status` runs the hardware probe, prints the detected device (`cuda` / `mps` / `cpu`), the recommended tier, and which checkpoints were found. Second, `pytest -v` executes the unit tests plus the FastAPI integration tests, which assert that the status endpoint reports a valid device, a valid recommended tier, and exactly 3 registered demo datasets.

```bash
scbridge status
pytest -v
```

A passing status output proves three things at once: the CLI entry point is installed, the checkpoint loader sees your downloaded weights, and the cache-isolation layer successfully redirected all library caches into the project. Detailed testing strategy (what is unit-tested vs. integration-tested, and why) is covered in [Testing Strategy](30-testing-strategy).

Sources: [cli.py](src/scbridge_fm/cli.py#L20-L21), [README.md](README.md#L146-L147), [test_api.py](tests/test_api.py#L18-L35)

## Step 4: Run Your First Inference

The CLI exposes four analysis commands, all of which accept the bundled demo slices in `data/demo/` (`hpancreas_demo.h5ad`, `myeloid_demo.h5ad`, `ms_demo.h5ad`) — these are real, lightweight cross-platform atlas excerpts shipped in-repo for exactly this purpose. Every command prints a JSON result to stdout.

```bash
scbridge annotate   --input data/demo/hpancreas_demo.h5ad --dataset hpancreas
scbridge attribute  --input data/demo/hpancreas_demo.h5ad --cell-type beta --top-k 15
scbridge perturb    --input data/demo/hpancreas_demo.h5ad --cell-type beta --genes IAPP HADH
scbridge gptcelltype --genes INS IAPP ADCYAP1 HADH --tissue "Human Pancreas" --model offline_kb
```

| Command | What it does | Key arguments |
| :--- | :--- | :--- |
| `annotate` | Cell-type annotation of an `.h5ad` file | `--dataset` (hpancreas/myeloid/ms), `--tier` override |
| `attribute` | Integrated Gradients marker attribution | `--cell-type`, `--top-k` (default 15) |
| `perturb` | Single/double in-silico gene knockout | `--genes` (1+ symbols), `--use-llm` for Ollama |
| `gptcelltype` | Zero-shot cell-type naming from gene list | `--model offline_kb` uses the built-in marker KB |

Note the `--model offline_kb` convention in the last command: when no Ollama model is requested, the naming engine falls back to the deterministic, built-in canonical marker knowledge base — meaning the full quick start works with zero network access after Step 2.

Sources: [cli.py](src/scbridge_fm/cli.py#L22-L45), [README.md](README.md#L140-L144), [README.md](README.md#L40)

## Step 5: Launch the Web Workbench

The interactive workbench is a FastAPI + vanilla HTML5 Canvas application with **zero external CDN dependencies**. One command (or a double-click on `start_web.bat` on Windows) starts uvicorn on `http://127.0.0.1:8000` and auto-opens your browser 1.5 seconds after the server lifespan starts — controlled by the `SCBRIDGE_OPEN_BROWSER=1` environment variable the scripts set for you. Override the port with `PORT=9000 bash start_web.sh`.

```bash
bash start_web.sh        # macOS / Linux
# or double-click start_web.bat on Windows
```

Both launcher scripts perform identical protective work before starting uvicorn: they pin `SCBRIDGE_ROOT` to the repo directory, redirect all library caches (Torch, HuggingFace, Matplotlib, Numba) into the project's `.cache/` folder, clear proxy variables so local `127.0.0.1` API and Ollama calls are never hijacked, and prefer the `.venv` interpreter when present. The server enforces a 100 MB upload guard for `.h5ad` files.

```mermaid
flowchart LR
    S[start_web.sh / .bat] -->|set SCBRIDGE_ROOT<br/>caches, clear proxy| U[uvicorn app.server:app]
    U -->|lifespan +1.5s| B[Browser auto-open]
    B --> T1[Tab 1: UMAP Atlas Annotation]
    B --> T2[Tab 2: Marker Attribution]
    B --> T3[Tab 3: Knockout Lab]
    B --> T5[Tab 5: Benchmark Dashboard]
```

![Cross-Platform Single-Cell Atlas Workbench](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab1_umap.png?raw=true)

![In-Silico Gene Knockout Lab](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab3_knockout.png?raw=true)

The benchmark dashboard tab loads the measured JSON results and all seven 300 DPI figures directly from `outputs/`, so they render without any retraining after a fresh clone. A guided walkthrough of each tab belongs to the next page: [Web Workbench Tour](3-web-workbench-tour).

Sources: [start_web.sh](start_web.sh#L9-L32), [start_web.bat](start_web.bat#L4-L28), [server.py](app/server.py#L31-L74), [README.md](README.md#L198-L203)

## Optional: Local Ollama LLM Synergy

Quick start works fully offline; the Ollama integration is an opt-in extension for LLM-powered cell-type naming and pathway interpretation. Pull a text-only 32B model (`qwen2.5:32b` or `deepseek-r1:32b` — visual models are explicitly excluded), confirm it serves at `http://127.0.0.1:11434`, then either pass `--use-llm` to `scbridge perturb` or run the dedicated 32B benchmark script. The client releases GPU memory after inference (`keep_alive=0`), so it coexists safely with the model weights on an 8 GB card.

```bash
ollama pull qwen2.5:32b
python scripts/benchmark_gptcelltype_32b.py
```

Sources: [README.md](README.md#L127-L133), [cli.py](src/scbridge_fm/cli.py#L35-L40)

## Where Everything Lives: Project Path Registry

scBridge-FM isolates **all** state inside the workspace — raw/processed data, checkpoints, run outputs, and even third-party library caches — resolved relative to the project root (or the `SCBRIDGE_ROOT` environment variable the launch scripts set). This is why cloning the repo to a new location never leaves stale absolute paths behind.

| Path | Purpose | Created by |
| :--- | :--- | :--- |
| `data/demo/` | 3 bundled demo `.h5ad` slices | Shipped with repo |
| `data/raw/`, `data/processed/` | Full atlas downloads & preprocessing | `download_datasets.py` / auto |
| `checkpoints/` | 5 verified `.pt` weight files | `download_weights.py` |
| `outputs/summary/`, `outputs/figures/` | Measured JSON + 7 paper figures | Shipped with repo |
| `.cache/torch, hf, matplotlib, numba, scanpy` | Redirected library caches | `configure_local_caches()` |

The cache redirection is applied on every CLI invocation and server startup via `configure_local_caches()`, which sets `TORCH_HOME`, `HF_HOME`, `MPLCONFIGDIR`, `NUMBA_CACHE_DIR`, and `XDG_CACHE_HOME` to point into `.cache/` — keeping your user home directory clean and the whole project portable.

Sources: [paths.py](src/scbridge_fm/paths.py#L25-L43), [paths.py](src/scbridge_fm/paths.py#L57-L73), [cli.py](src/scbridge_fm/cli.py#L16)

## Troubleshooting

| Symptom | Cause | Fix |
| :--- | :--- | :--- |
| `scbridge: command not found` | Editable install skipped or wrong venv | Re-run `pip install --no-deps -e .` inside the activated `.venv` |
| Torch installed without GPU support | PyTorch pulled from default index before `requirements.txt` | On Windows/Linux GPU, install the CUDA wheel first, then `requirements.txt` |
| Ollama requests time out | System proxy intercepting `127.0.0.1` | Use the launch scripts, which clear `HTTP(S)_PROXY` before startup |
| Weights re-downloading every run | File corrupted or partial `.pt.part` left behind | Re-run `download_weights.py`; SHA256 check gates the skip logic |
| Browser did not auto-open | `SCBRIDGE_OPEN_BROWSER` not set | Manually open `http://127.0.0.1:8000`, or launch via `start_web.sh`/`.bat` |

Sources: [pyproject.toml](pyproject.toml#L10-L18), [README.md](README.md#L77-L95), [start_web.sh](start_web.sh#L9-L15), [download_weights.py](scripts/download_weights.py#L53-L55)

## Where to Go Next

You now have a verified installation, weights on disk, and both interfaces (CLI and web) running against real demo data. The logical progression from here:

1. **[Web Workbench Tour](3-web-workbench-tour)** — a guided walkthrough of all five workbench tabs you just launched, from UMAP annotation to the knockout lab.
2. **[CLI Workflows](4-cli-workflows)** — deeper, parameter-level recipes for `annotate`, `attribute`, `perturb`, and `gptcelltype`.
3. **[Architecture Overview](5-architecture-overview)** — how the BioGraph-ISAB backbone and two-stage pipeline actually work under the commands you just ran.
4. **[Dataset and Weight Acquisition](27-dataset-and-weight-acquisition)** — when you outgrow the demo slices and want the full 71,658-cell pretraining corpus.
