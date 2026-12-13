# VirtualCellAtHome — Volunteer GPU Client & Block Packer

Run Google's official `google/cellgemma-e4b` (`bf16`, `sdpa`) on your own CUDA GPU (`>= 16 GB` VRAM) to contribute single-cell perturbation predictions to **VirtualCellAtHome**, or pack/upload external logit-screen datasets on CPU with zero GPU required.

- **Full Stage 1+2 Mode (`--mode full`, default)**: 100% mathematically lossless sign-token speculative decoding (`T=0.7`, `max_new_tokens=8192`) with minimal signed `int16` + gzip packing (`~8 KB` per full 4,096-gene task).
- **Fast Logit-Screen Mode (`--mode logit-screen`)**: 1 prompt prefill + 2 single-token forward passes (`+` and `-`) reusing the KV cache, compressed user-side into `vcah-logit-screen-v1` (`~600–900 B/drug`).
- **Standalone CPU Block Packer (`pack_screen_block.py`)**: Zero-GPU compressor & uploader for external CSV/TSV/JSON/JSONL screens (e.g. `CC BY 4.0`). Computes the 12-gauge Biological Pathway Fingerprint locally, trims ~19,400 background genes, and writes `*.vcah-block.jsonl.gz`.
- **Zero private telemetry**: only submits packed predictions, GPU model name, and your chosen public volunteer `--handle`.

## Hardware Requirements

- **GPU Worker (`virtualcell_worker.py`)**: NVIDIA CUDA GPU with **>= 16 GB VRAM** (e.g., RTX 4060 Ti 16GB, RTX 4080, RTX 4090, RTX 5080/5090, A4000/A5000/L4/A100), ~18 GB disk space for `google/cellgemma-e4b`, Python 3.10+.
- **Block Packer (`pack_screen_block.py`)**: Pure Python standard library, CPU-only (zero GPU / PyTorch required).

## 1-Command Setup

### Linux / WSL2
```bash
python3 -m venv .venv && source .venv/bin/activate && pip install --upgrade pip && pip install torch --index-url https://download.pytorch.org/whl/cu126 && pip install -r requirements.txt
```

### Windows (PowerShell)
```powershell
python -m venv .venv; .\.venv\Scripts\Activate.ps1; python -m pip install --upgrade pip; pip install torch --index-url https://download.pytorch.org/whl/cu126; pip install -r requirements.txt
```

## Quick Start (3 Modes)

### 1. Full Stage 1+2 Mode (Default, 8,192-token blind consensus)
```bash
python virtualcell_worker.py \
  --handle your_public_handle \
  --batch-size 4
```

### 2. Fast Logit-Screen Mode (Disjoint 250-drug blocks, ~600–900 B/drug)
```bash
python virtualcell_worker.py \
  --mode logit-screen --duration 10m \
  --handle your_public_handle
```
*(Use `--duration 10m`, `--duration 1h`, or `--duration overnight`.)*

### 3. External Dataset Packing / Import (Zero-GPU CPU `pack_screen_block.py`)
```bash
python pack_screen_block.py \
  --input external_screen.jsonl.gz --upload \
  --handle your_public_handle --source-credit @TheMemeticist --source-license CC-BY-4.0
```

## Common Worker Flags

| Flag | Default | Description |
| --- | --- | --- |
| `--mode` | `full` | `full` (8,192-token Stage 1+2) or `logit-screen` (fast 2-step 250-drug blocks) |
| `--duration` | `10m` | Session budget for `--mode logit-screen`: `10m`, `1h`, or `overnight` |
| `--api-url` | `https://virtualcellathome.advancedsuperintelligence.workers.dev` | Control-plane API base URL |
| `--handle` | `anonymous` | Public volunteer handle for leaderboard credit |
| `--batch-size` | `4` | Concurrent tasks per GPU batch (`2` on 16 GB GPUs, `4` on 24 GB GPUs) |
| `--max-batches` | `0` | Stop after `N` batches/blocks (`0` = run until `Ctrl-C` or `--duration`) |
| `--no-spec` | `false` | Disable lossless sign-token speculative decoding in `--mode full` |
| `--temperature` | `0.7` | Sampling temperature in `--mode full` (official CellGemma default: `0.7`) |
| `--max-new-tokens` | `8192` | Maximum generated Stage-1 tokens per task in `--mode full` |
| `--poll-interval` | `15` | Seconds to sleep when the task queue is empty |
| `--save-blocks-dir` | `""` | Optional directory to save local `*.vcah-block.jsonl.gz` copies |

Press `Ctrl-C` once to finish and submit the current in-flight batch/block cleanly before exiting.

---

Maintained by `@advancedsuperintelligence` · Code licensed under `0BSD`.
