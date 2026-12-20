# CellGemma-ALS: Zero-Shot Single-Cell Perturbation Modeling of Dp44mT (2.0 μM)

Reproducible computational workflow, minimal precomputed Stage 1 inference outputs, and figure-generation code for zero-shot single-cell transcriptional perturbation modeling of **Dp44mT (`2.0 μM`)** using Google DeepMind's **CellGemma (`google/cellgemma-e4b`)**.

This repository contains:
- The end-to-end Stage 1 zero-shot inference script (`scripts/run_cellgemma_inference.py`) covering `2.0 μM` Dp44mT (`Cell #58` and `Cell #0`), the `0.5 μM` Torin-1 pharmacological comparator, and six virtual genetic perturbation anchors (`TFEB` and `PPARG` activation; `FLCN`, `NR3C1`, `MTOR`, and `KEAP1` knockdown) across $G = 19{,}720$ human protein-coding genes.
- The standalone figure-generation script (`scripts/generate_figures.py`) reproducing **Main Figure (Panels A–B)** and **Supplementary Figure S2 (Panels A–D)**.
- The precomputed Stage 1 inference output (`results/cellgemma_dp44mt_results.json`) enabling deterministic CPU reproduction of both figures.

---

## Repository Structure

```text
CellGemma-ALS/
├── README.md                                     # System requirements, installation, demo, and workflow guide
├── LICENSE                                       # MIT License
├── CITATION.cff                                  # Software citation metadata
├── requirements-analysis.txt                     # Lightweight CPU-only dependencies (figure reproduction)
├── requirements.txt                              # Full GPU inference + figure reproduction dependencies
├── scripts/
│   ├── run_cellgemma_inference.py                # Stage 1 zero-shot GPU inference (google/cellgemma-e4b)
│   └── generate_figures.py                       # Deterministic regeneration of Main Fig & Supp Fig S2
├── results/
│   └── cellgemma_dp44mt_results.json             # Minimal precomputed Stage 1 outputs for all 9 conditions
└── figures/
    ├── Main_Fig_Target_Concordance.{pdf,svg,png} # Main Figure (Panels A–B)
    └── Supp_FigS2_Combined.{pdf,svg,png}         # Supplementary Figure S2 (Panels A–D)
```

### Figure-to-Code Mapping

| Figure | Panels & Content | Generating Script | Input Data | Output Files |
| :--- | :--- | :--- | :--- | :--- |
| **Main Figure** | **A:** Top-25 driver concordance (`2.0 μM` Dp44mT vs. 6 genetic perturbations); **B:** 12 shared `Dp44mT ∩ TFEB` consensus weights | `scripts/generate_figures.py` | `results/cellgemma_dp44mt_results.json` | `figures/Main_Fig_Target_Concordance.{pdf,svg,png}` |
| **Supp. Fig. S2** | **A:** `CLEAR` & selective autophagy effector heatmap; **B:** Pro-lysosomal module scores (`2.0 μM` Dp44mT vs. `0.5 μM` Torin-1); **C:** Residual DEG breadth; **D:** `2.0 μM` Dp44mT cross-cell QC (`Cell #58` vs. `Cell #0`) | `scripts/generate_figures.py` | `results/cellgemma_dp44mt_results.json` | `figures/Supp_FigS2_Combined.{pdf,svg,png}` |
| **Stage 1 Inference** | Zero-shot `google/cellgemma-e4b` residual decoding (`M = 4`, `T = 0.7`, `seed = 42`) | `scripts/run_cellgemma_inference.py` | `google/cellgemma-e4b` (Hugging Face) | `results/cellgemma_dp44mt_results.json` |

---

## 1. System Requirements

### Operating System & Tested Environment
- **Tested OS:** Ubuntu 24.04.5 LTS (`Linux 6.8.0-149-generic x86_64`)
- **Python Version:** Python `3.13.13` (compatible with Python `>= 3.10`)
- **Tested Hardware:** AMD EPYC 7443P 24-Core CPU, 251 GiB RAM, 1× NVIDIA RTX 6000 Ada Generation GPU (48 GB VRAM, CUDA `13.2`, Driver `595.99.02`)

### Non-Standard Hardware Requirements
- **Figure Reproduction (Demo):** No GPU required; runs on any standard desktop/laptop CPU with `< 1 GB` RAM.
- **Full From-Scratch Stage 1 GPU Inference:** Requires a CUDA-capable NVIDIA GPU supporting `bfloat16` with **≥ 24 GB VRAM** (model weights occupy `14.40 GB`; peak VRAM during `M = 4` concurrent sampling at `max_new_tokens = 8,192` is **`17.32 GB`**) and **~20 GB free disk space** for `google/cellgemma-e4b` weights (`~15.6 GB`).

### Software Dependencies (Tested Versions)

| Package | Role | Minimum Version | Tested Version |
| :--- | :--- | :---: | :---: |
| `numpy` | Numerical arrays & consensus rank vectors | `>= 2.0.0` | `2.5.5` |
| `pandas` | In-memory statistical aggregation | `>= 2.2.0` | `3.1.2` |
| `scipy` | One-sided Fisher's exact tests | `>= 1.14.0` | `1.18.1` |
| `matplotlib` | Publication vector/raster figure rendering | `>= 3.9.0` | `3.11.2` |
| `torch` | GPU tensor execution (`bfloat16` inference) | `>= 2.10.0` | `2.15.0+cu132` |
| `transformers` | Gemma 4 / CellGemma model loading & decoding | `>= 5.25.0` | `5.25.0` |
| `huggingface_hub` | Checkpoint and auxiliary JSON retrieval | `>= 2.5.0` | `2.5.0` |
| `accelerate` | Device placement (`device_map`) | `>= 1.16.0` | `1.16.0` |
| `safetensors` | Fast model weight loading | `>= 0.8.0` | `0.8.0` |

---

## 2. Installation Guide

### Step 2.1 — Clone the Repository
```bash
git clone https://github.com/XiangLuXiao/CellGemma-ALS.git
cd CellGemma-ALS
```

### Step 2.2 — Create a Python Environment and Install Dependencies

Choose **Option A** to quickly reproduce both figures on CPU, or **Option B** to also run full Stage 1 GPU inference from scratch.

#### Option A: Lightweight CPU Environment (Figure Reproduction Only)
- **Typical install time:** `< 1 min` on a standard desktop computer.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -r requirements-analysis.txt
```

#### Option B: Full GPU Environment (Stage 1 Inference + Figure Reproduction)
- **Typical install time:** `~3–5 min` for Python dependencies (excluding model weight download).

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -r requirements.txt
```

> **Note on PyTorch CUDA wheels:** Ensure the installed `torch` build matches your system CUDA toolkit (see https://pytorch.org/get-started/locally/).

### Step 2.3 — Obtain CellGemma Weights & Auxiliary Assets (GPU Inference Only)
The upstream `google/cellgemma-e4b` Hugging Face repository (Apache 2.0, `~15.6 GB`) distributes both the model weights and the auxiliary JSON files required by `scripts/run_cellgemma_inference.py` (`controls_sample.json`, `kg_sentences.json`, and `decoders/tahoe/mean_delta_global.json`).

Download the checkpoint into the repository-local `models/cellgemma-e4b` folder (ignored by Git):

```bash
huggingface-cli download google/cellgemma-e4b --local-dir models/cellgemma-e4b
```

*(Alternatively, set `export CELLGEMMA_MODEL_DIR=/path/to/cellgemma-e4b` or pass `--model-dir google/cellgemma-e4b` to load directly from Hugging Face Hub.)*

---

## 3. Demo: Deterministic Reproduction of Main & Supplementary Figures (CPU)

Both publication figures can be regenerated deterministically from the included precomputed inference file (`results/cellgemma_dp44mt_results.json`) without a GPU:

```bash
python3 scripts/generate_figures.py
```

- **Expected run time:** `~5–10 seconds` on a standard CPU.
- **Expected outputs:**
  - `figures/Main_Fig_Target_Concordance.{pdf,svg,png}`
  - `figures/Supp_FigS2_Combined.{pdf,svg,png}`
- **Optional standalone panels:** Pass `--include-single-panels` to additionally export `Supp_FigS2a_Effector_Heatmap` and `Supp_FigS2b_ProLysosomal_Efficacy` into `figures/single_panels/`.
- **Custom paths:** All paths default to locations relative to the repository root and can be overridden via `--input` and `--figures-dir`.

---

## 4. Computational Experiment Procedure (Full GPU Reproduction)

### Experimental Design & Parameters
1. **Baseline Conditioning:** Unperturbed Tahoe-100M single-cell control profiles (`Cell #58`: `95_149_094-lib_1874`; `Cell #0`: `95_006_105-lib_1873`; $G = 19{,}720$ human HGNC protein-coding genes) combined with the Tahoe population mean global residual shift (`decoders/tahoe/mean_delta_global.json`), serializing the top 1,000 expressed genes (`x > 0`) into `Source:` and `Mean Global prediction:`.
2. **Perturbation Inputs:**
   - **Small molecules (RDKit canonical isomeric SMILES):** Dp44mT (`2.0 μM`, PubChem CID `10334137`) on `Cell #58` and `Cell #0`; Torin-1 (`0.5 μM`, PubChem CID `49836027`) on `Cell #58`.
   - **Virtual genetic perturbations (`kg_sentences.json` STRING PPI subnetworks on `Cell #58`):** `TFEB` and `PPARG` activation; `FLCN`, `NR3C1`, `MTOR`, and `KEAP1` knockdown.
3. **Stage 1 Autoregressive Residual Decoding:** `google/cellgemma-e4b` in `bfloat16`, $M = 4$ independent stochastic replicates per condition (`do_sample=True`, `temperature=0.7`, `max_new_tokens=8192`, `seed=42`).
4. **Statistical Scoring:** Per-replicate signed residual lists (`+GENE` / `-GENE`) are aggregated into consensus signed rank weights $\mathbf{w} \in [-1, 1]^G$, evaluated via one-sided Fisher's exact test with Benjamini–Hochberg FDR correction across the top-25 upregulated drivers, `TFEB/CLEAR` ($n = 18$) and selective autophagy ($n = 10$) module scoring, and cross-cell concordance (`|w| > 0.15` sign agreement, genome-wide signed cosine similarity, and top-200 upregulated Jaccard overlap).

### Step 4.1 — Dry-Run Asset & Prompt Verification (No GPU Required)
```bash
python3 scripts/run_cellgemma_inference.py --model-dir models/cellgemma-e4b --dry-run
```

### Step 4.2 — Execute Stage 1 Zero-Shot Inference
```bash
python3 scripts/run_cellgemma_inference.py \
  --model-dir models/cellgemma-e4b \
  --output results/cellgemma_dp44mt_results.json \
  --device cuda:0 \
  --dtype bfloat16 \
  --n-repeats 4 \
  --temperature 0.7 \
  --max-new-tokens 8192 \
  --seed 42
```

- **Measured run time:** `~51.6 min` (`3,099 s`) on a single NVIDIA RTX 6000 Ada GPU (`17.32 GB` peak VRAM).
- **Regenerate figures from fresh inference:**

```bash
python3 scripts/generate_figures.py
```

> **Reproducibility Note on Stochastic Decoding:** Because Stage 1 decoding uses stochastic multinomial sampling (`do_sample=True`, `temperature=0.7`), exact token trajectories may exhibit minor numerical variance across distinct GPU architectures, CUDA/cuBLAS versions, or PyTorch builds. Exact published figures are deterministically reproduced from `results/cellgemma_dp44mt_results.json`.

---

## 5. Data Availability, License & Citation

- **Foundation Model & Auxiliary Inputs:** CellGemma (`google/cellgemma-e4b`, Apache 2.0), Tahoe-100M control profiles (`controls_sample.json`, `decoders/tahoe/mean_delta_global.json`), and STRING PPI subnetworks (`kg_sentences.json`) are publicly hosted on Hugging Face (https://huggingface.co/google/cellgemma-e4b).
- **Code License:** Released under the [MIT License](https://github.com/XiangLuXiao/CellGemma-ALS/blob/HEAD/LICENSE).
- **Citation:** See [`CITATION.cff`](https://github.com/XiangLuXiao/CellGemma-ALS/blob/HEAD/CITATION.cff) for repository citation metadata; please also cite Google DeepMind's CellGemma (`google/cellgemma-e4b`).
