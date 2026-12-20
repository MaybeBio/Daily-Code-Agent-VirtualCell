# Biological Machine Learning · Companion to Learn Genomics

A hands-on, first-principles machine learning course built as a companion to **[Learn Genomics](https://course.shnksi.com/)** ([repo](https://github.com/shnksi/learn-genomics)). Designed for programmers with **no prior ML background**, it starts with data splitting and leakage on a 72-mouse brain protein study, then builds up through gradients, PyTorch training loops, population genetics, RNA-seq count likelihoods, RoPE protein Transformers, reverse-complement DNA CNNs, flow matching, single-cell VAEs, spatial graphs, contrastive alignment, SE(3)-equivariant 3D networks, LoRA, calibration, and active wet-lab design.

- **Bio companion site (live):** [course.shnksi.com](https://course.shnksi.com/)
- **Combined Biology + ML study order:** [COMBINED-PATH.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/COMBINED-PATH.md)
- **Study guide, 6 PyTorch builders & frontier tracks:** [STUDY-GUIDE.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/STUDY-GUIDE.md)
- **Start Unit 01 (Markdown):** [lessons/01-experimental-unit.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/01-experimental-unit.md)

---

## Required Machinery (Running On Device)

**You do not need a cloud GPU or NVIDIA card to complete this course.** Every single lesson, all 16 labs, all 16 numerical/symmetry checks, all 6 from-scratch PyTorch builds, and the live browser workshop runner are sized to train in seconds on a normal laptop — **100% offline** after installing NumPy and PyTorch.

| Tier | Scope | Required Machine / Hardware | Runtime per Lab |
|---|---|---|---|
| **Core Course (Required)** | All 16 units, 16 checks, 6 PyTorch builders, live local workshops | **Apple Silicon Mac (M1–M5, Metal MPS)** *or* any **macOS / Linux / Windows (WSL2)** laptop on **CPU only**. **8 GB RAM** minimum (**16 GB+ recommended**). **~2 GB free disk** (mostly PyTorch; bundled datasets are only **~1.1 MB**). | `0.02 s – 10 s` on Apple Silicon MPS (`0.02 s – 15 s` on CPU) |
| **Optional Unit 14 Bridge** | `tools/esm2_probe.py` (real `facebook/esm2_t6_8M_UR50D` weights) | Same laptop + internet for one-time ~30 MB model download + `transformers` package (**16 GB RAM recommended**). | ~10–30 s |
| **Optional Post-Course Sprint** | 6–10 week Frontier Portfolio Project ([STUDY-GUIDE.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/STUDY-GUIDE.md)) | Only needed *after* Unit 16 if scaling to full Perturb-seq / ProteinGym / large foundation models: 1× cloud GPU (e.g., L4 / A10G / A100, 24–80 GB VRAM). | — |

### Software prerequisites

- **Python 3.12** (tested on 3.12; compatible with 3.10–3.12)
- **Only two core Python packages:** `numpy` and `torch` (see [requirements.txt](https://github.com/shnksi/learn-bio-ml/blob/HEAD/requirements.txt))
- **Modern web browser** (Chrome, Safari, Firefox, or Arc) for the interactive local reader & workshops
- **Optional:** [`uv`](https://docs.astral.sh/uv/) for fast virtual environment setup, and `markdown` only if you edit lessons and regenerate `index.html` via `python tools/build_reader.py`

> **Device note:** `course.py` and `workshop.py` auto-select Apple Silicon Metal (`mps`) when available and fall back cleanly to `cpu` on Intel Macs, Linux, and Windows (`--device cpu` or `--device mps` can also be forced explicitly).

---

## Quick Start: Run Locally on Your Machine

### 1. Clone the repository

```sh
git clone https://github.com/shnksi/learn-bio-ml.git
cd learn-bio-ml
```

*(Optional: clone [learn-genomics](https://github.com/shnksi/learn-genomics) into the same parent folder beside `learn-bio-ml` if you want cross-course `/biology/` links to load locally offline as well as from [course.shnksi.com](https://course.shnksi.com/).)*

### 2. Create the Python environment and install dependencies

**Option A — with `uv` (recommended, fastest):**

```sh
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r requirements.txt
source .venv/bin/activate
```

**Option B — with standard `python3` + `pip`:**

```sh
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
# If your platform does not have wheels for the pinned versions in requirements.txt:
# pip install numpy torch
```

### 3. Verify your machine and datasets

```sh
python course.py doctor
```

This checks your Python/PyTorch/MPS setup, verifies the bundled dataset SHA-256 checksums, and confirms all 16 units are ready.

### 4. Launch the interactive local course reader (recommended)

```sh
python workshop.py --open
```

On macOS, once `.venv` is created, you can also double-click **`Open ML Workshops.command`** in Finder.

This starts a local loopback server at **`http://127.0.0.1:8769/`** (keep the terminal window open while running experiments). Every unit follows the same concept-first flow:

1. **Read the concepts first** — plain-English intuition, real biological context, diagrams, and step-by-step walkthroughs before any math or code.
2. **Run the interactive workshop** — step through **1 Predict → 2 Build → 3 Run → 4 Evaluate** directly in the browser, executing real local NumPy/PyTorch runs on your machine (saved under `runs/reader/`).
3. **Write & verify code in the terminal** — lock in the math with short numerical checks in `practice/learner.py` and 6 from-scratch PyTorch builds in `practice/builders.py`.

*(You can also open [`index.html`](https://github.com/shnksi/learn-bio-ml/blob/HEAD/index.html) directly in a browser for offline reading and drafting builds without starting the server.)*

---

## Terminal / CLI Workflow

Prefer working straight from the terminal or alongside your editor?

```sh
python course.py list                     # List all 16 labs
python course.py run 1                    # Run Unit 01 (auto-selects mps or cpu)
python course.py run 7 --device cpu       # Force CPU explicitly
python practice/check.py 1                # Verify your Unit 01 exercise in practice/learner.py
python practice/build.py trainer          # Verify & train Builder 1 in practice/builders.py
python practice/build.py trainer --reference  # Compare against the reference implementation
```

### Full local verification suite

Run all dataset checksum checks, all 16 exercises, all 16 labs, all 6 PyTorch builders, and frozen CSV replay in temporary storage (never overwrites your `practice/` or `runs/` work):

```sh
python tools/verify.py --device cpu       # or --device mps on Apple Silicon
python tools/verify_workshops.py --device cpu
```

See [SETUP.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/SETUP.md) for more CLI options and [VERIFICATION.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/VERIFICATION.md) for benchmark timings and expected numbers on every unit.

---

## Curriculum Map (16 Units · 6 From-Scratch PyTorch Builds)

See [COMBINED-PATH.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/COMBINED-PATH.md) for the exact lockstep sequence pairing this course with **[Learn Genomics](https://course.shnksi.com/)**.

| Unit | Lesson | Real Data / Modality | Biology Companion | Builder | Time |
|---|---|---|---|---|---|
| 01 | [Count the animals](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/01-experimental-unit.md) | Mouse brain proteins (72 mice × 15 replicates) & 4-split taxonomy | S1–S2 (after Ch 00–08) | — | 2–3 h |
| 02 | [Differentiate a prediction](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/02-gradients.md) | Mouse proteins (NumPy logistic gradient & finite differences) | S1–S2 & Part 1 | — | 3–4 h |
| 03 | [Make a network learn on purpose](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/03-training.md) | Mouse proteins (MLP, AdamW & smoke-test diagnostics) | S3–S4 & Ch 09–11 | `trainer` | 3–4 h |
| 04 | [When ancestry confounds the predictor](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/04-ancestry-shift.md) | **1000 Genomes chr22** (1,163 AFR/EUR humans) | Part 5 · 26–29, S5, S7 & Lab 07 | — | 3–4 h |
| 05 | [Model how a count was observed](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/05-counts.md) | **Yeast *snf2Δ* RNA-seq** (6,571 genes) + NB exposure offset | Part 6 · 30–32, S6 & Lab 06 | — | 3–4 h |
| 06 | [Sequence transformers and zero-shot variant scoring](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/06-sequence-transformer.md) | ***E. coli* proteins** (RoPE MLM + zero-shot Δ-LLR) | Part 7 · 33–35A & Lab 10 | `transformer` | 4–6 h |
| 07 | [Regulatory DNA, reverse-complement CNNs and ISM](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/07-regulatory-dna.md) | ***E. coli* promoters/CDS** (RC-CNN + ISM + 21-mer split) | Part 9 · 39–45 & Labs 01–05 | `dnacnn` | 4–5 h |
| 08 | [Keep training correct at scale](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/08-systems.md) | Microbatches, stateful restarts, `bf16`, activation ckpt & SDPA | Part 9 · 40–45 (Long genomes) | — | 3–4 h |
| 09 | [Conditional flow matching and denoising](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/09-flow-matching.md) | **3D PDB backbones** (rectified flow vs. DDIM) + 2D microscopy | Part 8 · 36–38 (Methods) | — | 4–5 h |
| 10 | [Single-cell count VAEs and perturbation baselines](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/10-single-cell.md) | **10x PBMC3k** (mini-scVI NB-VAE + perturbation audit) | Part 10 · 47–48 & Lab 09 | `countvae` | 4–6 h |
| 11 | [Pass messages between neighboring cells](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/11-graphs.md) | Spatial k-NN tissue graphs & symmetry audits | Part 10 · 48–50 (Spatial) | — | 3–4 h |
| 12 | [Align biological modalities contrastively](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/12-contrastive.md) | **10x PBMC3k** split-gene multi-modal InfoNCE | Part 10 · 47–50 (Multi-omics) | — | 3–4 h |
| 13 | [3D protein geometry and SE(3) equivariance](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/13-structure-egnn.md) | **RCSB PDB chains** (1-dist vs. raw XYZ vs. **EGNN**) | Revisit Ch 08 (+ D1–D2 PP2A) | `egnn` | 4–6 h |
| 14 | [Adapt a pretrained model under homology splits](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/14-lora-transfer.md) | ***E. coli* proteins** (0-shared-8-mer LoRA + ESM-2 bridge) | Part 11 · 51–54 (+ D3 Repeats) | `lora` | 4–6 h |
| 15 | [Calibration, abstention and active wet-lab design](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/15-calibration-active.md) | Temperature scaling, rare-prevalence PR & **UCB active learning** | Part 11 · 55–56 (Clinical) | — | 3–5 h |
| 16 | [Freeze a model and defend the study](https://github.com/shnksi/learn-bio-ml/blob/HEAD/lessons/16-capstone.md) | Frozen SHA-256 checkpoint + Model Card + **3 Frontier Tracks** | Part 12 · 57–58 (+ D4–D5 SCA12) | Capstone | 6–10 h |

---

## Repository Layout

- `lessons/` — All 16 Markdown lessons with plain-English intuition, derivations, figures, and hand-ins.
- `practice/learner.py` — Your 16-function numerical & symmetry workbook (`python practice/check.py N`). Worked answers live in `practice/solutions.py`.
- `practice/builders.py` — Your **6 from-scratch PyTorch frontier builds** (`trainer`, `transformer`, `dnacnn`, `countvae`, `egnn`, `lora`).
- `bioml/` — Readable reference implementations for all 16 experiments (`python course.py run 1..16`).
- `data/` — Bundled open-licensed public datasets (~1.1 MB total) with provenance in [data/README.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/data/README.md) and [data/structures.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/data/structures.md).
- `workshop.py` & `index.html` — Live local interactive workshop runner and self-contained offline reader (rebuild after editing lessons via `python tools/build_reader.py`).
- `tools/esm2_probe.py` — Optional frontier bridge applying your `LoRALinear` adapter to `facebook/esm2_t6_8M_UR50D`.
- `MODEL-CARD.md`, `SETUP.md`, `STUDY-GUIDE.md`, `VERIFICATION.md` — Capstone template, setup reference, study rubric, and verified hardware results.
