

This page gets VCDesign running on your machine with a single synthetic demonstration — no biological data, no GPU, and no Hugging Face download required. You will install the package, execute the bundled Candidate Effect Distillation (CED) smoke demo, and confirm the installation with the protocol test suite. The entire path takes roughly ten minutes and exercises the same code modules that the full reproduction pipeline uses, so everything you verify here transfers directly to real experiments later.

![VCDesign framework overview](https://github.com/Boom5426/VCDesign/blob/main/assets/vcdesign_overview.png?raw=true)

Sources: [README.md](/README.md#L77-L94)

## Prerequisites: One Hard Requirement

**Python 3.11 is required — exactly.** The project metadata pins the supported interpreter range to `>=3.11,<3.12`, which means 3.11.x only: Python 3.10 and 3.12 will both be rejected by pip during installation. The only other hard dependency is `numpy` in the range `>=1.26,<2`, which pip resolves automatically. Everything else is an optional extra group you choose at install time.

Sources: [README.md](/README.md#L79-L81), [pyproject.toml](/pyproject.toml#L5-L11)

## Step 1 — Clone and Install

The documented quick-start sequence is five commands: clone the repository, create a virtual environment with Python 3.11, activate it, install the package in editable mode with extras, then run the demo and tests.

```bash
git clone https://github.com/Boom5426/VCDesign-CED.git
cd VCDesign-CED
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[model,data,dev]"
python examples/ced_demo.py
python -m pytest -q
```

Note that the package lives under `src/` and is discovered via setuptools package-finding with namespaces enabled — this is why the **editable install** (`-e`) is essential before running `examples/ced_demo.py`, which imports `gene_open_inverse` as a top-level package.

Sources: [README.md](/README.md#L83-L91), [pyproject.toml](/pyproject.toml#L20-L23)

### Choosing an Install Route

The command above (`.[model,data,dev]`) is the recommended route for exploration. Three routes are documented, each for a different situation:

| Route | Command | Use when | Trade-off |
| :--- | :--- | :--- | :--- |
| **A. Editable + extras** | `pip install -e ".[model,data,dev]"` | First-time exploration and running tests | Pulls the default PyTorch build, which may be the CUDA variant |
| **B. Exact tested CPU environment** | `pip install -r requirements-cpu.txt` then `pip install -e . --no-deps` | CPU-only machines, byte-exact verification | Pinned `torch==2.4.1` CPU build; skips multi-gigabyte GPU libraries |
| **C. GPU training** | Install PyTorch 2.4 for your CUDA version, then remaining deps from `requirements.txt` | Reproducing the paper training runs | Requires a CUDA system; out of scope for a first smoke test |

> [!TIP]
> Route B ends with `pip install -e . --no-deps` deliberately: `requirements-cpu.txt` must own the PyTorch build (it adds the CPU wheel index and pins `torch==2.4.1`), so `--no-deps` prevents a later resolve from silently replacing it with the CUDA variant — on Linux, default pip installs several gigabytes of GPU libraries that CPU verification never uses.

Sources: [README.md](/README.md#L83-L108), [requirements-cpu.txt](/requirements-cpu.txt#L1-L6)

### What Each Extra Group Installs

The optional dependency groups map directly to what you plan to do:

| Extra | Packages | Needed for |
| :--- | :--- | :--- |
| `model` | `scipy`, `torch>=2.4,<2.5` | Training the base scorer, randomized SVD operations |
| `data` | `anndata`, `pandas`, `scikit-learn` | Loading four-context packs and knowledge features |
| `figures` | `matplotlib` | Plotting utilities |
| `dev` | `pytest>=8.3,<9` | The protocol test suite (`pytest -q`) |

The demo itself only needs `numpy` plus the package code, but the test suite requires `dev`, and Route A is simply the union of what a beginner will touch first.

Sources: [pyproject.toml](/pyproject.toml#L14-L18), [README.md](/README.md#L83-L91)

## Step 2 — Run the Smoke Demo and Read Its Output

```bash
python examples/ced_demo.py
```

A passing run prints exactly two lines:

```text
synthetic demo only; ranked candidate indices: [...five integers...]
all-missing raw effect scores: [0.0, 0.0]
```

Two properties of this output are worth understanding now. First, the ranking indices are deterministic because the random generator is seeded once (`np.random.default_rng(7)`) at the top of `main()` — the same script produces the same ordering on every run. Second, the all-missing scores are **exactly** `0.0`, not approximately zero: the demo forces the final two candidates' effect vectors to zero (they have no knowledge modality present), and the frozen contract fixes the all-missing score at `0.0` — the cosine's own indifference point — rather than tuning it.

> [!TIP]
> Read the two printed lines as a contract check, not a result: line one proves score fusion and ranking terminate sanely, line two proves the missing-knowledge protocol fires. The README is explicit that these scores are a software smoke test, not a biological result — the demo's synthetic data carries no biology by construction.

Sources: [examples/ced_demo.py](/examples/ced_demo.py#L17-L44), [src/gene_open_inverse/candidate_effect_distillation_v1/contract.py](/src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L30-L36), [README.md](/README.md#L93-L94)

## What the Demo Actually Does — Five Concepts in One Script

The 49-line demo compresses the entire CED pipeline into five steps. This is the same conceptual flow you will meet in production form later, so it pays to trace it once:

```mermaid
flowchart LR
    S["Synthetic latent<br/>80 cells x 5 factors"] --> R["Response matrix<br/>80 rows x 32 genes"]
    S --> K["Knowledge features<br/>STRING (12 dims) + MAPKG (10 dims)"]
    K --> F["static_features<br/>presence flags, 2 all-missing rows"]
    R -->|"first 64 rows"| B["randomized_basis<br/>rank 8"]
    B --> P["RidgePath fit on<br/>basis projections"]
    F --> P
    K -->|"last 16 rows"| P
    P --> E["reconstruct effects<br/>zero all-missing rows"]
    R -->|"row 64"| G["target direction<br/>unit-normalized"]
    E --> C["cosine alignment<br/>effect score"]
    G --> C
    Q["random base score<br/>illustrative"] --> Z["row_z fusion<br/>z-standardized sum"]
    C --> Z
    Z --> O["lexsort<br/>rank candidates, print top-5"]
```

Each demo step has a production counterpart with stricter parameters:

| Demo step (`ced_demo.py`) | Concept in one sentence | Production counterpart |
| :--- | :--- | :--- |
| `basis.randomized_basis(..., rank=8)` (L31) | Compress historical responses into a low-rank response basis | Basis rank **256**, fixed in advance, uncentered SVD — [Response Basis via Randomized SVD](7-response-basis-via-randomized-svd) |
| `RidgePath(...).predict(..., penalty=1.0)` (L33-L34) | Map knowledge features to basis coordinates with ridge regression | 5-fold penalty grid `1e-2…1e5`, selected by held-out mean cosine — [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor) |
| `fused = row_z(base) + row_z(effect)` (L41) | Standardize each branch per query row, then sum | Per-row standardization over the full scored pool — [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion) |
| `effect[~present_any] = 0.0` (L35) | Candidates with no knowledge get the neutral score, not a learned one | Frozen `ALL_MISSING_SCORE = 0.0` — [Missing-Knowledge Score Handling](10-missing-knowledge-score-handling) |
| `np.lexsort(..., -fused[0])` (L42) | Order candidates by fused score for the top-B decision | Budget-based ranking and BU@B evaluation |

The demo's training/inference split also mirrors the real protocol's legality rules: the ridge predictor is fitted on the first 64 rows only, and a deployment candidate's measured response is never an inference input — scoring reads static knowledge alone.

Sources: [examples/ced_demo.py](/examples/ced_demo.py#L31-L42), [src/gene_open_inverse/candidate_effect_distillation_v1/contract.py](/src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L50-L60), [README.md](/README.md#L110-L122)

## Step 3 — Confirm with the Protocol Test Suite

```bash
python -m pytest -q
```

Pytest is configured to collect tests from `src/gene_open_inverse`, so a bare `pytest -q` from the repository root runs every contract and protocol test in the source tree. One behavior to be aware of: the protocol checks in `revision_v1`, `external_baselines_v1`, and `open_vocab_generalization_v1` were hardened after external review to **fail under pytest** when their checks do not hold — previously only their standalone runners reported failure. A green run therefore means the frozen protocol invariants (basis geometry, ridge penalty selection, fusion normalization, all-missing scoring) hold on your install, which is exactly the guarantee the demo alone cannot give.

Sources: [pyproject.toml](/pyproject.toml#L28-L29), [README.md](/README.md#L90), [README.md](/README.md#L131-L133), [REPRODUCE.md](/REPRODUCE.md#L19-L24)

## Troubleshooting the First Run

| Symptom | Cause | Fix |
| :--- | :--- | :--- |
| pip refuses to install the package | Interpreter is outside `>=3.11,<3.12` (e.g., 3.10 or 3.12) | Create the venv explicitly with `python3.11 -m venv .venv` |
| `ModuleNotFoundError: gene_open_inverse` | Package under `src/` is not importable | Run the editable install first: `pip install -e ...` |
| pip downloads multi-gigabyte CUDA libraries on a CPU-only Linux box | Default PyTorch index resolves to the CUDA build | Switch to Route B: `requirements-cpu.txt` + `pip install -e . --no-deps` |
| `pytest` reports failures in `revision_v1` / `external_baselines_v1` / protocol modules | Post-review hardening: these checks now fail pytest when they do not hold | Treat as a signal, not noise — re-check your install route and revisit the verification page |
| Demo prints different numbers than a colleague's run | The RNG seed (`default_rng(7)`) is pinned, but results depend on the same environment | Compare only within identical installs; the demo's determinism guarantee is per-environment, seeded reproducibility |

Sources: [pyproject.toml](/pyproject.toml#L10-L18), [requirements-cpu.txt](/requirements-cpu.txt#L1-L6), [README.md](/README.md#L133)

## The Project You Just Installed

Your working tree follows a fixed layout: versioned protocol modules under `src/gene_open_inverse/`, the portable paper-run configuration in `configs/`, the synthetic demonstration in `examples/`, and integrity utilities in `tools/`. The two sub-projects the demo touched are `candidate_effect_distillation_v1` (basis, predictor, fusion, evaluation) and `final_clean_model_v1` (the base scorer and locked evaluation).

```text
src/gene_open_inverse/
├── candidate_effect_distillation_v1/  CED basis, predictor, fusion, evaluation
├── final_clean_model_v1/              base scorer, selection, locked evaluation
├── four_context_v1/                   K562/RPE1/HepG2/Jurkat data contracts
├── external_baselines_v1/             comparator adapters and reporting
├── open_vocab_generalization_v1/      masking and open-vocabulary analyses
├── revision_v1/                       corrections made after external review
└── model/                             knowledge features and model components

configs/                               portable paper-run configuration
examples/                              synthetic end-to-end demonstration
tools/                                 integrity and release utilities
paper/                                 manuscript PDF
```

Note what is *not* in the repository: large processed inputs and frozen artifacts live in the companion Hugging Face release, not in git. GitHub holds only the source, configuration, synthetic demo, and manuscript.

Sources: [README.md](/README.md#L195-L214)

## Where to Go Next

You now hold the smallest complete loop: install → demo → tests. The path branches depending on your goal, and both branches build on what you just verified:

```mermaid
flowchart TB
    I["Install complete<br/>Route A or B"] --> D["Smoke demo<br/>examples/ced_demo.py"]
    I --> V["Frozen release path"]
    D --> T["pytest -q<br/>protocol tests green"]
    T --> Q1{"Goal?"}
    Q1 -->|"Understand the method"| DD["Deep Dive pages<br/>basis, predictor, fusion, missingness"]
    Q1 -->|"Touch real data"| FV["Download HF dataset<br/>verify SHA-256 manifest"]
    Q1 -->|"Reproduce the paper"| RP["Train with<br/>configs/paper_run_v1.json"]
    V --> FV
    FV --> RP
```

**Recommended reading order** from this page:

1. [Repository Map and Entry Points](3-repository-map-and-entry-points) — a guided tour of the module tree you saw above, so the production modules stop being names.
2. [Verifying the Frozen Data Release](4-verifying-the-frozen-data-release) — how `tools/verify_processed_data.py` checks every downloaded byte against `DATA_MANIFEST.json` (it rejects symlinks, path traversal, duplicate entries, and any size or SHA-256 mismatch before printing `verified N/M processed-data files`).
3. The four Deep Dive pages matching the demo's five steps: [Response Basis via Randomized SVD](7-response-basis-via-randomized-svd), [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor), [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion), and [Missing-Knowledge Score Handling](10-missing-knowledge-score-handling).
4. When you are ready for real runs: [Training Pipeline and Locked Checkpoints](12-training-pipeline-and-locked-checkpoints) and the full command sequence in [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-conntracts).

For orientation first, the catalog's [Overview](1-overview) page places the demo you just ran inside the finite-budget intervention design problem; the entry points below are the bridge between this page and those:

| Goal | Entry point | Catalog coverage |
| :--- | :--- | :--- |
| Try CED without external data | `examples/ced_demo.py` | This page |
| Verify the processed release | `tools/verify_processed_data.py --root .` | [Verifying the Frozen Data Release](4-verifying-the-frozen-data-release) |
| Inspect the frozen run contract | `configs/paper_run_v1.json` | [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-conntracts) |
| Run the complete command sequence | `REPRODUCE.md` | [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-conntracts) |
| Understand the source tree | `PROJECT_STRUCTURE.md` | [Repository Map and Entry Points](3-repository-map-and-entry-points) |
