

This page gets you from a fresh machine to a **verified, working development environment** for the *virtual-tissue* project in a handful of commands. Because the repository is at an early scaffold stage — the `model` package exists but is empty — a successful Quick Start here means one thing: a reproducible conda environment, the package installed in editable mode, and the smoke test passing. Everything else you might expect (running the model, training, evaluation) does not exist yet, so this page focuses on the foundation that every later contribution will build on.

Sources: [README.md](README.md#L1-L20), [CONTRIBUTING.md](CONTRIBUTING.md#L3-L16)

## What You Are Setting Up

Virtual Tissue aims to build one model that takes whichever of **H&E**, **Visium** and **PhenoCycler** measurements exist for a tissue sample and reconstructs a cell-resolved map of it — with honest uncertainty when a measurement is missing. You are joining at the very start of this effort: the repository currently contains the project scaffolding (packaging, environment locking, testing, linting) rather than model code. The concept sketch below shows where the project is heading; your Quick Start environment is the first concrete step toward it.

![Concept sketch: three modalities feed one shared representation that outputs a cell-resolved tissue map, with uncertainty widening as modalities are removed](https://github.com/unaite-bio/virtual-tissue/blob/main/assets/readme/concept.gif?raw=true)

Sources: [README.md](README.md#L36-L51)

## Prerequisites

Before touching the repository, install two things on your machine. The project standardises on **Miniforge** (a minimal conda distribution) plus **conda-lock**, which rebuilds the exact pinned environment from `conda-lock.yml`. Git is required to clone the repository, and the GitHub CLI is recommended for authentication. Note that you do **not** need to install Python yourself — Python 3.11 comes from the locked environment itself.

| Tool | Why you need it | One-time install |
|---|---|---|
| Miniforge (conda) | Creates and manages the `virtual-tissue` environment | [github.com/conda-forge/miniforge](https://github.com/conda-forge/miniforge) |
| conda-lock | Installs the fully pinned environment from `conda-lock.yml` | `conda install -n base -c conda-forge conda-lock` |
| Git | Clone the repo, create branches | [git-scm.com](https://git-scm.com) |
| GitHub CLI *(optional)* | Authenticating with GitHub for pull requests | `brew install gh && gh auth login` |

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L3-L6), [environment.yml](environment.yml#L1-L13)

## Install the Environment

The setup sequence is exactly seven steps, and it is worth understanding the shape of the pipeline before running it: you clone first, then rebuild the environment from the lock file, then install the package itself in editable mode so that your code changes are immediately visible to tests.

```mermaid
flowchart TD
    A["1. Install Miniforge"] --> B["2. conda install -n base -c conda-forge conda-lock"]
    B --> C["3. git clone + cd virtual-tissue"]
    C --> D["4. conda-lock install -n virtual-tissue conda-lock.yml"]
    D --> E["5. conda activate virtual-tissue"]
    E --> F["6. pip install -e ."]
    F --> G["7. pre-commit install"]
    G --> H["pytest"]
    H --> I{"Smoke test passes?"}
    I -- "yes" --> J["Environment ready"]
    I -- "no" --> K["Troubleshooting table"]
    K --> D
```

Run the setup block verbatim from your terminal:

```bash
git clone https://github.com/unaite-bio/virtual-tissue.git
cd virtual-tissue
conda-lock install -n virtual-tissue conda-lock.yml
conda activate virtual-tissue
pip install -e .
pre-commit install
```

Two files work together here, and knowing their division of labour will save you confusion later. `environment.yml` is the short, human-readable **source of truth** — six entries covering Python 3.11 and the tooling (pip, pytest, ruff, pre-commit, conda-lock) from the conda-forge and bioconda channels. `conda-lock.yml` is its machine-generated **pinned snapshot**: 4,595 lines of exact package versions with checksums, solved for three platforms (osx-arm64, linux-64, linux-aarch64). You always install from the lock file, never from `environment.yml` directly, so that every team member gets byte-identical packages.

> [!TIP]
> If a teammate changes `environment.yml` or `conda-lock.yml` and you pull their work, your existing environment silently drifts out of sync. The fix is a single command — re-run `conda-lock install -n virtual-tissue conda-lock.yml` after pulling — and this resync is listed in the team's day-to-day tips precisely because it is the most common "why doesn't it work anymore?" cause.

The `pip install -e .` step deserves a word of explanation for beginners: the `-e` flag means *editable*, so the `model` package is linked into your environment by reference rather than copied. When someone later adds real code under `src/model/`, your tests will see it immediately without reinstalling. The `pre-commit install` step registers formatting and lint hooks that run automatically on every `git commit` — if a commit is rejected, that is the hooks auto-fixing your files.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L8-L16), [environment.yml](environment.yml#L1-L13), [conda-lock.yml](conda-lock.yml#L1-L7)

## Verify Your Installation

Verification is deliberately minimal at this stage: run `pytest` and watch a single test pass. That test is the entire test suite right now — a smoke test that imports the `model` package and asserts it exists:

```python
# tests/test_smoke.py
import model

def test_import():
    assert model is not None
```

This small test is your gate: if it passes, then the conda environment resolved correctly, the editable install wired the src-layout package correctly, and your interpreter can find `model` — the whole toolchain is functioning end to end. Expected output looks like:

```text
tests/test_smoke.py .
========================= 1 passed in 0.02s =========================
```

The project's pytest configuration already filters out expensive tests by default via `addopts = "-m 'not gpu and not slow'"`, and two custom markers exist for when heavier tests appear. As a beginner you will almost always just run plain `pytest`:

| Command | What runs | When to use it |
|---|---|---|
| `pytest` | Fast suite only — `gpu` and `slow` tests deselected automatically | Everyday verification |
| `pytest -m gpu` | Tests tagged `@pytest.mark.gpu` | You changed GPU-dependent code |
| `pytest -m slow` | Tests tagged `@pytest.mark.slow` | You changed something long-running |

> [!TIP]
> Do not dismiss `test_import` as a trivial placeholder. Because the package lives in `src/model/` (a src-layout) and is installed editable via hatchling, a successful `import model` proves that the entire packaging path — `pyproject.toml` → hatchling wheel target → site-packages link — is configured correctly. When the first real module lands, this wiring is what makes it importable.

Sources: [tests/test_smoke.py](tests/test_smoke.py#L1-L6), [pyproject.toml](pyproject.toml#L17-L21), [CONTRIBUTING.md](CONTRIBUTING.md#L38-L41)

## Explore the EDA Notebook (Optional)

The repository ships one exploratory notebook, `notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb`, which works through data from the Causer et al. 2023 study (HPV+ oropharyngeal SCC with Visium, H&E and PhenoCycler measurements). It is a read-and-run artefact for understanding the data landscape, not part of the package — and there is one caveat before you launch Jupyter.

**The notebook will not run in the locked environment yet.** Its first code cell imports a scientific stack — `scanpy`, `anndata`, `tifffile`, `seaborn`, `matplotlib` — none of which are listed in `environment.yml` or `pyproject.toml` (whose runtime `dependencies` array is deliberately empty with the comment *"add as we go"*). For a quick private exploration you can `pip install` those ad hoc inside the activated environment, but the team rule is that any dependency meant to persist must go through `environment.yml` plus a re-lock, committed together. Until that happens, treat the notebook as documentation to read rather than code to execute.

Sources: [Christian_Causer_et_al_2023.ipynb](notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L8-L30), [pyproject.toml](pyproject.toml#L1-L4), [CONTRIBUTING.md](CONTRIBUTING.md#L48-L53)

## What's Inside Right Now

A precise map of the repository helps you calibrate expectations: this is a scaffold, and each piece below is functional scaffolding rather than placeholder noise. The tree shows every top-level artefact, annotated with its role.

```text
virtual-tissue/
├── environment.yml            # source of truth: 6 dependencies, conda-forge + bioconda
├── conda-lock.yml             # 4,595 lines of pinned builds for 3 platforms
├── pyproject.toml             # packaging (hatchling) + ruff + pytest config
├── src/
│   └── model/
│       └── __init__.py        # empty — the package scaffold awaiting real code
├── tests/
│   ├── __init__.py
│   └── test_smoke.py          # the single smoke test — your verification gate
├── notebooks/
│   └── Christian_EDA/
│       └── Christian_Causer_et_al_2023.ipynb   # exploratory data analysis
├── CONTRIBUTING.md            # canonical setup + team workflow
├── project_proposal.md        # the research plan (draft for team review)
└── README.md                  # project brief, team, and motivation
```

The component-level status table summarises what works today versus what is intentionally pending:

| Component | Role | Current status |
|---|---|---|
| `src/model/` | The model package (hatchling wheel target) | Empty `__init__.py` — scaffold only |
| `tests/test_smoke.py` | Import verification | Only test; must always pass |
| `pyproject.toml` | Packaging + tool config | Complete: Python ≥3.11, ruff line-length 100, `gpu`/`slow` markers |
| `environment.yml` → `conda-lock.yml` | Dependency declaration → pinned lock | Complete and reproducible across 3 platforms |
| Dev toolchain | pytest, ruff, pre-commit | Installed via the `dev` dependency group |
| Notebooks | Data exploration | One EDA notebook; needs extra packages to execute |

The architecture overview below shows how these pieces connect — from the human-edited source of truth, through the reproducibility layer, into the package and its verification:

```mermaid
flowchart LR
    subgraph SRC["Source of truth"]
        E["environment.yml<br/>6 dependencies"]
    end
    subgraph LOCK["Reproducibility layer"]
        L["conda-lock.yml<br/>4,595 pinned packages<br/>osx-arm64 · linux-64 · linux-aarch64"]
    end
    subgraph PKG["Package layer"]
        P["pyproject.toml<br/>hatchling · src layout"]
        M["src/model<br/>empty scaffold"]
    end
    subgraph QA["Verification layer"]
        T["tests/test_smoke.py"]
        R["ruff + pre-commit"]
    end
    E -- "conda-lock resolve" --> L
    L -- "conda-lock install" --> V[("virtual-tissue env<br/>Python 3.11")]
    P -- "pip install -e ." --> M
    M -- "import model" --> T
    R -. "runs on git commit" .-> M
```

Sources: [pyproject.toml](pyproject.toml#L1-L12), [conda-lock.yml](conda-lock.yml#L8-L22), [src/model/__init__.py](src/model/__init__.py#L1), [tests/test_smoke.py](tests/test_smoke.py#L1-L6)

## Troubleshooting

Most first-run failures fall into five buckets. Work through the table top to bottom before asking for help — each symptom maps to a verified cause in the repository's own documentation.

| Symptom | Likely cause | Fix |
|---|---|---|
| `conda-lock: command not found` | conda-lock was never added to the base environment | `conda install -n base -c conda-forge conda-lock` |
| `conda-lock install` fails with a platform/solve error | The lock file covers **osx-arm64, linux-64 and linux-aarch64 only** — there is no win-64 entry | Use WSL2 (Linux) on Windows machines |
| `ModuleNotFoundError: No module named 'model'` during pytest | You skipped `pip install -e .`, or the environment is not activated | `conda activate virtual-tissue && pip install -e .` |
| Commit rejected by pre-commit with reformatting | Hooks auto-fixed your files (expected behaviour) | `git add .` and commit again |
| Tests or imports break **after pulling** new work | `conda-lock.yml` changed upstream; your env is stale | Re-run `conda-lock install -n virtual-tissue conda-lock.yml` |

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L32-L41), [conda-lock.yml](conda-lock.yml#L14-L19)

## Where to Go Next

With the environment verified, the natural progression through this documentation deepens your context in three directions — the codebase itself, the team workflow, and the research plan the code will eventually serve:

1. **[Repository Layout and Current Status](3-repository-layout-and-current-status)** — a guided tour of every directory and file you just installed, expanding the summary table above.
2. **[Contributing Workflow](4-contributing-workflow)** — branches, draft PRs, squash-merges and the "no data in the repo" rules; note that direct pushes to `main` are blocked, so this is required reading before your first change.
3. **[Planned Architecture and Data Flow](5-planned-architecture-and-data-flow)** — what `src/model/` is destined to become: the multimodal reconstruction design sketched in the concept diagram.

For targeted deep dives when you need them: the mechanics of the lock file are covered in **[Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock)**, the marker system and test philosophy in **[Testing Strategy and Pytest Markers](26-testing-strategy-and-pytest-markers)**, and a full walkthrough of the exploratory notebook in **[Causer Dataset Exploratory Analysis Notebook](13-causer-dataset-exploratory-analysis-notebook)**. If you want the research "why" behind it all, start with **[Overview](1-overview)** and **[Project Brief and Success Criteria](6-project-brief-and-success-criteria)**.
