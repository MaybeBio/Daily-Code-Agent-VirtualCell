

This page gives you an honest map of what exists in the `virtual-tissue` repository right now, what each file and directory is for, and — just as importantly — what does *not* exist yet. If you are new to the project, this is the page that calibrates your expectations: you will find a fully configured development environment and rich project documentation, but almost no source code. That is not an accident; it is a deliberate "infrastructure-first" starting point.

The repository serves a single research goal: building one model that takes whichever of **H&E**, **Visium**, and **PhenoCycler** measurements exist for a tissue sample and reconstructs a cell-resolved map of that tissue, widening its uncertainty honestly when a measurement is missing. Everything in the repo today either supports that goal's *process* (environment, tooling, contributing rules) or its *planning* (README, proposal, exploratory notebook) — the model itself is still an empty shell.

Sources: [README.md](README.md#L12-L21)

## The Repository at a Glance

The top level of the repository is organized around a simple mental model with three layers: **configuration** (how the project builds and runs), **code** (what is implemented so far), and **knowledge** (what the project is about and how to work on it). Here is the full tree as it exists on `main`:

```text
virtual-tissue/
├── README.md                  # Project story: goal, modalities, brief, team
├── CONTRIBUTING.md            # Setup, branch/PR workflow, repo rules
├── project_proposal.md        # 419-line research proposal (draft for review)
├── pyproject.toml             # Package metadata, build backend, pytest & ruff config
├── environment.yml            # Conda environment definition (source of truth)
├── conda-lock.yml             # Fully pinned, cross-platform lock file
├── assets/
│   ├── readme/                # Logo files + concept animation
│   └── project_proposal/      # Screenshot supporting the proposal
├── notebooks/
│   └── Christian_EDA/         # Exploratory analysis of the Causer et al. 2023 dataset
├── src/
│   └── model/
│       └── __init__.py        # Empty placeholder — the model is not written yet
└── tests/
    ├── __init__.py            # Empty package marker
    └── test_smoke.py          # Single smoke test: can we import `model`?
```

Visually, the layers relate like this — configuration feeds both the code and the tests, while the documentation layer explains the *why* behind it all:

```mermaid
flowchart TD
    subgraph Config["Configuration Layer"]
        ENV["environment.yml<br/>(dependency source of truth)"]
        LOCK["conda-lock.yml<br/>(pinned versions, 3 platforms)"]
        PY["pyproject.toml<br/>(build, pytest, ruff)"]
        ENV -- "conda-lock resolves" --> LOCK
    end

    subgraph Code["Code Layer (mostly scaffold)"]
        SRC["src/model/__init__.py<br/>(empty placeholder)"]
        TST["tests/test_smoke.py<br/>(import check)"]
    end

    subgraph Docs["Knowledge Layer"]
        README["README.md<br/>(project story)"]
        PROP["project_proposal.md<br/>(research plan)"]
        CONTRIB["CONTRIBUTING.md<br/>(how to work here)"]
        NB["notebooks/<br/>(exploratory analysis)"]
    end

    LOCK -- "conda-lock install" --> SRC
    PY -- "defines test suite" --> TST
    README -.-> PROP
    CONTRIB -.-> PY
```

The following table summarizes every top-level item and its role, so you can quickly find where a given kind of change belongs:

| Path | Type | Purpose | Status |
|---|---|---|---|
| `src/model/` | Python package | Home of the future virtual-tissue model | Empty placeholder |
| `tests/` | Python package | Test suite (pytest-based) | One smoke test |
| `notebooks/Christian_EDA/` | Jupyter notebook | Exploratory analysis of Causer et al. 2023 data | Present, runnable |
| `assets/` | Static files | Logos, concept animation, proposal screenshot | Complete |
| `pyproject.toml` | Config | Packaging, pytest markers, ruff style | Fully configured |
| `environment.yml` | Config | Conda environment definition | Fully configured |
| `conda-lock.yml` | Config | Pinned dependency versions | Generated, do not edit |
| `README.md` | Docs | Project overview and brief | Complete |
| `project_proposal.md` | Docs | Benchmark research proposal | Draft for team review |
| `CONTRIBUTING.md` | Docs | Setup and collaboration workflow | Complete |

Sources: [README.md](README.md#L1-L37), [pyproject.toml](pyproject.toml#L1-L23), [environment.yml](environment.yml#L1-L13), [conda-lock.yml](conda-lock.yml#L1-L30), [CONTRIBUTING.md](CONTRIBUTING.md#L1-L53), [project_proposal.md](project_proposal.md#L1-L8)

## The Source Code: A Deliberate Scaffold

The most important fact about this repository's current status is what the `src/` directory *doesn't* contain. The `model` package exists only as an empty `__init__.py` — there is no class, no function, no model code at all. The packaging configuration confirms this is intentional: `pyproject.toml` declares `dependencies = []` with the comment `# add as we go`, and the build system (Hatchling) is configured to package exactly one wheel target, `src/model`. Python compatibility is fixed at `>=3.11`, so any code added later can safely use modern language features.

The test suite mirrors this minimalism. `tests/test_smoke.py` contains exactly one test that imports the `model` package and asserts it is not `None`. Its job is not to test logic (there is none yet) but to prove the **packaging and import pipeline works end-to-end**: after `pip install -e .`, Python can find the package, which means the build configuration is correct before anyone writes real code against it.

| Configuration fact | Value in `pyproject.toml` | What it means for you |
|---|---|---|
| Package name / version | `virtual-tissue` v0.1.0 | Version 0.x signals pre-release research code |
| Runtime dependencies | `[]` ("add as we go") | Nothing to install from PyPI yet |
| Dev dependencies | `pytest`, `ruff`, `pre-commit` | Linting and testing tooling is ready |
| Build backend | `hatchling`, wheel from `src/model` | Editable installs (`pip install -e .`) work today |
| Python requirement | `>=3.11` | Modern Python only |
| Ruff line length | 100 characters | Your formatter/linter will enforce this |
| Pytest markers | `gpu`, `slow` | Skipped by default; opt in with `pytest -m gpu` or `-m slow` |

> [!TIP]
> The empty `src/model/__init__.py` is a feature, not an omission: it lets the single smoke test pass, which keeps CI green from day one. When you add the first real module, drop it into `src/model/` and the wheel packaging will pick it up automatically — no build config changes needed.

Sources: [pyproject.toml](pyproject.toml#L1-L23), [tests/test_smoke.py](tests/test_smoke.py#L1-L6)

## Reproducible Environment Infrastructure

Before any model code exists, the team has invested heavily in making the *environment* reproducible. The pattern uses two files with distinct roles. `environment.yml` is the human-readable **source of truth**: it names the conda channels (`conda-forge` and `bioconda`, with `nodefaults` for isolation) and lists a deliberately small dependency set — Python 3.11, pip, and exactly the three dev tools from `pyproject.toml` (pytest, ruff, pre-commit) plus `conda-lock` itself.

`conda-lock.yml` is the machine-generated output of resolving that definition: **4,595 lines** of pinned package versions with checksums, locked for three platforms — `osx-arm64`, `linux-64`, and `linux-aarch64` — so macOS (Apple Silicon) and both common Linux architectures produce bit-identical environments. The file's header explicitly warns `DO NOT EDIT!`; it is only ever regenerated via `conda-lock`, never hand-modified.

| File | Role | You edit it? | Typical command |
|---|---|---|---|
| `environment.yml` | Declares *what* dependencies the project needs | Yes — when adding a dependency | `conda env update -f environment.yml` |
| `conda-lock.yml` | Pins *exactly which versions* get installed | No — generated file | `conda-lock install -n virtual-tissue conda-lock.yml` |

Note that bioinformatics-relevant channels (`conda-forge`, `bioconda`) are already configured even though no bioinformatics packages are installed yet — the channel plumbing anticipates the spatial-omics tooling the benchmark will need. The full dependency-addition workflow (edit `environment.yml`, re-lock for all three platforms, commit both files in the same PR) is spelled out in [Contributing Workflow](4-contributing-workflow), and the rationale for lock files is covered in [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock).

Sources: [environment.yml](environment.yml#L1-L13), [conda-lock.yml](conda-lock.yml#L1-L30), [CONTRIBUTING.md](CONTRIBUTING.md#L39-L46)

## Documentation and Research Materials

The repository's real weight today is in its documentation, which captures the project's intellectual direction. The `README.md` explains the project in plain terms: each of the three modalities sees something the others cannot — **H&E** shows cell shapes and tissue architecture, **Visium** reads the whole transcriptome but in multi-cell spots, **PhenoCycler** measures dozens of proteins per single cell but only those on its panel — and the model must fuse whichever subset exists while reporting calibrated uncertainty. The README also states the mentor-set brief, the methods named in it (cross-modal representation learning, morphology-guided deconvolution, optimal transport alignment), and the team of three mentors and five fellows:

![Concept animation: three modalities feeding one shared representation with uncertainty widening as modalities are removed](https://github.com/unaite-bio/virtual-tissue/blob/main/assets/readme/concept.gif?raw=true)

`project_proposal.md` is the most substantial planning document — 419 lines, currently marked **"Draft for team review"** and dated 27 October 2026. It proposes a held-out benchmark of pretrained encoders for same-section H&E + Visium + PhenoCycler data, with a gap-analysis table comparing ~15 existing benchmarks (HEST, HESCAPE, STP-BENCH, PhenoBench, and others) against the tri-modal, same-section, held-out setting this project targets. Its two aims — measuring integration quality via overlap/underlap metrics, and probing what biology the latent spaces capture — structure the entire Deep Dive section of this documentation.

Finally, the `notebooks/` and `assets/` directories connect planning to data. `notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb` is an exploratory data analysis of the Causer et al. 2023 dataset — the only place in the repo where actual data work has begun — and is documented in depth in [Causer Dataset Exploratory Analysis Notebook](13-causer-dataset-exploratory-analysis-notebook). The `assets/` directory holds presentation materials: the Unaite Fellowship logo in light and dark variants, the concept animation shown above, and a screenshot accompanying the proposal.

| Material | Location | Character | Detailed documentation |
|---|---|---|---|
| Project story & brief | `README.md` | Plain-language overview for newcomers | [Overview](1-overview) |
| Research proposal | `project_proposal.md` | 419-line benchmark design draft | [Project Brief and Success Criteria](6-project-brief-and-success-criteria) |
| Collaboration rules | `CONTRIBUTING.md` | Setup, branches, PRs, repo rules | [Contributing Workflow](4-contributing-workflow) |
| Exploratory analysis | `notebooks/Christian_EDA/` | Jupyter EDA of Causer et al. 2023 | [Causer Dataset Exploratory Analysis Notebook](13-causer-dataset-exploratory-analysis-notebook) |
| Visual assets | `assets/readme/`, `assets/project_proposal/` | Logos, concept GIF, screenshot | — |

Sources: [README.md](README.md#L41-L71), [project_proposal.md](project_proposal.md#L1-L60), [CONTRIBUTING.md](CONTRIBUTING.md#L1-L53)

## Current Status Summary: What Works, What's Empty, What's Coming

Bringing all the evidence together, the repository's status falls cleanly into three buckets. **Working today:** the packaging pipeline (`pip install -e .` against the Hatchling backend), the import smoke test, the locked three-platform conda environment, the lint/test tooling (ruff at 100 chars, pytest with `gpu`/`slow` markers excluded by default), and the complete documentation set. **Deliberately empty:** the `src/model` package and the runtime dependency list — both explicitly built to grow incrementally. **Planned but absent:** data loaders, encoder baselines, fusion strategies, evaluation metrics, and the interpretability toolkit, all of which exist only as prose in `project_proposal.md` and the Deep Dive pages.

You can verify the "working today" claims yourself in under a minute by following the setup in `CONTRIBUTING.md` and then running `pytest` — the fast suite (just the smoke test) passes, while `pytest -m gpu` and `pytest -m slow` run nothing because no tests carry those markers yet. The markers exist so that when GPU-heavy and long-running tests arrive, they will be excluded from everyone's default runs automatically.

| Component | Status | Evidence |
|---|---|---|
| Package build & editable install | ✅ Working | Hatchling config, wheel target `src/model` |
| Test suite | ✅ Working (1 smoke test) | `test_import` passes; `gpu`/`slow` markers reserved |
| Reproducible environment | ✅ Working | Lock file resolved for 3 platforms |
| Model implementation | ⬜ Empty scaffold | `src/model/__init__.py` is empty |
| Runtime dependencies | ⬜ Intentionally none | `dependencies = [] # add as we go` |
| Benchmark infrastructure | 📝 Planned only | Proposal draft, no code |

> [!TIP]
> The `dependencies = [] # add as we go` comment is the project's operating philosophy in miniature: nothing is added until it's needed, but the *mechanism* for adding it (environment.yml → conda-lock → same-PR commit rule) is fully specified up front. Expect every future contribution to follow this add-as-needed pattern.

Sources: [pyproject.toml](pyproject.toml#L1-L23), [tests/test_smoke.py](tests/test_smoke.py#L1-L6), [CONTRIBUTING.md](CONTRIBUTING.md#L47-L53), [project_proposal.md](project_proposal.md#L20-L40)

## Where to Go Next

Now that you know exactly what the repository contains today, the logical next steps depend on what you want to do:

- **To start contributing code**: read [Contributing Workflow](4-contributing-workflow), which expands on the setup commands, branch naming (`feat/…`, `fix/…`, `exp/…`, `docs/…`), draft-PR practice, and the hard rules (no data or credentials in the repo, squash-merge only, PRs under 400 lines).
- **To understand what the model will become**: [Planned Architecture and Data Flow](5-planned-architecture-and-data-flow) describes the target system that the empty `src/model` scaffold is destined to hold.
- **To dig into the research plan**: [Project Brief and Success Criteria](6-project-brief-and-success-criteria) unpacks the mentor-set brief summarized in the README, while [Related Benchmarks and the Research Gap](8-related-benchmarks-and-the-research-gap) expands the proposal's gap-analysis table.
- **To see the only real data work so far**: [Causer Dataset Exploratory Analysis Notebook](13-causer-dataset-exploratory-analysis-notebook) walks through the single notebook in `notebooks/`.
- **For environment details**: [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock) and [Testing Strategy and Pytest Markers](26-testing-strategy-and-pytest-markers) cover the infrastructure summarized above.

If you arrived here from [Quick Start](2-quick-start), you now have the full lay of the land; if you are heading to your first PR, [Contributing Workflow](4-contributing-workflow) is the natural continuation.
