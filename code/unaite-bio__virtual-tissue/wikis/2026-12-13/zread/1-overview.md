

Welcome to **virtual-tissue**, the code repository of a research team in the inaugural Unaite Fellowship for AI in Biology (Paris, 2026–27). This page gives you the mental map you need before touching any code: what the project is trying to build, why the problem is hard, what state the repository is in today, and where to read next. No prior knowledge of spatial biology or benchmark design is assumed.

![Unaite Fellowship logo](https://github.com/unaite-bio/virtual-tissue/blob/main/assets/readme/unaite-logo.png?raw=true)

## What Is Virtual Tissue?

The project's one-line ambition is written into the repository itself: *rebuild the tissue, cell by cell, from whatever was measured*. Concretely, the team aims to build **one model** that accepts whichever of three measurement types exist for a tissue sample — **H&E** stained slides, **Visium** spatial gene expression, and **PhenoCycler** protein imaging — and reconstructs a **cell-resolved map of the tissue**: what each cell is, what state it is in, where it sits, and *how sure* the model is about each of those, even when a measurement is missing. The key word is *whatever*: the model must degrade gracefully when inputs are incomplete, and its uncertainty should widen honestly to match.

![Concept sketch: three modalities feed one shared representation that outputs a cell-resolved tissue map, with uncertainty widening as modalities are removed](https://github.com/unaite-bio/virtual-tissue/blob/main/assets/readme/concept.gif?raw=true)

Sources: [README.md](README.md#L8-L16), [README.md](README.md#L35-L37)

## Why the Problem Is Hard (and Why It Matters)

A pathology lab can examine the same tumour in several ways, but each method sees something the others cannot — and almost no real sample has all three. H&E is cheap, fast, and available in every hospital; Visium and PhenoCycler are rare and expensive. The motivating insight of the project is that a model which *learns from paired multi-modal data but still behaves sensibly on H&E alone* is a model a hospital could actually run. That is why the README describes the deliverable as a model that turns sparse, heterogeneous measurements into a unified cellular map of the tumour microenvironment.

Sources: [README.md](README.md#L41-L55), [README.md](README.md#L92-L93)

## The Three Measurements at a Glance

Before any code makes sense, you need an intuition for what each modality measures and where it is blind. The README's plain-terms summary is the best anchor for a beginner:

| Modality | What it measures | Resolution | What it cannot see |
|---|---|---|---|
| **H&E** | tissue morphology | single cell, by shape | any molecule directly |
| **Visium** | the whole transcriptome | spots holding several cells | which cell in a spot said what |
| **PhenoCycler** | multiplexed protein imaging | single cell | anything not on the antibody panel |

Note the complementarity: H&E sees *shape but not molecules*, Visium sees *molecules but cannot assign them to individual cells*, and PhenoCycler sees *individual cells but only the proteins on its panel*. Filling each other's blind spots is precisely what makes one shared model interesting.

Sources: [README.md](README.md#L59-L66)

## One Project, Two Layers: Vision and Benchmark

The repository operates on two levels, and confusing them is the most common beginner mistake. The **vision layer** is the README's brief: an interpretable model producing a cell-resolved virtual tissue from incomplete spatial multi-omics. The **execution layer** is a formal research proposal (`project_proposal.md`, a 419-line team document) that reframes the first nine months of work as a **held-out benchmark of pretrained encoders** — comparing, on a single shared dataset, how well existing "foundation model" encoders for each modality and various fusion strategies perform when none of them has ever seen the test data.

To read the architecture diagram below, you need two terms: an **encoder** is a pretrained neural network that turns raw data (an image, a gene-expression table) into a numeric vector called a **latent** — a compact summary of what the data contains. The diagram shows the intended data flow from raw measurements to the final virtual tissue:

```mermaid
flowchart LR
    subgraph MOD["Inputs: whichever measurements exist"]
        HE["H&amp;E - stained tissue image<br/>(shape of every cell)"]
        VIS["Visium - whole transcriptome<br/>(spots of several cells)"]
        PC["PhenoCycler - protein panel<br/>(single cells, limited markers)"]
    end
    subgraph CORE["One shared representation"]
        ENC["Per-modality encoders<br/>(pretrained foundation models)"]
        FUSE["Fusion / integration<br/>(one joint latent per spot or cell)"]
    end
    subgraph OUT["Virtual tissue output"]
        MAP["Cell-resolved map:<br/>what each cell is and where it sits"]
        UNC["Per-cell uncertainty,<br/>wider when inputs are missing"]
    end
    HE --> ENC
    VIS --> ENC
    PC --> ENC
    ENC --> FUSE
    FUSE --> MAP
    FUSE --> UNC
```

The proposal gives this vision measurable structure through two aims: **Aim 1** defines metrics that quantify integration quality — what information is shared across modalities (overlap), what stays modality-specific or is lost (underlap), and whether integration wrongly forces agreement where the biology actually disagrees. **Aim 2** asks whether the latent spaces capture known biology, using interpretability tools such as concept probes, sparse autoencoders, and concept erasure. The gap motivating all of this: the team found no published study that holds specimens, spatial units, probes and splits constant while varying pretrained encoders and fusion strategies across all three modalities.

> [!TIP]
> The benchmark framing is deliberate methodological armour: by auditing encoders on same-section data held out from every tool's training set, the team avoids the well-documented trap of developer-run evaluations, where authors benchmark their own models on data their models may have already seen.

Sources: [project_proposal.md](project_proposal.md#L1-L7), [project_proposal.md](project_proposal.md#L18-L22), [project_proposal.md](project_proposal.md#L53-L55), [README.md](README.md#L69-L93)

## Where the Code Stands Today

Honesty matters more than polish in an overview, so here is the actual state: **the repository is in its scaffolding phase**. The Python package `src/model` exists but contains only an empty `__init__.py` — there is no model code yet. The sole test imports the package and asserts it exists. The `pyproject.toml` declares *zero* runtime dependencies, with a comment that says exactly what is happening: `dependencies = [] # add as we go`. What *is* finished is the surrounding engineering infrastructure, which the next sections describe.

```mermaid
flowchart TB
    subgraph NOW["Committed today"]
        ENV["Environment layer<br/>environment.yml + conda-lock.yml<br/>(3 locked platforms)"]
        TOOL["Quality gates<br/>pytest + ruff + pre-commit"]
        CODE["Code layer<br/>src/model (empty) + smoke test"]
        PLAN["Planning layer<br/>project_proposal.md + EDA notebook"]
    end
    subgraph NEXT["Planned - proposal stage"]
        WRAP["Encoder wrappers"]
        FUS["Fusion strategies"]
        MET["Evaluation metrics"]
        INT["Interpretability toolkit"]
    end
    CODE -.-> WRAP
    CODE -.-> FUS
    CODE -.-> MET
    CODE -.-> INT
```

| Component | Status | Evidence |
|---|---|---|
| Environment & lock files | ✅ Complete | locked for macOS ARM, x86 Linux, ARM Linux |
| Linting, testing, pre-commit | ✅ Configured | ruff at 100-char lines; `gpu` / `slow` test markers defined |
| Model source code | ⬜ Empty scaffold | package exists, no modules yet |
| Runtime dependencies | ⬜ None yet | intentionally, "add as we go" |
| Research plan | ✅ Drafted | 9-month proposal with team of five |

> [!TIP]
> Do not install packages ad-hoc in this repository. The dependency protocol is strict: new dependencies go into `environment.yml`, the lock file is regenerated for all three platforms, and both files land in the same pull request — this is how the team keeps every machine identical.

Sources: [pyproject.toml](pyproject.toml#L1-L8), [pyproject.toml](pyproject.toml#L17-L23), [src/model/__init__.py](src/model/__init__.py#L1), [tests/test_smoke.py](tests/test_smoke.py#L1-L6), [environment.yml](environment.yml#L1-L13), [conda-lock.yml](conda-lock.yml#L13-L29)

## Repository at a Glance

The tree below is the complete layout on `main`. It is small by design: analysis lives in notebooks, plans live in Markdown, and the `src` package waits for real code.

```text
virtual-tissue/
├── README.md                  # project vision, in plain terms
├── project_proposal.md        # the 9-month benchmark blueprint (419 lines)
├── CONTRIBUTING.md            # setup + PR workflow + rules
├── pyproject.toml             # package metadata, ruff & pytest config
├── environment.yml            # conda dependency declaration
├── conda-lock.yml             # fully pinned environment, 3 platforms
├── assets/
│   ├── project_proposal/      # screenshot embedded in the proposal
│   └── readme/                # logo + concept animation
├── notebooks/
│   └── Christian_EDA/
│       └── Christian_Causer_et_al_2023.ipynb   # exploratory data analysis
├── src/
│   └── model/
│       └── __init__.py        # empty: the model will live here
└── tests/
    └── test_smoke.py          # verifies the package imports
```

A few orientation notes for each area. The `notebooks/` directory already contains real scientific work: an exploratory analysis of the **Causer et al. 2023** oropharyngeal SCC dataset (paired Visium + H&E with adjacent-section PhenoCycler), using the standard single-cell Python stack (`scanpy`, `anndata`, `tifffile`) to inspect images and expression tables — this notebook is one of the team's first contacts with the actual data formats. The `tests/` directory holds the minimal smoke test that keeps continuous integration honest from day one. The proposal embeds working evidence of data acquisition, such as an email screenshot confirming dataset details from the collaborating pathologist.

Sources: [notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb](notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L1-L30), [tests/test_smoke.py](tests/test_smoke.py#L1-L6), [project_proposal.md](project_proposal.md#L86-L93)

## Engineering Foundations You Can Rely On

Even though the model code is empty, the collaboration machinery is fully operational, and every contributor inherits it on day one. Setup is a four-command sequence from `CONTRIBUTING.md`: clone, install the locked environment via `conda-lock install`, activate, then `pip install -e .` for an editable package install. All changes reach `main` exclusively through pull requests — direct pushes are blocked — with branch naming conventions (`feat/…`, `fix/…`, `exp/…`, `docs/…`), squash merges, and a rule that pull requests stay under roughly 400 changed lines.

| Practice | Tool / rule | Why it exists here |
|---|---|---|
| Identical environments | `conda-lock.yml`, 3 platforms | biology code is sensitive to package versions |
| Code style | `ruff` (line length 100) | one formatter, zero debates |
| Test gating | `pytest` skips `gpu` and `slow` markers by default | CI stays fast; heavy tests run deliberately |
| Commit hygiene | `pre-commit` hooks | formatting fixes itself before review |
| Review process | PR-only to `main`, squash merge | clean history, no broken `main` |
| Data policy | **no data, model weights, or credentials in the repo — ever** | medical imaging data must never enter git |

The team structure behind this workflow is three mentors (single-cell foundation models, pathology from Gustave Roussy, representation learning) guiding five fellows, and the proposal already sketches how the five split into workstreams: data & registration, and one lead each for H&E, RNA, and protein encoders, plus evaluation & fusion.

> [!TIP]
> The "no data in the repo" rule is not bureaucratic caution — the project handles patient-derived tumour data, and the proposal treats held-out integrity (ensuring no benchmark model has seen the test data) as the core scientific premise. Keep datasets on external storage and reference them by path.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L8-L16), [CONTRIBUTING.md](CONTRIBUTING.md#L18-L28), [CONTRIBUTING.md](CONTRIBUTING.md#L40-L52), [pyproject.toml](pyproject.toml#L17-L23), [project_proposal.md](project_proposal.md#L316-L328), [README.md](README.md#L97-L109)

## Suggested Reading Path

This Overview is entry point 1 of 4 in **Get Started**. For a beginner contributing to this repository, the recommended progression is:

1. **[Quick Start](2-quick-start)** — get a working environment on your machine in minutes.
2. **[Repository Layout and Current Status](3-repository-layout-and-current-status)** — a deeper tour of every file than the summary above.
3. **[Contributing Workflow](4-contributing-workflow)** — branch, commit, and pull-request mechanics before your first change.
4. **[Planned Architecture and Data Flow](5-planned-architecture-and-data-flow)** — the target design the empty `src/model` package will grow into.

From there, the **Deep Dive** section expands in the order the project itself was conceived: the founding brief and success criteria in **[Project Brief and Success Criteria](6-project-brief-and-success-criteria)**, the biology of the three measurement types in **[Modality Complementarity: H&E, Visium, PhenoCycler](7-modality-complementarity-hande-visium-phenocycler)**, why existing benchmarks fall short in **[Related Benchmarks and the Research Gap](8-related-benchmarks-and-the-research-gap)**, and a worked example of real data exploration in the **[Causer Dataset Exploratory Analysis Notebook](13-causer-dataset-exploratory-analysis-notebook)**. If you only remember one thing from this page: the code is young, the plan is mature, and the engineering rules are strict — read the plan, respect the workflow, and the repository will make sense.
