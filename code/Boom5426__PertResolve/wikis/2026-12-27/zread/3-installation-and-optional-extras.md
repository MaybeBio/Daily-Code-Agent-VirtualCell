

PertResolve is designed so that its core measurement-resolution diagnostics run on the smallest possible dependency footprint — just NumPy and pandas — with heavier scientific libraries attached only when your specific workflow demands them. This page covers how to install the package from source, how to choose among the four optional extras (`io`, `bench`, `esm`, `dev`), and how the repository keeps its dependency metadata from drifting apart. By the end, you will have a working environment verified by the bundled demo, and a clear picture of which extra (if any) your task needs.

![PertResolve framework overview](https://github.com/Boom5426/PertResolve/blob/main/assets/fig1_overview.png?raw=true)

Sources: [README.md](README.md#L74-L84)

## Why the Core Install Is Deliberately Small

The design decision is stated directly in the packaging metadata: *"The resolution diagnostics are deliberately numpy-only. Everything they compute is a distance, a mean or a rank, and requiring a scientific stack to answer 'can this dataset arbitrate a model comparison' would put the answer out of reach of the people who most need it, before they have committed to a pipeline."* In other words, if you only want to measure how much resolution your dataset has, you should not need to install torch, scipy or scikit-learn first.

The core dependency list reflects this: `numpy>=1.23` and `pandas>=1.5`, nothing more. Python 3.10+ is required, the license is MIT, and the package declares one console entry point, `pertresolve-resolution`, which becomes available on your PATH after installation. Verification of this claim in the source code is straightforward: the resolution modules (`profiles`, `window`, `recovery`, `scaling`, `report`), the θ₆ feature computer, and the prediction-evaluation metrics (`pds.py`, `direction_metrics.py`, `de_metrics.py`, `metrics.py`) all import only NumPy (and, for the benchmark loader, pandas) at module level.

Sources: [pyproject.toml](pyproject.toml#L28-L36), [pyproject.toml](pyproject.toml#L10-L11), [pyproject.toml](pyproject.toml#L50-L52), [bench.py](pertresolve/bench.py#L3-L4), [features.py](pertresolve/features.py#L1-L2), [pds.py](pertresolve/evaluation/pds.py#L9)

The dependency architecture is layered — the core answers resolution questions, and each extra unlocks one adjacent workflow:

```mermaid
flowchart TD
    subgraph CORE["Tier 0 — Core: pip install -e ."]
        direction LR
        NP["numpy ≥1.23"]
        PD["pandas ≥1.5"]
    end

    subgraph RES["Resolution diagnostics (always available)"]
        RESD["resolution/: window · recovery<br/>· scaling · report"]
        FEAT["features.py — θ₆ vector"]
        EVAL["evaluation/ — PDS, direction,<br/>DE metrics"]
        BNCH["bench.py — PertResolveBench"]
    end

    subgraph IO["Tier 1 — io extra"]
        AD["anndata ≥0.9 + scikit-learn ≥1.2"]
    end

    subgraph BENX["Tier 1 — bench extra"]
        SC["scipy ≥1.10 · scikit-learn ≥1.2<br/>· pyyaml ≥6.0 · openpyxl ≥3.1"]
    end

    subgraph ESMX["Tier 1 — esm extra"]
        T["torch ≥2.0 + fair-esm ≥2.0"]
    end

    subgraph DEVX["Tier 1 — dev extra"]
        PT["pytest ≥7.0"]
    end

    CLI["pertresolve-resolution CLI"]

    NP --> RESD & FEAT & EVAL
    NP --> BNCH
    PD --> BNCH
    RESD --> CLI
    AD -. "reads .h5ad, PCA" .-> CLI
    SC -. "t-tests in de_metrics" .-> EVAL
    SC --> SCRIPTS["scripts/ analysis scripts"]
    T --> ESM2["results/reviewer_controls/<br/>esm2_extract.py"]
    PT --> TESTS["tests/"]

    style CORE fill:#e8f5e9,stroke:#2e7d32
    style IO fill:#e3f2fd,stroke:#1565c0
    style BENX fill:#e3f2fd,stroke:#1565c0
    style ESMX fill:#fff3e0,stroke:#ef6c00
    style DEVX fill:#f3e5f5,stroke:#7b1fa2
```

Sources: [pyproject.toml](pyproject.toml#L38-L48)

## Install From Source

There is no release on PyPI; installation is from a clone of the repository, using pip's editable mode. A fresh virtual environment is recommended so the dependency resolution stays clean. From the repository root:

```bash
git clone https://github.com/Boom5426/PertResolve.git
cd PertResolve

python -m venv .venv
source .venv/bin/activate        # Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e .
```

Editable mode (`-e`) means the `pertresolve` package on your `sys.path` points at this checkout, so any edit to the source takes effect immediately — useful if you later follow the deep-dive pages and want to trace the code.

Sources: [README.md](README.md#L76-L81), [README.md](README.md#L91-L96)

The install-relevant files form a deliberately thin layer at the repository root — only `pyproject.toml` carries real metadata:

```
PertResolve/
├── pyproject.toml      ← the ONLY dependency definition (source of truth)
├── requirements.txt    ← one-line pointer:  -e .[io,bench]
├── setup.py            ← 10-line shim for old pip tooling, no metadata
├── pertresolve/        ← installed package (numpy/pandas at import time)
├── examples/
│   └── run_resolution_demo.py   ← install verification script
├── configs/            ← YAML configs consumed by the bench extra
├── scripts/            ← analysis scripts served by the bench extra
└── results/reviewer_controls/
    └── esm2_extract.py ← served by the esm extra
```

Sources: [setup.py](setup.py#L1-L10), [requirements.txt](requirements.txt#L1-L14)

## The Four Optional Extras

Extras are opt-in dependency groups declared under `[project.optional-dependencies]`. You install them by naming them in brackets: `pip install -e ".[io]"`, and you can combine them: `pip install -e ".[io,bench]"`. Each extra exists because one specific workflow needs it — the table maps every extra to the exact code it unlocks:

| Extra | Installs | What it unlocks | Needed when |
| :--- | :--- | :--- | :--- |
| `io` | `anndata>=0.9`, `scikit-learn>=1.2` | Reading `.h5ad` files and PCA dimensionality reduction before measuring | Your data lives in AnnData format and you want the CLI's preprocessing path |
| `bench` | `scipy>=1.10`, `scikit-learn>=1.2`, `pyyaml>=6.0`, `openpyxl>=3.1` | The benchmark analysis scripts under `scripts/` (YAML configs, Excel tables, statistical tests) | You are reproducing paper analyses or running the benchmark pipeline |
| `esm` | `torch>=2.0`, `fair-esm>=2.0` | The ESM2 protein-embedding extractor at `results/reviewer_controls/esm2_extract.py` | You are extracting protein-language-model features for the reviewer controls |
| `dev` | `pytest>=7.0` | The full test suite in `tests/` | You are contributing or verifying repository contracts |

Sources: [pyproject.toml](pyproject.toml#L38-L48), [requirements.txt](requirements.txt#L5-L8)

Two extras deserve special attention. The **`esm` extra is deliberately absent from `requirements.txt`**: as the comments there explain, *the right torch wheel depends on the machine's CUDA driver, so it has to be installed on purpose rather than pulled in by a requirements file*. You must first install the torch build that matches your hardware (CPU-only wheel, or the CUDA variant for your driver version), then install the extra — pip cannot choose correctly for you. The **`bench` extra is named after the benchmark, but note that `PertResolveBench` itself needs only NumPy and pandas** — loading the benchmark metadata CSV and computing train/test splits works on the core install; the extra serves the surrounding analysis scripts.

Sources: [requirements.txt](requirements.txt#L11-L13), [pyproject.toml](pyproject.toml#L41-L42), [pyproject.toml](pyproject.toml#L43-L47)

If you want the default working set used by the maintainers — everything except torch — a single command gets you there:

| Command | Resulting environment |
| :--- | :--- |
| `pip install -e .` | Core only: resolution diagnostics, θ₆, evaluation metrics, benchmark loader |
| `pip install -e ".[io]"` | Core + `.h5ad` reading and PCA preprocessing |
| `pip install -e ".[bench]"` | Core + benchmark analysis scripts and DE-metric statistics |
| `pip install -e ".[io,bench]"` | What `requirements.txt` gives you (core + io + bench) |
| `pip install -e ".[dev]"` | Core + pytest for running `tests/` |
| `pip install -e ".[esm]"` | Core + torch/fair-esm (install a matching torch wheel first) |

Sources: [requirements.txt](requirements.txt#L5-L14)

## One Source of Truth for Dependencies

Three files touch packaging, but only one of them says anything. `pyproject.toml` holds the full metadata under PEP 621; `setup.py` contains only `setup()` and exists, per its own docstring, *"only so that pip install -e . works with older tooling"* — duplicating metadata there *"would let the two drift, and a dependency list that disagrees with itself is worse than one that lives in a single place"*. `requirements.txt` is similarly a pointer: it used to name scipy, scikit-learn and pyyaml as *core* requirements while the package actually needs only numpy and pandas for its diagnostics, so it was reduced to a single `-e .[io,bench]` line with the extras documented in comments.

> [!TIP]
> This single-source-of-truth discipline extends to the version number itself: `pertresolve/__init__.py` hard-codes `__version__ = "0.2.0"` with a comment explaining that the two locations once drifted (0.1.0 here against 0.2.0 there), and `tests/test_repo_contracts.py` now compares them against the installed distribution metadata and fails when they disagree. If you ever bump the version, change it in both places — or let the test catch the mismatch.

Sources: [setup.py](setup.py#L1-L10), [requirements.txt](requirements.txt#L1-L9), [pyproject.toml](pyproject.toml#L12-L19), [\_\_init\_\_.py](pertresolve/__init__.py#L3-L6)

## How Missing Dependencies Fail: The Lazy-Import Pattern

Because the package does not force extras on you, it also does not punish you for skipping them. Dependencies beyond numpy/pandas are imported **inside the functions that use them**, not at module import — so `import pertresolve` and the resolution API always work, and a missing optional library surfaces only at the moment you actually need it, with a message telling you what to do. The pattern is documented in `de_metrics.py`: *"scipy is imported where it is used rather than at module import, so that the numpy-only resolution diagnostics can be installed and used without it. Calling a function that needs it raises there, which is clearer than a package that will not import at all."*

> [!TIP]
> The CLI is the best example to study: `pertresolve-resolution` wraps its `.h5ad` reader in a `try/except ImportError` and exits with *"reading .h5ad needs anndata, which is not installed. Install it, or call pertresolve.resolution.resolution_report directly with a matrix and a list of labels."* Notice the second half of that message — it offers a working alternative using the core API, not just an error. If you see a `SystemExit` like this, it is not a crash; it is the package telling you which extra to add.

Sources: [de_metrics.py](pertresolve/evaluation/de_metrics.py#L8-L11), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L25), [cli.py](pertresolve/resolution/cli.py#L23-L32)

```mermaid
flowchart LR
    A["import pertresolve"] -->|"numpy + pandas only"| B["✓ always succeeds"]
    C["pertresolve-resolution data.h5ad"] --> D{"anndata installed?"}
    D -->|"yes"| E["reads file, runs PCA,<br/>prints report"]
    D -->|"no"| F["SystemExit with actionable<br/>message + core-API alternative"]
    G["de_metrics function call"] --> H{"scipy installed?"}
    H -->|"yes"| I["t-tests computed"]
    H -->|"no"| J["ImportError raised<br/>at call site"]
    F --> K["pip install -e '.[io]'"]
    J --> L["pip install -e '.[bench]'"]

    style B fill:#e8f5e9,stroke:#2e7d32
    style E fill:#e8f5e9,stroke:#2e7d32
    style I fill:#e8f5e9,stroke:#2e7d32
    style F fill:#ffebee,stroke:#c62828
    style J fill:#ffebee,stroke:#c62828
```

## Verify Your Installation

The fastest correctness check needs no data download. The repository ships a self-contained demo — 160 derived profiles × 939 features, generated with a fixed seed from four public TP53 response vectors — that exercises the public `pertresolve.resolution` API end to end and reports the four independent axes (detection, identification, split-half reproducibility, model-ranking resolution). It is intentionally small and laptop-runnable:

```bash
python examples/run_resolution_demo.py
```

> **Note**: the demo checks the *software interface*; its scores are derived demonstration values, not biological results from the TP53 benchmark.

Sources: [data/demo/README.md](data/demo/README.md#L1-L29), [README.md](README.md#L83-L84)

To verify the `dev` extra, run the test suite. Note the pytest configuration declares a `workspace` marker for estimator tests needing the compute workspace named by the `PERTRESOLVE_DATA` environment variable — those tests skip gracefully without it, so the suite runs on a laptop, at a cost of roughly 25 seconds.

Sources: [pyproject.toml](pyproject.toml#L60-L67)

## Troubleshooting

| Symptom | Cause | Fix |
| :--- | :--- | :--- |
| `SystemExit: reading .h5ad needs anndata, which is not installed` | `io` extra missing | `pip install -e ".[io]"`, or pass a raw matrix to `resolution_report` directly |
| `ImportError` mentioning `scipy` when calling DE metrics | `bench` extra missing; scipy is imported lazily at call site | `pip install -e ".[bench]"` |
| Torch install fails or CUDA mismatch | `esm` extra cannot pin a torch build for your driver | Install the torch wheel matching your hardware *first*, then `pip install -e ".[esm]"` |
| Version-mismatch test failure | `__version__` in `__init__.py` disagrees with `pyproject.toml` | Update both; `tests/test_repo_contracts.py` enforces the match |
| `pip install -e .` fails on old tooling | Very old pip without PEP 621 support | Upgrade pip (`pip install --upgrade pip`); `setup.py` exists precisely as a fallback shim |
| Benchmark CSV not found | `pertresolve_bench.csv` missing from the data directory | Download it or pass an explicit `data_dir` to `PertResolveBench.load` |

Sources: [cli.py](pertresolve/resolution/cli.py#L26-L32), [requirements.txt](requirements.txt#L11-L13), [\_\_init\_\_.py](pertresolve/__init__.py#L3-L6), [bench.py](pertresolve/bench.py#L50-L60)

## Where To Go Next

With your environment installed and verified, the natural progression follows your goal. To measure the resolution of your own dataset using the diagnostics you just installed, continue to [Dataset Resolution Walkthrough](4-dataset-resolution-walkthrough). To score model predictions against the reference framework, head to [Prediction Evaluation Walkthrough](5-prediction-evaluation-walkthrough). If you want the compressed path to a first result instead, revisit [Quick Start](2-quick-start); and when you are ready to see how the pieces you installed fit together architecturally, [Architecture Overview](6-architecture-overview) is the entry point to the Deep Dive section.