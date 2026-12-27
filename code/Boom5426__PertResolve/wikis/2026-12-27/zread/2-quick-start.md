

This page takes you from a fresh clone of the PertResolve repository to your first printed measurement-resolution report in a few minutes, without downloading any external atlas. You will install the package, run the bundled demo, make one call to the core `resolution_report` API, and learn which documentation page to open next depending on whether your goal is measuring a dataset or scoring predictions. Only verifiable commands from the repository's own README, package manifest, and demo script are documented here — nothing is paraphrased from memory.

PertResolve itself is a diagnostic framework for perturbation prediction: it scores each prediction against a **split-half reference** — the same metric and candidate set applied to two disjoint cell halves of one perturbation — and separates **perturbation detection** (separation from reference cells) from **identification** (separation from the nearest competitor). The overview figure below illustrates this distinction between measurement questions and model questions.

![PertResolve framework overview](https://github.com/Boom5426/PertResolve/blob/main/assets/fig1_overview.png?raw=true)

Sources: [README.md](README.md#L29-L44)

## Prerequisites

Before starting, confirm your environment matches two constraints verified in the package manifest. First, PertResolve requires **Python 3.10 or newer** (`requires-python = ">=3.10"` in `pyproject.toml`). Second, the core resolution diagnostics are deliberately lightweight: they depend only on **NumPy ≥ 1.23** and **pandas ≥ 1.5**, because everything they compute is "a distance, a mean or a rank" — the maintainers explicitly kept heavier dependencies (scipy, scikit-learn, torch) out of the core so the answer to "can this dataset arbitrate a model comparison" stays within reach before anyone commits to a pipeline.

| Requirement | Value | Why it matters |
| :--- | :--- | :--- |
| Python | ≥ 3.10 | Hard floor declared in `pyproject.toml` |
| Core dependencies | `numpy>=1.23`, `pandas>=1.5` | The only packages installed by `pip install -e .` |
| Hardware | Any laptop | The bundled demo is "intentionally small and runnable on a laptop" |
| External data | None for the demo | The demo loads a bundled `.npz`; no atlas download needed |

Sources: [pyproject.toml](pyproject.toml#L10-L36), [data/demo/README.md](data/demo/README.md#L12-L13)

## Install in Four Commands

The canonical installation path from the repository root is a clone, a change of directory, an editable pip install, and the demo run. An editable install (`-e .`) is what makes the `pertresolve` package importable from your checkout without copying files:

```bash
git clone https://github.com/Boom5426/PertResolve.git
cd PertResolve
python -m pip install -e .
python examples/run_resolution_demo.py
```

The README recommends a **fresh virtual environment** for this (`python -m venv .venv` followed by activation), which isolates the two core dependencies from whatever scientific stack you already have. Note that although a bare `pip install -e .` pulls in only numpy and pandas, the convenience file `requirements.txt` installs the wider set `-e .[io,bench]` — if you use that file instead, you get `.h5ad` reading, the benchmark loader, and the analysis-script dependencies in one step.

Sources: [README.md](README.md#L74-L109), [requirements.txt](requirements.txt#L1-L15)

### Optional extras, if you need them

The core install is intentionally minimal; everything heavier lives behind named extras defined in `[project.optional-dependencies]`. Install only the extras your workflow needs, using the same editable pattern with a bracket suffix:

| Extra | What it adds | Install command |
| :--- | :--- | :--- |
| *(none)* | Resolution diagnostics: numpy + pandas only | `python -m pip install -e .` |
| `io` | `.h5ad` reading (`anndata`) and dimension reduction (`scikit-learn`) | `python -m pip install -e ".[io]"` |
| `bench` | Benchmark loader + analysis-script dependencies (`scipy`, `scikit-learn`, `pyyaml`, `openpyxl`) | `python -m pip install -e ".[bench]"` |
| `dev` | pytest for running the test suite | `python -m pip install -e ".[dev]"` |
| `esm` | Torch + fair-esm for ESM2 protein-embedding extraction | `python -m pip install -e ".[esm]"` |

One caution from the manifest comments: the `esm` extra is deliberately excluded from `requirements.txt` because the correct torch wheel depends on your machine's CUDA driver — select the PyTorch build appropriate for your hardware before adding this extra.

Sources: [pyproject.toml](pyproject.toml#L38-L52), [README.md](README.md#L98-L107), [requirements.txt](requirements.txt#L11-L13)

## Run the Bundled Demo: Your First Result

The demo is the fastest verified path to output and the recommended first command after installation. It runs a single self-contained Python script that loads a bundled NumPy archive and prints a formatted resolution report:

```bash
python examples/run_resolution_demo.py
```

Internally, the script resolves the repository root from its own file location, loads `data/demo/pertresolve_resolution_demo.npz`, extracts the matrix `X`, the string labels, the control label, and the demo depth, then calls `resolution_report(...)` with fixed settings (`n_seeds=4, seed=7, n_boot=200, with_window=True`) and prints the matrix shape plus `report.summary()`. The bundled data is deterministic and small: **160 profiles × 939 features** — 32 controls plus 32 profiles for each of four TP53 variants, arranged as four disjoint groups of eight profiles per condition — generated with a fixed seed from four public TP53 response vectors in the PertResolve-Bench Hugging Face release.

The following flowchart shows the complete quick-start pathway with its three possible first results (a prerequisite note: it is a plain dependency diagram of commands, not a data-dependency graph — all three branches are independent entry points):

```mermaid
flowchart TD
    A["git clone .../PertResolve.git"] --> B["python -m pip install -e ."]
    B --> C{"What do you want to measure first?"}
    C -->|"Fastest check"| D["python examples/run_resolution_demo.py"]
    C -->|"Your own matrix"| E["resolution_report(X, labels, control=..., depth=...)"]
    C -->|"An .h5ad file"| F["pertresolve-resolution data.h5ad ..."]
    D --> G["Printed report.summary()"]
    E --> G
    F --> H["resolution_report.json + resolution_window.csv"]
```

> [!TIP]
> The demo validates the **software interface, not biology**. The README states in its own note box, and `data/demo/README.md` repeats, that the demo's scores are *not* biological results from the TP53 benchmark — it is a derived demonstration matrix, "not a replacement for the paper's raw single-cell data and not a paper-reproduction input." Treat the printed numbers as evidence that your installation works.

Sources: [README.md](README.md#L74-L84), [examples/run_resolution_demo.py](examples/run_resolution_demo.py#L12-L43), [data/demo/README.md](data/demo/README.md#L1-L25)

## Your First Resolution Report (Python API)

Once the demo works, the same three-line pattern is all you need for your own data. The `pertresolve.resolution` subpackage documents the canonical entry point directly in its module docstring: import `resolution_report`, pass a cell-by-feature matrix and one perturbation label per row, and print the summary:

```python
from pertresolve.resolution import resolution_report

report = resolution_report(
    X, labels, control="non-targeting", depth=50,
)
print(report.summary())
```

The `control` argument names your reference condition and `depth` controls how cells are cut into the disjoint groups every estimate needs. Note the cell-count requirement: at `depth=50`, the diagnostic requires **at least 200 cells per perturbation** to form four disjoint groups — this is a sampling design constraint, not a performance one. The report deliberately keeps five outputs separate rather than collapsing them into one verdict, because each answers a different question:

| Report axis | Question answered |
| :--- | :--- |
| **Detection** | Does the perturbation separate from its reference? |
| **Identification** | Does it separate from its nearest competitor? |
| **Split-half reference** | Does the same metric, applied to two disjoint cell halves of one perturbation, identify that perturbation? |
| **Local response geometry** | How far is each perturbation from its nearest competitor, relative to the sampling-noise scale? |
| **Model-ranking resolution** | How reliably does this benchmark recover the ordering of the diagnostic predictor family? |

> [!TIP]
> If you later read any single number from the report, the maintainers flag one calibration result worth knowing up front: the mean squared separation over pairs does **not** govern discrimination — the nearest competitor does. The quantity `rho2_nn_median`, not `rho2`, is what matters most for model-ranking resolution.

Sources: [README.md](README.md#L119-L151), [pertresolve/resolution/__init__.py](pertresolve/resolution/__init__.py#L9-L31)

## Working from an `.h5ad` File

If your data lives in AnnData format, install the `io` extra and use the console entry point declared in `pyproject.toml` under `[project.scripts]` (`pertresolve-resolution = "pertresolve.resolution.cli:main"`):

```bash
python -m pip install -e ".[io]"
pertresolve-resolution data.h5ad \
  --perturbation-key perturbation \
  --control non-targeting \
  --depth 50 \
  --out /tmp/pertresolve-report
```

The CLI saves `resolution_report.json` and, when detection is computed, `resolution_window.csv`. By default it reads `adata.X` and reduces the input to 50 principal components when there are more than 50 features; you can point it at a different expression layer, a precomputed embedding, or disable reduction entirely:

| Input you want to evaluate | CLI option |
| :--- | :--- |
| `adata.X` (default) | *(none — used automatically)* |
| A named expression layer | `--layer counts` |
| A precomputed embedding in `adata.obsm` | `--use-rep X_pca` |
| All features of the selected matrix, no reduction | `--n-components 0` |

The saved JSON records your preprocessing and sampling configuration — keep it with your results, because changing the representation changes the measurement question.

Sources: [pyproject.toml](pyproject.toml#L50-L52), [README.md](README.md#L140-L196)

## Quick Troubleshooting

These are the beginner-facing failure modes with verified causes in the repository documentation:

| Symptom | Cause | Fix |
| :--- | :--- | :--- |
| `ImportError` on `pertresolve` | Package not installed in the active environment | Re-run `python -m pip install -e .` from the repo root |
| Error reading `.h5ad` | `anndata` is an optional dependency | Install the `io` extra: `python -m pip install -e ".[io]"` |
| Too few cells per condition at `depth=50` | Four disjoint groups need ≥ 200 cells per perturbation | Lower `depth` or exclude sparse conditions |
| Unexpectedly large install | You used `requirements.txt`, which installs `.[io,bench]` | Use `pip install -e .` for the numpy/pandas-only core |
| Scores look "too good" in the demo | Demo data is a fixed-seed demonstration artifact | Expected — the demo validates the interface, not biology |

A representation caveat applies to every run: **the CLI and API do not normalize counts, log-transform expression, or select highly variable genes** — they evaluate exactly the matrix or embedding you supply, so input representation is your responsibility.

Sources: [README.md](README.md#L83-L84), [README.md](README.md#L151-L154), [requirements.txt](requirements.txt#L1-L15)

## Where to Go Next

The natural reading progression from this page follows the catalog's Get Started track. If the minimal install above is too restrictive for your workflow, the extras and their contents are detailed in [Installation & Optional Extras](3-installation-and-optional-extras). To take the `resolution_report` API from the toy demo to a real dataset — including the full walkthrough of the five output axes you just printed — continue to [Dataset Resolution Walkthrough](4-dataset-resolution-walkthrough). If instead your goal is scoring model predictions (the `evaluate_variant` path with PDS and Pearson-δ metrics, glimpsed in the README's "Evaluate your predictions" section), jump to [Prediction Evaluation Walkthrough](5-prediction-evaluation-walkthrough).

Once you have a working quick-start result, the Deep Dive track explains what the numbers mean: start with [Architecture Overview](6-architecture-overview) for the module map, then [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference) for the foundation of the reference mechanism, and consult [CLI & AnnData Contract](21-cli-and-anndata-contract) before scripting around the `pertresolve-resolution` command.

```mermaid
flowchart LR
    QS["Quick Start<br/>(this page)"] --> IE["Installation &<br/>Optional Extras"]
    QS --> DW["Dataset Resolution<br/>Walkthrough"]
    QS --> PW["Prediction Evaluation<br/>Walkthrough"]
    IE --> DW
    DW --> AO["Architecture Overview"]
    DW --> SR["Split-Half Reproducibility<br/>Reference"]
    PW --> PDS["Perturbation<br/>Discrimination Score"]
```
