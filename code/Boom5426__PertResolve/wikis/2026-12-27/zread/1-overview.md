
This page introduces **PertResolve**, a diagnostic framework for single-cell perturbation prediction. It answers three questions before you dive into code: what problem does the package solve, how is the repository organized, and what are the three capabilities you will actually use. No prior familiarity with the codebase is assumed — every concept here is explained from first principles and links onward to deeper walkthroughs in this documentation.

## What Problem Does PertResolve Solve?

When a computational model predicts how a genetic perturbation changes cell behavior, a natural question is whether a benchmark score of 0.83 versus 0.81 actually means one model is better. The insight behind PertResolve is that this question splits into two parts: the *measurement* question (can the data itself reliably distinguish these perturbations at all?) and the *model* question (how well does each predictor match the measured response?). A predictor can recover the transcriptional programme shared by variants of a gene without identifying the correct allele — so a leaderboard built on data that cannot reproducibly separate two perturbations reports the measurement as much as the methods.

PertResolve resolves this ambiguity by scoring each prediction against a **split-half reference**: the same metric and candidate set applied to two disjoint halves of the cells from one perturbation. This gives an empirical, within-experiment estimate of cell-sampling reproducibility, letting you label a comparison as *measurement-limited* (the data cannot arbitrate) or *model-limited* (the data can, and the models genuinely differ). The package accompanies the manuscript *"Distinguishing measurement and model limitations in perturbation prediction"* and is distributed as `pertresolve` v0.2.0 under an MIT license, targeting Python 3.10+.

Sources: [README.md](README.md#L28-L52), [pyproject.toml](pyproject.toml#L1-L19), [pertresolve/resolution/__init__.py](pertresolve/resolution/__init__.py#L1-L12)

![PertResolve framework overview](https://github.com/Boom5426/PertResolve/blob/main/assets/fig1_overview.png?raw=true)

## The Three Pillars

PertResolve is organized around three complementary capabilities. You rarely need all three at once — most users start with one depending on whether they bring a dataset, a model's predictions, or an interest in the published benchmark.

| Pillar | Package entry point | Input you provide | Question answered |
| :--- | :--- | :--- | :--- |
| 🔬 **Resolution diagnostics** | `pertresolve.resolution` | Cell-by-feature matrix `X` + perturbation labels | Can my dataset detect, identify and reproducibly rank perturbations at this sampling depth? |
| 🎯 **Prediction evaluation** | `pertresolve.evaluation` + `metrics.evaluate_variant` | `predicted_deltas` and `real_deltas` for variants of one gene | Does a prediction match response direction, and does it identify the correct allele among same-gene candidates? |
| 🧬 **PertResolve-Bench** | `pertresolve.bench.PertResolveBench` | Nothing — metadata ships in `data/pertresolve_bench.csv` | Which variant conditions, evaluation splits and public resources make up the published benchmark? |

The benchmark's allele-resolved arm covers **470 coding-variant conditions** and **321,043 cells** across four genes: TP53 (98 variants, A549, Perturb-seq), KRAS (92, A549, Perturb-seq), GATA1 (254, haematopoietic stem and progenitor cells, base editing) and JAK1 (26, HT-29, scSNV-seq). A broader panel adds **31 perturbation configurations nested within 14 public resources**, spanning genetic, chemical and other perturbation types.

Sources: [README.md](README.md#L71-L84), [README.md](README.md#L98-L117), [README.md](README.md#L186-L228), [README.md](README.md#L230-L258)

## Architecture at a Glance

The package is a single Python namespace `pertresolve` with two sub-packages and a thin top-level surface. The top-level `__init__.py` exports only `PertResolveBench` and `__version__` — everything else lives deliberately in the sub-package you need, so installing the core pulls nothing you will not use.

```mermaid
flowchart LR
    subgraph Input["Your data"]
        M["Cells × features matrix<br/>+ perturbation labels"]
        P["predicted_deltas /<br/>real_deltas (per variant)"]
    end

    subgraph Res["🔬 pertresolve.resolution"]
        R1["profiles<br/>disjoint cell groups"] --> R2["window<br/>detection + energy distance"]
        R3["scaling<br/>signal vs sampling noise"] --> R4["recovery<br/>model-ranking resolution"]
        R2 --> R5["report<br/>resolution_report()"]
        R4 --> R5
    end

    subgraph Eval["🎯 pertresolve.evaluation"]
        E1["pds<br/>allele specificity"]
        E2["direction_metrics<br/>Pearson-δ, cosine, MAE"]
        E3["de_metrics<br/>DE overlap, LFC Spearman"]
    end

    subgraph Bench["🧬 Benchmark layer"]
        B1["PertResolveBench<br/>splits + variant metadata"]
        B2["features<br/>θ₆ variant vector"]
    end

    M --> R1
    M -->|"CLI: pertresolve-resolution"| R5
    P --> Eval
    B1 -.->|"same-gene candidate pool"| Eval
    B1 --> B2
```

Three design decisions stand out for newcomers. First, the resolution diagnostics are **deliberately numpy-only** — everything they compute is a distance, a mean or a rank, with pandas used only to hand back tables, so the heavy scientific stack is optional rather than mandatory. Second, there is **one public CLI entry point**, `pertresolve-resolution`, wired to `pertresolve.resolution.cli:main`, which reads an `.h5ad` file and writes a `resolution_report.json`. Third, the evaluation side is a small, explicit function surface: `pds_score` for allele specificity, `pearson_delta`/`delta_cosine`/`mae` for response direction, and `de_overlap`/`de_lfc_spearman`/`direction_agreement` for differential-expression agreement — with `metrics.evaluate_variant` acting as the adapter that bundles them for one variant against its same-gene candidate pool.

Sources: [pertresolve/__init__.py](pertresolve/__init__.py#L1-L11), [pyproject.toml](pyproject.toml#L29-L48), [pertresolve/resolution/__init__.py](pertresolve/resolution/__init__.py#L13-L44), [pertresolve/evaluation/__init__.py](pertresolve/evaluation/__init__.py#L1-L5), [pyproject.toml](pyproject.toml#L49-L50)

## Repository Layout

The repository separates the installable package from everything needed to reproduce the paper. The `pertresolve/` directory is the library; `scripts/`, `results/`, `configs/` and `manuscript/` belong to the reproduction and provenance layer.

| Path | Role |
| :--- | :--- |
| `pertresolve/resolution/` | Resolution diagnostics: profiles, windows, scaling, recovery, report, CLI |
| `pertresolve/evaluation/` | Prediction metrics: PDS, direction metrics, differential-expression metrics |
| `pertresolve/bench.py` | `PertResolveBench` — benchmark loader and split manager |
| `pertresolve/features.py` | θ₆ variant feature computation |
| `pertresolve/metrics.py` | `evaluate_variant` metric adapter |
| `pertresolve/paths.py` | Explicit path and output guards |
| `configs/` | YAML defaults for evaluation parameters, splits and genes |
| `data/demo/` | Self-contained demo matrix (no atlas download needed) |
| `scripts/analysis/` | Paper-level analysis generators |
| `results/canonical/` | Committed, provenance-tracked result tables |
| `tests/` | Contract tests that pin repository invariants |
| `manuscript/` | The paper, supplementary information and Supplementary Data 1 |

Sources: [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md), [pertresolve/bench.py](pertresolve/bench.py#L1-L42), [configs/default.yaml](configs/default.yaml#L1-L22)

## Lightweight Core, Optional Extras

A core dependency list of just `numpy>=1.23` and `pandas>=1.5` is a stated design goal: the answer to "can this dataset arbitrate a model comparison" should not be locked behind a scientific stack. Heavier functionality is opt-in through extras, so you install only what your workflow needs.

| Workflow | Install command | Adds |
| :--- | :--- | :--- |
| Core diagnostics only | `pip install -e .` | `resolution_report`, demo, `PertResolveBench` |
| AnnData input + dimension reduction | `pip install -e ".[io]"` | `anndata`, `scikit-learn` — enables the CLI on `.h5ad` |
| Prediction metrics + paper analyses | `pip install -e ".[bench]"` | `scipy`, `scikit-learn`, `pyyaml`, `openpyxl` |
| ESM2 protein embeddings | `pip install -e ".[esm]"` | `torch`, `fair-esm` (choose a build for your hardware) |
| Running the test suite | `pip install -e ".[dev]"` | `pytest` |

Sources: [pyproject.toml](pyproject.toml#L29-L48), [README.md](README.md#L66-L86)

## Your First Commands

The fastest way to see the machinery run is the bundled demo, which needs no atlas download:

```bash
git clone https://github.com/Boom5426/PertResolve.git
cd PertResolve
python -m pip install -e .
python examples/run_resolution_demo.py
```

The script loads `data/demo/pertresolve_resolution_demo.npz` — **160 derived profiles with 939 features** — and calls `resolution_report(X, labels, control=control, depth=depth, n_seeds=4, seed=7, n_boot=200, with_window=True)`, printing a summary of the independent measurement and model-ranking quantities. Note the provenance caveat stated in the demo documentation: its scores verify the software interface and are **not biological results from the TP53 benchmark**. At `depth=50`, the diagnostic requires at least 200 cells per perturbation to form the four disjoint groups it needs, and the CLI evaluates whatever matrix or embedding you supply — it does not normalize counts, log-transform expression, or select highly variable genes on your behalf.

Sources: [README.md](README.md#L58-L86), [examples/run_resolution_demo.py](examples/run_resolution_demo.py#L1-L48), [README.md](README.md#L150-L156)

## Key Vocabulary

Four terms recur throughout the diagnostics and are worth anchoring before any walkthrough:

| Term | Plain-language meaning |
| :--- | :--- |
| **Detection** | Does the perturbation separate from its reference (control) cells? |
| **Identification** | Does it separate from its *nearest competitor* perturbation, not just the control? |
| **Split-half reference** | The same metric applied to two disjoint cell halves of one perturbation — an empirical ceiling for what sampling noise alone can produce |
| **Model-ranking resolution** | How reliably the benchmark recovers the ordering of a known family of predictors |
| **PDS** (Perturbation Discrimination Score) | Tests *allele specificity*: can the prediction be matched to the right variant among same-gene candidates? |
| **Pearson-δ** | Tests *response direction*: agreement between predicted and measured expression deltas |

A subtle calibration result documented in the package matters for interpretation: the mean squared separation over perturbation pairs does **not** govern discrimination — the nearest competitor does. At a fixed mean separation the attainable score varies widely with the geometry of the configuration, which is why `rho2_nn_median` (nearest-neighbour separation) is the quantity most relevant to model-ranking resolution.

Sources: [README.md](README.md#L98-L117), [pertresolve/resolution/__init__.py](pertresolve/resolution/__init__.py#L45-L79), [README.md](README.md#L186-L200)

## Suggested Reading Path

This overview established the why and the map. The catalog then follows a Get Started → Deep Dive progression: install properly and confirm the demo works with [Quick Start](2-quick-start) and [Installation & Optional Extras](3-installation-and-optional-extras); run the diagnostics on a real dataset with the [Dataset Resolution Walkthrough](4-dataset-resolution-walkthrough); score model predictions with the [Prediction Evaluation Walkthrough](5-prediction-evaluation-walkthrough); then move to the Deep Dive, starting with the [Architecture Overview](6-architecture-overview) and the resolution diagnostics core beginning at [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference).
