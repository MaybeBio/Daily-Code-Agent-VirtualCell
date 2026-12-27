

This page is a hands-on, beginner-oriented walkthrough for measuring what a perturbation dataset can support *before* any prediction model is scored on it. By the end you will have run the bundled demo end-to-end, understood the four independent resolution axes the tool reports, called the Python API on your own matrix, and produced the JSON/CSV artifacts the CLI writes. Everything here uses only the `pertresolve.resolution` package — no benchmark data or GPU is required.

![PertResolve framework overview](https://github.com/Boom5426/PertResolve/blob/main/assets/fig1_overview.png?raw=true)

Sources: [README.md](/README.md#L52-L57), [pertresolve/resolution/\_\_init\_\_.py](/pertresolve/resolution/__init__.py#L1-L12)

## Prerequisites and Installation

The resolution diagnostics are deliberately **NumPy-only**: everything they compute is a distance, a mean, or a rank, so the core install needs nothing beyond `numpy` and `pandas`. Create a fresh environment and install the package in editable mode from the repository root:

```bash
git clone https://github.com/Boom5426/PertResolve.git
cd PertResolve
python -m venv .venv
source .venv/bin/activate      # Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e .
```

You only need one optional extra for this walkthrough: `.[io]` adds `anndata` and `scikit-learn`, which are required for reading `.h5ad` files and for the automatic PCA dimension reduction. Python 3.10+ is required.

Sources: [pyproject.toml](/pyproject.toml#L40-L51), [README.md](/README.md#L91-L105)

## The Path You Will Follow

The walkthrough follows one continuous path from a self-contained demo to your own data. Each step builds on the previous one, and the two entry points (Python API and CLI) converge on the same `ResolutionReport` object:

```mermaid
flowchart LR
    A[Install pertresolve] --> B[Step 1: run bundled demo]
    B --> C[Step 2: read the four axes]
    C --> D{Your data format?}
    D -- NumPy matrix + labels --> E[Step 3: resolution_report API]
    D -- .h5ad file --> F[Step 4: pertresolve-resolution CLI]
    E --> G[Step 5: inspect artifacts]
    F --> G
    G --> H[Interpret + troubleshoot]
```

The demo matrix is intentionally small and laptop-friendly: **160 derived profiles with 939 features** (32 controls and 32 profiles for each of four TP53 variants), generated with a fixed seed from four public TP53 response vectors in the PertResolve-Bench Hugging Face release. It validates the software interface only — its scores are not biological results.

Sources: [data/demo/README.md](/data/demo/README.md#L5-L19), [README.md](/README.md#L83-L84)

## Step 1 — Run the Bundled Demo

This is the fastest end-to-end path and requires no arguments. From the repository root:

```bash
python examples/run_resolution_demo.py
```

The script does three things: it loads `data/demo/pertresolve_resolution_demo.npz` (keys `X`, `labels`, `control`, `depth`), calls `resolution_report` with the demo's sampling settings (`n_seeds=4`, `seed=7`, `n_boot=200`, `with_window=True`), and prints the textual summary. The expected output is a short block listing the matrix shape and the per-axis results, followed by the model-ranking resolution line:

```python
with np.load(args.data, allow_pickle=False) as demo:
    X = demo["X"]
    labels = demo["labels"].astype(str)
    control = str(demo["control"])
    depth = int(demo["depth"])

report = resolution_report(
    X, labels, control=control, depth=depth,
    n_seeds=4, seed=7, n_boot=200,
    with_window=True,
)
print(report.summary())
```

Sources: [examples/run_resolution_demo.py](/examples/run_resolution_demo.py#L14-L40), [README.md](/README.md#L159-L176)

## Step 2 — Read the Report: Four Independent Axes

The summary printed by `report.summary()` keeps four questions deliberately separate, because they answer different empirical questions and no single reference value is used to combine them into a verdict:

| Axis (dataclass field) | Question answered | Where it comes from |
| :--- | :--- | :--- |
| `detection_fraction` | Does each perturbation separate from its control? | Per-perturbation detection window |
| `identification_fraction` | Does each perturbation separate from its **nearest competitor**? | Split-to-split spread of nearest-competitor separation |
| `split_half_reproducibility_reference` | Can the same metric on two disjoint cell halves of one perturbation still identify it? | Tie-aware PDS between disjoint halves |
| `rho2` / `rho2_nn_median` | Local response geometry relative to the sampling-noise scale | Signal-to-noise over the profile Gram matrix |
| `model_ranking_resolution` | How reliably does the benchmark recover a known predictor ordering? | Graded-predictor ordering recovery |

> [!TIP]
> When interpreting model-ranking resolution, read `rho2_nn_median` (median nearest-competitor separation relative to noise), not `rho2`. `rho2` — the mean squared separation over all pairs — is reported only because the paper's Methods names it, and the repository documents that it is known **not** to govern discrimination: at a fixed mean separation the attainable score varies widely with the geometry of the perturbation configuration.

One structural detail worth knowing: identification requires at least **three** cell splits to estimate its 95% spread; with fewer it is reported as `NaN` with an explanatory note rather than silently falling back to a weaker test. Detection and identification are also *not* logically linked — a dataset can pass detection and still have nothing for a discrimination score to reward.

Sources: [pertresolve/resolution/report.py](/pertresolve/resolution/report.py#L1-L13), [pertresolve/resolution/report.py](/pertresolve/resolution/report.py#L41-L64), [pertresolve/resolution/report.py](/pertresolve/resolution/report.py#L277-L287), [pertresolve/resolution/window.py](/pertresolve/resolution/window.py#L1-L15)

## Step 3 — Use the Python API on Your Own Matrix

The single entry point is `resolution_report`. It takes a cell-by-feature matrix, one perturbation label per row, and the control label:

```python
from pertresolve.resolution import resolution_report

report = resolution_report(
    X, labels, control="non-targeting", depth=50,
)
print(report.summary())
```

Parameter reference (keyword-only after the first two):

| Parameter | Default | Meaning |
| :--- | :--- | :--- |
| `X` | required | `(n_cells, K)` expression or embedding matrix. Reduce dimension first for raw counts — distances in very high-dimensional space are dominated by signal-free directions |
| `labels` | required | Perturbation label per cell |
| `control` | required | Label of the control condition |
| `depth` | `50` | Cells per group. Four disjoint groups are cut per perturbation, so each perturbation needs `4 × depth` cells |
| `n_seeds` | `8` | Independent cell splits averaged over |
| `seed` | `0` | Base seed |
| `n_boot` | `1000` | Bootstrap resamples for the ordering-recovery probabilities |
| `with_window` | `True` | Also run the per-perturbation detection window (quadratic in `depth`; it is the slowest part). Without it, `detection_fraction` is unavailable rather than guessed |
| `perturbations` | `None` | Restrict the scored candidate set to these labels, in this order |
| `candidate_mask` | `None` | Optional `(n, n)` boolean controlling which competitors each query is scored against |
| `cross_seed` | `True` | Compute the optional two-fold cross-seed identification reference (needs ≥ 4 seeds) |

Sources: [pertresolve/resolution/report.py](/pertresolve/resolution/report.py#L148-L197), [README.md](/README.md#L121-L128)

If you want to sweep candidate sets without repeating the expensive step, use the two-stage form: `resolution_profiles(...)` cuts four disjoint cell groups per perturbation for every seed once, and `score_profiles(...)` then scores any candidate set against those fixed profiles. This guarantees a candidate-set sweep cannot accidentally change the cells or the representation, and it does not re-run the profile construction per candidate set.

Sources: [pertresolve/resolution/report.py](/pertresolve/resolution/report.py#L171-L203), [pertresolve/resolution/report.py](/pertresolve/resolution/report.py#L234-L260)

## Step 4 — Use the CLI for AnnData Files

The package installs one console script, `pertresolve-resolution`, which maps directly to `pertresolve.resolution.cli:main`. Point it at an `.h5ad`, name the `obs` column holding perturbation identities, and name the control value:

```bash
python -m pip install -e ".[io]"
pertresolve-resolution data.h5ad \
  --perturbation-key perturbation \
  --control non-targeting \
  --depth 50 \
  --out /tmp/pertresolve-report
```

At `depth=50` the diagnostic requires **at least 200 cells per perturbation** to form the four disjoint groups.

CLI option reference:

| Option | Default | Meaning |
| :--- | :--- | :--- |
| `h5ad` | required | AnnData file of single cells |
| `--perturbation-key` | required | Column of `obs` naming each cell's perturbation |
| `--control` | required | Value of that column marking control cells |
| `--depth` | `50` | Cells per group (× 4 groups per perturbation) |
| `--n-seeds` | `8` | Independent cell splits averaged over |
| `--n-boot` | `1000` | Bootstrap resamples for recovery probabilities |
| `--seed` | `0` | Base seed |
| `--n-components` | `50` | PCA dimensions before measuring; `0` keeps the full space |
| `--use-rep` | `None` | Read `obsm[USE_REP]` instead of the expression matrix (bypasses PCA) |
| `--layer` | `None` | Read `layers[LAYER]` instead of `X` |
| `--no-window` | off | Skip the slow per-perturbation detection window |
| `--no-cross-seed` | off | Skip the optional cross-seed reference |
| `--out` | `None` | Directory receiving `resolution_report.json` and `resolution_window.csv` |

The CLI enforces an explicit **preprocessing contract**: it does *not* normalize counts, apply `log1p`, or select highly variable genes. It evaluates exactly the matrix or embedding you supply — by default `adata.X` reduced to 50 principal components when the input has more than 50 features. If you pass a `--control` value that no cell has, the CLI prints the ten most frequent values of the column plus guidance (a control is usually the largest group, or a non-targeting/vehicle label) instead of a traceback.

> [!TIP]
> The saved JSON embeds the full preprocessing and sampling configuration. Keep it with your results: changing the representation changes the measurement question, and the preprocessing record is what makes runs comparable.

Sources: [pyproject.toml](/pyproject.toml#L53-L55), [pertresolve/resolution/cli.py](/pertresolve/resolution/cli.py#L51-L72), [pertresolve/resolution/cli.py](/pertresolve/resolution/cli.py#L75-L94), [pertresolve/resolution/profiles.py](/pertresolve/resolution/profiles.py#L182-L203), [README.md](/README.md#L142-L154), [README.md](/README.md#L185-L194)

## Step 5 — Inspect the Saved Artifacts

With `--out`, the CLI writes two files and refuses nothing else silently. `resolution_report.json` is the JSON-serialisable view from `report.to_dict()` — every scalar field, the `excluded` dictionary, the model-ranking sub-result (`p_correct_order`, `p_correct_winner`, `smallest_resolved_gap`, saturation flags), plus the dataset path, preprocessing contract, and sampling configuration. `resolution_window.csv` is written only when the detection window was computed, and contains one row per perturbation from `WindowResult.to_frame()`:

| Column of `resolution_window.csv` | Meaning |
| :--- | :--- |
| `perturbation` | Row name |
| `d_self` | Median energy distance between two halves of the same perturbation — the reproducibility floor |
| `d_null` | Median energy distance from the perturbation to the control |
| `ratio` | `d_self / d_null`; near 1 the window is closed, well below 1 it is open |
| `signal` | `d_null - d_self` |
| `width` | 95% spread of `d_self` across splits — the margin to clear to be called detectable |
| `rankable` | `signal > width`, per perturbation (detection axis only) |

The per-perturbation detection comparison uses the **energy distance** between cell sets, not a distance between means — so a perturbation that changes variability without moving its average is not scored as absent.

For the model-ranking axis, `ResolutionResult.describe()` (appended to the printed summary) states in one line either what gap in predictor quality the benchmark can order (`smallest_resolved_gap`, at `P(order) > 0.9`) or why the question is empty — including the saturation case where a cosine-based score cannot separate widely spaced perturbations at all, which must not be read as a benchmark failure.

Sources: [pertresolve/resolution/cli.py](/pertresolve/resolution/cli.py#L96-L120), [pertresolve/resolution/report.py](/pertresolve/resolution/report.py#L87-L114), [pertresolve/resolution/window.py](/pertresolve/resolution/window.py#L45-L93), [pertresolve/resolution/window.py](/pertresolve/resolution/window.py#L20-L43), [pertresolve/resolution/recovery.py](/pertresolve/resolution/recovery.py#L42-L119)

## How Your Data Flows Through the Pipeline

Understanding this flow helps you predict where runtime goes and where each number originates:

```mermaid
flowchart TD
    X[AnnData / NumPy matrix] --> P["preprocess_anndata: densify + PCA (no normalize/log1p/HVG)"]
    P --> G["group_profiles: cut 4 disjoint groups of depth cells per perturbation, per seed"]
    G --> S["signal_noise: eta2 sampling-noise scale from group means"]
    G --> B["build / truth / signal profile splits"]
    B --> A1[Detection window: energy distance on cells]
    B --> A2[Identification: nearest-competitor separation vs split spread]
    B --> A3[Split-half reference: tie-aware PDS on disjoint halves]
    B --> A4["Model-ranking recovery: graded predictors, bootstrap"]
    A1 --> R[ResolutionReport]
    A2 --> R
    A3 --> R
    A4 --> R
    R --> O["summary / JSON / window CSV"]
```

Three enforced rules in the grouping step are what make the noise terms trustworthy: every group a perturbation contributes comes from **one shuffle** (disjointness by construction), every profile in one comparison subtracts the **same control mean** (so control noise cancels rather than biasing by twice the control noise), and perturbations that cannot supply the groups are **named, not dropped** — they appear in the `excluded` dictionary with a reason.

Sources: [pertresolve/resolution/profiles.py](/pertresolve/resolution/profiles.py#L1-L24), [pertresolve/resolution/profiles.py](/pertresolve/resolution/profiles.py#L96-L198), [pertresolve/resolution/report.py](/pertresolve/resolution/report.py#L204-L232)

## Data Requirements and Troubleshooting

| Situation | What happens | What to do |
| :--- | :--- | :--- |
| Perturbation has fewer than `4 × depth` cells | Silently excluded from scoring, listed in `excluded` with its cell count | Lower `--depth`, or gather more cells for that perturbation |
| Fewer than two perturbations survive exclusion | `ValueError` telling you exactly how many perturbations have enough cells | Lower `depth`/`n_groups`, or check the control label |
| `--control` value absent from labels | CLI prints the ten most frequent column values and guidance, then exits | Pass one of the listed values, typically the largest or non-targeting group |
| `n_seeds < 3` | `identification_fraction` is `NaN` with a note; spread not estimable | Use at least 3 splits (default 8) |
| `n_seeds < 4` | Cross-seed reference silently skipped; primary axes unchanged | Use at least 4 seeds if you want the cross-seed reference |
| Dense matrix above ~2 GB when materializing | Visible warning with the estimated size | Supply a precomputed `obsm` embedding or reduce before loading |
| `--out` points inside the repository's `results/` | Refused with `SystemExit` | Write to a scratch directory and promote files deliberately |

Sources: [pertresolve/resolution/profiles.py](/pertresolve/resolution/profiles.py#L112-L135), [pertresolve/resolution/cli.py](/pertresolve/resolution/cli.py#L75-L94), [pertresolve/resolution/report.py](/pertresolve/resolution/report.py#L277-L287), [pertresolve/resolution/profiles.py](/pertresolve/resolution/profiles.py#L230-L236), [pertresolve/paths.py](/pertresolve/paths.py#L124-L163)

## Python API vs CLI at a Glance

| Aspect | `resolution_report(...)` | `pertresolve-resolution` |
| :--- | :--- | :--- |
| Input | Any `(n_cells, K)` NumPy array + label array | `.h5ad` file only |
| Dimension reduction | None — you supply the representation | Auto PCA to 50 components, or `--use-rep` / `--layer` / `--n-components 0` |
| Output | `ResolutionReport` object in memory | Printed summary + `resolution_report.json` + `resolution_window.csv` |
| Extra dependency | Core install (numpy, pandas) | `.[io]` extra (anndata, scikit-learn) |
| Candidate-set sweeps | Two-stage `resolution_profiles` + `score_profiles` | Not exposed; single full-cohort scoring |
| Output guard | Caller-managed | `--out` refuses paths inside the repo's protected `results/` tree |

Sources: [pertresolve/resolution/report.py](/pertresolve/resolution/report.py#L148-L197), [pertresolve/resolution/cli.py](/pertresolve/resolution/cli.py#L21-L72), [pertresolve/paths.py](/pertresolve/paths.py#L124-L163)

## What to Read Next

You have now measured a dataset end-to-end. Logical next steps in this documentation:

- Go deeper on the axes you just computed: [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference), [Detection & Identification Windows](9-detection-and-identification-windows), [Unbiased Signal & Noise Estimation](11-unbiased-signal-and-noise-estimation), and [Graded Predictors & Ordering Recovery](12-graded-predictors-and-ordering-recovery).
- Learn the interpretation pitfalls around saturation and ties in [Saturation, Ties & Interpretation Pitfalls](13-saturation-ties-and-interpretation-pitfalls).
- For the CLI internals, preprocessing contract details, and the output-guard design, see [CLI & AnnData Contract](21-cli-and-anndata-contract) and [Explicit Path & Output Guards](22-explicit-path-and-output-guards).
- To switch from measuring datasets to scoring predictions, continue with [Prediction Evaluation Walkthrough](5-prediction-evaluation-walkthrough).
