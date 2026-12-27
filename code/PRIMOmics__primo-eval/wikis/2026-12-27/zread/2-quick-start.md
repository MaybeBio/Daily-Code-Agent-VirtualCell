

This page takes you from an empty machine to a scored, published leaderboard entry in six verified commands. The repository ships **`primo`**, a command line that downloads the benchmark data, scores your embeddings locally against public tasks, and submits your file to the Hugging Face leaderboard — implemented as the `primomics` Python package with a single console entry point. Every command is pinned to the exact data commit the leaderboard scores, so a beginner gets reproducible results without touching any configuration.

![PRIMO social preview](https://github.com/PRIMOmics/primo-eval/blob/main/space/assets/primo-social-preview.png?raw=true)

The full journey is: install `uv` → clone and install → download data → embed datasets with your model → optionally score locally → submit. Steps 1–2, 3, 5 and 6 run inside the cloned repository's environment; step 4 runs in your own model repository.

Sources: [README.md](/README.md#L25-L33), [pyproject.toml](/pyproject.toml#L27-L28)

## The Big Picture: Two Folders, One Pipeline

Quick Start rests on a deliberate workspace layout: you work in **two folders side by side**. The clone of `primo-eval` runs `primo` in its own locked environment; your model repository runs your embedding code in its own environment. The benchmark never asks you to install your model into the harness environment — the two only exchange one file, the submission.

```text
work/
├── primo-eval/   this repo: download, score and submit
└── my-model/     your repo: embed the data with your model
```

```mermaid
flowchart LR
    subgraph A["primo-eval clone — uv-managed env"]
        S1["1. uv sync"]
        S2["3. primo download"]
        S4["5. primo evaluate<br/>(optional)"]
        S5["6. primo submit"]
    end
    subgraph B["my-model repo — your env"]
        S3["4. embed datasets<br/>your model"]
    end
    HUB[("HF Hub dataset<br/>PRIMOmics/primo")]
    LB[("Leaderboard Space<br/>scores private tasks")]
    S1 --> S2 --> HUB
    HUB --> S3
    S3 --> S4 --> S5
    S3 --> S5
    S5 --> LB
```

Sources: [README.md](/README.md#L34-L41)

## Step 1 — Install uv

The canonical path uses [uv](https://docs.astral.sh/uv/), which installs Python and the exact packages of this repository in one command. `primo` supports macOS and Linux:

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
uv --version
```

Other installation methods (such as `brew install uv`) are listed on uv's official page. Open a **new terminal** after installing so `uv` is on your `PATH`.

Sources: [README.md](/README.md#L43-L58)

## Step 2 — Clone and Install primo

Three commands take you from clone to a working CLI:

```bash
git clone https://github.com/PRIMOmics/primo-eval
cd primo-eval
uv sync
uv run primo --help
```

`uv sync` creates the `.venv` folder with Python 3.12 — the version the package requires (`requires-python = ">=3.12"`) — plus the exact packages recorded in `uv.lock`. If Python 3.12 is not on your machine, uv downloads it for you. `uv run` executes a command inside that environment, so you never need to activate it; run every `primo` command from this folder. Before version 1.0, `main` can change scores, so for stable results check out a release tag (`git checkout <tag>`) before `uv sync`.

> [!TIP]
> `primo` is registered as a console script pointing at `primomics.cli:main` — after `uv sync`, the binary already exists in `.venv`, which is why `uv run primo --help` works with zero configuration.

If you prefer your own environment, install the latest release from PyPI instead (Python 3.12+):

```bash
pip install primomics
primo --help
```

With the PyPI install, drop `uv run` from all commands below and run every `primo` command from the same folder — the downloaded data lands in `primo-data/` there.

Sources: [README.md](/README.md#L60-L89), [pyproject.toml](/pyproject.toml#L8-L8), [README.md](/README.md#L74-L77)

## Step 3 — Download the Data

Download the datasets of one modality, `bulk-rna` or `single-cell-rna`:

```bash
uv run primo download --modality bulk-rna
```

The data comes from the public [`PRIMOmics/primo`](https://huggingface.co/datasets/PRIMOmics/primo) dataset on the Hugging Face Hub — **no account needed**. `primo download` fetches the commit that the leaderboard scores (a pinned `DATA_REVISION`) into `primo-data/` by default, and records a sha256 hash of every file in `primo-lock.json`.

> [!TIP]
> The pinned `DATA_REVISION` is what makes a local score comparable to the leaderboard: both read the exact same data commit, so your public-task numbers reflect the same files the Space uses.

After the download, `primo-data/` contains:

| File / Folder | What it is |
|---|---|
| `datasets.yaml` | Manifest listing every dataset with its `id`, `modality` and `path` |
| `<dataset>/expression.h5ad` | One expression matrix per dataset |
| `public_tasks/` | Labels of the public tasks, downloadable and locally scorable |
| `primo-lock.json` | The data commit plus a hash of every downloaded file |

Useful options for `primo download`:

| Option | Effect |
|---|---|
| `--modality` (required) | `bulk-rna` or `single-cell-rna` |
| `--public-only` | Only the datasets that carry a public task |
| `--datasets` | Comma-separated dataset ids |
| `--data-dir` | Alternate target folder (pass the same value to every later command) |
| `--revision` | A specific Hub commit (default: the one the leaderboard scores) |

To be ranked on every board you must download and embed **every** dataset — a board ranks only models that cover all its tasks. When a new release moves to newer data, re-run the command after updating.

Sources: [README.md](/README.md#L91-L113), [data.py](/src/primomics/data.py#L46-L55), [cli.py](/src/primomics/cli.py#L357-L380)

## Step 4 — Embed the Datasets with Your Model

This step happens in **your** repository, with your model and your environment. The contract is a single file per modality: one row per sample, with a `dataset_id` column, a `sample_id` column, then one numeric column per embedding dimension. Two format families are accepted:

| Format | Structure |
|---|---|
| `.parquet`, `.csv`, `.tsv` | `dataset_id`, `sample_id`, then numeric columns `e0…eN`; each dataset may have its own width, leaving extra columns empty |
| `.npz` | Three arrays instead: `dataset_ids`, `sample_ids`, `embeddings` (2D); id arrays saved as text |

Reading the raw data: in **bulk** datasets each row of `expression.h5ad` is a sample. In **single-cell** datasets the rows are cells and `obs["sample_id"]` gives their sample — submit one embedding per sample. The columns are genes: `var_names` holds NCBI Gene IDs and `var["gene_symbols"]` holds symbols. `X` holds raw counts unless the dataset's `input_normalization` in `datasets.yaml` states another scale.

The repository provides a deliberately simple, **standalone** example adapted from the leaderboard Space's `quickstart.py`: log2(CPM + 1) normalization followed by PCA. Save it as `embed.py` in your repo and run it there (it needs `anndata`, `pandas`, `pyarrow`, `pyyaml` and `scikit-learn`):

```python
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml
from sklearn.decomposition import PCA

DATA_DIR = Path("../primo-eval/primo-data")
MODALITY = "bulk RNA"


def log_normalize(x, target_sum: float) -> np.ndarray:
    x = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
    totals = x.sum(axis=1, keepdims=True)
    return np.log2(x / np.where(totals == 0, 1, totals) * target_sum + 1)


def embed(adata: ad.AnnData, ids, cells: bool) -> np.ndarray:
    """One row per id, in the same order. Replace this baseline with your model."""
    if cells:
        samples = adata.obs["sample_id"].astype(str).to_numpy()
        x = np.stack([log_normalize(adata.X[samples == i], 1e4).mean(0) for i in ids])
    else:
        x = log_normalize(adata.X, 1e6)
    k = min(50, x.shape[0] - 1, x.shape[1])
    return PCA(n_components=k, random_state=0).fit_transform(x)


blocks = []
for entry in yaml.safe_load((DATA_DIR / "datasets.yaml").read_text())["datasets"]:
    path = DATA_DIR / entry["path"]
    if entry["modality"] != MODALITY or not path.exists():
        continue
    adata = ad.read_h5ad(path)
    cells = entry.get("observation_level") == "cell"
    ids = pd.unique(adata.obs["sample_id"].astype(str)) if cells else adata.obs_names
    block = pd.DataFrame(embed(adata, ids, cells)).add_prefix("e")
    block.insert(0, "sample_id", ids)
    block.insert(0, "dataset_id", entry["id"])
    blocks.append(block)
pd.concat(blocks).to_parquet("submission.parquet", index=False)
```

Replace only the `embed` function with your model — it receives one dataset and returns one row per id, in the order of `ids`. For single-cell data set `MODALITY = "Single Cell RNA"` and use `--modality single-cell-rna` in steps 3, 5 and 6.

For the absolute fastest path, the Space's standalone `quickstart.py` script does download and embed in one command: `python quickstart.py --modality bulk-rna --out submission.parquet`. It intentionally imports nothing from the Space itself, so you can copy the file into your own project.

Sources: [README.md](/README.md#L115-L184), [space/quickstart.py](/space/quickstart.py#L1-L15), [space/quickstart.py](/space/quickstart.py#L147-L160), [submission.py](/src/primomics/submission.py#L11-L16)

## Step 5 (Optional) — Score the Public Tasks Locally

Before submitting, validate your file and preview your scores from the clone:

```bash
uv run primo evaluate ../my-model/submission.parquet --modality bulk-rna \
  -o ../my-model/results.json
```

`primo evaluate` checks every dataset of the file against the downloaded data — each sample of `expression.h5ad` needs one finite embedding — then scores the public tasks with the **leaderboard protocol** and lists the remaining datasets as validated (the leaderboard will score those). By default each embedding row is placed on the unit sphere first, exactly as on the leaderboard; pass `--representation gene_space` only when scoring gene-expression rows as-is, as the HVG baseline does. The `-o` output `results.json` holds every score together with the `primomics` version and the hashes of the data files it was computed on.

Two expectations to calibrate: a local AUROC can differ from the leaderboard by a few thousandths (different computers round differently), and this step needs no account. Its real value is catching format errors early — when a check fails, the command says what to fix and exits with code 1.

Sources: [README.md](/README.md#L186-L208), [cli.py](/src/primomics/cli.py#L245-L280), [cli.py](/src/primomics/cli.py#L393-L402)

## Step 6 — Submit to the Leaderboard

Log in to Hugging Face once with an access token from your [settings](https://huggingface.co/settings/tokens) — use a **read-access-only** token, since `primo submit` sends it to the Space. On a server you can set the `HF_TOKEN` environment variable instead. Then dry-run first, submit for real:

```bash
uv run hf auth login

uv run primo submit ../my-model/submission.parquet --modality bulk-rna \
  --model-name my-model --email me@example.org --institution "My Lab" \
  --notes "An autoencoder trained on public bulk atlases, no PRIMO data" --dry-run

uv run primo submit ../my-model/submission.parquet --modality bulk-rna \
  --model-name my-model --email me@example.org --institution "My Lab" \
  --notes "An autoencoder trained on public bulk atlases, no PRIMO data"
```

`primo submit` re-runs every `evaluate` check and additionally verifies each dataset still matches the commit the leaderboard scores — if data changed on the Hub, the command tells you to download and re-embed those datasets. `--dry-run` runs all checks and sends nothing. Without it, the file goes to the leaderboard Space, which scores **every task, private ones included**, within a few minutes.

| Submission requirement | Detail |
|---|---|
| `--model-name` (required) | The name shown on the leaderboard; stays with the account that first used it |
| `--email` (required) | Contact for this submission, kept private |
| `--institution` (required) | Your lab, or `Independent`; needs at least a few letters |
| `--notes` (required) | Method description — model, training data, any PRIMO data seen; 50 characters or more, kept private |
| `--authors`, `--paper-link`, `--hf-model` | Optional fields mirroring the web form |
| Rate / size limits | 4 submissions per account per 24 hours; 500 MB maximum file size |

The Space reads your token only to identify who submits and never stores it. Prefer a browser? Open the leaderboard's **Submit** tab, sign in with Hugging Face, fill the form, upload the file and click **Evaluate**.

Sources: [README.md](/README.md#L210-L255), [cli.py](/src/primomics/cli.py#L283-L339), [cli.py](/src/primomics/cli.py#L416-L448)

## Sanity Check: Reproduce a Published Baseline

The leaderboard's `HVG-1200-genes` entry is a linear baseline you can reproduce end-to-end after step 3:

```bash
uv run python scripts/baselines.py --modality bulk-rna --out-dir baselines
uv run primo evaluate baselines/submission_HVG-1200-genes.parquet \
  --modality bulk-rna --representation gene_space
```

Its embedding is the expression itself — log2(CPM+1) for bulk samples, mean of per-cell log2(CP10K+1) profiles for single-cell — restricted to the 1,200 highest-variance genes per dataset. `--representation gene_space` scores the genes as they are, as the leaderboard does for this baseline, instead of unit-sphere normalizing. If you downloaded only some datasets, pass the same `--datasets` list to `scripts/baselines.py`.

Sources: [README.md](/README.md#L257-L273)

## Command Reference and Exit Codes

The entire beginner surface is three subcommands plus one utility. The CLI exits with **0** on success, **1** when your input must be fixed (`SubmissionError`), and **2** when the failure is on the harness side (`EvaluatorError` or unexpected) — a distinction worth knowing when scripting.

| Command | Purpose | Runs where |
|---|---|---|
| `primo download` | Fetch one modality's datasets from the Hub at the scored commit, with public-task labels | clone (`uv run`) |
| `primo evaluate` | Check a submission file and score its public tasks locally | clone (`uv run`) |
| `primo submit` | Check the file and send it to the leaderboard Space for full scoring | clone (`uv run`), needs `hf auth login` |
| `scripts/baselines.py` | Regenerate the HVG baseline submission for reproduction | clone (`uv run`) |
| `space/quickstart.py` | Standalone download + baseline-embed in one command | your repo (your env) |

Sources: [cli.py](/src/primomics/cli.py#L351-L454), [cli.py](/src/primomics/cli.py#L467-L484), [cli.py](/src/primomics/cli.py#L1-L11)

## Where to Go Next

You have completed the minimal loop. The natural progression deepens each step in turn:

1. **[Embedding Model Outputs into Submissions](3-embedding-model-outputs-into-submissions)** — replace the PCA baseline with your real model: cell handling, gene mapping, per-dataset widths.
2. **[Local Scoring of Public Tasks](4-local-scoring-of-public-tasks)** — understand what `primo evaluate` actually measures, from probes to `results.json`.
3. **[Submitting Embeddings to the Leaderboard](5-submitting-embeddings-to-the-leaderboard)** — the submit contract in depth: partial submissions, resubmission under the same name, rate limits.

When you are ready to understand *why* the protocol works the way it does, continue to the **Deep Dive** section, starting with [Architecture Overview](6-architecture-overview).
