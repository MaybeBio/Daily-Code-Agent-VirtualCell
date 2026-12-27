

Welcome to **primo-eval**, the home of the PRIMO benchmark. PRIMO evaluates how well the representations (embeddings) of omics foundation models solve real-world drug-development tasks — treatment outcome, clinical score, endotype and perturbation response. This repository contains two things that work as one system: the `primomics` Python package, whose `primo` command line lets you download the benchmark data, score the public tasks on your own machine, and submit your embeddings to the leaderboard; and `space/`, the Gradio application that hosts the public leaderboard on Hugging Face. This Overview page gives you the mental model of the whole system so the hands-on guides that follow feel familiar before you type your first command.

Sources: [README.md](README.md#L1-L12), [pyproject.toml](pyproject.toml#L1-L7)

![PRIMO social preview](https://github.com/PRIMOmics/primo-eval/blob/main/space/assets/primo-social-preview.png?raw=true)

## What PRIMO Measures — and Why It Works This Way

The benchmark is built around one idea: **score the embedding, not the model**. You embed each sample of the PRIMO datasets with your own model, then a *fixed probe* — the same statistical probe for every participant — predicts each task's target from your embeddings. Because the probe never changes, any difference in score comes from the quality of your representation. Most task labels stay **private**: only the leaderboard can score them, which prevents fitting to the test labels. A minority of tasks are **public**: their labels ship with the downloaded data, so you can score them locally before submitting.

Sources: [README.md](README.md#L5-L12), [space/app.py](space/app.py#L15-L17)

The leaderboard then organizes results into **boards** — one ranking per modality, therapeutic area, or task family — and each board ranks only the models that covered every task the baseline scored. Rows are ordered by Elo, with one column per task category in its native metric (AUROC, Pearson, or centered Spearman).

Sources: [space/app.py](space/app.py#L17-L21)

## One System, Two Sides: Package and Space

The repo is deliberately split into two cooperating halves. The **package** (`src/primomics/`) is what you install: it knows how to fetch data from the Hub, validate and score a submission file, and upload one. The **Space** (`space/`) is what the world visits: a Gradio app with five pages (Leaderboard, Tasks, Submit, Contribute, Method) that scores the private tasks and publishes the boards. They share the same protocol — the Space re-implements the scoring so that a private task is scored exactly as a public one would be locally.

Sources: [src/primomics/__init__.py](src/primomics/__init__.py#L1-L6), [space/app.py](space/app.py#L2-L13), [README.md](README.md#L285-L287)

In practice, you work in **two folders side by side**: a clone of this repo runs `primo` in its own environment, and your own repo runs your model in your environment. Nothing from your training code ever enters this repository — only the resulting embedding file crosses the boundary.

Sources: [README.md](README.md#L14-L19)

> [!TIP]
> Every score is traceable: `primo download` fetches the dataset commit the leaderboard currently scores (`DATA_REVISION`) and records a per-file hash in `primo-lock.json`, so a local `results.json` always names the exact files it was computed on.

Sources: [src/primomics/data.py](src/primomics/data.py#L4-L9)

## Repository Map

The tree below shows the layout at a glance. The two top-level code directories mirror each other intentionally: `src/primomics/` is the published package, `space/` is the deployed leaderboard, and each has its own test suite (`tests/`, `space_tests/`) that runs in a separate environment with the Space's pinned Gradio version.

```text
primo-eval/
├── pyproject.toml          # package metadata; defines the `primo` command
├── scripts/
│   └── baselines.py        # reproduces the HVG-1200-genes baseline entry
├── src/primomics/          # the `primomics` package (the local side)
│   ├── cli.py              # `primo download | evaluate | submit`
│   ├── data.py             # Hub download, lockfile, submission checks
│   ├── submission.py       # reads embedding files (.parquet/.csv/.tsv/.npz)
│   ├── evaluate.py         # fixed-probe scoring protocol
│   ├── probe.py            # the probe models (logistic / ridge)
│   ├── metrics.py          # AUROC, Pearson, centered & residual Spearman
│   ├── tasks.py            # public task registry reader
│   ├── public_tasks.yaml   # specs of the tasks with published labels
│   ├── submit.py           # client for the leaderboard Space
│   ├── boards.py, ranking.py  # board rollup + Elo ranking
│   └── errors.py           # SubmissionError / EvaluatorError taxonomy
├── space/                  # the leaderboard Space (the public side)
│   ├── app.py              # Gradio front-end, five addressable pages
│   ├── evaluator.py        # scores every task, private ones included
│   ├── boards.py, leaderboard.py  # board composition + Elo table
│   ├── submit_api.py       # submission endpoint, rate limits
│   ├── results.py, rescore.py     # results ledger, board versioning
│   ├── families.yaml, baselines.yaml, versions.yaml
│   └── pages/              # markdown content of the Space pages
├── tests/                  # package tests (default pytest path)
└── space_tests/            # Space tests, separate Gradio environment
```

Sources: [pyproject.toml](pyproject.toml#L25-L28), [pyproject.toml](pyproject.toml#L42-L44), [README.md](README.md#L285-L294)

## Architecture Overview

The diagram below is the whole system in one picture: the Hub is the shared meeting point, the CLI is your local agent, and the Space is the hosted scorer. Data always flows through pinned, hashed artifacts, and the only thing that leaves your machine is the embedding file itself.

```mermaid
flowchart TB
    HUB["Hugging Face Hub<br/>dataset: PRIMOmics/primo<br/>Space: PRIMOmics/primo-eval"]

    subgraph WORK["work/ — two folders, side by side"]
        direction LR
        subgraph REPO["primo-eval/ — this repo"]
            CLI["primo CLI<br/>download · evaluate · submit"]
        end
        subgraph MODELREPO["my-model/ — your repo"]
            MODEL["your model<br/>embeds every sample"]
            FILE["submission file<br/>dataset_id + sample_id + embeddings"]
            MODEL --> FILE
        end
    end

    HUB -->|"primo download<br/>pinned commit, hashes in primo-lock.json"| CLI
    FILE -->|"primo evaluate:<br/>validate + score public tasks"| CLI
    CLI --> RESULTS["results.json<br/>scores + data hashes"]
    CLI -->|"primo submit<br/>try --dry-run first"| HUB
    HUB -->|"Space scores every task,<br/>private labels included"| BOARDS["Boards: one per modality,<br/>therapeutic area, task family<br/>ordered by Elo"]
    FILE -.->|"or upload in the<br/>browser Submit tab"| HUB
```

Three flows are worth tracing. **Download**: `primo download` pulls `expression.h5ad` files plus public-task labels into `primo-data/`, recording hashes so local scoring reads exactly what the leaderboard reads. **Local scoring**: `primo evaluate` first validates your file (every sample needs one finite embedding), then scores only the public tasks with the leaderboard's protocol. **Submission**: `primo submit` re-runs the same checks, verifies the datasets have not changed since you embedded them, then sends the file to the Space, which scores everything — private tasks included — and publishes your row on the boards.

Sources: [src/primomics/cli.py](src/primomics/cli.py#L1-L11), [src/primomics/data.py](src/primomics/data.py#L1-L10), [README.md](README.md#L206-L208), [README.md](README.md#L230-L235)

## The `primo` Command Line at a Glance

All local work goes through three subcommands, each with a clearly scoped job:

| Command | What it does | Needs an account? | Typical flags |
|---|---|---|---|
| `primo download` | Fetches one modality's datasets from the Hub at the pinned commit, into `primo-data/` | No | `--modality`, `--public-only`, `--datasets`, `--data-dir` |
| `primo evaluate` | Validates a submission file, scores the public tasks it covers, writes `results.json` | No | `--modality`, `-o`, `--representation` |
| `primo submit` | Re-validates, checks datasets are unchanged, uploads to the leaderboard Space | Yes (read-only HF token) | `--modality`, `--model-name`, `--email`, `--institution`, `--notes`, `--dry-run` |

Sources: [src/primomics/cli.py](src/primomics/cli.py#L1-L11), [src/primomics/data.py](src/primomics/data.py#L46-L55), [README.md](README.md#L214-L228)

The commands also share a strict **exit-code contract** that makes them automation-friendly: `0` means success, `1` means *your input must be fixed* (a `SubmissionError` — even parser usage errors exit 1), and `2` means *our side failed* (an `EvaluatorError` or an unexpected error). If you wire PRIMO into a script or CI, you can branch on these codes without parsing messages.

> [!TIP]
> Automate around the exit codes: a `1` tells your pipeline to stop and report the fixable problem to the user; a `2` is safe to retry, because the failure was on the evaluator's side.

Sources: [src/primomics/cli.py](src/primomics/cli.py#L8-L10), [src/primomics/cli.py](src/primomics/cli.py#L68-L74)

## Submission File Format — The Contract Between the Sides

Everything in PRIMO moves through one simple file shape, so it is worth internalizing early: **one row per sample, one file per modality**. A tabular file (`parquet`, `csv`, `tsv`) starts with a `dataset_id` column and a `sample_id` column, followed by one numeric column per embedding dimension; datasets of the same modality may have different dimensions, so extra columns are simply left empty. A `.npz` alternative carries three arrays instead: `dataset_ids`, `sample_ids`, and `embeddings`. For single-cell datasets, rows are cells grouped by `obs["sample_id"]`, and you submit one embedding per sample — your model's averaging choice is part of your method.

Sources: [src/primomics/submission.py](src/primomics/submission.py#L1-L17), [README.md](README.md#L106-L118), [README.md](README.md#L120-L128)

## Key Facts at a Glance

| Aspect | Value | Where it lives |
|---|---|---|
| Package name | `primomics` (also on PyPI), Apache-2.0 | [pyproject.toml](pyproject.toml#L2-L7) |
| Python requirement | ≥ 3.12 (uv installs it for you) | [pyproject.toml](pyproject.toml#L8), [README.md](README.md#L60-L66) |
| CLI entry point | `primo` → `primomics.cli:main` | [pyproject.toml](pyproject.toml#L25-L26) |
| Benchmark data | `PRIMOmics/primo` dataset on the HF Hub, pinned commit | [src/primomics/data.py](src/primomics/data.py#L46-L47) |
| Modalities | `bulk-rna`, `single-cell-rna` | [src/primomics/evaluate.py](src/primomics/evaluate.py#L55) |
| Representations | `embedding` (unit-sphere) or `gene_space` (genes as-is, for the HVG baseline) | [src/primomics/evaluate.py](src/primomics/evaluate.py#L57-L59) |
| Board metrics | AUROC, Pearson, centered Spearman (perturbation: residual Spearman) | [space/app.py](space/app.py#L19-L21), [src/primomics/evaluate.py](src/primomics/evaluate.py#L53-L54) |
| Rate limits | 4 published submissions per account per 24 h; files up to 500 MB | [README.md](README.md#L236-L239) |
| Token safety | The Space uses your token only to identify you, never stores it | [README.md](README.md#L236-L237) |
| Stability note | Before 1.0, scores can shift between minor versions — pin a release tag for reproducibility | [README.md](README.md#L11), [README.md](README.md#L63-L66) |

One more entry point deserves a mention before you move on: `scripts/baselines.py` reproduces the `HVG-1200-genes` leaderboard entry (log2(CPM+1) expression on the 1,200 highest-variance genes). Reproducing it is the fastest end-to-end sanity check that your local scoring setup matches the leaderboard.

Sources: [README.md](README.md#L257-L268)

## Where to Go Next

The catalog is ordered as a hands-on journey through exactly the flows shown in the architecture diagram. A natural progression:

1. **[Quick Start](2-quick-start)** — install uv, clone, and run your first `primo` command end to end.
2. **[Embedding Model Outputs into Submissions](3-embedding-model-outputs-into-submissions)** — write the embedding step in *your* repo, with the submission file contract in detail.
3. **[Local Scoring of Public Tasks](4-local-scoring-of-public-tasks)** — run `primo evaluate` and read `results.json`.
4. **[Submitting Embeddings to the Leaderboard](5-submitting-embeddings-to-the-leaderboard)** — tokens, metadata fields, rate limits, and the browser alternative.
5. **[Architecture Overview](6-architecture-overview)** — when you are ready to look under the hood at the package/Space split and module responsibilities.

Beyond those, the Deep Dive section covers the *Fixed Linear Probe Protocol* ([8](8-fixed-linear-probe-protocol)), the metric definitions ([12](12-metric-reference-auroc-pearson-spearman)), and how the leaderboard stays reproducible across releases ([16](16-lockfiles-hashes-and-pinned-revisions)). You do not need them to submit — but they explain *why* the numbers mean what they mean.
