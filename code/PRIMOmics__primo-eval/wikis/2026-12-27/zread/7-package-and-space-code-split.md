

The primo-eval repository produces **two artifacts from one codebase**: `primomics`, an installable Python package that participants run locally, and `space/`, a self-contained folder that Hugging Face builds into the public leaderboard Space. This page documents the boundary between the two trees — what each side owns, why `space/` never imports `primomics`, how the scoring code is deliberately duplicated, and the single runtime contract that connects them. Parity *between* the duplicated logic is covered in depth by [Code Parity Between Package and Space](25-code-parity-between-package-and-space); here we establish the split itself.

```mermaid
graph LR
    subgraph repo["primo-eval repository"]
        subgraph pkg["src/primomics/ — installable package"]
            CLI["cli.py — the primo command"]
            PEVAL["evaluate.py / probe.py / metrics.py"]
            PSUB["submission.py"]
            PDATA["data.py — download + primo-lock.json"]
            PSEND["submit.py — gradio_client"]
            ERR["errors.py"]
        end
        subgraph spc["space/ — deployable folder"]
            APP["app.py — Gradio UI"]
            SEVAL["evaluator.py — private scorer"]
            SSCORE["scoring.py — scoring policy"]
            SVIEW["boards.py / leaderboard.py / render.py"]
            SRES["results.py / versions.py"]
        end
        T1["tests/"]
        T2["space_tests/"]
    end
    USER["Participant repo (my-model/)"] -->|"submission file"| CLI
    PDATA -->|"reads pinned commits"| HUB["Hub repos: primo / primo-labels / primo-results"]
    SEVAL -->|"reads pinned commits"| HUB
    PSEND -->|"/submit API: named args + token"| SPACE["HF Space PRIMOmics/primo-eval"]
    SPACE --> SEVAL
    APP --> SVIEW --> SRES
    T1 -.->|"package env, py3.12"| pkg
    T2 -.->|"isolated env, py3.13 + space/requirements.txt"| spc
```

Sources: [AGENTS.md](AGENTS.md#L24-L46), [pyproject.toml](pyproject.toml#L1-L34)

## Why the Split Exists: Two Distribution Channels

The package side is a standard hatchling project: `primomics` publishes an sdist that includes **only** `src/primomics`, `README.md`, and `LICENSE`, with the `primo` console script pointing at `primomics.cli:main`. A participant can `pip install primomics` from PyPI and never see the Space code at all. Its dependency set is broad — `anndata` for reading H5AD data and `gradio-client` for submitting — but it declares ranges (e.g. `scikit-learn>=1.9,<1.10`) and requires Python 3.12+.

The Space side is a different distribution contract entirely. Its front matter declares `sdk: gradio`, `sdk_version: 6.30.0`, and `python_version: "3.13"`, with `app_file: app.py`. The decisive constraint is operational: admins deploy by extracting **just the `space/` folder from a release tag** (`git archive "$tag" space`) and uploading it to the Hub with `--delete "*"`. Hugging Face rebuilds the Space from that folder alone — `src/` never travels with it, and the deploy is manual, not triggered by merge.

Sources: [pyproject.toml](pyproject.toml#L1-L34), [space/README.md](space/README.md#L1-L13), [CONTRIBUTING.md](CONTRIBUTING.md#L185-L210)

## Mapping the Two Trees

Each concern in the benchmark exists on both sides of the split, but the modules are **not** one-to-one renames — the Space re-groups them around its runtime realities (UI, private labels, results ledger). The authoritative layout is declared in `AGENTS.md`; the table below crosses it with the module docstrings:

| Concern | Package (`src/primomics/`) | Space (`space/`) | Structural difference |
|---|---|---|---|
| Submission file reading | `submission.py` | inside `evaluator.py` | Space folds I/O into the scorer |
| Fixed linear probe | `probe.py` | inside `evaluator.py` | Space is monolithic by design |
| Metrics (AUROC, Pearson, Spearman) | `metrics.py` | `scoring.py` | Space version is "policy: folds → leaderboard numbers" |
| Task orchestration | `evaluate.py` | `evaluator.py` | Package is storage-agnostic; Space owns Hub fetching |
| Boards + coverage | `boards.py` | `boards.py` | Same concept, Space adds `OPEN_BOARDS` gap disclosure |
| Elo ranking | `ranking.py` | `leaderboard.py` | Space builds UI frames from the results ledger |
| Results storage | `data.py` lockfile (local) | `results.py` (Hub ledger) | Different media: disk vs Hub repo |
| Version pinning | `DATA_REVISION` in `data.py` | `versions.py` + `versions.yaml` | Space is the source of truth |
| Entry point | `cli.py` (`primo`) | `app.py` (Gradio server) | CLI vs web service |
| Error taxonomy | `errors.py` | redefined in `evaluator.py` | Same classes, duplicated |

The Space modules are deliberately layered for testability without a network: `scoring.py` is "pure numpy / sklearn-metrics — no huggingface, no file I/O", `boards.py` is "pure functions over registry dicts — no Gradio, no network, no HTML", and `leaderboard.py` is "kept apart from Gradio and from any I/O". Only `app.py` touches Gradio, and only `evaluator.py` touches the Hub.

Sources: [AGENTS.md](AGENTS.md#L24-L46), [space/scoring.py](space/scoring.py#L1-L20), [space/boards.py](space/boards.py#L1-L26), [space/leaderboard.py](space/leaderboard.py#L1-L14)

## The Hermeticity Contract

The load-bearing rule of the split is stated in `AGENTS.md`: `space/` imports only its own modules and the packages of `space/requirements.txt`, "so Hugging Face can build it as is". This is verified in the code itself: `evaluator.py`'s docstring declares it "imports only `scoring.py`, `versions.py` and the packages of `requirements.txt`, so it runs unchanged inside a public Hugging Face Space", and `app.py`'s import block confirms this — it pulls `boards`, `evaluator`, `leaderboard`, `render`, and `results` as flat sibling modules, never `primomics.*`. `space/requirements.txt` contains no `primomics` entry at all.

> [!TIP]
> A single stray `from primomics import ...` in `space/` would not fail CI on `main` — it would fail the **HF Space rebuild** at deploy time, because the upload ships only the `space/` tree. This is why the import rule lives in `AGENTS.md` as a standing rule rather than being enforced by packaging alone.

The environment divergence is intentional on every axis:

| Dimension | Package (`pyproject.toml`) | Space (`space/requirements.txt` + README) |
|---|---|---|
| Python | `>=3.12` | `"3.13"` |
| Dependency policy | version ranges (`numpy`, `pandas`) | exact pins (`numpy==2.5.4`, `pandas==2.3.3`, `scikit-learn==1.9.1`) |
| `anndata` | yes (reads H5AD locally) | absent (data is fetched from Hub) |
| `gradio-client` | yes (submits to Space) | absent (Space *is* the server) |
| UI framework | none | `gradio` 6.30.0 (via SDK, with `oauth` extra) |
| Distribution | PyPI sdist, `src/primomics` only | Hub Space, folder-only deploy |
| Lint profile | strict; type hints on every function | dedicated `per-file-ignores` for `space/*.py` |

Sources: [AGENTS.md](AGENTS.md#L48-L56), [space/evaluator.py](space/evaluator.py#L1-L29), [space/app.py](space/app.py#L61-L110), [space/requirements.txt](space/requirements.txt#L1-L10), [pyproject.toml](pyproject.toml#L9-L20), [pyproject.toml](pyproject.toml#L38-L46), [CONTRIBUTING.md](CONTRIBUTING.md#L84-L96)

## The Scorer Duplication Policy

The benchmark's most sensitive code exists twice, on purpose. `CONTRIBUTING.md` makes the policy explicit: "The scorer has two copies: one in `src/primomics/` for `primo evaluate`, and one in `space/evaluator.py` and `space/scoring.py` for the leaderboard. A change to the scoring goes into both, in the same PR. `tests/` and `space_tests/` check the same reference scores." The duplication buys decoupled release channels — participants get PyPI, the leaderboard gets the Space — at the cost of a manual sync discipline enforced by review and CI.

The two copies diverge architecturally at their edges, even where their numerics must match. The package's `evaluate.py` is storage-agnostic: "the caller passes the datasets, the tasks and functions that return a task's labels and responses, so this module never knows where they are stored" — `data.py` supplies them from a local download. The Space's `evaluator.py` owns the whole stack: Hub fetching of the private `tasks.yaml` and per-task `labels.csv`/`targets.npz`, checkpointing, and the probe, each read at the commit `versions.py` pins for the current board version. Even the error taxonomy is duplicated: `errors.py` and `evaluator.py` both define `SubmissionError` (the submitter's fault) and `EvaluatorError` (our fault), keeping the failure-attribution contract identical across the wire.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L67-L82), [src/primomics/evaluate.py](src/primomics/evaluate.py#L1-L8), [src/primomics/data.py](src/primomics/data.py#L1-L10), [space/evaluator.py](space/evaluator.py#L1-L29), [src/primomics/errors.py](src/primomics/errors.py#L1-L15)

## The Only Runtime Bridge: the /submit API Contract

At runtime, the two halves communicate exactly once, in one direction: the package calls the Space. `src/primomics/submit.py` opens a `gradio_client.Client` against `PRIMOmics/primo-eval` and posts to the `/submit` API with **named arguments** — `submission_path`, `modality`, `model_name`, `institution`, `email`, `token`, and optional metadata — "so a renamed or missing input raises an error instead of filling the wrong field". The reply contract is a dict with `status` (`published` / `refused` / `error`), `message`, and `submission_id`. The Space never calls back into the package; its server-side counterpart lives in `space/submit_api.py`, entirely within the hermetic tree.

This client-server seam is what makes the split durable: the two trees share no code, only a documented wire format. Any other coupling — data revisions, reference scores — is reconciled at release time, not at import time.

Sources: [src/primomics/submit.py](src/primomics/submit.py#L1-L29), [src/primomics/submit.py](src/primomics/submit.py#L32-L71)

## Versioning Ties the Two Halves Together

Because the trees share no imports, correctness of the split is guaranteed by **release-level pinning** rather than packaging. The minor version number is simultaneously the package version and the board version (`v0.2.x` releases all score board version `0.2`), and `space/versions.yaml` lists every board version with the Hub commits — public data, private labels, HVG reference — that its scores read. The package mirrors this through `DATA_REVISION` in `data.py`: "A download takes `DATA_REVISION`, the data commit of the board version that this release scores, so a local score reads the same files as the leaderboard." The same constant is duplicated in `space/quickstart.py`, and — critically — "tests check that both match `space/versions.yaml`", turning cross-tree consistency into a CI-checked invariant rather than a convention.

When a release opens a new board version, the split also dictates the deployment choreography: live entries are re-scored from their archived files by running `space/rescore.py` "with the packages of the Space" (the isolated `uv run --isolated --no-project --python 3.13` invocation), then the tag is deployed by hand, then rescore is run again to catch submissions made before the deploy.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L126-L166), [space/versions.py](space/versions.py#L1-L12), [src/primomics/data.py](src/primomics/data.py#L1-L10)

## Test Environments Mirror the Split

The repository runs **two pytest worlds**, each reproducing the exact runtime of the code it tests. `uv run pytest` tests the package under its own lockfile environment; `space_tests/` runs fully isolated, installing Python 3.13, `space/requirements.txt`, and `gradio[oauth]==6.30.0` into a throwaway environment with `--no-project`, so nothing from the package environment leaks into the Space's test verdict. This is the testing expression of hermeticity: if `space/` accidentally depended on the package, the isolated command would fail immediately.

| Suite | Directory | Environment | Python | What it protects |
|---|---|---|---|---|
| Package tests | `tests/` | repo venv via `uv run pytest` | 3.12+ | package modules, one test file per module |
| Space tests | `space_tests/` | `uv run --isolated --no-project --python 3.13 --with-requirements space/requirements.txt --with gradio[oauth]==6.30.0` | 3.13 | Space modules under the packages HF actually installs |
| Shared invariant | both | — | — | identical reference scores for the duplicated scorer |

> [!TIP]
> The package's pytest config sets `pythonpath = ["space", "scripts"]`, so the *package* test session can import Space modules and scripts directly — the cross-checks that verify `DATA_REVISION` matches `space/versions.yaml` rely on this. The asymmetry is telling: the package may reach into `space/` for verification, but `space/` may never reach into the package at runtime.

Sources: [AGENTS.md](AGENTS.md#L5-L20), [pyproject.toml](pyproject.toml#L51-L54), [CONTRIBUTING.md](CONTRIBUTING.md#L24-L37), [CONTRIBUTING.md](CONTRIBUTING.md#L147-L149)

## Summary: The Split as a Contract

The code split reduces to three enforceable rules. First, **channel separation**: the package ships from `src/primomics` to PyPI; the Space ships from `space/` to the Hub, folder-only. Second, **hermeticity**: the Space imports only siblings and `space/requirements.txt`, making it buildable by Hugging Face without the repository. Third, **synchronized duplication**: the scorer exists twice, changes land in both trees in one PR, and both test suites assert the same reference scores — with board-version pinning (`versions.yaml`, `DATA_REVISION`) sealing the data side. What remains between the trees is a single narrow interface, the `/submit` API, and everything else is reconciled by versioning and CI.

Sources: [AGENTS.md](AGENTS.md#L48-L56), [CONTRIBUTING.md](CONTRIBUTING.md#L67-L82), [CONTRIBUTING.md](CONTRIBUTING.md#L185-L210), [src/primomics/submit.py](src/primomics/submit.py#L1-L71)

## Where to Go Next

To see how the duplicated scorer is kept numerically identical, continue with [Code Parity Between Package and Space](25-code-parity-between-package-and-space); for how both suites are organized, see [Testing Strategy for Package and Space](24-testing-strategy-for-package-and-space). The Space-side runtime details continue in [Gradio App Architecture](19-gradio-app-architecture) and [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning), while the package-side pinning mechanism is detailed in [Lockfiles, Hashes, and Pinned Revisions](16-lockfiles-hashes-and-pinned-revisions).