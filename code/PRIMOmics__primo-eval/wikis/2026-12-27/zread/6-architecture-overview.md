

PRIMO (`primo-eval`) is a benchmark that measures how well omics foundation-model embeddings solve real drug-development tasks — treatment outcome, clinical scores, prognosis, endotype and perturbation response. A submitter embeds each dataset sample with their model; a **fixed probe**, identical for every model, predicts each task's target from those embeddings, so the score measures the embedding and nothing else. This page maps the repository's architecture: the two deployables, the modules inside each, how data flows from a local embed script to a rendered leaderboard row, and the contracts that hold the whole system reproducible. Deep protocol details (fold design, Elo math, metric definitions) are deliberately deferred to their dedicated pages.

Sources: [README.md](/README.md#L1-L9), [src/primomics/evaluate.py](/src/primomics/evaluate.py#L9-L11)

![PRIMO social preview](https://github.com/PRIMOmics/primo-eval/blob/main/space/assets/primo-social-preview.png?raw=true)

## Two Deployables, One Benchmark

The repo is a **monorepo with two independent runtimes**. `src/primomics/` is the pip-installable Python package `primomics` (published to PyPI), which exposes the `primo` command line declared in `pyproject.toml` as `primo = "primomics.cli:main"`. `space/` is a flat set of Python modules that runs as the public Gradio app on a Hugging Face Space — it imports its siblings by bare module name (`from boards import ...`, `from evaluator import ...`) with no package prefix, because a Space is not an installed package.

Sources: [pyproject.toml](/pyproject.toml#L1-L17), [space/app.py](/space/app.py#L24-L36)

The split follows a hard runtime constraint: the Space module `evaluator.py` imports only `scoring.py`, `versions.py` and the packages listed in `requirements.txt`, so the leaderboard "runs unchanged inside a public Hugging Face Space" — no dependency on the `primomics` package. Conversely, the package never imports Gradio; its only Space-facing dependency is `gradio-client`, used by `primo submit` to call the leaderboard's `/submit` endpoint. Each half is testable on its own, with `tests/` covering the package and `space_tests/` covering the app (pytest reaches the Space code through `pythonpath = ["space", "scripts"]`).

Sources: [space/evaluator.py](/space/evaluator.py#L26-L30), [pyproject.toml](/pyproject.toml#L48-L59), [src/primomics/submit.py](/src/primomics/submit.py#L1-L6)

```text
primo-eval/
├── src/primomics/          # the `primo` package (PyPI): CLI + evaluation harness
│   ├── cli.py              #   download / evaluate / submit commands
│   ├── data.py             #   Hub download, datasets.yaml, primo-lock.json
│   ├── evaluate.py         #   scoring protocol engine (folds, splits, LPO)
│   ├── probe.py            #   the fixed linear probe
│   ├── metrics.py          #   AUROC / Pearson / Spearman
│   ├── boards.py           #   board = modality, area, or task family
│   ├── ranking.py          #   Bradley-Terry Elo
│   ├── submission.py       #   embedding file I/O and validation
│   ├── submit.py           #   gradio_client call to the Space
│   ├── tasks.py            #   task registry reader
│   ├── public_tasks.yaml   #   shipped specs of the public tasks
│   └── errors.py           #   SubmissionError / EvaluatorError
├── space/                  # the leaderboard (Hugging Face Space)
│   ├── app.py              #   Gradio wiring, page state, caching
│   ├── evaluator.py        #   standalone probe + private-label I/O
│   ├── scoring.py          #   predictions -> category means
│   ├── leaderboard.py      #   results -> ranked tables (Elo)
│   ├── boards.py           #   board slices over the task registry
│   ├── results.py          #   results-CSV schema + Hub persistence
│   ├── submit_api.py       #   /submit endpoint, rate limits
│   ├── render.py           #   pure HTML builders styled by primo.css
│   ├── versions.py/.yaml   #   board versions and pinned Hub commits
│   └── families.yaml, baselines.yaml   # presentation curation
├── scripts/baselines.py    # HVG-1200-genes reference submission builder
├── tests/                  # package tests
└── space_tests/            # Space tests
```

| Dimension | `src/primomics` (package) | `space/` (leaderboard) |
|---|---|---|
| Distributed as | PyPI package + GitHub release (`uv sync` / `pip install primomics`) | Files running in the HF Space |
| Entry point | `primo` CLI: `download`, `evaluate`, `submit` | Gradio UI + `/submit` endpoint |
| Label access | Public task labels only (shipped in the data repo) | Public labels + private `labels.csv` + hidden `targets.npz` |
| Imports the other side | Only `gradio-client` (HTTP call) | Nothing — deliberately self-contained |
| Scoring scope | Public tasks, locally | Every task, server-side |

Sources: [README.md](/README.md#L9-L13), [space/evaluator.py](/space/evaluator.py#L26-L30), [space/evaluator.py](/space/evaluator.py#L1-L9)

## End-to-End Data Flow

The following diagram traces one submission from the submitter's machine to a ranked leaderboard row. Prerequisites for reading it: a **board version** is a pinned set of Hub commits (defined below), the **data repo** `PRIMOmics/primo` holds public datasets and public labels, and the **results repo** `PRIMOmics/primo-results` holds the leaderboard's persisted CSVs. Solid arrows are data movement; the dashed arrow is a read.

```mermaid
flowchart TB
    subgraph submitter["Submitter's machine"]
        EMBED["my-model/ — embed datasets"] --> CLI["primo CLI"]
    end
    CLI -->|"download datasets + public labels"| DATA["Hub: PRIMOmics/primo (public data repo)"]
    CLI -->|"primo evaluate — score public tasks locally"| CLI
    CLI -->|"primo submit — POST embeddings via /submit"| SPACE
    subgraph space_layer["Hugging Face Space"]
        API["submit_api.py — /submit, rate limits"] --> EVAL["evaluator.py — fixed probe on every task"]
        EVAL --> SCORE["scoring.py — category means"]
        SCORE --> LB["leaderboard.py — Elo ranking"]
    end
    EVAL -->|"read private labels + HVG reference at pinned commits"| LABELS["Hub: primo-labels / primo-results"]
    LB -->|"append rows (optimistic concurrency)"| RESULTS["Hub: task_results.csv + submissions.csv"]
    RESULTS -.->|"poll results-file hash"| APP["app.py + render.py — cached pages"]
    VISITOR["Visitor browser"] --> APP
```

Two properties of this flow matter architecturally. First, the local and server paths converge on **the same protocol**: `primo evaluate` scores public tasks "with the leaderboard protocol," and anything it cannot score locally (private tasks) is validated and scored on submit. Second, the Space is a **pull-based cache, not a queue**: on page load it asks the Hub only for the hash of the results file and rebuilds its in-memory pages only when that hash changed.

Sources: [src/primomics/cli.py](/src/primomics/cli.py#L1-L8), [README.md](/README.md#L136-L150), [space/app.py](/space/app.py#L68-L73), [space/results.py](/space/results.py#L1-L6)

## The Package Layer: `primomics` and the `primo` CLI

The CLI is a thin argparse shell over four modules, each with a single concern. `data.py` owns the Hub: it downloads one modality's datasets from `PRIMOmics/primo` at the fixed commit `DATA_REVISION`, writes them under `primo-data/` alongside the public-task labels, and records a sha256 of every file in `primo-lock.json` "so a score can always be traced back to the exact files it was computed on." `submission.py` owns the input format: it reads `.csv`/`.tsv`/`.parquet`/`.npz`, normalizes ids with `norm_id` so integer and string spellings of `dataset_id`/`sample_id` join, and raises `SubmissionError` for anything malformed.

Sources: [src/primomics/data.py](/src/primomics/data.py#L1-L14), [src/primomics/data.py](/src/primomics/data.py#L28-L47), [src/primomics/submission.py](/src/primomics/submission.py#L1-L13)

The protocol engine is `evaluate.py`: it scores a task "over its frozen CV folds, or over a fixed transfer split," falls back to leave-pair-out for binary tasks with fewer than 30 subjects, and decodes hidden response matrices for perturbation tasks. Crucially, it "never knows where data is stored" — callers pass functions that return labels and responses, which is what allows the Space to reuse the same protocol against private repos. The fixed probe lives in `probe.py`: standardize, then logistic regression (classification) or ridge (regression), with the penalty chosen by an **inner CV grouped by subject**, so one patient never sits on both sides of an inner split. Metrics (`metrics.py`) turn predictions into per-task scores; `boards.py` groups tasks into boards; `ranking.py` fits the Bradley-Terry Elo with the `HVG-1200-genes` baseline held at 1000.

Sources: [src/primomics/evaluate.py](/src/primomics/evaluate.py#L1-L13), [src/primomics/probe.py](/src/primomics/probe.py#L1-L9), [src/primomics/ranking.py](/src/primomics/ranking.py#L1-L7)

| Module | Responsibility | Key contract |
|---|---|---|
| `cli.py` | Argparse commands, logging, exit codes | 0 ok · 1 fix your input · 2 our side failed |
| `data.py` | Hub download, lock file, submission checks | Reads at `DATA_REVISION`, hashes every file |
| `evaluate.py` | Protocol: folds, transfer splits, LPO, perturbation | Storage-agnostic via injected fetchers |
| `probe.py` | Fixed probe + grouped inner-CV penalty selection | Same hyperparameters for every model |
| `metrics.py` | AUROC, Pearson, residual/centered Spearman | One metric per task category |
| `boards.py` | Modality / therapeutic-area / family task sets | Modality is a wall between boards |
| `ranking.py` | Bradley-Terry Elo, latest-slot semantics | Anchor baseline pinned at 1000 |
| `submit.py` | `gradio_client` call to the Space | Named inputs; limits mirrored client-side |

Sources: [src/primomics/cli.py](/src/primomics/cli.py#L1-L8), [src/primomics/evaluate.py](/src/primomics/evaluate.py#L9-L11), [src/primomics/ranking.py](/src/primomics/ranking.py#L37-L41)

## The Space Layer: Pure Cores, Thin Shell

The Space's import graph is deliberately **layered for testability**: the docstrings state the rule repeatedly — `leaderboard.py` is "kept apart from Gradio and from any I/O so it unit-tests without a network," `scoring.py` is "pure numpy / sklearn-metrics — no huggingface, no file I/O," `render.py` builds pages as strings of HTML "so they unit-test without Gradio or a network," and `boards.py` holds "pure functions over registry dicts — no Gradio, no network, no HTML." Only `app.py` fetches, wires Gradio and mutates state; only `evaluator.py` and `results.py` touch the Hub.

Sources: [space/leaderboard.py](/space/leaderboard.py#L1-L6), [space/scoring.py](/space/scoring.py#L14-L17), [space/render.py](/space/render.py#L5-L8), [space/boards.py](/space/boards.py#L48-L52)

Within that discipline, the Space mirrors the package's pipeline with its own data plumbing: `evaluator.py` (the largest module) reads the public `datasets.yaml` plus the **private** `tasks.yaml` registry, per-task `labels.csv` and perturbation `targets.npz` — each read "at the commit that `versions.py` pins for the current board version." `scoring.py` aggregates fold-wise scores into category means, enforcing that a category uses a single native metric, with `sort_key` as "the one place they are averaged" for the board's `Mean` column. `leaderboard.py` then ranks: `ranked_table` lists only models that covered **every** task the Elo anchor scored, "so a partial run cannot win by skipping the hard cohorts," while baselines "rank where their score puts them: pinning one to the bottom would hide a foundation model losing to an information-rich expression baseline."

Sources: [space/evaluator.py](/space/evaluator.py#L19-L26), [space/scoring.py](/space/scoring.py#L4-L13), [space/leaderboard.py](/space/leaderboard.py#L1-L17)

> [!TIP]
> The Space's flat imports (`from boards import ...`) are not sloppiness — they are what lets a Hugging Face Space run a directory of files with no packaging step. That constraint is also why parity with the package (next section) is maintained by discipline and tests, not by a shared import.

Persistence lives in `results.py`, which owns the schema of `task_results.csv` and `submissions.csv` in the results repo. Every row records the board `version` whose harness scored it — "a board shows only the rows of its version" — plus ownership (`hf_username`), a public `institution`, an author-submission flag and a paper link; legacy usernames remain private. Appends are **optimistically concurrent**: a write reads the file at the latest commit, adds rows, and uploads on top of that exact commit; if another write landed in between, the Hub refuses the upload and the append retries, "so two appends that cross never lose a row."

Sources: [space/results.py](/space/results.py#L28-L36), [space/results.py](/space/results.py#L50-L55)

| Space module | Layer | Touches Hub? | Touches Gradio? |
|---|---|---|---|
| `scoring.py` | Pure math | No | No |
| `boards.py` | Pure logic | No | No |
| `leaderboard.py` | Pure logic (tables + Elo) | No | No |
| `render.py` | Pure HTML strings | No | No |
| `versions.py` | Config loader | No | No |
| `results.py` | Schema + persistence | Yes (lazy) | No |
| `evaluator.py` | Probe + private I/O | Yes (lazy) | No |
| `submit_api.py` | HTTP endpoint wrapper | Via `app.py` core | Yes |
| `app.py` | Shell: fetch, cache, wire UI | Yes | Yes |

Sources: [space/leaderboard.py](/space/leaderboard.py#L1-L6), [space/results.py](/space/results.py#L1-L6), [space/app.py](/space/app.py#L24-L36)

## Code Parity by Design

Because the two runtimes cannot share imports, the scoring contract is **duplicated and kept identical by review and tests**. The clearest evidence: `space/scoring.py` and `src/primomics/metrics.py` both implement `compute_auroc` with the same subtle behavior — when a transfer split's test cohort misses a class, "the columns of the absent classes are dropped and the rest renormalized, so the score never reads a column belonging to another class." The Elo constants in `space/leaderboard.py` (`ELO_START = 1000.0`, `ELO_SCALE = 400 / math.log(10)`, `ELO_REGULARIZATION = 0.1`, anchor `HVG-1200-genes`) match `src/primomics/ranking.py` line for line, and both evaluators share protocol constants such as `PERTURBATION_TEST_Z_CLIP = 20.0` and the `fold_` column conventions.

Sources: [space/scoring.py](/space/scoring.py#L27-L43), [src/primomics/metrics.py](/src/primomics/metrics.py#L14-L33), [space/leaderboard.py](/space/leaderboard.py#L44-L48), [src/primomics/ranking.py](/src/primomics/ranking.py#L37-L41)

| Contract | Package side | Space side | What must stay equal |
|---|---|---|---|
| Metrics | `metrics.py` | `scoring.py` | AUROC class-renormalization, Pearson, Spearman definitions |
| Probe + protocol | `evaluate.py` + `probe.py` | `evaluator.py` | Folds, transfer splits, LPO threshold, ridge/logreg grids |
| Ranking | `ranking.py` | `leaderboard.py` | Elo scale, regularization, anchor model |
| Submission I/O | `submission.py` | `evaluator.py` (via `load_submission`) | Format, id normalization, checks |
| Limits | `submit.py` constants | `submit_api.py` constants | 500 MB file, institution/method minimums |

Sources: [src/primomics/evaluate.py](/src/primomics/evaluate.py#L47-L51), [space/evaluator.py](/space/evaluator.py#L77-L81), [space/submit_api.py](/space/submit_api.py#L25-L31), [src/primomics/submit.py](/src/primomics/submit.py#L27-L35)

This parity is why a score from `primo evaluate` on your laptop is meaningful: the README promises that local public-task scoring uses "the leaderboard protocol," and the protocol constants above are the mechanism keeping that promise true across two codebases. The dedicated parity page documents the discipline that maintains it.

Sources: [README.md](/README.md#L142-L150), [space_tests/test_scoring.py](/space_tests/test_scoring.py#L1-L1)

## The Reproducibility Spine: Pins, Locks and Versions

Three mechanisms pin the moving parts. **Board versions**: `space/versions.yaml` lists each version with the commits it reads — `data` from the public repo, `labels` from the private labels repo, `reference` from the results repo (the HVG features) — and `versions.py` loads them, refusing unquoted values like `0.10` that YAML would read as a float. **Package pins**: `src/primomics/data.py` hardcodes `DATA_REVISION`, the data commit "of the board version that this release scores." **Local locks**: `primo download` writes `primo-lock.json`, hashing every fetched file so any score can be traced to its exact inputs.

Sources: [space/versions.py](/space/versions.py#L1-L13), [space/versions.yaml](/space/versions.yaml#L1-L10), [src/primomics/data.py](/src/primomics/data.py#L1-L14), [src/primomics/data.py](/src/primomics/data.py#L41-L47)

> [!TIP]
> Check the cross-references yourself: `DATA_REVISION` in `data.py` is `4b5aaaf9225bfaec61565c8c17232652845bb07f` — byte-for-byte the `data` commit pinned under version `0.1` in `versions.yaml`. The package release and the board version are two views of one pin; opening a new board version means releasing a package whose `DATA_REVISION` matches the new pin, and `scripts/baselines.py --publish` prints exactly the commits to copy into `versions.yaml`.

Sources: [src/primomics/data.py](/src/primomics/data.py#L43-L44), [space/versions.yaml](/space/versions.yaml#L3-L7), [scripts/baselines.py](/scripts/baselines.py#L28-L35)

Presentation-layer curation stays in YAML, kept strictly out of scoring: `baselines.yaml` names submitted entries to tag as Baseline ("it changes how an entry is shown, never how it is scored, ranked or owned"), and `families.yaml` collapses model variants into one entry by keeping the best-scoring variant per modality. Both files are edited by maintainers and take effect when the Space runs a release that holds them — presentation changes never touch the results ledger.

Sources: [space/results.py](/space/results.py#L18-L22), [space/baselines.yaml](/space/baselines.yaml#L1-L8), [space/families.yaml](/space/families.yaml#L1-L11)

## Failure Handling as an Architectural Contract

The two-exception taxonomy in `errors.py` is threaded through every layer, client and server alike: `SubmissionError` ("a submission the evaluator cannot score") belongs to the submitter, `EvaluatorError` ("a failure on our side... a transient Hugging Face hiccup or an evaluator bug") never "silently costs a submitter their coverage." The CLI maps them to exit codes (1 and 2 respectively), and the Space surfaces the same split to visitors: "a bad file tells the submitter exactly what to fix; an evaluator-side failure says 'our side, please retry.'" The `/submit` endpoint applies the same care to identity — it uses the caller's token only for `whoami`, never storing or logging it.

Sources: [src/primomics/errors.py](/src/primomics/errors.py#L1-L15), [src/primomics/cli.py](/src/primomics/cli.py#L5-L8), [space/app.py](/space/app.py#L64-L66), [space/submit_api.py](/space/submit_api.py#L3-L10)

## Operational Tools Around the Core

Three tools complete the architecture without belonging to either runtime. `scripts/baselines.py` builds the `HVG-1200-genes` reference submission (expression reduced to its most variable genes — "a 'linear baseline' is not new model code: it is a choice of EMBEDDING") and publishes the commits for a new board version. `space/rescore.py` migrates a board version forward: it re-scores archived embedding files against the current pins so "nobody has to submit again," with `--dry-run`, checkpointing and all-or-nothing publication. `space/submit_api.py` is the thin HTTP wrapper whose endpoint "reads the caller's Hugging Face token only to learn the account name," enforces `SUBMISSIONS_PER_DAY = 4` per account, and shares one submission queue with the web form so "one submission runs at a time."

Sources: [scripts/baselines.py](/scripts/baselines.py#L1-L17), [space/rescore.py](/space/rescore.py#L1-L14), [space/submit_api.py](/space/submit_api.py#L1-L15)

## Architecture at a Glance

The design reduces to five principles, each observable in the code above: **one protocol, two runtimes** (parity by discipline, enforced by tests); **pure cores, thin shells** (every Space module is unit-testable without network or Gradio except the Hub I/O pair); **pin everything** (versions.yaml pins → package `DATA_REVISION` → `primo-lock.json` hashes); **failures are owned** (SubmissionError vs EvaluatorError, mapped to exit codes and UI messages); and **presentation never affects scores** (baselines/families YAML, baselines ranked in place, one native metric per category). The board is not a view over a single table — each slice (modality, therapeutic area, family) is "a real leaderboard, not a view filter," with coverage judged inside the slice.

Sources: [space/boards.py](/space/boards.py#L5-L11), [space/leaderboard.py](/space/leaderboard.py#L8-L17), [src/primomics/errors.py](/src/primomics/errors.py#L1-L15)

## Where to Go Next

This overview gave you the map; the catalog walks each territory in dependency order. To go deeper on the two runtimes, read [Package and Space Code Split](7-package-and-space-code-split) and [Gradio App Architecture](19-gradio-app-architecture). For the scoring pipeline in order: [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol), [Cross-Validation Folds and Transfer Splits](9-cross-validation-folds-and-transfer-splits), [Leave-Pair-Out Evaluation for Small Cohorts](10-leave-pair-out-evaluation-for-small-cohorts), [Perturbation Response Decoding](11-perturbation-response-decoding), then [Metric Reference: AUROC, Pearson, Spearman](12-metric-reference-auroc-pearson-spearman) and [Bradley-Terry Elo Ranking](13-bradley-terry-elo-ranking). For the reproducibility spine: [Lockfiles, Hashes, and Pinned Revisions](16-lockfiles-hashes-and-pinned-revisions) and [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning). Finally, [Error Taxonomy and Exit Codes](23-error-taxonomy-and-exit-codes), [Submission API and Rate Limits](20-submission-api-and-rate-limits), and [Code Parity Between Package and Space](25-code-parity-between-package-and-space) close the loop on the contracts introduced here.