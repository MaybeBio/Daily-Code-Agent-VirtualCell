

This page explains how the `primo` CLI discovers, selects, and downloads the PRIMO benchmark data from the Hugging Face Hub, and how a local copy is made traceable and fresh. The entire mechanism lives in one module — `src/primomics/data.py` — wired to the command line in `src/primomics/cli.py`. Two ideas anchor the design: **the manifest** (`datasets.yaml`) is the single source of truth for what a dataset is, and **the lock file** (`primo-lock.json`) is the receipt proving what your local copy actually contains. Everything a local score computes — labels, sample lists, coverage checks — reads through these two artifacts rather than through ad-hoc paths.

## One Data Repo, One Pinned Commit

All public benchmark data lives in the dataset repository `PRIMOmics/primo` on the Hugging Face Hub. The package pins it to a specific commit: `DATA_REVISION = "4b5aaaf9225bfaec61565c8c17232652845bb07f"`, with `REPO_TYPE = "dataset"` declaring the repo kind. When you run `primo download`, this exact commit — not `main` — is what a local score reads, so your machine sees the same files as the leaderboard does. A test enforces this discipline: `test_the_data_commit_is_the_one_the_board_reads` asserts that `data.DATA_REVISION` equals the `data` commit of the current board version defined in `space/versions.py`, keeping a release of the package and a release of the leaderboard in lockstep.

```python
DATA_REPO = "PRIMOmics/primo"
DATA_REVISION = "4b5aaaf9225bfaec61565c8c17232652845bb07f"
REPO_TYPE = "dataset"
DATASETS_MANIFEST = "datasets.yaml"
```

Maintainers can override the pin with `--revision main` to preview the newest data; the default remains the board commit. The data repo is public, so no Hugging Face account is needed for downloads — authentication is only required later when submitting to the Space.

Sources: [data.py](/src/primomics/data.py#L46-L56), [cli.py](/src/primomics/cli.py#L372-L379), [versions.py](/space/versions.py#L1-L12), [test_data.py](/tests/test_data.py#L46-L47), [README.md](/README.md#L99-L103)

## The Manifest: datasets.yaml

The manifest is a single YAML file at the repo root listing one entry per dataset. Loading it is strict: `load_manifest` requires a non-empty `datasets` key and raises `EvaluatorError` on an empty manifest, treating a broken manifest as a defect on the benchmark's side rather than the user's. A local copy is read with `local_manifest`, which refuses to proceed with `SubmissionError("no data in {data_dir}: run primo download first")` when the folder was never filled — a deliberately actionable message that appears again wherever downstream code needs data.

| Field | Role | Where it is consumed |
|---|---|---|
| `id` | Dataset identifier, e.g. `d047` | Selection, submission checks, lock lookups (compared via `norm_id`) |
| `modality` | `bulk RNA` or `Single Cell RNA` (manifest spelling) | `select_datasets` filters, via the `MODALITIES` mapping |
| `path` | Repo-relative path of the dataset's `expression.h5ad` | Download patterns, sample reading, lock keys |
| `observation_level` | `"cell"` for single-cell datasets (rows are cells, not samples) | `sample_ids` picks sample IDs from `obs` instead of `obs_names` |
| `sample_id_column` | Alternative `obs` column holding sample IDs (defaults to `sample_id`) | `sample_ids` |
| `input_normalization` | Scale of `X` when it is not raw counts | Documented for embedding authors |
| `n_samples` | Sample count, shown in the download report | `primo download` log output |

Note the vocabulary split: the CLI speaks `bulk-rna` / `single-cell-rna`, while the manifest speaks `bulk RNA` / `Single Cell RNA`. The `MODALITIES` mapping in `evaluate.py` translates between them, and `_modality_label` raises `SubmissionError` for any unknown CLI modality before the Hub is ever contacted.

Sources: [data.py](/src/primomics/data.py#L85-L109), [data.py](/src/primomics/data.py#L301-L310), [evaluate.py](/src/primomics/evaluate.py#L55), [cli.py](/src/primomics/cli.py#L96-L114), [README.md](/README.md#L105-L128), [test_data.py](/tests/test_data.py#L219-L224)

## Anatomy of `primo download`

The `download` function is a seven-step pipeline with two safety properties worth internalizing: the manifest is fetched into a **scratch directory** so a failed selection check leaves the data folder untouched, and every Hub call is wrapped by `_hub_errors`, which converts any unexpected exception into an `EvaluatorError` — a failure attributed to the benchmark, not to the person running the command.

```mermaid
flowchart TD
    A["primo download --modality bulk-rna"] --> B["resolve revision:<br/>api.dataset_info(repo, revision).sha"]
    B --> C["fetch datasets.yaml<br/>into a scratch TemporaryDirectory"]
    C --> D["select_datasets:<br/>modality, then public_only / --datasets"]
    D --> E["list repo tree at revision,<br/>filter with allow_patterns"]
    E --> F{"Hub covers every<br/>selected manifest path?"}
    F -->|no| G["EvaluatorError:<br/>manifest lists files missing on the Hub"]
    F -->|yes| H["snapshot_download into data_dir"]
    H --> I["merge per-file hashes<br/>into primo-lock.json"]
    I --> J["return Download result:<br/>labelled / unlabelled tasks, n_bytes"]
```

Step by step: the revision string is resolved to a concrete commit SHA via `dataset_info`; the manifest is read from the scratch copy; `select_datasets` narrows the entries; the file plan becomes a list of allow-patterns — `datasets.yaml`, the card files (`README.md`, `ATTRIBUTION.md`), `"{folder}/*"` for each selected dataset's folder, and `"public_tasks/{task_id}/*"` for each task on those datasets. Before downloading anything, `_check_hub_covers` verifies the Hub tree actually contains every selected dataset's `path`; a mismatch raises `EvaluatorError` and — because the scratch staging happened first — aborts with an empty data folder. Only then does `snapshot_download` stream the matching files into `data_dir`, the lock is updated, and the result reports which tasks have labels on the Hub (`labelled`) and which do not (`unlabelled`, logged as a warning, never a failure).

Sources: [data.py](/src/primomics/data.py#L228-L298), [data.py](/src/primomics/data.py#L72-L82), [data.py](/src/primomics/data.py#L196-L210), [cli.py](/src/primomics/cli.py#L116-L126), [test_data.py](/tests/test_data.py#L97-L101), [test_data.py](/tests/test_data.py#L210-L216)

## The Local Data Folder

The result is a mirrored slice of the Hub at the pinned commit. `primo download` fills `primo-data/` by default (overridable with `--data-dir`, which every subcommand accepts). The layout, as verified by the download test:

```text
primo-data/
├── datasets.yaml          # the manifest, always fetched
├── README.md              # dataset card
├── ATTRIBUTION.md         # dataset card
├── primo-lock.json        # commit + hash of every downloaded file
├── d901/
│   ├── expression.h5ad    # one AnnData file per dataset
│   └── LICENCE.md
└── public_tasks/
    └── t901/
        └── labels.csv     # labels of public task t901
```

Because the pattern plan is derived from the *selected* manifest entries, `--public-only` and `--datasets` genuinely shrink what lands on disk — the tests confirm that excluding a dataset leaves its folder absent entirely, and that narrowing to a dataset with no public tasks produces no `public_tasks/` directory at all. Dataset cards are always fetched regardless of selection, since they document every dataset a user might select next.

Sources: [data.py](/src/primomics/data.py#L49-L55), [data.py](/src/primomics/data.py#L269-L274), [cli.py](/src/primomics/cli.py#L342-L348), [test_data.py](/tests/test_data.py#L26-L44), [test_data.py](/tests/test_data.py#L75-L89)

## The Lock File: primo-lock.json

The lock file is the reproducibility contract. After each successful download, `_update_lock` merges one entry per downloaded file into `primo-lock.json`, keyed by repo path:

```json
{
  "repo": "PRIMOmics/primo",
  "files": {
    "d901/expression.h5ad": {
      "revision": "4b5aaaf9...",
      "hash": "sha256-of-lfs-pointer"
    }
  }
}
```

The hash comes from `_file_hash`: for large files stored via Git LFS it is the LFS `sha256`; for small files it is the git blob ID. Three behaviors make the lock trustworthy. First, **merging**: a second download for another modality adds its entries without clobbering the first modality's, so per-file revisions can legitimately differ across a folder. Second, **the empty-lock convention**: `read_lock` returns `{}` when no download has happened, rather than erroring — the absence of proof is recorded as exactly that. Third, **damage detection**: an unparsable lock raises `SubmissionError` with the repair instruction baked in ("delete it, then run `primo download` again"), so a corrupted receipt cannot silently pass as valid provenance.

The lock flows into two consumers. `locked_files` extracts the entries covering the manifest, the scored datasets, and their task folders; the CLI embeds them in the `data` block of `results.json`, so every local evaluation report carries byte-level provenance of the files it read. And as the next section shows, the lock is also the freshness gate on submission.

Sources: [data.py](/src/primomics/data.py#L152-L177), [data.py](/src/primomics/data.py#L406-L419), [cli.py](/src/primomics/cli.py#L210-L213), [test_data.py](/tests/test_data.py#L131-L153), [test_data.py](/tests/test_data.py#L160-L164)

## Public Task Labels and the Registry

Which tasks have downloadable labels is decided by two files with distinct roles. `public_tasks.yaml` ships *inside the package* (resolved via `Path(__file__).with_name(...)`), and `load_tasks_registry` parses it, rejecting empty registries and duplicate task IDs as `EvaluatorError` — a registry defect is a package bug. Each entry declares a task's `task_id`, `dataset_id`, `modality`, category, therapeutic area, `task_type` (`regression`, `classification`, or `perturbation`), and its `metric`; perturbation tasks add `pairing: paired` and `n_top_de_genes`. The current registry covers 19 public tasks (`t010`–`t069`) across both modalities.

Label *files* live on the Hub under `public_tasks/{task_id}/`. Per `_task_files`, every task needs `labels.csv`, and a perturbation task additionally needs `targets.npz` (the hidden response matrix and its gene IDs). A task counts as labelled only when *all* of its files are present in the Hub tree — the `_labelled_tasks` comprehension checks `paths.issuperset(...)` — so a task with labels but missing targets is reported in `unlabelled` with a warning, not scored. Locally, `labelled_tasks` applies the same existence test against `data_dir`, and `local_fetchers` returns two closures that read `labels.csv` and `targets.npz` from the task folder; these closures are exactly the `fetch_labels` / `fetch_targets` callables that the scoring engine accepts, which is how the module stays ignorant of *where* data lives.

> [!TIP]
> The `Download` result dataclass is the download's full report card: `revision` (the resolved SHA), `datasets` (the selected manifest entries), `labelled` (dataset → task-ID list), `unlabelled`, and `n_bytes` (sum of matched file sizes, rendered as MB/GB in the CLI log). Downstream code never re-derives this from the filesystem — it consumes the struct.

Sources: [data.py](/src/primomics/data.py#L61-L69), [data.py](/src/primomics/data.py#L205-L225), [data.py](/src/primomics/data.py#L287-L298), [data.py](/src/primomics/data.py#L381-L403), [tasks.py](/src/primomics/tasks.py#L12-L26), [public_tasks.yaml](/src/primomics/public_tasks.yaml#L93-L101), [cli.py](/src/primomics/cli.py#L255-L272), [test_data.py](/tests/test_data.py#L174-L185)

## Selecting Datasets from the CLI

`select_datasets` applies a filter chain in manifest order: modality first, then an optional public-task filter, then an optional explicit ID list. Each stage fails loudly and specifically:

| CLI surface | Behavior | Failure mode |
|---|---|---|
| `--modality bulk-rna` (required) | Keeps manifest entries matching the modality label | `EvaluatorError` if the manifest has no such modality |
| `--public-only` | Keeps only datasets carrying a public task | `SubmissionError` if none of the modality's datasets has one |
| `--datasets d047,d053` | Narrows to these IDs (normalized via `norm_id`) | `SubmissionError` for unknown IDs, empty input, or IDs outside the modality |

The distinction between the two error types is deliberate: a modality absent from the manifest means the data repo is broken (`EvaluatorError`), while a mistyped or off-modality dataset ID means the user's input is wrong (`SubmissionError`). All comparisons run through `norm_id`, so `d047` and `D047` cannot diverge.

```bash
# everything of one modality
uv run primo download --modality bulk-rna

# just the datasets that carry public labels
uv run primo download --modality single-cell-rna --public-only

# an explicit slice, into a custom folder
uv run primo download --modality bulk-rna --datasets d005,d011 --data-dir ./scratch-data
```

Sources: [data.py](/src/primomics/data.py#L112-L144), [cli.py](/src/primomics/cli.py#L357-L381), [test_data.py](/tests/test_data.py#L92-L128)

## Freshness Enforcement on Submit

A local folder can go stale: the benchmark may push corrected data to the Hub between your download and your submission. `changed_datasets` closes that gap. It reads the local lock, queries the Hub tree at the pinned revision, compares per-file hashes, and returns the dataset IDs whose `expression.h5ad` differs — with a conservative rule: **a dataset missing from the lock counts as changed**, because absence of proof is not proof of sameness.

The `primo submit` command calls this for every dataset present in the submission file and refuses to send anything when the list is non-empty, telling the user exactly what to do: re-run `primo download`, then re-embed those datasets. This is the mechanism that guarantees the leaderboard never scores embeddings computed against superseded data.

Sources: [data.py](/src/primomics/data.py#L422-L441), [cli.py](/src/primomics/cli.py#L303-L309)

## Error Contract: Who Owns Each Failure

Download failures are partitioned by *who must fix them*, which maps directly onto exit codes. The `_hub_errors` context manager is the load-bearing piece: any exception crossing a Hub call that is not already a domain error becomes `EvaluatorError("could not read PRIMOmics/primo on the Hub: ...")` — so a transient network outage reports as exit code 2 ("error on our side") rather than being misread as the user's fault or, worse, silently swallowing a dataset's coverage.

| Situation | Exception | Exit code | Rationale |
|---|---|---|---|
| Unwritable or read-only `--data-dir` | `SubmissionError` | 1 | User must fix permissions |
| Unknown dataset ID / empty `--datasets` | `SubmissionError` | 1 | User's input |
| Modality missing from the manifest | `EvaluatorError` | 2 | Data repo defect |
| `datasets.yaml` has no datasets | `EvaluatorError` | 2 | Data repo defect |
| Selected file absent from the Hub tree | `EvaluatorError` | 2 | Data repo defect |
| Any Hub call fails (offline, hiccup) | `EvaluatorError` | 2 | Not the user's fault |
| Damaged `primo-lock.json` | `SubmissionError` | 1 | User repairs the folder |

Once data is local, the same module doubles as the verifier: `check_submission` produces one verdict per dataset (`ok` or a precise defect such as `3/10 samples missing` or `contains NaN or inf values`), reading expected sample IDs from the downloaded `expression.h5ad` files through `sample_ids`, which handles both bulk datasets (rows are samples) and cell-level datasets (samples come from an `obs` column). The submission-side details of that check belong to [Submission Format and Validation Checks](17-submission-format-and-validation-checks); the takeaway here is that the manifest, the lock, and the h5ad files are the entire truth surface for it.

Sources: [data.py](/src/primomics/data.py#L72-L82), [data.py](/src/primomics/data.py#L243-L249), [data.py](/src/primomics/data.py#L313-L373), [errors.py](/src/primomics/errors.py#L4-L14), [cli.py](/src/primomics/cli.py#L467-L484), [test_data.py](/tests/test_data.py#L188-L216)

## The Complete Picture

```mermaid
flowchart LR
    subgraph Hub["Hub: PRIMOmics/primo @ pinned revision"]
        M["datasets.yaml"]
        D["dXXX/expression.h5ad"]
        L["public_tasks/tXXX/labels.csv"]
        T["public_tasks/tXXX/targets.npz"]
    end
    subgraph Local["primo-data/"]
        LM["datasets.yaml"]
        LD["dXXX/expression.h5ad"]
        LL["public_tasks/..."]
        LOCK["primo-lock.json"]
    end
    M -->|"snapshot_download"| LM
    D -->|"snapshot_download"| LD
    L -->|"snapshot_download"| LL
    T -->|"snapshot_download"| LL
    LOCK -->|"locked_files → results.json"| R["per-score provenance"]
    LOCK -->|"changed_datasets"| S["submit freshness gate"]
    LM -->|"select / check"| V["dataset verdicts"]
    LD -->|"sample_ids"| V
```

Every arrow terminates in something a developer can inspect: the download report on stdout, `primo-lock.json` on disk, and the `data` block of `results.json`. That inspectability is the point of the whole design — the manifest says what *should* be there, the Hub is fetched at a pinned commit so the leaderboard and your laptop agree, and the lock proves what *is* there.

Sources: [data.py](/src/primomics/data.py#L1-L10), [cli.py](/src/primomics/cli.py#L189-L223)

## Where to Go Next

The natural continuation of this page follows the data's lifecycle. To understand why the pinned revision exists and how board versions gate score changes, read [Lockfiles, Hashes, and Pinned Revisions](16-lockfiles-hashes-and-pinned-revisions) and [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning). To see what happens to your embeddings *after* the download — validation verdicts, the frozen probe protocol, and local scoring — continue with [Submission Format and Validation Checks](17-submission-format-and-validation-checks) and [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol). If you want the hands-on version of everything above, [Quick Start](2-quick-start) and [Local Scoring of Public Tasks](4-local-scoring-of-public-tasks) walk the same commands end to end, and [Error Taxonomy and Exit Codes](23-error-taxonomy-and-exit-codes) formalizes the error contract summarized in the table above.
