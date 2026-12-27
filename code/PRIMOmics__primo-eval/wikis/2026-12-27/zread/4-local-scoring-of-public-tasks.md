

`primo evaluate` is the offline half of the PRIMO benchmark: it validates your embedding file against the data you downloaded, then scores the **public tasks** — the subset whose labels ship on the Hugging Face Hub — using exactly the same fixed-probe protocol the leaderboard runs. The private tasks stay unscored locally; your file is simply marked *validated* for them, and the leaderboard will score them later. This page walks a beginner through the download → evaluate → read-results loop, explains what the command checks, and shows how every number in `results.json` is produced.

![PRIMO benchmark social preview](https://github.com/PRIMOmics/primo-eval/blob/main/space/assets/primo-social-preview.png?raw=true)

Sources: [README.md](README.md#L186-L209), [cli.py](src/primomics/cli.py#L1-L11)

## Why Score Locally First?

Scoring locally is optional, needs no Hugging Face account, and buys you three things. First, it **finds format errors before submission**: when a check fails, the command prints what to fix and exits with code 1, so you never waste a leaderboard submission on a broken file. Second, it gives you **real numbers** on the public tasks — a preview of where your model stands, since the local run uses the same protocol as the Space. Third, it produces a **traceable artifact**: `results.json` records the `primomics` version, the sha256 of your submission file, and the hashes of every data file that was used, so any score can be traced back to the exact inputs.

One caveat to set expectations: a local AUROC can differ from the leaderboard by a few thousandths, because two computers do not round floating-point numbers in exactly the same way.

Sources: [README.md](README.md#L203-L208), [cli.py](src/primomics/cli.py#L189-L223)

## The Workflow at a Glance

Local scoring sits between two steps you already know from the catalog: embedding (done in your own repo, [Embedding Model Outputs into Submissions](3-embedding-model-outputs-into-submissions)) and submission ([Submitting Embeddings to the Leaderboard](5-submitting-embeddings-to-the-leaderboard)). The `primo` CLI runs in the clone of this repo, reads the data from `primo-data/`, and writes scores to your terminal and, optionally, a JSON report:

```mermaid
flowchart TD
    A["primo download<br/>(datasets + public task labels)"] --> B["Your model embeds samples<br/>(your repo, your environment)"]
    B --> C["submission.parquet<br/>dataset_id · sample_id · embedding columns"]
    C --> D["primo evaluate --modality bulk-rna"]
    D --> E{"check_submission:<br/>one verdict per dataset"}
    E -- "verdict ≠ ok" --> F["exit code 1<br/>fix the file, run again"]
    E -- "all ok" --> G["score_all: every public task<br/>with the fixed probe"]
    H["public_tasks.yaml<br/>(task registry)"] --> G
    I["primo-data/public_tasks/<br/>(labels.csv, targets.npz)"] --> G
    G --> J["Console: per-task scores,<br/>category means, coverage"]
    G --> K["-o results.json<br/>(scores + hashes + version)"]
```

Only four modules of `src/primomics/` matter for this page:

```text
src/primomics/
├── cli.py             # the `primo evaluate` command and results.json report
├── data.py            # verdict checks, local label/target fetchers, lockfile hashes
├── tasks.py           # loads public_tasks.yaml (shipped with the package)
├── evaluate.py        # score_all: probe protocol, repeats, roll-up
├── probe.py           # the fixed ridge / logistic probe
├── metrics.py         # AUROC, Pearson, Spearman registry
└── public_tasks.yaml  # the 20 public task specs
```

Sources: [README.md](README.md#L25-L41), [cli.py](src/primomics/cli.py#L245-L280), [evaluate.py](src/primomics/evaluate.py#L752-L826)

## Step 1 — Download the Data

Everything `primo evaluate` needs must already be on disk, because evaluation never touches the network. `primo download` fetches one modality's datasets from the `PRIMOmics/primo` Hub dataset **at a pinned commit** (`DATA_REVISION`), so a local score reads the same files the leaderboard scores. Into `primo-data/` it places: the `datasets.yaml` manifest, one `expression.h5ad` per dataset, the public task labels under `public_tasks/`, and `primo-lock.json`, which records a sha256 for every downloaded file.

```bash
uv run primo download --modality bulk-rna
```

Two narrowing flags help you download less: `--public-only` fetches only datasets that carry a public task, and `--datasets d005,d011` fetches specific ids. Note the trade-off for later: a leaderboard board ranks only models that cover **all** its tasks, so if you plan to submit, download and embed every dataset of the modality, not just the public ones.

Sources: [data.py](src/primomics/data.py#L1-L10), [data.py](src/primomics/data.py#L46-L56), [data.py](src/primomics/data.py#L243-L298), [README.md](README.md#L91-L114)

## Step 2 — Run the Evaluation

From the clone, point the command at your embedding file and the modality you embedded:

```bash
uv run primo evaluate ../my-model/submission.parquet --modality bulk-rna \
  -o ../my-model/results.json
```

Under the hood, `_evaluate` runs a fixed sequence: it first validates the output path, then asks `data.py` to check every dataset in your file against the local download, filters the task registry down to the public tasks of that modality, determines which of those tasks actually have labels on disk, and hands everything to `score_all`. After scoring, it prints a per-task table and — if you passed `-o` — writes `results.json`.

> [!TIP]
> Every `primo` subcommand accepts the same `--data-dir` option (default `primo-data/`). If you ever download into a custom folder, pass the identical `--data-dir` to `download`, `evaluate`, and `submit` — mixing folders is the most common cause of "not downloaded" verdicts.

Sources: [cli.py](src/primomics/cli.py#L245-L280), [cli.py](src/primomics/cli.py#L342-L405), [README.md](README.md#L186-L193)

## Command Reference

| Option | Required | Default | What it does |
|---|---|---|---|
| `submission` (positional) | yes | — | Your `.parquet`, `.csv`, `.tsv` or `.npz` embedding file |
| `--modality` | yes | — | `bulk-rna` or `single-cell-rna`; must match the datasets in the file |
| `--representation` | no | `embedding` | `embedding` puts each row on the unit sphere (as for every submission); `gene_space` keeps raw scale, reserved for gene-expression baselines such as HVG |
| `--data-dir` | no | `primo-data/` | Folder filled by `primo download` |
| `-o, --output` | no | — | Path of the JSON report; the command refuses folders, read-only parents, or missing parent directories |

The command logs a one-line verdict per dataset (`Checked N dataset(s): …`), a warning for modality datasets missing from the file, and finally the score table. Exit codes follow a strict taxonomy: **0** success, **1** your input must be fixed (`SubmissionError`), **2** the failure is on the tool's side (`EvaluatorError` or an unexpected error).

Sources: [cli.py](src/primomics/cli.py#L383-L405), [cli.py](src/primomics/cli.py#L1-L11), [cli.py](src/primomics/cli.py#L467-L484)

## What the Command Checks

Validation happens per dataset block, before any scoring. A dataset passes only when **every sample of its local `expression.h5ad` has one finite embedding** — exactly the property scoring needs, since each task aligns labels to embeddings sample by sample. The verdict table:

| Verdict | Meaning | Who must fix it |
|---|---|---|
| `ok` | All samples present and finite | — |
| `unknown dataset id` | The `dataset_id` is not in `datasets.yaml` | You |
| `not a {modality} dataset` | File block belongs to the other modality | You |
| `not downloaded: run primo download` | The dataset is not in `--data-dir` | You |
| `{n}/{N} samples missing, e.g. […]` | Some samples lack an embedding row | You |
| `contains NaN or inf values` | Non-finite numbers in the embedding | You |

Extra sample ids that are not in the dataset are warned about and ignored. If any dataset fails, the whole run stops with exit code 1 before scoring starts; datasets of the modality that are *absent from the file* produce a warning instead, because on submit their tasks count as missing coverage.

Sources: [data.py](src/primomics/data.py#L358-L373), [data.py](src/primomics/data.py#L313-L345), [cli.py](src/primomics/cli.py#L226-L242)

## How Each Task Is Scored

The heart of the run is `score_all`: it loads your file once, normalizes each dataset's block (L2-normalizing rows onto the unit sphere for the default `embedding` representation), and then produces one outcome per task — **scored**, **missing** (no local labels), or **invalid** (a per-task failure with its reason). A bad file can fail the whole run (unknown ids, wrong modality), but a single task that cannot be scored never aborts the others; it is recorded in `invalid` with its reason.

Each scoreable task then goes through `score_task`, which picks the protocol the task's own `labels.csv` prescribes:

```mermaid
flowchart TD
    A["score_task"] --> B{"task_type?"}
    B -- "perturbation" --> C["Decode hidden response matrix:<br/>ridge over top-DE genes,<br/>centered Spearman"]
    B -- "classification / regression" --> D{"labels.csv layout?"}
    D -- "split column" --> E["Transfer split:<br/>fit on train cohort,<br/>predict test cohort"]
    D -- "fold columns" --> F{"Binary AUROC with<br/>< 30 subjects?"}
    F -- yes --> G["Leave-pair-out:<br/>hold out each subject pair"]
    F -- no --> H["Repeated CV:<br/>one mean fold metric per repeat"]
```

Whatever the protocol, the **probe is fixed and identical for every model**: features are standardized, then a ridge (regression) or a logistic regression (classification) is fitted, with the penalty chosen by an inner cross-validation that is *grouped by subject*, so samples from one patient never sit on both sides of an inner split. Regression uses a spectral ridge-alpha search over 25 alphas; classification searches 13 `C` values with `roc_auc` scoring. Repeats and folds run in parallel worker processes capped at ten, each inner fit single-threaded — expect `primo evaluate` to use several cores.

| Protocol | Trigger | Output metric |
|---|---|---|
| Repeated CV | Labels carry `fold` / `fold_1…fold_N` columns | Mean of per-fold AUROC or Pearson, one score per repeat (its spread shows as `sd`) |
| Transfer split | Labels carry a `split` column (`train`/`test`) | One metric on the test cohort, no pooling |
| Leave-pair-out | AUROC task, exactly 2 classes, < 30 subjects, one label per subject | Fraction of positive–negative sample pairs ranked correctly |
| Perturbation decoding | `task_type: perturbation` | Mean per-fold `centered_spearman` on top-600 DE genes, test features z-clipped to ±20 |

The protocols are deliberately frozen in the labels: your model never influences the splits, only the embeddings it feeds into the probe. The methodology pages cover each protocol in depth: [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol), [Cross-Validation Folds and Transfer Splits](9-cross-validation-folds-and-transfer-splits), [Leave-Pair-Out Evaluation for Small Cohorts](10-leave-pair-out-evaluation-for-small-cohorts), and [Perturbation Response Decoding](11-perturbation-response-decoding).

> [!TIP]
> Do not pass `--representation gene_space` for a learned model: it skips the unit-sphere normalization the leaderboard applies to every submission. It exists solely to reproduce gene-space baselines like HVG-1200-genes, whose embedding *is* the (normalized) expression itself.

Sources: [evaluate.py](src/primomics/evaluate.py#L1-L8), [evaluate.py](src/primomics/evaluate.py#L602-L664), [evaluate.py](src/primomics/evaluate.py#L798-L826), [evaluate.py](src/primomics/evaluate.py#L330-L341), [evaluate.py](src/primomics/evaluate.py#L452-L484), [probe.py](src/primomics/probe.py#L1-L7), [probe.py](src/primomics/probe.py#L74-L91), [evaluate.py](src/primomics/evaluate.py#L61-L66)

## The Public Task Set

The task specs ship inside the package in `public_tasks.yaml`; `load_tasks_registry` reads it and rejects duplicate ids. Currently it defines **20 public tasks** — 16 on bulk RNA and 4 on single-cell RNA — spanning five categories and three metrics. Each entry binds a `task_id` to a `dataset_id`, a modality, a category, a therapeutic area, a task type, and its metric; the two perturbation tasks add `pairing: paired` and `n_top_de_genes: 600`.

| Task type | Count | Metric | Categories covered |
|---|---|---|---|
| Regression | 7 | `pearson` | clinical_scores |
| Classification | 11 | `auroc` | treatment_outcome, prognosis, endotype |
| Perturbation | 2 | `centered_spearman` | perturbation_prediction |

Only the tasks of your chosen modality are scored. For example, `--modality bulk-rna` scores the 16 bulk tasks; the remaining datasets in your file are validated but their tasks belong to the leaderboard. Metric definitions and their edge-case behavior live in `metrics.py` — the registry is shared by `score_task` and the leaderboard so both always agree — and are documented in [Metric Reference: AUROC, Pearson, Spearman](12-metric-reference-auroc-pearson-spearman).

Sources: [public_tasks.yaml](src/primomics/public_tasks.yaml#L1-L146), [tasks.py](src/primomics/tasks.py#L1-L27), [metrics.py](src/primomics/metrics.py#L1-L12), [cli.py](src/primomics/cli.py#L129-L137)

## Reading the Results

With `-o results.json`, the report captures everything needed to reproduce or audit the run: package version, modality, representation, submission file name and sha256, the data repo and **hashes of the locked data files actually used**, per-dataset check verdicts, and the scores. The console mirrors the important parts: a header line (`Scored X of Y labelled public task(s)`), one row per scored task, category means, the reasons for anything not scored, and the list of datasets that were validated for the leaderboard.

| `results.json` field | Content |
|---|---|
| `primomics_version`, `modality`, `representation` | The exact software and settings used |
| `submission.file`, `submission.sha256` | Identity of the scored embedding file |
| `data.repo`, `data.files` | `PRIMOmics/primo` plus per-file hashes from `primo-lock.json` |
| `checks` | One verdict per dataset in the file |
| `per_task` | `{task_id, dataset_id, category, metric, score, n_samples, repeat_scores}` |
| `categories` | Per-category mean score, its metric, and task count |
| `coverage`, `n_scored`, `n_total`, `full_coverage` | How much of the public task set was scored |
| `invalid` | Tasks that could not be scored, each with a `reason` |
| `missing`, `unlabelled` | Datasets absent from the file; registry tasks without local labels |

Two reading notes for beginners: `repeat_scores` lets you see the spread across CV repeats (the console `sd` column is their standard deviation, shown only when there are two or more), and `invalid` entries are your actionable to-do list — each reason is written to tell you what to change, for example `12/200 labelled samples missing from submission` or `degenerate score (constant predictions)`.

Sources: [cli.py](src/primomics/cli.py#L153-L186), [cli.py](src/primomics/cli.py#L189-L223), [evaluate.py](src/primomics/evaluate.py#L829-L853), [evaluate.py](src/primomics/evaluate.py#L71-L79)

## Troubleshooting

| Symptom | Exit code | Fix |
|---|---|---|
| `fix these datasets, then run again: ['d005', …]` | 1 | Read the per-dataset verdicts above the error; re-embed or re-download as indicated |
| `no data in primo-data: run primo download first` | 1 | Run `primo download --modality …` before evaluating |
| `unknown dataset_id(s) not in the benchmark: […]` | 1 | Correct the `dataset_id` column against `datasets.yaml` |
| `dataset_id(s) outside the selected modality: […]` | 1 | Split the file, or pass the matching `--modality` |
| `cannot write results.json: …` | 1 | The `-o` path is a folder, read-only, or its parent is missing |
| `no local labels, not scored: ['t0XX']` | 0 (warning) | The task has no labels on the Hub; it is not scoreable locally |
| `error on our side: …` or a traceback | 2 | A tool-side failure — worth reporting to the maintainers |
| Score differs from the leaderboard slightly | 0 | Expected: floating-point rounding differs across machines (a few thousandths) |

The error taxonomy behind exit codes 1 and 2 is expanded in [Error Taxonomy and Exit Codes](23-error-taxonomy-and-exit-codes), and every format check is shared with submission as described in [Submission Format and Validation Checks](17-submission-format-and-validation-checks).

Sources: [cli.py](src/primomics/cli.py#L245-L280), [cli.py](src/primomics/cli.py#L467-L484), [evaluate.py](src/primomics/evaluate.py#L207-L220), [README.md](README.md#L203-L208)

## Reproducing the HVG Baseline

A useful smoke test for your setup: rebuild the leaderboard's `HVG-1200-genes` entry locally and compare. `scripts/baselines.py` writes a submission whose embedding is the expression itself (log2(CPM+1) per bulk sample; the mean of per-cell log2(CP10K+1) over the 1,200 highest-variance genes per dataset). Scoring it with `--representation gene_space` reproduces the leaderboard's handling of this baseline instead of the default unit-sphere normalization:

```bash
uv run python scripts/baselines.py --modality bulk-rna --out-dir baselines
uv run primo evaluate baselines/submission_HVG-1200-genes.parquet \
  --modality bulk-rna --representation gene_space
```

If you downloaded only a subset of datasets, pass the same `--datasets` list to `scripts/baselines.py`. The PCA-based quickstart baseline from the embedding page can be scored the same way with the default representation.

Sources: [README.md](README.md#L257-L273)

## Where to Go Next

You now have validated, scored embeddings and a `results.json` audit trail. The natural continuation of the Get Started track is sending that same file to the leaderboard in [Submitting Embeddings to the Leaderboard](5-submitting-embeddings-to-the-leaderboard) — `primo submit` reruns these checks, verifies your download is still current, and lets the Space score the private tasks too. If a check in this page raised questions about the file itself, revisit [Embedding Model Outputs into Submissions](3-embedding-model-outputs-into-submissions) or the format contract in [Submission Format and Validation Checks](17-submission-format-and-validation-checks). For the math behind the numbers you just read, continue into the Deep Dive track: [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol) → [Cross-Validation Folds and Transfer Splits](9-cross-validation-folds-and-transfer-splits) → [Leave-Pair-Out Evaluation for Small Cohorts](10-leave-pair-out-evaluation-for-small-cohorts) → [Perturbation Response Decoding](11-perturbation-response-decoding), then [Metric Reference: AUROC, Pearson, Spearman](12-metric-reference-auroc-pearson-spearman), and for the traceability of `data.files`, [Lockfiles, Hashes, and Pinned Revisions](16-lockfiles-hashes-and-pinned-revisions).