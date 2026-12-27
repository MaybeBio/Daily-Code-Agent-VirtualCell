

Every score a model earns on the PRIMO leaderboard begins with one artifact: a single embedding file that maps each benchmark sample to one vector. This page explains that file's contract and the layered validation machinery that judges it. The design principle is explicit in the codebase: **failures are split by who caused them** — a `SubmissionError` names something the submitter must fix, while an `EvaluatorError` is logged as the evaluator's own fault and never charged against a submission ([errors.py](src/primomics/errors.py#L3-L15), [evaluator.py](space/evaluator.py#L5-L12)). We walk through the format contract, the two validation stages, the error ownership model, and the metadata gates at the Space boundary, then compare the package and Space implementations that enforce identical rules.

## The Submission File Contract

A submission is **one file covering one modality**, with rows keyed by `dataset_id` + `sample_id` followed by one numeric column per embedding dimension (conventionally `e0`, `e1`, …, though any numeric column names are accepted — only the two ID columns are load-bearing). The shipped example shows the minimal shape: two datasets (`d002`, `d003`), four samples, three dimensions:

```csv
dataset_id,sample_id,e0,e1,e2
d002,SAMPLE_A,0.121,-0.443,0.982
d002,SAMPLE_B,-0.075,0.310,0.044
d003,SAMPLE_C,0.512,0.028,-0.157
d003,SAMPLE_D,-0.301,-0.119,0.663
```

Sources: [example_submission.csv](space/example_submission.csv#L1-L6), [submission.py](src/primomics/submission.py#L11-L17)

Four container formats are accepted, dispatched purely on file extension. The `.npz` route is the most forgiving about key names but the strictest about structure — embeddings must be a 2D array, and object (pickled) arrays are rejected outright via `allow_pickle=False`:

| Extension | Reader | Notes |
|---|---|---|
| `.csv` | `pd.read_csv` | Comma-separated; the documented default |
| `.tsv` / `.txt` | `pd.read_csv(sep="\t")` | Tab-separated |
| `.parquet` / `.pq` | `pd.read_parquet` | Recommended for large embeddings |
| `.npz` | `np.load(allow_pickle=False)` | Dataset-id array from `dataset_ids`/`dataset_id`; sample ids from `sample_ids`/`sample_id`/`ids`; vectors from `embeddings`/`embedding`/`emb`/`X` |

Anything else — including a file saved with `np.save` instead of `np.savez` — raises `SubmissionError: "unsupported submission type"`.
Sources: [submission.py](src/primomics/submission.py#L27-L42), [submission.py](src/primomics/submission.py#L45-L75)

ID joining is deliberately tolerant of spelling drift. `norm_id` strips whitespace and collapses integer-valued floats (`1.0` → `"1"`), so a sample id read from Excel as a float still joins the same id read from a CSV as a string. Column lookup is case-insensitive (`Dataset_ID` works), but the reverse tolerance does not exist for *values*: the same `dataset_id` appearing under multiple spellings is rejected rather than silently split into two blocks. Empty all-NaN columns are dropped quietly during the per-dataset split.

> [!TIP]
> The asymmetry is intentional: **columns are forgiving, values are strict**. Header capitalization and float-vs-string ids are normalized away because they are serialization noise; two spellings of one `dataset_id`, however, would silently fragment coverage, so the loader refuses them.

Sources: [submission.py](src/primomics/submission.py#L20-L24), [submission.py](src/primomics/submission.py#L84-L96)

Modality semantics differ by dataset type. For bulk RNA datasets, each H5AD row (`obs_names`) is one submission sample. For single-cell datasets, H5AD rows are cells and `obs["sample_id"]` maps them to opaque collection samples — you aggregate cells however your model requires, but you must submit **exactly one embedding per unique `sample_id`**; the file schema is unchanged ([submit.md](space/pages/submit.md#L36-L46)).

## Stage 1 — Structural Validation at Load Time

Before any dataset or task is considered, the loader performs purely structural checks that depend only on the file itself. These run identically in `load_submission` → `_split_by_dataset` → `to_embedding_frame`:

```mermaid
flowchart TD
    F["Submission file<br/>.csv / .tsv / .parquet / .npz"] --> EXT{"Extension<br/>recognised?"}
    EXT -- no --> E1["SubmissionError:<br/>unsupported submission type"]
    EXT -- ".npz" --> NPZ{"dataset-id, sample-id<br/>and 2D embedding arrays?"}
    EXT -- "csv/tsv/parquet" --> READ["Read to one flat frame"]
    NPZ -- no --> E2["SubmissionError:<br/>missing arrays / not 2D"]
    NPZ -- yes --> SPLIT
    READ --> SPLIT{"dataset_id<br/>column present?"}
    SPLIT -- no --> E3["SubmissionError:<br/>needs a dataset_id column"]
    SPLIT -- yes --> BLK["Per-dataset blocks<br/>(duplicate spellings rejected)"]
    BLK --> SID{"sample_id<br/>column present?"}
    SID -- no --> E4["SubmissionError:<br/>needs a sample_id column"]
    SID -- yes --> NUM{"All remaining<br/>columns numeric?"}
    NUM -- no --> E5["SubmissionError:<br/>non-numeric embedding columns"]
    NUM -- yes --> DUP{"Duplicate<br/>sample_ids?"}
    DUP -- yes --> E6["SubmissionError:<br/>duplicate sample_ids"]
    DUP -- no --> OK["Float frame indexed by sample_id"]
```

Sources: [submission.py](src/primomics/submission.py#L27-L128), [evaluator.py](space/evaluator.py#L365-L471)

Every failure at this stage is a `SubmissionError`, and each message is written to be actionable — the `.npz` errors enumerate the accepted key aliases and suggest saving ids as text arrays; the duplicate-id error lists the first five offenders. The end product of Stage 1 is a per-dataset dictionary of raw frames, one entry per `dataset_id` in the file ([submission.py](src/primomics/submission.py#L84-L103)).

## Stage 2 — Dataset and Task Alignment Checks

Structural validity is not enough: a file must also *cover* the benchmark. Validation therefore proceeds against ground truth in two scopes. Locally, `check_submission` produces **one verdict per dataset** — `ok` or the exact defect — by comparing the file against the downloaded `expression.h5ad` copies ([data.py](src/primomics/data.py#L350-L364)). A dataset passes only when every sample of the local dataset has one finite embedding, which is precisely what scoring every task on that dataset requires ([data.py](src/primomics/data.py#L350-L356)).

| Verdict from `_check_block` | Trigger | Severity |
|---|---|---|
| `unknown dataset id` | A `dataset_id` absent from the manifest | Blocks that dataset |
| `not a {modality} dataset` | Dataset exists but belongs to the other modality | Blocks that dataset |
| `not downloaded: run primo download` | Dataset valid but no local copy | Blocks that dataset |
| `{n}/{total} samples missing, e.g. [...]` | Labelled samples absent from the file | Blocks that dataset |
| `contains NaN or inf values` | Non-finite entries in expected rows | Blocks that dataset |
| *(warning only)* `{n} sample id(s) not in the dataset and are ignored` | Extra rows beyond the dataset's samples | Tolerated |

Sources: [data.py](src/primomics/data.py#L307-L339), [cli.py](src/primomics/cli.py#L124-L128)

Note the last row: **extra samples are tolerated, missing samples are not**. At scoring time the same asymmetry holds in `_align`, which reorders the embedding matrix into labels order and raises `SubmissionError` listing how many labelled samples are missing (with examples) if coverage is incomplete, then rejects any NaN or inf in the aligned matrix ([evaluate.py](src/primomics/evaluate.py#L206-L219)). Cross-modality contamination is rejected symmetrically on both sides: the Space documents that "files containing dataset IDs from another modality are rejected" ([submit.md](space/pages/submit.md#L59)), implemented locally as the `not a {modality} dataset` verdict ([data.py](src/primomics/data.py#L315-L318)).

Coverage failures cost only the affected datasets, not the submission. **Partial submissions are welcome and add up**: you are ranked on every board whose scored tasks you covered in full, and your numbers still appear in each board's per-task table — nothing is discarded ([submit.md](space/pages/submit.md#L60-L63)). The evaluator's `TaskOutcome` contract records each task as `scored`, `missing`, or `invalid`, so a bad dataset degrades coverage instead of poisoning other results ([evaluate.py](src/primomics/evaluate.py#L66-L72)).

One check runs *against the submitter but on our behalf*: the HVG-reference pass concatenates your embedding with the `HVG-1200-genes` reference features. Because the reference is ours, any defect in it — a missing labelled sample, non-finite values, a read failure — raises `EvaluatorError`, never `SubmissionError`. The join keeps only samples present on both sides and L2-normalizes the concatenated row before scoring ([evaluate.py](src/primomics/evaluate.py#L167-L219)).

## Error Ownership: SubmissionError vs EvaluatorError

The two-class error taxonomy is the spine of the whole validation design. `SubmissionError` (a `ValueError`) means *the submitter fixes it*; `EvaluatorError` (a `RuntimeError`) means *our side* — a failed Hub fetch, a defective reference, an unexpected bug — and is raised instead of being recorded as a per-dataset skip so transient infrastructure hiccups never silently cost a submitter their coverage ([errors.py](src/primomics/errors.py#L3-L15)). The same classes are re-declared verbatim inside the standalone Space evaluator, whose module contract states the split explicitly ([evaluator.py](space/evaluator.py#L74-L93)).

```mermaid
flowchart LR
    subgraph Space["space/ — leaderboard path"]
        FORM["Web form or<br/>primo submit"] --> GATES["Metadata gates<br/>(app.py run_submission)"]
        GATES -- "gate fail" --> REF["status: refused"]
        GATES --> SCORE["score_all"]
        SCORE -- "SubmissionError" --> REF2["refused ❌ + the exact fix"]
        SCORE -- "EvaluatorError" --> ERR["error ⚠️ our side,<br/>retry, traceback logged"]
        SCORE -- "0 valid rows" --> REF3["refused:<br/>no valid scores"]
    end
    subgraph CLI["src/primomics — local path"]
        CHECK["check_submission<br/>per-dataset verdicts"] -- "verdict ≠ ok" --> E1["exit 1"]
        CHECK --> SCORE2["evaluate public tasks"]
        SCORE2 -- "SubmissionError" --> E1
        SCORE2 -- "EvaluatorError" --> E2["exit 2"]
    end
```

Sources: [app.py](space/app.py#L578-L663), [cli.py](src/primomics/cli.py#L1-L13)

On the Space, the mapping is mechanical: any `SubmissionError` escaping `score_all` becomes a `refused` reply whose message is the validator's own actionable text; any `EvaluatorError` becomes an `error` reply with an explicit "this is on our side, not your file" and a logged traceback ([app.py](space/app.py#L630-L645)). On the CLI, the same taxonomy surfaces as exit codes — 0 success, 1 fixable input (`SubmissionError`), 2 our side (`EvaluatorError`) — so scripts can branch on who must act ([cli.py](src/primomics/cli.py#L1-L13)).

> [!TIP]
> Two Space-side checks are deliberately **fail-open**: if reading the published results file fails, `_results_frame` returns an empty frame so the name-ownership and rate-limit checks pass rather than blocking all submissions during a Hub outage — a scoring outage never masquerades as a policy violation.

Sources: [app.py](space/app.py#L520-L531)

## Gate Checks at the Space Boundary

Before the file is ever parsed, `run_submission` — shared verbatim by the web form and the `/submit` endpoint ([submit_api.py](space/submit_api.py#L1-L6)) — enforces a gate sequence on metadata, identity, and quota. The transport layer adds its own checks in `route`: the upload must carry the `gradio.FileData` marker (added by `gradio_client.handle_file`), otherwise a caller could reference arbitrary Space files; the token must be a non-empty string and must pass `whoami`, with 401/403 mapped to `refused` and any other failure mapped to `error` ([submit_api.py](space/submit_api.py#L83-L110)).

| Gate | Rule | Outcome on failure |
|---|---|---|
| Identity | Valid HF token resolving via `whoami` | `refused` (401/403) or `error` (other) |
| Transport | Payload carries `gradio.FileData` marker | `refused` |
| File size | ≤ 500 MB (`MAX_FILE_SIZE` = `MAX_FILE_BYTES` = 500,000,000) | Refused |
| Modality | One modality selected; no foreign-modality dataset ids | `refused` |
| Model name | Non-empty; may not contain `Baseline` or `+ HVG`; not a reserved table column; unclaimed or claimed by *your* account | `refused` |
| Contact | Non-empty email | `refused` |
| Institution | ≥ 3 alphabetic characters (or "Independent") | `refused` |
| Method description | `notes` ≥ 50 characters | `refused` |
| Rate limit | ≤ 4 published submissions per account per 24 h | `refused` |

Sources: [app.py](space/app.py#L578-L629), [submit_api.py](space/submit_api.py#L40-L49), [submit.md](space/pages/submit.md#L50-L57)

The numeric limits exist twice by design — `MAX_FILE_BYTES`/`MIN_INSTITUTION_LETTERS`/`MIN_METHOD_LENGTH` in the package client mirror `MAX_FILE_SIZE`/`MIN_INSTITUTION_LETTERS`/`MIN_METHOD_LENGTH` in the Space — so `primo submit` can pre-flight the same rules it will be held to server-side ([submit.py](src/primomics/submit.py#L25-L32)). A refused submission with zero valid scored rows still returns per-task detail, telling you exactly which datasets were missing from the file versus which could not be scored ([app.py](space/app.py#L657-L663)). Every accepted submission is scored twice — once plain, once concatenated with the HVG reference under a `<model> + HVG` name — and a failure in the second pass is treated as ours: the plain entry is saved alone and the incident is logged ([app.py](space/app.py#L538-L554)).

## Package–Space Parity of Validation Logic

The Space must run inside a public Hugging Face Space without importing the package, so the validation code exists twice: once in `src/primomics/submission.py` + `evaluate.py`, once as prefixed mirrors inside `space/evaluator.py`. The functions below are direct counterparts with identical constants, messages, and check order ([evaluator.py](space/evaluator.py#L365-L536)):

| Package (`src/primomics`) | Space mirror (`space/evaluator.py`) | Shared behavior |
|---|---|---|
| `norm_id` | `_norm_id` | Float-int and whitespace id normalization |
| `load_submission` / `_npz_to_frame` | `load_submission` / `_npz_to_frame` | Extension dispatch, NPZ aliases, `allow_pickle=False` |
| `_split_by_dataset` / `to_embedding_frame` | `_split_by_dataset` / `_to_embedding_frame` | Column case-insensitivity, duplicate rejection |
| `_align` / `_check_reference_covers` | `_align` / `_check_reference_covers` | Missing-sample and NaN/inf ownership split |
| `l2_normalize_rows` | `_l2_normalize_rows` | Unit-sphere normalization, zero-norm guard |

This duplication is why a file that validates locally with `primo evaluate` behaves identically on the leaderboard; the pattern and its maintenance risks are covered in [Code Parity Between Package and Space](25-code-parity-between-package-and-space). To produce a file that passes every stage described here, follow [Embedding Model Outputs into Submissions](3-embedding-model-outputs-into-submissions), verify it locally per [Local Scoring of Public Tasks](4-local-scoring-of-public-tasks), then send it per [Submitting Embeddings to the Leaderboard](5-submitting-embeddings-to-the-leaderboard). The rate-limit and queue mechanics behind the gate table are detailed in [Submission API and Rate Limits](20-submission-api-and-rate-limits), and the full exit-code contract in [Error Taxonomy and Exit Codes](23-error-taxonomy-and-exit-codes).
