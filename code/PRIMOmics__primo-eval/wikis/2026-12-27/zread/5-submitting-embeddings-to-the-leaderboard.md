

![PRIMO mark](https://github.com/PRIMOmics/primo-eval/blob/main/space/assets/primo-mark.webp?raw=true)

This page covers the final mile of the Get Started path: taking a submission file you have already produced and getting it onto the public leaderboard. There are three ways in — the web form, a direct API endpoint, and the `primo` command line — and all three converge on one shared submission pipeline that checks, scores, and publishes your entry. By the end you will know the exact file format expected, the limits and rules enforced at submit time, and what each part of the reply means.

Sources: [app.py](space/app.py#L1-L22), [submit.md](space/pages/submit.md#L17-L27)

## What You Need Before Submitting

Submissions are embeddings, not predictions: one row per collection sample, keyed by identifiers. If you already followed [Embedding Model Outputs into Submissions](3-embedding-model-outputs-into-submissions), you hold a ready file. If not, the fastest route is the Space's standalone `quickstart.py`, which downloads one modality's datasets, embeds them with a deliberately simple encoder, and writes a valid file in one command — you swap its `embed` function for your own model and nothing else changes.

```bash
pip install anndata scikit-learn pandas pyarrow pyyaml huggingface_hub
python quickstart.py --modality bulk-rna --out submission.parquet
# or: --modality single-cell-rna
```

You also need a **Hugging Face account**: the Space uses your token only to identify *who* is submitting — it reads the account name with `whoami` and never stores, logs, or echoes the token. Run `hf auth login` once and the CLI picks the token up automatically.

Sources: [submit.md](space/pages/submit.md#L1-L15), [quickstart.py](space/quickstart.py#L1-L30), [submit_api.py](space/submit_api.py#L4-L10), [cli.py](src/primomics/cli.py#L310-L312)

## The Submission File, At a Glance

The schema is deliberately minimal: an identifier column `dataset_id`, an identifier column `sample_id`, then one numeric column per embedding dimension (`e0`, `e1`, …). Column matching is case-insensitive, ids are normalised so that `42`, `"42"`, and `42.0` all join to the same sample, and embedding columns must all be numeric. Four file types are accepted, and NPZ archives use flexible key names as long as one dataset-id array, one sample-id array, and one 2-D embedding array are present.

| Format | How to read it | Notes |
| --- | --- | --- |
| `.csv` | `pd.read_csv` | comma-separated, header required |
| `.tsv` / `.txt` | `pd.read_csv(sep="\t")` | tab-separated |
| `.parquet` / `.pq` | `pd.read_parquet` | the quickstart's output format |
| `.npz` | `np.load`, no pickles | needs one of `dataset_ids`/`dataset_id`, one of `sample_ids`/`sample_id`/`ids`, one of `embeddings`/`embedding`/`emb`/`X`; embeddings must be 2-D |

The Space's `example_submission.csv` shows the exact shape in four lines of fake numbers:

```
dataset_id,sample_id,e0,e1,e2
d002,SAMPLE_A,0.121,-0.443,0.982
d002,SAMPLE_B,-0.075,0.310,0.044
d003,SAMPLE_C,0.512,0.028,-0.157
d003,SAMPLE_D,-0.301,-0.119,0.663
```

Two shape rules matter for correctness. First, `dataset_id` values must belong to the modality you select — files mixing modalities are rejected. Second, for single-cell datasets the H5AD rows are *cells*, and `obs["sample_id"]` maps cells to opaque collection samples; you aggregate cells however your model requires but must submit **exactly one embedding per unique `sample_id`**. Duplicate sample ids inside a dataset are a validation error, as is a `dataset_id` appearing under multiple spellings.

Sources: [submission.py](src/primomics/submission.py#L20-L42), [submission.py](src/primomics/submission.py#L99-L121), [example_submission.csv](space/example_submission.csv#L1-L6), [submit.md](space/pages/submit.md#L21-L40)

## Three Ways In: One Shared Pipeline

Every submission — whether it arrives through the browser form, the API endpoint, or the CLI — passes through the **same core function**, `run_submission`, so the same checks, scores, and records apply everywhere. The web form's button calls an `evaluate` handler that delegates to the core; the `/submit` endpoint wraps the core with token verification via `whoami`; the CLI runs extra *local* checks first (file validity against your downloaded data, size, data freshness), then sends the file to that same endpoint using `gradio_client` with `handle_file`.

```mermaid
flowchart LR
    A["Web form<br/>(evaluate handler)"] --> C
    B["primo submit<br/>(CLI, local checks first)"] -->|"gradio_client<br/>handle_file"| D["/submit endpoint<br/>(route: whoami token check)"]
    D --> C["run_submission<br/>shared core"]
    C --> E["score_all<br/>fixed linear probe"]
    E --> F["HVG companion entry<br/>&lt;model&gt; + HVG"]
    F --> G["archive + results ledger<br/>append_submission / append_results"]
    G --> H["reply: status, message,<br/>submission_id"]
```

The endpoint is strict about provenance: Gradio only marks a file as a genuine upload when the payload carries the `gradio.FileData` marker that `handle_file` adds, so a caller trying to reference any arbitrary file inside the Space is refused. Names are passed by keyword, so a renamed or missing input fails loudly instead of silently filling the wrong field.

| Path | Best for | Where checks run |
| --- | --- | --- |
| Web form | one-off submissions, visual feedback | entirely server-side |
| `/submit` API | scripted submissions, custom tooling | token + upload-marker server-side |
| `primo submit` (CLI) | reproducible workflows, dry runs | **local pre-checks**, then server-side as API |

Sources: [app.py](space/app.py#L721-L745), [submit_api.py](space/submit_api.py#L70-L128), [submit.py](src/primomics/submit.py#L1-L29), [cli.py](src/primomics/cli.py#L283-L339), [submit_api.py](space/submit_api.py#L12-L15)

## Step by Step: Submitting with the Command Line

The CLI path adds value beyond transport: it validates your file against the exact data revision the leaderboard scores *before* uploading, so you catch shape problems locally instead of burning one of your daily submissions. The full flow:

```mermaid
flowchart TD
    S["primo submit submission.parquet<br/>--modality bulk-rna --model-name MyModel<br/>--email you@lab.org --institution MyLab --notes ..."] --> C1{"institution ≥ 3 letters<br/>notes ≥ 50 chars?"}
    C1 -->|no| E1["SubmissionError<br/>exit code 1"]
    C1 -->|yes| C2["Check file against<br/>downloaded data"]
    C2 --> C3{"file ≤ 500 MB?"}
    C3 -->|no| E1
    C3 -->|yes| C4{"data changed on Hub<br/>since download?"}
    C4 -->|yes| E2["run primo download,<br/>embed again"]
    C4 -->|no| C5{"HF token present?"}
    C5 -->|no| E1
    C5 -->|yes| C6{"--dry-run?"}
    C6 -->|yes| E3["'ready to submit' —<br/>nothing is sent"]
    C6 -->|no| U["Upload to Space /submit,<br/>scoring takes a few minutes"]
    U --> R{"reply status"}
    R -->|refused| E1
    R -->|error| E4["EvaluatorError,<br/>exit code 2"]
    R -->|published| OK["print submission_id,<br/>exit code 0"]
```

A complete invocation looks like this:

```bash
hf auth login  # once
primo submit submission.parquet \
    --modality bulk-rna \
    --model-name MyModel \
    --email you@lab.org \
    --institution MyLab \
    --authors \
    --paper-link https://arxiv.org/abs/xxxx \
    --hf-model https://huggingface.co/org/MyModel \
    --notes "Logistic probe over embeddings of MyModel, pretrained on ..." \
    --dry-run   # drop this flag to actually submit
```

| Flag | Required | Purpose |
| --- | --- | --- |
| `submission` (positional) | yes | a `.parquet`, `.csv`, `.tsv` or `.npz` file |
| `--modality` | yes | `bulk-rna` or `single-cell-rna`; must match the file's dataset ids |
| `--model-name` | yes | the name shown on the leaderboard |
| `--email` | yes | contact for this submission, kept private |
| `--institution` | yes | your lab or `Independent`; shown publicly, ≥ 3 letters |
| `--authors` | no | flag: the model's authors submit it |
| `--paper-link` | no | makes the model name clickable on the board |
| `--hf-model` | no | the model's page on the Hugging Face Hub |
| `--notes` | yes | your method, ≥ 50 characters, kept private |
| `--dry-run` | no | run every check, send nothing |
| `--space` | no | target Space (default `PRIMOmics/primo-eval`) |

> [!TIP]
> Run `--dry-run` before every real submission. It exercises the entire local validation chain — schema, dataset coverage, data freshness, size, token — for free, and daily submissions are limited to four per account.

Sources: [cli.py](src/primomics/cli.py#L283-L339), [cli.py](src/primomics/cli.py#L407-L453), [cli.py](src/primomics/cli.py#L467-L479)

## What Happens After You Hit Submit

The shared core runs a fixed sequence of gates, and each failure is attributed to the party who owns it — a bad file produces a message telling *you* exactly what to fix, while an evaluator-side failure says "our side, please retry" and logs the traceback. The sequence: identity and field checks → model-name rules → ownership and rate limiting → scoring with the fixed probe → the HVG companion scoring → a three-step persistence (archive the raw file, append submission metadata, append results rows).

The **model-name rules** protect the integrity of the board. Names containing `baseline` or `+ hvg` are reserved, as are the column names of the per-task table. A name belongs to whichever HF account submitted it first — nobody else can write under it, and re-submissions of an existing name are only accepted from the same account. The ownership check deliberately **fails open**: if the Hub is unreachable, the name is treated as free rather than blocking your submission.

Results are keyed by **model name and task**, which gives submissions a cumulative quality: submitting under a name you already used fills in the tasks this file covers and leaves the rest of that model's results standing. Re-covering a task you already scored *replaces* that single result — this is how a bad run gets fixed. Partial submissions are welcome and add up: you are ranked on every board whose scored tasks you covered in full, and your numbers still appear in each board's per-task table, so nothing is thrown away.

Every submission yields **two entries**. Your embedding is also scored after being concatenated with the `HVG-1200-genes` features (your rows are put on the unit sphere first), ranked as `<your model> + HVG` under your name and credits — which is also why scoring takes roughly twice as long. If the HVG companion fails, that failure is on the Space's side, and the plain entry is saved alone rather than blocked.

> [!TIP]
> Both your raw embedding and its HVG-concatenated twin are archived under the same `submission_id`, so maintainers can verify and re-score your entry later. The reply's `submission_id` is your handle for any follow-up with the maintainers.

Sources: [app.py](space/app.py#L559-L600), [app.py](space/app.py#L600-L647), [app.py](space/app.py#L649-L718), [submit.md](space/pages/submit.md#L44-L69), [app.py](space/app.py#L540-L556)

## Reading the Reply

Every path returns the same three-key reply, and the CLI maps statuses onto exit codes so scripts can react automatically.

| `status` | Meaning | CLI behaviour | Exit code |
| --- | --- | --- | --- |
| `published` | scored and saved to the ledger; model now on its boards | logs the message and `submission_id` | 0 |
| `refused` | your input must be fixed (bad file, taken name, rate limit…) | raises `SubmissionError` | 1 |
| `error` | evaluator-side failure; your file is not blamed | raises `EvaluatorError` | 2 |

Field-level requirements enforced by the core: a signed-in account, a selected modality, an uploaded file, a non-empty model name and email, at least 3 alphabetic characters in the institution, and at least 50 characters of method description covering the model, its training data, and any PRIMO data it saw. If scoring produces no valid rows at all, the submission is refused rather than publishing an empty entry.

Sources: [submit_api.py](space/submit_api.py#L41-L55), [cli.py](src/primomics/cli.py#L335-L339), [app.py](space/app.py#L580-L600), [cli.py](src/primomics/cli.py#L5-L10)

## Limits and Rules Summary

| Constraint | Value | Enforcement point |
| --- | --- | --- |
| Submissions per account | 4 per rolling 24 h (form + endpoint combined; baseline-tagged rows excluded from the count) | `recent_submissions` before scoring |
| File size | 500 MB | CLI locally, and server-side |
| Institution length | ≥ 3 letters (or `Independent`) | CLI locally and core |
| Method notes length | ≥ 50 characters | CLI locally and core |
| Concurrent scoring | one submission at a time (shared `SUBMISSIONS` queue) | Space queue |
| Upload authenticity | `gradio.FileData` marker required (`handle_file`) | `/submit` endpoint |

Rules you accept by submitting: maintainers read each method description and may remove an entry, tag clearly non-pretrained ones as **Baseline**, or group variants of one model so the board shows only the best-scoring variant on public tasks. The queue is shared between form and endpoint, so during busy periods scoring may take a few minutes per submission.

Sources: [submit_api.py](space/submit_api.py#L41-L50), [submit_api.py](space/submit_api.py#L58-L67), [submit.md](space/pages/submit.md#L42-L76), [app.py](space/app.py#L616-L631)

## Where Submission Code Lives

A quick map of the files behind everything on this page, so you can trace any behaviour you observe back to its source:

```
src/primomics/
├── submission.py    # file formats, schema validation, id normalisation
├── submit.py        # gradio_client call to the /submit endpoint
├── cli.py           # primo submit: local checks, flags, exit codes
├── data.py          # check_submission against downloaded data
└── errors.py        # SubmissionError (yours) vs EvaluatorError (ours)

space/
├── submit_api.py    # /submit endpoint: token check, limits, reply shape
├── app.py           # run_submission: the shared check→score→save core
├── quickstart.py    # one-command valid submission generator
├── example_submission.csv
└── pages/submit.md  # the Submit tab's public instructions
```

Sources: [submission.py](src/primomics/submission.py#L1-L17), [submit.py](src/primomics/submit.py#L1-L30), [cli.py](src/primomics/cli.py#L1-L11), [submit_api.py](space/submit_api.py#L1-L24)

## Where to Go Next

You have submitted — the natural continuation is understanding what the leaderboard did with your numbers. For a deeper look at the machinery you just used, continue into the Deep Dive section: the endpoint mechanics, quotas, and retry semantics are detailed in [Submission API and Rate Limits](20-submission-api-and-rate-limits), what happens to your rows after `append_results` in [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning), what stays private in your archived file in [Privacy and Disclosure Policy](22-privacy-and-disclosure-policy), and every schema check in formal detail in [Submission Format and Validation Checks](17-submission-format-and-validation-checks).

If you are still earlier in the flow, the prerequisite pages are [Embedding Model Outputs into Submissions](3-embedding-model-outputs-into-submissions) for building the file and [Local Scoring of Public Tasks](4-local-scoring-of-public-tasks) for previewing your scores locally with `primo evaluate` before spending a submission.
