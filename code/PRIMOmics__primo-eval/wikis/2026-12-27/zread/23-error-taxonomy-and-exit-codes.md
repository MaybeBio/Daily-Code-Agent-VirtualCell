

PRIMO's failure handling is organized around a single design principle stated in one line: *"Failures, split by who has to fix them."* Every error in the repository — from a malformed `.parquet` upload to a Hugging Face Hub outage — is classified into exactly two ownership buckets, and that classification propagates through three layers: package exceptions, CLI exit codes, and Space reply statuses. This page explains each layer, how they map onto one another, and where the boundaries deliberately bend (fail-open paths that protect submitters from infrastructure faults).

Sources: [errors.py](/src/primomics/errors.py#L1-L15), [app.py](/space/app.py#L36-L38)

## Two Exceptions, Split by Who Fixes Them

The entire taxonomy is anchored by two exception classes defined identically in both the package and the Space:

- **`SubmissionError`** (subclass of `ValueError`): a submission the evaluator cannot score — bad format, missing samples, invalid metadata. The *submitter* fixes it.
- **`EvaluatorError`** (subclass of `RuntimeError`): a failure on the maintainers' side — a failed Hub fetch or an unexpected bug. Crucially, its docstring states it is *"raised instead of being recorded as a per-dataset skip, so a transient Hugging Face hiccup or an evaluator bug never silently costs a submitter their coverage."*

The class hierarchy itself encodes the semantics: `ValueError` says "your input was wrong," `RuntimeError` says "something broke at runtime, not because of your input." Choosing standard-library bases means any uncaught `ValueError`-family failure naturally reads as a user problem and any `RuntimeError`-family failure as an environment problem.

```mermaid
classDiagram
    ValueError <|-- SubmissionError
    RuntimeError <|-- EvaluatorError
    class SubmissionError {
        +Owner: submitter
        +CLI exit code: 1
        +Example: bad file format, missing samples
    }
    class EvaluatorError {
        +Owner: maintainers
        +CLI exit code: 2
        +Example: Hub fetch failure, evaluator bug
    }
```

Sources: [errors.py](/src/primomics/errors.py#L4-L15), [evaluator.py](/space/evaluator.py#L113-L123)

## CLI Exit Codes: 0, 1, 2

The `primo` CLI defines a three-valued exit-code contract in its module docstring: **0** when the command succeeds, **1** when the input must be fixed (`SubmissionError`), **2** when the failure is on the maintainers' side (`EvaluatorError` *or* any unexpected error). The `main()` function implements this with a layered `try/except`: `SubmissionError` logs `error: ...` and returns 1; `EvaluatorError` logs `error on our side: ...` and returns 2; the final catch-all `except Exception` logs the full traceback as `unexpected error on our side` and also returns 2. This catch-all is deliberate — an unknown crash is by definition *not* the submitter's fault, so it must not produce exit code 1.

One subtlety: argparse's default behavior exits with code 2 on usage errors (bad flags, missing arguments), which would collide with the "our side" meaning. The CLI overrides this with a custom `_Parser` whose `error()` method exits with **1**, so a mistyped flag — an input problem — correctly lands in the "fix your input" bucket.

| Exit code | Meaning | Trigger | Log pattern |
|---|---|---|---|
| `0` | Success | Command completed | info logs only |
| `1` | Fix your input | `SubmissionError` (any `ValueError`-family input fault) + argparse usage errors | `error: <message>` |
| `2` | Failure on our side | `EvaluatorError` (any `RuntimeError`-family environment fault) **or** any unexpected exception | `error on our side: ...` / `unexpected error on our side` + traceback |

Sources: [cli.py](/src/primomics/cli.py#L8-L10), [cli.py](/src/primomics/cli.py#L68-L73), [cli.py](/src/primomics/cli.py#L467-L484)

## How the Package Classifies Failures

The classification is applied at the point where failures originate, not retroactively. The most important device is the `_hub_errors()` context manager in `data.py`: it wraps Hub calls, lets `SubmissionError` and `EvaluatorError` pass through untouched, and re-wraps *any other* exception as `EvaluatorError("could not read PRIMOmics/primo on the Hub: ...")`. This guarantees a network outage can never masquerade as a submission defect. A small consistent vocabulary of message strings follows from this — `local_manifest` says `no data in ...: run primo download first` (exit 1), while `load_manifest` finding an empty manifest says "no datasets in the manifest" (exit 2), because the manifest ships with the maintainers' data repo.

| Failure scenario | Raised as | Why | Source |
|---|---|---|---|
| Damaged local lock file | `SubmissionError` | Submitter deletes and re-downloads | [data.py](/src/primomics/data.py#L157-L167) |
| Unknown modality / unknown dataset id | `SubmissionError` | Caller fixes the argument | [data.py](/src/primomics/data.py#L103-L144) |
| Data dir has never been downloaded | `SubmissionError` | "run primo download first" | [data.py](/src/primomics/data.py#L95-L100) |
| Hub call fails (any exception) | `EvaluatorError` via `_hub_errors()` | Network/infra defect is ours | [data.py](/src/primomics/data.py#L72-L82) |
| Manifest lists a file the Hub lacks | `EvaluatorError` | "that defect is ours" | [data.py](/src/primomics/data.py#L196-L200) |
| Empty/duplicate-id manifest or registry | `EvaluatorError` | Data release defect | [data.py](/src/primomics/data.py#L85-L92) |

Per-dataset checks also flow through this taxonomy: the CLI's `_checked()` helper collects per-dataset verdict strings (the healthy verdict being `OK = "ok"`), and if any dataset failed, it raises a single `SubmissionError` listing every dataset to fix — batching the feedback so the submitter repairs everything in one pass. Datasets merely *absent* from the file produce a warning, not an error, since they only cost coverage, not validity.

Sources: [data.py](/src/primomics/data.py#L56-L82), [cli.py](/src/primomics/cli.py#L226-L242)

## The Space's Status Reply Taxonomy

Inside the Space, the same ownership split is expressed as a status vocabulary instead of exceptions: `reply()` returns `{"status", "message", "submission_id"}` where status is one of `published`, `refused`, or `error`. **`refused`** means the caller must act (reserved model names, a name already claimed by another account, rate-limit exhaustion, a bad token); **`error`** means the maintainers must act or retry. The `/submit` endpoint adds its own guard layer before any scoring: a payload missing the `gradio.FileData` marker is refused, and `whoami` failures are split by HTTP status — a 401/403 means a bad token (`refused`, the caller fixes it), while a timeout or 5xx is "on our side" (`error`, with the message explicitly telling the submitter *"This is on our side, not your token"*).

`run_submission()` — the single path shared by the web form and the API, as documented in [Submission API and Rate Limits](20-submission-api-and-rate-limits) — maps the evaluator's exceptions onto this vocabulary: `SubmissionError` becomes `refused` prefixed with `❌`, `EvaluatorError` triggers a printed traceback plus an `error` reply whose message states *"This is on our side, not your file"*, and any unexpected exception gets the same treatment. The traceback is logged server-side in both error cases but never blamed on the submission.

| Space status | Owner | Produced by | `primo submit` sees |
|---|---|---|---|
| `published` | — | Scoring + all three persistence writes succeeded | status `published` → exit 0 |
| `refused` | Submitter | Pre-checks, `whoami` 401/403, `SubmissionError`, empty scored rows | status `refused` → `SubmissionError` → exit 1 |
| `error` | Maintainers | `whoami` 5xx/timeout, `EvaluatorError`, unexpected exceptions, Hub write failures | any non-published/non-refused status → `EvaluatorError` → exit 2 |

Sources: [submit_api.py](/space/submit_api.py#L41-L55), [submit_api.py](/space/submit_api.py#L88-L114), [app.py](/space/app.py#L559-L647)

## From Space Status Back to Exit Codes

The loop closes in the CLI's `_submit()`: after sending the file it inspects the reply status and translates it back into the local exception taxonomy. `REFUSED` raises `SubmissionError("the Space refused the submission")` — exit 1; anything that is not `PUBLISHED` (i.e., an `error` reply) raises `EvaluatorError("the Space could not publish the submission")` — exit 2. The client-side pre-flight checks follow the same split: a missing Hugging Face token, an oversized file, or data that changed on the Hub since download are all `SubmissionError`s, because the submitter fixes each one. This gives a scripted submission pipeline a clean contract: exit 1 means "change something and retry yourself," exit 2 means "back off and retry later or file a bug."

Sources: [cli.py](/src/primomics/cli.py#L283-L339), [submit_api.py](/space/submit_api.py#L53-L55)

> [!TIP]
> The status→exception translation in `_submit()` treats *any* status other than `published`/`refused` as `EvaluatorError`. This is forward-compatible: if the Space ever adds a new failure status, existing CLI versions automatically classify it as "our side" rather than blaming the submitter.

## Task-Level Outcomes vs. Hard Failures

Within one scoring run, failures decompose one level further: per-task outcomes. The `TaskOutcome` dataclass carries a `status` of `scored`, `missing`, or `invalid` plus an optional `reason`. A non-finite score (constant predictions) becomes `invalid` with reason `"degenerate score (constant predictions)"` rather than crashing the run — a per-task data problem is charged to the task, appears in the "not scored" report, and reduces coverage, but never aborts the submission. This is the exact boundary the exception taxonomy guards: *predictable, per-task* data issues are recorded as outcomes with reasons; *infrastructure or evaluator* faults raise `EvaluatorError` and fail loudly instead of silently costing coverage. Fetches of private data are retried (`FETCH_ATTEMPTS = 3` with backoff) before they are allowed to escalate to `EvaluatorError`.

| Outcome | Meaning | Effect on submitter | Recorded where |
|---|---|---|---|
| `scored` | Finite score produced | Counts toward coverage | Results rows |
| `missing` | Dataset absent from file | Loses that coverage; warned, not failed | Summary + report |
| `invalid` | Score produced but degenerate | Loses that coverage; reason shown | "not scored" list with reason |
| `EvaluatorError` | Our-side fault mid-run | Whole run stops; nothing charged | Traceback + `error` reply |

Sources: [evaluator.py](/space/evaluator.py#L104-L134), [evaluator.py](/space/evaluator.py#L282-L293), [app.py](/space/app.py#L498-L518)

## Fail-Open Boundaries in the Space

Three places in the Space deliberately *deviate* from fail-loud, always in the submitter's favor. First, `_results_frame()` catches a failed Hub read and returns an empty frame instead of raising, so an ownership or rate-limit check cannot block a submission with "fail-open on the ownership check." Second, `_score_with_hvg()` — the derived HVG entry documented in [HVG and PCA Baselines](18-hvg-and-pca-baselines) — returns `None` on any failure, saving the plain entry alone, because the plain scoring already validated the file and any failure there is by definition ours. Third, `_page_state()` catches fetch failures and returns empty structures so the leaderboard renders a "come back later" state instead of a stack trace, and unfinished pages are never cached. Note the asymmetry: read paths fail open; the *submission write path* (`archive_submission` → `append_submission` → `append_results`) fails closed with `error` replies that preserve the `submission_id` wherever it was already minted, so a partially saved submission remains identifiable.

```mermaid
flowchart TD
    REQ["primo submit / web form"] --> PRE["Space pre-checks<br/>(auth, names, rate limit)"]
    PRE -- "input fault" --> REF["status: refused"]
    PRE --> SCORE["score_all()"]
    SCORE -- "SubmissionError" --> REF
    SCORE -- "EvaluatorError / unexpected" --> ERR["status: error<br/>traceback logged, submitter not blamed"]
    SCORE -- "success" --> PERSIST["archive → submissions → results<br/>(Hub writes)"]
    PERSIST -- "any write fails" --> ERR
    PERSIST -- "all saved" --> PUB["status: published"]
    REF -- "CLI" --> X1["SubmissionError → exit 1"]
    ERR -- "CLI" --> X2["EvaluatorError → exit 2"]
    PUB -- "CLI" --> X0["exit 0"]
```

Sources: [app.py](/space/app.py#L414-L427), [app.py](/space/app.py#L521-L556), [app.py](/space/app.py#L660-L718)

> [!TIP]
> When scripting around `primo submit`, treat exit 2 as retryable and exit 1 as terminal: exit 2 covers both `EvaluatorError` and unexpected exceptions, and the Space's own message confirms the same contract ("Please try again in a moment"). Exit 1 messages always name the exact datasets or fields to fix.

## Where to Go Next

The exception definitions are duplicated — not imported — between `src/primomics/errors.py` and `space/evaluator.py` because the Space module is standalone by design; the enforcement of this duplication is covered in [Code Parity Between Package and Space](25-code-parity-between-package-and-space), and how both taxonomies are pinned down by tests is covered in [Testing Strategy for Package and Space](24-testing-strategy-for-package-and-space). For the validation checks that generate most `SubmissionError`s, see [Submission Format and Validation Checks](17-submission-format-and-validation-checks).
