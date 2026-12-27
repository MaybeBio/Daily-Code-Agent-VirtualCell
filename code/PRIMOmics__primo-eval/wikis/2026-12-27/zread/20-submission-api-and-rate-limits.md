

The PRIMO leaderboard accepts embeddings through two doors: the browser form on the Submit tab and the programmatic `/submit` endpoint that the `primo submit` CLI calls. Both doors converge on a single code path with identical validation, scoring, and persistence, and both are governed by the same limits — **4 published submissions per account per rolling 24 hours, a 500 MB file ceiling, minimum disclosure fields, and one submission running at a time**. This page explains the endpoint contract, how identity is established from a Hugging Face token, how each limit is enforced, and how the contract is pinned by tests.

## One Pipeline, Two Entry Points

The governing design decision is that the web form and the endpoint share one path: both call `run_submission` in `app.py`, so the same checks, scores and records apply to both ([submit_api.py](space/submit_api.py#L1-L4)). The only step that differs is identity resolution — the form gets the username from the Gradio OAuth profile, while the endpoint resolves it from a token via `whoami` — after which both feed the same validation gate and scorer. The form handler `evaluate()` accepts the same ten fields plus the profile, delegates to `run_submission`, and unwraps only the `message` for display ([app.py](space/app.py#L721-L745)).

```mermaid
flowchart TB
    subgraph ENTRY["Two entry points, one core"]
        FORM["Web form<br/>(OAuth profile gives the username)"]
        CLI["primo submit<br/>(gradio_client.handle_file + HF token)"]
    end
    FORM --> EVAL["evaluate()"]
    CLI --> API["/submit endpoint<br/>route(run_submission)"]
    API -->|"HfApi().whoami(token)"| NAME["username"]
    NAME --> GATE["run_submission()<br/>shared validation gate"]
    EVAL --> GATE
    GATE -->|"any check fails"| REJECT["reply: refused<br/>(nothing scored, nothing saved)"]
    GATE -->|"checks pass"| SCORE["score_all() + HVG second pass"]
    SCORE --> SAVE["archive → meta → results"]
    SAVE --> PUBLISH["reply: published + submission_id"]
    EVAL -.->|"concurrency_id = SUBMISSIONS"| LANE["shared lane:<br/>one submission at a time"]
    API -.-> LANE
```

The endpoint is a thin wrapper, not a parallel implementation: `route()` takes the shared core as a callable and adds only the two checks the browser cannot need — the upload marker and token identity — before handing off with the resolved username ([submit_api.py](space/submit_api.py#L70-L128)). Crucially, both handlers register under the same Gradio `concurrency_id` (`SUBMISSIONS`), which is what makes the two doors share one lane and one quota ([app.py](space/app.py#L1116-L1137)).

Sources: [submit_api.py](space/submit_api.py#L1-L24), [app.py](space/app.py#L721-L745), [submit_api.py](space/submit_api.py#L70-L128), [app.py](space/app.py#L1116-L1137)

## The /submit Endpoint Contract

The endpoint takes exactly ten named inputs — the nine fields of the web form plus `token`. The client sends them by name so a renamed or missing input raises an error instead of silently filling the wrong field ([submit.py](src/primomics/submit.py#L1-L13)). The file must be wrapped with `gradio_client.handle_file`, which stamps the `gradio.FileData` marker Gradio uses to verify the payload is a real upload ([submit.py](src/primomics/submit.py#L48-L63), [submit_api.py](space/submit_api.py#L88-L94)).

| Input | Provided by | Notes |
|---|---|---|
| `submission_path` | both | file dict carrying the `gradio.FileData` marker |
| `modality` | both | `bulk-rna` or `single-cell-rna` |
| `model_name` | both | the leaderboard display name |
| `institution` | both | ≥ 3 letters, or `Independent` |
| `is_author_submission` | both | adds the *Authors* check |
| `email` | both | contact, kept private |
| `paper_link`, `hf_model_link` | both | optional links |
| `notes` | both | method description, ≥ 50 characters |
| `token` | endpoint only | the caller's HF token (the form uses its OAuth profile instead) |

The reply is a three-key dict — `status`, `message`, `submission_id` — built by the `reply()` helper that both the endpoint and the shared core use ([submit_api.py](space/submit_api.py#L53-L55)). The client validates the reply shape and raises `EvaluatorError` on any transport failure or malformed response, so a network hiccup surfaces as *our side*, not as a silent failure ([submit.py](src/primomics/submit.py#L64-L70)).

Sources: [submit.py](src/primomics/submit.py#L22-L70), [submit_api.py](space/submit_api.py#L53-L55), [submit_api.py](space/submit_api.py#L88-L94)

## Token Verification and Failure Ownership

The Space reads the caller's token **only** to learn the account name via `whoami`; it never stores it, logs it, or echoes it in a message ([submit_api.py](space/submit_api.py#L1-L10)). This property is enforced in code: only a non-empty string reaches `whoami`, because for any other value — `""`, `None`, `True` — the Hub client would fall back to the token of the Space itself and attribute the submission to the wrong account ([submit_api.py](space/submit_api.py#L95-L96), [test_submit_api.py](space_tests/test_submit_api.py#L235-L242)). A dedicated test scans stdout, stderr, and log output to assert that real and unknown tokens never appear anywhere ([test_submit_api.py](space_tests/test_submit_api.py#L177-L191)).

Failure ownership is the second pillar. A `401` or `403` from `whoami` means the caller's token is bad — refused with instructions to re-login. Any other failure (timeout, `429`, `5xx`, no network) is logged as a warning and answered with an *error* status: the message explicitly says it is on our side, not the caller's token ([submit_api.py](space/submit_api.py#L97-L114)). Tests parametrize every failure class to pin this split ([test_submit_api.py](space_tests/test_submit_api.py#L244-L266)).

```mermaid
flowchart TD
    T["token arrives at /submit"] --> S{"is a non-empty string?"}
    S -->|"no (None, '', True, ...)"| REF["refused before any Hub call<br/>(whoami would fall back to the Space token)"]
    S -->|yes| W["HfApi().whoami(token)"]
    W -->|"401 / 403"| REF2["refused — bad token, caller fixes it<br/>(primo submit exits 1)"]
    W -->|"timeout / 429 / 5xx / network"| ERR["error — our side, please retry<br/>(primo submit exits 2)"]
    W -->|"200 OK"| NAME["username extracted; token discarded"]
    NAME --> CORE["run_submission(username, ...)"]
```

| Reply `status` | Meaning | Who owns the fix | `primo submit` exit code |
|---|---|---|---|
| `published` | Scored and saved to the ledger | — | `0` |
| `refused` | Caller's input: file, fields, name ownership, quota | Caller | `1` |
| `error` | Maintainers' side: Hub outage, evaluator fault | Maintainers | `2` |

Sources: [submit_api.py](space/submit_api.py#L95-L114), [test_submit_api.py](space_tests/test_submit_api.py#L177-L266)

## The Validation Gate Before Scoring

`run_submission` runs an ordered gate of ten checks; every failure returns `refused` **before any scoring or ledger write**, which means a refused submission costs the caller nothing — not scoring time, not quota ([app.py](space/app.py#L559-L599)). The ordering is deliberate: cheap field checks first, then ledger-dependent checks, then the expensive scoring pass.

| # | Check | Refusal trigger |
|---|---|---|
| 1 | Signed in | no username (form) / token rejected (endpoint) |
| 2 | Modality selected | empty `modality` |
| 3 | File uploaded | empty `submission_path` |
| 4 | Model name | blank |
| 5 | Contact email | blank |
| 6 | Institution | fewer than 3 alphabetic characters |
| 7 | Method description | fewer than 50 characters of `notes` |
| 8 | Reserved names | `(baseline)`, `+ HVG`, or a reserved per-task column name |
| 9 | Name ownership | name first published by a different HF account |
| 10 | Daily quota | ≥ 4 published submissions in the past 24 hours |

Check 8 protects leaderboard vocabulary: names containing the baseline tag or the `+ HVG` suffix are reserved for reference and derived entries, and reserved column names would collide with the per-task table ([app.py](space/app.py#L600-L615)). Check 9 enforces the ownership rule — a name belongs to whichever HF user submitted it first, and only that account may write under it again ([app.py](space/app.py#L616-L623), [submit.md](space/pages/submit.md#L59-L64)). Ownership is recorded in the private `hf_username` ledger column precisely because each name keeps its latest rows; without an owner, anyone could supersede another team's entry with a one-task file ([results.py](space/results.py#L13-L18), [results.py](space/results.py#L69-L77)). Notably, the refusal message names no other owner — tests assert the offending account's username never leaks ([test_submit_api.py](space_tests/test_submit_api.py#L166-L174)).

Sources: [app.py](space/app.py#L559-L631), [results.py](space/results.py#L13-L18), [submit.md](space/pages/submit.md#L59-L64), [test_submit_api.py](space_tests/test_submit_api.py#L166-L174)

## Rate Limits: Four Submissions per Rolling 24 Hours

The quota is implemented by `recent_submissions`: it filters the results ledger to the caller's rows, excludes baseline rows, keeps those with `submitted_at >= now − 24h`, and counts **distinct `submission_id`s** ([submit_api.py](space/submit_api.py#L58-L67)). The timestamp comparison is a plain string comparison that works because `submitted_at` uses the zero-padded, lexicographically sortable `%Y-%m-%d %H:%M:%S.%f` format ([submit_api.py](space/submit_api.py#L45-L51)). The gate fires when the count reaches `SUBMISSIONS_PER_DAY = 4`, with the message "An account can publish 4 submissions in 24 hours. Please try again later." ([app.py](space/app.py#L624-L631)). Because both entry points resolve to the same account name, the form and the CLI share one quota.

> [!TIP]
> The window is **rolling, not calendar-day**: a submission at 23:50 frees its slot only at 23:50 the next day. And the quota counts *published* rows by distinct `submission_id` — so the automatic `+ HVG` twin (which shares the parent's `submission_id`) and baseline rows (flagged `is_baseline`) never consume a slot, and a refused submission, which appends nothing, costs nothing either.

| Counts toward quota | Does not count |
|---|---|
| Plain published entries (distinct `submission_id` each) | `+ HVG` twin rows — same `submission_id` as the parent ([results.py](space/results.py#L39-L44)) |
| Submissions from either door — form or CLI | Baseline rows (`is_baseline` flag excluded by `recent_submissions`) |
| Every dataset scored within one submission | Refused or errored submissions — nothing is appended before the saves succeed |

The limit check is verified at the exact boundary by tests: 3 published today still publishes, 4 refuses, while a `+ HVG` row and a baseline row in the ledger demonstrably do not tip the count ([test_submit_api.py](space_tests/test_submit_api.py#L284-L307)). One deliberate trade-off deserves attention: if the results fetch from the Hub fails, `_results_frame()` returns an empty frame rather than raising, so the ownership check and the quota become temporarily unenforced — a Hub hiccup must not block every submitter ([app.py](space/app.py#L521-L532)).

Sources: [submit_api.py](space/submit_api.py#L58-L67), [app.py](space/app.py#L616-L631), [app.py](space/app.py#L521-L532), [test_submit_api.py](space_tests/test_submit_api.py#L284-L307)

## File and Length Limits

The file ceiling of **500 MB** (`MAX_FILE_SIZE = 500_000_000` bytes) is enforced twice, at different layers. At launch, the Space passes `max_file_size=MAX_FILE_SIZE` to Gradio, so oversized uploads are rejected before any handler runs; an AST-based test pins that this keyword is wired into `launch()` ([app.py](space/app.py#L1180-L1192), [test_submit_api.py](space_tests/test_submit_api.py#L352-L359)). Before that, `primo submit` pre-checks the file locally and refuses with the exact weights — "the file weighs X, and the Space takes Y at most" — so the failure never costs a round trip ([cli.py](src/primomics/cli.py#L300-L302), [cli.py](src/primomics/cli.py#L310-L315)).

| Limit | Value | Enforced at |
|---|---|---|
| Submissions per account / 24 h | 4 | `run_submission` gate, rolling window on published rows |
| Submission file size | 500 MB | `launch(max_file_size=...)` + CLI pre-check |
| Institution length | ≥ 3 letters | `run_submission` field gate |
| Method description | ≥ 50 characters | `run_submission` field gate |
| Concurrency | 1 submission at a time | shared `SUBMISSIONS` queue |

These constants are mirrored in the package (`MAX_FILE_BYTES`, `MIN_INSTITUTION_LETTERS`, `MIN_METHOD_LENGTH`) so the CLI can pre-validate without a network call ([submit.py](src/primomics/submit.py#L22-L29)), and tests enforce cross-module equality of every constant ([test_submit_api.py](space_tests/test_submit_api.py#L336-L343)). Even the public prose is pinned: a test reads `pages/submit.md` and asserts it states "4 submissions in 24 hours" and "500 MB", so documentation cannot drift from behavior ([test_submit_api.py](space_tests/test_submit_api.py#L345-L350), [submit.md](space/pages/submit.md#L44-L45)).

Sources: [submit_api.py](space/submit_api.py#L41-L51), [app.py](space/app.py#L1180-L1192), [cli.py](src/primomics/cli.py#L300-L315), [submit.py](src/primomics/submit.py#L22-L29), [test_submit_api.py](space_tests/test_submit_api.py#L336-L359)

## One Submission at a Time: The Shared Queue

`SUBMISSIONS` is not a queue object but a Gradio **concurrency id**: the string `"submissions"` is passed as `concurrency_id` both to the form's event chain (`run_btn.click(...).then(evaluate, ..., concurrency_id=SUBMISSIONS)`) and to `gr.api(route(run_submission), api_name="submit", concurrency_id=SUBMISSIONS)` ([submit_api.py](space/submit_api.py#L44), [app.py](space/app.py#L1116-L1137)). Gradio serializes all events sharing an id, so while one submission is being scored, the next waits — whichever door it entered through. This matters because a single submission triggers two full scoring passes (the plain embedding, then the same embedding concatenated with the HVG reference), roughly doubling the work ([app.py](space/app.py#L632-L683), [submit.md](space/pages/submit.md#L66-L69)).

The contract is verified end-to-end: a test fixture launches a real Gradio server with the endpoint registered exactly as in production, submits a file through `gradio_client`, and confirms the file reaches the scorer through the upload pipeline ([test_submit_api.py](space_tests/test_submit_api.py#L362-L387)). A complementary test posts a raw payload marking a Space-internal file path as if uploaded, and confirms both the marker check in `route()` and Gradio's own upload verification refuse it — no arbitrary file of the Space can be smuggled in ([test_submit_api.py](space_tests/test_submit_api.py#L268-L282), [test_submit_api.py](space_tests/test_submit_api.py#L390-L399)).

Sources: [submit_api.py](space/submit_api.py#L44), [app.py](space/app.py#L1116-L1144), [test_submit_api.py](space_tests/test_submit_api.py#L362-L399)

## What the CLI Does With the Reply

`primo submit` runs every local check first — file schema, size, token presence — with `--dry-run` executing the checks while sending nothing ([cli.py](src/primomics/cli.py#L310-L315), [cli.py](src/primomics/cli.py#L446-L453)). On receiving the reply, it maps statuses onto the package-wide error taxonomy: `refused` raises `SubmissionError` (your input must change), anything other than `published` raises `EvaluatorError` (our side), and the submission id is logged on success ([cli.py](src/primomics/cli.py#L321-L339)). The `main()` entry point converts these into exit codes 1 and 2 respectively, with 0 for success ([cli.py](src/primomics/cli.py#L467-L484)).

> [!TIP]
> The status/exit-code split encodes *retryability*: exit 1 means fix something and resend; exit 2 means retry later unchanged. Scripts can therefore distinguish "my file is bad" from "the Space is down" without parsing messages.

Sources: [cli.py](src/primomics/cli.py#L300-L339), [cli.py](src/primomics/cli.py#L467-L484), [submit.py](src/primomics/submit.py#L64-L70)

## The Contract Is Enforced by Tests, Not Convention

The strongest guarantee on this page is that the endpoint↔client contract cannot drift. Tests parse the client's source with `ast` to extract the exact keyword names it passes to `predict` and the constants it defines, then assert they equal the endpoint's fields and the Space's limits ([test_submit_api.py](space_tests/test_submit_api.py#L53-L75), [test_submit_api.py](space_tests/test_submit_api.py#L151-L163), [test_submit_api.py](space_tests/test_submit_api.py#L336-L343)). This is part of a broader parity discipline between the package and the Space — see [Code Parity Between Package and Space](25-code-parity-between-package-and-space) and [Testing Strategy for Package and Space](24-testing-strategy-for-package-and-space).

Sources: [test_submit_api.py](space_tests/test_submit_api.py#L53-L163), [test_submit_api.py](space_tests/test_submit_api.py#L336-L359)

## Where to Go Next

- To prepare an embedding file and submit it end-to-end: [Submitting Embeddings to the Leaderboard](5-submitting-embeddings-to-the-leaderboard)
- For the file schema the gate validates: [Submission Format and Validation Checks](17-submission-format-and-validation-checks)
- For where published rows land and how board versions pin them: [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning)
- For the full exit-code taxonomy behind the table above: [Error Taxonomy and Exit Codes](23-error-taxonomy-and-exit-codes)
- For how the Space renders and serves these endpoints: [Gradio App Architecture](19-gradio-app-architecture)