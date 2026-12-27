

Every score PRIMO publishes lives in a private Hugging Face dataset repo, and every board a visitor sees is a filtered, pinned projection of that repo. This page explains the two structures that make the leaderboard reproducible and safe under concurrent writes: the **append-only results ledger** (`space/results.py`) and **board versions** (`space/versions.py` + `space/versions.yaml`). Together they answer three questions: where scores are stored, which harness scored them, and how a new benchmark release inherits the old one's entries without asking anyone to resubmit. This page covers the Space-side persistence layer; the scoring semantics of the rows themselves are documented in [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol) and ranking in [Bradley-Terry Elo Ranking](13-bradley-terry-elo-ranking).

The design rests on one deliberate asymmetry: the ledger is **history-preserving** (appends never overwrite rows), while boards are **version-scoped** (a board shows only rows whose `version` column matches). The `latest_only` projection is applied at render time, never at write time — so nothing submitted is ever lost, and a rescore can rebuild any board from the archive.

```mermaid
flowchart LR
    subgraph HF["Private Hub dataset repo (RESULTS_REPO)"]
        CSV["task_results.csv<br/>+ submissions.csv<br/>(append-only ledger)"]
        ARCH["models/&lt;sub_id&gt;/<br/>submission file + manifest.json"]
        REF["baselines/HVG-1200-genes/<br/>submission.parquet"]
    end
    subgraph CODE["space/ code"]
        V["versions.yaml + versions.py<br/>CURRENT, VERSIONS<br/>pins: data, labels, reference"]
        RES["results.py<br/>read/append/version_rows"]
        LB["leaderboard.py<br/>latest_only projection"]
        APP["app.py<br/>hash-gated page cache"]
        RSC["rescore.py<br/>version migration tool"]
    end
    VIS["Visitor"] -->|"&version=0.1 (read-only)"| APP
    SUB["Submitter"] -->|"score + append"| RES
    RES -->|"append at parent_commit"| CSV
    RES -->|"archive + manifest"| ARCH
    V -->|"pins reference commit"| REF
    APP -->|"version_rows + latest_only"| LB
    RSC -->|"read old-version rows,<br/>re-score archives at current pins"| CSV
```

The three pinned repos in the diagram correspond exactly to the three commit fields every version carries. Understanding that mapping first makes the rest of the page mechanical: `data` pins the public task data, `labels` pins the private task registry, and `reference` pins the HVG features every submission is concatenated with.

Sources: [results.py](space/results.py#L1-L51), [versions.py](space/versions.py#L1-L12), [versions.yaml](space/versions.yaml#L1-L9)

## The Ledger: Two CSVs, One Owner

The ledger lives in a single private dataset repo (`RESULTS_REPO`, imported from `evaluator.py`) and consists of two CSVs: `task_results.csv`, one row per scored task, and `submissions.csv`, one row of private contact metadata per submission. Keeping the schema in `results.py` — not in `app.py` — gives it one owner, and lets the baseline publisher append rows without importing Gradio. The results row carries the score payload (`score`, `repeat_scores`, `diagnostics` as JSON), the public credits (`institution`, `is_author_submission`, `paper_link`), the private owner (`hf_username`), the submission identity (`submission_id`, `submitted_at`), and the scoping keys (`is_baseline`, `version`).

| File | Grain | Purpose | Key columns |
|---|---|---|---|
| `task_results.csv` | one row per `(submission, task)` | public leaderboard content | `model_name`, `task_id`, `score`, `repeat_scores`, `diagnostics`, `submitted_at`, `is_baseline`, `hf_username`, `institution`, `is_author_submission`, `paper_link`, `submission_id`, `version` |
| `submissions.csv` | one row per submission | private contact metadata | `model_name`, `submitted_at`, `hf_username`, `institution`, `is_author_submission`, `submission_id`, `email`, `paper_link`, `hf_model_link`, `notes` |

Two policy columns deserve attention because they encode trust rules rather than data. `is_baseline` marks entries PRIMO produced itself (log-normalized expression, whole or cut to top-variable genes); baselines are **ranked in place, never pinned**, because hiding a foundation model losing to an information-rich expression baseline would defeat the board's purpose. `hf_username` privately records who claimed a model name: since the board keeps each name's **latest** rows, an unowned name would let any third party supersede a ranked entry by sending a one-task file under that name. `owner_of` therefore ignores baselines (they live in their own namespace) and returns the owner of the last non-baseline, owned row for a name.

Sources: [results.py](space/results.py#L66-L116), [results.py](space/results.py#L184-L196), [results.py](space/results.py#L7-L23)

## Append Mechanics: Optimistic Concurrency on the Hub

Both the Space and the maintainer tool `rescore.py` append to the same CSV files, so a concurrent-append protocol is not optional — it is the correctness guarantee of the ledger. The implementation (`_append_csv`) is a compare-and-swap loop over Hub commits: read the repo's head commit, download the CSV **at that exact commit**, concatenate the new rows, and upload the whole file with `parent_commit=head`. The Hub refuses an upload whose parent commit is no longer the repo head with HTTP 412 Precondition Failed; the loop then re-reads at the new head and retries, up to `WRITE_ATTEMPTS = 3`. Only after three lost races does it raise an `EvaluatorError` telling the caller the rows were not saved — it never silently drops them.

```mermaid
sequenceDiagram
    participant A as Writer A (Space)
    participant H as Hub (results repo)
    participant B as Writer B (rescore)
    A->>H: dataset_info() → head=c1
    A->>H: upload(full file, parent_commit=c1)
    B->>H: dataset_info() → head=c1
    B->>H: upload(full file, parent_commit=c1) → 412
    B->>H: dataset_info() → head=c2 (contains A's rows)
    B->>H: upload(c2 file + B rows, parent_commit=c2) ✓
```

Read-side symmetry matters as much as write-side atomicity. `read_csv` returns an empty table when the file does not exist (the first submission bootstraps the repo), but a **failed** Hub request raises rather than degrading — an append must never replace a populated file with its new rows alone. Relatedly, `read_results` is a composition of normalization functions applied in a fixed order, so a partially-written CSV read mid-append still normalizes cleanly.

Sources: [results.py](space/results.py#L46-L50), [results.py](space/results.py#L315-L332), [results.py](space/results.py#L335-L350), [results.py](space/results.py#L353-L376), [results.py](space/results.py#L488-L507)

> [!TIP]
> The `extended(head)` callback pattern in `_append_csv` is what makes the retry loop safe: each attempt re-derives the merged file from a fresh read of the current head, so a retry can never resurrect stale rows. When extending this ledger, always pass the merge as a callback of the head commit — never capture a DataFrame from outside the loop.

## Schema Evolution: Normalizers as a Compatibility Layer

The CSV columns were added over time (ownership, institutions, paper links, submission ids, versions), and rows written before a column existed carry **no column at all** — not a null. Rather than migrating the file in place, every reader normalizes the frame through a chain of `with_*` functions, each guaranteeing one column with a defined empty-value semantics. This keeps the append path write-only and lets legacy rows participate in every downstream operation with explicit, tested defaults.

| Normalizer | Guarantees for legacy rows | Rationale |
|---|---|---|
| `with_baseline_flag` | `is_baseline = False` | CSV round-trips may yield bool, `"True"`/`"False"` strings, or nothing; must collapse to real bool before ranking |
| `with_owner` | `hf_username = ""` (unclaimed) | an absent owner must mean unclaimed, not "anyone" |
| `with_institution` | falls back to legacy `team` value | historical `team` values are read as institutions; explicit `institution` wins |
| `with_submission_id` | `""` (ordering falls back to `"legacy:" + timestamp`) | deterministic ordering for `latest_only` |
| `with_version` | `""` | legacy rows are shown on **no** board (see below) |
| `with_paper_link` / `with_author_submission_flag` | `""` / `False` | missing legacy public credits stay private/unverified |

Sources: [results.py](space/results.py#L31-L33), [results.py](space/results.py#L119-L181), [leaderboard.py](space/leaderboard.py#L122-L140), [test_results.py](space_tests/test_results.py#L156-L193)

## Board Versions: Release-Pinned Reproducibility

A **board version** is a minor release of primo-eval: version `0.1` is scored by the `v0.1.x` releases. Its purpose is to freeze everything a score depends on: each `Version` pins three Hub commits — `data` (public data repo), `labels` (private labels repo), `reference` (results repo, holding the HVG features) — plus its release tag, opening date, and a one-line `notes` shown to every visitor. A push to any of these repos therefore changes **no score** until a release opens a new version; this is the leaderboard-side twin of the package-level pinning described in [Lockfiles, Hashes, and Pinned Revisions](16-lockfiles-hashes-and-pinned-revisions).

`versions.yaml` is the single source of truth, and `load_versions` enforces three invariants at import time: no version number listed twice, `current` must be one of the listed versions, and every value must be a YAML string — `_quoted` deliberately refuses values YAML would parse as numbers or dates, because `0.10` unquoted would become `0.1` and silently collide with a different version. A cross-file test closes the loop: the current version's number must equal the **minor version of the package** in `pyproject.toml`, so bumping the package and opening a board version cannot drift apart. `CURRENT` and `VERSIONS` are module-level constants, loaded once — every process (Space, rescore, tests) reads the same registry.

| Field | Example (`0.1`) | What it pins |
|---|---|---|
| `number` | `"0.1"` | version identity; stamped into every row this harness writes |
| `release` | `"v0.1.0"` | the release tag family that scores it |
| `opened` | `"2026-10-19"` | when the version opened |
| `data` | `4b5aaaf…` | commit of the public data repo |
| `labels` | `b5cd56f…` | commit of the private labels repo |
| `reference` | `6f3e0b3…` | commit of the results repo (HVG-1200 features) |
| `notes` | "First board version: 70 tasks…" | shown to visitors on the board |

Sources: [versions.py](space/versions.py#L22-L40), [versions.py](space/versions.py#L43-L57), [versions.yaml](space/versions.yaml#L1-L9), [test_versions.py](space_tests/test_versions.py#L57-L87)

## Where Versions and the Ledger Meet

The version system binds to the ledger at exactly three points, each one line of code with a strong invariant. **On write**: `task_rows` stamps every row with `VERSION: CURRENT.number`, so a row's version is always the harness that scored it — there is no path to write a row into an old version. **On read**: `version_rows(df, number)` filters the ledger to one version's rows; a board shows only its own version, and legacy rows (empty version) appear on no board. **On reference data**: `fetch_hvg_reference` downloads the HVG features at `CURRENT.reference`, so a newly uploaded reference file is used only once a release pins it.

One subtlety protects the filter from type coercion: `read_csv` forces `dtype={VERSION: str}`, because pandas would otherwise read a `version` column containing `0.10` as the float `0.1` and the equality filter would misroute rows. The test suite pins all three behaviors: version separation (including legacy-empty routing), current-version stamping on new rows, and text round-tripping of `0.10`.

Sources: [results.py](space/results.py#L152-L160), [results.py](space/results.py#L290-L312), [results.py](space/results.py#L258-L270), [results.py](space/results.py#L332), [test_results.py](space_tests/test_results.py#L276-L307), [test_results.py](space_tests/test_results.py#L341-L348)

## Serving Versioned Boards: Hash-Gated Caching and Read-Only History

The Space renders boards from `PageState` tuples — registry at the version's pins, boards built from it, and `version_rows(read_results(...), version.number)`. Two mechanisms keep this cheap and consistent. First, `_pages` asks the Hub **only for the hash** of the results file (`results_hash` returns the etag and commit hash in one metadata request); pages are rebuilt only when the hash changed, and rows are downloaded at the hash's commit, so a failed download can never silently substitute an older copy. Unhealthy states degrade instead of crashing: a failed fetch yields empty structures ("come back later"), and such pages are never cached — the next visit retries.

Second, closed versions are first-class URL citizens: `&version=<number>` renders that version's registry at its pinned commits and the rows it scored, **read-only** — Submit always operates on the current version. The per-version page cache is keyed by version number (`PAGES_BY_VERSION`), so a visitor browsing the historical board never invalidates the live board's cache. This URL behavior is the user-visible half of versioning; its request-level plumbing is covered in [Gradio App Architecture](19-gradio-app-architecture) and [Submission API and Rate Limits](20-submission-api-and-rate-limits).

Sources: [app.py](space/app.py#L10-L13), [app.py](space/app.py#L391-L427), [app.py](space/app.py#L443-L495), [results.py](space/results.py#L476-L485)

> [!TIP]
> The read path never trusts the Hub cache for consistency: `results_hash` raises an `EvaluatorError` if the Hub returns no etag **or** no commit hash, rather than falling back to a latest-commit read. If you add a new read entry point to the ledger, route it through the same etag+commit discipline — the "rebuild only on change" optimization is only sound if the hash and the read are the same commit.

## Version Migration: The Rescore Tool

A new board version opens **empty** — its harness has scored nothing yet. `rescore.py` is the maintainer tool that fills it from the archive: every submission's embedding file and a privacy-preserving manifest (name, submission id, modality, representation, sha256, shape counts — no sample identifiers) are stored under `models/<submission_id>/` at submission time, precisely so a rescore needs no resubmission. An entry is *live* when it holds the latest row of a slot of the old version, on a task that still exists; each live entry becomes a `Carry` that is re-scored at the current pins, plain and `+ HVG`, keeping its model name, submission id, credits and the archive's `submitted_at`, and receiving the current version stamp.

```mermaid
flowchart TD
    S["rescore --from 0.1<br/>(refuses --from CURRENT)"] --> R["read_results + version_rows:<br/>old rows (0.1), new rows (0.2)"]
    R --> M["list models/&lt;sub_id&gt;/manifest.json<br/>from results repo"]
    M --> C["carried(): latest_only(old)<br/>∩ still-existing tasks<br/>→ Carry list + orphans (no archive)"]
    C -->|"--dry-run"| STOP["print plan, exit"]
    C --> SC["_score_carries():<br/>download archive → drop retired datasets<br/>→ score_all at current pins (plain + HVG)"]
    SC --> L{"lost_tasks?<br/>(a held task got no row)"}
    L -->|"yes, any entry"| FAIL["SystemExit: nothing published;<br/>rerun with --models to keep the rest"]
    L -->|"no"| P["--publish: append_results(rows)<br/>→ stamped with CURRENT.number"]
```

Three rules make the migration safe to run repeatedly. **Task-set inheritance**: an entry keeps the tasks its old rows covered that still exist, **plus the tasks the new version adds** (`task_ids - old_ids` computed against the old version's own pinned registry); `--all-tasks` widens this to every task the file covers. **Idempotence**: a submission is re-scored only on tasks where the current version holds no row of its entry from the same time or later (`_open_rows` compares each manifest's `submitted_at` against the newest row already in the new version per slot), so a second run after deploy picks up only submissions made in between. **Atomicity on failure**: any entry that errors, or loses a task it previously held, aborts the run before anything is published — the rows list is only appended with `--publish`, and partial publication requires an explicit `--models` subset. `--from legacy` reads the rows written before versions existed (empty-version rows).

| Flag | Effect |
|---|---|
| `--from <version>` (required) | old version to migrate, or `legacy` for pre-version rows; refuses the current version |
| `--models NAME…` | restrict to these entries (also the recovery path after a failed run) |
| `--all-tasks` | score every task each file covers, not just held + newly added |
| `--checkpoint-dir` | checkpoint storage for long scoring runs |
| `--out rows.csv` | write computed rows to a file instead of nothing |
| `--dry-run` | list the Carry plan; score nothing |
| `--publish` | append the rows to the leaderboard (requires `HF_TOKEN`) |

Sources: [rescore.py](space/rescore.py#L1-L32), [rescore.py](space/rescore.py#L88-L142), [rescore.py](space/rescore.py#L154-L224), [rescore.py](space/rescore.py#L249-L306), [rescore.py](space/rescore.py#L309-L343), [rescore.py](space/rescore.py#L381-L461), [results.py](space/results.py#L379-L454)

## Invariants Summary

The whole subsystem reduces to a handful of test-enforced invariants. They are worth internalizing as a checklist before touching any of these files, and they map one-to-one onto `space_tests/test_results.py`, `test_versions.py`, and `test_rescore.py` (strategy in [Testing Strategy for Package and Space](24-testing-strategy-for-package-and-space)).

| Invariant | Enforced by | Test |
|---|---|---|
| Appends never lose rows under concurrency | `parent_commit` CAS + 3 retries, then explicit error | `FakeResultsRepo` race tests |
| Every new row carries `CURRENT.number` | `task_rows` stamping | `test_scored_rows_are_tagged_with_the_current_version` |
| A board shows only its own version's rows; legacy rows on no board | `version_rows` filter | `test_a_version_keeps_only_its_own_rows` |
| Versions round-trip as text (`0.10` ≠ `0.1`) | `dtype={VERSION: str}` + `_quoted` refusal | `test_versions_are_read_back_as_text`, `test_an_unquoted_number_is_refused` |
| Current version is listed, unique, and equals the package minor version | `load_versions` validation + `pyproject.toml` check | `test_versions.py` |
| HVG features read at the version's pinned `reference` commit | `fetch_hvg_reference(revision=CURRENT.reference)` | `test_the_hvg_reference_is_read_at_the_commit_of_the_current_version` |
| Rescore failure ⇒ nothing published | buffered rows + `--publish` gate | `lost_tasks` + `SystemExit` path |
| Archives rescore reads are the archives the Space wrote | shared `archive_paths` helper | `test_a_submission_is_archived_where_the_rescore_reads_it` |

Sources: [test_results.py](space_tests/test_results.py#L289-L374), [test_versions.py](space_tests/test_versions.py#L31-L87), [rescore.py](space/rescore.py#L298-L343), [results.py](space/results.py#L353-L376)

## Where to Go Next

For how a version's task set is carved into rankable boards, continue with [Board Composition and Coverage Rules](14-board-composition-and-coverage-rules); for how the version-pinned registry and data repos are fetched and locked, see [Lockfiles, Hashes, and Pinned Revisions](16-lockfiles-hashes-and-pinned-revisions). The write path that feeds the ledger — validation, rate limits, and the `run_submission` entry point — is documented in [Submission API and Rate Limits](20-submission-api-and-rate-limits), while the rendering pipeline that consumes `PageState` is covered in [Gradio App Architecture](19-gradio-app-architecture). If you plan to change scoring code across both the package and the Space, read [Code Parity Between Package and Space](25-code-parity-between-package-and-space) first, since a scoring change is exactly what forces a new board version.