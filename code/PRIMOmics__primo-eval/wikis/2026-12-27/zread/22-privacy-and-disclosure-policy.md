

PRIMO is a *blind* benchmark, and that claim is only as strong as the code that enforces it. This page documents the repository's two intertwined commitments: **privacy** (what submitter data and hidden labels are stored, where, and who can read them) and **disclosure** (what the public pages are allowed to show about tasks, cohorts, and entries). Everything here is derived from the enforced code paths of the Space — the `space/` Gradio application, its persistence layer, and its render layer — not from aspirational policy text alone.

The core architectural answer, verified across `evaluator.py`, `results.py`, `app.py`, and `render.py`, is a **three-repository split with a projection-only public surface**: one public data repo, two private repos, and a website that renders only a sanitized slice of the private ledger.

## The Privacy Architecture: Three Repositories and a Projection

The Hub-side data residency is fixed by three constants in the evaluator. `PRIMOmics/primo` is the public dataset submitters embed against; `PRIMOmics/primo-labels` holds the hidden per-task `labels.csv` and perturbation `targets.npz` files; `PRIMOmics/primo-results` receives every score, credit, contact field, and archived submission file.

Sources: [evaluator.py](space/evaluator.py#L76-L79), [evaluator.py](space/evaluator.py#L17-L21)

The decisive line is in the append path: `results.py` creates the results dataset with `private=True` before any write. Both CSV ledgers (`task_results.csv`, `submissions.csv`) and the archived submission files live in that one private repo. Nothing a submitter sends is ever uploaded to a public location.

Sources: [results.py](space/results.py#L353-L376)

```mermaid
flowchart LR
    subgraph caller["Submitter"]
        EMB["Embedding file<br/>dataset_id + sample_id + e0..en"]
        TOK["HF token"]
    end
    subgraph publiczone["PUBLIC repo: PRIMOmics/primo"]
        DATA["Omics data (H5AD)<br/>labels + folds for Public tasks"]
    end
    subgraph labelzone["PRIVATE repo: PRIMOmics/primo-labels"]
        HID["Hidden labels.csv<br/>targets.npz"]
    end
    subgraph reszone["PRIVATE repo: PRIMOmics/primo-results"]
        SUBS["submissions.csv<br/>email, notes, hf_username"]
        RES["task_results.csv<br/>scores + public credits"]
        ARCH["models/submission_id/<br/>raw file + manifest"]
    end
    subgraph site["Public website (projection only)"]
        BOARD["Leaderboard, Tasks,<br/>Method pages"]
    end
    EMB -->|gradio_client.handle_file| ARCH
    TOK -->|whoami: username only| SUBS
    RES -->|render: private columns stripped| BOARD
    SUBS -.->|never rendered| BOARD
    DATA -->|score-time reads| RES
```

The website is therefore not a mirror of the data — it is a **projection**. `app.py` fetches only the results file's hash from the Hub on a page load and rebuilds its in-memory pages when it changed; the pages themselves are built from the private ledger with the private columns never reaching the HTML.

Sources: [app.py](space/app.py#L32-L36), [results.py](space/results.py#L476-L485)

> [!TIP]
> Here, "public" means *rendered on the page*, not *downloadable*. Every persisted artifact — including the public-credit columns — sits in a single private dataset repo, and the visitor-facing tables are regenerated server-side from it. There is no public file a scraper could read to recover withheld fields.

## The Disclosure Contract: What the Public Pages May Show

The contract is stated twice — once as a machine-adjacent comment in `app.py`'s module docstring and once as a user-facing table on the About page — and both versions agree:

| Scope | Disclosed | Explicitly withheld |
|---|---|---|
| **Per task** | disease, tissue, therapeutic area, modality, what is predicted, class names, patient count (n), metric | study accession, which cohort hides behind the `dataset_id` |
| **In aggregate** | the public archives the cohorts sit in, and their licences | per-cohort citation |
| **Public tasks** (exception) | labels, evaluation folds, post-treatment responses, and the `dataset_id` each is scored on | nothing — this is deliberate |
| **Never** | study accessions, the `dataset_id`-to-cohort map, Hub keys, per-sample labels, pairing identifiers, post-treatment responses | — |

Sources: [app.py](space/app.py#L16-L28), [about.md](space/pages/about.md#L104-L123)

The rationale for the strictest rule is a re-identification chain: naming the accession behind `d002` would put every hidden label **one GEO download away**, because a published study ID makes the cohort easy to reconstitute. This is why the About page can honestly say "the biology does not stay hidden, the cohorts do" while the tasks page still shows clinical context.

Sources: [app.py](space/app.py#L24-L28), [about.md](space/pages/about.md#L121-L123)

The **Public-task exception** is the one sanctioned leak: tasks tagged `Public` have their labels, folds, and responses published in the open data repo, and the UI marks them with a `Public` chip so readers know a model *may* have been trained on them. The board system even exposes a `without_public` filter so views can exclude them.

Sources: [about.md](space/pages/about.md#L110-L112), [render.py](space/render.py#L80-L83), [app.py](space/app.py#L107-L114)

## Provenance Collapsing in the Render Layer

The contract is enforced where pages are built, not where data is stored. `render.py` states two rendering rules up front: every registry- or submission-derived string goes through `html.escape` (model names become table cells and column headers), and private legacy `hf_username` values stay hidden while new submissions publish only institution, author flag, and paper link.

Sources: [render.py](space/render.py#L9-L21)

Three concrete mechanisms implement the "never" column of the contract:

- **Citation is dropped at the render boundary**: the Tasks page renders task rows with the comment "Provenance is never shown," and its tooltip exposes clinical context (description, diseases, patient counts, tissue, outcome) but no cohort identity.
- **Only validated links become links**: a paper link is rendered clickable only if `urlparse` confirms an `http`/`https` scheme with a netloc, and the URL is escaped with attribute-quoting before insertion.
- **Model cells carry metadata, not identity**: the `ModelCell` carries only `paper_link`, author flag, `+ HVG`/Baseline/Best-of-N chips — never the owner username.

Sources: [render.py](space/render.py#L447-L448), [render.py](space/render.py#L310-L336), [render.py](space/render.py#L199-L206), [leaderboard.py](space/leaderboard.py#L63-L94)

For contrast, the ranked table's full public column set is: Rank, Model, Institution, Elo, Mean rank, Submissions count, and one score column per category in its native metric. No email, no username, no notes, no Hub link ever appear.

Sources: [leaderboard.py](space/leaderboard.py#L494-L522)

## Submitter Identity: Public Credits vs. Private Fields

The ledger schema makes the split explicit — two CSVs, one private repo, two audiences:

| Field | `task_results.csv` | `submissions.csv` | Rendered on site |
|---|---|---|---|
| `model_name`, scores, `repeat_scores`, timestamps | ✔ | ✔ | ✔ (escaped) |
| `institution` | ✔ | ✔ | ✔ |
| `paper_link`, `is_author_submission` | ✔ | ✔ | ✔ (link validated) |
| `hf_username` (owner) | ✔ | ✔ | ✘ stays hidden |
| `email` | ✘ | ✔ | ✘ |
| `notes` (method description), `hf_model_link` | ✘ | ✔ | ✘ |
| `submission_id`, `version` | ✔ | ✔ | implicitly (ordering/version views) |

Sources: [results.py](space/results.py#L66-L95), [results.py](space/results.py#L510-L523)

The `hf_username` column deserves its own explanation, because it looks contradictory: a "private" field inside the public-facing results file. Its purpose is **anti-takeover, not surveillance**. The board keeps each name's latest rows per task, so without a recorded owner, anyone could supersede another team's ranked entry by sending a one-task file under their model name. The Submit form refuses names someone else claimed (`owner_of` ignores baselines, which live in their own namespace), and the user-facing rules state it plainly: *a name belongs to whichever HF user submitted it first; nobody else can write under it*.

Sources: [results.py](space/results.py#L14-L20), [results.py](space/results.py#L178-L197), [submit.md](space/pages/submit.md#L59-L64)

> [!TIP]
> The email and notes columns exist so maintainers can *read the method of each submission* — a disclosure obligation stated in the submission rules ("They can remove an entry, tag it as a Baseline…"). The maintainer's right to audit and moderate is the counterweight that makes blind scoring trustworthy, and it is disclosed to submitters at submission time ("By submitting, you accept these rules").

Sources: [submit.md](space/pages/submit.md#L47-L51)

## Credential Handling: Tokens Are Never Persisted

The `/submit` endpoint that `primo submit` calls touches exactly one piece of caller-secret data: the Hugging Face token. The documented flow is minimal by design — the endpoint passes the token to `whoami` to learn the account name, and **never stores it, logs it, or puts it in a message**. Only a non-empty string reaches `whoami`; anything else falls back to the Space's own token, which is why the endpoint refuses empty/non-string tokens up front.

Sources: [submit_api.py](space/submit_api.py#L3-L10)

Failure disclosure follows the same ownership principle as the rest of the system: a 401/403 from `whoami` is *your* problem ("Hugging Face refused the token. Log in again") and returns `REFUSED`; a timeout or 5xx is *our* problem, logged server-side as a warning with only the exception type and status — never the token — and returns `ERROR` with a retry message.

Sources: [submit_api.py](space/submit_api.py#L80-L105), [app.py](space/app.py#L29-L32)

```mermaid
sequenceDiagram
    participant C as primo submit (caller)
    participant A as submit_api route
    participant H as HF Hub whoami
    participant K as app run_submission
    participant R as results.py (private repo)
    C->>A: file + form fields + token
    A->>A: verify gradio.FileData marker
    A->>H: whoami(token) — name only, nothing retained
    H-->>A: username (401/403 = REFUSED, other = ERROR + server log)
    A->>K: path + fields + username
    K->>R: archive file + manifest, append both CSVs
    K-->>C: status + submission_id
```

The `gradio.FileData` marker check is a privacy control too: without it, a caller could point the endpoint at any file already inside the Space rather than an upload of their own.

Sources: [submit_api.py](space/submit_api.py#L12-L15)

## The Private Ledger: Archival, Manifests, and Retention

Every accepted submission leaves two traces in the private results repo. First, the raw embedding file is archived at `models/<submission_id>/submission…` alongside a **privacy-preserving manifest**: model name, submission id, timestamp, modality, representation, source format, SHA-256 digest, byte size, row count, embedding dimension, and per-dataset row counts. Note what the manifest deliberately omits — no sample identifiers, no embedding values, nothing that reconstitutes the file's content beyond aggregate shape.

Sources: [results.py](space/results.py#L388-L424), [results.py](space/results.py#L427-L454)

Second, the contact metadata row lands in `submissions.csv` — documented as persisting *"private contact metadata with matching public-credit fields"* — while scored rows land in `task_results.csv` with credits already normalized. Appends are optimistic-concurrency writes against the Hub (read at head commit, upload pinned to that parent, retry up to `WRITE_ATTEMPTS`), so concurrent submissions never lose rows; this matters for privacy auditability because the ledger is append-only history, not a mutable table.

Sources: [results.py](space/results.py#L510-L523), [results.py](space/results.py#L49-L53)

Abuse and volume controls double as data-minimization controls, shared by the web form and the API: 4 published submissions per account per 24 hours, 500 MB maximum file size, a minimum institution length, and a minimum method-description length of 50 characters.

Sources: [submit_api.py](space/submit_api.py#L38-L47), [submit.md](space/pages/submit.md#L44-L45)

One more private artifact: the `HVG-1200-genes` reference features used for the `<model> + HVG` companion entries live privately at `baselines/HVG-1200-genes/submission.parquet` in the results repo, read at the commit the board version pins.

Sources: [results.py](space/results.py#L44-L53), [results.py](space/results.py#L258-L270)

## Version Pinning as Disclosure

Transparency extends to *which* harness produced each number. Every persisted row records the board `version` whose code scored it; a board shows only its version's rows, and pre-versioning rows are shown on no board at all. Closed versions are exposed read-only via `?version=<number>` — registry at pinned commits plus the rows it scored — and the release machinery even computes when a version closed (the day its successor opened). Users are asked to cite the board version alongside the website, via the Cite button's BibTeX.

Sources: [results.py](space/results.py#L41-L48), [app.py](space/app.py#L5-L7), [render.py](space/render.py#L169-L172), [about.md](space/pages/about.md#L125-L128)

This makes the disclosure auditable end-to-end: a score on the site is traceable to a row, the row to a version, and the version to pinned Hub commits — the same pinning discipline documented for the data side.

Sources: [evaluator.py](space/evaluator.py#L17-L21)

## Failure Ownership and Security Disclosure

Two smaller disclosure policies round out the picture. Evaluation failures are attributed by owner: a malformed file tells the submitter exactly what to fix (a `SubmissionError`), while evaluator-side faults say "our side, please retry" and log the traceback privately rather than charging the failure to the submission. And security problems are never disclosed publicly — `SECURITY.md` directs reporters to the repo's private "Report a vulnerability" channel, visible only to admins.

Sources: [app.py](space/app.py#L29-L32), [evaluator.py](space/evaluator.py#L12-L15), [SECURITY.md](SECURITY.md#L1-L7)

| Failure type | Who owns it | Public message | Trace |
|---|---|---|---|
| Bad file / schema | Submitter | Exact fix instructions | Charged to submission |
| Hub fetch / bug | Maintainers | "Our side, please retry" | Logged server-side |
| Bad HF token | Submitter | Re-auth instructions | No token content logged |
| Security vulnerability | Admins only | Private report channel | Never in public issues |

## Reader's Map

The policies above sit at the end of the Leaderboard Space arc. The enforcement details live in their neighboring pages: the request path and its limits in [Submission API and Rate Limits](20-submission-api-and-rate-limits), the two-ledger schema and version lifecycle in [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning), how the pages are assembled in [Gradio App Architecture](19-gradio-app-architecture), the file-level checks that generate "fix this" messages in [Submission Format and Validation Checks](17-submission-format-and-validation-checks), what the public repo exposes in [Dataset Manifest and Hub Downloads](15-dataset-manifest-and-hub-downloads), and the error-taxonomy counterpart to failure ownership in [Error Taxonomy and Exit Codes](23-error-taxonomy-and-exit-codes).