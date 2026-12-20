

The Anonymous Learnings Log is the hosted gateway's mechanism for recording *what* CellGemma was asked and *what* it answered — without ever recording *who* asked. It is job #5 of the gateway's five responsibilities: one append-only JSONL line per finished run, stored on the gateway host under `data/learnings/YYYY-MM-DD.jsonl`. This page explains the log's data model, its write path, the structural guarantees that keep it anonymous, and how to operate it. It sits between the queue machinery ([FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover)) and the user-facing privacy contract ([Privacy & Data Minimization](23-privacy-and-data-minimization)).

Sources: [learn.py](gateway/learn.py#L1-L2), [README.md](gateway/README.md#L15)

## Purpose and Design Stance

The entire design fits in the module docstring: the log exists "for learning how it is used," and "nothing here says who asked: no account, no device, no network address, and the time is only the day." This is a deliberate product decision, not an implementation accident — the user-facing privacy page promises that "the inputs and answers of each run are logged on our servers with no link to you," and the gateway code is built so that promise holds mechanically. The log answers questions like "which perturbation kinds are people trying?" and "how long do runs take?" — population-level questions that require run content but no identity.

Sources: [learn.py](gateway/learn.py#L1-L2), [index.html](privacy/index.html#L35), [index.html](privacy/index.html#L48)

## Where Logging Happens in the Gateway

Logging is a side effect of the scheduler's success branch — not of the HTTP handler and not a middleware. The flow is: a signed-in visitor submits `POST /runs`, the gateway builds a `Job` carrying identity fields (`owner`, `did`, `ip`) and the validated request payload (`job.body`), queues it, and a per-backend worker POSTs `job.body` to the GPU machine. Only when the backend returns HTTP 200 does the worker strip the `prompt` key from the response and, if the `learn` setting is enabled, call `learn.record()`. Failed, timed-out, and cancelled runs never reach this branch, so they are never logged — and quota refunds for those runs are handled separately by the usage store.

```mermaid
sequenceDiagram
    participant B as Browser
    participant A as app.py (FastAPI)
    participant S as Scheduler
    participant G as GPU Backend
    participant L as learn.record()
    participant F as learnings/2025-01-15.jsonl
    B->>A: POST /runs (session + device id)
    A->>S: Job(owner=hid, did=did, ip=ip, body=payload)
    Note over S: Identity lives ONLY in the Job object
    S->>G: POST /predict (backend key, job.body)
    G-->>S: 200 {model, text, up, down, prompt?}
    S->>S: res.pop("prompt", None)
    S->>L: record(data_dir, job.body, res, seconds)
    Note over L: Signature receives NO owner/did/ip
    L->>F: append one JSONL line (0600)
    S-->>A: result (no prompt)
    A-->>B: run view + result
```

Note the asymmetry in what each component receives: `app.py` sees the visitor's session and device headers to enforce quotas, the scheduler's `Job` carries scrambled identity for queue ownership and refunds, but `learn.record()` is called with only `job.body`, the stripped result, and elapsed seconds. Identity and content are separated at the call boundary.

Sources: [app.py](gateway/app.py#L258-L282), [scheduler.py](gateway/scheduler.py#L182-L199), [scheduler.py](gateway/scheduler.py#L27-L33)

## Anatomy of a Log Line

`learn.record()` projects the request and result onto an exact eleven-key row. Every field is optional-safe — keys are only included when their source value is not `None` — so the schema flexes with perturbation kind while remaining stable for analysis.

| Field | Source | Meaning |
| --- | --- | --- |
| `day` | UTC date (`time.gmtime`) | `YYYY-MM-DD` — the finest time granularity |
| `dataset` | `request.dataset` | Which dataset was queried (e.g. `tahoe`) |
| `cell_idx` | `request.cell_idx` | Which cell in the dataset |
| `perturbation` | whitelist of 6 keys | Only `kind`, `name`, `smiles`, `concentration`, `genes`, `gene`, `text` — present ones only |
| `sampling` | whitelist of 2 keys | `temperature`, `max_new_tokens` — present ones only |
| `model` | `result.model` | Model identifier reported by the backend |
| `text` | `result.text` | The model's textual answer |
| `up` / `down` | `result.up` / `result.down` | Predicted up/down-regulated genes |
| `truncated` | `result.truncated` | Whether generation hit the token cap |
| `seconds` | scheduler clock delta | Rounded wall time of the backend call |

A real row from the test fixture's fake backend looks like this (one line, pretty-printed here):

```json
{"day": "2025-01-15", "dataset": "tahoe", "cell_idx": 0,
 "perturbation": {"kind": "drug", "name": "Panobinostat", "concentration": "0.5 uM"},
 "sampling": {"temperature": 0.7, "max_new_tokens": 512},
 "model": "google/cellgemma-e4b", "text": "+MYC -TP53",
 "up": ["MYC"], "down": ["TP53"], "truncated": false, "seconds": 42.3}
```

Files are named by UTC day, so the directory layout is one file per calendar day: `learnings/2025-01-15.jsonl`, `learnings/2025-01-16.jsonl`, and so on.

Sources: [learn.py](gateway/learn.py#L13-L22), [learn.py](gateway/learn.py#L16), [test_gateway.py](gateway/tests/test_gateway.py#L379-L381), [helpers.py](gateway/tests/helpers.py#L68-L69)

## Anonymity by Construction

The log's anonymity is not a filter applied to data — it is an API boundary that makes identity *unavailable*. Three mechanisms combine:

**1. Signature isolation.** The `Job` dataclass carries `owner` (scrambled account id), `did` (scrambled device id), and `ip` (scrambled network address) — but `learn.record()`'s signature is `record(directory, request, result, backend_seconds, day)`. The call site at `scheduler.py#L195` passes `job.body` and `res` only. The function physically cannot log what it never receives. This contrasts sharply with the `Usage` store next door, whose SQLite tables `users`, `devices`, and `ips` exist precisely to hold scrambled-but-present identity for quota counting.

| | Learnings log (`learn.py`) | Usage store (`store.py`) |
| --- | --- | --- |
| Purpose | Understand how the model is used | Enforce run quotas and refunds |
| Format | Append-only JSONL, one file per day | SQLite (WAL mode), three counter tables |
| Identity | None — not even scrambled | Scrambled `hid`, `did`, and per-day `ip` |
| Content | Full request + model answer | Run counts only, never run content |
| Retention | No built-in pruning (operator policy) | IP rows pruned after 3 days |
| Read path | Shell on the host (`jq`, `grep`) | `sqlite3` — no admin screen exists |

**2. Day-granularity timestamps.** The row's `day` field is exactly 10 characters, and the test asserts `len(row["day"]) == 10` with the comment "a day, not a time." Time-of-day correlates strongly with individuals (a run at 03:47 from a small town is nearly a signature); a date is not. The only durations in the log are run lengths (`seconds`), which describe the model, not the person.

**3. Prompt exclusion.** The rendered prompt string is stripped from the backend response *before* logging and before returning to the browser (`res.pop("prompt", None)`), even though the request already sets `include_prompt: False` upstream. The test's fake backend deliberately returns `"prompt": "SECRET PROMPT"`, and the learnings test asserts that string never appears in the file — belt and braces, verified.

> [!TIP]
> The deepest pattern here is *capability exclusion*: `learn.record()`'s parameter list is the anonymization. Because identity never enters the function, no code path — not even a future bug — can leak it into the log. When building privacy-sensitive subsystems, design signatures so sensitive data cannot be passed in, rather than trusting call sites to filter it out.

Sources: [learn.py](gateway/learn.py#L1-L2), [learn.py](gateway/learn.py#L13-L18), [scheduler.py](gateway/scheduler.py#L189-L197), [scheduler.py](gateway/scheduler.py#L27-L33), [store.py](gateway/store.py#L1-L21), [app.py](gateway/app.py#L273-L276), [test_gateway.py](gateway/tests/test_gateway.py#L382-L386), [helpers.py](gateway/tests/helpers.py#L68-L69)

## The Write Path: Append-Only and Failure-Tolerant

The persistence layer is deliberately primitive: no database, no async machinery — just careful POSIX file handling. The directory `{data_dir}/learnings` is created with mode `0o700` (owner-only traversal), and each daily file is opened with `os.open(path, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o600)` — append-only, never readable by group or others. A module-level `threading.Lock` serializes writes so concurrent worker coroutines cannot interleave partial lines.

The failure contract is equally deliberate: the call site catches *only* `OSError` and passes. If the disk is full or the directory is unwritable, the visitor still gets their prediction — losing an analytics row must never cost a user their run. Note the asymmetry with the learn toggle: the check `if self.s.learn:` happens before the `try`, so a disabled log skips I/O entirely rather than writing and discarding.

> [!TIP]
> Because the gateway must run with `--workers 1` (the queue lives in memory, per `gateway/README.md`), the append-only JSONL design is safe by construction: one process, one lock, `O_APPEND` semantics. If you ever scale to multiple gateway processes, the learnings directory becomes a shared-write hazard — redirect `GATEWAY_DATA_DIR` to per-process volumes or collect logs externally instead.

Sources: [learn.py](gateway/learn.py#L10), [learn.py](gateway/learn.py#L23-L29), [scheduler.py](gateway/scheduler.py#L193-L197), [README.md](gateway/README.md#L31)

## Lifecycle: What Gets Logged and What Does Not

Three rules define the log's lifecycle, each with a dedicated test:

1. **Success only.** Logging happens on the backend's HTTP 200 branch. A run that fails (422, 500, timeouts), is cancelled, or is dropped by the sweeper never logs. This keeps the log a clean sample of completed model interactions. Verified by `test_failed_runs_are_not_logged`, which forces the fake backend to return 422 and asserts the `learnings/` directory does not even exist.
2. **Toggleable.** `GATEWAY_LEARN=0` disables the log at the settings level (the env parser treats anything other than `"0"` as on, default on). `test_the_log_can_be_switched_off` runs a complete successful request with `learn=False` and asserts no `learnings/` directory is created.
3. **No built-in retention.** Unlike the usage store — which actively prunes IP rows older than 3 days on every sweep — nothing in the gateway ever deletes or rotates learnings files. Retention, archiving, and deletion are entirely operator policy; the one-file-per-day layout exists partly to make that policy easy (`rm learnings/2025-01-15.jsonl`).

Sources: [scheduler.py](gateway/scheduler.py#L186-L197), [config.py](gateway/config.py#L41), [config.py](gateway/config.py#L60), [store.py](gateway/store.py#L69-L73), [test_gateway.py](gateway/tests/test_gateway.py#L389-L400)

## Verifying the Guarantees

The gateway's test suite treats the log's anonymity as a first-class assertion, not documentation folklore. The centerpiece, `test_the_anonymous_log_has_the_run_and_nothing_about_the_person`, performs a complete run with a Google token whose subject is `9988776655`, then inspects the raw file bytes and asserts:

- The row's key set is *exactly* the eleven documented fields — no extra keys can appear (`set(row) == {"day", "dataset", "cell_idx", "perturbation", "sampling", "model", "text", "up", "down", "truncated", "seconds"}`).
- None of six identity-bearing secrets appear anywhere in the file text: the Google subject id, the email, the display name, the OAuth client id, the device id, and the issued session token.
- The rendered prompt (`"SECRET PROMPT"` from the fake backend) is absent.
- File permissions are exactly `0o600`, and the timestamp is a 10-character date.

The README's test summary states this coverage explicitly: tests verify "that the usage database and the log hold nothing that identifies an" account. This is the pattern to emulate — anonymization claims backed by byte-level assertions on the artifact itself.

Sources: [test_gateway.py](gateway/tests/test_gateway.py#L360-L386), [test_gateway.py](gateway/tests/test_gateway.py#L389-L400), [helpers.py](gateway/tests/helpers.py#L26-L30), [README.md](gateway/README.md#L62)

## Operating the Log

Two environment variables govern the log, and both flow through `Settings` like every other gateway option:

| Variable | Default | Effect |
| --- | --- | --- |
| `GATEWAY_LEARN` | `1` (on) | Set to `0` to disable logging entirely — no directory is created |
| `GATEWAY_DATA_DIR` | `./data` | Parent directory; the log lives at `$GATEWAY_DATA_DIR/learnings/` |

There is no API endpoint to read the log — the endpoint list (`/config`, `/status`, `/auth/google`, `/me`, `/datasets`, `/genes`, `/gene/{symbol}`, `/sources`, `/runs`, `/runs/{id}`) contains nothing for learnings, interactive docs are disabled, and the README states plainly: "It has no admin screen." The intended read path is a shell on the gateway host:

```bash
# runs per perturbation kind today
jq -r '.perturbation.kind' data/learnings/$(date -u +%Y-%m-%d).jsonl | sort | uniq -c

# average run length over the last week
cat data/learnings/*.jsonl | jq -s '[.[].seconds] | add / length'
```

For retention, delete or archive whole day-files — there is no per-row deletion tool, by design (see next section).

Sources: [config.py](gateway/config.py#L39-L41), [config.py](gateway/config.py#L59-L60), [README.md](gateway/config.py#L48-L49), [README.md](gateway/README.md#L53), [README.md](gateway/README.md#L68)

## Privacy Commitments and Their Limits

The public privacy page translates the implementation into user promises: the log holds "the date (not the time), the dataset, the cell number, the treatment, the settings, the model's answer and how long it took," and explicitly "No account id, device, address or token is in it. Failed runs are not logged." It also states the honest consequence of true anonymity: "Because the log has no link to you, we cannot find or delete one person's entries on request" — and advises users, "Do not type anything personal into a treatment field." This is the trade-off in its final form: unlinkability means the operator *cannot* comply with per-person erasure, so the defense shifts to what users write into the logged fields. Self-hosted deployments sidestep this entirely, since runs go directly to the operator's own server and nothing passes through the hosted gateway. The full data-handling picture — what is kept, for how long, and what is never stored — is covered in [Privacy & Data Minimization](23-privacy-and-data-minimization).

Sources: [index.html](privacy/index.html#L48), [index.html](privacy/index.html#L52-L53), [index.html](privacy/index.html#L59)

## Key Takeaways

The Anonymous Learnings Log demonstrates a recurring architecture lesson: privacy properties are strongest when enforced by structure rather than discipline. Identity is quarantined in the `Job` object and excluded from `learn.record()`'s signature; timing is coarsened to a date; the prompt is stripped before persistence; the file layer uses owner-only permissions; and every claim is pinned by byte-level tests. For the adjacent pieces of this subsystem, continue with [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens) for how identity is scrambled before the `Job` is ever built, [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits) for the identity-*holding* counterpart store, [Configuration Reference](26-configuration-reference) for the full environment variable catalog, and [Python Test Layers & Markers](29-python-test-layers-and-markers) for how the gateway test rig is organized.