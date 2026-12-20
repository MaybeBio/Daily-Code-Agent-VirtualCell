

This page documents the frontend run pipeline: what happens between pressing **Run on the model** and the moment a ranked gene prediction appears on screen. It covers the state machine in `src/live.js`, the pure request/result helpers in `src/live-utils.js`, the two interchangeable API transports (`src/api.js` for self-hosted servers, `src/hosted.js` for the gateway), the estimated progress UI, the result cards, and every export path (CSV, JSON, clipboard, share links, opt-in run sharing). Connection setup itself is documented in [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing) and [Hosted Mode & Session Gate](13-hosted-mode-and-session-gate); this page picks up once a connection exists.

Sources: [live.js](src/live.js#L1-L7), [live-utils.js](src/live-utils.js#L1-L4), [api.js](src/api.js#L1-L3), [hosted.js](src/hosted.js#L1-L3)

## Pipeline at a Glance

The panel is a self-contained factory: `createLive({ api, side, onResult, onState, onPoke, onRun, onPhase, onLook, onMode, onGene, placeOf, ... })` receives an API client and a sidebar DOM node, and communicates with the rest of the app exclusively through callbacks. This inversion is deliberate — the pipeline never imports the 3D scene, so `live.js` can be driven headlessly in tests, while `main.js` maps each callback onto scene commands. The run sequence below shows both the direct and hosted transports, which share one interface so the pipeline code is transport-agnostic.

```mermaid
sequenceDiagram
    participant U as Visitor
    participant L as live.js panel
    participant A as API client (direct or hosted)
    participant S as Model server / Gateway
    participant C as 3D scene (main.js)

    U->>L: submit form "Run on the model"
    L->>L: checkForm() — plain-words validation
    L->>C: onRun(form) — title "Asking the model…"
    L->>A: predict(buildRequest(form))
    alt Direct client (api.js)
        A->>S: POST /predict (Bearer key, long timeout)
        S-->>A: prediction JSON (blocking call)
    else Hosted client (hosted.js)
        A->>S: POST /runs → run id
        loop every 2 s
            A->>S: GET /runs/{id}
            S-->>A: queued / running / done
            A-->>L: onProgress(status) → queue line
        end
        S-->>A: done → result payload
    end
    A-->>L: resolve response
    L->>C: onPhase(false) → onResult(resp) → 900 ms → onPhase(true)
    L->>U: run card + ranked genes + CSV / JSON / link / share
```

Sources: [live.js](src/live.js#L25-L31), [main.js](src/main.js#L206-L232), [api.js](src/api.js#L81), [hosted.js](src/hosted.js#L108-L114)

## The Panel State Machine

Everything the panel shows derives from two state objects: `C` (the connection form) and `S` (the run state). `S.status` is a small enum — `idle`, `running`, `done`, `error`, `invalid` — plus a separate `S.offline` flag set when the entry `api.health()` probe fails. The `render()` function is the single writer of `side.innerHTML` and computes a *mode* attribute (`form`, `result`, `gene`, `compare`) that `main.js` also reads to re-fit the 3D cell on stage. This one-renderer design means there is no virtual DOM and no diffing: each state change produces a fresh, escape-safe HTML string.

| State / flag | Set by | Panel shows |
|---|---|---|
| `idle` | default, after cancel or "Change treatment" | form + live data sources |
| `running` | `run()` after validation passes | progress receipt with Stop button |
| `done` | response arrives | run summary (left) + prediction card (right) |
| `invalid` | `checkForm()` returns errors | "Check the form" receipt |
| `error` | any thrown `ApiError` except cancel | error receipt with targeted fixes |
| `offline` | `enter()` health check fails | retry receipt, or hosted down-view |

Sources: [live.js](src/live.js#L29-L31), [live.js](src/live.js#L334-L370), [live.js](src/live.js#L325-L330)

Entry into the panel follows a fixed boot order: `enter()` fires `onState("enter")`, calls `/health` (which also decides whether the share box is available via `h.share`), fetches `/datasets` once, and then builds the initial form either from **URL parameters** (a shared link) or from the first preset. A shared link fills the form but *never auto-runs* — the comment is explicit that "a run costs a free run," so nothing spends the visitor's quota without a click.

> [!TIP]
> `formFromParams` clamps the shared `cell` value to the dataset's real control-cell count and rejects any kind/dataset mismatch — a hostile link can only ever produce a valid-looking, runnable-shaped form, never an out-of-range request.

Sources: [live.js](src/live.js#L37-L57), [live.js](src/live.js#L48), [live-utils.js](src/live-utils.js#L265-L278)

## Shaping the Request

`live-utils.js` is deliberately DOM-free so every pure function is independently testable. `buildRequest(form)` converts form fields into the exact body the server expects: the perturbation kind picks which fields travel (drug name/SMILES/concentration, one or more genes normalized to uppercase, a cytokine gene, or free clinical text), the human `cell` number becomes a zero-based `cell_idx`, and `top_n` defaults to 12. `checkForm()` mirrors server-side validation in plain language *before* a byte leaves the page — concentration must contain a digit and a unit, gene knockdowns accept at most four genes with multi-gene allowed only on the Norman dataset, and the control cell must be an integer within the dataset's range.

| Request field | Origin | Rule |
|---|---|---|
| `dataset` | dataset select | must exist among the server's datasets |
| `perturbation` | kind-specific inputs | shape varies per poke kind; genes uppercased, split on whitespace/commas/plus |
| `cell_idx` | control-cell input | `(Number(form.cell) || 1) - 1`, floored at 0 |
| `top_n` | fixed | 12 direct; overridden to 30 when hosted, for a fuller download |
| `max_new_tokens` | answer-length select | `answerTokens()` clamps to 16–8192, default 1024 |
| `seed` | optional | only included when finite |
| `include_prompt` | `?details=1` flag | off by default ("the page is for people who do not read prompts"); the hosted gateway strips it regardless |

Sources: [live-utils.js](src/live-utils.js#L51-L69), [live-utils.js](src/live-utils.js#L71-L93), [live-utils.js](src/live-utils.js#L40-L49), [live.js](src/live.js#L88-L91)

The form itself is pre-seeded with three presets taken from the model card's own examples (Panobinostat, MYC knockdown, Vorinostat), and the four "poke" kinds are gated by `pokeAvailability()`: a kind is only clickable if at least one dataset of that kind actually ships control cells (`d.cells > 0`), and unavailable buttons carry an honest reason string ("Needs control cells that are not shipped yet"). Datasets are grouped into optgroups in a fixed kind order — drug, gene, cytokine, clinical — so the picker never reorders between visits.

Sources: [live-utils.js](src/live-utils.js#L5-L15), [live-utils.js](src/live-utils.js#L176-L183), [live-utils.js](src/live-utils.js#L31-L37), [live.js](src/live.js#L143-L145)

## Two Transports, One Interface

The pipeline talks to whatever client it was handed, and the two clients implement the *same method surface* (`health`, `datasets`, `sources`, `gene`, `predict`, `share`) so `live.js` cannot tell them apart except through the `api.hosted` flag. The direct client (`createClient`) is a thin fetch wrapper with per-call timeouts and status-code→error-kind mapping; its `predict` uses a blocking POST whose timeout stretches to 30 minutes for answers longer than 1,024 tokens. The hosted client instead creates a run and polls it — turning a long GPU generation into a sequence of cheap GETs that can report queue position.

| Aspect | Direct (`api.js`) | Hosted (`hosted.js`) |
|---|---|---|
| Run call | `POST /predict`, single blocking response | `POST /runs` → id, then `GET /runs/{id}` every 2 s |
| Auth header | `Authorization: Bearer <key>` | session token + `X-Device-Id` |
| Progress | none from server; bar is estimated | real `queued`/`running` status, position, `wait_seconds` |
| Cancellation | `AbortController` aborts the fetch | abort triggers `DELETE /runs/{id}` |
| Failure tolerance | fails on first network error | tolerates up to 3 consecutive offline polls before giving up |
| Extras | returns prompt when `include_prompt` | tracks `runs_left`; a 409 `active` response is reattached to the existing run id |

Sources: [api.js](src/api.js#L35-L82), [hosted.js](src/hosted.js#L65-L81), [hosted.js](src/hosted.js#L108-L114)

The hosted `poll()` loop is the piece that makes queueing visible to the pipeline: each poll result is forwarded through `onProgress`, `runs_left` updates surface as "N of 5 free runs left" in the connection bar, and a terminal `error`/`cancelled` status is rethrown as an `ApiError` so the panel's normal error path handles it. If the visitor hits Stop mid-poll, the abort listener fires the `DELETE` first and then throws a `cancelled` error, which `run()` silently swallows.

Sources: [hosted.js](src/hosted.js#L65-L81), [live.js](src/live.js#L103-L104), [live.js](src/live.js#L343)

## Progress, Waiting and Honesty

The server reports no generation progress, so the panel constructs an *honest estimate*: a 500 ms interval updates the elapsed-seconds readout and a progress bar driven by `runPct = min(92, 92 · (1 − e^(−secs / (typical / 2.2))))`. The bar eases toward 92 % and waits there — it never reaches 100 % before the answer arrives. The `S.typical` constant is *learned*: whenever a run finishes with `seconds.total > 5`, that duration becomes the timescale for the next run's curve, so regular visitors get progressively better estimates.

> [!TIP]
> The 92 % ceiling plus the "It is an estimate" framing is a UI-integrity pattern worth stealing: the bar communicates pace without ever asserting completion, so a slow GPU can never make the UI lie about being done.

Sources: [live.js](src/live.js#L81-L85), [live.js](src/live.js#L158-L168), [live.js](src/live.js#L96-L97)

Hosted runs layer real queue information on top: while `S.queue.status === "queued"`, the header switches to "Waiting for a free model server," the bar switches to indeterminate, and `queueText(p)` renders "You are number 3 in line. Estimated wait: about a minute." from the gateway's `position` and `wait_seconds`. Once the run starts, the label flips to "The model is writing its answer" and the estimated bar takes over. Cancellation at any point routes through `cancel()`, which aborts the controller, clears the tick interval, resets the cell-stage poke, and restores the title.

Sources: [live-utils.js](src/live-utils.js#L339-L346), [live.js](src/live.js#L161-L168), [live.js](src/live.js#L64-L72)

## Rendering the Result

When the response lands, `S.status` becomes `done` and `render()` switches to the two-pane layout: the **run card** on the left records what was run — treatment in plain words parsed out of the server's echoed `perturbation_text`, the assay label, the control cell line and index, wall-clock time, and the real control cell's id with its top five active genes. The **result card** on the right shows the ranked list: a one-line summary (`summarize`), a "knobs" line (`knobLine`), and two bar columns — turned up / turned down — where each bar width is scaled by `barScale()` to the largest change shown and each value is a natural-log fold change formatted by `fmtLfc` (e.g. `+2.41` / `−0.87`).

Sources: [live.js](src/live.js#L174-L182), [live.js](src/live.js#L192-L215), [live-utils.js](src/live-utils.js#L137-L141), [live-utils.js](src/live-utils.js#L131-L135)

The **before/after phase** is the pipeline's signature moment. Immediately on result arrival the panel sets `S.after = false`, calls `onPhase(false)` so `main.js` can show the untreated cell, and every numeric label renders as `0.00`. A 900 ms timer then flips `S.after = true` and calls `applyPhase()`, which toggles the card's CSS class and writes the real values back from each row's stored `data-v` attribute — no re-render, no layout jump, just the numbers "turning on" in sync with the cell. The segmented Before/After buttons can replay this transition manually at any time.

Sources: [live.js](src/live.js#L99-L102), [live.js](src/live.js#L301-L306), [live.js](src/live.js#L171), [main.js](src/main.js#L218)

Three drill-downs extend the result view. Clicking any gene name opens a **gene card** fetched from `/gene/{symbol}` (loading skeleton → facts → error states), combining the public database entry with the run's own predicted change for that gene and its chromosome/protein location from the mapping layer. The "Show all" button expands the list from 5 rows per direction to 99. And "See before and after side by side" swaps the left pane to a metrics view while `main.js` stages the cut-open comparison of control versus treated cell using the remembered `lastRun`.

Sources: [live.js](src/live.js#L295-L300), [live.js](src/live.js#L283-L293), [live.js](src/live.js#L186-L189), [live.js](src/live.js#L218-L222), [main.js](src/main.js#L221-L222)

## Scene Integration: the Callback Contract

`main.js` binds each lifecycle callback to a stage effect. `onRun` greys out the knocked-down gene on the cell, clears gene dots, and retitles to "Asking the model…" with the treatment description from `describeForm`. `onResult` is the heavy lifter: it feeds `top_changes.up` / `top_changes.down` to `scene.setGenes`, switches the view to "Cut open," retitles to "After {treatment}," flips the badge to "Live · not lab-checked," and fires `placeDots(r)` — the layer that pins gene names onto the 3D chromosomes from the shared locations table. `onLook` re-skins the cell whenever the dataset changes, using the `CELL_TYPE` table's per-cell-line tint, nucleus share, and size so a K562 cell visually differs from an A549 cell. `onPoke` plays a small looping animation for drug/cytokine/clinical treatments; gene knockdowns are expressed by muting the gene dot instead.

Sources: [main.js](src/main.js#L210-L230), [main.js](src/main.js#L220), [live-utils.js](src/live-utils.js#L202-L218), [live-utils.js](src/live-utils.js#L227-L233), [main.js](src/main.js#L50-L59)

The result object flowing through these callbacks is deliberately shape-normalized by the server layer: `n_up`, `n_down`, `genes_in_dataset`, `top_changes.up/down` (ranked `{gene, lfc}` pairs), `seconds` breakdowns, optional `control` cell metadata, and a `truncated` flag. When `truncated` is true the run card explains that the model "keeps listing genes for a very long time" and was stopped early, and hosted visitors get a button to switch to their own model for longer answers — the same honesty policy as the progress bar.

Sources: [live.js](src/live.js#L179-L180), [live.js](src/live.js#L196-L198), [live-utils.js](src/live-utils.js#L285-L292)

## Taking Results With You

Every result is exportable in four forms, all generated client-side from the same response object. `resultCsv()` writes a long format — one row per gene with `gene,direction,rank,predicted_change` plus dataset/treatment/control/model/date metadata — that opens cleanly in spreadsheets or pandas. `resultJson()` embeds the full request echo and the model's raw text. `summaryText()` is the clipboard variant. Filenames come from `downloadName()`, which slugifies the treatment description into `cellgemma-{treatment}-{date}.csv`.

Sources: [live-utils.js](src/live-utils.js#L308-L331), [live.js](src/live.js#L237-L245)

Two security/privacy details deserve attention. First, `csvCell()` prepends an apostrophe to any value starting with `= + - @ TAB` or CR — a direct mitigation of CSV formula-injection, because a treatment *name* is user input that a spreadsheet must never execute. Second, **shareable links carry only the treatment**: `formToParams()` serializes dataset, kind, cell and perturbation fields into the URL, and its doc comment states plainly that "never a key or a server address" travels in a link.

> [!TIP]
> The CSV-injection guard and the "never auto-run a shared link" rule are the same philosophy applied to two attack surfaces: anything a visitor can type or paste is data, never code — whether the executor is Excel or the model server.

Sources: [live-utils.js](src/live-utils.js#L301-L306), [live-utils.js](src/live-utils.js#L237-L257), [live.js](src/live.js#L48)

Finally, the opt-in **run share** box appears only when the server advertises `share` in its health payload, and `sendShare()` refuses to fire until the consent checkbox is ticked (setting `needconsent` with "Nothing was sent"). The payload is minimized to `{ dataset, perturbation, up, down, text, model }` plus an optional 500-character note — no name, no address — reflecting the data-minimization posture documented in [Privacy & Data Minimization](23-privacy-and-data-minimization).

Sources: [live.js](src/live.js#L44), [live.js](src/live.js#L248-L267), [api.js](src/api.js#L79)

## Errors and Recovery

Errors are typed at the transport boundary and rendered with targeted fixes. `ApiError.kind` classes every failure — `offline`, `timeout`, `loading`, `auth`, `busy`, `quota`, `invalid`, `notfound`, `cancelled`, `server` — and FastAPI `detail` payloads (string or validation-error arrays) are flattened into one readable line by `detailText()`. The hosted client adds header-derived context (`x-run-id`, `x-quota`) to errors so the panel can act on them.

| kind | Typical trigger | Panel reaction |
|---|---|---|
| `offline` | fetch rejected / server down | "Model not reachable" + Try again (`data-retry` re-runs `enter()`) |
| `timeout` | 15 s default, 240 s predict, 30 min long answers | "The model server took too long to answer." |
| `loading` | HTTP 503 | "The model is still loading." |
| `auth` | HTTP 401 | hosted: "Sign in again"; direct: open the key field |
| `quota` / `busy` | HTTP 429 | hosted: "Other ways to run" via `onMode` |
| `invalid` | HTTP 422 | form-level "Check the form" receipt |
| `cancelled` | user pressed Stop | silently ignored by `run()` |

Sources: [api.js](src/api.js#L5-L13), [api.js](src/live.js#L325-L330), [api.js](src/api.js#L60-L66), [hosted.js](src/hosted.js#L56-L61), [live.js](src/live.js#L328)

Two boot-time failures get dedicated views: if the health probe fails, the panel shows a "Model not reachable" receipt but keeps the three published examples working (the offline fallback documented in [Three Ways to Run](3-three-ways-to-run)); if the *hosted* service is down, a service-specific error view offers "Try again" and "Other ways to run" rather than pretending the pipeline is merely slow. After any completed run, `refreshStatus()` re-queries `/health` and updates the status pill via `statusText()` ("Live model · N predictions served"), keeping the surface truthful between runs.

Sources: [live.js](src/live.js#L50-L52), [live.js](src/live.js#L321-L323), [live-utils.js](src/live-utils.js#L143-L148), [main.js](src/main.js#L252-L258)

## Where to Go Next

The pipeline described here ends at the network boundary. What happens on the other side — how the request body becomes a model prompt, how the raw token stream is parsed into the ranked `{gene, lfc}` pairs this page renders — is covered in [Prompt Building & Output Parsing](15-prompt-building-and-output-parsing) and [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving). The hosted `POST /runs` + poll loop touches a FIFO queue with backend failover described in [FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover), and how the visitor reaches a server at all is the subject of [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing). The pure helpers in `live-utils.js` and the panel's DOM behavior are pinned by the unit tests referenced in [Browser & Unit Test Suite](28-browser-and-unit-test-suite).
