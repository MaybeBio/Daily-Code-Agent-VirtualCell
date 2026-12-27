

This page dissects how the Hugging Face Space in `space/` is built: the module composition around `app.py`, the in-memory page cache that keeps a page load to a single Hub hash check, the lazy-plus-warmed view rendering behind the leaderboard pills, the no-reload navigation layer, the submission pipeline shared by the web form and the `/submit` endpoint, and the ASGI middleware that owns the first paint. It assumes you have read [Architecture Overview](6-architecture-overview) and [Package and Space Code Split](7-package-and-space-code-split); scoring internals, rate limits, and the results ledger belong to their own pages and are only touched where the wiring demands it. The Space runs Gradio 6.30.0 on Python 3.13 with `hf_oauth` enabled and `app.py` as the entry file.

Sources: [README.md](space/README.md#L1-L13), [app.py](space/app.py#L1-L50)

## Layered Module Composition

`app.py` is deliberately an orchestration layer: it owns the `gr.Blocks` layout, the event graph, the caches and the launch flags, while the substantive work lives in sibling modules that it imports at the top of the file. Two of those modules are pure — `boards.py` derives `Board` objects (frozen dataclasses carrying slug, group, task ids and cohort statistics) from registry dicts with no Gradio, no network and no HTML, and `render.py` turns already-fetched data into `pm-*` HTML strings for `gr.HTML` blocks, escaping every string that originates from the registry or a submission. The Hub-facing modules — `evaluator.py` (scoring and registry fetches), `results.py` (the results CSV schema and optimistic-concurrency Hub IO), `submit_api.py` (the `/submit` route), and `versions.py` (pinned board versions) — are imported just as plainly, so the dependency graph is shallow and testable without a running Space.

```mermaid
flowchart TB
    MW["LoaderInPage middleware<br>injects loader into GET /"] --> APP["app.py<br>build_demo + event graph + caches"]
    APP --> RENDER["render.py<br>pure pm-* HTML"]
    APP --> BOARDS["boards.py<br>Board objects, pill choices"]
    APP --> LB["leaderboard.py<br>ranked + per-task tables"]
    APP --> EVAL["evaluator.py<br>score_all, registry fetches"]
    APP --> RESULTS["results.py<br>results/submissions CSVs on the Hub"]
    APP --> SUBAPI["submit_api.py<br>/submit route"]
    APP --> VERSIONS["versions.py<br>pinned versions"]
    RENDER --> BOARDS
    RENDER --> LB
    RESULTS --> EVAL
```

Sources: [app.py](space/app.py#L63-L143), [boards.py](space/boards.py#L1-L26), [render.py](space/render.py#L1-L28), [results.py](space/results.py#L1-L51)

| Module | Plane | Responsibility | Representative exports |
|---|---|---|---|
| `app.py` | Entry | Blocks layout, event graph, caches, ASGI middleware | `build_demo`, `run_submission`, `Pages` |
| `render.py` | Pure | Escaped HTML for `gr.HTML`, chips, loader, page links | `render_view`, `nav_html`, `page_loader` |
| `boards.py` | Pure | Registry dicts → `Board` objects, pill choices, views | `build_boards`, `view_board`, `Board` |
| `leaderboard.py` | Pure | Ranked and per-task tables, Elo ordering, cells | `ranked_table`, `per_task_table`, `ModelCell` |
| `evaluator.py` | Hub | Manifest/registry fetches, task scoring | `score_all`, `fetch_tasks_registry` |
| `results.py` | Hub | CSV schema, reads/appends against Hub commits | `read_results`, `append_results`, `results_hash` |
| `submit_api.py` | Hub | `/submit` endpoint, limits, token identity | `route`, `reply`, `SUBMISSIONS` |
| `versions.py` | Config | `versions.yaml` → pinned data/labels/reference commits | `CURRENT`, `VERSIONS`, `Version` |

Sources: [app.py](space/app.py#L63-L143), [boards.py](space/boards.py#L111-L129), [submit_api.py](space/submit_api.py#L41-L50), [versions.py](space/versions.py#L22-L57)

## Page State: One Build per Results Hash

The heart of the runtime is the `Pages` dataclass and its module-level cache `PAGES_BY_VERSION: dict[str, Pages]`, keyed by board version number. A `Pages` bundles the page state (registry-by-id, boards, results frame, `Version`) together with every query-independent render: hero, tasks table, about text, release history and contribute CTA. On a page load, `_pages` performs exactly one Hub call — `results_hash(TOKEN)` — and returns the kept pages untouched if the hash matches; only a changed hash triggers a full rebuild, and the rebuild reads the results at the commit of that hash so a failed download can never silently serve an older copy. The failure ladder is explicit: if the hash fetch fails, stale pages are shown; if a rebuilt page has an empty registry (an unreachable Hub), it is discarded and the previous pages are kept; `_page_state` itself catches any exception, logs the traceback, and returns empty structures so the page renders a "come back later" state instead of a stack trace.

```mermaid
sequenceDiagram
    participant B as Browser
    participant M as LoaderInPage
    participant G as _init (demo.load)
    participant C as _pages / PAGES_BY_VERSION
    participant H as Hub
    B->>M: GET /
    M-->>B: HTML with loader injected before Gradio boots
    B->>G: session opens (query params parsed)
    G->>C: _pages(version)
    C->>H: results_hash — one call
    alt hash unchanged
        C-->>G: kept Pages
    else hash changed
        C->>H: read results at pinned commit
        C-->>G: rebuilt Pages, stored per version
    end
    G-->>B: nav, hero, board view, pills
    G->>C: _warm_up — background thread renders every view
```

Sources: [app.py](space/app.py#L443-L495), [app.py](space/app.py#L414-L427), [results.py](space/results.py#L46-L50)

> [!TIP]
> `Pages` is declared with `@dataclass(eq=False)`, so `_view_html`'s `lru_cache` keys on **object identity**, not field values. Swapping `PAGES_BY_VERSION[version.number]` for a freshly built `Pages` therefore invalidates every cached view of the old state with zero explicit invalidation code — the stale entries simply become unreachable once the old object is dropped, bounded by `VIEW_CACHE_SIZE = 1024`.

## View Rendering: Lazy Cache Plus Warm-Up Thread

A *view* is the five-tuple `(modality, area, category, hvg, public)` the pills select, and `_view_html` renders it into one HTML string — family de-duplication, public-task filtering, HVG mode (`Show`/`Best`/`Hide`) and the board tables — memoized with `@lru_cache(maxsize=VIEW_CACHE_SIZE)` over the `Pages` identity. After the first page load of newly kept pages, `_warm_up` starts one daemon thread that renders *every* view into the cache, ordered by `_views_of` so combinations closest to the default `(bulk-rna, all, all, best, show)` are built first; the thread aborts early via `_is_kept` if a newer results hash replaces the pages mid-render. Pill clicks are correspondingly cheap: `_on_pill` shares a single event across all five radios with `queue=False` and `trigger_mode="always_last"`, so rapid clicks coalesce — only the last waiting click executes — and it resolves to a direct cache lookup rather than a queued job.

| Rendering strategy | Mechanism | First-click latency | Cost |
|---|---|---|---|
| Purely lazy | render on each pill click | full table build per click | no idle CPU |
| Eager only | render all views before first response | page load blocked on everything | long cold start |
| **Actual: lazy + warm-up** | first view inline, rest in background thread | ~zero after warm-up (cache hit) | bounded CPU; aborts via `_is_kept` when pages are replaced |

Sources: [app.py](space/app.py#L802-L822), [app.py](space/app.py#L825-L862), [app.py](space/app.py#L865-L892), [app.py](space/app.py#L1147-L1158)

## Navigation Without Reloads

The five pages — `leaderboard`, `tasks`, `submit`, `contribute`, `method` — exist as a real `gr.Tabs` component, but the tab strip is hidden in CSS: the top bar rendered by `nav_html` is the navigation. Its links are ordinary `<a href="?tab=...">` elements; `TABLE_SORT_JS` intercepts clicks on same-version links, calls the matching tab button (switching panels with no reload and no fetch), pushes the new query with `history.pushState`, and restores the right tab on `popstate`. `_landing_tab` resolves the initial tab, mapping legacy `?board=`/`?boards=` links to `leaderboard` and falling back to it for unknown values; `_initial_view` resolves the pills from `?modality`/`?area`/`?task` (also accepting old board slugs), and `_viewed_version` honors `?version=` for closed, read-only board versions — Submit always targets `CURRENT`. `VIEW_URL_JS` mirrors pill state back into the URL via `replaceState`, stripping parameters that equal their defaults, and detects a cached view by the hidden `data-view` marker `_marker` embeds in every board render, clearing the loading state when the HTML is already present.

| Query parameter | Example | Effect | Notes |
|---|---|---|---|
| `tab` | `?tab=contribute` | selects one of the five pages | `boards`/`board` remap to `leaderboard` |
| `modality` / `area` / `task` | `?modality=bulk-rna&area=oncology` | initial board view | invalid values fall back to defaults |
| `hvg` | `best` (default), `show`, `hide` | + HVG variant mode | `Best` keeps one row per model family |
| `public` | `hide` | re-ranks on private tasks only | pill visible only when public tasks exist |
| `version` | `?version=0.1` | closed, read-only board version | links stay pinned via `render._href`; Submit ignores it |

Sources: [app.py](space/app.py#L748-L799), [app.py](space/app.py#L164-L172), [app.py](space/app.py#L332-L367), [app.py](space/app.py#L180-L207), [render.py](space/render.py#L157-L161)

## The Submission Pipeline: One Core, Two Fronts

The web form and the programmatic endpoint converge on a single function, `run_submission`, so checks, scoring and record-keeping cannot drift between them. The form handler `evaluate` wraps it and returns its `message` markdown; the endpoint is registered with `gr.api(route(run_submission), api_name="submit")`, where `submit_api.route` resolves the caller's identity with a `whoami` call (never storing or logging the token) and refuses payloads that lack the `gradio.FileData` marker — without it, a caller could reference any file already inside the Space. Both fronts join the same `concurrency_id=SUBMISSIONS`, so exactly one submission runs at a time. The core then validates (signed-in OAuth profile, modality, file, model name, email, institution of ≥ 3 letters, method notes of ≥ 50 characters, per-account rate limit, name ownership), scores the plain embedding plus the `+ HVG` variant, and persists in strict order — archive the file, append the submission record, append the results rows — with graded replies if any stage fails after scoring succeeded. After the event completes, a JS hook sets `window.pmReload`, forcing every subsequent link to reload so the new model appears on the leaderboard. The full limit table lives in [Submission API and Rate Limits](20-submission-api-and-rate-limits); the schema the appends write is owned by [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning).

```mermaid
flowchart TD
    FORM["Submit form — evaluate()"] --> CORE["run_submission"]
    API["gr.api route(run_submission)<br>/submit endpoint"] --> CORE
    CORE --> V{"Validate: sign-in, modality,<br>file, name, email, institution,<br>notes, rate limit, ownership"}
    V -- refused --> R["refused reply"]
    V -- ok --> S1["score_all — plain embedding"]
    S1 --> S2["score_all + HVG reference<br>(failure logs, plain entry kept)"]
    S2 --> P1["archive_submission"]
    P1 --> P2["append_submission"]
    P2 --> P3["append_results"]
    P3 --> OK["published reply<br>+ window.pmReload = true"]
```

Sources: [app.py](space/app.py#L559-L718), [app.py](space/app.py#L721-L745), [submit_api.py](space/submit_api.py#L1-L24), [app.py](space/app.py#L1116-L1144), [app.py](space/app.py#L540-L556)

## First Paint: Middleware-Injected Loader

Gradio's own boot screen would otherwise be the first thing a visitor sees, since its scripts load before custom CSS applies. `LoaderInPage` is a pure-ASGI middleware — passed via `app_kwargs={"middleware": [Middleware(LoaderInPage)]}` — that intercepts only uncompressed `text/html` responses for `/`, buffers the body, injects `PAGE_LOADER_HEAD` (a preloaded brand image plus loader CSS) before `</head>`, and inserts `page_loader()`'s spinner markup before `<gradio-app>`, fixing up the `content-length` header. Once Gradio mounts, `PAGE_READY_JS` polls for the `.pm-nav` element and flips the document to `pm-ready`, fading the loader out exactly when the first page load has filled the pages. The launch configuration disables SSR (`ssr_mode=False`), registers `primo.css`, installs `TABLE_SORT_JS` as page JS, sets the `Base` theme with IBM Plex local fonts, and enforces `max_file_size=MAX_FILE_SIZE` at the server boundary.

Sources: [app.py](space/app.py#L938-L989), [render.py](space/render.py#L99-L125), [app.py](space/app.py#L1180-L1192)

## Client-Side Contract: TABLE_SORT_JS

One page-level script carries every DOM behavior the pure-HTML strategy needs: numeric-aware column sorting with `aria-sort` state (missing values sort last), the citation dialog, a capture-phase double-confirm guard on the Evaluate button that routes the first click through the `<dialog>` confirmation before allowing the real submit through, a find box that hides table columns not matching the query, the loading class added while pills are being changed, the `Best`-radio tooltip, and the SPA-style tab routing described above. Because pages are plain strings of HTML rather than Gradio components, this script — bound once via a `window.pmTableSortBound` guard — is the entire interactivity layer over them.

Sources: [app.py](space/app.py#L235-L369), [render.py](space/render.py#L1-L7)

## Failure Semantics Owned by the Right Party

Errors are attributed, not genericized: a malformed submission file tells the submitter exactly what to fix, while evaluator-side failures say "our side, please retry" and log the traceback locally. The same philosophy structures the app's degraded modes — an unreachable registry yields empty boards and a "come back later" page instead of a crash; a Hub hiccup during the ownership or rate-limit check *fails open* with an empty frame so a visitor's submission is never blocked by Hugging Face flakiness; a session whose heartbeat was dropped (laptop asleep, network change) gets a hidden marker plus a "please reload" note from `_on_pill` so the fade completes; and a post-scoring persistence failure reports precisely which stage was lost ("archived, but the leaderboard was not saved"). `PRIMO_FIXTURE=1` swaps the token-gated Hub fetches for a test registry so the whole app boots offline for smoke-testing.

Sources: [app.py](space/app.py#L36-L38), [app.py](space/app.py#L414-L427), [app.py](space/app.py#L521-L532), [app.py](space/app.py#L865-L892), [app.py](space/app.py#L700-L713), [app.py](space/app.py#L391-L400)

> [!TIP]
> The five pills share **one** event (`gr.on` over all `pill.input`s) with `queue=False, trigger_mode="always_last"` — a click made while another runs waits, and only the newest waiting click executes. This converts a potential queue backlog into a single direct cache lookup per gesture, which is why pill navigation stays instant even while the warm-up thread is still filling the cache.

## Where to Go Next

The module boundaries here are the reason Space and package code can be compared mechanically — see [Code Parity Between Package and Space](25-code-parity-between-package-and-space) and how both are exercised in [Testing Strategy for Package and Space](24-testing-strategy-for-package-and-space). To understand why a board ranks only models that covered every task it contains, read [Board Composition and Coverage Rules](14-board-composition-and-coverage-rules); to follow what `append_results` actually writes and how versions pin it, continue to [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning), and for the endpoint half of the pipeline, [Submission API and Rate Limits](20-submission-api-and-rate-limits).
