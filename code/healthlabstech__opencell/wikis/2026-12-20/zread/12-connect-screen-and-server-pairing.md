

OpenCell ships **no model inside it**. It is a visual front end, and the Connect screen is where you teach it where your CellGemma server lives. This page explains how that screen works for a beginner: what happens when you type an address and press **Test and connect**, how the app decides between "offline", "wrong address", "blocked by the browser", and "needs a key", and how the result is remembered so you only pair once. Everything here is about pairing; how a hosted account works is covered in [Hosted Mode & Session Gate](13-hosted-mode-and-session-gate), and what happens during a prediction run belongs to [Live Run Pipeline & Results](14-live-run-pipeline-and-results).

Sources: [connect.js](/src/connect.js#L1-L2), [CONNECT.md](/docs/CONNECT.md#L1-L5)

## The Idea: A Front End With No Model Inside

The whole connection layer rests on one design decision: the browser page and the model are separate programs that talk over plain HTTP. Your CellGemma server can run on your laptop, a rented cloud GPU, or a team machine — the page does not care, as long as the address answers. The `src/connect.js` module exists to make that first contact *diagnosable*: its own header comment says it turns "it does not work" into a sentence that says why. Every failure you can hit while pairing has been named, given a plain-words title, and given a next step.

The diagram below shows the two sides of the pairing. The left side is what runs in the visitor's browser; the right side is what *you* start with `server/start.sh`. The Connect screen's only job is to establish and verify the arrow between them.

```mermaid
graph LR
    subgraph B["Browser: OpenCell page (no model inside)"]
        CS["Connect screen<br/>src/connect.js"]
        LC["API client<br/>src/api.js"]
    end
    P["Vite dev proxy<br/>/api → CELLGEMMA_UPSTREAM<br/>vite.config.js"]
    S["CellGemma server (FastAPI)<br/>server/server.py"]
    M["google/cellgemma-e4b<br/>≈16 GB weights on your GPU"]
    CS -->|"pairing probe: GET /health"| S
    CS -->|"address starting with /"| P
    P --> S
    LC -->|"real work: /predict, /datasets, /gene"| S
    S --> M
```

Sources: [connect.js](/src/connect.js#L1-L2), [api.js](/src/api.js#L1-L3), [server.py](/server/server.py#L1-L7), [vite.config.js](/vite.config.js#L4-L8)

## Where Pairing Fits When the App Boots

When the app page loads, the connection is assembled in a fixed order of precedence. First the app reads any previously saved pairing from `localStorage`; then a `?api=` query parameter can override it; if neither exists, the client falls back to the literal path `/api`, which the Vite dev server forwards to `CELLGEMMA_UPSTREAM` (default `http://localhost:8811`). The important consequence: **if you run the dev server with the proxy, OpenCell pairs by itself** and you may never see the Connect screen at all — `docs/CONNECT.md` states this explicitly.

| Priority | Source of the address | Example |
| --- | --- | --- |
| 1 | `?api=` query parameter in the URL | `/app/?api=http://10.0.0.5:8811` (key intentionally ignored) |
| 2 | Saved pairing in `localStorage` | `http://192.168.1.5:8811` + your key |
| 3 | The dev proxy path `/api` | `/api/health` forwarded to `CELLGEMMA_UPSTREAM` |

Once a client exists, the boot chain continues: a first-time visitor meets the mode gate, choosing "Bring your CellGemma API key" starts the app in `own` mode, and the live panel immediately calls `/health`. If that health call fails, the side panel swaps itself for the Connect screen; if it succeeds, you land on the treatment form. A **Change** link on the "Connected to …" bar re-opens the screen at any time.

```mermaid
flowchart TD
    A["App page loads"] --> B["loadConnection(localStorage)<br/>saved base + key"]
    B --> C["apiBase: ?api= beats saved beats /api proxy"]
    C --> D["createClient → 'direct' client"]
    D --> E{"Mode already chosen this session?"}
    E -- "no (first visit)" --> F["Gate screen (createGate)"]
    F --> G["'Bring your CellGemma API key' → startApp('own')"]
    E -- yes --> G
    G --> H["createLive(api)"]
    H --> I["enter(): GET /health, then GET /datasets"]
    I -- "fails" --> J["Connect screen replaces the form"]
    I -- "ok" --> K["Treatment form"]
    K -- "'Change' link" --> J
```

Sources: [main.js](/src/main.js#L200-L205), [api.js](/src/api.js#L14-L18), [vite.config.js](/vite.config.js#L7-L13), [main.js](/src/main.js#L397-L423), [CONNECT.md](/docs/CONNECT.md#L43-L51)

## Anatomy of the Connect Screen

The screen is a single HTML template, `connectView(state)`, rendered into the side panel. It is deliberately small — a form, a result area, and copy-paste instructions — because pairing should take one paste and one click. Each element maps to one state field (`{ base, key, remember, result, busy, path }`), and the template is fully re-rendered after every interaction; there is no framework, consistent with the app's [Framework-Free UI Architecture](10-framework-free-ui-architecture).

| Screen element | `data-testid` / marker | What it does |
| --- | --- | --- |
| Server address input | `name="base"` | Free-text address; normalized on test (see next section) |
| Access key input + "Make a key" | `name="key"`, `data-makekey` | Optional key; the button generates a 32-hex-character random key |
| "Remember on this computer" checkbox | `name="remember"` | Controls whether pairing is written to `localStorage` |
| "Test and connect" button | `type="submit"` | Runs the probe described below; disabled while busy |
| "Forget" button | `data-forget` | Erases the saved pairing and clears the form |
| Result banner | `conn-result`, `role="status"` or `"alert"` | Shows the title + fix for the detected problem, green for ok |
| Setup-path tabs | `role="tablist"`, `data-path` | Switches between three server-start guides with copy buttons |

The three setup-path tabs mirror the operational guide one-to-one: **On my computer** (`./start.sh` on localhost), **On a cloud GPU** (rented machine + a Cloudflare quick tunnel for https), and **A server my team runs** (Docker + your own https proxy). Notably, each tab carries an honest `tested` caption — for example, the local path says it was "run end to end on an NVIDIA GPU machine", while the Docker path says it was covered "by automated tests with a stand-in model". The screen copies these commands verbatim from `docs/CONNECT.md`, injecting your page's origin into `CELLGEMMA_CORS` so the allow-list is pre-filled.

Sources: [connect.js](/src/connect.js#L174-L191), [connect.js](/src/connect.js#L126-L152), [CONNECT.md](/docs/CONNECT.md#L25-L51), [CONNECT.md](/docs/CONNECT.md#L53-L77), [CONNECT.md](/docs/CONNECT.md#L79-L91)

## Address Normalization: Paste Anything Reasonable

`normalizeAddress(input)` is the first line of defense: it converts what a human would paste into a valid base URL, or returns `null` to trigger the `bad` problem. The rules encode a small piece of web-security common sense — local addresses get `http://`, named internet hosts get `https://` — so that `192.168.1.5:8811` and `gpu.example.com` both work without the user typing a scheme.

| You paste | It becomes | Rule applied |
| --- | --- | --- |
| `192.168.1.5:8811` | `http://192.168.1.5:8811` | IPv4 host ⇒ http |
| `localhost:8811` | `http://localhost:8811` | Loopback host ⇒ http |
| `gpu.example.com` | `https://gpu.example.com` | Named host, no port ⇒ https |
| `example.com:8811` | `http://example.com:8811` | Explicit port ⇒ http |
| `https://host/cellgemma/` | `https://host/cellgemma` | Path prefix kept (server behind a subpath) |
| `https://host/health` | `https://host` | Pasted routes (`/health`, `/docs`, `/predict`, …) stripped |
| `/api` | `/api` | Same-origin path (dev proxy) kept as-is |
| `ftp://host` | `null` → "bad" | Only http/https allowed |

Alongside normalization, `isMixedContent` implements one hard rule: **an https page cannot call a plain http server, except on this computer**. Browsers enforce this anyway (mixed-content blocking), but the screen detects it *before* spending a network request, and the `mixed` problem's fix text offers the two real escapes — run the explorer locally, or give the server an https address via a tunnel or proxy.

Sources: [connect.js](/src/connect.js#L6-L26), [connect.js](/src/connect.js#L28-L34), [connect.js](/src/connect.js#L56-L61)

## The Pairing Probe: How "Test and connect" Decides

`testConnection()` is the heart of pairing. It runs a decision ladder where each rung produces one of twelve named problem codes, and — critically — it runs **one probe at a time, cheapest first**: validate the string, check mixed content, then make a single `GET /health` with an 8-second timeout. The full ladder:

```mermaid
flowchart TD
    A["Submit address + key"] --> B{"Input empty?"}
    B -- yes --> E1["empty"]
    B -- no --> C{"normalizeAddress ok?"}
    C -- no --> E2["bad"]
    C -- yes --> D{"https page, http non-loopback server?"}
    D -- yes --> E3["mixed"]
    D -- no --> F["GET /health with 8 s timeout"]
    F -- "AbortError" --> E4["timeout"]
    F -- "network error" --> G["Second probe: no-cors GET /health"]
    G -- "goes through" --> E5["cors"]
    G -- "still fails" --> E6["offline"]
    F -- "response" --> H{"JSON with ok + model fields?"}
    H -- no --> E7["wrong"]
    H -- yes --> I{"health.error set?"}
    I -- yes --> E8["failed"]
    I -- no --> J{"auth_required or WWW-Authenticate?"}
    J -- yes --> K["GET /datasets with Bearer key"]
    K -- "401 with key" --> E9["wrongkey"]
    K -- "401, no key" --> E10["needkey"]
    J -- no --> L{"health.ok true?"}
    L -- no --> E11["loading"]
    L -- yes --> E12["ok — Connected"]
```

The subtlest rung is telling "nobody home" apart from "home but refusing to talk". A browser reports a CORS-blocked response and a dead server with the *same* network error, so the code cannot distinguish them from the first request. Its solution is a second, throwaway request with `mode: "no-cors"`: the browser lets that one through without reading the body, so if it succeeds, the server physically exists and the problem must be CORS. This is why the `cors` fix can confidently tell you to set `CELLGEMMA_CORS` rather than to check whether the server is running.

> [!TIP]
> The no-cors probe is a diagnostic trick worth remembering: `fetch(..., { mode: "no-cors" })` returns an opaque response you cannot read, but its mere success proves the TCP + HTTP round trip worked — turning an ambiguous network error into a precise "CORS allow-list" diagnosis.

Every rung has a matching user-facing message in the `PROBLEMS` table. Note how each message pairs a *title* (what happened) with a *fix* (what to do next) in plain words, per the module's design comment.

| Code | Title shown to the visitor | Trigger |
| --- | --- | --- |
| `empty` | Type the address of your CellGemma server first. | Empty input |
| `bad` | That does not look like an address. | Normalization failed |
| `mixed` | This page is on https, but that server is plain http. | Mixed content detected |
| `timeout` | The server took too long to answer. | AbortError after 8 s |
| `cors` | The server is there, but it will not talk to this page. | no-cors probe passed |
| `offline` | Nothing answered at that address. | Both probes failed |
| `wrong` | Something answered, but it is not a CellGemma server. | `/health` reply missing `ok`/`model` |
| `failed` | Connected, but the model failed to load. | `health.error` present (e.g. GPU OOM) |
| `needkey` | This server needs an access key. | Auth required, no key supplied, `/datasets` 401 |
| `wrongkey` | That access key was not accepted. | Key supplied, `/datasets` still 401 |
| `loading` | Connected. The model is still loading. | Healthy reply with `ok: false`, no error |
| `ok` | Connected. | All checks passed |

Sources: [connect.js](/src/connect.js#L81-L116), [connect.js](/src/connect.js#L50-L77)

## The `/health` Contract Between Both Sides

Pairing is only possible because the browser and the server agree on one tiny endpoint. The server defines `GET /health` returning at minimum `ok` (model loaded?), plus `loading`, `error`, and `model` fields; the loading runs as a background thread at startup precisely so `/health` can answer *during* the multi-minute 16 GB model download, and if loading throws, the process deliberately stays alive so `/health` can say why. On the browser side, `testConnection` checks those exact keys — `"ok" in h`, `"model" in h` — which is how it can declare `wrong` when a *different* program (say, another service on port 8811) answers.

Two more fields matter for pairing. If the server replies with `auth_required` (or a `WWW-Authenticate: Bearer` header), the screen runs a second probe against `/datasets` with your key to distinguish `needkey` from `wrongkey`. And on success, the `gpu` and `share` flags ride along in the health payload for later display.

> [!TIP]
> `/health` is intentionally the one route that never requires a key — the server's guard raises 401 with "Add it on the Connect screen" on every other route, but leaves `/health` open so the screen can tell you *a key is needed* rather than just "unauthorized". When you set `CELLGEMMA_API_KEY`, remember the key gates everything except pairing.

Sources: [server.py](/server/server.py#L157-L160), [server.py](/server/server.py#L39-L61), [server.py](/server/server.py#L95-L97), [connect.js](/src/connect.js#L84-L108)

## Remembering, Changing, and Forgetting a Pairing

A successful test (or even a `loading` result — the server exists, it's just busy) is written to `localStorage` under two keys: `cellgemma.api` for the base address and `cellgemma.key` for the access token. This is why the privacy promise on the screen holds: **your address and key stay in this browser**; nothing is sent to OpenCell's own infrastructure, unlike the hosted path described in [Hosted Mode & Session Gate](13-hosted-mode-and-session-gate).

| Action | What happens to storage |
| --- | --- |
| Test succeeds, "Remember" ticked | `cellgemma.api` = base; `cellgemma.key` = key if provided |
| Test succeeds, "Remember" unticked | Both keys removed — pairing lasts only for this visit |
| "Forget" pressed | Both keys removed, form cleared |
| Private-browsing mode | `try/catch` swallows the write failure; the connection simply is not remembered |
| Next visit | `loadConnection(localStorage)` restores base + key before the gate appears |

Three other UI surfaces read the same storage. The Models page shows a "Connected ✓" chip with a link back to `/app/` when a pairing exists; the live panel's status bar displays `Connected to <base> · Change` (or `the built-in connection` when the proxy path is in use); and the mid-run error views offer an "Enter the key" button that re-opens the Connect screen with state intact. On the client side, `api.setConnection({ base, key })` retargets the already-created API client **without reloading the page** — the same object that just failed a health call becomes the healthy one.

Sources: [connect.js](/src/connect.js#L4-L5), [connect.js](/src/connect.js#L36-L48), [main.js](/src/main.js#L379-L395), [api.js](/src/api.js#L68-L82)

## Wiring: From Button Press to "Connected" Bar

It's worth tracing one full pairing as the code executes it, because it spans three modules cleanly separated by role: `live.js` owns the screen and its events, `connect.js` owns the pure logic (test, normalize, save), and `api.js` owns the retargetable HTTP client.

```mermaid
sequenceDiagram
    actor U as Visitor
    participant UI as Side panel (live.js)
    participant T as testConnection (connect.js)
    participant S as Your CellGemma server
    participant A as API client (api.js)
    participant ST as localStorage

    U->>UI: types address + key, presses "Test and connect"
    UI->>T: test({ base, key })
    T->>S: GET /health (8 s timeout)
    S-->>T: { ok: true, model: "google/cellgemma-e4b", ... }
    T-->>UI: { ok: true, code: "ok", base, health }
    UI->>A: setConnection({ base, key })
    UI->>ST: saveConnection(...) if "Remember" ticked
    UI->>S: enter() → GET /health + GET /datasets
    UI-->>U: "Connected to http://… · Change" bar + treatment form
```

The submit handler is a two-way switch: form id `cf` (the connect form) routes to `connect()`, anything else routes to `run()`. Inside `connect()`, a `busy` flag prevents double submits; the typed values are kept in a small state object `C` that is updated on every `input` event; and the test result decides the outcome. Only `ok` or `loading` counts as a pairing — on `loading`, you're connected but the panel keeps letting you re-test until the model finishes loading. After an `ok`, the datasets cache and form are reset and `enter()` re-fetches them from the *new* server, so the dropdowns immediately reflect the server you just paired with.

Sources: [live.js](/src/live.js#L427-L431), [live.js](/src/live.js#L407-L416), [live.js](/src/live.js#L433-L443), [live.js](/src/live.js#L28-L56)

## Troubleshooting Pairing Problems

Because pairing spans your machine, your network, and browser security policy, most failures have a server-side fix rather than a code fix. The table below cross-references each Connect-screen code with the server environment variable that resolves it — these are set when you start the server, per the configuration guide.

| Screen says | Usually means | Fix on the server side |
| --- | --- | --- |
| `mixed` | https page → http server | Give the server an https address (`cloudflared tunnel --url http://localhost:8811` or your own proxy) |
| `offline` | Not running, wrong port, firewall | Check the process; open the port; use the machine's network address, not localhost |
| `cors` | Browser blocked the response | Set `CELLGEMMA_CORS` to this page's address, or leave it unset to allow any site |
| `wrong` | Wrong port or a different program | Confirm you started `server.py` and check the port |
| `loading` | First start, ~16 GB downloading | Wait for `"ok": true` in `curl http://localhost:8811/health`, then Test again |
| `failed` | Model failed to load | Read the server log; most common cause is insufficient GPU memory (24 GB+ recommended) |
| `needkey` / `wrongkey` | `CELLGEMMA_API_KEY` set | Paste the exact key — keys are case-sensitive; use "Make a key" to generate one for your own server |

Hardware expectations matter for beginners: the weights are about 16 GB in bf16, and the project is explicit that a 24 GB NVIDIA card is the sensible starting point, with smaller cards and Macs untried. The full path-by-path guide — including cloud cost notes and the honest "what was and was not tested" table — lives in `docs/CONNECT.md` and is embedded directly in the Connect screen via `setupPaths()`.

Sources: [connect.js](/src/connect.js#L50-L77), [CONNECT.md](/docs/CONNECT.md#L110-L124), [CONNECT.md](/docs/CONNECT.md#L93-L106), [CONNECT.md](/docs/CONNECT.md#L7-L23)

## Where to Go Next

You now know how the browser finds and verifies a server. The natural continuations: if you'd rather not run a server at all, the hosted option replaces the Connect screen with a sign-in gate — [Hosted Mode & Session Gate](13-hosted-mode-and-session-gate); if you want to see what flows over the connection *after* pairing succeeds (form → `/predict` → results on the cell), read [Live Run Pipeline & Results](14-live-run-pipeline-and-results); for how the server refuses or throttles callers once paired, see [Access Guard & Rate Limits](17-access-guard-and-rate-limits); and for every `CELLGEMMA_*` variable in one reference table, see [Configuration Reference](26-configuration-reference). For a newcomer's first end-to-end run, [Quick Start](2-quick-start) and [Three Ways to Run](3-three-ways-to-run) walk the same paths the Connect screen's tabs summarize.
