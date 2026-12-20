

Hosted mode is the "nothing to install" path of OpenCell: the visitor signs in with Google, and every run is placed in a queue in front of the project's model servers. This page documents the two frontend modules that make it work — `src/hosted.js` (the hosted API client) and `src/gate.js` (the sign-in/entry screen) — plus the bootstrap logic in `src/main.js` that decides which client the app uses. The gateway that sits behind these modules (`gateway/app.py`), including token issuance, quotas, and the FIFO queue, is covered separately in [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens), [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits), and [FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover).

Sources: [hosted.js](src/hosted.js#L1-L4), [gate.js](src/gate.js#L1-L2)

## Where Hosted Mode Sits in the Architecture

The browser never talks to a model server directly in hosted mode. `src/hosted.js` states this constraint in its opening comment: it "only talks to the gateway (`gateway/app.py`). It never sees a model server and holds no secret." All model inference is mediated by the gateway, which authenticates the visitor, enforces quotas, and queues runs. This contrasts with the direct client in `src/api.js`, which speaks to whatever CellGemma server the visitor paired on the Connect screen — that alternative is documented in [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing).

Sources: [hosted.js](src/hosted.js#L1-L3), [api.js](src/api.js#L1-L3)

Before reading the diagram: `window.CELLGEMMA.gateway` comes from the deployment-editable `public/config.js`, and an empty value means the hosted client is never constructed at all (`hostedClient` is `null` in `main.js`), so the hosted option simply disappears. Both clients expose the same method names, which is what allows the rest of the app to swap them transparently.

Sources: [config.js](public/config.js#L1-L5), [main.js](src/main.js#L203-L204), [site.js](src/site.js#L7-L11)

```mermaid
flowchart LR
    subgraph Browser
        GW["gate.js<br/>sign-in & mode choice"]
        APP["main.js<br/>api = hostedClient | direct"]
        HC["hosted.js<br/>hosted client"]
        DC["api.js<br/>direct client"]
    end
    GIS["Google Identity Services<br/>accounts.google.com/gsi/client"]
    GWY["Gateway<br/>gateway/app.py"]
    MS["Model servers<br/>server/server.py"]
    OWN["Your own server<br/>(paired via Connect screen)"]

    GW -->|"Google credential"| GIS
    GW -->|"onChoose('live')"| APP
    GW -->|"onChoose('own')"| APP
    APP -->|"mode = live"| HC
    APP -->|"mode = own"| DC
    HC -->|"POST /auth/google,<br/>POST /runs, GET /runs/:id"| GWY
    GWY -->|"queues & polls"| MS
    DC -->|"/predict (long timeout)"| OWN
```

Sources: [gate.js](src/gate.js#L1-L2), [main.js](src/main.js#L397-L404)

## One Client, Two Faces: The Interchange Contract

`createHostedClient` deliberately mirrors the direct client's surface so that `main.js` can assign either object to a single `api` variable and hand it to `createLive`. Both expose `health`, `datasets`, `sources`, `gene`, `genes`, and `predict`; the hosted client additionally carries `hosted: true`, `label: "Hosted by Health Labs"`, sign-in state getters, and a no-op `setConnection()` so that calling the direct client's reconnection method on it is harmless. A hosted `predict` is *asynchronous by design* — it submits a run and polls it — while the direct `predict` blocks on one long HTTP request with a timeout stretched up to 30 minutes for large token budgets.

Sources: [hosted.js](src/hosted.js#L83-L115), [api.js](src/api.js#L55-L66), [main.js](src/main.js#L204-L206)

| Aspect | Direct client (`api.js`) | Hosted client (`hosted.js`) |
|---|---|---|
| Base URL | `?api=` query → saved Connect pairing → `/api` dev proxy | `window.CELLGEMMA.gateway` from `/config.js` |
| Authentication | Optional `Authorization: Bearer <key>` from the Connect screen | Gateway-issued session token via Google sign-in; `X-Device-Id` header always sent |
| `predict` | Single synchronous `POST /predict`, up to ~15 min timeout | `POST /runs` → poll `GET /runs/:id` every 2 s until `done` |
| `health` | Server's `/health` | Public `/status` (auth off), reshaped to `{ok, gpu: "N of M model servers", queued, wait_seconds}` |
| Sharing | `POST /share` supported | `share: false` hardcoded — hosted results are never stored server-side |
| Extra state | `setConnection({base, key})` | `signedIn`, `runsLeft`, `freeRuns`, `signIn`, `signOut`, `me`, `config` |

Sources: [api.js](src/api.js#L14-L21), [hosted.js](src/hosted.js#L84-L104)

> [!TIP]
> The interchange contract is duck typing, not an interface: nothing enforces that both clients share method names. The e2e test "only the gateway is contacted for runs" (`tests/e2e/gate.spec.js`) is the real guardrail — it asserts that no non-localhost, non-gateway host is ever requested during a hosted run.

## Storage Design: A Device Id and a Tab-Lifetime Session

The hosted client persists exactly two things, and the e2e suite asserts the browser holds nothing else. The **device id** lives in `localStorage` under `cellgemma.device`: 16 random bytes hex-encoded with a `d` prefix, regenerated if the saved value fails the `/^[A-Za-z0-9_-]{16,64}$/` check, and silently recreated in-page if storage is blocked. Its comment is explicit about intent: "It only helps count free runs per device. It is not a fingerprint."

Sources: [hosted.js](src/hosted.js#L9-L20), [hosted.test.js](tests/unit/hosted.test.js#L13-L26)

The **session** lives in `sessionStorage` under `cellgemma.session`, so it dies with the tab. `loadSession` applies a 30-second safety buffer — a token whose `expires` is within 30 s of `now` is treated as already expired — and garbage JSON is swallowed into `null`. Sign-in, sign-out, and 401 responses all route through `saveSession`/`clearSession`, and the e2e storage-footprint test confirms the complete browser state is just `cellgemma.device` (local), plus `cellgemma.mode` and `cellgemma.session` (session).

Sources: [hosted.js](src/hosted.js#L22-L31), [hosted.test.js](tests/unit/hosted.test.js#L28-L35), [gate.spec.js](tests/e2e/gate.spec.js#L117-L123)

> [!TIP]
> The 30-second expiry buffer exists because a restored session must survive the time between page load and the first authenticated request. Without it, a token that expires during navigation would pass the storage check, then fail with a 401 mid-run.

## The Session Gate: A State Machine That Only Draws

`src/gate.js` is described as "the front door of the app: sign in with Google, then choose how to run CellGemma." Its design rule is stated in a comment above `gateView`: **"The gate never decides anything itself. It draws, and calls back."** All logic lives in `createGate`'s closures and callbacks; `gateView` is a pure function from a state object `{step, cfg, signedIn, runsLeft, freeRuns, error}` to HTML, with stable `data-testid` hooks (`gate-signin`, `gate-choose`, `opt-live`, `opt-own`, `opt-self`) that the Playwright suite drives.

Sources: [gate.js](src/gate.js#L1-L2), [gate.js](src/gate.js#L27-L31)

```mermaid
stateDiagram-v2
    [*] --> loading : gate.start()
    loading --> signin : /config says auth + google_client_id<br/>and not signedIn
    loading --> choose : /config not hosted-capable<br/>OR already signedIn
    signin --> choose : onCredential → hosted.signIn OK
    signin --> signin : signIn fails (error shown)
    choose --> self : click "Self host it"
    self --> choose : "← Back to the options"
    choose --> [*] : onChoose("live" | "own")<br/>gate.close()
```

Sources: [gate.js](src/gate.js#L100-L110), [gate.js](src/gate.js#L112-L124)

`start()` probes the gateway's public `/config` endpoint (no auth header) and computes `hostedOk = !!(c && c.auth && c.google_client_id)`. If hosted sign-in is configured but the visitor is signed out, the gate shows the `signin` card and lazily loads Google Identity Services once (the `gisPromise` cache prevents duplicate script injection; failures produce a message about ad blockers). On a Google credential callback, `onCredential` calls `hosted.signIn(credential)`, which `POST /auth/google` exchanges for a token plus `runs_left`/`free_runs`, then advances to `choose`. If `/config` reports no hosted capability, the gate lands directly on `choose` with the live option rendered `disabled` and labeled "Not available here."

Sources: [gate.js](src/gate.js#L100-L107), [gate.js](src/gate.js#L6-L16), [gate.js](src/gate.js#L48-L54), [gate.spec.js](tests/e2e/gate.spec.js#L10-L16)

The `choose` card presents the three ways in. The live card shows a "N of M free runs left" chip and a standing heavy-traffic note; the "own" card defers to the Connect screen; the "self" card renders `SELF_HOST_STEPS` — clone, start a ~24 GB GPU server, run the dev server with `CELLGEMMA_UPSTREAM` — each with a copy button, plus a link to `docs/CONNECT.md`. The card also embeds `PRIVACY_SHORT`, the plain-language note that the account is used only "to check it is you and to count your free runs," linked to `/privacy/`.

Sources: [gate.js](src/gate.js#L18-L25), [gate.js](src/gate.js#L39-L67), [gate.spec.js](tests/e2e/gate.spec.js#L18-L23), [gate.spec.js](tests/e2e/gate.spec.js#L55-L60)

## App Bootstrap: Gate First, Mode Remembered

On the app page, `main.js` builds the hosted client once — but only when the deployment has configured a gateway — and then consults a per-tab mode key before deciding whether the gate is shown at all. The decision logic is small enough to state as two rules: a saved mode of `"own"` always skips the gate (the Connect screen takes over), and a saved mode of `"live"` skips it only if the hosted session is still valid; anything else clears the mode and shows the gate.

Sources: [main.js](src/main.js#L200-L205), [main.js](src/main.js#L408-L421)

```mermaid
flowchart TD
    A["PAGE === 'app'"] --> B{"sessionStorage<br/>cellgemma.mode"}
    B -->|"own"| C["hide gate → startApp('own')<br/>api = direct"]
    B -->|"live + signedIn"| D["hide gate → startApp('live')<br/>api = hostedClient"]
    B -->|"null / stale"| E["remove mode key<br/>createGate(...).start()"]
    E --> F["gate.choose → onChoose(k)"]
    F --> G["sessionStorage.setItem('cellgemma.mode', k)<br/>gate.close() → startApp(k)"]
    C --> H["enterLive() + refreshStatus() every 20 s"]
    D --> H
    G --> H
```

Sources: [main.js](src/main.js#L397-L404), [main.js](src/main.js#L408-L420)

`startApp(mode)` performs the client swap in one line — `api = mode === "live" && hostedClient ? hostedClient : direct` — rebuilds the live pipeline around it, enters live view, and starts a 20-second health polling interval. The `onChange` callback wired into the hosted client at construction time keeps the account chrome in sync: `updateAccount()` shows the `#usage` pill ("N free runs left") and the `#signout` button only when the active client *is* the hosted client and the visitor is signed in. Signing out from either the gate header or the app's `#signout` button clears the session token and the mode key (the latter triggers a reload), and the e2e suite verifies the visitor lands back on the `gate-signin` card with `cellgemma.session` gone.

Sources: [main.js](src/main.js#L397-L403), [main.js](src/main.js#L391-L396), [main.js](src/main.js#L421), [gate.spec.js](tests/e2e/gate.spec.js#L110-L115)

## A Run Through the Queue

A hosted `predict` is a small protocol, not a single call. The request body is first stripped of `include_prompt` — the comment says "the gateway never returns the prompt," and the e2e suite asserts the submitted body never contains it. Submission is `POST /runs`; a `409` response with kind `"active"` and an `x-run-id` header is not an error but an adoption: the client realizes a run already exists for this account and polls that id instead of starting a duplicate. The poll loop then reads `GET /runs/:id` every `pollMs` (default 2 s), tolerates up to three consecutive offline blips before giving up, updates `runsLeft` whenever the gateway reports `runs_left`, surfaces queue position via `onProgress`, and cancels by `DELETE /runs/:id` when the caller's abort signal fires.

Sources: [hosted.js](src/hosted.js#L108-L114), [hosted.js](src/hosted.js#L65-L81), [hosted.test.js](tests/unit/hosted.test.js#L87-L107), [gate.spec.js](tests/e2e/gate.spec.js#L63-L71)

```mermaid
sequenceDiagram
    participant UI as live.js UI
    participant HC as hosted client
    participant GW as Gateway
    UI->>HC: predict({dataset, perturbation})
    Note over HC: include_prompt stripped
    HC->>GW: POST /runs (Bearer token, X-Device-Id)
    GW-->>HC: 202 {id, status: "queued"}
    loop every 2 s until done
        HC->>GW: GET /runs/:id
        GW-->>HC: queued (position, wait_seconds, runs_left)
        HC->>UI: onProgress(view)
    end
    HC->>GW: GET /runs/:id
    GW-->>HC: done + result
    HC->>UI: resolve(result)
    Note over UI: CSV/JSON downloads; JSON never contains the token
```

Sources: [hosted.js](src/hosted.js#L65-L81), [gate.spec.js](tests/e2e/gate.spec.js#L72-L100)

Cancellation is cooperative: an aborted signal makes the next poll iteration issue `DELETE /runs/:id` before throwing a `cancelled` `ApiError`, and the unit test verifies the DELETE actually reaches the gateway even if the run has already started ("it may already be running"). The error lifecycle is symmetric: a run that ends in `error` or `cancelled` status surfaces the gateway's plain-language message, and a quota refusal at submission (`429` with `x-quota: account`) preserves the `quota` kind so the UI can show "free runs" messaging and offer a mode switch back to the gate.

Sources: [hosted.test.js](tests/unit/hosted.test.js#L108-L131), [gate.spec.js](tests/e2e/gate.spec.js#L102-L108)

## Error Translation: One Vocabulary for Both Clients

Every non-OK gateway response is converted into an `ApiError` with a `kind` drawn from the same vocabulary the direct client uses, extended with hosted-specific kinds. The mapping is status-based with two header refinements: `x-quota` distinguishes a personal quota refusal from generic rate limiting, and `x-run-id` marks a conflict as an adoptable active run. A `401` is destructive by design — it wipes the in-memory token and the stored session and fires `onChange`, so the UI immediately returns to a signed-out state.

Sources: [hosted.js](src/hosted.js#L55-L61), [api.js](src/api.js#L5-L13), [hosted.test.js](tests/unit/hosted.test.js#L52-L62)

| HTTP status | Response header | `kind` | Client behavior |
|---|---|---|---|
| 401 | — | `auth` | Clears token + stored session, fires `onChange` |
| 429 | `x-quota: account` | `quota` | Surfaced as "free runs used" (err.quota set) |
| 429 | none | `busy` | Generic rate limit / capacity |
| 503 | — | `busy` | Service overloaded |
| 404 | — | `notfound` | Unknown run or path |
| 422 / 400 | — | `invalid` | Bad request body |
| 409 | `x-run-id` | `active` | Adopted by `predict` as an existing run |
| other | — | `server` | Generic failure, gateway's `detail` text |

Sources: [hosted.js](src/hosted.js#L56-L61), [hosted.test.js](tests/unit/hosted.test.js#L52-L62)

Health is translated, not proxied: the public `/status` response (`online`, `total`, `queued`, `wait_seconds`, `notice`) becomes the same shape the direct client's `/health` produces, with `gpu` rendered as "N of M model servers" and `ok: false` carrying a calm "The model servers are offline right now" message when `online === 0`. This is what lets the app show a reassuring status instead of a self-hosting setup guide when every backend is down — a scenario the e2e suite pins explicitly.

Sources: [hosted.js](src/hosted.js#L99-L103), [hosted.test.js](tests/unit/hosted.test.js#L44-L50), [gate.spec.js](tests/e2e/gate.spec.js#L125-L130)

## What the Tests Pin Down

The contract is enforced at two layers. The unit suite (`tests/unit/hosted.test.js`) exercises the client against a scripted `fetch` — credential exchange without a stale Authorization header, session restore across "pages", the full status→kind table, 401 session teardown, offline/abort translation, queue progression with `onProgress`, 409 adoption, quota refusal, cancel-via-DELETE, and the three-blip offline tolerance. The e2e suite (`tests/e2e/gate.spec.js`) drives the real UI against `tests/e2e/gateway.js`, a faithful mock of `gateway/app.py` that also exposes `x-run-id`/`x-quota` via CORS and reproduces the run lifecycle (`queued` → `running` → `done`).

Sources: [hosted.test.js](tests/unit/hosted.test.js#L1-L11), [gateway.js](tests/e2e/gateway.js#L1-L12), [gateway.js](tests/e2e/gateway.js#L36-L57)

| Behavior | Asserted by |
|---|---|
| No gateway configured → live disabled, three options still shown | `gate.spec.js` "offers the three ways in" |
| Signed-out visitor sees Google sign-in first | `gate.spec.js` "asked to sign in with Google first" |
| Queue position ("You are next / number N in line") during waits | `gate.spec.js` "the queue position is shown" |
| Submitted body has no `include_prompt`; only `dataset` + `perturbation` | `gate.spec.js` "a run goes through the queue" |
| Downloads work; JSON export never leaks the session token | `gate.spec.js` "plain-language guide and downloads" |
| Exhausted free runs → error with a route back to the gate | `gate.spec.js` "when the free runs are used up" |
| Browser storage limited to device id + session + mode keys | `gate.spec.js` "nothing about the person is kept" |
| Only the gateway host is ever contacted for a hosted run | `gate.spec.js` "only the gateway is contacted" |

Sources: [gate.spec.js](tests/e2e/gate.spec.js#L10-L167)

## Where to Go Next

This page covered the frontend contract with the gateway; the server side of each mechanism has its own deep dive. Follow the token itself — issuance, verification, and what the gateway remembers — in [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens); how `runs_left` and `device_runs` are enforced in [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits); what happens between `POST /runs` and `done` in [FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover); the alternative pairing flow on [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing); and what the app does with the resolved result in [Live Run Pipeline & Results](14-live-run-pipeline-and-results). For how a deployment turns hosted mode on or off via `public/config.js`, see [Configuration Reference](26-configuration-reference).
