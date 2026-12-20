

OpenCell is a visual interface for [CellGemma](6-cellgemma-model-primer) — Google DeepMind's perturbation-prediction model — built so a prediction stops being a wall of gene names and becomes something you can *see* on a 3D cell. This page is the map of the whole territory: the three tiers of the system, the contracts between them, the topologies the same codebase supports, and the design decisions that explain why the code is shaped the way it is. Each deep topic (geometry, queueing, auth, deployment) has its own page, linked as we go.

## System Context: One Model, One Interface

The core architectural fact about OpenCell is that it **holds no model**. The browser never contains CellGemma, and neither does any OpenCell server component. Instead, a FastAPI service (`server/`) wraps the `google/cellgemma-e4b` weights (~16 GB, Apache-2.0) on an NVIDIA GPU machine and exposes seven HTTP routes, with `/predict` as the single inference endpoint. Everything else in the repository exists to *visualize, route, protect, or deploy* that one inference call.

![A 3D cell with the genes that moved labelled, red for up and teal for down](https://github.com/healthlabstech/opencell/blob/main/public/media/step-result.webp?raw=true)

This inversion — interface without model — is what makes the repository's "three ways to run" possible from one codebase: the hosted site, a bring-your-own-server mode, and full self-hosting all differ only in *which endpoint the browser points at*, not in application logic.

Sources: [README.md](/README.md#L1-L15), [server/README.md](/server/README.md#L1-L21)

## Three Topologies, One Codebase

The client resolves its backend through a deterministic chain: a `?api=` query parameter wins, then the server address the visitor saved on the Connect screen, then the `/api` dev proxy. This one decision is the hinge of the whole architecture — it lets the identical frontend run against a laptop GPU, a cloud GPU behind a Cloudflare tunnel, or a multi-machine hosted fleet.

| | Browser talks to | Identity | GPU | Code path |
| --- | --- | --- | --- | --- |
| **Hosted site** | `gateway/` (auth, quotas, queue) | Google sign-in, 5 free runs | Health Labs' private fleet of `server/` machines | `src/hosted.js` → `gateway/app.py` |
| **Bring your own server** | Your `server/` directly | Optional bearer key | Yours (cloud or local) | `src/api.js` → `server/server.py` |
| **Self-host everything** | Your nginx → gateway → model | Optional gateway sign-in | Yours, one NVIDIA box (~24 GB) | `deploy/docker/docker-compose.yml` |

Note the symmetry in the first row and second row: `src/hosted.js` deliberately implements *the same client interface* as `src/api.js`, so the run panel (`createLive`) cannot tell which transport it has. That is a textbook strategy-pattern split applied at the network boundary.

Sources: [src/api.js](/src/api.js#L14-L18), [src/hosted.js](/src/hosted.js#L1-L3), [README.md](/README.md#L26-L48)

## The Component Map

The diagram below shows the three tiers and the only paths data may take between them. Solid arrows are HTTP calls; the browser never reaches a GPU machine except through one of the two front doors.

```mermaid
flowchart TB
    subgraph B["Browser — src/ (vanilla JS + three.js, no framework)"]
        MPA["Vite multi-page<br/>landing · app · simulations · benchmarks"]
        LIVE["live.js — run panel"]
        SCENE["scene-lazy.js → cell3d.js<br/>3D cell renderer"]
        CLIENT["api.js ⇄ hosted.js<br/>one interface, two transports"]
        MPA --> LIVE --> CLIENT
        MPA --> SCENE
    end

    subgraph G["gateway/ — FastAPI :8800 (hosted mode only)"]
        AUTH["auth.py<br/>Google token → session"]
        SCHED["scheduler.py<br/>FIFO queue · failover"]
        STORE["store.py<br/>SQLite quotas"]
        LEARN["learn.py<br/>anonymous log"]
        AUTH --> SCHED
    end

    subgraph S["server/ × N — FastAPI :8811 (GPU machines)"]
        GUARD["guard.py<br/>key · CORS · rate · queue cap"]
        CORE["core.py<br/>prompt build → parse"]
        MODEL["cellgemma-e4b<br/>one GPU, one generation at a time"]
        CORE --> MODEL
    end

    CLIENT -- "self-run: /api proxy or ?api=" --> GUARD
    CLIENT -- "hosted: session token + device id" --> AUTH
    SCHED -- "reserve / refund quota" --> STORE
    SCHED -- "private network + backend key" --> GUARD
    SCHED --> LEARN
```

> [!TIP]
> The gateway's queue lives **in memory**, which is why its launch command hard-codes `--workers 1`. Scaling the gateway horizontally would silently break FIFO ordering — the intended scaling unit is *more `server/` machines* in `GATEWAY_BACKENDS`, not more gateway processes.

Read at the directory level, the repository maps onto this diagram one-to-one:

```
src/        the interface (three.js, no framework): landing, app, simulations, benchmarks, privacy
server/     CellGemma HTTP API (FastAPI): key, browser allow-list, rate limit, queue cap
gateway/    the hosted service's front door: Google sign-in, free-run limits, queue over many GPU machines
deploy/     how to run the hosted service: systemd, HTTPS, firewall, headers, checklist
tests/      browser tests (Playwright) and page-logic tests (vitest)
```

Sources: [README.md](/README.md#L50-L61), [gateway/README.md](/gateway/README.md#L3-L31), [vite.config.js](/vite.config.js#L6-L9)

## Tier 1 — The Browser Client

The frontend is a **Vite multi-page application with no UI framework** — the only runtime dependencies are `three`, `gsap`, and two font packages. One script, `src/main.js`, serves the app, simulations, and benchmarks pages by reading a `data-page` attribute from `<body>` and switching its feature set accordingly, so all three pages share one bundle, one 3D scene, and one run panel.

```mermaid
flowchart LR
    HTML["index.html / app/ …<br/>static markup"] --> MAIN["main.js<br/>page dispatch, fits, dots"]
    MAIN --> LGZ["scene-lazy.js proxy"]
    LGZ -- "dynamic import (≈500 kB)" --> C3D["cell3d.js CellScene"]
    MAIN --> LIVE["live.js createLive<br/>form · status · results"]
    LIVE --> API["api.js client"]
    LIVE --> HOSTED["hosted.js client"]
```

Three patterns inside this tier matter architecturally. First, the 3D engine is loaded through a **lazy proxy** (`scene-lazy.js`): the page renders text and buttons immediately, calls made on the scene are queued until the dynamic import of `cell3d.js` resolves, then replayed in order — the page never waits for ~500 kB of rendering code. Second, the app and models pages enable **on-demand rendering** (`setOnDemand(true)`), drawing frames only when something changes rather than in a continuous loop. Third, the **twin client** split: `api.js` wraps direct server calls with typed `ApiError` kinds (`offline`, `timeout`, `loading`, `auth`, `busy`), while `hosted.js` adds device ids, session storage, and 2-second polling against the gateway — behind the same method names. The visualization internals of `cell3d.js` are the subject of [SDF Geometry Engine](7-sdf-geometry-engine) and [3D Cell Scene & Organelles](8-3d-cell-scene-and-organelles); the UI strategy is expanded in [Framework-Free UI Architecture](10-framework-free-ui-architecture) and [On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes).

Sources: [src/main.js](/src/main.js#L5-L28), [src/scene-lazy.js](/src/scene-lazy.js#L1-L22), [src/api.js](/src/api.js#L21-L84), [src/hosted.js](/src/hosted.js#L29-L80), [package.json](/package.json#L17-L21)

## Tier 2 — The Model Server

`server/server.py` is a FastAPI app with an unusual lifecycle: the process starts *immediately* (so `/health` can answer) while a background thread downloads and loads the model, tokenizer, control cells, and knowledge-graph sentences into a module-level `STATE` dict. A failed load is caught and recorded rather than crashing, so the health endpoint can always say *why* it is not ready — which the Connect screen in the browser surfaces as a plain-language diagnosis.

Two constraints shape everything else here. **One GPU, one generation**: a module-level `GEN_LOCK: threading.Lock` serializes inference, because two concurrent generations would exhaust 24 GB of memory — queueing therefore happens *upstream* (in `guard.py`'s `QueueGate` on a public server, or in the gateway's scheduler in hosted mode). **Pure inference core**: `core.py` is deliberately pure — numpy functions for prompt assembly (with the model card's fixed template) and output parsing, with torch imported only inside the lazy decoder class, so every prompt/parse test runs on a CPU-only CI machine. Protection for publicly reachable servers is entirely **opt-in** via environment variables: bearer key with constant-time comparison, CORS allow-list, per-address rate limit, queue cap, and proxy header trust all switch off by default so a desk-side server behaves exactly like a bare one. The prompt format and dataset decoders are covered in [Prompt Building & Output Parsing](15-prompt-building-and-output-parsing), the serving contract in [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving), and the protection layers in [Access Guard & Rate Limits](17-access-guard-and-rate-limits).

Sources: [server/server.py](/server/server.py#L17-L63), [server/core.py](/server/core.py#L1-L24), [server/guard.py](/server/guard.py#L1-L24), [server/README.md](/server/README.md#L12-L24)

## Tier 3 — The Gateway

The gateway is the only component the public internet talks to in hosted mode, and it performs exactly five jobs: sign-in, limits, queue, proxy, and an anonymous learnings log. Composition is explicit in `create_app`: a FastAPI lifespan builds an `httpx` client, a SQLite-backed `Usage` store, a `Scheduler`, a session signer, and a Google token verifier, then wires them into route handlers with Pydantic models bounding every field (temperature 0.05–1.5, `max_new_tokens` 16–1024, gene symbols matched against a strict regex before anything reaches a GPU machine).

```mermaid
flowchart LR
    AUTH["auth.py<br/>verify Google credential,<br/>issue 12 h session"] --> REQ["app.py handlers"]
    REQ -- "atomic reserve" --> STORE["store.py<br/>users · devices · ips"]
    REQ -- "enqueue Job" --> SCHED["scheduler.py<br/>deque + worker per backend"]
    SCHED -- "POST /predict" --> BK["backend :8811"]
    SCHED -- "failure → 20 s cooldown,<br/>retry once elsewhere" --> BK2["next backend :8811"]
    SCHED -- "finished run" --> LEARN["learn.py<br/>one anonymous JSONL line"]
```

The quota store is the interesting invariant: `reserve()` runs all three counters (account, device, network address) inside a single `BEGIN IMMEDIATE` transaction — *all three are taken or none are* — and `refund()` gives back any run that never reached a model. The network-address counter groups IPv6 visitors by /64 block to stop address rotation, and the stored data is exclusively scrambled ids and integers; no name, email, or run content ever lands in the database. Finished results are held in gateway memory for just 15 minutes for the browser to pick up, then discarded. The auth details live in [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens), quotas in [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits), queue mechanics in [FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover), and the learnings log in [Anonymous Learnings Log](22-anonymous-learnings-log).

Sources: [gateway/app.py](/gateway/app.py#L1-L27), [gateway/app.py](/gateway/app.py#L96-L117), [gateway/scheduler.py](/gateway/scheduler.py#L21-L64), [gateway/store.py](/gateway/store.py#L14-L60), [gateway/README.md](/gateway/README.md#L9-L31), [gateway/README.md](/gateway/README.md#L59-L69)

## Anatomy of a Live Run

Tracing one prediction through hosted mode shows all three tiers cooperating. (Notation: time flows downward; the polling loop is what the visitor experiences as "your place in line".)

```mermaid
sequenceDiagram
    participant Br as Browser (live.js)
    participant Gw as gateway/app.py
    participant Q as scheduler.py
    participant Sv as server/server.py

    Br->>Gw: POST /runs (session token, X-Device-Id, run body)
    Gw->>Gw: verify token · reserve 3 quotas atomically
    Gw->>Q: enqueue Job (FIFO)
    loop every 2 s (tolerates 3 dropped polls)
        Br->>Gw: GET /runs/{id}
        Gw-->>Br: position in queue + wait estimate
    end
    Q->>Sv: POST /predict (backend key, no visitor identity)
    Note over Sv: GEN_LOCK → one generation at a time
    Sv-->>Q: ranked genes + token counts
    Q-->>Gw: Job done (refund if it never reached the model)
    Br->>Gw: GET /runs/{id} → status "done"
    Gw-->>Br: result (held 15 min, never persisted)
```

In self-run mode the same journey compresses to a single hop: `createLive` calls `api.predict()` directly, with an abort controller wired to the panel's cancel button and a timeout stretched to 30 minutes for runs above 1,024 tokens. The run pipeline's client-side mechanics are detailed in [Live Run Pipeline & Results](14-live-run-pipeline-and-results), and the pairing flow that establishes the connection in [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing).

Sources: [src/live.js](/src/live.js#L35-L55), [src/hosted.js](/src/hosted.js#L56-L80), [src/api.js](/src/api.js#L62-L77), [gateway/README.md](/gateway/README.md#L11-L15)

## Cross-Cutting Design Decisions

Four decisions recur across every tier and are worth internalizing before reading the deep dives:

| Decision | Where you see it | Why it holds the system together |
| --- | --- | --- |
| **Interface without model** | `api.js` / `hosted.js` clients, `/api` proxy, `?api=` override | One frontend serves every topology; no prediction logic in the browser |
| **Opt-in protection** | `server/guard.py` env vars; gateway features gated on `GATEWAY_GOOGLE_CLIENT_ID` | A desk-side server behaves like a bare one; hardening never complicates the simple path |
| **Privacy by construction** | Scrambled ids in SQLite, session only in `sessionStorage`, results in memory for 15 min | Compliance is structural, not procedural — there is no personal data to leak |
| **Fail fast, diagnose plainly** | `STATE["error"]` survives load failure; `connect.js` maps ~10 failure codes to sentences | Every failure mode has a human-readable next step instead of a stack trace |

A fifth decision sits at the deployment edge: in the Docker stack only the `web` container (static files plus a `/gateway` proxy) is reachable, the gateway talks to `model:8811` over the compose network, and the model container runs with `HF_HUB_OFFLINE=1` against a pre-seeded cache — the GPU machine never needs egress at runtime. Operational topology belongs to [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment) and [Systemd & Private Network Setup](25-systemd-and-private-network-setup); the full variable catalog is in [Configuration Reference](26-configuration-reference).

Sources: [server/guard.py](/server/guard.py#L1-L57), [src/hosted.js](/src/hosted.js#L17-L19), [gateway/store.py](/gateway/store.py#L1-L3), [deploy/docker/docker-compose.yml](/deploy/docker/docker-compose.yml#L1-L3), [deploy/docker/docker-compose.yml](/deploy/docker/docker-compose.yml#L52-L77)

## Where to Go Next

The deep-dive chapters follow the tiers in reading order. For the visualization stack, continue to [SDF Geometry Engine](7-sdf-geometry-engine), then [3D Cell Scene & Organelles](8-3d-cell-scene-and-organelles), [Gene Dots & Chromosome Mapping](9-gene-dots-and-chromosome-mapping), [Framework-Free UI Architecture](10-framework-free-ui-architecture), and [On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes). For the connection and run pipeline, read [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing), [Hosted Mode & Session Gate](13-hosted-mode-and-session-gate), and [Live Run Pipeline & Results](14-live-run-pipeline-and-results). For the Python services, follow [Prompt Building & Output Parsing](15-prompt-building-and-output-parsing), [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving), [Access Guard & Rate Limits](17-access-guard-and-rate-limits), [Gene Cards & Live Sources](18-gene-cards-and-live-sources), then the gateway series [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens) through [Privacy & Data Minimization](23-privacy-and-data-minimization). If you intend to run the system rather than read it, jump ahead to [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment), and close with the test strategy in [Browser & Unit Test Suite](28-browser-and-unit-test-suite) and [Python Test Layers & Markers](29-python-test-layers-and-markers).