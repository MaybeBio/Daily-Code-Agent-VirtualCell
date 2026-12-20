

OpenCell is built as two halves: a **visual interface** (the browser app in `src/`) and a **CellGemma model server** (the Python API in `server/`). The interface holds no model — it draws the cell, the genes and the results, while an HTTP server does the actual prediction. Because those halves are separated, the same web page can run against three different sources of compute: the project's hosted service, a server you point it at, or everything running on your own machine. This page walks through each of the three ways, what you need for each, and how the app itself decides which one you are using.

Sources: [README.md](README.md#L19-L23), [docs/CONNECT.md](docs/CONNECT.md#L1-L4), [src/api.js](src/api.js#L1-L3)

## One Interface, Three Sources of Compute

The project's README states the choice plainly in its "Three ways to run it" table. **Use the hosted site** needs only a Google account and gives you 5 free runs — good for trying it in a minute. **Bring your own server** needs a CellGemma server you start (from `server/`) plus its address and key — good for running on your own GPU or cloud with no limits from the project. **Self host everything** needs an NVIDIA GPU with about 24 GB of memory — good for full control, where nothing ever leaves your machine.

![A 3D cell with the genes that moved labelled, red for up and teal for down](https://github.com/healthlabstech/opencell/blob/main/public/media/step-result.webp?raw=true)

| | Way 1 · Hosted site | Way 2 · Bring your own server | Way 3 · Self host everything |
| --- | --- | --- | --- |
| **You need** | A Google account | A CellGemma server (`server/`) + its address and key | NVIDIA GPU with ~24 GB memory |
| **Runs on** | Health Labs' GPU machines | Your GPU, cloud GPU, or team server | Your machine, end to end |
| **Limits** | 5 free runs per account | Whatever you set (`CELLGEMMA_RATE_PER_MIN`, `CELLGEMMA_MAX_QUEUE`) | Only your own hardware |
| **Data goes** | To the hosted gateway | Only to your server | Nowhere — stays local |
| **Where you pick it** | Gate screen → "Use live" | Gate screen → "Bring your CellGemma API key" | Gate screen → "Self host it" |

Sources: [README.md](README.md#L38-L45), [src/gate.js](src/gate.js#L46-L66)

The three topologies look like this. Note that the hosted site and "bring your own server" both use **the same static web app** — only the address the browser talks to changes:

```mermaid
flowchart TB
    subgraph W1["Way 1 · Hosted site"]
        B1[Browser] -- "Google sign-in + HTTPS" --> GW["gateway/<br>(queues, quotas)"]
        GW -- "private network" --> S1["server/<br>GPU machine 1"]
        GW -- "private network" --> S2["server/<br>GPU machine 2"]
    end
    subgraph W2["Way 2 · Bring your own server"]
        B2[Browser] -- "address + Bearer key<br>(or /api dev proxy)" --> S3["server/<br>your GPU / cloud GPU"]
    end
    subgraph W3["Way 3 · Self host everything"]
        B3[Browser<br>npm run dev] -- "localhost:4330 → /api proxy" --> S4["server/<br>localhost:8811"]
    end
```

Sources: [README.md](README.md#L60-L69), [deploy/README.md](deploy/README.md#L5-L9), [vite.config.js](vite.config.js#L1-L5)

## Way 1: Use the Hosted Site

The hosted option is the zero-install path: you open the app in a browser, sign in with Google, and runs are queued on the project's own GPU machines. The **gate** (`src/gate.js`) is the front door that offers this choice first — the "Use live" card shows how many of your 5 free runs remain, and is disabled if the gateway is unreachable. The gate never decides anything itself; it draws the options and calls back into the app when you choose.

Sources: [src/gate.js](src/gate.js#L1-L2), [src/gate.js](src/gate.js#L46-L51)

Under the hood, the hosted client (`src/hosted.js`) talks **only to the gateway** (`gateway/app.py`) and never sees a model server directly. Sign-in sends a Google credential to `/auth/google` in exchange for a session token that lives in `sessionStorage` — it ends when the tab closes. Each run is a `POST /runs` followed by polling `/runs/{id}` every 2 seconds until it finishes, with `runs_left` updated along the way. A random device id is kept in `localStorage` purely to count free runs per browser; the hosted client deliberately exposes the same method names as the direct client (`health`, `datasets`, `predict`, …), so the rest of the page does not care which one it holds.

Sources: [src/hosted.js](src/hosted.js#L1-L3), [src/hosted.js](src/hosted.js#L19-L25), [src/hosted.js](src/hosted.js#L27-L43)

If you would rather not sign in, the gate's privacy note says so honestly — the Google account is used only to check you are a person and to count free runs; a scrambled id and a number are kept, never your name or email — and points you to the GitHub repo to self-host instead.

Sources: [src/gate.js](src/gate.js#L5-L16), [README.md](README.md#L71-L74)

## Way 2: Bring Your Own Server

This way is for people who have (or can rent) a GPU. You start the CellGemma API yourself and paste its address into the Connect screen. The server start is deliberately one command: `cd server && ./start.sh` creates a private `.venv`, reuses your GPU's existing PyTorch install, installs the remaining requirements, warns if no CUDA GPU is visible, and starts uvicorn on port 8811. The first start downloads the model weights (about 16 GB).

Sources: [server/start.sh](server/start.sh#L1-L6), [server/start.sh](server/start.sh#L13-L31), [server/start.sh](server/start.sh#L38-L42)

There are two variations documented in `docs/CONNECT.md`: **Path 2** runs the server on a rented cloud GPU (protected with `CELLGEMMA_API_KEY`, `CELLGEMMA_CORS` and a Cloudflare quick tunnel for HTTPS), and **Path 3** runs it under Docker for a team. The Connect screen even embeds these as copy-paste tabs via `setupPaths()` — "On my computer", "On a cloud GPU", "A server my team runs" — each with an honest note about what has and has not been tested.

Sources: [docs/CONNECT.md](docs/CONNECT.md#L33-L56), [src/connect.js](src/connect.js#L87-L115)

On the browser side, the direct client (`src/api.js`) decides which address to use with a clear priority chain: the `?api=` URL parameter wins, then the connection you saved earlier via the Connect screen, and finally `/api` — the dev-server proxy. That proxy (configured in `vite.config.js`) forwards `/api/*` to `CELLGEMMA_UPSTREAM` (default `http://localhost:8811`), which is why the quick-start can work with no manual connection step at all. Authentication, when your server asks for it, is a standard `Authorization: Bearer <key>` header.

Sources: [src/api.js](src/api.js#L1-L3), [src/api.js](src/api.js#L16-L20), [vite.config.js](vite.config.js#L1-L5)

The Connect screen (`src/connect.js`) does the hard part of making this beginner-proof: `testConnection()` probes `/health`, distinguishes "server offline" from "browser blocked by CORS" (with a deliberate second `no-cors` request), detects mixed-content problems (an `https` page cannot call a plain `http` server except on localhost), checks whether a key is required, and returns one of ten named problems — each with a plain-words fix. Your address and key are stored only in this browser (`localStorage` keys `cellgemma.api` and `cellgemma.key`), and "Forget" wipes them.

| Server variable | What it does |
| --- | --- |
| `CELLGEMMA_PORT` | Port, default 8811 |
| `CELLGEMMA_API_KEY` | All routes except `/health` need a Bearer key |
| `CELLGEMMA_CORS` | Comma-separated browser origins allowed to call the server |
| `CELLGEMMA_RATE_PER_MIN` | Runs per minute per visitor address (HTTP 429 beyond) |
| `CELLGEMMA_MAX_QUEUE` | Cap on runs waiting or running at once (GPU does one at a time) |
| `CELLGEMMA_TRUST_PROXY` | `1` to read visitor address from `X-Forwarded-For` |
| `CELLGEMMA_MODEL` | Model id, default `google/cellgemma-e4b` |

| Connect screen message | Meaning | Fix |
| --- | --- | --- |
| This page is on https, but that server is plain http | Browser blocks mixed content | Open locally, or give the server an HTTPS address (tunnel/proxy) |
| Nothing answered at that address | Not running, wrong address/port, firewall | Check the server is up and the port open |
| The server is there, but it will not talk to this page | CORS allow-list misses this site | Set `CELLGEMMA_CORS` to the page's address |
| Connected. The model is still loading | First start loads ~16 GB | Wait, press Test again |
| This server needs an access key | `CELLGEMMA_API_KEY` is set | Paste the key into the key box |

Sources: [src/connect.js](src/connect.js#L59-L79), [src/connect.js](src/connect.js#L4-L5), [docs/CONNECT.md](docs/CONNECT.md#L58-L70), [docs/CONNECT.md](docs/CONNECT.md#L78-L88)

## Way 3: Self Host Everything

The third way is the full open-source path: clone the repo, start the model server, start the interface — nothing leaves your machine. The README's quick start is three steps, and the gate screen embeds the identical three steps (`SELF_HOST_STEPS` in `src/gate.js`) with copy buttons, so you never have to leave the browser:

```bash
git clone https://github.com/healthlabstech/opencell
cd opencell

# 1. the model server (downloads the model, about 16 GB, on first start)
cd server && ./start.sh &
cd ..

# 2. the interface
npm install
npm run dev   # open http://localhost:4330/app/
```

Sources: [README.md](README.md#L47-L58), [src/gate.js](src/gate.js#L18-L22), [src/gate.js](src/gate.js#L37-L45)

Because both halves run locally, the browser connects through the dev proxy automatically — no key, no CORS configuration, no tunnel. This is also the only way listed as "run end to end with the real model" in the project's testing notes; the cloud and Docker paths reuse the same server commands but their tunnel and container steps are documented as not yet exercised on a clean machine, which `docs/CONNECT.md` states up front.

Sources: [vite.config.js](vite.config.js#L1-L5), [docs/CONNECT.md](docs/CONNECT.md#L12-L20)

## How the App Decides Which Way You Are On

The mode selection is worth understanding, because it explains why the three ways feel seamless. On app load, `src/main.js` creates **both** clients up front: a direct client pointed at the default chain (`?api=` → saved connection → `/api` proxy) and — only if `config.js` sets a `gateway` address — a hosted client. The choice between them is stored in `sessionStorage` under `cellgemma.mode`:

```mermaid
flowchart TD
    A[App loads on /app/] --> B{Saved mode in<br>sessionStorage?}
    B -- "own, or live + signed in" --> C[Skip gate,<br>startApp mode]
    B -- none --> D[Show gate screen]
    D --> E{Your choice}
    E -- "Use live" --> F[Google sign-in<br>→ hosted client]
    E -- "Bring your CellGemma API key" --> G[Connect screen<br>→ direct client]
    E -- "Self host it" --> H[Show copy-paste steps<br>→ GitHub]
    C & F & G --> I[startApp picks:<br>api = hosted or direct]
    I --> J[enterLive: same UI either way]
```

Sources: [src/main.js](src/main.js#L212-L218), [src/main.js](src/main.js#L397-L423)

When you pick, `startApp(mode)` does the whole switch in one line — `api = mode === "live" && hostedClient ? hostedClient : direct` — then builds the live-run UI around whichever client it got and refreshes the status pill every 20 seconds. If you chose "own", the address (and optional key) come from your saved Connect-screen connection; setting `gateway: ""` in `public/config.js` hides the hosted option entirely, which is exactly what a self-deployment does.

Sources: [src/main.js](src/main.js#L397-L410), [public/config.js](public/config.js#L1-L5)

## Choosing and Reading On

A practical rule of thumb for beginners: start with **Way 1** if you just want to see the model work (a Google account, 5 free runs, nothing installed); move to **Way 2** when you want unlimited runs on hardware you control and are comfortable with a terminal; commit to **Way 3** when you want the entire stack — interface and model — on your own machine with no external calls. The hardware floor for any self-hosted path is the same, because the model weights are about 16 GB in bf16 and a 24 GB card is the sensible minimum.

Sources: [README.md](README.md#L38-L45), [docs/CONNECT.md](docs/CONNECT.md#L6-L10)

To go deeper from here, the natural next stops in this documentation are:

- [Quick Start](2-quick-start) — the fastest condensed setup walkthrough
- [Project Layout](4-project-layout) — where `src/`, `server/`, `gateway/` and `deploy/` live in the tree
- [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing) — the full anatomy of the Connect screen used in Way 2
- [Hosted Mode & Session Gate](13-hosted-mode-and-session-gate) — the gate, sign-in and hosted client behind Way 1
- [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving) — what `server/` actually executes per run
- [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment) — running the hosted service yourself for a lab or team
