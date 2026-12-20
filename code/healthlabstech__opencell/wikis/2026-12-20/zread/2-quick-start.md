

This page gets you from a fresh clone to your first CellGemma prediction running in the browser. OpenCell is a **visual front end** — it has no model inside it. The interface (`src/`, plain JavaScript + three.js) talks over HTTP to a FastAPI model server (`server/`) that serves `google/cellgemma-e4b`, Google DeepMind's open model for perturbation prediction. The fastest possible start needs no setup at all; the full self-hosted start is four commands plus one PyTorch install.

Sources: [README.md](README.md#L1-L14), [docs/CONNECT.md](docs/CONNECT.md#L1-L5)

## Architecture at a Glance

Before running anything, it helps to know what the two processes do. The browser never loads model weights — it only sends a prediction request and receives a ranked list of genes, which it then renders as dots lighting up on a 3D cell. The server holds the ~16 GB of model weights on a GPU and answers one request at a time.

```mermaid
graph LR
    subgraph "Your browser (localhost:4330)"
        UI["OpenCell interface<br/>src/ — three.js, no framework"]
    end
    subgraph "Your GPU machine"
        PROXY["Vite dev proxy<br/>/api → upstream"]
        SRV["CellGemma API<br/>server/ — FastAPI, port 8811"]
        MODEL["google/cellgemma-e4b<br/>~16 GB weights, bf16"]
    end
    UI -- "/api/predict" --> PROXY
    PROXY -- "http://localhost:8811" --> SRV
    SRV --> MODEL
```

Sources: [README.md](README.md#L50-L59), [vite.config.js](vite.config.js#L4-L8), [server/server.py](server/server.py#L39-L55)

## Prerequisites

The model server is the only heavy part of this system. If you skip self-hosting and use the hosted site instead, none of the table below applies — a modern browser is enough.

| Requirement | Details | Applies to |
| --- | --- | --- |
| NVIDIA GPU | ~24 GB memory or more; the weights alone are ~16 GB in bf16 | Model server only |
| Disk space | ~20 GB free for the model weights | Model server only |
| PyTorch (CUDA build) | Installed by **you** — only you know which build matches your GPU | Model server only |
| Python | 3.10 or newer (`start.sh` refuses to run otherwise) | Model server only |
| Node.js | ≥ 22.12 (enforced by `package.json` engines) | Interface only |

Sources: [docs/CONNECT.md](docs/CONNECT.md#L7-L11), [package.json](package.json#L6-L16), [server/start.sh](server/start.sh#L13-L14), [server/README.md](server/README.md#L4-L6)

## Choose Your Path: Three Ways to Run

OpenCell offers three entry points, all using the same code. Pick based on whether you have a GPU today and how much control you want.

| Path | You need | Good for | Time to first prediction |
| --- | --- | --- | --- |
| **A. Hosted site** | A Google account (5 free runs) | Trying it right now | ~1 minute |
| **B. Your server + hosted-style explorer** | A running CellGemma server's address and key | You have cloud GPU access | ~15 minutes + model download |
| **C. Self-host everything on one machine** | One NVIDIA GPU machine (~24 GB) | Full control; nothing leaves your machine | ~15 minutes + 16 GB download |

![Prediction result: a 3D cell with genes lit up red (up) and teal (down)](https://github.com/healthlabstech/opencell/blob/main/public/media/step-result.webp?raw=true)

Sources: [README.md](README.md#L25-L48)

## Path A: The Hosted Site (Zero Setup)

Open [opencell.healthlabs.tech/app/](https://opencell.healthlabs.tech/app/) in your browser, sign in with Google, and you get 5 free prediction runs. The hosted service runs the same code you see in this repository: visitors talk to the `gateway/` front door, which dispatches to GPU machines running `server/` on a private network. Your Google identity is used only to verify you are a person and count your runs — results are never saved server-side, so download them if you want to keep them.

Sources: [README.md](README.md#L27-L31), [README.md](README.md#L61-L65)

## Path B: Self-Host Everything in Five Steps

This is the path the repository is optimized for. It runs the model server and the browser interface on one machine with an NVIDIA GPU.

```mermaid
flowchart TD
    A["1. Install PyTorch<br/>pytorch.org/get-started/locally/"] --> B["2. cd server && ./start.sh<br/>creates .venv, installs deps"]
    B --> C{"torch importable?"}
    C -- "no" --> A
    C -- "yes" --> D["Server loads on :8811<br/>first start downloads ~16 GB"]
    D --> E["3. curl localhost:8811/health<br/>wait for ok: true"]
    E --> F["4. cd .. && npm install<br/>CELLGEMMA_UPSTREAM=... npm run dev"]
    F --> G["5. Open localhost:4330/app/<br/>run your first prediction"]
```

### Step 1 — Install PyTorch for your GPU

The server cannot guess which CUDA build you need. Visit [pytorch.org/get-started/locally](https://pytorch.org/get-started/locally/), pick your system, and run the pip command it shows. `start.sh` checks for PyTorch up front and exits with exactly this instruction if it is missing, so do this first to save a round trip.

Sources: [server/start.sh](server/start.sh#L24-L30), [docs/CONNECT.md](docs/CONNECT.md#L25-L27)

### Step 2 — Clone and start the model server

```bash
git clone https://github.com/healthlabstech/opencell
cd opencell/server
./start.sh
```

The launcher creates an isolated Python virtual environment (`.venv`) next to the script, installs the remaining dependencies (transformers, accelerate, FastAPI, uvicorn — but *not* PyTorch), warns if no CUDA device is visible, and starts uvicorn on **port 8811**. The first start downloads the model — about 16 GB — and prints `Application startup complete` when ready. If you want a background process with logs and a PID file instead, `./run.sh start | stop | status | logs` is the alternative launcher.

Sources: [README.md](README.md#L33-L41), [server/start.sh](server/start.sh#L16-L41), [server/requirements.txt](server/requirements.txt#L1-L11), [server/run.sh](server/run.sh#L9-L20)

> [!TIP]
> The `.venv` is created with `--system-site-packages`, which means PyTorch installed globally for your GPU is **reused rather than re-downloaded** inside the virtual environment. This is why Step 1 comes before Step 2 — a GPU-appropriate CUDA build already on your system is picked up automatically.

### Step 3 — Verify the server is healthy

```bash
curl http://localhost:8811/health
```

When the response contains `"ok": true`, the model is loaded and ready. The model loads **in a background thread** at startup, so the port opens before the weights are ready — if you curl early you will get a `503 "model is still loading"` instead of an error. Loading takes from about a minute to several minutes; the `/health` route also reports the GPU name, load time, and call counters.

Sources: [docs/CONNECT.md](docs/CONNECT.md#L36-L42), [server/server.py](server/server.py#L64-L72), [server/server.py](server/server.py#L110-L114), [server/README.md](server/README.md#L15)

### Step 4 — Start the explorer interface

```bash
cd opencell
npm install
npm run dev
```

This starts a Vite dev server on **port 4330** (Node ≥ 22.12 required). By default, Vite proxies every `/api/...` request to `http://localhost:8811` — so a server on the same machine needs no extra configuration. If your model server lives elsewhere, point the proxy at it: `CELLGEMMA_UPSTREAM=http://host:8811 npm run dev`. The proxy timeout is set to 300 seconds because a single generation can be slow on smaller cards.

Sources: [package.json](package.json#L9-L16), [vite.config.js](vite.config.js#L4-L14), [docs/CONNECT.md](docs/CONNECT.md#L43-L49)

### Step 5 — Connect and run your first prediction

Open `http://localhost:4330/app/`. With the Vite proxy in place (Step 4), the explorer **connects to the server automatically**. Alternatively, skip the proxy entirely: choose **Bring your CellGemma API key** on the app screen, type `http://localhost:8811` into the Connect screen, and press **Test and connect** — the explorer accepts any server address this way.

Now pick a cell and a treatment (a drug, or a gene switched off), run the prediction, and watch genes light up where they live inside the 3D cell: **red for switched on, teal for switched off**. A before/after toggle shows the same cell with and without the treatment, each gene links to an NCBI card, and results can be downloaded as CSV or JSON.

![From form to run to result: the OpenCell prediction flow](https://github.com/healthlabstech/opencell/blob/main/public/media/step-run.webp?raw=true)

Sources: [docs/CONNECT.md](docs/CONNECT.md#L49-L51), [README.md](README.md#L20-L23)

## Project Layout: What You Just Started

The five-step path above started exactly two of these directories. Knowing which piece lives where makes the rest of the documentation easier to navigate.

```
opencell/
├── src/       ← started in Step 4: the interface (three.js, no framework)
├── server/    ← started in Step 2: CellGemma HTTP API (FastAPI, port 8811)
├── gateway/   ← NOT started: the hosted service's front door (Google sign-in, queues)
├── deploy/    ← NOT started: systemd, HTTPS, firewall recipes for the hosted service
├── docs/      ← setup guides, incl. cloud GPUs and team servers
└── tests/     ← browser tests (Playwright) and page-logic tests (vitest)
```

Sources: [README.md](README.md#L50-L61)

## Troubleshooting the First Run

The Connect screen translates every common failure into a human-readable message. These are the errors you are most likely to meet, with the fix taken directly from the project's own diagnostics table.

| Symptom | What it means | Fix |
| --- | --- | --- |
| `start.sh` exits: "PyTorch is not installed" | No PyTorch in your Python | Install the CUDA build from pytorch.org, then rerun |
| Server warns "cannot see a GPU" | PyTorch works but has no CUDA device | Check driver / `nvidia-smi`; CPU inference will fail on 16 GB weights |
| `curl /health` returns 503 "model is still loading" | Background load not finished | Wait and curl again; first load takes minutes |
| `/health` says `model failed to load` | Usually not enough GPU memory | Read the server log; you likely need ≥ 24 GB |
| "This page is on https, but that server is plain http" | Browser blocks mixed content | Run the explorer on localhost, or give the server an HTTPS address (e.g. `cloudflared tunnel`) |
| "This server needs an access key" | `CELLGEMMA_API_KEY` is set on the server | Paste the key on the Connect screen |
| 429 "Too many requests" | Rate limit (`CELLGEMMA_RATE_PER_MIN`) hit | Wait the seconds named in `Retry-After` |

Sources: [docs/CONNECT.md](docs/CONNECT.md#L114-L124), [server/start.sh](server/start.sh#L24-L37), [server/server.py](server/server.py#L95-L107)

## Configuration You May Actually Need

Everything on the server is **off by default** — a machine on your own desk behaves with no configuration at all. These environment variables become relevant the moment you expose the server beyond `localhost`; the same variables are honored by the Docker compose file.

| Variable | Default | What it does |
| --- | --- | --- |
| `CELLGEMMA_PORT` | `8811` | Port the API listens on |
| `CELLGEMMA_BIND` | `0.0.0.0` | Use `127.0.0.1` to keep the server private to one machine |
| `CELLGEMMA_API_KEY` | *(off)* | Requires `Authorization: Bearer <key>` on every route except `/health` |
| `CELLGEMMA_CORS` | *(any site)* | Comma-separated browser origins allowed to call the server |
| `CELLGEMMA_RATE_PER_MIN` | *(off)* | Runs per minute per visitor address; 429 with `Retry-After` on excess |
| `CELLGEMMA_MAX_QUEUE` | *(off)* | Cap on runs waiting or running at once |
| `CELLGEMMA_SHARE_DIR` | *(off)* | Enables opt-in visitor-shared runs, saved to `shares.jsonl` |
| `CELLGEMMA_UPSTREAM` | `http://localhost:8811` | Vite-side: where the dev proxy forwards `/api` calls |

Sources: [docs/CONNECT.md](docs/CONNECT.md#L93-L106), [server/start.sh](server/start.sh#L8-L10), [server/docker-compose.yml](server/docker-compose.yml#L6-L12), [vite.config.js](vite.config.js#L7)

> [!TIP]
> Two honest caveats from the maintainers: `server/start.sh` has not been fully exercised on a clean machine (only its "PyTorch missing" path was), and the Docker files in `server/` are **written but never built or run** — treat Docker as a starting point and prefer the shell launcher for a first attempt.

## Where to Go Next

You now have two processes running: a model server on port 8811 and an explorer on port 4330. Continue in this order:

1. **[Three Ways to Run](3-three-ways-to-run)** — a deeper comparison of hosted vs. bring-your-own-server vs. fully self-hosted, including cloud GPU options.
2. **[Project Layout](4-project-layout)** — a guided tour of every directory you cloned.
3. **[Architecture Overview](5-architecture-overview)** — how the interface, server, and gateway interlock end to end.
4. **[Connect Screen & Server Pairing](12-connect-screen-and-server-pairing)** — what "Test and connect" from Step 5 actually does under the hood.
5. Running this on a cloud GPU or for a team? **[Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment)** picks up where Path 3 of [docs/CONNECT.md](docs/CONNECT.md) leaves off.
