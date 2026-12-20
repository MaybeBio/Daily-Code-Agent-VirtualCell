

This page introduces **OpenCell**, a Health Labs project that gives Google DeepMind's cell model a visual home in your browser. Here you will learn what problem the project solves, what you can do with it, how the repository is organized, and where to go next in this documentation. No prior knowledge of the codebase is assumed — only basic familiarity with web development concepts.

## What OpenCell Does

[CellGemma](https://huggingface.co/google/cellgemma-e4b) is a Gemma-based model from Google DeepMind that predicts how a cell's genes respond to a drug or a gene edit — a task known as **perturbation prediction**, or "virtual cell" modelling. The model's raw answer is a ranked list of gene names, which is hard to read and hard to share. OpenCell fixes this by taking that list and rendering it on a 3D cell: genes that moved light up where they live, **red for switched on and teal for switched off**, with a before/after switch showing the same cell with and without the treatment. One important boundary to internalize early: the predictions are research hypotheses, not medical advice — OpenCell is research-use-only, Apache-2.0 licensed, and independent from Google.

![A 3D cell with the genes that moved labelled, red for up and teal for down](https://github.com/healthlabstech/opencell/blob/main/public/media/step-result.webp?raw=true)

Sources: [README.md](README.md#L14-L18), [README.md](README.md#L16-L18)

> [!TIP]
> The explorer itself has **no model inside it**. It is purely a visual front end — you connect it to a CellGemma server by pasting its address into the Connect screen, and everything after that is visualization. This separation is the single most important architectural fact for understanding the whole repository.

Sources: [docs/CONNECT.md](docs/CONNECT.md#L3-L3)

## Key Features

OpenCell's feature set fits in four verbs, and together they define what the product is for:

| Feature | What it means for you |
| --- | --- |
| **Run a prediction** | Pick a cell type and a treatment (a drug, or a gene switched off), run CellGemma, and watch genes light up in place on the 3D cell. |
| **Understand it** | A plain-language guide follows each run — what moved, what to do next, what not to conclude — plus a knowledge card for every gene from NCBI. |
| **Keep it** | Download results as CSV or JSON, or copy a text summary. Results are not stored on the server. |
| **Learn the ideas** | Two published, lab-checked examples (Simulations) and Google's reported benchmarks are built in, each with cited sources. |

Sources: [README.md](README.md#L20-L26), [CHANGELOG.md](CHANGELOG.md#L24-L41)

Note that only some of CellGemma's 13 datasets ship with control cells today (`tahoe` for drugs and `k562` for gene knockdown), so only drug and gene-knockdown runs execute live; other treatment types are explained in the interface but cannot run yet. Also, the model samples at temperature 0.7, so runs vary between identical requests.

Sources: [README.md](README.md#L78-L84)

## How the System Is Organized

The repository separates cleanly into three cooperating tiers, plus operational support. The **frontend** (`src/`) renders everything you see using three.js with no UI framework; the **model server** (`server/`) wraps CellGemma in a FastAPI HTTP API on port 8811; and the **gateway** (`gateway/`) is the hosted service's front door on port 8800 — the only component the public internet talks to, adding Google sign-in, usage limits, and a queue across several GPU machines. The diagram below shows both connection paths a browser can take:

```mermaid
flowchart LR
    UI["Browser<br/>src/ — three.js, no framework<br/>app · simulations · benchmarks · privacy"]

    subgraph HOSTED["Hosted path (opencell.healthlabs.tech)"]
        GW["gateway/ :8800<br/>Google sign-in · quotas · FIFO queue · proxy cache"]
    end

    subgraph GPU["GPU machines — server/ :8811 (FastAPI + CellGemma e4b, ~16 GB)"]
        S1["GPU machine 1"]
        S2["GPU machine N"]
    end

    UI -- "hosted: short-lived session token" --> GW
    UI -- "self-host: API key, direct" --> S1
    GW -- "private network + backend key" --> S1
    GW -- "failover retry" --> S2
```

The hosted website runs this exact code: visitors reach the gateway, which forwards work to one or more `server/` machines over a private network. The GPU machines never see a visitor's token or IP address.

Sources: [README.md](README.md#L48-L57), [gateway/README.md](gateway/README.md#L4-L6), [server/README.md](server/README.md#L4-L6)

> [!TIP]
> The gateway's queue lives **in memory**, which is why its run command insists on `--workers 1` — a second worker process would have a separate queue and break first-in-first-out ordering. If you later deploy the gateway, carry this constraint with you.

Sources: [gateway/README.md](gateway/README.md#L16-L29)

## Three Ways to Run It

One codebase supports three usage modes with increasing control and hardware demands. Each has its own documentation page, so here is just the shape of the choice:

| Mode | You need | Good for |
| --- | --- | --- |
| **Use the hosted site** | A Google account · 5 free runs | Trying it in a minute |
| **Bring your own server** | A CellGemma server (`server/`) + its address and key | Your own GPU or cloud, no limits from us |
| **Self host everything** | An NVIDIA GPU with ~24 GB memory | Full control — nothing leaves your machine |

Sources: [README.md](README.md#L28-L34)

## Technology at a Glance

The stack is deliberately small, which makes the project approachable for beginners. The frontend avoids React/Vue entirely — it is hand-written modules driving three.js scenes — and the backends are plain Python with FastAPI/uvicorn.

| Layer | Technology | Notes |
| --- | --- | --- |
| Interface | three.js 0.187, GSAP 3.15.1, vanilla JS (ES modules) | No UI framework; Vite 8 bundles it; Node ≥ 22.12 |
| Model server | Python, FastAPI/uvicorn, PyTorch | Port 8811; ~16 GB model weights |
| Gateway | Python, FastAPI/uvicorn, SQLite usage DB | Port 8800; Google OAuth token checks |
| Tests | Playwright (browser), Vitest (page logic), pytest (Python layers) | `live` markers hit a real model; `network` markers read public data |
| Deployment | Docker, Caddy/nginx, systemd, Cloudflare Tunnel | See `deploy/` |

Sources: [package.json](package.json#L6-L27), [gateway/README.md](gateway/README.md#L47-L49), [README.md](README.md#L66-L76)

## Repository Layout

The directory tree mirrors the architecture one-to-one, so the folder names are your map. A condensed view with each directory's role:

```
opencell/
├── src/        the interface (three.js, no framework): landing, app,
│               simulations, benchmarks, privacy
├── server/     CellGemma HTTP API (FastAPI): key, browser allow-list,
│               rate limit, queue cap
├── gateway/    the hosted service's front door: Google sign-in,
│               free-run limits, queue over many GPU machines
├── deploy/     how to run the hosted service: systemd, HTTPS,
│               firewall, headers, checklist
├── docs/       setup guides (CONNECT.md)
├── tests/      browser tests (Playwright) and page-logic tests (vitest)
├── public/     brand assets, media, data files, robots/sitemap
├── scripts/    build tooling (pages, OG images, SEO, locations)
└── index.html  the landing page
```

Sources: [README.md](README.md#L48-L57)

An interesting frontend detail visible in the entry point: a single script, `src/main.js`, serves three different pages (the live app, the simulations, and the benchmarks) by reading `document.body.dataset.page` and adjusting which examples it shows — an example of the project's framework-free, minimal-dependency philosophy in action.

Sources: [src/main.js](src/main.js#L19-L20)

## Where to Go Next

This catalog is ordered as a guided path. If you want to see OpenCell running before reading code, start with the setup instructions; if you prefer to understand structure first, jump to the layout and architecture pages. A recommended progression for beginners:

1. **[Quick Start](2-quick-start)** — get the explorer and a model server running on one machine, step by step.
2. **[Three Ways to Run](3-three-ways-to-run)** — choose between hosted, bring-your-own-server, and full self-hosting, with the trade-offs of each.
3. **[Project Layout](4-project-layout)** — a file-by-file tour of the directories introduced above.
4. **[Architecture Overview](5-architecture-overview)** — how requests flow between browser, gateway, and GPU machines.
5. Then go deeper in the *Deep Dive* sections — for example **[SDF Geometry Engine](7-sdf-geometry-engine)** if you are curious how the 3D cell is drawn, or **[Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens)** for the hosted service's authentication model.
