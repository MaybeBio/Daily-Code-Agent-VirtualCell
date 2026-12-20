

This page is your map of the OpenCell repository. Before you open a single file, you will know what each top-level directory is for, which parts are website code and which are Python services, and where to look when you want to change something specific. The repository is not one program — it is three cooperating pieces (a browser interface, a model server, and a hosted gateway) plus the build and test tooling around them, so a reliable mental map is the highest-leverage thing you can build first.

Sources: [README.md](/README.md#L1-L3)

## The Big Picture: One Repository, Three Tiers

OpenCell is a visual interface for CellGemma — Google DeepMind's open model that predicts how a cell's genes respond to a drug or a gene edit. The project's core idea, stated in the README, is that the model's raw output (a ranked list of gene names) is hard to read, so OpenCell renders it on an interactive 3D cell in the browser. That single purpose explains almost every directory: one tier draws, one tier computes, and one tier lets strangers use it safely.

Sources: [README.md](/README.md#L1-L15)

![A 3D cell with the genes that moved labelled, red for up and teal for down](https://github.com/healthlabstech/opencell/blob/main/public/media/step-result.webp?raw=true)

The three tiers map directly onto three supported usage modes, which the README summarizes in a table. If you only use the hosted site, you touch none of the server code. If you bring your own server, the `server/` directory becomes your concern. If you self-host everything, all three tiers run on your hardware.

| Run mode | You need | Relevant directories |
| --- | --- | --- |
| Hosted site | A Google account (5 free runs) | none — read-only consumer |
| Bring your own server | A `server/` deployment, its address and key | `server/` + frontend |
| Self host everything | An NVIDIA GPU with ~24 GB memory | `server/`, frontend, `deploy/` |

Sources: [README.md](/README.md#L28-L34)

The README itself contains the most authoritative directory map, under the heading "How it fits together." It is worth committing this to memory before anything else, because every other page in this documentation refers back to these six directories:

| Directory | Role |
| --- | --- |
| `src/` | The interface (three.js, no framework): landing, app, simulations, benchmarks, privacy |
| `server/` | CellGemma HTTP API (FastAPI): key, browser allow-list, rate limit, queue cap |
| `gateway/` | The hosted service's front door: Google sign-in, free-run limits, queue over many GPU machines |
| `deploy/` | How to run the hosted service: systemd, HTTPS, firewall, headers, checklist |
| `docs/` | Setup guides |
| `tests/` | Browser tests (Playwright) and page-logic tests (vitest) |

Sources: [README.md](/README.md#L50-L59)

The hosted service reuses exactly the same code: visitors talk to `gateway/`, and the gateway talks to one or more `server/` machines over a private network. This is why there is no separate "hosted site" codebase — the deployment story in `deploy/` is the only extra ingredient. The following diagram shows how the directories relate at runtime:

```mermaid
flowchart TB
    subgraph web["Website - static pages + src/"]
        LP["index.html<br/>hand-written landing"]
        PAGES["app/ simulations/ benchmarks/<br/>models/ privacy/"]
        MAIN["src/main.js<br/>three.js - no framework"]
    end
    subgraph srv["server/ - CellGemma HTTP API"]
        API["server.py - FastAPI on :8811<br/>core.py guard.py sources.py"]
    end
    subgraph gwd["gateway/ - hosted front door"]
        GW["app.py on :8800<br/>auth.py scheduler.py<br/>store.py learn.py"]
    end
    GPU["google/cellgemma-e4b<br/>NVIDIA GPU, about 24 GB"]
    LP --> MAIN
    PAGES --> MAIN
    MAIN -- "dev proxy /api or a pasted URL" --> API
    MAIN -- "https, hosted mode" --> GW
    GW -- "private network + shared key" --> API
    API --> GPU
```

Sources: [README.md](/README.md#L61-L62), [gateway/README.md](/gateway/README.md#L3-L7)

## Condensed Directory Tree

Here is the same layout, annotated for beginners. Note the convention used throughout the repo: a directory containing only an `index.html` is a website page, while directories containing `.py` files are Python services.

```text
opencell/
├── index.html                 # landing page (hand-written)
├── app/                       # the prediction explorer page
├── simulations/               # published, lab-checked examples
├── benchmarks/                # Google's reported benchmark scores
├── models/                    # model catalogue page
├── privacy/                   # privacy policy page
├── src/                       # ALL frontend JS/CSS (no framework)
├── public/                    # static assets: brand/, media/, data/, config.js
├── scripts/                   # build-time generators (pages, SEO, OG images)
├── server/                    # Python: FastAPI model server, port 8811
├── gateway/                   # Python: hosted-service gateway, port 8800
├── deploy/                    # systemd unit, env examples, Caddy, Docker
├── docs/                      # CONNECT.md - the step-by-step setup guide
├── tests/                     # Playwright e2e specs + vitest unit tests
├── video/                     # launch video production assets (standalone)
├── vite.config.js             # frontend build + dev proxy + unit-test config
└── package.json               # npm scripts and dependencies
```

Sources: [README.md](/README.md#L50-L59)

## The Website Layer: Pages, `src/` and `public/`

The frontend is a **multi-page static site** built with Vite. Two facts will save you hours of confusion. First, most pages are *generated*: `scripts/build-pages.mjs` writes the `index.html` of the app, simulations, benchmarks, models and privacy pages so they share one header, footer and "About" dialog, while the landing page `index.html` is written by hand. Second, each page declares its identity with a `data-page` attribute on the `<body>` tag — the app page uses `data-page="app"`, the landing uses `data-page="landing"`.

> [!TIP]
> One bundled script serves three different pages. `src/main.js` reads `document.body.dataset.page` and behaves as the live predictor (`app`), the published examples (`sim`), or the benchmark viewer (`bench`). If you are hunting for the logic behind a button on any of those pages, `src/main.js` is almost always where it lives.

Sources: [scripts/build-pages.mjs](/scripts/build-pages.mjs#L1-L5), [scripts/build-pages.mjs](/scripts/build-pages.mjs#L175-L180), [src/main.js](/src/main.js#L17-L22), [app/index.html](/app/index.html#L26)

| Page | Location | HTML written by | JS entry |
| --- | --- | --- | --- |
| Landing | `index.html` | by hand | `src/landing.js` |
| Predict (app) | `app/index.html` | `scripts/build-pages.mjs` | `src/main.js` |
| Simulations | `simulations/index.html` | `scripts/build-pages.mjs` | `src/main.js` |
| Benchmarks | `benchmarks/index.html` | `scripts/build-pages.mjs` | `src/main.js` |
| Models | `models/index.html` | `scripts/build-pages.mjs` | `src/main.js` |
| Privacy | `privacy/index.html` | `scripts/build-pages.mjs` | `src/landing.js` |

Sources: [scripts/build-pages.mjs](/scripts/build-pages.mjs#L175-L180)

Inside `src/`, the JavaScript is grouped by concern, with no framework — the only real dependency is three.js for 3D rendering, plus GSAP for motion and variable fonts. The module names are deliberately descriptive, so the import list at the top of `main.js` doubles as a table of contents for the frontend.

| Group | Files | Purpose |
| --- | --- | --- |
| 3D visualization | `cell3d.js`, `cellmodel.js`, `sdf.js`, `clay.js`, `organelles.js`, `nucleusbowl.js`, `genedots.js`, `detail3d.js`, `hero3d.js`, `screen.js`, `scene-lazy.js` | Geometry, organelles, gene dots, lazy-loaded scenes |
| App data & logic | `main.js`, `data.js`, `api.js`, `connect.js`, `live.js`, `live-utils.js`, `hosted.js`, `gate.js` | Example data, server client, connection flow, live runs, hosted mode |
| Location helpers | `locations.js`, `locnote.js` | Gene-to-position mapping and notes |
| Site chrome | `site.js`, `landing.js`, `landing-slider.js`, `landing-motion.js`, `palette.js` | Shared header/footer, landing behaviour, colors |
| Styles | `style.css`, `site.css`, `landing.css` | App, site-wide and landing styles |

Sources: [src/main.js](/src/main.js#L1-L16), [package.json](/package.json#L17-L21)

`public/` holds everything served as-is: `brand/` (logos, favicons, OG images), `media/` (hero images and launch videos), `data/` (sample data and gene locations), plus SEO files (`robots.txt`, `sitemap.xml`, `llms.txt`). One file deserves special attention: `public/config.js` is loaded by every page and points the site at a gateway at runtime, which means the hosted deployment can be re-targeted by editing one file on the server — no rebuild required.

> [!TIP]
> `/config.js` is the runtime configuration seam. Every page loads it in its `<head>`, and the deployment checklist explicitly tells operators to edit `dist/config.js` on the host to set the gateway address. If the hosted site seems "stuck" pointing at the wrong backend, this file — not a rebuild — is the fix.

Sources: [index.html](/index.html#L14), [deploy/README.md](/deploy/README.md#L40-L43)

## The Model Server: `server/`

`server/` is a small, deliberately minimal Python package: a FastAPI application that serves `google/cellgemma-e4b` over HTTP for the explorer. It needs an NVIDIA GPU with about 24 GB of memory (the model weights alone are about 16 GB) and listens on port 8811. If you are reading code for the first time, this directory is the easiest Python entry point — every file has a single job.

| File | Job |
| --- | --- |
| `server.py` | The FastAPI app: `/health`, `/datasets`, `/genes`, `/gene/MYC`, `/share`, `/sources`, `/predict` |
| `core.py` | Model loading and prediction logic |
| `guard.py` | Public-server protections: API key, CORS, rate limit, queue cap |
| `sources.py` | Live counts from public data sources (cached 1 h) |
| `start.sh` / `run.sh` | Foreground launcher / background launcher with start-stop-status-logs |
| `Dockerfile`, `docker-compose.yml` | Container packaging |
| `tests/` | Python tests, layered by markers (`live`, `network`) |

Sources: [server/README.md](/server/README.md#L3-L6), [server/README.md](/server/README.md#L13-L24)

## The Hosted Gateway: `gateway/`

`gateway/` is the second Python service, and the only component the public internet talks to when using the hosted site. Its README opens with a one-line diagram — browser → https → gateway → private network + key → GPU machines 1..N — and lists exactly five jobs: sign-in, limits, queue, proxy, and an anonymous learnings log. Like `server/`, it is one file per concern, which makes the layout itself the documentation.

| File | Job |
| --- | --- |
| `app.py` | The ASGI application (run via `uvicorn app:create_app --workers 1`) |
| `auth.py` | Google token verification and short-lived session tokens |
| `scheduler.py` | FIFO queue over GPU machines, with failover |
| `store.py` | Usage database (free-run counts, SQLite) |
| `learn.py` | Anonymous per-run log (`data/learnings/YYYY-MM-DD.jsonl`) |
| `config.py` | `GATEWAY_*` environment variable handling |
| `tests/` | Gateway tests with fake Google keys and fake GPU machines |

Sources: [gateway/README.md](/gateway/README.md#L3-L15), [gateway/README.md](/gateway/README.md#L17-L28)

## Deployment and Operations: `deploy/`

`deploy/` contains no application code — it is the operating manual for the hosted service, expressed as files. The picture it draws has three lanes: visitors reach a static site (built with `npm run build`), visitors reach the gateway over HTTPS on a small server, and the gateway reaches GPU machines over a private network that is never internet-reachable.

| File / directory | Purpose |
| --- | --- |
| `cellgemma-gateway.service` | systemd unit for the gateway |
| `gateway.env.example` | Template for the gateway's secret settings |
| `Caddyfile.example`, `headers.example` | HTTPS reverse proxy and security headers |
| `tailscale-acl.example.json` | Private-network firewall policy |
| `docker/` | Docker Compose setup for the hosted site: web + gateway images, nginx config, Cloudflare tunnel |
| `README.md` | The ordered checklist: GPU machines → gateway → site → Google approval |

Sources: [deploy/README.md](/deploy/README.md#L5-L9), [deploy/README.md](/deploy/README.md#L32-L38)

## Tests, Build Tooling and Supporting Directories

`tests/` covers the frontend only, split into three subdirectories: `e2e/` holds Playwright browser specs (one per page, plus mobile and real-server variants, with `gateway.js` and `helpers.js` providing stand-in servers), `unit/` holds vitest page-logic tests, and `fixtures/` holds shared data such as the CellGemma model card. The Python services keep their tests beside their code in `server/tests/` and `gateway/tests/`. The test commands are documented in the README and wired into npm scripts.

Sources: [README.md](/README.md#L66-L74), [vite.config.js](/vite.config.js#L14)

| npm script | What it does |
| --- | --- |
| `npm run dev` | Vite dev server on port 4330, proxying `/api` to a CellGemma server |
| `npm run build` | Production build of the static pages |
| `npm run preview` | Preview the build on port 4331, same proxy |
| `npm test` | vitest unit tests (`tests/unit/**/*.test.js`) |
| `npm run test:e2e` | Build, then run Playwright browser tests |

Sources: [package.json](/package.json#L9-L15), [vite.config.js](/vite.config.js#L4-L8)

The remaining directories are supporting cast, but worth knowing about so they do not surprise you. `scripts/` holds build-time generators — `build-pages.mjs` (page shells), `seo.mjs` (titles and meta tags), `build-og.mjs` (social preview images), `build-locations.mjs` (gene positions, using `data/gene-universe.json`). `docs/` contains `CONNECT.md`, the step-by-step guide the quick start points to for keys, cloud GPUs and team servers. `video/` is a self-contained production workspace for the launch video (compositions, assets, its own `package.json`) — you can ignore it entirely when developing the product.

Sources: [scripts/build-pages.mjs](/scripts/build-pages.mjs#L1-L5), [README.md](/README.md#L48)

Finally, the root-level markdown files are the project's social contract rather than its code: `CONTRIBUTING.md` for how to submit changes, `CODE_OF_CONDUCT.md` for community rules, `SECURITY.md` for reporting vulnerabilities privately, `LICENSE` and `NOTICE` for the Apache-2.0 licence and third-party credits, and `CHANGELOG.md` for release history. Reading `CONTRIBUTING.md` before your first pull request is the documented expectation of the maintainers.

Sources: [README.md](/README.md#L95-L104)

## Where to Go From Here

With the layout in hand, the catalog offers several natural next steps depending on your goal. If you have not yet read the earlier Getting Started pages, complete that spine first: [Overview](1-overview) → [Quick Start](2-quick-start) → [Three Ways to Run](3-three-ways-to-run). After this page, the single most valuable continuation is [Architecture Overview](5-architecture-overview), which explains *how* the three tiers cooperate — this page only told you *where* they live.

From there, choose by interest:

| You are interested in… | Read next |
| --- | --- |
| The 3D cell drawing | [SDF Geometry Engine](7-sdf-geometry-engine), [3D Cell Scene & Organelles](8-3d-cell-scene-and-organelles) |
| Frontend patterns | [Framework-Free UI Architecture](10-framework-free-ui-architecture), [On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes) |
| The Python model server | [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving), [Access Guard & Rate Limits](17-access-guard-and-rate-limits) |
| The gateway service | [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens), [FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover) |
| Running it in production | [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment), [Configuration Reference](26-configuration-reference) |
| The test suites | [Browser & Unit Test Suite](28-browser-and-unit-test-suite), [Python Test Layers & Markers](29-python-test-layers-and-markers) |

![Step through a run: form, run, compare, result](https://github.com/healthlabstech/opencell/blob/main/public/media/step-run.webp?raw=true)
