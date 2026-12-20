

This page is the single catalog of every configuration surface in the OpenCell repository: the environment variables read by the gateway and the model server, the browser-side `config.js` runtime file, the Docker Compose composition, the systemd secret-file convention, and the proxy/tunnel/network-policy files under `deploy/`. Each entry lists its name, default, and the exact file that consumes it. Behavioral deep-dives (what quotas *do*, how failover works, what the log stores) live on their own pages and are linked from here.

The architecture follows one rule, stated in the gateway config module itself: **settings come only from environment variables**, parsed into a frozen dataclass at boot. There is no config file format to learn — every knob is either an env var, one two-field JavaScript object, or an infra file you copy and edit.

Sources: [config.py](/gateway/config.py#L1-L3), [gateway.env.example](/deploy/gateway.env.example#L1-L2)

## The Four Configuration Layers

Configuration is deliberately split by process boundary, not by topic. The browser never learns about quotas; the GPU machine never learns about Google; the proxy only knows routes. A change in one layer rarely forces a change in another, and only the outermost layer (`config.js`) can be edited after deployment without a rebuild.

```mermaid
flowchart TB
    subgraph L1["Layer 1 · Front-end runtime"]
        FG["public/config.js → window.CELLGEMMA"]
    end
    subgraph L2["Layer 2 · Gateway process"]
        GE["GATEWAY_* env vars"]
    end
    subgraph L3["Layer 3 · Model server (GPU)"]
        ME["CELLGEMMA_* + HF_* env vars"]
    end
    subgraph L4["Layer 4 · Infrastructure files"]
        INF["nginx / Caddy · TUNNEL_TOKEN · Tailscale ACL"]
    end
    L1 -- "gateway URL: /gateway or absolute" --> L2
    L2 -- "Authorization: Bearer CELLGEMMA_API_KEY" --> L3
    L4 -.-> "visitor IP header" .-> L2
    L4 -.-> "port 8811, private network only" .-> L3
```

The two secret-bearing links use the *same* value: the gateway's `GATEWAY_BACKEND_KEY` must equal the model server's `CELLGEMMA_API_KEY`, and the Compose file enforces this by passing one `${CELLGEMMA_API_KEY}` into both services.

Sources: [config.js](/public/config.js#L1-L5), [docker-compose.yml](/deploy/docker/docker-compose.yml#L23-L70), [gateway.env.example](/deploy/gateway.env.example#L3-L5)

## Gateway Environment Variables

The gateway's `Settings` dataclass declares every field with its env var in a comment, and `Settings.from_env()` reads them at startup. The canonical table is maintained in `gateway/README.md`; defaults live in the dataclass and are echoed by the example env file.

| Variable | Default | Purpose |
| --- | --- | --- |
| `GATEWAY_GOOGLE_CLIENT_ID` | *(empty)* | OAuth web client id (not a secret). Empty disables sign-in and hides the hosted option. |
| `GATEWAY_SECRET` | *(random)* | Signs sessions and scrambles ids. Minimum 32 characters; must stay **private and stable**. |
| `GATEWAY_BACKENDS` | *(none)* | Comma-separated GPU machine base URLs, trailing slashes stripped. |
| `GATEWAY_BACKEND_KEY` | *(none)* | The `CELLGEMMA_API_KEY` each GPU machine requires. |
| `GATEWAY_ORIGINS` | *(none)* | Exact browser origins allowed to call the gateway (CORS). |
| `GATEWAY_FREE_RUNS` | `5` | Free runs per Google account. |
| `GATEWAY_DEVICE_RUNS` | `5` | Free runs per device id (soft — a browser can clear it). |
| `GATEWAY_IP_RUNS_PER_DAY` | `30` | Backstop per network address per day. |
| `GATEWAY_QUEUE_MAX` | `60` | Runs allowed waiting at once; overflow gets "busy". |
| `GATEWAY_SESSION_HOURS` | `12` | Session token lifetime. |
| `GATEWAY_IP_HEADER` | *(empty)* | Header carrying the visitor IP: `cf-connecting-ip` (Cloudflare) or `x-forwarded-for` (own proxy). Empty = socket address. |
| `GATEWAY_DATA_DIR` | `./data` | Usage database and learnings log directory. |
| `GATEWAY_LEARN` | `1` | `0` turns the anonymous learnings log off. |

Integer parsing is forgiving: `_int()` clamps negatives to `0` and falls back to the default on `ValueError`, so a mistyped quota silently becomes "unlimited" rather than crashing the process.

> [!TIP]
> If `GATEWAY_SECRET` is missing or shorter than 32 characters, the gateway substitutes a fresh random secret and logs a warning — every session dies at the next restart and usage counts stop being comparable across restarts. Generate it once with `python -c "import secrets; print(secrets.token_urlsafe(48))"` and never rotate it while people have signed in.

Sources: [config.py](/gateway/config.py#L18-L62), [README.md](/gateway/README.md#L37-L51), [gateway.env.example](/deploy/gateway.env.example#L1-L14)

### Code-Level Constants (Not Env-Tunable)

Four gateway behaviors are hard-coded dataclass defaults with no corresponding env var. If you need different values, you edit `gateway/config.py`.

| Field | Value | Effect |
| --- | --- | --- |
| `run_timeout` | `300.0` s | One run may take this long on a GPU machine before it is abandoned. |
| `queue_timeout` | `600.0` s | A run may wait in the FIFO this long before being dropped. |
| `result_keep` | `900.0` s | A finished result stays retrievable (the README says "kept in memory for 15 minutes"). |
| `poll_per_min` | `90` | Rate limit on one person's run-status polling. |

Sources: [config.py](/gateway/config.py#L37-L43), [README.md](/gateway/README.md#L61-L63)

## Model Server (CellGemma API) Environment Variables

The model server is protected by `server/guard.py`, whose docstring is itself the authoritative list: *everything is off unless an environment variable turns it on*, so a desk machine behaves identically to a locked-down one. The guard vars are complemented by launcher and model vars.

| Variable | Default | Purpose |
| --- | --- | --- |
| `CELLGEMMA_API_KEY` | *(empty)* | When set, every route except `/health` requires `Authorization: Bearer <key>` (constant-time compare). |
| `CELLGEMMA_CORS` | *(any origin)* | Comma-separated allowed browser origins; `*` or empty = allow all. |
| `CELLGEMMA_RATE_PER_MIN` | `0` (off) | Predictions per minute per visitor address. |
| `CELLGEMMA_MAX_QUEUE` | `0` (off) | Runs waiting-or-running cap; excess requests get an immediate "busy" reply. |
| `CELLGEMMA_TRUST_PROXY` | *(off)* | `1` takes the visitor address from `X-Forwarded-For` (first entry). Only behind your own proxy. |
| `CELLGEMMA_SHARE_DIR` | *(off)* | Directory for opt-in shared runs, appended as one cleaned JSONL line. |
| `CELLGEMMA_MODEL` | `google/cellgemma-e4b` | Hugging Face model id resolved at import time. |
| `CELLGEMMA_SKIP_LOAD` | *(off)* | `1` skips model loading at startup (used by the test suite). |

Launcher variables consumed by `run.sh` and the Docker CMD:

| Variable | Default | Purpose |
| --- | --- | --- |
| `CELLGEMMA_HOME` | `~/cellgemma` | `run.sh` root (holds `app/`, `venv/`, `hf/`, `logs/`). |
| `CELLGEMMA_PORT` | `8811` | Uvicorn listen port. |
| `CELLGEMMA_BIND` | `0.0.0.0` | Bind address; set to the private (e.g. Tailscale) address on shared networks. |
| `HF_HOME` | `~/cellgemma/hf` (via `run.sh`), `/models` (in Docker) | Hugging Face cache location. |
| `HF_HUB_OFFLINE` | `1` in both launchers | Run without network fetches; set by the launcher itself. |
| `HF_HUB_DISABLE_TELEMETRY` | `1` | No telemetry from the hub client. |

The `/health` endpoint reports the guard configuration back as plain numbers — `auth_required`, `share`, `rate_per_min`, `max_queue` — so you can verify a configuration change took effect without touching logs.

Sources: [guard.py](/server/guard.py#L1-L57), [server.py](/server/server.py#L14-L14), [server.py](/server/server.py#L213-L228), [run.sh](/server/run.sh#L4-L13), [Dockerfile](/server/Dockerfile#L14-L17)

## Front-End Runtime Config: `config.js`

The entire browser configuration is one object assignment. `public/config.js` ships empty; production builds overwrite it with the hosted variant at image build time.

```js
// public/config.js — edit on your host; no rebuild needed
window.CELLGEMMA = { gateway: "", repo: "" };

// deploy/docker/config.js — what the Docker image serves instead
window.CELLGEMMA = { gateway: "/gateway", repo: "" };
```

| Field | Meaning | Typical values |
| --- | --- | --- |
| `gateway` | Address of your CellGemma gateway. Empty hides the hosted option entirely. | `"/gateway"` (same origin, Docker), `"https://api.your-domain.com"` (split hosts), `""` (local/offline use) |
| `repo` | Your fork URL if users should see "view source" pointing at you. | `""` or `https://github.com/you/opencell` |

The Docker web image copies `deploy/docker/config.js` over the built `dist/config.js` as its final build step, which is why the same-origin path needs no per-deployment edit. When deploying to a static host instead, the deploy checklist has you edit `dist/config.js` *on the host* — the value is read at page load, never baked into the bundle.

Sources: [config.js](/public/config.js#L1-L5), [config.js](/deploy/docker/config.js#L1-L3), [Dockerfile.web](/deploy/docker/Dockerfile.web#L15-L16), [README.md](/deploy/README.md#L51-L53)

## Docker Compose Composition

The hosted-stack Compose file (`deploy/docker/docker-compose.yml`) defines three services — `web`, `gateway`, `model` — and sources values from the environment in which `docker compose` runs (Dokploy's Environment tab, or a `--env-file`). Two variables are **hard-required** using Compose's `:?` error syntax; the stack refuses to start without them. Three example files document the surface: `opencell.env.example` for the stack, `gateway.env.example` for the systemd route, and `docker-compose.local.yml` to drop the external Dokploy network requirement.

| Compose variable | Required | Default | Flows into |
| --- | --- | --- | --- |
| `GATEWAY_SECRET` | ✅ (`:?`) | — | gateway container env |
| `CELLGEMMA_API_KEY` | ✅ (`:?`) | — | gateway (`GATEWAY_BACKEND_KEY`) **and** model container |
| `MODELS_DIR` | ✅ (`:?`) | — | volume mount → `/models` inside the model container |
| `SITE_ORIGIN` | no | `https://opencell.healthlabs.tech` | gateway `GATEWAY_ORIGINS` |
| `WEB_PORT` | no | `3090` | host port binding, loopback-only (`127.0.0.1:3090`) |
| `GATEWAY_GOOGLE_CLIENT_ID` | no | *(empty)* | gateway container |
| `GATEWAY_BACKENDS` | no | `http://model:8811` | gateway container — points at the sibling `model` service |
| `GATEWAY_FREE_RUNS` / `GATEWAY_DEVICE_RUNS` / `GATEWAY_IP_RUNS_PER_DAY` / `GATEWAY_QUEUE_MAX` / `GATEWAY_LEARN` | no | `5` / `5` / `30` / `60` / `1` | gateway container |
| `TUNNEL_TOKEN` | ✅ (cloudflared variant) | — | `deploy/docker/cloudflared/docker-compose.yml` |

Fixed (non-overridable) settings inside the Compose file: the gateway always runs with `GATEWAY_IP_HEADER=cf-connecting-ip` (the hosted site terminates TLS at Cloudflare), the model container always runs with `HF_HOME=/models`, `HF_HUB_OFFLINE=1`, `CELLGEMMA_MAX_QUEUE=2`, one NVIDIA GPU reservation, `shm_size: 2gb`, and a 10-minute health-check start period to absorb model load time.

To run the same stack without Dokploy, overlay the local variant, which flips `dokploy-network` from `external: true` to a plain project network:

```bash
docker compose -p opencell \
  -f docker-compose.yml -f docker-compose.local.yml \
  --env-file ~/opencell/secrets/opencell.env up -d --build
```

Sources: [docker-compose.yml](/deploy/docker/docker-compose.yml#L1-L82), [docker-compose.local.yml](/deploy/docker/docker-compose.local.yml#L1-L6), [opencell.env.example](/deploy/docker/opencell.env.example#L1-L10), [cloudflared/docker-compose.yml](/deploy/docker/cloudflared/docker-compose.yml#L8-L16)

## systemd Deployment: Secret File Convention

The bare-metal gateway route loads configuration from a root-owned file instead of process env. The unit declares `EnvironmentFile=/etc/cellgemma-gateway.env`, and `gateway.env.example` instructs you to copy it there with `chmod 600` — never commit the real file. The unit itself pins the remaining operational settings: bind `127.0.0.1:8800`, exactly one uvicorn worker (the queue lives in memory), and a hardening block whose `ReadWritePaths=/var/lib/cellgemma-gateway` and `StateDirectory=cellgemma-gateway` (mode `0700`) must agree with your `GATEWAY_DATA_DIR`.

| systemd setting | Value | Configuration consequence |
| --- | --- | --- |
| `EnvironmentFile` | `/etc/cellgemma-gateway.env` | All `GATEWAY_*` vars live here, mode 600. |
| `ExecStart` | `uvicorn app:create_app --factory --host 127.0.0.1 --port 8800 --workers 1` | Port `8800` is what your Caddy/nginx `reverse_proxy` targets. |
| `WorkingDirectory` | `/opt/opencell/gateway` | Default `GATEWAY_DATA_DIR=./data` resolves here if unset. |
| `ReadWritePaths` / `StateDirectory` | `/var/lib/cellgemma-gateway` | Set `GATEWAY_DATA_DIR=/var/lib/cellgemma-gateway` to match. |

Sources: [gateway.env.example](/deploy/gateway.env.example#L1-L2), [cellgemma-gateway.service](/deploy/cellgemma-gateway.service#L8-L24), [Dockerfile.gateway](/deploy/docker/Dockerfile.gateway#L10-L13)

## Reverse Proxy, Headers, and Tunnel Configuration

Three proxy paths are supported, each with its own config file under `deploy/`. The critical coupling point is `GATEWAY_IP_HEADER`: it must name the header your chosen front actually sets, and only be set when that proxy is really in front — otherwise visitors can forge their quota identity.

| Deployment front | Config file | Set `GATEWAY_IP_HEADER` to |
| --- | --- | --- |
| Cloudflare Tunnel | `deploy/docker/cloudflared/docker-compose.yml` + `tunnel.sh` | `cf-connecting-ip` (Compose default) |
| Caddy | `deploy/Caddyfile.example` | `x-forwarded-for` |
| nginx in the web image | `deploy/docker/nginx.conf` | `cf-connecting-ip` (baked in) |

The Caddyfile caps request bodies at 32 KB, proxies to `127.0.0.1:8800`, and relies on Caddy setting `X-Forwarded-For` itself. The nginx config is notable for three privacy- and correctness-driven settings: `absolute_redirect off` (TLS ends at Cloudflare, so redirects must not say `http://`), `access_log off` (the privacy page promises no visitor addresses are kept), and a `resolver 127.0.0.11` on the `/gateway/` location so nginx follows the gateway container across redeploys. It also encodes the site's caching policy:

| Location | Cache-Control | Rationale |
| --- | --- | --- |
| `/assets/` | `public, max-age=31536000, immutable` | Hashed filenames, safe forever. |
| `/media/`, `/brand/` | `public, max-age=86400, stale-while-revalidate=604800` | Stable names, refresh daily. |
| `/` (pages) | `no-cache` | Always revalidate HTML. |

Security headers exist in two dialects for the same policy: `deploy/docker/security-headers.conf` (nginx `add_header` form, included in *every* location) and `deploy/headers.example` (`_headers` form for Cloudflare Pages/Netlify, where you must replace `api.your-domain.com`). The Content-Security-Policy allows scripts only from self and Google's GSI client, frames only from Google sign-in, and — uniquely to the nginx variant — `connect-src` includes `http://localhost:*` so the "bring your own server" mode can reach a local model server. The tunnel connector is configured with a pinned `cloudflare/cloudflared:2026.11.2` image, outbound-only connectivity, and `TUNNEL_TOKEN` supplied via env file; `tunnel.sh` writes that token to `~/opencell/secrets/tunnel.env` (mode 600) after reading it without echo, optionally validating it against a tunnel id.

> [!TIP]
> nginx drops inherited `add_header` directives the moment a location block adds any header of its own. That is why `security-headers.conf` is `include`d inside *each* location (including `/assets/` and `/media/`) rather than at server level — hoisting it to the server block would silently strip CSP from all cached responses.

Sources: [Caddyfile.example](/deploy/Caddyfile.example#L2-L13), [nginx.conf](/deploy/docker/nginx.conf#L2-L56), [security-headers.conf](/deploy/docker/security-headers.conf#L1-L8), [headers.example](/deploy/headers.example#L1-L15), [cloudflared/docker-compose.yml](/deploy/docker/cloudflared/docker-compose.yml#L1-L22), [tunnel.sh](/deploy/docker/tunnel.sh#L1-L29)

## Network Policy and Version Pinning

Two small files close out the infra layer. `deploy/tailscale-acl.example.json` expresses the network policy declaratively: the `tag:gateway` identity may reach exactly `tag:gpu:8811` and nothing else, admins keep SSH on both tags, and — because Tailscale ACLs are default-deny — every other path is forbidden without a rule. `deploy/docker/model-constraints.txt` pins the ML stack (`transformers==5.5.3`, `huggingface_hub==1.23.0`, `tokenizers==0.22.2`, `accelerate==1.16.0`, `safetensors==0.8.0`) for a documented reason: newer transformers releases fetch extra GPU kernels from the internet at load time, which fails under `HF_HUB_OFFLINE=1`. Treat that file as part of configuration, not as a changelog.

Sources: [tailscale-acl.example.json](/deploy/tailscale-acl.example.json#L1-L8), [model-constraints.txt](/deploy/docker/model-constraints.txt#L1-L8), [README.md](/deploy/README.md#L38-L43)

## Development-Time Configuration

During development and preview, Vite forwards the page's `/api/...` calls to a real model server. The upstream is controlled by one env var, and the proxy rewrites `/api` away so the server sees its normal routes; a 300-second timeout accommodates generation time. You can skip the proxy entirely — the Connect screen accepts any server address.

```js
const target = process.env.CELLGEMMA_UPSTREAM || "http://localhost:8811";
```

Sources: [vite.config.js](/vite.config.js#L1-L7)

## Secret Generation and File-Handling Summary

Every secret in the stack has a prescribed generation command and storage rule. The convention across all examples is identical: `chmod 600`, `~/opencell/secrets/` or `/etc/`, never in git, never in chat.

| Secret | Generate with | Consumed by | Example file |
| --- | --- | --- | --- |
| `GATEWAY_SECRET` | `python -c "import secrets; print(secrets.token_urlsafe(48))"` or `openssl rand -hex 32` | gateway | `gateway.env.example`, `opencell.env.example` |
| `CELLGEMMA_API_KEY` | `openssl rand -hex 32` (one value, deployed to every GPU machine *and* the gateway) | gateway → backends, model server | `opencell.env.example` |
| `TUNNEL_TOKEN` | Cloudflare dashboard (base64 JWT) | cloudflared container | written by `tunnel.sh` to `~/opencell/secrets/tunnel.env` |

Sources: [gateway.env.example](/deploy/gateway.env.example#L1-L6), [opencell.env.example](/deploy/docker/opencell.env.example#L1-L5), [tunnel.sh](/deploy/docker/tunnel.sh#L3-L27)

## Pre-Launch Configuration Checklist

The deploy checklist distills configuration correctness into five verifiable gates: GPU machines refuse keyless requests and are unreachable from the internet; `GATEWAY_SECRET` is long, set, and backed up; `/status` shows machines online while `/docs` returns 404; a fresh account's sixth run is refused; and the privacy page text matches what the configuration actually stores. Configuring the hosted option end-to-end is walked through step by step in [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment) and [Systemd & Private Network Setup](25-systemd-and-private-network-setup); the behavioral semantics behind each variable are covered in [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens), [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits), [FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover), [Anonymous Learnings Log](22-anonymous-learnings-log), and [Privacy & Data Minimization](23-privacy-and-data-minimization). For the model-server-side guard variables in depth, see [Access Guard & Rate Limits](17-access-guard-and-rate-limits).
