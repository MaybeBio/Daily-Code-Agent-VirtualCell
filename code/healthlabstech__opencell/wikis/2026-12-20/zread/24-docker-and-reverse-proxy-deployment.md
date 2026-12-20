

This page documents how OpenCell's entire hosted service — static site, access gateway, and GPU model server — runs on a single machine using Docker Compose, with traffic entering exclusively through a Cloudflare Tunnel and a reverse-proxy layer (Traefik at the edge, nginx inside the web container). It covers the compose topology, the nginx proxy configuration, the tunnel and port-locking tooling, and the Caddy alternative for split deployments. Model-server internals and gateway business logic are documented elsewhere; start with the [Architecture Overview](5-architecture-overview) if you need the service-level picture first.

## The One-Machine Topology

The design goal is stated plainly in the deployment guide: *three containers behind a Cloudflare Tunnel... No port is opened to the internet* [docker/README.md](deploy/docker/README.md#L1-L3). Everything flows through one externally reachable surface — the `web` container — which serves the static site and proxies `/gateway/` to the gateway, which in turn is the only component that talks to the GPU model server:

```mermaid
flowchart TD
    V["Visitor browser"] -->|"https"| CF["Cloudflare edge"]
    CF -->|"outbound-only tunnel"| CD["cloudflared container"]
    CD -->|"http"| T["Traefik / Dokploy<br/>(dokploy-network)"]
    T -->|"/"| W["web: nginx on 8080<br/>static site + /gateway/ proxy"]
    W -->|"/gateway/ → gateway:8800"| G["gateway: uvicorn on 8800<br/>sessions, quotas, queue"]
    G -->|"Bearer key, private DNS"| M["model: uvicorn on 8811<br/>GPU, HF cache mounted read-only-ish"]
```

The service inventory, exposure, and health probes break down as follows:

| Service | Image / Build | Port (container) | Exposed externally? | Healthcheck | Persistence |
|---|---|---|---|---|---|
| `web` | Multi-stage build → `nginxinc/nginx-unprivileged:stable-alpine` | 8080 | Loopback `127.0.0.1:3090` + Traefik network | `wget /config.js` | none (stateless) |
| `gateway` | `python:3.12-slim`, non-root uid 10001 | 8800 | No (internal DNS only) | Python GET `/config` | `gateway-data:/data` |
| `model` | `nvcr.io/nvidia/pytorch:25.09-py3` | 8811 | No (internal DNS only) | GET `/health` with JSON `ok` check | host `MODELS_DIR:/models` |
| `cloudflared` | `cloudflare/cloudflared:2026.11.2` | none (outbound) | No — outbound connections only | `cloudflared tunnel --metrics ... ready` | none |

Sources: [docker-compose.yml](deploy/docker/docker-compose.yml#L1-L82), [Dockerfile.model](deploy/docker/Dockerfile.model#L1-L12), [cloudflared/docker-compose.yml](deploy/docker/cloudflared/docker-compose.yml#L1-L22), [README.md](deploy/docker/README.md#L5-L9)

This one-machine topology contrasts with the split deployment described in the top-level checklist, where the static site lives on Vercel/Cloudflare Pages, the gateway on its own host with Caddy, and GPU machines hide behind a private network [README.md](deploy/README.md#L5-L11). That split variant's systemd details belong to [Systemd & Private Network Setup](25-systemd-and-private-network-setup); the Caddy reverse-proxy piece is covered near the end of this page.

## The Compose Stack: Three Services and a Connector

### Required values fail fast

The compose file uses the `${VAR:?message}` interpolation form for the two secrets — `GATEWAY_SECRET` and `CELLGEMMA_API_KEY` — so `docker compose up` aborts immediately if either is missing, rather than starting a misconfigured stack [docker-compose.yml](deploy/docker/docker-compose.yml#L30-L32). The example environment file shows how to generate them (`openssl rand -hex 32`) and carries one operational warning worth memorizing: `GATEWAY_SECRET` must **never change once people have signed in**, because session tokens are derived from it [opencell.env.example](deploy/docker/opencell.env.example#L1-L6). The gateway consumes these values through its `GATEWAY_*` settings, whose full semantics are catalogued in [Configuration Reference](26-configuration-reference).

### Loopback-only publishing and two run modes

The `web` service publishes `127.0.0.1:${WEB_PORT:-3090}:8080` — bound to loopback deliberately, so the site is reachable only from that machine over SSH for verification, while public traffic arrives via Traefik on the external `dokploy-network` [docker-compose.yml](deploy/docker/docker-compose.yml#L10-L21). For hosts without Dokploy, a one-line override flips the network definition:

| File | `dokploy-network` | Effect |
|---|---|---|
| `docker-compose.yml` alone | `external: true` | Requires Traefik to already exist; web joins the shared network |
| `docker-compose.yml` + `docker-compose.local.yml` | `external: false` | Compose creates the network locally; site lands on `http://127.0.0.1:3090` |

The local override is intentionally minimal — three lines that re-declare the network as non-external [docker-compose.local.yml](deploy/docker/docker-compose.local.yml#L1-L6). The full command for the standalone mode is documented in the guide [README.md](deploy/docker/README.md#L26-L32).

### GPU wiring and the offline model constraint

The `model` service reserves one NVIDIA GPU through Compose's device syntax, mounts the Hugging Face cache directory (`MODELS_DIR` — the folder containing `hub/`) at `/models`, and sets `HF_HUB_OFFLINE=1` plus `HF_HUB_DISABLE_TELEMETRY=1` so the server never phones home at runtime [docker-compose.yml](deploy/docker/docker-compose.yml#L48-L74). Offline mode interacts with a subtle dependency problem that the build solves via a constraints file: newer `transformers` releases fetch extra GPU kernels from the internet **at load time**, which fails when running offline, so the image pins `transformers==5.5.3`, `huggingface_hub==1.23.0`, and companions [model-constraints.txt](deploy/docker/model-constraints.txt#L1-L8). The Dockerfile applies these pins via pip's `-c` constraint flag while stripping `torch` from the requirements — NVIDIA's PyTorch base image already carries the CUDA build [Dockerfile.model](deploy/docker/Dockerfile.model#L3-L8). The model's healthcheck also grants a `start_period: 10m`, acknowledging slow first startup against a 16 GB cache [docker-compose.yml](deploy/docker/docker-compose.yml#L69-L74).

> [!TIP]
> The `MODELS_DIR` mount is the deployment's largest I/O surface — pre-download the model once (`HF_HUB_OFFLINE=1` from the first run) rather than letting the container download it, or the offline flags will block startup on a cold cache.

### Deployment flow, end to end

```mermaid
flowchart TD
    A["1. Prepare host: Docker +<br/>NVIDIA Container Toolkit"] --> B["2. Download model into<br/>MODELS_DIR (HF cache)"]
    B --> C["3. Fill opencell.env<br/>(secrets, origin, quotas)"]
    C --> D{Deployment mode?}
    D -->|Dokploy| E["Install Dokploy, register admin,<br/>sudo ./lock-ports.sh install"]
    D -->|Plain compose| F["compose up with local override,<br/>--env-file opencell.env"]
    E --> G["3. ./tunnel.sh — paste tunnel token<br/>(hidden input, stored chmod 600)"]
    G --> H["4. Cloudflare: public hostname →<br/>http://dokploy-traefik:80 (one per service)"]
    F --> I["5. Verify http://127.0.0.1:3090<br/>+ /gateway/status"]
    H --> I
    I --> J["6. Google Cloud: add site origin to<br/>OAuth web client's JS origins"]
```

Sources: [docker/README.md](deploy/docker/README.md#L13-L32), [docker-compose.yml](deploy/docker/docker-compose.yml#L4-L32)

## The Web Image: Build Once, Configure at the Edge

`Dockerfile.web` is a two-stage build: `node:24-alpine` runs `npm ci && npm run build` against the whole repository, then the resulting `dist/` is copied into an **unprivileged** nginx image (no root user, listens on 8080) [Dockerfile.web](deploy/docker/Dockerfile.web#L1-L16). Two files are layered in at this stage and matter for the proxy behavior:

- `nginx.conf` replaces the default site config; `security-headers.conf` lands at `/etc/nginx/security-headers.conf` for inclusion by every location.
- `deploy/docker/config.js` **overwrites** the `config.js` that Vite built into `dist/`. The stock file ships empty settings meant to be hand-edited on a host [public/config.js](public/config.js#L1-L5); the Docker variant hard-codes the same-origin setup: `window.CELLGEMMA = { gateway: "/gateway", repo: "" }` [config.js](deploy/docker/config.js#L1-L3).

That last line is the linchpin of the topology: because the frontend discovers the gateway at a **relative path**, the browser makes no cross-origin calls, the gateway's CORS check passes trivially for same-site requests, and the whole stack behaves as one origin behind one domain [nginx.conf](deploy/docker/nginx.conf#L22-L31).

## nginx as Reverse Proxy

### The /gateway/ location

The reverse-proxy block is small but carries three production-grade details. First, it uses Docker's embedded DNS resolver (`127.0.0.11`) with a 10-second validity window and a variable `proxy_pass` target — this forces nginx to re-resolve `gateway:8800` on each lookup, so the proxy **survives gateway redeployments** that change the container IP, instead of caching the address from startup [nginx.conf](deploy/docker/nginx.conf#L23-L31). Second, the `rewrite ^/gateway/(.*)$ /$1 break` strips the prefix before proxying, so the gateway never sees `/gateway/` in its own routes. Third, request hygiene is enforced at the proxy: `client_max_body_size 32k` caps payloads at the edge (the gateway itself enforces a tighter 16 KB on run bodies), `proxy_read_timeout 60s` bounds queue waits, and the original `Host` header is preserved for the gateway's origin checks.

### Scheme handling and privacy at the edge

Because TLS terminates at Cloudflare, the tunnel reaches nginx over plain HTTP, and naive redirects would downgrade visitors. nginx reads Cloudflare's `cf-visitor` header to detect an http scheme and redirects to https; requests without the header (health checks, local loopback runs) are served as-is, and `absolute_redirect off` keeps generated redirects relative [nginx.conf](deploy/docker/nginx.conf#L6-L20). Two server-level directives encode privacy promises directly into the proxy: `server_tokens off` hides the nginx version, and `access_log off` — with the inline comment that the privacy page promises no visitor addresses are kept [nginx.conf](deploy/docker/nginx.conf#L1-L8). The public privacy commitment this implements is examined in [Privacy & Data Minimization](23-privacy-and-data-minimization).

### Layered caching

Static caching follows a hash-based tiering scheme, with headers re-included per location because nginx drops inherited `add_header` directives whenever a location defines its own [security-headers.conf](deploy/docker/security-headers.conf#L1-L2):

| Path | Cache-Control | Rationale |
|---|---|---|
| `/assets/` | `public, max-age=31536000, immutable` | Built files carry a content hash in the filename |
| `/media/`, `/brand/` | `public, max-age=86400, stale-while-revalidate=604800` | Named files (images, video) — cache a day, serve stale while revalidating |
| everything else | `no-cache` | HTML pages must always re-check |

Sources: [nginx.conf](deploy/docker/nginx.conf#L33-L55)

### Security headers applied per-location

`security-headers.conf` carries a Content-Security-Policy tuned to exactly what the hosted page needs — Google's sign-in script and iframe from `accounts.google.com`, self for everything else, plus `https:` and localhost loopbacks in `connect-src` to support the "bring your own server" mode where a visitor's page calls their own model server — alongside `nosniff`, a strict referrer policy, disabled camera/microphone/geolocation, and one-year HSTS [security-headers.conf](deploy/docker/security-headers.conf#L3-L8). The include-everywhere pattern is not stylistic: any location that adds its own `Cache-Control` header would silently lose the CSP had it been declared once at server level, which is exactly the inheritance trap the file's opening comment warns about.

## Cloudflare Tunnel: Inbound-Free Exposure

### The connector container

The cloudflared compose file runs the connector with `tunnel --no-autoupdate --metrics 127.0.0.1:2000 run`, taking its identity entirely from `TUNNEL_TOKEN` (again required via the `:?` form) and joining `dokploy-network` so Traefik can reach it — or rather, so Cloudflare's public hostnames can route *through* it to Traefik [cloudflared/docker-compose.yml](deploy/docker/cloudflared/docker-compose.yml#L4-L21). The comment block establishes the routing convention: tunnels are **outbound-only** (nothing listens on the internet), public hostnames are configured one-per-service in the Cloudflare dashboard (Zero Trust → Networks → Tunnels), each pointing at `http://dokploy-traefik:80`, and **no wildcards** — each hostname is explicit. Operationally, this changes which Cloudflare proxy features are safe: Rocket Loader and Email Address Obfuscation must stay off because they inject scripts the CSP blocks [README.md](deploy/docker/README.md#L36-L38).

### tunnel.sh — secret hygiene for the token

The bootstrap script treats the tunnel token as a first-class secret. It reads input with `read -rs` (no echo), extracts the JWT-shaped token with a regex (accepting either a bare token or the full `cloudflared` command line pasted from the dashboard), optionally verifies the token decodes to the expected tunnel id via base64/JSON parsing of its payload, and writes `~/opencell/secrets/tunnel.env` under `umask 077` before bringing up the connector with `--env-file`. It then polls the container's health for up to 90 seconds and confirms the tunnel shows Healthy in Cloudflare [tunnel.sh](deploy/docker/tunnel.sh#L5-L28).

### lock-ports.sh — closing the Dokploy backdoor

This script addresses a genuine footgun: Dokploy publishes its panel (3000) and Traefik (80/443) on all interfaces, and **Docker's iptables rules bypass ufw entirely**, so a host firewall alone does not protect them [lock-ports.sh](deploy/docker/lock-ports.sh#L1-L4). The script inserts DROP rules into `DOCKER-USER` (matching published container ports via conntrack's `--ctorigdstport` on the original destination port) and into `INPUT` (covering docker-proxy answers, IPv6 without NAT), targeting physical interfaces (`en*`, `eth*`, `wl*`) only — so the machine itself, Docker's internal networks, any VPN, and the tunnel are unaffected [lock-ports.sh](deploy/docker/lock-ports.sh#L8-L24). The `install` mode deploys itself as a systemd oneshot unit bound to `docker.service`, so rules re-apply after Docker restarts and re-creates its chains [lock-ports.sh](deploy/docker/lock-ports.sh#L26-L47).

> [!TIP]
> Rule ordering matters here: `DOCKER-USER` is evaluated for forwarded container traffic before Docker's own ACCEPT rules, but `INPUT` rules are still needed because IPv6-published ports can reach docker-proxy without NAT. The script installs both, idempotently (checks with `-C` before inserting).

## Alternative: Caddy in Front of the Gateway

The one-machine Docker topology isn't the only reverse-proxy arrangement in the repository. When the gateway runs standalone (the split topology, managed by systemd rather than Docker), `Caddyfile.example` shows the TLS-terminating proxy for `api.your-domain.com`: automatic certificates, zstd/gzip encoding, a 32 KB request-body cap, and `reverse_proxy 127.0.0.1:8800` with `flush_interval -1` for streaming responses [Caddyfile.example](deploy/Caddyfile.example#L1-L13).

The choice of front proxy determines one gateway setting — which header carries the real visitor IP for per-IP rate limiting:

| Front proxy | Visitor-IP header | `GATEWAY_IP_HEADER` value | Why |
|---|---|---|---|
| Cloudflare Tunnel (Docker stack) | `cf-connecting-ip` | `cf-connecting-ip` (set in compose) | Cloudflare injects it; tunnel traffic is otherwise indistinguishable from tunnel-local IPs [docker-compose.yml](deploy/docker/docker-compose.yml#L34) |
| Caddy | `X-Forwarded-For` (set by Caddy itself) | `x-forwarded-for` | The gateway trusts the last entry in the chain [Caddyfile.example](deploy/Caddyfile.example#L6-L8), [README.md](deploy/README.md#L39) |

The gateway resolves the client address by reading exactly this header, taking the appropriate end of any comma-separated list, and normalizing IPv6 to its /64 block so address rotation cannot evade limits [app.py](gateway/app.py#L114-L120). The quota mechanics consuming these IPs are detailed in [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits).

For the split topology's GPU side, a separate standalone compose file exists in `server/` — explicitly marked untested — which binds the model server to loopback by default and uses `CELLGEMMA_PUBLISH` to expose it on a private address only [server/docker-compose.yml](server/docker-compose.yml#L1-L24). Running GPU machines as private-network-only services (rather than all-in-one Docker) is the subject of [Systemd & Private Network Setup](25-systemd-and-private-network-setup).

## Configuration Contract & Verification

### The environment file as single source of truth

`opencell.env.example` defines the complete contract between the operator and the stack — whether pasted into Dokploy's Environment tab or kept as a `chmod 600` file for the `--env-file` flag:

| Variable | Purpose | Consumed by | Default behavior if empty |
|---|---|---|---|
| `GATEWAY_GOOGLE_CLIENT_ID` | OAuth web client id (not secret) | gateway sign-in | Hosted option stays switched off [opencell.env.example](deploy/docker/opencell.env.example#L2), [app.py](gateway/app.py#L168-L170) |
| `GATEWAY_SECRET` | Session-token derivation | gateway | **Hard failure at compose-up** |
| `CELLGEMMA_API_KEY` | Shared gateway↔model auth | gateway + model | **Hard failure at compose-up** |
| `SITE_ORIGIN` | Allowed browser origin (`GATEWAY_ORIGINS`) | gateway CORS middleware | Falls back to the hosted production origin [docker-compose.yml](deploy/docker/docker-compose.yml#L33) |
| `MODELS_DIR` | Host path to HF cache (`hub/` inside) | model container mount | **Hard failure at compose-up** |
| `GATEWAY_FREE_RUNS` / `GATEWAY_DEVICE_RUNS` / `GATEWAY_IP_RUNS_PER_DAY` | Quota knobs | gateway | 5 / 5 / 30 via compose defaults [docker-compose.yml](deploy/docker/docker-compose.yml#L35-L37) |

### Verification endpoints

Each layer of the stack exposes one cheap, unauthenticated-or-keyless probe, and the compose healthchecks target exactly those:

| Probe | Expected result | Defined in |
|---|---|---|
| `GET /config.js` (web) | 200 with the deployed `window.CELLGEMMA` | compose healthcheck [docker-compose.yml](deploy/docker/docker-compose.yml#L14-L18) |
| `GET /config` (gateway) | JSON with `auth`, `google_client_id`, free-run counts, notice | [app.py](gateway/app.py#L167-L170) |
| `GET /health` (model) | JSON with `"ok": true` — healthcheck parses and asserts it | [docker-compose.yml](deploy/docker/docker-compose.yml#L69-L74) |
| `GET /gateway/status` (through nginx) | Model shown online | manual check [README.md](deploy/docker/README.md#L34-L36) |

The post-deployment checklist mirrors the split topology's: `/gateway/status` shows the model online; a fresh account can sign in, run, download, and watch a free run decrement [README.md](deploy/docker/README.md#L34-L38). Before announcing anything publicly, the broader pre-flight list — key enforcement on GPU machines, `/docs` returning 404, privacy text matching actual retention — applies verbatim [README.md](deploy/README.md#L56-L65).

## Where to Go Next

If you are deploying the split topology — static site on a managed host and the gateway on its own machine — continue with [Systemd & Private Network Setup](25-systemd-and-private-network-setup), which covers `cellgemma-gateway.service` and the Tailscale/ufw perimeter. For the complete meaning of every `GATEWAY_*` and `CELLGEMMA_*` variable touched by these compose files, see [Configuration Reference](26-configuration-reference). To understand what the gateway actually does with the traffic your reverse proxy now forwards — sign-in, quotas, and the FIFO queue in front of the model — the hosted gateway section starts at [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens).