

This page covers the two mechanisms that turn the gateway from a development process into a production service: a **hardened systemd unit** that supervises the gateway process, and a **private network segment (Tailscale)** that makes the GPU inference machines unreachable from the public internet. The core design principle is a strict trust gradient — the internet may only ever talk to the gateway, and the gateway is the *only* identity allowed to talk to the GPU machines. Everything on this page exists to enforce that one-directional flow.

Sources: [deploy/README.md](deploy/README.md#L5-L11), [gateway/README.md](gateway/README.md#L1-L7)

## Deployment Topology: Where Each Layer Lives

The hosted architecture separates three tiers with different exposure levels. The static site and the gateway face the internet; the GPU machines face only the gateway across a tailnet. The gateway itself binds to loopback (`127.0.0.1:8800`), so even the gateway host does not expose port 8800 publicly — only the reverse proxy in front of it does.

```mermaid
flowchart LR
    V[Visitors] -->|HTTPS| S[Static site<br/>Vercel / Cloudflare Pages / Caddy]
    V -->|HTTPS| P[Reverse proxy<br/>Caddy or Cloudflare Tunnel]
    P -->|loopback| G["Gateway<br/>systemd service<br/>uvicorn @ 127.0.0.1:8800"]
    G -->|"private network + Bearer key"| M1["GPU machine 1<br/>100.64.0.11:8811"]
    G -->|"private network + Bearer key"| M2["GPU machine 2<br/>100.64.0.12:8811"]
    G -->|"private network + Bearer key"| M3["GPU machine N<br/>100.64.0.N:8811"]
    style G fill:#e8f0fe
    style M1 fill:#fce8e6
    style M2 fill:#fce8e6
    style M3 fill:#fce8e6
```

The `100.64.0.x` addresses are Tailscale's CGNAT-range node IPs. The gateway's environment file lists exactly these addresses as its backend pool, meaning the gateway's east-west traffic *cannot* take any path other than the tailnet — there is no public route configured for those machines at all.

Sources: [deploy/README.md](deploy/README.md#L5-L11), [deploy/gateway.env.example](deploy/gateway.env.example#L4-L4), [deploy/Caddyfile.example](deploy/Caddyfile.example#L1-L13)

This topology deliberately complements the containerized path documented in [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment). The systemd route is the bare-metal alternative: no Docker daemon, no bridge network — just a supervised process and an overlay network.

## Anatomy of the Gateway Service Unit

The unit at `deploy/cellgemma-gateway.service` is small but aggressively hardened. Every line maps to a concrete operational or security decision:

```ini
[Unit]
Description=CellGemma gateway
After=network-online.target
Wants=network-online.target

[Service]
User=cellgemma
Group=cellgemma
WorkingDirectory=/opt/opencell/gateway
EnvironmentFile=/etc/cellgemma-gateway.env
ExecStart=/opt/opencell/gateway/.venv/bin/uvicorn app:create_app --factory --host 127.0.0.1 --port 8800 --workers 1
Restart=on-failure
RestartSec=3
# Hardening
NoNewPrivileges=true
PrivateTmp=true
ProtectSystem=strict
ProtectHome=true
ReadWritePaths=/var/lib/cellgemma-gateway
StateDirectory=cellgemma-gateway
StateDirectoryMode=0700
UMask=0077
CapabilityBoundingSet=
RestrictAddressFamilies=AF_INET AF_INET6 AF_UNIX
SystemCallFilter=@system-service

[Install]
WantedBy=multi-user.target
```

Three aspects deserve close attention:

**Process identity and configuration injection.** The service runs as a dedicated unprivileged `cellgemma` user — it never touches root. All configuration arrives via `EnvironmentFile=/etc/cellgemma-gateway.env`, which the deployment checklist instructs you to create from `gateway.env.example` with `chmod 600`. The secret material (`GATEWAY_SECRET`, `GATEWAY_BACKEND_KEY`) therefore lives in a root-readable-only file rather than in the unit file, keeping secrets out of the repo and out of `systemctl show` output.

**The ExecStart contract.** The gateway runs `uvicorn app:create_app --factory` with two non-negotiable flags: `--host 127.0.0.1` and `--workers 1`. The loopback binding is what makes the Caddy `reverse_proxy 127.0.0.1:8800` pattern safe — the port is literally unreachable from outside the host. The single worker is *not* a tuning choice:

<CgxTip>`--workers 1` is a functional requirement, not a performance setting. The FIFO queue, per-account quota counters, and backend health state all live in process memory inside `Scheduler`. A second worker would fork a second, divergent queue — two people could be "first in line" simultaneously and quota counts would split across processes. If you scale, scale by adding GPU machines to `GATEWAY_BACKENDS`, not workers.

**Failure semantics.** `Restart=on-failure` with `RestartSec=3` gives rapid crash recovery. Since all queue state is in-memory, a restart discards queued jobs — this is accepted by design, and the queue's refund logic (runs that never reached a model are given back to the visitor's allowance) limits the damage on the client side.

The hardening block is worth reading as a table, because each directive neutralizes a distinct attack class:

| Directive | Value | Neutralizes |
| --- | --- | --- |
| `NoNewPrivileges` | `true` | setuid/setgid escalation from inside the process |
| `PrivateTmp` | `true` | /tmp snooping and symlink attacks against shared tmp |
| `ProtectSystem` | `strict` | writes anywhere on the filesystem except whitelisted paths |
| `ProtectHome` | `true` | access to `/home`, `/root`, `/run/user` |
| `ReadWritePaths` | `/var/lib/cellgemma-gateway` | leaves exactly one writable location |
| `StateDirectory` / `Mode` | `cellgemma-gateway`, `0700` | systemd creates and owns the data dir, user-private |
| `UMask` | `0077` | any created file is owner-only — covers the usage DB and learnings log |
| `CapabilityBoundingSet` | *(empty)* | drops **all** Linux capabilities, including root's |
| `RestrictAddressFamilies` | `AF_INET AF_INET6 AF_UNIX` | blocks exotic socket families (e.g. packet, netlink misuse) |
| `SystemCallFilter` | `@system-service` | seccomp allowlist of ordinary syscalls only |

<CgxTip>The writable-path policy and the configuration are co-designed: `GATEWAY_DATA_DIR=/var/lib/cellgemma-gateway` in the env file matches both `ReadWritePaths` and `StateDirectory`. Under `ProtectSystem=strict`, if you point `GATEWAY_DATA_DIR` at any other location, the usage SQLite database and the learnings log will silently fail to write — the process won't crash, but quotas won't persist. Keep the three settings in lockstep.

Sources: [deploy/cellgemma-gateway.service](deploy/cellgemma-gateway.service#L1-L28), [deploy/README.md](deploy/README.md#L36-L38), [deploy/gateway.env.example](deploy/gateway.env.example#L1-L8), [gateway/README.md](gateway/README.md#L17-L31), [gateway/scheduler.py](gateway/scheduler.py#L52-L63)

## Provisioning the Gateway Host

The full sequence from bare host to running service follows a strict order — configuration before unit installation, unit before proxy:

```mermaid
flowchart TD
    A[Create cellgemma user<br/>and /opt/opencell/gateway checkout] --> B[Create venv<br/>pip install -r requirements.txt]
    B --> C[Copy gateway.env.example<br/>to /etc/cellgemma-gateway.env<br/>fill secrets, chmod 600]
    C --> D[Install cellgemma-gateway.service<br/>to systemd unit path]
    D --> E["systemctl enable --now<br/>cellgemma-gateway"]
    E --> F["Verify: systemctl status<br/>and curl 127.0.0.1:8800/status"]
    F --> G[Put HTTPS proxy in front<br/>Caddy or Cloudflare Tunnel]
    G --> H["Verify: https://api.your-domain.com/status<br/>shows machines online"]
```

Each step's rationale:

1. **User and code layout.** Create the `cellgemma` user and place the repository checkout at `/opt/opencell/gateway` with a virtualenv at `.venv/` — the unit's `ExecStart` path is absolute, so any deviation requires editing the unit.
2. **Secrets file.** Generate a long secret (`python -c "import secrets; print(secrets.token_urlsafe(48))"`), fill the env file, and lock it down. `GATEWAY_BACKENDS` must list the tailnet addresses of every GPU machine, and `GATEWAY_BACKEND_KEY` must equal the `CELLGEMMA_API_KEY` set on those machines — this single shared key is what the scheduler sends on every proxied request.
3. **Unit installation and start.** Copy the unit file into systemd's unit path, then `sudo systemctl enable --now cellgemma-gateway` — `--now` starts it immediately and `enable` makes it survive reboots.
4. **Front proxy last.** The gateway deliberately starts before the proxy exists; it is loopback-bound, so there is no exposure window. The proxy choice determines `GATEWAY_IP_HEADER`: `x-forwarded-for` behind Caddy (last entry is trusted), `cf-connecting-ip` behind Cloudflare.

Sources: [deploy/README.md](deploy/README.md#L34-L41), [deploy/gateway.env.example](deploy/gateway.env.example#L1-L14), [gateway/README.md](gateway/README.md#L23-L28)

One subtle behavior in `config.py`: if `GATEWAY_SECRET` is missing or shorter than 32 characters, the gateway does not refuse to start — it generates a random secret, logs a warning, and runs. Sessions then break on every restart and usage counts become incomparable across restarts. Under systemd this manifests as mysteriously logged-out users after any crash-recovery restart, which is why the checklist insists on a stable, long secret before enabling the unit.

Sources: [gateway/config.py](gateway/config.py#L44-L48)

## Private Network Segmentation with Tailscale

The GPU machines are the crown jewels: they hold the model weights and accept prediction work. The deployment model assumes they are **never reachable from the internet** — not "hardened," unreachable. This is enforced by three independent layers, so any single misconfiguration leaves the others intact:

```mermaid
flowchart TD
    GW["Gateway host<br/>(tag:gateway, 100.64.0.5)"] -->|L1: bind to tailnet IP only| B["server binds<br/>100.64.0.11:8811"]
    B -->|L2: host firewall| U["ufw: allow only<br/>from 100.64.0.5, on tailscale0"]
    U -->|L3: network ACL| T["Tailscale ACL:<br/>tag:gateway → tag:gpu:8811"]
    T -->|L4: shared secret| K["Bearer key check<br/>require_key()"]
    K --> OK["/predict proceeds"]
    X["Any other source<br/>internet, LAN, other tailnet nodes"] -.->|blocked at every layer| B
    style OK fill:#e6f4ea
```

**Layer 1 — the bind address.** `server/run.sh` defaults `CELLGEMMA_BIND` to `0.0.0.0` (all interfaces) but explicitly instructs operators to set it to the private Tailscale address on any shared network. The production start command binds uvicorn to exactly one tailnet IP:

```bash
CELLGEMMA_BIND=100.64.0.11 CELLGEMMA_API_KEY=... CELLGEMMA_MAX_QUEUE=2 CELLGEMMA_CORS= ./run.sh start
```

Note `CELLGEMMA_CORS=` is set *empty* — since no browser will ever talk to this machine directly (all browser traffic goes through the gateway), cross-origin access is disabled entirely. The script also forces `HF_HUB_OFFLINE=1`, so a compromised machine makes no outbound model-hub calls either.

Sources: [server/run.sh](server/run.sh#L1-L22), [deploy/README.md](deploy/README.md#L17-L22)

**Layer 2 — the host firewall.** `ufw` is configured deny-by-default, with a single ingress exception scoped to the interface *and* the source *and* the port:

```bash
sudo ufw default deny incoming
sudo ufw allow in on tailscale0 from 100.64.0.5 to any port 8811 proto tcp   # the gateway's address
sudo ufw allow OpenSSH   # or restrict ssh the same way
sudo ufw enable
```

**Layer 3 — the network ACL.** The host firewall protects one machine; the Tailscale ACL protects the whole tailnet with identity-based rules. The example policy defines two tags, both owned only by `autogroup:admin`, and grants exactly two flows:

| Rule | Source | Destination | Purpose |
| --- | --- | --- | --- |
| 1 | `tag:gateway` | `tag:gpu:8811` | The gateway may reach the model port on GPU machines — the only app traffic on the tailnet |
| 2 | `autogroup:admin` | `tag:gpu:22`, `tag:gateway:22` | Administrators may SSH to any machine |

The corresponding JSON is minimal enough to read at a glance:

```json
{
  "tagOwners": { "tag:gateway": ["autogroup:admin"], "tag:gpu": ["autogroup:admin"] },
  "acls": [
    { "action": "accept", "src": ["tag:gateway"], "dst": ["tag:gpu:8811"] },
    { "action": "accept", "src": ["autogroup:admin"], "dst": ["tag:gpu:22", "tag:gateway:22"] }
  ]
}
```

Since Tailscale ACLs are default-deny, anything not listed — including machine-to-machine traffic between two GPU nodes, or any other tailnet device reaching port 8811 — is dropped. Tag ownership restricted to admins means only administrators can re-tag a machine into the `gateway` or `gpu` roles, so a compromised new node cannot grant itself access.

**Layer 4 — the shared secret.** Even on the tailnet, every `/predict` call carries `Authorization: Bearer <GATEWAY_BACKEND_KEY>`, checked server-side by `require_key()` before any model work begins. The scheduler injects this header automatically for both health checks and predictions.

Sources: [deploy/tailscale-acl.example.json](deploy/tailscale-acl.example.json#L1-L7), [deploy/README.md](deploy/README.md#L23-L32), [gateway/scheduler.py](gateway/scheduler.py#L130-L131), [server/server.py](server/server.py#L95-L97)

## How the Gateway Uses the Private Network

On the gateway side, the tailnet addresses in `GATEWAY_BACKENDS` become one `Backend` object each in the scheduler. Connectivity is continuously proven, not assumed: `check_health()` issues `GET /health` to every backend with an 8-second timeout, and a background loop repeats every 20 seconds — tightening to every 5 seconds while any backend is down. The `/status` endpoint surfaces `online` vs `total`, which is precisely what the deployment checklist tells you to inspect after enabling the service.

Sources: [gateway/scheduler.py](gateway/scheduler.py#L133-L152), [gateway/scheduler.py](gateway/scheduler.py#L80-L97), [server/server.py](server/server.py#L157-L167)

This health-check traffic is the first thing to break if the private network is misconfigured: a wrong ACL, a machine not joined to the tailnet, or a `CELLGEMMA_BIND` typo all present identically — `Backend.ok = False` with the exception type recorded in `last_error`. The failover behavior when a backend drops mid-queue is covered in [FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover).

## Verification: Proving the Boundary Holds

The deployment checklist prescribes explicit negative and positive probes. The negative test is the important one — you must demonstrate that the machine is *unreachable*, not merely that the legitimate path works:

| Probe | Run from | Expected result | What it proves |
| --- | --- | --- | --- |
| `curl -m 5 http://<gpu-public-or-lan>:8811/health` | Your laptop | **Must fail** (timeout/refused) | The model port has no public/LAN route |
| `curl -H "Authorization: Bearer $KEY" http://100.64.0.11:8811/health` | Gateway host | JSON health payload | Tailnet path, key, and bind address all correct |
| `curl http://127.0.0.1:8800/status` | Gateway host | `"online": N` matches fleet | systemd unit running, scheduler healthy |
| `https://api.your-domain.com/status` | Anywhere | Machines online | Proxy front configured; `/docs` returns 404 |
| Missing `Authorization` header to `:8811` | Gateway host | 401 with `WWW-Authenticate: Bearer` | The key layer is active independent of network layers |

Common failure signatures and their layer:

| Symptom | Layer at fault | Typical cause |
| --- | --- | --- |
| Gateway `/status` shows 0 online, GPU machine healthy locally | L3 (ACL) or enrollment | GPU machine not joined to tailnet, or ACL not applied |
| Tailnet reachable but connection refused on 8811 | L1 (bind) | `CELLGEMMA_BIND` left at default instead of the tailnet IP, or server not restarted |
| Tailnet reachable, port open, all requests 401 | L4 (key) | `GATEWAY_BACKEND_KEY` ≠ `CELLGEMMA_API_KEY`, or key absent on the machine |
| Gateway write errors / quotas reset after restart | systemd writable paths | `GATEWAY_DATA_DIR` not inside `/var/lib/cellgemma-gateway` |
| Gateway unreachable even on loopback | Unit config | `.venv` path wrong, or env file unreadable by the `cellgemma` user |

Sources: [deploy/README.md](deploy/README.md#L31-L41), [deploy/README.md](deploy/README.md#L56-L64), [gateway/config.py](gateway/config.py#L39-L39)

## Fleet Posture Summary

The final checklist item in the deployment README reduces the entire page to two sentences: the GPU machines refuse requests without the key and are not reachable from the internet; `GATEWAY_SECRET` is set, long, and safe. Combined with systemd's empty capability set and single writable path, the running system looks like this from an attacker's perspective:

| Machine | Public exposure | Private exposure | Process privilege | Persistent state |
| --- | --- | --- | --- | --- |
| Gateway host | HTTPS only, via proxy | tailnet client to `:8811` | No capabilities, no home, read-only FS, one writable dir | `/var/lib/cellgemma-gateway` (usage DB, learnings) |
| GPU machines | **None** | tailnet server on `:8811`, gateway-only | Unprivileged uvicorn via `run.sh` | Model weights, offline HF cache |

Once this boundary is verified, the remaining productionization steps are the public-facing half: HTTPS termination and header handling are detailed in [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment), the full set of environment variables you placed in `/etc/cellgemma-gateway.env` is enumerated in [Configuration Reference](26-configuration-reference), and the quota semantics those variables control are explained in [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits).
