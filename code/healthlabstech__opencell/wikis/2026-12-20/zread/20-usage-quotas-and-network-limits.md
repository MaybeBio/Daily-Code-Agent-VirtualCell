

The hosted gateway is the only internet-facing component in OpenCell, so it owns the responsibility of protecting a finite pool of GPU machines from unbounded usage. This page documents the two defense layers it applies: a **three-tier usage allowance** (per Google account, per device, per network per day) and a set of **network-level limits** (sliding-window throttling, request-size caps, origin restrictions, and IPv6-aware network grouping). Everything here is verified against `gateway/` — for the server-side guard that protects the GPU machines themselves, see [Access Guard & Rate Limits](17-access-guard-and-rate-limits).

Sources: [app.py](gateway/app.py#L1-L2), [README.md](gateway/README.md#L3-L15)

## The Three-Layer Allowance Model

Every prediction run must pass through three independent counters before it reaches a GPU machine. The **account layer** ties a lifetime allowance to the Google account's stable `sub` id (HMAC-scrambled so no identity is stored); the **device layer** ties a second allowance to the browser's `X-Device-Id` header; the **network layer** is a daily backstop keyed by visitor network address. A run is only admitted if *all three* counters have headroom — the effective limit is the minimum of the three.

```mermaid
flowchart LR
    B[Browser] -->|"Bearer token → hid"| A["Account counter<br/>GATEWAY_FREE_RUNS = 5 (lifetime)"]
    B -->|"X-Device-Id → did"| D["Device counter<br/>GATEWAY_DEVICE_RUNS = 5"]
    B -->|"socket / trusted header → ip"| N["Network counter<br/>GATEWAY_IP_RUNS_PER_DAY = 30<br/>keyed by UTC day"]
    A --> R{All three<br/>have headroom?}
    D --> R
    N --> R
    R -->|yes| Q[FIFO queue → GPU]
    R -->|no| X["429 + X-Quota: account | device | network"]
```

| Layer | Identity source | Default | Reset behavior | Stored as |
| --- | --- | --- | --- | --- |
| Account | Google `sub`, scrambled | 5 runs | Never (lifetime) | `users(hid, runs)` |
| Device | `X-Device-Id` header, scrambled | 5 runs | Never (lifetime) | `devices(did, runs)` |
| Network | IP → /64 block, scrambled | 30 runs/day | UTC midnight | `ips(day, ip, runs)` |

The settings are plain environment variables loaded in `Settings.from_env()`, with defensive parsing (`_int` clamps negatives to zero) and a documented warning that a short or missing `GATEWAY_SECRET` makes usage counts incomparable across restarts.

Sources: [config.py](gateway/config.py#L30-L38), [config.py](gateway/config.py#L43-L61), [store.py](gateway/store.py#L16-L21), [README.md](gateway/README.md#L42-L46), [test_gateway.py](gateway/tests/test_gateway.py#L469-L476)

> [!TIP]
> The device quota is intentionally *soft*: `GATEWAY_DEVICE_RUNS` only binds a browser-generated random id, so clearing storage resets it. The README states this openly — the system's goal is to make abuse slow and costly, not cryptographically impossible.

## Atomic Reservation and the Refund Ledger

The quota check is a single SQLite transaction, not three separate reads. `Usage.reserve()` opens with `BEGIN IMMEDIATE`, inspects all three counters under a thread lock, and either increments all three or rolls back entirely. This makes the reservation **atomic against concurrent requests** — two tabs sharing one account cannot both squeeze through the last run. The `left()` method used by `/auth/google` and `/me` mirrors the same min-of-three semantics read-only.

Sources: [store.py](gateway/store.py#L40-L59), [store.py](gateway/store.py#L35-L38), [test_gateway.py](gateway/tests/test_gateway.py#L210-L217)

Because a run can fail *after* the counter was charged, the gateway maintains a symmetric **refund path**: `Usage.refund()` decrements all three counters, clamped at zero (`MAX(0, runs-1)`). Refunds are triggered at every point where a run provably never reached a model:

| Failure point | Trigger | Refund? |
| --- | --- | --- |
| All backends offline at submit | `sched.online() == 0` → 503 | Never charged (pre-reserve check) |
| Queue already full at submit | `len(q) >= queue_max` → 503 | Never charged (pre-reserve check) |
| Run already active for account | 409 `AlreadyActive` | Never charged (pre-reserve check) |
| `sched.submit()` races (QueueFull) | post-reserve failure | `usage.refund(...)` at app.py#L280 |
| User cancels a queued run | `DELETE /runs/{id}` | `_finish(..., refund=True)` |
| Wait exceeded `GATEWAY_QUEUE_TIMEOUT` | sweeper drops job | refunded with "not counted" error |
| Backend returns permanent 4xx | job errors immediately | refunded, `runs_left` restored |
| Both retry attempts hit transient failures | after 1 failover retry | refunded with "not counted" error |

This "nothing was counted" guarantee is asserted end-to-end in the test suite: offline backends, a full line, cancellations, and queue-timeout drops all restore `runs_left` to its pre-run value.

Sources: [scheduler.py](gateway/scheduler.py#L99-L110), [scheduler.py](gateway/scheduler.py#L112-L128), [scheduler.py](gateway/scheduler.py#L159-L168), [scheduler.py](gateway/scheduler.py#L182-L223), [test_gateway.py](gateway/tests/test_gateway.py#L295-L322), [test_gateway.py](gateway/tests/test_gateway.py#L347-L357)

## Network Identity: Address Normalization and the Trusted-Header Rule

The network counter's hardest problem is **address rotation**. An IPv6 home or mobile network hands every device thousands of addresses, so a naive per-IP counter is trivially bypassed. `network_of()` solves this by collapsing IPv6 addresses to their **/64 block** — the smallest routable delegation a provider typically gives one subscriber — while IPv4 addresses pass through unchanged. IPv4-mapped IPv6 addresses (`::ffff:a.b.c.d`) are converted back to plain IPv4 first, so mixed-stack deployments count consistently.

Sources: [app.py](gateway/app.py#L24-L36)

How the raw address is obtained is itself a security decision. `ip_of()` reads a trusted header only when `GATEWAY_IP_HEADER` is configured: `cf-connecting-ip` takes the *first* entry of a comma list, `x-forwarded-for` takes the *last* (the rightmost entry, appended by your own reverse proxy and therefore the only trustworthy one). With no header configured, the socket address is used directly — meaning a visitor-supplied `X-Forwarded-For` is **ignored entirely**, and the test suite proves a forged forwarding header cannot influence which network counter is charged.

Sources: [app.py](gateway/app.py#L114-L120), [README.md](gateway/README.md#L47), [test_gateway.py](gateway/tests/test_gateway.py#L452-L466)

The final twist is privacy: the resolved network string is never stored raw. At run creation the gateway computes `auth.scramble(s.secret, "ip", ip_of(request))` — a keyed HMAC-SHA256 digest truncated to 32 hex chars — and only that irreversible token lands in the `ips` table. A test scans the entire `usage.db` file to assert that no Google id, email, name, or device id appears anywhere in it.

Sources: [app.py](gateway/app.py#L258-L260), [auth.py](gateway/auth.py#L31-L33), [store.py](gateway/store.py#L1), [test_gateway.py](gateway/tests/test_gateway.py#L362-L369)

## Sliding-Window Throttling per Endpoint

Above the allowance layer sits a second, short-horizon defense: the `Limiter` class, an in-memory **sliding one-minute window** keyed by arbitrary strings (scrambled account id, or network address). Each `allow(key, limit)` call keeps a timestamp list per key, prunes entries older than the window, and — to bound memory — discards all stale keys once the map exceeds 20,000 entries. Rejections return HTTP 429 with `Retry-After: 60`, and the per-endpoint budgets are deliberately asymmetric:

| Endpoint | Key | Limit | Rationale |
| --- | --- | --- | --- |
| `POST /auth/google` | network | 20/min | Blunts credential-stuffing storms |
| `GET /status` | network | 60/min | Public page widget; cheap but unauthenticated |
| `POST /runs` | account | 10/min | Matches the tiny lifetime allowance |
| `GET /runs/{id}` (polling) | account | `poll_per_min` = 90 | Poll loop headroom, abuse-detectable |
| `GET /datasets`, `GET /genes` | account | 120/min | Cached lookups, low backend cost |
| `GET /gene/{symbol}`, `GET /sources` | account | 60/min | Cache TTLs up to 1h absorb repeats |

Sources: [app.py](gateway/app.py#L68-L85), [app.py](gateway/app.py#L135-L137), [config.py](gateway/config.py#L40), [test_gateway.py](gateway/tests/test_gateway.py#L123-L126)

## Capacity Guards: Concurrency, Queue Depth, and Body Size

Three additional network-facing caps protect the GPU pool independent of allowances. **One run per account** is enforced by the scheduler's `active` map — a second concurrent `POST /runs` gets HTTP 409 with an `X-Run-Id` header pointing at the in-flight run, and the refused request consumes no quota. **Queue depth** is capped at `GATEWAY_QUEUE_MAX` (60); beyond that, submissions fail fast with a "Heavy traffic" 503 *before* any counter is touched. Finally, the edge middleware rejects any request declaring `Content-Length` above **16,000 bytes** with a 413, and answers every response with `Cache-Control: no-store`, `X-Content-Type-Options: nosniff`, and `Referrer-Policy: no-referrer` headers.

Timeouts bound every phase of a run's life, all enforced by a sweeper task that fires every 30 seconds:

| Timeout | Default | Effect on expiry |
| --- | --- | --- |
| `run_timeout` | 300 s | HTTP timeout on the backend `/predict` call; triggers cooldown + one retry elsewhere |
| `queue_timeout` | 600 s | Queued run dropped as error, **refunded** |
| `result_keep` | 900 s | Finished result evicted from memory (browser must fetch within 15 min) |
| `session_hours` | 12 h | Signed session token expires; `X-Quota` counters are unaffected |

Sources: [app.py](gateway/app.py#L40), [app.py](gateway/app.py#L153-L165), [app.py](gateway/app.py#L263-L268), [scheduler.py](gateway/scheduler.py#L154-L168), [config.py](gateway/config.py#L35-L37), [test_gateway.py](gateway/tests/test_gateway.py#L204-L207), [test_gateway.py](gateway/tests/test_gateway.py#L250-L258)

## Enforcement Order Inside POST /runs

The checks are strictly ordered so that **cheap, non-mutating checks precede the transactional reservation** — a design that minimizes both SQLite contention and false quota consumption. The full sequence for a run submission:

```mermaid
sequenceDiagram
    participant B as Browser
    participant G as Gateway
    participant DB as usage.db (SQLite)
    participant S as Scheduler
    B->>G: POST /runs (Bearer + X-Device-Id)
    G->>G: 1. Session + device valid? → 401/400
    G->>G: 2. Throttle: 10/min per account → 429
    G->>G: 3. Any backend online? → 503 (no charge)
    G->>G: 4. Queue < 60? → 503 (no charge)
    G->>G: 5. Account already active? → 409 (no charge)
    G->>DB: 6. reserve() BEGIN IMMEDIATE
    alt any counter exhausted
        DB-->>G: rollback → 429 + X-Quota header
    else all three OK
        DB-->>G: commit (hid+1, did+1, ip+1)
        G->>S: submit(job)
        alt queue race lost
            G->>DB: refund(hid, did, ip)
            G-->>B: 503 "Nothing was counted"
        else accepted
            S-->>B: 202 + position, wait_seconds, runs_left
        end
    end
```

Two observable contract details matter to client integrators: the failure mode is always distinguishable — quota rejections carry an **`X-Quota` header** naming the exhausted layer (`account`, `device`, or `network`), while capacity rejections use 503 with prose that explicitly says nothing was counted. Every successful 202 response already includes `runs_left`, so clients can display remaining allowance without a second `/me` round-trip.

Sources: [app.py](gateway/app.py#L258-L282), [app.py](gateway/app.py#L269-L272), [app.py](gateway/app.py#L249-L256), [test_gateway.py](gateway/tests/test_gateway.py#L305-L322)

> [!TIP]
> The pre-reserve ordering at app.py#L258-L268 is what makes the "offline/full = free" promise safe under concurrency: offline and full-line checks run before the `BEGIN IMMEDIATE` transaction, so the database lock is only ever taken when admission is already plausible — keeping reservation latency flat even under a thundering herd.

## Daily Reset, Pruning, and Operational Tuning

The network counter is the only time-bounded quota: rows are keyed `(day, ip)` where `day` comes from `Usage.today()` — **UTC calendar date** — so the 30-run backstop rolls over at midnight UTC regardless of server timezone. The same sweeper that drops timed-out jobs also calls `usage.prune()`, deleting `ips` rows older than 3 days so the table cannot grow unboundedly. Account and device counters persist forever by design, which is why the README insists `GATEWAY_SECRET` stay stable: rotating it re-keys every HMAC scramble, silently resetting everyone's lifetime allowance.

| Concern | Mechanism | Reference |
| --- | --- | --- |
| Daily reset | `ips` keyed by UTC `YYYY-MM-DD` | store.py#L27-L29 |
| Table growth | `prune(keep_days=3)` every 30 s | store.py#L69-L72, scheduler.py#L168 |
| Weak-secret recovery | Random 32-byte secret substituted + warning log | config.py#L45-L48 |
| Inspecting counts | `sqlite3 data/usage.db` (mode 0600) | README.md#L68 |
| Shared-address deployments | Raise `GATEWAY_IP_RUNS_PER_DAY` (campus NAT) | README.md#L44 |

For Docker deployments, the quota knobs are surfaced directly in `deploy/docker/opencell.env.example` (`GATEWAY_FREE_RUNS`, `GATEWAY_DEVICE_RUNS`, `GATEWAY_IP_RUNS_PER_DAY`), and the full variable catalog with defaults lives in the gateway README — see [Configuration Reference](26-configuration-reference) for the cross-component view.

Sources: [store.py](gateway/store.py#L27-L29), [store.py](gateway/store.py#L69-L72), [scheduler.py](gateway/scheduler.py#L154-L168), [config.py](gateway/config.py#L45-L48), [README.md](gateway/README.md#L35-L49), [README.md](gateway/README.md#L64-L68), [opencell.env.example](deploy/docker/opencell.env.example#L7-L9)

The system's honest limits are documented too: it cannot stop a determined actor with many Google accounts, many browsers, and many addresses — only make that slow and expensive. Operational monitoring of the queue (`GET /status` is public for exactly this reason) is the intended compensating control. When a queued run does slip through into the FIFO and onto the machines, its ordering and failover behavior is covered in [FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover), and the identity-scrambling design above is expanded in [Privacy & Data Minimization](23-privacy-and-data-minimization).
