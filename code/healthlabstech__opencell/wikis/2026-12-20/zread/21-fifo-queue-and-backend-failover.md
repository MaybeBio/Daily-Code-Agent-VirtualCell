

This page explains how the hosted gateway turns a fleet of single-GPU machines into one orderly, failure-tolerant service: an **in-memory FIFO queue** that admits one run at a time per GPU machine, continuous health probing with a 20-second cooldown, and a single cross-backend retry before a run is refunded. It covers the scheduler's data structures, the exact failover decision path, the separate failover strategy for cached read routes, and the guard rails (queue caps, timeouts, sweeps) that keep the line fair under load.

## Why the Queue Lives in the Gateway

The deployment principle behind the queue is isolation: the browser only ever talks to the gateway over HTTPS, and the gateway is the sole client of the GPU machines, authenticated with a shared key on a private network (`browser ──https──▶ gateway ──private network + key──▶ GPU machine 1..N`). Since each GPU machine serializes generation internally — `server.py` holds a module-level `GEN_LOCK` because there is "one generation at a time on the single GPU" — admitting more than one concurrent run per machine would only lengthen tail latency without adding throughput. The gateway therefore fronts the machines with a queue that is **first come, first served, one run at a time per machine, held entirely in memory**, as the scheduler's own docstring states. A run that never reaches a model is given back to the visitor's allowance.

```mermaid
flowchart LR
    B["Browser (session token)"] -->|"https"| G["Gateway app.py + scheduler.py"]
    G -->|"Bearer GATEWAY_BACKEND_KEY<br/>(private network)"| G1["GPU machine 1 (server/)"]
    G -->|"Bearer GATEWAY_BACKEND_KEY"| G2["GPU machine N (server/)"]
    subgraph G_internals ["Gateway internals"]
        Q["collections.deque (FIFO)"] --- W1["Worker task × machine"]
        Q --- W2["Worker task × machine"]
        HL["Health loop"] -.->|ok / cooldown| W1
        HL -.-> W2
    end
    G --- G_internals
```

Sources: [README.md](/gateway/README.md#L3-L15), [app.py](/gateway/app.py#L1-L2), [server.py](/server/server.py#L29)

## Inside the Scheduler: Data Structures and Lifespan

The `Scheduler` class is the queue's entire implementation, built from a deliberately small set of structures. Each pending run is a `Job` dataclass carrying scrambled owner/device/ip identifiers, the validated request body, a lifecycle status (`queued | running | done | error | cancelled`), timestamps, an `attempts` counter, and the backend URL that took it. Each machine is a `Backend` record with three fields — `url`, `ok`, and `cooldown` — which is all the failover machinery needs. The queue itself is a plain `collections.deque`, an `active` dict maps owner → running job id (enforcing one run per person), and an `asyncio.Condition` coordinates workers. A single float, `avg` (seeded at 60 s), serves as the run-duration estimate. On startup, `start()` probes health once, then spawns **one `_worker` task per backend** plus two shared loops: `_health_loop` and `_sweeper`.

| Component | Type | Role |
| --- | --- | --- |
| `jobs` | `dict[str, Job]` | All known jobs; results readable for 15 min after finish |
| `q` | `collections.deque` | The FIFO line; `popleft()` by workers, `appendleft()` for retries |
| `active` | `dict[owner, run_id]` | One-run-per-visitor invariant; drives `409` with `X-Run-Id` |
| `cv` | `asyncio.Condition` | Workers sleep here until a job exists *and* a backend is ready |
| `avg` | `float` (EMA) | Estimated seconds per run → `wait_seconds` prediction |
| `Backend.ok / cooldown` | `bool / float` | Health flag and monotonic-clock cooldown deadline |

```mermaid
classDiagram
    class Scheduler {
        +dict jobs
        +deque q
        +dict active
        +Condition cv
        +float avg
        +submit(job)
        +cancel(job) bool
        +position(job) int
        +wait_seconds(job) int
        +status() dict
        +online() int
        +sweep()
        -check_health()
        -_worker(b)
        -_run(b, job)
        -_health_loop()
        -_sweeper()
    }
    class Job {
        +str id
        +str owner
        +str status
        +int attempts
        +str backend
        +dict body
    }
    class Backend {
        +str url
        +bool ok
        +float cooldown
        +str last_error
    }
    Scheduler "1" o-- "0..*" Job : jobs / q
    Scheduler "1" o-- "1..*" Backend : probes and dispatches
```

The app wires this together in its FastAPI lifespan: `Usage` (quota store), `Scheduler`, session and Google-verification objects are created, `sched.start()` runs at startup, and `sched.stop()` cancels all worker/loop tasks on shutdown.

Sources: [scheduler.py](/gateway/scheduler.py#L26-L77), [app.py](/gateway/app.py#L93-L109)

## The FIFO Discipline: Submit, Position, and Wait Estimation

Submission is where admission control happens. `submit()` rejects a second concurrent run per owner (`AlreadyActive`), rejects when the line has reached `queue_max` (`QueueFull`), then stamps `created`, registers the job, appends it to the right of the deque, and wakes every worker. The `POST /runs` endpoint checks these same conditions *before* reserving quota — offline fleet → `503 "offline"`, full line → `503 "Heavy traffic"` — and then re-checks inside `submit()`, refunding the reserved run if a race slipped past the pre-check. Every worker loop blocks on the condition with the predicate `self.q and self._ready(b)` and consumes via `self.q.popleft()`, so ordering is strictly arrival order and a machine never holds two runs.

Visitors are never blind inside the line. `position()` returns the job's index + 1, and `wait_seconds()` multiplies the place in line by the learned per-run duration divided by the number of healthy machines: `max(1, ahead) * avg / max(1, online())`. The `avg` estimate is an exponential moving average updated only on **successful** completions (`avg = 0.7 * avg + 0.3 * actual_seconds`), so a slow failure never skews predictions. The `GET /status` endpoint exposes aggregate `online / total / queued / running / wait_seconds` for the site, and `GET /runs/{id}` returns the individual's `position` and personalized `wait_seconds`. A queued run can be cancelled with `DELETE /runs/{run_id}`, which removes it from the deque and finishes it as `cancelled` with a refund; once running, cancellation returns `409` — a GPU cycle already spent is not refunded.

```mermaid
sequenceDiagram
    participant B as Browser
    participant A as POST /runs
    participant S as Scheduler
    participant W as Worker (per backend)
    participant G as GPU machine
    B->>A: POST /runs (validated body)
    A->>A: online? line full? already active?
    A->>A: usage.reserve (atomic, 3 counters)
    A->>S: submit(job)
    S->>S: q.append(job) · notify_all
    A-->>B: 202 {id, status, position, wait_seconds}
    W->>S: wait_for(q nonempty AND backend ready)
    S->>W: q.popleft()
    W->>G: POST /predict (Bearer backend key, run_timeout)
    G-->>W: 200 result
    W->>W: strip prompt · update avg EMA · learn.record
    W->>S: _finish(job, "done")
    B->>A: GET /runs/{id} (throttled to poll_per_min)
    A-->>B: {status: done, result, runs_left}
```

> [!TIP]
> The `active` map is keyed by the *scrambled* account id, not the raw Google `sub`. Because the gateway never stores the raw identity (see [Privacy & Data Minimization](23-privacy-and-data-minimization)), queue fairness and the 409 "already have a run in progress" signal are enforced without ever learning who the visitor is.

Sources: [scheduler.py](/gateway/scheduler.py#L80-L120), [scheduler.py](/gateway/scheduler.py#L182-L198), [app.py](/gateway/app.py#L258-L294), [app.py](/gateway/app.py#L172-L175)

## Health Probing and the Cooldown Cycle

Failover begins with knowing which machines are usable. The gateway probes each backend's `GET /health` (8-second timeout) and marks `ok = (status 200 AND body.ok)`. This matters because a GPU machine can answer HTTP while being useless: on the model server, `/health` reports `ok: STATE["ready"]`, so a machine still loading weights (or one that failed loading but kept its process alive so `/health` can say why) is classified as down with `last_error = "model not ready"`. The `_health_loop` runs continuously with adaptive cadence — every **5 seconds while any backend is unhealthy**, every 20 seconds in steady state — and notifies the condition after each probe so waiting workers re-evaluate `_ready(b)`, which requires `b.ok and now >= b.cooldown`. On gateway startup, `check_health()` runs before any worker is spawned, so a fresh process does not dispatch into a machine that is still loading.

| Health state | How detected | Worker behavior |
| --- | --- | --- |
| Healthy | `/health` → 200 + `ok: true` | Pops jobs from the FIFO |
| Loading / model not ready | `/health` → 200 + `ok: false` | Skips machine; health loop polls every 5 s |
| Unreachable / erroring | Exception or non-200, or cooldown set by `_run` | Skipped until `cooldown` deadline passes |

Sources: [scheduler.py](/gateway/scheduler.py#L133-L152), [scheduler.py](/gateway/scheduler.py#L170-L171), [server.py](/server/server.py#L157-L167)

## Run Failover: One Retry, Front of the Line

The `_run` method is where a dispatched job meets the machine, and its error taxonomy drives everything downstream. A `200` response finishes the job as `done` (after stripping the `prompt` field from the result — the visitor never sees the model's internal prompt). An HTTP failure with a *semantic* status — anything outside the transient set `401, 429, 500, 502, 503, 504` — is terminal: the job errors immediately with the backend's `detail` string, and the allowance is refunded, since the model itself rejected the request and retrying elsewhere would produce the same answer. A **transient** failure (the 401/429/5xx set, or an `httpx.TransportError` / `TimeoutException`) triggers the failover sequence: the machine is rested — `ok = False`, `cooldown = now + 20s`, `last_error` recorded — a `_poke` is scheduled 20.5 s later to wake workers when the cooldown expires, and the job gets exactly one more chance. On the first attempt, `attempts` increments and the job is re-queued with `appendleft` — it returns to the **front** of the line, not the back, because its wait already cost it time. On the second strike, the job errors with *"The model servers could not run this right now. This run was not counted."* and is refunded.

```mermaid
flowchart TD
    A["POST /predict on chosen backend"] -->|200| B["done: strip prompt · update avg EMA · learn"]
    A -->|"other 4xx (e.g. 422)"| C["terminal: error = detail · refund"]
    A -->|"401/429/5xx or transport/timeout"| D["transient"]
    D --> E["backend.ok=False · cooldown=now+20s · schedule _poke at +20.5s"]
    E --> F{"attempts < 1 ?"}
    F -->|yes| G["attempts+=1 · status=queued · q.appendleft(job) · notify"]
    G --> H["a different ready backend picks it up (front of line)"]
    H --> A
    F -->|no| I["terminal: 'not counted' error · refund"]
```

Note the economics baked into this design: every terminal and failover-exhausted outcome calls `_finish(..., refund=True)`, which decrements all three quota counters via `Usage.refund` (floored at zero). Combined with the `L193` health-flag clearing, a machine that hiccupped once recovers automatically after 20 seconds without operator intervention — the test suite confirms that with backend 0 returning `503` on every call, all three runs complete successfully on backend 1 ("the broken one was rested, the good one did all three"), and that when *every* backend fails, the run errors with "not counted" and `runs_left` is untouched.

> [!TIP]
> The retry uses `q.appendleft`, not `q.append` — a retried job re-enters at the head of the FIFO. This preserves near-perfect fairness (the job already waited for its first dispatch) while still guaranteeing the second attempt lands on a *different, ready* backend, since the failed one is in cooldown and excluded by `_ready`.

Sources: [scheduler.py](/gateway/scheduler.py#L182-L224), [store.py](/gateway/store.py#L61-L67), [test_gateway.py](/gateway/tests/test_gateway.py#L285-L302)

## Failover for Cached Read Routes

Prediction runs are not the only traffic that benefits from multiple machines. The proxy endpoints — `GET /datasets`, `/genes`, `/gene/{symbol}`, `/sources` — use a shared `backend_get` helper with its own, lighter failover strategy: backends are sorted **healthy-first** (`sorted(sched.backends, key=lambda b: not b.ok)`), the helper tries the top two in order with a 25-second timeout, and per-route TTL caches (300 s for datasets/genes, 600 s for a gene card, 3600 s for sources) absorb repeat load entirely. `404` and `422` are passed through to the visitor as meaningful answers ("No gene called NOPE was found"), while exhausted attempts yield `503 "The model servers are not reachable right now."` The contrast with the run path is intentional: reads are stateless and cacheable, so they retry inline across machines without a queue; runs are expensive and quota-metered, so they go through the FIFO with one deliberate retry and a refund guarantee. In both paths, the visitor's session token and address never travel — only `Bearer GATEWAY_BACKEND_KEY` does.

Sources: [app.py](/gateway/app.py#L199-L246), [helpers.py](/gateway/tests/helpers.py#L71-L89)

## Guard Rails: Overload, Timeouts, and Automatic Refunds

The queue's fairness depends on bounded waiting. Four deadlines shape the lifecycle: `run_timeout` (300 s) caps a single `/predict` call; `queue_timeout` (600 s) caps how long a run may sit in line — the `_sweeper` (30 s cadence) drops expired jobs with the message *"The wait was too long, so this run was dropped. It was not counted"* and a refund; `result_keep` (900 s = 15 min) bounds how long a finished result stays fetchable, after which the sweeper deletes it (and `own_job` reports 404 "Results are kept for 15 minutes"); and `queue_max` (60) caps the line itself. Overload is rejected at the door rather than silently degraded: with `queue_max=1` in tests, the third visitor gets `503 "Heavy traffic"` and `runs_left == 5`, because the quota reservation is refunded when `submit()` raises. Refund correctness is anchored by `Usage.reserve`, which is atomic (`BEGIN IMMEDIATE` over the users/devices/ips tables) so two tabs cannot double-spend, and `refund` clamps counters at zero.

| Guard | Default | Trigger | Visitor outcome |
| --- | --- | --- | --- |
| `queue_max` | 60 | Line length at submit | `503 "Heavy traffic: the line is full"`, refunded |
| One run per owner | — | `owner in active` | `409` + `X-Run-Id` header pointing at the live run |
| `run_timeout` | 300 s | `/predict` exceeds limit | Treated as transient → cooldown + one retry |
| `queue_timeout` | 600 s | Sweeper finds an expired queued job | Dropped, *"was not counted"*, refunded |
| `result_keep` | 900 s | Sweeper finds an expired finished job | Result deleted; later `GET` returns 404 |
| Offline fleet | — | `online() == 0` at submit | `503 "offline"`, quota untouched |

Sources: [config.py](/gateway/config.py#L33-L41), [scheduler.py](/gateway/scheduler.py#L154-L168), [app.py](/gateway/app.py#L284-L302), [store.py](/gateway/store.py#L40-L67), [test_gateway.py](/gateway/tests/test_gateway.py#L313-L322)

## Verified Behaviors

The queue's contract is pinned by an integration suite that drives the real `create_app` against fake GPU machines — a `Rig` that routes HTTPX through an in-process ASGI router to one or more `make_backend` fakes, each controllable via `delay`, `status`, and `healthy` knobs, and instrumented with `calls`, `seen_auth`, and a `peak` concurrency gauge. The failure-handling matrix below is therefore test-verified, not aspirational.

| Behavior under test | Test | Key assertion |
| --- | --- | --- |
| Strict FIFO, one run per machine | `test_people_wait_in_line_in_order_and_see_their_place` | `position` = `[0, 1, 2]`; `peak == 1` on the backend |
| N machines work in parallel | `test_two_backends_work_at_the_same_time` | `[1, 1]` calls across backends |
| Cross-backend retry on 5xx | `test_a_run_that_one_backend_cannot_do_moves_to_another` | All runs `done` on backend 1 while backend 0 rested |
| Total failure → refund | `test_if_every_backend_fails_the_run_is_given_back` | `error` contains "not counted"; `runs_left == 5` |
| Offline fleet gate | `test_when_no_backend_is_online_nothing_is_counted` | `503 "offline"`; quota untouched |
| Full-line rejection | `test_a_full_line_says_heavy_traffic_and_counts_nothing` | `503 "Heavy traffic"`; refunded |
| Cancel semantics | `test_a_waiting_run_can_be_cancelled_and_is_given_back` | `cancelled` + refund when queued; `409` once running |
| Queue-timeout sweep | `test_a_waiting_run_that_waits_too_long_is_dropped_and_given_back` | Dropped, "too long", refunded |
| One-run-per-owner | `test_one_run_at_a_time_per_person` | `409` with `X-Run-Id`; refused run costs nothing |
| Backend sees only the gateway key | `test_the_backend_gets_the_backend_key_and_never_the_visitors_session` | `seen_auth == {"Bearer backend-secret"}` |

Sources: [test_gateway.py](/gateway/tests/test_gateway.py#L261-L357), [test_gateway.py](/gateway/tests/test_gateway.py#L174-L181), [helpers.py](/gateway/tests/helpers.py#L33-L69)

## Operational Constraints and Tuning

Two constraints define how this subsystem may be run. First, **the queue lives in process memory**: the README is explicit that the gateway must be started with `--workers 1`, because multiple uvicorn workers would each hold an independent deque and break the single-line invariant (and the in-memory `active` map, which guards one-run-per-owner, would fork too). Second, a gateway restart loses all queued and finished jobs — there is no persistence by design; the durable artifacts are the usage database and, optionally, the learnings log.

> [!TIP]
> The wait-time knobs (`run_timeout`, `queue_timeout`, `result_keep`) and `poll_per_min` are dataclass defaults only — `Settings.from_env()` reads `GATEWAY_QUEUE_MAX` but not these four, so tuning them requires editing `config.py`. Everything the operator needs day-to-day (`GATEWAY_BACKENDS`, `GATEWAY_BACKEND_KEY`, `GATEWAY_QUEUE_MAX`) *is* env-configurable, per the README settings table.

| Setting | Source | Default | Effect on the queue |
| --- | --- | --- | --- |
| `GATEWAY_BACKENDS` | env | none | Comma-separated GPU URLs; one worker task and one health probe each |
| `GATEWAY_BACKEND_KEY` | env | none | Bearer key on every `/predict` and proxied read |
| `GATEWAY_QUEUE_MAX` | env | 60 | Line capacity; overflow → `503` |
| `run_timeout` | code | 300 s | Per-run HTTP timeout → transient → cooldown + retry |
| `queue_timeout` | code | 600 s | Max wait before sweeper drops + refunds |
| `result_keep` | code | 900 s | Result retention window (15 min) |
| `poll_per_min` | code | 90 | Per-user throttle on `GET /runs/{id}` |

Sources: [README.md](/gateway/README.md#L31-L49), [config.py](/gateway/config.py#L43-L61), [scheduler.py](/gateway/scheduler.py#L1-L2)

## Where to Go Next

The queue is the last active component in the request path; what surrounds it has been covered elsewhere in this catalog. Upstream of the queue, [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits) explains the `reserve`/`refund` counters that every terminal queue outcome reconciles, and [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens) covers the session token the queue keys its `active` map on. Downstream of a successful dispatch, [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving) documents the `/predict` endpoint and `GEN_LOCK` serialization these workers call into, and [Live Run Pipeline & Results](14-live-run-pipeline-and-results) shows how the browser consumes the `202 → poll → done` flow this page's sequence diagram describes. The one side effect of the queue — `learn.record` on each successful run — is unpacked in [Anonymous Learnings Log](22-anonymous-learnings-log); for how the gateway is deployed behind HTTPS with these env vars, continue to [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment).