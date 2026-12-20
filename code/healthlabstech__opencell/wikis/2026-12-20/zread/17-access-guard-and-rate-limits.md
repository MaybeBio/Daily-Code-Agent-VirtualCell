

The CellGemma model server is designed to be reachable by other people — a lab colleague, a demo audience, or the public internet — while running on expensive GPU hardware that processes one prediction at a time. The access guard is the protection layer that makes this survivable. It lives in a single, dependency-free module, [guard.py](/server/guard.py#L1-L156), and is wired into the FastAPI application in [server.py](/server/server.py#L73-L107). This page explains each protection mechanism, the exact order in which they run, and the HTTP semantics a client observes when rejected. Everything here is server-side; the hosted gateway has its own, separate quota system documented in [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits).

## Design Principle: Opt-In Protection, Off By Default

The guard's defining constraint is stated in its module docstring: *"Everything is off unless an environment variable turns it on, so a server on your own desk behaves exactly as before"* ([guard.py](/server/guard.py#L1-L11)). This is a deliberate fail-safe design — a developer running the server locally with no configuration gets zero friction, while a publicly exposed server gets full protection the moment the operator sets variables. All six controls are read lazily from `os.environ` on each request (not cached at startup), so changing one requires only a restart of the HTTP layer, and malformed numeric values degrade safely to `0` (disabled) rather than crashing startup — a behavior explicitly pinned by tests ([test_guard.py](/server/tests/test_guard.py#L43-L46)).

| Variable | Control | Default | Rejection behavior |
| --- | --- | --- | --- |
| `CELLGEMMA_API_KEY` | Bearer key on every route except `/health` | empty (auth off) | `401` + `WWW-Authenticate: Bearer` |
| `CELLGEMMA_CORS` | Browser origins allowed to call the server | `*` (any site) | CORS headers withheld |
| `CELLGEMMA_RATE_PER_MIN` | Predictions per minute per visitor | `0` (no limit) | `429` + `Retry-After` |
| `CELLGEMMA_MAX_QUEUE` | Runs waiting or running concurrently | `0` (no cap) | `429` + `Retry-After: 30` |
| `CELLGEMMA_TRUST_PROXY` | Read visitor address from `X-Forwarded-For` | unset (use peer address) | changes rate-limit identity |
| `CELLGEMMA_SHARE_DIR` | Opt-in run sharing destination | empty (sharing off) | `404` on `/share` |

Sources: [guard.py](/server/guard.py#L1-L11), [guard.py](/server/guard.py#L27-L55), [README.md](/server/README.md#L23-L24)

## Request Path Through the Guard Layers

A request to the guarded server passes through four independent checkpoints, each with its own rejection semantics. The diagram below traces a `POST /predict` request; prerequisites for reading it: rhombuses are decisions, and each terminal node shows the HTTP response a client receives when that checkpoint fails.

```mermaid
flowchart TD
    A["POST /predict"] --> B["CORS middleware<br/>(attaches allow-origin headers)"]
    B --> C{"Bearer key matches<br/>CELLGEMMA_API_KEY?"}
    C -- "no / missing" --> D["401<br/>WWW-Authenticate: Bearer"]
    C -- "yes (or auth off)" --> E{"Model ready?"}
    E -- "no" --> F["503 loading / failed"]
    E -- "yes" --> G{"predict:&lt;visitor&gt; slot free<br/>in sliding 60s window?"}
    G -- "no" --> H["429<br/>Retry-After: &lt;seconds&gt;"]
    G -- "yes" --> I{"Dataset & perturbation valid?"}
    I -- "no" --> J["404 / 422<br/>(no queue slot consumed)"]
    I -- "yes" --> K{"QueueGate under<br/>CELLGEMMA_MAX_QUEUE?"}
    K -- "full" --> L["429<br/>Retry-After: 30 (busy)"]
    K -- "free" --> M["GPU generation<br/>serialized by GEN_LOCK"]
    M --> N["finally: GATE.leave()"]
```

Two singletons hold all mutable guard state for the process: `LIMITER = guard.RateLimiter()` and `GATE = guard.QueueGate()`, created once at app construction ([server.py](/server/server.py#L73-L74)). The CORS middleware runs first for every request — including ones that will be rejected — so that browsers can read the rejection reason ([server.py](/server/server.py#L77-L92)). This ordering is verified by a test asserting a `401` response still carries `access-control-allow-origin` ([test_guard.py](/server/tests/test_guard.py#L168-L172)).

Sources: [server.py](/server/server.py#L73-L74), [server.py](/server/server.py#L77-L92), [server.py](/server/server.py#L212-L226)

## API Key Authentication

The `key_ok` function is the entire authentication mechanism, and it is notable for what it does not do: no hashing, no database, no sessions. When `CELLGEMMA_API_KEY` is empty the function returns `True` unconditionally; when set, it requires an `Authorization` header starting with `Bearer ` (case-insensitive, whitespace-tolerant) and compares the token with `hmac.compare_digest` — a constant-time comparison that prevents timing attacks from distinguishing correct key prefixes ([guard.py](/server/guard.py#L57-L63)).

The dependency is attached declaratively: every route except `/health` declares `dependencies=[Depends(require_key)]` ([server.py](/server/server.py#L95-L97), [server.py](/server/server.py#L170-L212)). The `/health` exemption is functional, not an oversight — the Connect screen calls `/health` to discover server capabilities, and the health payload reports `"auth_required": true` without ever echoing the key itself (a test asserts the key string is absent from the response body) ([server.py](/server/server.py#L165-L166), [test_guard.py](/server/tests/test_guard.py#L139-L144)). Test coverage exercises the full refusal matrix: missing header, bare `Bearer`, wrong token, wrong scheme, and whitespace variants ([test_guard.py](/server/tests/test_guard.py#L18-L31)).

Sources: [guard.py](/server/guard.py#L57-L63), [server.py](/server/server.py#L95-L97), [server.py](/server/server.py#L157-L167), [test_guard.py](/server/tests/test_guard.py#L18-L31)

## Visitor Identity and the Trusted-Proxy Boundary

Both the rate limiter and the share rate limiter key on a visitor identity string built by `client_ip`. By default the identity is the TCP peer address; only when `CELLGEMMA_TRUST_PROXY=1` does the server take the first entry of `X-Forwarded-For` ([guard.py](/server/guard.py#L66-L74)). This default is a security boundary, not a convenience: a test demonstrates that a client forging `X-Forwarded-For: 1.1.1.1` then `2.2.2.2` **cannot** rotate its rate-limit identity when the flag is unset — both requests count against the real peer address ([test_guard.py](/server/tests/test_guard.py#L215-L220)). The inverse case is equally tested: with the flag on, `5.5.5.5` and `6.6.6.6` get independent buckets ([test_guard.py](/server/tests/test_guard.py#L205-L212)).

> [!TIP]
> Setting `CELLGEMMA_TRUST_PROXY=1` is only safe behind a proxy you control. Without it, all visitors arriving through a reverse proxy share the proxy's address, collapsing the per-visitor limit into a global one; with it behind your own proxy, the limit is genuinely per-visitor. The [Docker deployment guide](24-docker-and-reverse-proxy-deployment) instructs the proxy to forward the real address in `X-Forwarded-For`.

Sources: [guard.py](/server/guard.py#L66-L74), [server.py](/server/server.py#L100-L107), [test_guard.py](/server/tests/test_guard.py#L49-L54), [test_guard.py](/server/tests/test_guard.py#L205-L220), [CONNECT.md](/docs/CONNECT.md#L104)

## Sliding-Window Rate Limiter

The `RateLimiter` implements a classic sliding one-minute window per identity: a `defaultdict` mapping each visitor to a `deque` of monotonic timestamps. On each `allow()` call, timestamps older than the window are popped; if the queue already holds `limit` entries the visitor is refused with the exact number of seconds until the oldest entry expires, otherwise the current timestamp is appended ([guard.py](/server/guard.py#L77-L100)). The design makes three engineering choices worth noting:

- **Bounded memory.** A public server could otherwise accumulate unbounded per-visitor queues. When the visitor map exceeds `max_visitors` (default 5000), visitors whose last hit is older than the window are evicted on the spot ([guard.py](/server/guard.py#L97-L99), [test_guard.py](/server/tests/test_guard.py#L73-L80)).
- **Thread safety.** All deque and map mutations happen under a single `threading.Lock`, since FastAPI runs sync endpoints in a threadpool ([guard.py](/server/guard.py#L83-L100)).
- **Testability.** The clock is injected (`clock=time.monotonic`), letting tests fast-forward time deterministically instead of sleeping ([test_guard.py](/server/tests/test_guard.py#L57-L65)).

A `limit` of `0` means the limiter short-circuits to *allow* — the "off by default" principle encoded inside the data structure itself ([guard.py](/server/guard.py#L87-L88), [test_guard.py](/server/tests/test_guard.py#L68-L70)). Through the API, the limiter is invoked per route with a **bucket name**: `/predict` uses `predict:<visitor>` and `/share` uses `share:<visitor>`, so sharing a run does not consume a prediction slot and vice versa — verified by a test that exhausts one bucket while the other still succeeds ([server.py](/server/server.py#L104-L107), [test_guard.py](/server/tests/test_guard.py#L288-L294)).

## Queue Cap: Rejecting Work Instead of Delaying It

The `QueueGate` answers a different question from the rate limiter: not "how often is this visitor asking?" but "how much work is the GPU already juggling?" It is a counter with a cap: `enter(cap)` increments and returns `False` when the count is at the cap, `leave()` decrements (never below zero), and `cap=0` means unlimited ([guard.py](/server/guard.py#L103-L119)). The rationale is in the class docstring: the GPU executes one generation at a time under `GEN_LOCK`, so admitting a long line would only make everyone wait longer rather than increasing throughput.

The placement of the gate inside `/predict` reveals a deliberate **asymmetry between the two limits**. The rate-limit check runs *before* request validation, so even a request with an unknown dataset consumes a rate token; the queue slot, by contrast, is acquired only *after* all validation passes (dataset exists, controls available, perturbation kind matches), so malformed requests never occupy concurrency slots ([server.py](/server/server.py#L215-L226), [test_guard.py](/server/tests/test_guard.py#L244-L248)). Once acquired, the slot is released in a `finally` block wrapping the generation call — so a generation failure (`500`), not just a success, frees the slot for the next visitor ([server.py](/server/server.py#L250-L269), [test_guard.py](/server/tests/test_guard.py#L234-L241)).

| Aspect | Rate limiter | Queue gate |
| --- | --- | --- |
| Guards against | Sustained overuse per visitor | Bursts of concurrent demand |
| Scope | Per visitor, per bucket (`predict` / `share`) | Global, per process |
| Memory model | Sliding deque per visitor | Single integer counter |
| Rejection | `429`, `Retry-After` = computed seconds | `429`, `Retry-After: 30` (fixed) |
| Off value | `CELLGEMMA_RATE_PER_MIN=0` | `CELLGEMMA_MAX_QUEUE=0` |

Sources: [guard.py](/server/guard.py#L77-L119), [server.py](/server/server.py#L215-L226), [server.py](/server/server.py#L250-L269), [test_guard.py](/server/tests/test_guard.py#L83-L92), [test_guard.py](/server/tests/test_guard.py#L195-L231)

## CORS as Browser-Side Access Control

The CORS middleware is the browser-facing complement to the key. With no `CELLGEMMA_CORS` set (or set to `*`), any site may call the server: the middleware reflects `Access-Control-Allow-Origin: *`, answers preflight `OPTIONS` requests with `204` and a 10-minute max-age, and echoes requested headers ([server.py](/server/server.py#L77-L92), [test_guard.py](/server/tests/test_guard.py#L175-L180)). When set to a comma-separated list, entries are normalized (trailing slashes stripped) and only listed origins receive `Access-Control-Allow-Origin` with `Vary: Origin`; unlisted origins get no CORS headers at all, so the browser blocks the response — including preflights ([guard.py](/server/guard.py#L38-L42), [test_guard.py](/server/tests/test_guard.py#L183-L192)). Because the middleware decorates every response, guard rejections remain readable by client-side JavaScript, which is how the Connect screen surfaces messages like "This server needs an access key" ([CONNECT.md](/docs/CONNECT.md#L114-L124), cross-referenced in [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing)).

Sources: [guard.py](/server/guard.py#L38-L42), [server.py](/server/server.py#L77-L92), [test_guard.py](/server/tests/test_guard.py#L168-L192)

## Opt-In Sharing Guardrails

The `/share` endpoint lets a visitor send one run back to the server operator, and it is guarded in layers *inside* the route as well as by the shared key/CORS/rate-limit perimeter. The route's own checks run in a strict sequence: sharing disabled → `404`; consent not exactly `true` → `403` ("Sharing needs a clear yes"); declared body over `SHARE_BODY_MAX` (200 KB) → `413`; then the `share` rate bucket; then the write itself ([server.py](/server/server.py#L296-L319)). Before anything is persisted, `clean_share` rebuilds the payload from an **allow-list** — dataset, perturbation fields, capped gene-name lists (60 entries × 30 chars), truncated text, note (≤ `SHARE_NOTE_MAX` = 500 chars), and model id — so any extra fields a client sent (the tests deliberately include `ip`, `cookies`, `email`) are dropped ([guard.py](/server/guard.py#L22-L24), [guard.py](/server/guard.py#L122-L139), [test_guard.py](/server/tests/test_guard.py#L95-L102)). The persisted record is a single JSONL line capped at 64 KB, appended under a lock, containing a UTC timestamp and the cleaned run only — no address, headers, or cookies ([guard.py](/server/guard.py#L142-L155), [test_guard.py](/server/tests/test_guard.py#L105-L119)). The deeper data-minimization rationale is covered in [Privacy & Data Minimization](23-privacy-and-data-minimization).

Sources: [server.py](/server/server.py#L296-L319), [guard.py](/server/guard.py#L22-L24), [guard.py](/server/guard.py#L122-L155), [test_guard.py](/server/tests/test_guard.py#L251-L304)

## Rejection Semantics Reference

The table below is the complete contract a client (browser or `curl`) can rely on when the guard refuses work. Note that all rejections except the CORS-withhold case still carry CORS headers, so browser code can read them.

| Situation | Status | Key headers | Detail message fragment |
| --- | --- | --- | --- |
| Missing/wrong Bearer key | `401` | `WWW-Authenticate: Bearer` | "This server needs an access key." |
| Rate bucket exhausted | `429` | `Retry-After: <computed seconds>` | "Too many requests. Try again in N seconds." |
| Queue cap reached | `429` | `Retry-After: 30` | "The model is busy with other runs." |
| Sharing disabled | `404` | — | "This server does not collect shared runs." |
| Consent absent/false | `403` | — | "Sharing needs a clear yes." |
| Oversized share body/record | `413` | — | "That run is too large to share." |
| Share directory unwritable | `503` | — | "The server could not save the run." |
| Origin not allow-listed | any | *no* `Access-Control-Allow-Origin` | browser blocks the body |

Sources: [server.py](/server/server.py#L95-L107), [server.py](/server/server.py#L250-L251), [server.py](/server/server.py#L296-L319), [test_guard.py](/server/tests/test_guard.py#L147-L172)

## Verification: Two Test Layers

The guard is verified at two altitudes, mirroring the project's broader test strategy ([Python Test Layers & Markers](29-python-test-layers-and-markers)). The *pure logic* layer tests the module directly with an injected clock and `tmp_path` — key matching, CORS parsing, window arithmetic, visitor eviction, queue accounting, and share sanitization ([test_guard.py](/server/tests/test_guard.py#L16-L119)). The *through-the-API* layer uses the stand-in-model TestClient to assert observable HTTP behavior end to end: an autouse fixture clears all six environment variables and resets the live `LIMITER`/`GATE` singletons before each test, guaranteeing isolation ([test_guard.py](/server/tests/test_guard.py#L124-L131)). Notably, tests mutate `server.GATE.n` directly to simulate a mid-run competitor, and toggle `model.boom` to prove the queue slot survives generation failure ([test_guard.py](/server/tests/test_guard.py#L223-L241)).

> [!TIP]
> When adding a new guard variable, follow the established pattern: a reader function with a safe default in guard.py, a row in the `/health` payload so clients can discover it, and a fresh-env fixture entry in the test suite. The `/health` disclosure of `rate_per_min` and `max_queue` ([server.py](/server/server.py#L165-L166)) is what lets the frontend render honest capacity hints without a second endpoint.

Sources: [test_guard.py](/server/tests/test_guard.py#L16-L131), [test_guard.py](/server/tests/test_guard.py#L223-L241), [server.py](/server/server.py#L157-L167)

## Summary and Related Pages

The access guard compresses a production protection story into 156 dependency-free lines: constant-time key auth, origin allow-listing, memory-bounded sliding-window rate limits, a concurrency gate with guaranteed release, and an allow-list sanitizer for opt-in sharing — all dormant until explicitly enabled. The two `429` paths are intentionally distinct in scope (per-visitor frequency vs. global concurrency), and the check ordering (rate limit before validation, queue slot after validation, release in `finally`) encodes a clear cost model of what a bad request is allowed to consume.

For what happens *after* the guard admits a request — prompt assembly, GPU generation, output reconstruction — see [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving). For how operators set these variables in practice, including generating a key with `openssl rand -hex 16`, see [Configuration Reference](26-configuration-reference) and the container setup in [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment). The gateway's independent session and quota system starts at [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens).
