

This page explains how the OpenCell hosted gateway is engineered so that it *cannot* accumulate personal data, even accidentally. Where most systems collect data and then protect it, this gateway follows a **data minimization-by-construction** philosophy: identity is scrambled into irreversible digests before it ever touches disk, results live only in memory for a bounded window, and the research log is structurally incapable of being linked back to a visitor. We will walk through the identity pipeline, the retention horizons, the anonymous learnings log, client-side behavior, and the honest trade-offs this design makes. This page synthesizes the gateway internals covered in [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens), [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits), and [Anonymous Learnings Log](22-anonymous-learnings-log) from a privacy perspective.

Sources: [auth.py](gateway/auth.py#L1-L2), [store.py](gateway/store.py#L1), [privacy/index.html](privacy/index.html#L27-L36)

## The Minimization Principle: What the Gateway Refuses to Know

The design intent is stated in the first line of each module. `auth.py` declares: *"We keep nothing about a person except a scrambled id."* `store.py` declares: *"Only scrambled ids and numbers are stored: no name, no email, no network address, no run content."* These are not aspirations — they are enforced by the data shapes themselves. The SQLite schema has exactly three tables (`users`, `devices`, `ips`), each holding nothing but a digest, a counter, and (for the network table) a UTC day string. There is no column where an email, a name, or a raw address *could* be stored, so no code path can leak one into persistence.

Sources: [auth.py](gateway/auth.py#L1), [store.py](gateway/store.py#L1-L21)

The public privacy page at `/privacy/` documents this contract in plain language for end users: *"We keep a scrambled id and a number. We never keep your name, your email or your picture."* The remarkable property is that the public statement and the implementation agree line-for-line — the table on the privacy page (scrambled account id, scrambled device id, scrambled network address, anonymous run log) maps one-to-one onto the `Usage` schema and the learnings log format. Documentation-as-contract is itself a minimization control: it constrains what future contributors can add without notice.

Sources: [privacy/index.html](privacy/index.html#L34-L35), [privacy/index.html](privacy/index.html#L42-L49), [store.py](gateway/store.py#L16-L21)

## Identity Scrambling: One-Way, Keyed, Stable

Every identifier that enters the gateway is passed through a single primitive before it is used anywhere. The `scramble` function computes `HMAC-SHA256(secret, "{kind}:{value}")` and truncates to 32 hex characters. It is **one-way** (nothing can be read back from it), **keyed** (only a server holding `GATEWAY_SECRET` can verify two digests are the same input), and **deterministic** (the same Google account always yields the same `hid`, which is what makes quota counting possible without identity).

Sources: [auth.py](gateway/auth.py#L31-L33)

During sign-in, the `GoogleVerifier` cryptographically validates Google's ID token (signature against Google's published keys, audience, issuer, expiry) and returns exactly one claim: the account's stable `sub` identifier. The email is checked only for `email_verified` status and then discarded — it never leaves the verification function. The handler immediately scrambles the `sub` into `hid`, scrambles the browser-supplied device id into `did`, issues a stateless session token bound to `hid`, and returns only the token and quota numbers to the client. Google's profile data stops existing server-side within a single request.

Sources: [auth.py](gateway/auth.py#L82-L112), [app.py](gateway/app.py#L177-L191)

The same treatment applies to network addresses, with a privacy-conscious twist. Before an IP is scrambled, `network_of()` groups IPv6 addresses by their **/64 prefix** — because an IPv6 home or phone network hands each device thousands of rotating addresses, storing the full address would be simultaneously more invasive *and* useless for rate limiting. The result is a coarse network identifier that is then HMAC-scrambled at the point of use (`app.py` line 260) before it reaches either the job record or the `ips` table.

```mermaid
flowchart LR
    A["Google ID token<br/>(sub, email, name, picture)"] --> B["GoogleVerifier<br/>signature + claim check"]
    B --> C["extract sub only<br/>email read, then dropped"]
    C --> D["scramble(secret, 'id', sub)"]
    D --> E["hid — 32-hex digest"]
    F["random device id<br/>(browser localStorage)"] --> G["scramble(secret, 'device', ...)"]
    G --> H["did — 32-hex digest"]
    I["visitor network<br/>IPv4 / IPv6"] --> J["network_of()<br/>IPv6 → /64 block"]
    J --> K["scramble(secret, 'ip', ...)"]
    K --> L["network digest"]
    E --> M[("usage.db<br/>users · devices · ips")]
    H --> M
    L --> M
    E --> N["session token<br/>stateless, HMAC-signed"]
```

Sources: [app.py](gateway/app.py#L24-L36), [app.py](gateway/app.py#L260), [auth.py](gateway/auth.py#L36-L45)

> [!TIP]
> Because `scramble` is keyed by `GATEWAY_SECRET`, all digests are only stable as long as that secret is stable. If the secret is missing or shorter than 32 characters, `config.py` generates a random one at startup — which silently invalidates every previously stored `hid`/`did`/network digest (quota counts become incomparable across restarts) and logs a warning. This is a deliberate fail-safe: a leaked secret cannot be reused to re-identify old digests once it is rotated.

## What Is Stored, and for How Long

The complete persistent footprint of the hosted service fits in one SQLite file (created with `0o700` directory permissions and chmod'd `0o600`) plus a JSONL log directory. Every row is a digest-plus-counter.

| Record | Stored shape | Purpose | Retention |
|---|---|---|---|
| `users` | `hid` digest + run count | Per-account free allowance | Indefinite, but irreversible without the secret |
| `devices` | `did` digest + run count | Second limit vs. multi-account abuse | Indefinite, but irreversible |
| `ips` | UTC day + scrambled network + daily count | Abuse backstop (`ip_runs_per_day`) | **3 days**, then deleted by `prune()` |
| `learnings/` | Day-stamped JSONL, no identifiers | Usage research | Append-only, but unlinkable |

Sources: [store.py](gateway/store.py#L16-L25), [store.py](gateway/store.py#L69-L73), [config.py](gateway/config.py#L32)

The retention mechanics are visible in the scheduler's `sweep()` loop, which runs every 30 seconds and does three privacy-relevant things: drops queued runs that exceeded `queue_timeout` (600s), deletes finished jobs whose `finished` timestamp is older than `result_keep` (900 seconds), and calls `usage.prune()` to remove IP rows older than 3 days. Note that job deletion in the sweep is the *only* result-deletion mechanism — there is no result table on disk to prune, because results never leave memory.

Sources: [scheduler.py](gateway/scheduler.py#L159-L168), [config.py](gateway/config.py#L36-L37)

| Artifact | Lifetime | Expiry mechanism |
|---|---|---|
| Session token | 12 h default (`GATEWAY_SESSION_HOURS`) | `exp` claim in the signed token |
| Browser session copy | Until the tab closes | `sessionStorage` |
| Finished run result | 15 minutes (`result_keep` = 900 s) | scheduler `sweep()` |
| Queued-but-never-started run | 10 minutes (`queue_timeout` = 600 s) | sweeper drops it and refunds the allowance |
| Network digest rows | 3 days | `usage.prune()` in each sweep |
| Anonymous learnings entry | Indefinite, day-granular, unlinkable | append-only JSONL |

Sources: [config.py](gateway/config.py#L34-L37), [hosted.js](src/hosted.js#L22-L31), [scheduler.py](gateway/scheduler.py#L154-L168)

## Ephemeral Run Artifacts: Memory Only, Prompt Stripped

Run state — the queue, the active-run map, the job bodies, and the model's answers — lives exclusively in Python process memory (`self.jobs: dict`). When a run succeeds, the gateway performs two deliberate erasures before anything else happens. First, at request time the payload is forced to `include_prompt = False`, so the model server never returns the constructed prompt. Second, when the response arrives, `res.pop("prompt", None)` strips it anyway — a belt-and-suspenders guarantee that the raw prompt text cannot flow into the client response, the learnings log, or anything downstream.

Sources: [scheduler.py](gateway/scheduler.py#L56), [app.py](gateway/app.py#L273-L276), [scheduler.py](gateway/scheduler.py#L187-L189)

Failure paths are minimized too. A run that times out in queue, fails on the GPU machine, or is cancelled is **refunded** — the allowance counters are decremented and the user is told the run "was not counted." Crucially, failed runs are never written to the learnings log; only successful GPU work produces a research record. The client sees a short error message (truncated to 300 characters), and the job record is then deleted by the sweeper within 15 minutes.

Sources: [scheduler.py](gateway/scheduler.py#L164), [scheduler.py](gateway/scheduler.py#L208-L223), [scheduler.py](gateway/scheduler.py#L193-L197)

> [!TIP]
> The pairing of refund + no-log on failure is a subtle privacy win: an attacker probing the system (or a user entering something they regret) leaves no research-log residue, and quota counters are restored — so failed attempts are invisible in *both* the operational and analytical planes.

## The Anonymous Learnings Log

The learnings log is the only place run *content* is persisted, and it is engineered so the question "who asked this?" is unanswerable by construction. Each row records: the UTC **day** (not the time — a deliberate granularity choice that prevents correlating a log entry with a specific queue slot), the dataset and cell index, the perturbation fields, sampling parameters, the model's answer (`text`, `up`, `down`, `truncated`), and how long the backend took. The module docstring is explicit: *"Nothing here says who asked: no account, no device, no network address."*

Sources: [learn.py](gateway/learn.py#L1-L2), [learn.py](gateway/learn.py#L15-L22)

```mermaid
flowchart TD
    J["Job in memory<br/>owner=hid · did · ip digests"] -->|"success + GATEWAY_LEARN=1"| W["learn.record()<br/>keeps: day, dataset, cell_idx,<br/>perturbation, sampling, answer, seconds<br/>drops: owner, did, ip, timestamps"]
    W --> F[("learnings/YYYY-MM-DD.jsonl<br/>dir 0o700 · file 0o600")]
    J -->|"failure / cancel / timeout"| R["refund allowance<br/>error to client —<br/>never logged"]
    R --> X["job deleted by sweep<br/>within 15 min"]
    J -->|"success"| S["result in job.result<br/>fetchable ≤ 15 min"]
    S --> X
```

The log doubles as the honest boundary of the privacy promise. Because entries carry no identifier, the operator *cannot* find or delete one person's entries on request — the public privacy page says so directly and adds the practical instruction: *"Do not type anything personal into a treatment field."* This is worth internalizing as a design lesson: full anonymization trades the GDPR-style right-to-erasure for a stronger guarantee that no erasure is ever needed because nothing is attributable. The feature can be disabled entirely with `GATEWAY_LEARN=0`.

Sources: [privacy/index.html](privacy/index.html#L52-L53), [config.py](gateway/config.py#L41), [config.py](gateway/config.py#L60)

## Client-Side Minimization

The browser side holds almost nothing, and what it holds is designed to be non-identifying. The device id is 16 random bytes from `crypto.getRandomValues` (with a `Math.random` fallback), stored in `localStorage` under `cellgemma.device` — the source comments state plainly: *"It is not a fingerprint."* It exists solely so the server can apply a second, soft free-run limit per browser, and since it can be cleared by the user, the limit is explicitly soft. It is scrambled server-side on every request anyway.

Sources: [hosted.js](src/hosted.js#L6-L20), [privacy/index.html](privacy/index.html#L46)

The session lives in `sessionStorage` — it dies when the tab closes — and contains only the signed token and its expiry timestamp: *"Nothing about the person is kept in the browser."* On any 401 response, the client clears the in-memory token and the stored session immediately. The client also honors the prompt-erasure contract from the other direction: `predict()` destructures away `include_prompt` before sending, with the comment *"the gateway never returns the prompt."*

| Browser storage | Key | Contents | Lifetime |
|---|---|---|---|
| `localStorage` | `cellgemma.device` | Random 16-byte hex id (not a fingerprint) | Until the user clears it |
| `sessionStorage` | `cellgemma.session` | Signed session token + expiry only | Until the tab closes |
| — | — | No profile data, no run history, no results | — |

Sources: [hosted.js](src/hosted.js#L22-L31), [hosted.js](src/hosted.js#L57), [hosted.js](src/hosted.js#L108-L109)

Minimization also extends to **disclosure placement**: a short privacy summary (`PRIVACY_SHORT`) is rendered directly inside the sign-in card and the mode-chooser card, so the user consents with the facts on screen, alongside a link to the full `/privacy/` page and an always-visible alternative — *"Rather not sign in? Self-host it from GitHub."*

Sources: [gate.js](src/gate.js#L21), [gate.js](src/gate.js#L42-L43), [gate.js](src/gate.js#L69)

## Transport and Browser-Level Controls

Privacy controls continue at the HTTP and deployment layers. Every gateway response is stamped with `Cache-Control: no-store` (so tokens and results are never cached by browsers or intermediaries), `X-Content-Type-Options: nosniff`, and `Referrer-Policy: no-referrer` (so the OpenCell URLs are never leaked to third parties via the Referer header). Request bodies are capped at 16,000 bytes, and the FastAPI docs/OpenAPI endpoints are disabled (`docs_url=None`), shrinking the introspectable surface. File uploads of any kind do not exist.

Sources: [app.py](gateway/app.py#L143-L165), [app.py](gateway/app.py#L40), [app.py](gateway/app.py#L111)

The nginx layer reinforces this in `security-headers.conf`: a strict CSP whose only third-party script allowance is Google's sign-in client (matching the privacy page's disclosure that *"the sign-in script is loaded from Google, so Google sees that you opened this page"*), a `Permissions-Policy` that hard-disables camera, microphone, and geolocation, and one-year HSTS. The only external network egress the browser makes beyond Google's script is whatever the user explicitly configures in Connect mode — and in that mode, runs go only to the user's own server.

| Control | Value | Privacy effect |
|---|---|---|
| `Cache-Control` | `no-store` | No API response/token persistence in caches |
| `Referrer-Policy` | `no-referrer` (API) / `strict-origin-when-cross-origin` (site) | No cross-site URL leakage |
| `Permissions-Policy` | `camera=(), microphone=(), geolocation=()` | Sensor access structurally blocked |
| CSP `script-src` | `'self'` + Google GSI client | Google sign-in is the only third-party code |
| Request body cap | 16,000 bytes | Bounds submitted content |

Sources: [app.py](gateway/app.py#L162-L164), [security-headers.conf](deploy/docker/security-headers.conf#L3-L7), [privacy/index.html](privacy/index.html#L40)

## The Honest Trade-Offs

This architecture makes three trade-offs worth understanding as an integrator. **First**, the irreversibility of `scramble` means the operator cannot honor per-person deletion requests for usage rows or log entries — mitigated by the fact that nothing person-linked exists to delete. **Second**, deterministic digests mean the same Google account always produces the same `hid`, so the usage database is a pseudonymous activity profile (a run counter) rather than an anonymous one; the 3-day IP prune and the counter-only schema are what keep that profile shallow. **Third**, the 15-minute result window means results are unrecoverable by design — "download what you need before you close the tab" — which is simultaneously the strongest possible data-retention policy and a UX constraint users must be warned about.

Sources: [auth.py](gateway/auth.py#L31-L33), [store.py](gateway/store.py#L69-L73), [privacy/index.html](privacy/index.html#L32), [privacy/index.html](privacy/index.html#L50)

Finally, the escape hatch is architectural: the entire stack is open source, and self-hosting removes the hosted service from the data path entirely — *"your runs go only to the server you connect. They do not pass through ours, and nothing is logged by us."* The gate's third option ("Self host it") and the Connect screen's bring-your-own-server path make this a first-class choice rather than an afterthought, which is the ultimate data-minimization control: the user can route around the collector altogether.

Sources: [privacy/index.html](privacy/index.html#L58-L59), [gate.js](src/gate.js#L43), [gate.js](src/gate.js#L66-L67)

```mermaid
flowchart TD
    subgraph Hosted["Hosted path — minimized by construction"]
        G["gate: sign in"] --> A["scramble all ids"] --> Q["queue + run<br/>(memory only, 15 min)"] --> L["anonymous learnings<br/>(day only, no ids)"]
    end
    subgraph Own["Bring-your-own / self-hosted path"]
        C["Connect screen"] --> S["your server<br/>no gateway, no log by us"]
    end
    G -.->|"opt out of hosted"| C
```

## Where to Go Next

To go deeper on the mechanisms referenced here: [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens) covers the token verification and stateless session machinery; [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits) explains the three-counter allowance model these scrambled ids feed; [Anonymous Learnings Log](22-anonymous-learnings-log) details the research log format end-to-end; and [Hosted Mode & Session Gate](13-hosted-mode-and-session-gate) covers the client gate that renders the privacy disclosure. For operator-facing controls, see [Configuration Reference](26-configuration-reference) for `GATEWAY_LEARN`, `GATEWAY_SESSION_HOURS`, and `result_keep`, and [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment) for how `security-headers.conf` is wired into nginx.