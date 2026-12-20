

The hosted gateway must answer one question before every run: *who is this visitor, and can they be trusted with a GPU slot?* This page documents the gateway's identity layer — how a Google ID token presented by the browser is verified server-side, how it is reduced to an unrecognizable `hid` identifier, and how a short-lived, stateless session token is minted and later checked on every authenticated request. The design goal is stated in the module docstring itself: **verify identity strongly, then retain almost nothing** — "We keep nothing about a person except a scrambled id" [auth.py](gateway/auth.py#L1-L2). Everything here concerns the hosted gateway (`gateway/`); self-hosted and BYO-key modes bypass this layer entirely — see [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing) and [Hosted Mode & Session Gate](13-hosted-mode-and-session-gate).

## The Two-Token Architecture

The system deliberately separates **authentication** from **session** into two independent tokens with different lifetimes, issuers, and validation strategies. The browser first obtains a Google ID token via Google Identity Services (GIS), which the gateway validates against Google's published RSA keys and immediately discards. In exchange, the gateway issues its own compact HMAC-signed session token that requires no Google contact ever again until expiry.

```mermaid
sequenceDiagram
    participant B as Browser (gate.js)
    participant G as Google (GIS + JWKS)
    participant GW as Gateway (app.py)
    B->>G: load accounts.google.com/gsi/client
    G-->>B: GIS library
    B->>GW: GET /config (public)
    GW-->>B: { auth: true, google_client_id, free_runs }
    B->>G: google.accounts.id.initialize + renderButton
    G-->>B: popup → ID token (credential)
    B->>GW: POST /auth/google { credential, device }
    GW->>G: GET googleapis.com/oauth2/v3/certs (cached ≤1h)
    G-->>GW: RSA JWKs
    GW->>GW: verify(credential) → sub → scramble → hid
    GW-->>B: { token "body.sig", expires, runs_left }
    Note over B: token stored in sessionStorage,<br/>device id in localStorage
    B->>GW: GET /me, POST /runs …<br/>Authorization: Bearer token<br/>X-Device-Id: device
    GW->>GW: sessions.check(token) → hid (HMAC, no storage)
```

Both verifiers are constructed once in the application lifespan and reused across requests [app.py](gateway/app.py#L93-L109). The token formats differ fundamentally:

| Property | Google ID token (`credential`) | Gateway session token (`token`) |
| --- | --- | --- |
| Issuer | Google (`iss: accounts.google.com`) | The gateway itself |
| Format | Full JWT (RS256, header.payload.signature) | `body.signature` (base64url JSON + HMAC-SHA256) |
| Lifetime | ~1 hour | `GATEWAY_SESSION_HOURS` (default 12 h) |
| Server storage | None | None — stateless, verified by signature |
| Validation cost | JWKS fetch + RSA signature check | One HMAC digest + constant-time compare |
| Lifespan in code | Discarded immediately after `verify()` | Lives in browser sessionStorage until expiry |
| Payload exposed | `sub`, `email`, `name` (Google's claims) | Only `h` (32-char scrambled id) and `exp` [auth.py](gateway/auth.py#L45-L48) |

This split means Google is a **bootstrap dependency only**: after sign-in, a 12-hour session survives JWKS outages, and the gateway makes at most one Google cert fetch per hour no matter how many visitors sign in.

Sources: [auth.py](gateway/auth.py#L40-L60), [auth.py](gateway/auth.py#L63-L113), [app.py](gateway/app.py#L93-L109)

## Verifying the Google ID Token

`GoogleVerifier.verify()` implements the full OIDC identity-token checklist with zero configuration beyond the OAuth web client id — which, unlike a client secret, is public by design [config.py](gateway/config.py#L26-L27). The verification sequence is: read the `kid` from the *unverified* header (safe, since the signature is still checked against the key that `kid` selects), locate the matching RSA key in the JWKS cache, then let PyJWT enforce algorithm, audience, expiry, and required claims [auth.py](gateway/auth.py#L79-L102).

| Check | Enforcement | Failure message (safe to display) |
| --- | --- | --- |
| Signing key | RS256 against Google's published JWKs; unknown `kid` triggers forced refresh | "That sign-in was not valid." |
| Audience | `aud` must equal `GATEWAY_GOOGLE_CLIENT_ID` | "That sign-in was not valid." |
| Issuer | `iss` ∈ {`https://accounts.google.com`, `accounts.google.com`} [auth.py](gateway/auth.py#L11-L12) | "That sign-in was not valid." |
| Required claims | `exp`, `iat`, `iss`, `aud`, `sub` all mandatory; 10 s clock leeway | "That sign-in was not valid." |
| Expiry | PyJWT `ExpiredSignatureError` caught distinctly | "That sign-in expired. Try again." |
| Email verification | `email_verified is True` explicitly required | "Use a Google account with a verified email address." |
| Credential shape | String, length 20–4096, before any crypto runs | "That sign-in was not valid." |
| Setup | `client_id` empty → immediate refusal | "Sign-in is not set up on this server." |

The JWKS cache has two-tier throttling: keys are considered fresh for one hour, and even a forced refresh is suppressed if a fetch happened within the last 60 seconds — the inline comment states the intent plainly: "never hammer Google" [auth.py](gateway/auth.py#L70-L77). On success, `verify()` returns exactly one value: the `sub` claim, Google's stable per-account identifier — the email and name present in the token are never read into any variable beyond PyJWT's decode [auth.py](gateway/auth.py#L104-L113).

Sources: [auth.py](gateway/auth.py#L63-L113), [config.py](gateway/config.py#L26-L27)

## Session Token Anatomy

The `Sessions` class mints tokens as `base64url(payload) + "." + base64url(HMAC-SHA256(payload, key))`, where the key is `GATEWAY_SECRET + ":session"` and the payload is minimal JSON: `{"h": hid, "exp": epoch}`. Three properties make this safe despite carrying no server-side state:

- **Unforgeable**: the HMAC key derives from the gateway secret; a token signed under a different secret fails the digest comparison (tested directly with `auth.Sessions("z"*40)` in the test suite) [test_gateway.py](gateway/tests/test_gateway.py#L139-L150).
- **Constant-time verification**: signature comparison uses `hmac.compare_digest`, preventing timing oracles; malformed tokens (missing `.`, wrong segment count, garbage payload) each raise a distinct plain-language `AuthError` [auth.py](gateway/auth.py#L50-L60).
- **Self-expiring**: `check()` validates `exp` against the injected clock and additionally requires `hid` to be exactly 32 hex characters — a structural invariant that makes scrambled ids self-describing to the validator [auth.py](gateway/auth.py#L55-L60).

Because sessions are pure signatures, **there is no session table to purge and no logout revocation server-side** — signing out is a client-side act. The operational consequence is documented in the config loader: if `GATEWAY_SECRET` is missing or shorter than 32 characters, the gateway generates a random one and warns that "Sessions end when the gateway restarts and usage counts are not comparable across restarts" [config.py](gateway/config.py#L44-L48).

> [!TIP]
> The clock is dependency-injected everywhere (`Sessions(secret, hours, clock)`, `GoogleVerifier(..., clock=clock)`), so tests can advance time deterministically — the expiry test issues a token, moves a fake clock forward 3601 s, and observes the rejection without sleeping [test_gateway.py](gateway/tests/test_gateway.py#L152-L157). Reuse this pattern when extending token logic.

Sources: [auth.py](gateway/auth.py#L40-L60), [config.py](gateway/config.py#L44-L48)

## Identity Scrambling: From `sub` to `hid`

Every durable reference to a person passes through `scramble()`, a one-way keyed hash: `HMAC-SHA256(secret, "{kind}:{value}")[:32]`. Its docstring defines the contract — "The same input gives the same output on this gateway, and nothing can be read back from it" [auth.py](gateway/auth.py#L24-L26). The same primitive, namespaced by `kind`, produces all three identifiers the gateway ever works with:

```mermaid
flowchart LR
    A["Google sub<br/>(1234567890)"] -->|"scramble(secret, 'id', sub)"| H["hid — 32 hex chars"]
    B["Browser device id<br/>(localStorage)"] -->|"scramble(secret, 'device', d)"| D["did — 32 hex chars"]
    C["Visitor network /64"] -->|"scramble(secret, 'ip', net)"| I["scrambled ip"]
    H --> S[("SQLite: users table<br/>hid → runs count")]
    D --> S2[("devices table<br/>did → runs count")]
    I --> S3[("ips table<br/>(day, ip) → runs")]
```

The mapping `sub → hid` happens once, inside `POST /auth/google`, immediately after verification [app.py](gateway/app.py#L177-L190). The device id arrives on every request via the `X-Device-Id` header, is shape-validated against `DEVICE_RE` (`^[A-Za-z0-9_-]{16,64}$`) [auth.py](gateway/auth.py#L13-L13), then scrambled by `need_device` before any code downstream sees it [app.py](gateway/app.py#L129-L133). The persistent store holds only these digests and integer counters — no name, no email, no raw address, no run content [store.py](gateway/store.py#L1-L27). (What those counters *do* once populated is quota territory — see [Usage Quotas & Network Limits](20-usage-quotas-and-network-limits).)

Sources: [auth.py](gateway/auth.py#L13-L26), [app.py](gateway/app.py#L129-L133), [store.py](gateway/store.py#L1-L27)

## The Frontend Credential Flow

The browser side is split between a pure view/state machine and a thin HTTP client. `gate.js` lazily loads Google's GIS script exactly once — caching the promise so repeated renders never double-inject the tag — then calls `google.accounts.id.initialize` with the client id discovered from the public `/config` endpoint, in `popup` mode with `itp_support` enabled [gate.js](src/gate.js#L8-L21). The GIS callback receives the credential and forwards it straight into the hosted client's `signIn()`; the gate itself "never decides anything" — it draws and calls back [gate.js](src/gate.js#L47-L77).

`hosted.js` owns token custody, and its storage choices are precise:

| Item | Storage key | Storage area | Lifetime | Rationale |
| --- | --- | --- | --- | --- |
| Session token + expiry | `cellgemma.session` | `sessionStorage` | Until tab closes | "The sign-in lives in sessionStorage: it ends when the tab closes. Nothing about the person is kept in the browser" [hosted.js](src/hosted.js#L19-L24) |
| Device id | `cellgemma.device` | `localStorage` | Persistent | Per-device run counting; explicitly "not a fingerprint" — 16 random bytes via `crypto.getRandomValues` [hosted.js](src/hosted.js#L7-L17) |

On load, `loadSession` rejects any stored session whose `expires` is within a 30-second safety margin of now [hosted.js](src/hosted.js#L19-L24). On every API call, the client attaches `Authorization: Bearer <token>` and `X-Device-Id: <device>` headers; a `401` response is classified as kind `"auth"` and immediately wipes both the in-memory token and the stored session, then fires `onChange` so the UI can fall back to the sign-in step [hosted.js](src/hosted.js#L29-L51). The e2e suite pins this contract down: after sign-out, `sessionStorage.getItem("cellgemma.session")` must be `null`, and a full storage audit must find *only* `cellgemma.device` in localStorage and `cellgemma.session` + mode in sessionStorage [gate.spec.js](tests/e2e/gate.spec.js#L131-L141).

Sources: [gate.js](src/gate.js#L8-L21), [hosted.js](src/hosted.js#L7-L51), [gate.spec.js](tests/e2e/gate.spec.js#L131-L141)

## Wire Protocol

The complete request/response surface of the identity layer is small enough to tabulate:

| Endpoint / header | Direction | Contract |
| --- | --- | --- |
| `GET /config` | public | `{ auth, google_client_id, free_runs, device_runs, notice }`; `auth: false` tells the frontend to hide hosted mode entirely [app.py](gateway/app.py#L168-L170) |
| `POST /auth/google` | public | Body `{ credential ≤ 4000 chars, device ≤ 64 chars }`; rate-limited to 20/min per network; returns `{ token, expires, runs_left, free_runs }` [app.py](gateway/app.py#L177-L190) |
| `Authorization: Bearer <token>` | browser → gateway | Parsed by `need_user`; `AuthError` becomes `401` with `WWW-Authenticate: Bearer` and the plain-language reason [app.py](gateway/app.py#L122-L127) |
| `X-Device-Id: <device>` | browser → gateway | Regex-validated then scrambled by `need_device`; missing/short id → `400` "This browser did not send a device id" [app.py](gateway/app.py#L129-L133) |
| — | gateway → GPU backend | The visitor's session token is **never** proxied; backends authenticate with `GATEWAY_BACKEND_KEY` instead (asserted by test: `set(seen_auth) == {"Bearer backend-secret"}`) [test_gateway.py](gateway/tests/test_gateway.py#L182-L188) |

The `device` claim is bound at sign-in time (it is scrambled into `did` for the returned `runs_left` figure) and re-supplied on each subsequent request, so account-level and device-level views stay consistent across tabs. CORS is strict: browsers receive cross-origin response headers only when their `Origin` exactly matches an entry in `GATEWAY_ORIGINS`, and the preflight allowlist is precisely `authorization, content-type, x-device-id` — the minimum needed for this protocol [app.py](gateway/app.py#L143-L151).

Sources: [app.py](gateway/app.py#L122-L190), [test_gateway.py](gateway/tests/test_gateway.py#L182-L188)

## Security Hardening Matrix

Every rejection path in this layer has a matching test that reproduces the attack. This is a verifiable claim — the parametrized bad-token test enumerates the six canonical JWT failure modes, and dedicated tests go further, reconstructing two classic JWT exploits by hand:

| Attack | Defense in code | Test evidence |
| --- | --- | --- |
| Wrong audience / issuer / expired / unverified email / unknown `kid` / foreign key | PyJWT claim requirements + explicit issuer set + `email_verified` gate | Parametrized: all six return `401` and the response contains no `token` [test_gateway.py](gateway/tests/test_gateway.py#L96-L105) |
| Algorithm confusion (HS256 with the RSA public key as HMAC secret) | `algorithms=["RS256"]` pins the family | Forged token built and rejected: `401` [test_gateway.py](gateway/tests/test_gateway.py#L107-L115) |
| Unsigned token (`alg=none`) | No-key decode impossible under RS256 pinning | Rejected: `401` [test_gateway.py](gateway/tests/test_gateway.py#L117-L120) |
| Garbage credentials (`""`, `"abc"`, `"a.b.c"`, 3000 × `"x"`) | Length/type pre-check before any crypto | All refused: `401` [test_gateway.py](gateway/tests/test_gateway.py#L122-L124) |
| Session forgery (truncated body, reversed signature, `"x.y"`, bare body, foreign-secret token) | Constant-time HMAC + structural `hid` check | All five variants `401` [test_gateway.py](gateway/tests/test_gateway.py#L139-L150) |
| Session stretching (stolen token reused past TTL) | `exp` checked against injected clock | `AuthError` after 3601 s [test_gateway.py](gateway/tests/test_gateway.py#L152-L157) |
| Credential stuffing / JWKS hammering | 20/min per network on `/auth/google`; 60 s JWKS refresh floor | 21st attempt returns `429` [test_gateway.py](gateway/tests/test_gateway.py#L129-L131) |
| Sign-in on a server with no OAuth setup | `503` when `google_client_id` empty; `/config` reports `auth: false` | Both asserted [test_gateway.py](gateway/tests/test_gateway.py#L133-L137) |
| Timing oracle on signatures | `hmac.compare_digest` in `check()` | Implied by forgery-test design [auth.py](gateway/auth.py#L50-L60) |

> [!TIP]
> The test rig generates real 2048-bit RSA keys and serves a mock JWKS endpoint via `httpx.MockTransport`, so `GoogleVerifier` exercises genuine signature verification in CI — never a stubbed verifier [helpers.py](gateway/tests/helpers.py#L1-L35). The `id_token()` helper lets each test mutate exactly one claim (aud, iss, exp, kid, email_verified…), which is why the failure matrix above is exhaustive rather than illustrative.

Sources: [test_gateway.py](gateway/tests/test_gateway.py#L96-L157), [helpers.py](gateway/tests/helpers.py#L1-L35)

## Configuration Reference

All identity-layer behavior is environment-configured (full matrix in [Configuration Reference](26-configuration-reference)); the three variables this page depends on:

| Variable | Default | Role in the identity layer |
| --- | --- | --- |
| `GATEWAY_GOOGLE_CLIENT_ID` | none (auth off) | The OAuth *web* client id — public, not a secret. Without it `/config` reports `auth: false` and `POST /auth/google` returns `503` [config.py](gateway/config.py#L26-L27) |
| `GATEWAY_SECRET` | random (with warning) | HMAC root for session signatures and all three `scramble` kinds; must be ≥ 32 chars, **stable across restarts** or sessions die and counters diverge [config.py](gateway/config.py#L44-L48) |
| `GATEWAY_SESSION_HOURS` | 12 | Session TTL baked into every issued token's `exp` [config.py](gateway/config.py#L38-L38) |

Bootstrap is two exports and one uvicorn call (single worker — the in-memory rate limiter and queue assume one process), fully scripted in the gateway README [gateway/README.md](gateway/README.md#L22-L34). Note the honest limitations section there too: the identity layer "does not stop a determined person with many Google accounts" — it makes abuse *slow and costly*, which is the correct engineering posture for a free-tier research service [gateway/README.md](gateway/README.md#L65-L67).

Sources: [config.py](gateway/config.py#L26-L48), [gateway/README.md](gateway/README.md#L22-L34)

## Where This Fits — and What Comes Next

The identity layer is the gateway's perimeter: `need_user` + `need_device` guard every authenticated route (`/me`, `/datasets`, `/genes`, `/runs`, …), and the `hid` they produce becomes the *key* for everything downstream — quota reservation, per-run ownership (`own_job` compares `job.owner != hid` before revealing a result), and the anonymous learnings log. The natural reading order continues through the Hosted Gateway track:

- **[Usage Quotas & Network Limits](20-usage-quotas-and-network-limits)** — how the `hid`/`did`/network counters from `store.py` enforce the free-run allowance atomically.
- **[FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover)** — where an authorized run goes once `need_user` clears it.
- **[Privacy & Data Minimization](23-privacy-and-data-minimization)** — the full data-retention picture behind the `scramble()` design.
- **[Browser & Unit Test Suite](28-browser-and-unit-test-suite)** — the e2e `gate.spec.js` harness used above.
