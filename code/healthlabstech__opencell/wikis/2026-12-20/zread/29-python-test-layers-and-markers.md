

This page documents the two Python test suites in the repository — the model server suite under `server/tests/` and the hosted gateway suite under `gateway/tests/` — and the marker contract that stratifies them by cost and external dependency. The central design decision is an asymmetry: the **server suite is environment-stratified** (three commands, two markers, one env var), while the **gateway suite is hermetic** (one command, zero markers, all externals faked in-process). Understanding this split tells you exactly which tests you can run on a laptop without a GPU, an internet connection, or Google credentials.

## Two Suites, One Bootstrap Pattern

Both suites live beside their production code and use the same two-line bootstrap in `conftest.py`: insert the package root into `sys.path` so modules are imported as top-level names (`import core`, `import server`, `import auth`), with no packaging or `pip install -e .` step required. There is no `pytest.ini`, `pyproject.toml`, or `setup.cfg` anywhere in the repository — the entire pytest configuration is the conftest files themselves. The server conftest adds one more line: `os.environ.setdefault("CELLGEMMA_SKIP_LOAD", "1")`, which is the switch that makes the whole offline strategy possible (mechanism detailed below).

Sources: [conftest.py](server/tests/conftest.py#L1-L11), [conftest.py](gateway/tests/conftest.py#L1-L5)

| Suite | Files | External dependency at default | Invocation |
| --- | --- | --- | --- |
| `server/tests/` | 5 test modules, 2 helpers | None (stand-in model, no GPU) | `python -m pytest -m "not live and not network"` |
| `gateway/tests/` | 1 test module, 1 helper | None (fake Google, fake backends) | `python -m pytest tests -q` |

Sources: [README.md](server/README.md#L26-L29), [README.md](gateway/README.md#L55-L62)

## The Marker System: Registered in Code, Not Config

The server suite defines exactly two custom markers, registered dynamically inside `pytest_configure` rather than in an ini file — a zero-config pattern that keeps the marker vocabulary adjacent to the tests that use it. The markers are self-documenting in their registration strings: `live` "needs the running CellGemma API (set CELLGEMMA_URL)" and `network` "needs internet access to public data sources."

Sources: [conftest.py](server/tests/conftest.py#L8-L11)

Because custom markers are inert without a selector, the entire layer system is exercised through `-m` expressions documented in `server/README.md`. The default invocation inverts the selection — `not live and not network` — so the cheap, deterministic majority runs by default and expensive tests must be explicitly requested:

| Command | Selects | Requires |
| --- | --- | --- |
| `python -m pytest -m "not live and not network"` | Logic + API layers with a stand-in model | Python deps only |
| `python -m pytest -m network` | Public data source checks (CELLxGENE, Hugging Face, Tahoe-100M) | Internet |
| `CELLGEMMA_URL=http://localhost:8811 python -m pytest -m live` | Real-model integration on the GPU server | Loaded server at `CELLGEMMA_URL` |

Sources: [README.md](server/README.md#L26-L29)

```mermaid
flowchart TD
    P["python -m pytest -m ..."] --> S{"selector"}
    S -->|"not live and not network"| L1["Layer 1: pure logic<br/>test_core.py · parsers in test_sources.py"]
    S -->|"not live and not network"| L2["Layer 2: API over stand-in model<br/>test_api.py · test_guard.py · test_share_routes.py"]
    S -->|"network"| L3["Layer 3: real public data<br/>test_sources.py (one test)"]
    S -->|"live"| L4["Layer 4: real GPU model<br/>test_live.py, 274 lines"]
    L4 --> G{"CELLGEMMA_URL set?"}
    G -->|"no"| K["skipif → skipped, not failed"]
    G -->|"yes"| R["real predictions via module-scoped fixtures"]
```

The flowchart shows the full selection surface: layers 1–2 run together by default, layers 3–4 are opt-in, and layer 4 carries a second safety gate.

Sources: [conftest.py](server/tests/conftest.py#L8-L11), [README.md](server/README.md#L26-L29)

### The Double Gate on `live`

`test_live.py` applies its marker at module level with `pytestmark = [pytest.mark.live, pytest.mark.skipif(not URL, reason="set CELLGEMMA_URL to run against the real server")]`. This is a deliberate two-factor gate: `-m live` selects the tests, but the `skipif` condition means that running the live suite without `CELLGEMMA_URL` set produces skips rather than a wall of connection errors. The marker answers "which tests am I asking for"; the `skipif` answers "does the environment actually support them."

Sources: [test_live.py](server/tests/test_live.py#L17-L18)

> [!TIP]
> The `live` module pairs its double gate with **module-scoped fixtures** (`http`, `panobinostat`, `myc`) that make one expensive GPU prediction per fixture and share the result across a dozen assertion tests. Selection cost is paid once; verification cost is amortized — the structural trick that keeps a 274-line integration suite tolerable on real hardware.

Sources: [test_live.py](server/tests/test_live.py#L24-L41)

## Layer 1: Pure Logic — No Torch, No Server

The innermost layer tests `core.py` (prompt building, gene ranking, rank overlap) and the parsing half of `sources.py` with nothing but NumPy. `test_core.py` imports only `numpy` and `core`, asserting exact prompt template behavior: section ordering, verbatim model-card preamble, `top_genes` ranking/tie-stability, and `PromptError` on length mismatch. On the sources side, every parser (`parse_model`, `parse_tahoe`, `parse_cellxgene`, `parse_gene`, `trim_summary`) is tested against hand-built dictionaries, including tolerant degradation (`parse_model({})`) and security-adjacent rejections (an alias-only symbol like "P53" must not resolve to TP53).

Sources: [test_core.py](server/tests/test_core.py#L1-L8), [test_sources.py](server/tests/test_sources.py#L8-L43), [test_sources.py](server/tests/test_sources.py#L106-L124)

The cache logic demonstrates the suite's most reusable pattern: **injected time and fetch**. Instead of monkeypatching global clocks, `sources._get` and `sources.gene_card` accept `now=` and `fetch=` parameters, so tests simulate TTL expiry, outage fallback to stale data, and negative-result memoization by passing plain functions. The only autouse fixture in the module is `clean_cache`, which clears the module-level caches around each test.

Sources: [test_sources.py](server/tests/test_sources.py#L45-L83), [test_sources.py](server/tests/test_sources.py#L142-L166)

## Layer 2: API Tests Over a Stand-In Model

This layer exercises every FastAPI route and error path in seconds by replacing the model, not the server. The mechanism has two halves.

**Half one — skip the load.** The conftest sets `CELLGEMMA_SKIP_LOAD=1` before `server` is imported; the app's lifespan hook reads it and never spawns the background `load_all` thread, so no Hugging Face download, no GPU, no `transformers` model instantiation ever happens at import time.

Sources: [conftest.py](server/tests/conftest.py#L4-L5), [server.py](server/server.py#L64-L68)

**Half two — patch the state.** `test_api.py` defines `FakeTok`, `FakeModel` (which can be toggled to raise a simulated "cuda oom"), and a constant `fake_decoder`, then the `client` fixture snapshots `server.STATE`, overwrites it with fakes plus synthetic control cells and knowledge-graph entries, yields a `TestClient`, and restores the original state in teardown. Because `STATE` is a plain module-level dict, substitution is a dictionary update — no mocking framework, no `patch` decorators, deterministic save/restore.

Sources: [test_api.py](server/tests/test_api.py#L15-L48), [test_api.py](server/tests/test_api.py#L50-L65)

```mermaid
flowchart LR
    subgraph boot["conftest.py — import time"]
        E["CELLGEMMA_SKIP_LOAD=1"]
    end
    subgraph prod["server.py"]
        LS["lifespan: skips load_all thread"]
        ST["STATE dict (tok, model, controls, kg, decoders)"]
    end
    subgraph test["test_api.py"]
        FK["FakeTok · FakeModel · fake_decoder"]
        FX["client fixture: snapshot → patch → yield → restore"]
    end
    E --> LS
    FX -->|"dict.update()"| ST
    FK --> FX
```

Sources: [conftest.py](server/tests/conftest.py#L4-L5), [server.py](server/server.py#L64-L68), [test_api.py](server/tests/test_api.py#L50-L65)

The layer degrades gracefully across dependency boundaries using `pytest.importorskip`: `test_share_routes.py` needs only `fastapi` and `httpx` and runs entirely without a model (sharing to a `tmp_path`-backed `CELLGEMMA_SHARE_DIR`), while `test_api.py` and `test_guard.py` additionally skip if `torch` is absent. `test_guard.py` then demonstrates cross-module fixture reuse by importing `DRUG`, `client`, and `post` directly from `test_api` — the stand-in model fixture serves both modules without duplication.

Sources: [test_share_routes.py](server/tests/test_share_routes.py#L1-L19), [test_api.py](server/tests/test_api.py#L5), [test_guard.py](server/tests/test_guard.py#L9-L13)

## Layer 3: `network` — Real Public Data, One Test

Exactly one test carries the `network` marker: `test_real_sources_respond` in `test_sources.py`, which calls `sources.all_sources()` against the live Hugging Face model page, Tahoe-100M, and CELLxGENE and asserts reality-shaped invariants (downloads > 0, cells > 90 million, human cells > 100 million). Every other test in the module that touches fetching does so through monkeypatched `fetch_json` — the network layer is quarantined to a single, explicit, opt-in unit.

Sources: [test_sources.py](server/tests/test_sources.py#L86-L97), [test_sources.py](server/tests/test_sources.py#L52-L65)

## Layer 4: `live` — Properties a Working Model Must Have

`test_live.py` is honest about its epistemic status in its docstring: *"Nothing here is mocked. These tests check properties a working model must have; they do not claim the biology is right."* The suite verifies structural and physical invariants over the real GPU server: prompt tokens in the 3,000–16,000 range, ranked gene lists sorted by finite LFC, the `truncated` flag agreeing with `stopped_on_end_token`, seed determinism via `core.rank_overlap` (same seed ≥ 0.9 overlap, different seed ≥ 0.3), knowledge-graph sentence blocks appearing verbatim after `Gene knockdown:`, refusal of datasets without shipped control cells, a two-thread concurrent load test, and `/health` counter movement.

Sources: [test_live.py](server/tests/test_live.py#L1-L7), [test_live.py](server/tests/test_live.py#L116-L151), [test_live.py](server/tests/test_live.py#L189-L198), [test_live.py](server/tests/test_live.py#L260-L267)

Biological hypotheses get a different treatment from mechanical invariants: the HDAC-similarity test (panobinostat should resemble vorinostat more than imatinib) is marked `@pytest.mark.xfail(strict=False)` with the observed overlap numbers and a written justification in the reason — tracked as a finding, not enforced as a gate. This separates "the plumbing works" (asserts) from "the science behaves" (xfail), a distinction worth copying in any ML system's integration suite.

Sources: [test_live.py](server/tests/test_live.py#L202-L213)

> [!TIP]
> The `live` layer also re-verifies refusal paths against the real server (`test_bad_requests_are_refused_with_a_reason` runs the same 422/404 matrix the stand-in tests check). Fakes prove *your* validation runs; the live layer proves it runs *in front of the real model* — the two layers intentionally overlap on error semantics.

Sources: [test_live.py](server/tests/test_live.py#L235-L248)

## The Gateway Suite: One Command, Everything Fake

The gateway suite uses no markers at all because it needs none: `helpers.py` fabricates every external system in-process. A test RSA keypair is generated at import time and packaged as a JWK served by `google_transport()` — an `httpx.MockTransport` standing in for Google's JWKS endpoint. The `id_token()` function mints real RS256 JWTs with per-call knobs (`aud`, `iss`, `exp_in`, `email_verified`, `kid`, `pem`, `alg`) that map one-to-one onto the forgery classes the gateway must reject.

Sources: [helpers.py](gateway/tests/helpers.py#L1-L31)

On the backend side, `make_backend()` builds a small FastAPI app mirroring the real server's routes (`/health`, `/predict`, `/datasets`, `/genes`, `/gene/{symbol}`, `/sources`) around a controllable `Backend` state object — adjustable `delay`, `status`, and `healthy` flags drive queue, failover, and timeout scenarios deterministically.

Sources: [helpers.py](gateway/tests/helpers.py#L33-L92)

The wiring is the noteworthy part: the `Rig` class routes multiple fake backends by URL host through a custom `httpx.AsyncBaseTransport` that dispatches to each backend's `ASGITransport`, then passes both HTTP clients into `create_app(self.s, http=..., google_http=...)` — **dependency injection, not monkeypatching**. The seams are production code, so tests never reach into module globals. `login()` mints a session via a real `/auth/google` round-trip, and `wait()` polls run status to a deadline.

Sources: [test_gateway.py](gateway/tests/test_gateway.py#L20-L68), [test_gateway.py](gateway/tests/test_gateway.py#L20-L40)

Its 511-line test module covers the security and fairness matrix the gateway README promises: six parametrized Google-token forgery classes, the classic HS256 algorithm-confusion attack (skipped with an explanatory reason if the PyJWT build refuses to mint it), unsigned `alg=none` tokens, sign-in rate limiting (20×401 then 429), per-account/device/address quotas, queue order, failover, refunds, run-read authorization, CORS, and — per the README — that the usage database and learnings log hold nothing identifying a person.

Sources: [test_gateway.py](gateway/tests/test_gateway.py#L83-L131), [README.md](gateway/README.md#L55-L69)

## Command Reference

| Goal | Where | Command |
| --- | --- | --- |
| Full offline verification | `server/` | `python -m pytest -m "not live and not network"` |
| Public data source sanity | `server/` | `python -m pytest -m network` |
| Real-model integration | `server/` (GPU host) | `CELLGEMMA_URL=http://localhost:8811 python -m pytest -m live` |
| Single live module, verbose | `server/` | `CELLGEMMA_URL=... python -m pytest tests/test_live.py -m live -v` |
| Gateway, everything | `gateway/` | `pip install -r requirements.txt && python -m pytest tests -q` |

Sources: [README.md](server/README.md#L26-L29), [test_live.py](server/tests/test_live.py#L3), [README.md](gateway/README.md#L55-L60)

## Where This Fits

The layers documented here are the verification counterpart to the runtime systems covered elsewhere in this catalog: the stand-in model mirrors the real loading path described in [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving), `test_guard.py` pins the behaviors of [Access Guard & Rate Limits](17-access-guard-and-rate-limits), and the gateway `Rig` exercises the machinery behind [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens) and [FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover). For the JavaScript half of the test strategy — Playwright e2e and Node unit tests — continue to [Browser & Unit Test Suite](28-browser-and-unit-test-suite).