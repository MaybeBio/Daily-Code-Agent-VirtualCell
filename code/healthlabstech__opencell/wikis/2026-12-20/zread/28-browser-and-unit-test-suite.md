

OpenCell's frontend is framework-free JavaScript that talks to a GPU model server, a hosted gateway, and WebGL canvases — all of which are easy to fake badly. This page explains how the repository's JavaScript testing layer keeps that surface honest: a **Vitest unit suite** that runs in plain Node or jsdom, and a **Playwright browser suite** that drives the real built site with every network dependency replaced by in-process route mocks. By the end you will know how each layer is configured, how its mocks are built, and why certain assertions look the way they do. The Python-side tests (`server/tests/`, `gateway/tests/`) are deliberately out of scope here — they are covered in [Python Test Layers & Markers](29-python-test-layers-and-markers).

Sources: [package.json](/package.json#L9-L28), [vite.config.js](/vite.config.js#L14)

## The Two Runners at a Glance

The entire JS test layer is wired through three npm scripts. `npm test` runs the unit suite directly on source files — no build step, no browser. `npm run test:e2e` first compiles the site with Vite and then runs Playwright against the compiled output. `npm run test:all` chains both, giving CI a single entry point. The toolchain itself is minimal: Vitest 5, Playwright 1.65, jsdom 31, and the repository already requires Node ≥ 22.12 (`engines`), so no extra runtime setup is needed beyond `npm install`.

| Script | Command | What runs | Typical use |
|---|---|---|---|
| `test` | `vitest run` | 9 unit files in `tests/unit/` | Fast feedback while editing `src/` |
| `test:e2e` | `vite build && playwright test` | 8 spec files in `tests/e2e/` on Chromium | Verifying real built pages, layout, and flows |
| `test:all` | `vitest run && vite build && playwright test` | Both layers in order | Pre-push / CI gate |

Sources: [package.json](/package.json#L9-L28)

The unit suite's environment is fixed in `vite.config.js`: only `tests/unit/**/*.test.js` is included, the default environment is `node`, and the per-test timeout is 30 s. Files that need a DOM opt into jsdom individually with a `// @vitest-environment jsdom` pragma on line 1 — a deliberate default-deny so that accidental DOM dependence in pure-logic tests fails loudly rather than silently passing.

Sources: [vite.config.js](/vite.config.js#L14), [tests/unit/data.test.js](/tests/unit/data.test.js#L1-L2)

## Unit Suite: Dependency Injection over Network Stubs

The dominant pattern in `tests/unit/` is **constructor injection**: every client module (`src/api.js`, `src/connect.js`, `src/hosted.js`, `src/live.js`) accepts its collaborators — `fetchImpl`, a storage object, a DOM element — so tests never touch real `fetch`, `localStorage`, or the network. In `api.test.js` a tiny `reply()` factory builds fetch doubles that return shaped responses, and a table of assertions maps every HTTP outcome onto the `ApiError` taxonomy the UI relies on: network failure → `offline`, 503 → `loading`, 404 → `notfound`, 422 → `invalid`, 5xx → `server`, plus `timeout` and `cancelled` kinds. Fake timers (`vi.useFakeTimers`) drive the abort-signal timeout tests deterministically, including the assertion that predict requests get a longer timeout than health checks.

Sources: [tests/unit/api.test.js](/tests/unit/api.test.js#L4-L15), [tests/unit/api.test.js](/tests/unit/api.test.js#L51-L108)

The same injection discipline shows up in `connect.test.js` and `hosted.test.js`, where a three-line in-memory `Map` shim replaces `localStorage` — including a variant whose methods *throw*, proving private-mode browsers can't break the page. `hosted.test.js` then walks the hosted client's full protocol: the `/auth/google` handshake carrying the credential and device id, `Authorization: Bearer` plus `X-Device-Id` headers on subsequent calls, an `it.each` table mapping status/header combinations (401, 429 with `x-quota: account`, 409 with `x-run-id`, …) to problem kinds, and the rule that a 401 clears the locally saved session. These tests are pure logic — they would run unchanged in a browser or in Node.

Sources: [tests/unit/connect.test.js](/tests/unit/connect.test.js#L46-L62), [tests/unit/hosted.test.js](/tests/unit/hosted.test.js#L36-L82)

Four unit files cover DOM-adjacent and data-correctness concerns:

| Test file | Module under test | Env | What it pins down |
|---|---|---|---|
| `api.test.js` | `src/api.js` | node | Base-URL precedence, error taxonomy, timeouts |
| `connect.test.js` | `src/connect.js` | jsdom | Address normalization table, mixed-content rules, connection storage |
| `hosted.test.js` | `src/hosted.js` | jsdom | Device id, session expiry, quota/auth mapping, run lifecycle |
| `live-utils.test.js` | `src/live-utils.js` | node | Presets (SMILES matches the model card), request building, form validation |
| `live.dom.test.js` | `src/live.js` | jsdom | Full panel behavior against a mocked api object (626 lines) |
| `data.test.js` | `src/data.js`, `src/palette.js` | jsdom | Example/insight invariants, palette integrity |
| `locations.test.js` | `src/locations.js` | node | Statistics + real model runs against `locations.json` |
| `benchmarks.test.js` | `src/data.js` chart | node | Chart vs. Hugging Face model card |
| `seo.test.js` | `scripts/seo.mjs` + built HTML | node | Meta tags, OG images, sitemap, JSON-LD |

Sources: [tests/unit/live-utils.test.js](/tests/unit/live-utils.test.js#L43-L89), [tests/unit/live.dom.test.js](/tests/unit/live.dom.test.js#L23-L34)

`live.dom.test.js` is the deepest of these: it constructs `createLive({ api, side, onResult })` with a fully mocked api object and then asserts on real DOM — dataset `<optgroup>` grouping, offline alerts with a retry button that actually recovers, the "real data panel" that keeps three sources visible when one fails, and the ~950 ms `settle()` helper that waits out the knob moment where the result view flips from *before* to *after*. Because the api is a `vi.fn()`-based object rather than a routed network, every state transition is testable synchronously and the suite stays fast.

Sources: [tests/unit/live.dom.test.js](/tests/unit/live.dom.test.js#L19-L36), [tests/unit/live.dom.test.js](/tests/unit/live.dom.test.js#L54-L94)

## Unit Suite: Truthfulness Tests

Two unit files exist less to test code than to test *claims*. `locations.test.js` loads the shipped `public/data/locations.json` and `tests/fixtures/real-runs.json` (three real CellGemma runs) and asserts statistical guarantees: the hypergeometric tail function and Benjamini–Hochberg correction behave mathematically, over 95% of predicted genes in every real run can be placed on the cell, and no compartment is ever called "affected" unless its count beats chance with q < 0.05 and at least five genes. `benchmarks.test.js` parses a saved copy of the CellGemma model card from `tests/fixtures/cellgemma-model-card.md`, then verifies that every row of the on-page trust chart matches the card's numbers, that "strong"/"weak" tiers are actually earned by the thresholds (≥ 0.5 score with ≥ 0.14 gain, < 0.2), and that weak rows are kept visible rather than hidden — with one final test re-fetching the live Hugging Face card and skipping silently when offline.

Sources: [tests/unit/locations.test.js](/tests/unit/locations.test.js#L41-L70), [tests/unit/benchmarks.test.js](/tests/unit/benchmarks.test.js#L32-L73)

> [!TIP]
> This is "documentation-as-test": if someone edits `src/data.js` chart numbers or `scripts/seo.mjs` page copy without updating the fixtures, CI fails. Treat `tests/fixtures/` as the source of truth for what the UI is allowed to claim.

## Browser Suite: Playwright Configuration

The Playwright layer is configured in `playwright.config.js` with three decisions worth understanding. First, the **web server**: every run builds the site (`npx vite build`) and serves the production output with `vite preview` on port 4331 (`E2E_PORT` overridable), reusing an existing server locally but never in CI — so tests always exercise the compiled artifact, not dev-mode source. Second, the **two projects**: `desktop` (Desktop Chrome at 1440×900) runs everything except `mobile.spec.js`, and `mobile` (Pixel 7 at 390×844) runs *only* `mobile.spec.js`; with `fullyParallel: false` and 2 workers, WebGL-heavy pages share GPU resources safely. Third, the **software renderer**: Chromium is launched with `--use-angle=swiftshader --enable-unsafe-swiftshader --enable-webgl`, so Three.js scenes render deterministically on machines with no GPU, and the config falls back to any cached Chromium build (or `PW_CHROMIUM`) when the pinned Playwright browser isn't installed.

Sources: [playwright.config.js](/playwright.config.js#L5-L11), [playwright.config.js](/playwright.config.js#L25-L32)

```mermaid
flowchart LR
    subgraph R["npm run test:e2e"]
        B["vite build"] --> P["playwright test<br/>testDir: tests/e2e"]
    end
    P --> W["webServer:<br/>vite preview :4331"]
    W --> D["desktop project<br/>1440×900"]
    W --> M["mobile project<br/>Pixel 7 · 390×844"]
    D --> RT["page.route mocks"]
    M --> RT
    subgraph MOCK["In-process mocks (no real backend)"]
        RT --> A["mockApi()<br/>**/api/** → fixtures"]
        RT --> G["mockGateway()<br/>http://gw.test state machine"]
        RT --> O["offlineApi()<br/>connectionrefused"]
    end
```

Sources: [playwright.config.js](/playwright.config.js#L13-L24)

## Browser Suite: The Mock Layer

`tests/e2e/helpers.js` supplies the shared fixtures and three interception helpers. `mockApi(page, over)` installs a single `page.route("**/api/**")` handler that answers `/health`, `/datasets`, `/sources`, `/genes`, `/predict`, and `/gene/<symbol>` from fixture objects — and accepts an `over` map so an individual test can replace one route (e.g., capture the `/predict` POST body) without redefining the rest. `offlineApi()` aborts everything with `connectionrefused` to exercise the offline UI. `watchErrors(page)` collects `pageerror` events and console errors while filtering expected network noise, and most specs end with `expect(errs).toEqual([])` — a global "no JavaScript errors leaked" invariant applied across the suite. Navigation helpers seed `sessionStorage` (`cellgemma.mode = "own"`) so tests enter the app past the front door and talk to the mocked `/api` instead of a gateway.

Sources: [tests/e2e/helpers.js](/tests/e2e/helpers.js#L22-L47), [tests/e2e/helpers.js](/tests/e2e/helpers.js#L50-L64)

For the hosted flow, `tests/e2e/gateway.js` reimplements the Python gateway's contract entirely in the page's routing layer. `mockGateway(page, opts)` overrides `/config.js` to point `window.CELLGEMMA.gateway` at `http://gw.test`, aborts real `accounts.google.com` traffic, seeds a signed-in session in `sessionStorage`, and answers gateway endpoints with CORS headers — including a quota rule that returns `429` with `x-quota: account` when `runsLeft` hits zero, and a `/runs/:id` polling state machine that walks each run through `queued` → `running` → `done` over `queueSteps` polls. It returns a state object (`S`) that tests can inspect (`bodies`, `polls`, `runsLeft`), turning behavioral assertions into direct state reads.

Sources: [tests/e2e/gateway.js](/tests/e2e/gateway.js#L21-L62), [tests/e2e/gateway.js](/tests/e2e/gateway.js#L43-L58)

> [!TIP]
> Because the gateway mock lives in Playwright's routing layer, browser tests need neither the Python gateway process nor a GPU — the entire hosted journey (sign-in, queue, result, downloads) is reproducible on a laptop. This pairs with the real-gateway Python tests described in [FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover).

## Browser Suite: The Spec Files

The eight specs split cleanly along the two projects' concerns:

| Spec | Focus | Notable techniques |
|---|---|---|
| `app.spec.js` | Published examples, 3D canvas, benchmark chart | Canvas screenshot byte-size heuristic (> 15 KB means WebGL actually drew), `window.__app` stepping, slider snap math |
| `live.spec.js` | Live mode against mocked `/api` | Captures the real `/predict` payload (`postDataJSON`), asserts pins light in 3D, no token counts on screen |
| `gate.spec.js` | Front-door modes + hosted flow | `mockGateway` state machine, sessionStorage mode persistence across reload |
| `connect.spec.js` | Connect screen pairing flow | Offline/invalid address paths via `offlineApi` |
| `site.spec.js` | Landing + all six static pages | Footer/research-use invariants, "no app bundle on the landing page" request assertion |
| `mobile.spec.js` | Phone layout only | `scrollWidth ≤ innerWidth + 1` no-horizontal-scroll checks, pin labels inside viewport bounds |
| `live.real.spec.js` | Real GPU server, opt-in | `test.skip(!process.env.E2E_LIVE)` gate, 300 s timeout, screenshot artifact |
| `desktop`+`mobile` cross-cutting | Error hygiene | `watchErrors` zero-error assertions throughout |

Sources: [tests/e2e/app.spec.js](/tests/e2e/app.spec.js#L17-L24), [tests/e2e/mobile.spec.js](/tests/e2e/mobile.spec.js#L7-L40)

Three spec patterns deserve attention because they encode product values as tests. The 3D check in `app.spec.js` doesn't assert on scene internals — it steps the app via the exposed `window.__app` handle, screenshots the canvas, and requires more than 15,000 bytes of PNG, since a blank SwiftShader canvas compresses to a few hundred bytes. The live-run test in `live.spec.js` captures the outgoing request and asserts the exact wire shape (`dataset`, zero-based `cell_idx`, `perturbation`), then asserts the rendered page contains *no* prompt text or token counts unless `?details=1` — a privacy-communication guarantee. And `site.spec.js` checks that the landing page never loads the hashed `/main-*.js` app bundle, keeping marketing pages fast and honest about what they promise.

Sources: [tests/e2e/app.spec.js](/tests/e2e/app.spec.js#L17-L24), [tests/e2e/live.spec.js](/tests/e2e/live.spec.js#L46-L63), [tests/e2e/site.spec.js](/tests/e2e/site.spec.js#L33-L40)

`live.real.spec.js` is the only file that leaves the mock world: with `E2E_LIVE=1 npx playwright test live.real`, it drives the real CellGemma server through the page's `/api` proxy, waits up to 240 s for a genuine prediction, parses the summary sentence, and saves a screenshot to `test-results/`. Without the env var it self-skips, which is why `npm run test:e2e` is safe to run anywhere. This tiering — mocked by default, real by opt-in — mirrors the server-side marker strategy documented in [Python Test Layers & Markers](29-python-test-layers-and-markers).

Sources: [tests/e2e/live.real.spec.js](/tests/e2e/live.real.spec.js#L1-L27)

## Running the Suite

The practical workflow for an intermediate contributor:

1. **Fast loop** — `npm test` while editing `src/` modules; the node/jsdom split keeps this under a minute.
2. **Browser verification** — `npm run test:e2e`; if port 4331 is busy, set `E2E_PORT`, and if the pinned Chromium is missing, set `PW_CHROMIUM` to any Chromium-for-Testing binary.
3. **Everything** — `npm run test:all` before opening a PR.
4. **GPU sanity check** — `E2E_LIVE=1 npx playwright test live.real` on a machine with a running CellGemma server (see [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving)).

Sources: [package.json](/package.json#L9-L15), [playwright.config.js](/playwright.config.js#L5-L13), [tests/e2e/live.real.spec.js](/tests/e2e/live.real.spec.js#L1-L7)

## Design Principles of the JS Test Layer

Four patterns recur across both runners, and understanding them makes new tests easy to place:

- **Inject, then assert on the seam.** Unit tests inject `fetchImpl`/storage/DOM elements; browser tests intercept `page.route`. Either way, the production code's collaborators are replaced at a designed seam, never monkey-patched.
- **Tables over sprawl.** Address normalization, HTTP-to-error mapping, and quota headers are all `it.each` tables — adding a case is one array row.
- **Claims are tested like code.** Benchmark numbers, statistics thresholds, SEO tags, and even privacy wording ("never your name, your email") are pinned by tests, so regressions are content bugs, not just crashes.
- **Errors are a suite-wide invariant.** `watchErrors` + `expect(errs).toEqual([])` means any spec can fail on an uncaught exception even when its functional assertions pass.

Sources: [tests/unit/connect.test.js](/tests/unit/connect.test.js#L9-L30), [tests/e2e/helpers.js](/tests/e2e/helpers.js#L42-L47), [tests/unit/hosted.test.js](/tests/unit/hosted.test.js#L67-L72)

```mermaid
flowchart TD
    subgraph CLAIMS["What the UI claims"]
        C1["Benchmark chart numbers"]
        C2["Compartment statistics"]
        C3["Privacy wording"]
    end
    subgraph GUARDS["Test guards"]
        G1["benchmarks.test.js<br/>vs. model card fixture"]
        G2["locations.test.js<br/>vs. real-runs.json"]
        G3["site.spec.js / gate.spec.js<br/>text assertions"]
    end
    subgraph LOGIC["Logic correctness"]
        L1["api error taxonomy"]
        L2["form validation"]
        L3["queue lifecycle"]
    end
    subgraph GUARDS2["Test guards"]
        H1["api.test.js tables"]
        H2["live-utils.test.js"]
        H3["hosted.test.js + mockGateway"]
    end
    C1 --> G1
    C2 --> G2
    C3 --> G3
    L1 --> H1
    L2 --> H2
    L3 --> H3
```

Sources: [tests/unit/benchmarks.test.js](/tests/unit/benchmarks.test.js#L32-L54), [tests/unit/locations.test.js](/tests/unit/locations.test.js#L53-L70), [tests/e2e/live.spec.js](/tests/e2e/live.spec.js#L57-L63)

## Where to Go Next

The browser and unit suite is one half of the testing strategy; the other half lives in Python. Continue with [Python Test Layers & Markers](29-python-test-layers-and-markers) to see how `server/tests/` and `gateway/tests/` tier their fixtures, markers, and live-GPU tests in the same "mocked by default, real by opt-in" style. For the features these tests protect, see [Live Run Pipeline & Results](14-live-run-pipeline-and-results), [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens), and [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing); for how the built pages that Playwright serves are produced, see [Static Pages, SEO & OG Images](27-static-pages-seo-and-og-images).
