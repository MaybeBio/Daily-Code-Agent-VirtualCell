

OpenCell's entire user interface — the landing page, the 3D prediction app, the simulations, and the benchmarks — is built without a JavaScript UI framework. There is no React, Vue, or Svelte; no virtual DOM, no component lifecycle hooks, no reactive state library. Instead, the frontend leans on four disciplined patterns: **static HTML shells**, **factory functions with closures**, **template-string rendering**, and **event delegation**. Vite is used purely as a bundler and dev server, and `three.js` is the only heavy dependency, isolated in its own chunk for the 3D cell.

This page explains the architecture of that UI layer: how pages are structured, how state flows into the DOM, how components communicate, and how the codebase stays maintainable at this size without a framework. It sits between the visualization internals ([SDF Geometry Engine](7-sdf-geometry-engine), [3D Cell Scene & Organelles](8-3d-cell-scene-and-organelles)) and the connection layer ([Connect Screen & Server Pairing](12-connect-screen-and-server-pairing)).

Sources: [vite.config.js](vite.config.js#L10-L11), [src/main.js](src/main.js#L1-L18)

## The Design Stance: What the Browser Already Provides

The architecture starts from first principles: modern browsers already ship most of what frameworks re-implement. ES modules handle code organization, `<template>`-style string interpolation handles view composition, native `<dialog>` handles modals, `ResizeObserver` and `MutationObserver` handle layout and state reactivity, and `AbortController` handles cancellation. The codebase's own comments state the intent plainly — `live.js` opens with "Pure helpers (easy to test) first, then the screen", and `gate.js` states "The gate never decides anything itself. It draws, and calls back."

The practical consequence is a strict division of labor: the **platform** owns rendering primitives and observers, **factory closures** own state, and **pure view functions** own HTML generation. Every framework concern maps to a deliberate vanilla equivalent:

| Framework concern | OpenCell's vanilla equivalent | Where |
|---|---|---|
| Component definition | Factory function returning a closure API (`createLive`, `createGate`) | [live.js](src/live.js#L25), [gate.js](src/gate.js#L72) |
| JSX / templates | Template literals assigned to `innerHTML` | [live.js](src/live.js#L334-L365) |
| State management | Plain mutable objects (`S`, `C`, `st`) | [live.js](src/live.js#L28-L31), [main.js](src/main.js#L90-L92) |
| Reactivity / re-render | Explicit `render()` calls after state changes | [live.js](src/live.js#L334-L370) |
| Event binding | Delegation via `ev.target.closest("[data-*]")` | [live.js](src/live.js#L373-L406) |
| Prop passing / DI | Injected dependencies with defaults in the factory signature | [live.js](src/live.js#L25), [gate.js](src/gate.js#L72) |
| Code splitting | `import()` + a `Proxy` that queues calls | [scene-lazy.js](src/scene-lazy.js#L3-L21) |
| Modals | Native `<dialog>` element | [app/index.html](app/index.html#L68-L87) |

Sources: [src/connect.js](src/connect.js#L1-L2), [src/gate.js](src/gate.js#L29-L33)

## Static Shells and the Multi-Page Entry Model

Every page is a complete, server-renderable HTML file — the DOM skeleton, header, footer, `<dialog>`, and gate overlay are all written by hand in markup, not generated at runtime. The app shell declares its identity with a `data-page` attribute (`<body data-page="app">`) and loads exactly one module entry: `<script type="module" src="/src/main.js"></script>`. Because the HTML is complete before JavaScript runs, text, buttons, and fonts appear immediately, and a `<noscript>` fallback describes the page for non-JS visitors.

At build time, Vite treats each HTML file as an independent entry point — landing (`index.html`), `app`, `simulations`, and `benchmarks` — while `manualChunks` splits `three.js` into a separate bundle so the 3D engine never blocks first paint. A single `main.js` then serves the three product pages by branching on the `data-page` attribute: `PAGE === "bench"` shows example 3 only, `"sim"` shows examples 1–2, and `"app"` enters the live mode. Shared configuration (gateway URL, repo fork) reaches the page through a plain `<script src="/config.js">` that sets `window.CELLGEMMA`, read by the `siteConfig()` helper without any rebuild.

```mermaid
flowchart LR
    subgraph Shells["Static HTML shells"]
        LI["index.html<br/>(landing)"]
        AI["app/index.html<br/>data-page=app"]
        SI["simulations/index.html<br/>data-page=sim"]
        BI["benchmarks/index.html<br/>data-page=bench"]
    end
    subgraph Entries["ES module entries"]
        LJ["landing.js"]
        MJ["main.js"]
    end
    subgraph Modules["UI modules"]
        LIVE["live.js (factory)"]
        GATE["gate.js (factory)"]
        CONN["connect.js (pure helpers + view)"]
        SL["scene-lazy.js (Proxy)"]
        SF["screen.js (canvas class)"]
        SITE["site.js (config, footer)"]
    end
    LI --> LJ --> HERO["hero3d.js (lazy import)"]
    AI --> MJ
    SI --> MJ
    BI --> MJ
    MJ --> LIVE & GATE & SL & SF & SITE
    LIVE --> CONN
    MJ --> DOM["DOM in the shells<br/>innerHTML + delegation"]
    SL -.->|dynamic import| C3D["cell3d.js (~500 kB)"]
```

Sources: [app/index.html](app/index.html#L21-L23), [app/index.html](app/index.html#L88), [src/main.js](src/main.js#L21-L24), [vite.config.js](vite.config.js#L10-L14), [src/site.js](src/site.js#L7-L11)

## The Element Registry and the One-Way Render Habit

Inside `main.js`, the first structural decision is a **cached element registry**: a one-line `$` selector helper and an `el` object that captures every long-lived DOM node once (`#rail`, `#gl`, `#side`, `#modes`, …). Nothing re-queries the DOM per frame; views that are *persistent* (the stage, side panel, scrubber) are toggled with `hidden` and class changes, while views that are *dynamic* (the example rail, ticks, legend, side-panel content) are regenerated with template strings.

Dynamic regions follow one unwavering convention — a function computes an HTML string and assigns it to `innerHTML`:

- The example rail renders its buttons from `EXAMPLES` data: [main.js](src/main.js#L98-L99)
- The mode switcher (Outside / Cut open / Genes) re-renders when focus or stage changes: [main.js](src/main.js#L153-L166)
- The side panel builds a whole card — step label, heading, receipt, sources — from the current beat: [main.js](src/main.js#L308-L317)
- The membrane part-popover renders its card into a dynamically created element: [main.js](src/main.js#L265-L274)

A subtle detail makes these re-renders feel like animations without any transition library: the code removes a `swap` class, forces a reflow with `void el.side.offsetWidth`, and re-adds it — a CSS-trigger replay that restarts the panel's enter animation on every render ([main.js](src/main.js#L315-L316), repeated in [live.js](src/live.js#L366)).

> [!TIP]
> The `void el.offsetWidth` forced-reflow trick is how this codebase restarts CSS animations on framework-less re-renders. If you add a new panel, replicate the `remove → reflow → add` sequence or the `swap` transition will silently never replay.

Sources: [src/main.js](src/main.js#L20-L30), [src/main.js](src/main.js#L315-L316)

## Component Factories: Closures, State Objects, and Injected Seams

Reusable UI regions are **factory functions**, not classes or framework components. `createLive({ api, side, onResult, onState, onPoke, onRun, onPhase, onLook, onMode, onGene, placeOf, details, store, test, copy })` closes over two plain state objects: `S` (the run form, status, result, share state, queue) and `C` (the connection screen state). It returns a tiny public surface — `{ enter, exit, run, openGene, state: S }` — and communicates with the 3D stage purely through injected callbacks (`onPoke`, `onRun`, `onResult`, `onPhase`, `onLook`). This makes the side panel completely decoupled from WebGL: `main.js` wires the callbacks to `scene.*` calls, and `live.js` never imports the 3D engine.

Dependency injection is expressed as **default parameters**, which doubles as the test seam. The factory accepts `store` (localStorage override), `test` (connection tester), and `copy` (clipboard), so unit tests substitute fakes without monkey-patching globals — you can see this contract exercised by the unit suite in `tests/unit/live-utils.test.js` and `tests/unit/live.dom.test.js`. `createGate` follows the identical shape for the sign-in/choose/self-host front door, and even documents its own philosophy in a comment: *"The gate never decides anything itself. It draws, and calls back."*

| Factory | Owns | State | Public API |
|---|---|---|---|
| `createLive(…)` | Live-run side panel, form, results, sharing | `S`, `C` closures | `enter`, `exit`, `run`, `openGene`, `state` |
| `createGate(…)` | Sign-in gate and run-mode chooser | `S` closure | `draw` via internal state machine |
| `lazyScene(canvas, pins, opts)` | Deferred 3D scene handle | `real`, `queue` | `Proxy` mirroring the real scene API |
| `ScreenField(canvas)` | Library-screen dot field | instance fields | `show`, `resize`, `setActive` |
| `siteConfig(win)` | Runtime settings reader | none (pure) | `{ gateway, repo }` |

Sources: [src/live.js](src/live.js#L25-L33), [src/live.js](src/live.js#L446), [src/gate.js](src/gate.js#L72-L80), [src/screen.js](src/screen.js#L13-L19), [src/site.js](src/site.js#L7-L11)

## State, Rendering, and the Delegation Contract

The render cycle inside `createLive` is a tight, explicit loop. Every mutation of `S` is followed by a `render()` call; `render()` decides which of the composed view functions to show — `runCard` (left) plus `resultView` (right) when done, `geneList` + `cardView` when a gene is open, `compareView` in compare mode, or the skeleton/form/error stack otherwise. It then writes a **mode onto the DOM itself**: `side.dataset.mode` and `app.dataset.mode` become `form`, `result`, `gene`, or `compare`. That attribute is not cosmetic — `main.js` installs a `MutationObserver` on the `.app` element filtering `data-mode` and `class`, so the 3D stage re-fits its framing whenever the UI mode changes ([main.js](src/main.js#L82-L87)). The DOM attribute is the integration point between the two modules.

Events flow the opposite way through a single **delegation contract**. Instead of binding listeners per rendered button (which would be lost on every `innerHTML` assignment), `createLive` binds exactly four listeners on the persistent `side` element — `click`, `input`, `change`, `submit` — and routes each event by matching `data-*` attributes with `closest()`. Interactive intent travels through the attribute vocabulary:

| `data-*` attribute | Meaning | Handler action |
|---|---|---|
| `data-poke` | treatment-kind radio | swap `S.form`, re-render, `onPoke` |
| `data-gene` | gene chip | `openGene(symbol)` fetch + card |
| `data-phase` | before/after toggle | `applyPhase()` without full re-render |
| `data-preset` | quick-start chip | seed form from preset |
| `data-dl="csv\|json\|copy"` | download row | Blob + object-URL download |
| `data-change-server`, `data-forget` | connection screen | mutate `C`, re-render |

All view strings escape user data through the module-level `esc()` helper (`&<>"'` → entities) before interpolation — the only sanitization layer, applied consistently in `live.js` and `gate.js` ([live.js](src/live.js#L18), [gate.js](src/gate.js#L4)).

```mermaid
flowchart TD
    EV["DOM event on #side<br/>click / input / change / submit"] --> CLOSEST["ev.target.closest('[data-*]')"]
    CLOSEST --> MUT["Mutate plain state<br/>S.form / S.status / S.card / C.*"]
    MUT --> RENDER["render(keepScroll?)"]
    RENDER --> VIEWS["Compose view strings:<br/>form(), running(), resultView(),<br/>runCard(), geneList(), cardView()"]
    VIEWS --> INNER["side.innerHTML = left + right<br/>+ swap class replay"]
    INNER --> MODE["app.dataset.mode = form|result|gene|compare"]
    MODE --> MO["MutationObserver in main.js<br/>re-fits the 3D scene"]
    INNER --> CB["Callbacks upward:<br/>onPoke / onPhase / onResult / onLook"]
    CB --> SCENE["scene.* calls on the Proxy"]
```

Sources: [src/live.js](src/live.js#L334-L370), [src/live.js](src/live.js#L373-L430), [src/live.js](src/live.js#L360-L364), [src/main.js](src/main.js#L82-L87)

## The Lazy Scene Proxy: Calls Before the Engine Exists

The boldest framework-free move is `lazyScene()`, which solves code splitting without any loader library. The 3D engine (`cell3d.js`, roughly 500 kB with three.js) loads via dynamic `import()` in the background. Meanwhile, `lazyScene` returns a `Proxy` whose `get` trap intercepts every property access: if the real scene exists, calls are forwarded directly; if not, the call is *recorded* as `[name, args]` in a queue. When the dynamic import resolves, the queue is replayed in order onto the real `CellScene`.

This means the rest of the UI can be written as if the scene already exists — `scene.setStyle(…)`, `scene.setGenes(…)`, `scene.setView(…)` are fired from `main.js` and `live.js` callbacks with zero readiness checks. The only acknowledgment of latency is an optional `await scene.ready` promise used where results matter (gene-dot placement), plus a `canvas[data-ready]` flag the CSS uses to fade the loading skeleton away. The same deferred-import idiom appears on the landing page: `hero3d.js` is imported only if a `[data-hero]` stage exists, and the launch video `<video>` element is constructed only when the visitor presses play.

Sources: [src/scene-lazy.js](src/scene-lazy.js#L1-L21), [src/main.js](src/main.js#L38-L41), [src/landing.js](src/landing.js#L15-L16), [src/landing.js](src/landing.js#L32-L39)

> [!TIP]
> The Proxy queue-replay pattern in `scene-lazy.js` is generic: it works for any expensive module behind an identical method API. Reuse it (rather than ad-hoc `if (scene)` guards) whenever adding a new heavy dependency to a page.

## Animation as a State Machine on requestAnimationFrame

Frame-driven behavior — the auto tour, idle hand-over, and beat interpolation — lives in one rAF loop, not in a scheduler library. A `frame(now)` callback computes delta time, and `advance(dt)` mutates the `st` state machine: while `st.tour` is true, the tour timer advances beats and eventually cycles examples; when the visitor interacts (pointer, key, wheel — the "hand-over" listeners), `st.tour` flips false and an idle counter starts, restarting the tour after 25 seconds. Slider position eases toward its target with exponential smoothing (`st.s += (st.sT − st.s) · (1 − e^(−dt·3.2))`), and the per-frame `update(dt)` derives which beat is active, which stage layer (`cell` / `field` / `chart`) is visible, and which scene targets to interpolate. The whole system respects `prefers-reduced-motion`, read once at startup.

The 15,000-dot library screen (`ScreenField`) is the canvas-side twin of this discipline: a persistent rAF loop with a **dirty flag** — it redraws only while the sweep animation runs or a labelled pick is on screen, and otherwise no-ops. This is the same "draw only when something changes" ethos the 3D scene applies in live mode (`scene.setOnDemand(true)`), covered fully in [On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes).

Sources: [src/main.js](src/main.js#L31-L32), [src/main.js](src/main.js#L134-L150), [src/main.js](src/main.js#L320-L373), [src/screen.js](src/screen.js#L57-L66), [src/main.js](src/main.js#L41)

## Accessibility, Testability, and the Landing Page as Progressive Enhancement

Because views are plain HTML strings, the accessibility contract is written inline where the markup is generated: `role="status"` with `aria-live="polite"` on the run-progress card, `aria-pressed` on every toggle, `role="radiogroup"` on treatment kind, `role="alert"` on errors, and screen-reader-only text on skeletons. The same strings double as test hooks: every meaningful region carries a stable `data-testid` (`result`, `runsum`, `gene-card`, `share`, `error`, `usage`, `footer`), which is exactly what the Playwright suite in `tests/e2e/app.spec.js` and the unit DOM tests assert against.

The landing page is the purest expression of the architecture's philosophy: the HTML is complete and styled before any JS runs; `landing.js` is a short orchestration script that wires `data-repo` links from runtime config, toggles a header class on scroll, lazily imports the hero 3D, swaps poster art for phones via `matchMedia`, and mounts the video player on demand. Marketing surface, minimal script, no framework — the same three patterns at their smallest scale.

| Concern | Mechanism | Reference |
|---|---|---|
| Screen-reader announcements | `role="status"` + `aria-live="polite"` in view strings | [live.js](src/live.js#L164-L167) |
| Stable test selectors | `data-testid` on cards, bars, gates, footer | [live.js](src/live.js#L176-L181), [gate.js](src/gate.js#L37-L59) |
| Escaped interpolation | `esc()` before every dynamic value | [live.js](src/live.js#L18), [gate.js](src/gate.js#L4) |
| Modal dialogs | Native `<dialog>` + click-outside close | [app/index.html](app/index.html#L68-L87), [main.js](src/main.js#L376-L377) |
| Responsive re-layout | `ResizeObserver` on the stage | [main.js](src/main.js#L378) |
| Runtime config without rebuild | `window.CELLGEMMA` via `/config.js` | [site.js](src/site.js#L6-L11) |

Sources: [src/live.js](src/live.js#L160-L171), [src/landing.js](src/landing.js#L1-L43), [src/main.js](src/main.js#L375-L382)

## Where to Go Next

This page covered the structural patterns of the UI layer. Three natural continuations: to see how the render pipeline above behaves when the 3D engine idles and wakes, read [On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes); to follow the state machine inside `createLive` through a full prediction — form → queue → result → gene card — read [Live Run Pipeline & Results](14-live-run-pipeline-and-results); and to understand the connection screen that the `connectView` string renders, see [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing). For how all of this is verified, the delegation and factory seams are exactly what the tests target in [Browser & Unit Test Suite](28-browser-and-unit-test-suite).
