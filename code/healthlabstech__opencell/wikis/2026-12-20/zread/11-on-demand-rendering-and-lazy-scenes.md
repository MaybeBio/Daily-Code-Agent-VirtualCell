

OpenCell's 3D cell is the most expensive artifact on any page it appears on — roughly 500 kB of engine code, a full post-processing pipeline, and a GPU loop that could easily burn battery while sitting idle. This page documents the two cooperating mechanisms that keep that cost proportional to actual attention: a **lazy scene proxy** that decouples UI code from engine load time, and an **on-demand render gate** that stops drawing frames once the picture stops changing. Together they let the page paint its text and buttons instantly, build the cell only when it has a reason to exist, and stop rendering entirely when nothing is watching.

The scope here is the loading and lifecycle machinery: `src/scene-lazy.js`, the render-loop control surface of `src/cell3d.js`, the hero mounting strategy in `src/hero3d.js`, and the wiring in `src/main.js` and `src/landing.js`. The scene's geometry and visual design are covered in [3D Cell Scene & Organelles](8-3d-cell-scene-and-organelles), and the mathematical machinery it renders in [SDF Geometry Engine](7-sdf-geometry-engine).

Sources: [scene-lazy.js](/src/scene-lazy.js#L1-L2), [hero3d.js](/src/hero3d.js#L1-L2), [cell3d.js](/src/cell3d.js#L1095-L1096)

## Two Layers of Laziness

Laziness in this codebase is layered, and the distinction matters. The first layer is **module-level deferral**: `landing.js` never imports `hero3d.js` statically. It only reaches for it when a `[data-hero]` stage element actually exists in the DOM, using a dynamic `import()` — so a visitor on a page without a 3D stage never downloads the hero code at all.

```js
const stage = document.querySelector("[data-hero]");
if (stage) import("./hero3d.js").then((m) => m.mountHero(stage));
```

The second layer is **instance-level deferral**: even after `hero3d.js` loads, it does not construct the Three.js scene directly. It calls `lazyScene()`, which dynamically imports `cell3d.js` (the heavy engine) in parallel with page execution and hands back a proxy immediately. The same pattern is used by the app itself — `main.js` creates its scene through `lazyScene` at line 38, before any DOM interaction. The launch video on the landing page follows the same philosophy: the `<video>` element is only created when the visitor presses play.

Sources: [landing.js](/src/landing.js#L15-L16), [landing.js](/src/landing.js#L32-L39), [main.js](/src/main.js#L38-L41)

## The Replay Proxy: A Scene That Never Makes the Page Wait

`lazyScene(canvas, pinsEl, opts)` solves a coordination problem: application code wants to configure the scene immediately (`setStyle`, `setView`, `setTargets`…), but the engine takes time to download and construct. Waiting would stall the UI; skipping the calls would lose state. The solution is a `Proxy` that stands in for the not-yet-existing `CellScene` and **records every call made before readiness, replaying them in order** once the real object exists.

```mermaid
sequenceDiagram
    participant App as main.js / hero3d.js
    participant P as lazyScene Proxy
    participant Q as Call Queue
    participant E as cell3d.js (dynamic import)
    participant R as CellScene instance

    App->>P: scene.setStyle(...)
    P->>Q: queue ["setStyle", args]
    App->>P: scene.setView(...)
    P->>Q: queue ["setView", args]
    E-->>P: module resolved → new CellScene(...)
    P->>Q: splice(0) — drain in order
    Q->>R: replay setStyle → setView → ...
    P->>P: canvas.dataset.ready = "1"
    P->>App: opts.onReady(real)
    Note over App,P: from now on, property access forwards directly to R (methods bound)
```

The proxy's `get` trap branches on whether the real scene has arrived. If it has, properties are read straight from it and functions are returned bound to the instance, so the proxy is transparent after readiness. If it has not, the trap returns a closure that appends `[key, args]` to the queue — which is why even `setOnDemand(true)` issued on line 41 of `main.js`, immediately after proxy creation, is safely deferred. Two escape hatches exist for code that genuinely needs the real object: `proxy.ready` resolves to the constructed `CellScene`, and `opts.onReady` fires a callback. `main.js` uses the promise form when it needs return values, e.g. `await Promise.all([loadLocations(), scene.ready])` before placing gene dots.

A small but deliberate detail: the proxy sets `canvas.dataset.ready = "1"` when the engine lands, giving CSS and e2e tests a DOM-visible readiness signal without polling JavaScript state.

Sources: [scene-lazy.js](/src/scene-lazy.js#L3-L21), [main.js](/src/main.js#L41-L41), [main.js](/src/main.js#L47-L54), [scene-lazy.js](/src/scene-lazy.js#L9-L9)

## The On-Demand Frame Gate

Once the `CellScene` exists, it must decide, every animation frame, whether a redraw is worth the power. The naive alternative — a permanent `requestAnimationFrame` render loop — is what OpenCell explicitly avoids on the app pages: the comment at the gate reads "when nothing has changed since the last frame, draw nothing (the page then uses almost no power)". On-demand mode is opt-in per page: `main.js` enables it only when `PAGE === "app"` or `"models"` (the live-run pages), leaving the simulations and benchmarks tour pages on continuous rendering because their scripted animations change every frame.

The gate works by comparing a **state signature** against the previous frame's. The signature is a compact string built from everything that visually affects the picture: the camera position (to 4 decimal places), the cut-away and lid-open progress, each layer's opacity, the cell's size, and the gene-dot reveal state. If the signature is unchanged *and* no wake frames are pending, `tick()` returns before `updatePins()` / `composer.render()` — skipping not just the GPU draw but also the DOM work of repositioning pin labels. Note the loop itself keeps running: `requestAnimationFrame` is always rescheduled, so a quiet scene costs one cheap function call per frame instead of a full post-processed render.

```mermaid
flowchart TD
    A["loop(): rAF fires"] --> B{"running?"}
    B -- "no (paused)" --> Z["return — zero work"]
    B -- yes --> C["watchSpeed(raw) — adaptive quality check"]
    C --> D["tick(min(raw, 0.05))"]
    D --> E["advance tweens, sway, lerp targets"]
    E --> F{"onDemand mode?"}
    F -- no --> J["updatePins → composer.render()"]
    F -- yes --> G["build state signature<br/>(camera, cut, opacities, size, dots)"]
    G --> H{"sig === lastSig<br/>and wakeFrames <= 0?"}
    H -- "yes" --> I["return — skip render entirely"]
    H -- "no" --> K["store sig, decrement wakeFrames"]
    K --> J
```

Two companion mechanisms make the gate safe. First, the **sway decay**: the cell normally turns gently back and forth so the cut-away stays visible, but in on-demand mode the sway amplitude eases to zero over two seconds after the last `wake()` (`swayUntil = time + 8`). The comment is explicit about intent: "the slow turn eases to a stop after a few seconds, so a cell nobody is touching costs nothing". Without this, the perpetual camera motion would change the signature every frame and defeat the gate. Second, **wake frames**: `wake()` sets `wakeFrames = 4`, guaranteeing at least four consecutive rendered frames after any event — enough for a two-`requestAnimationFrame` crossfade or a tween's first steps to land even if the signature logic would otherwise short-circuit them.

> [!TIP]
> OrbitControls integration is wired to the `"start"` event, not `"change"` — the comment at [cell3d.js#L166-L167](/src/cell3d.js#L166-L167) explains that the idle sway itself makes OrbitControls report a change every frame, which would keep the renderer awake forever. Listening only to `"start"` (a genuine user grab) is what makes on-demand mode compatible with damping-enabled controls.

Sources: [main.js](/src/main.js#L41-L41), [cell3d.js](/src/cell3d.js#L1095-L1104), [cell3d.js](/src/cell3d.js#L963-L969), [cell3d.js](/src/cell3d.js#L995-L1000), [cell3d.js](/src/cell3d.js#L958-L961)

## Automatic Wake Coverage: Patching the Public API

The gate has an obvious failure mode: any state change that forgets to call `wake()` would leave a stale picture on screen. Rather than rely on discipline, `cell3d.js` enforces coverage mechanically. At module load, after the class definition, it **monkey-patches every public mutating method on the prototype** — `setView`, `setGenes`, `setStyle`, `setTargets`, `setAfter`, `poke`, `focus`, `unfocus`, `setOpen`, `setMarkersVisible`, `setTCells`, `setMarkerLabel`, `zoomTo`, `setFit`, `setGeneDots`, `setDotMode`, `clearGeneDots`, `showGene`, `setCompare`, `resize`, `pause`, and `highlight` — wrapping each to invoke `this.wake()` before delegating to the original implementation.

| Wrapping strategy | What it guarantees | Trade-off |
|---|---|---|
| Call `wake()` at each call site (manual) | Nothing — one missed site = stale frame | Fragile, grows with API surface |
| `wake()` inside every method body (manual) | Same, duplicated 22 times | Noise, easy to forget in new methods |
| **Prototype patch loop (chosen)** | Every current *and future* method added to the list wakes automatically | One array to maintain; non-mutating methods must stay off the list |

The consequence for callers is that they never think about rendering at all: `scene.setView("cut")` or `scene.resize()` from a `ResizeObserver` callback is implicitly a wake. This pairs with the proxy layer — a queued `setFit` call replayed at construction time lands on the real instance through the patched method, so even pre-ready configuration triggers frames correctly.

Sources: [cell3d.js](/src/cell3d.js#L1205-L1209), [cell3d.js](/src/cell3d.js#L958-L961)

## Pausing, Resuming, and Adaptive Quality

Beyond skipping *frames*, the scene can skip *all* work. `pause(p)` flips a `running` flag that `loop()` checks immediately after scheduling the next frame — so a paused scene's per-frame cost is a single boolean check — and on unpause it calls `clock.getDelta()` to discard the elapsed time, preventing a giant delta from fast-forwarding every tween on resume.

Two independent subsystems drive `pause()`:

- **Stage switching in the app.** The examples page shows three stage types (3D cell, simulation field, dumbbell chart). When the stage changes, `main.js` calls `scene.pause(b.stage !== "cell")` — the cell renderer fully suspends while a chart or field is on screen, and `scene.resize()` on return re-frames it. In live mode, `enterLive()` explicitly unpauses and resizes.
- **Viewport visibility in the hero.** `hero3d.js` attaches an `IntersectionObserver` (threshold 0.05) to the hero stage: scrolling the hero out of view pauses the scene; scrolling back wakes it. A `ResizeObserver` alongside it calls `resize()` and `wake()` so quality and framing track layout changes.

| Trigger | Mechanism | Effect when triggered | Effect when cleared |
|---|---|---|---|
| Stage ≠ cell (`main.js`) | `scene.pause(true)` | No `tick()` work at all | `pause(false)` + `resize()` + wake via patch |
| Hero scrolled off-screen (`hero3d.js`) | `real.pause(!isIntersecting)` | No `tick()` work at all | `pause(false)` + `real.wake()` |
| Hidden/throttled tab (`cell3d.js`) | `watchSpeed` ignores `dt > 0.25` | Slow-frame counter not incremented | N/A — detection only |
| Sustained slow frames (`cell3d.js`) | `slow > 70` counter | `setQuality(level - 1)` — permanent step-down | Manual `?q=` URL override |

Adaptive quality is the third sustainability layer. `watchSpeed` runs every frame: frames slower than ~42 ms increment a counter, faster frames decrement it twice as fast, and a sustained slow streak drops the quality tier one level. The tiers trade post-processing for resolution — level 3 runs GTAO ambient occlusion with 4× multisampling at up to 1.5× pixel ratio; level 2 halves multisampling and pixel ratio; level 1 disables occlusion entirely at 1×. A `?q=lo|mid` URL parameter locks the tier for testing, and `watchSpeed` deliberately ignores frames longer than 250 ms, since "a very long frame means a hidden or throttled tab, not a slow GPU" — preventing background-tab time from falsely degrading quality.

Sources: [cell3d.js](/src/cell3d.js#L946-L946), [main.js](/src/main.js#L337-L340), [main.js](/src/main.js#L240-L241), [hero3d.js](/src/hero3d.js#L32-L34), [cell3d.js](/src/cell3d.js#L286-L290), [cell3d.js](/src/cell3d.js#L273-L285)

## The Hero's Deferral Ladder

The landing hero shows the full deferral strategy composed. Its goal, stated in the file header, is that the 3D cell "never competes with the first paint". Mounting is idempotent (a `dataset.mounted` guard), and starting is a one-shot (`started` flag) with an error path that resets state and marks the stage `data-failed` so the poster simply stays.

```mermaid
flowchart TD
    M["landing.js: import('./hero3d.js') → mountHero(stage)"] --> G{"auto-start allowed?"}
    G -- "saveData on or viewport ≤ 900px" --> W["wait for user"]
    G -- yes --> L{"document loaded?"}
    L -- "not yet" --> L2["wait for 'load' event"]
    L2 --> ARM
    L -- yes --> ARM["arm triggers"]
    ARM --> I["any pointerdown / keydown /<br/>wheel / touchstart (once)"]
    ARM --> T["6-second fallback timer"]
    T --> IC["requestIdleCallback<br/>(timeout: 2000ms)"]
    I --> S["start()"]
    IC --> S
    W -- "click Explore / pointerenter" --> S
    S --> F["fetch hero-sample.json first"]
    F --> P["lazyScene → await scene.ready"]
    P --> C["setOnDemand(true), setView, dots, fit"]
    C --> X["wait 2 rAFs, then poster → cell crossfade"]
    X --> O["IntersectionObserver + ResizeObserver guard"]
```

The ordering inside `start()` is deliberate and worth tracing. The sample *data* (`/data/hero-sample.json`) is fetched before the engine import resolves through `scene.ready`, so network and engine work overlap. Configuration calls happen through the proxy's ready promise rather than the queue, because several of them (`real.dotsOn = true`) set properties rather than call methods — the queue can only replay calls. The crossfade is the polish: after configuration, `start()` waits for **two** `requestAnimationFrame`s so the first real frames are actually drawn before the `loading` class drops, making the poster-to-live-cell swap seamless instead of flashing an empty canvas.

The auto-start gate itself reads browser signals: `navigator.connection.saveData` (user opted into data saving) and a ≤ 900 px viewport both skip the 3D entirely until the visitor explicitly asks, and the idle callback — armed only after `load` — defers engine construction until the main thread has spare budget, with a 6-second timeout as the ceiling. Manual triggers (the Explore button, or a `pointerenter` on fine-pointer devices) bypass all waiting.

> [!TIP]
> The two-`requestAnimationFrame` wait before the crossfade is the subtle correctness trick: a single frame is not enough because the browser may still be compositing; waiting two guarantees the canvas has presented at least one real render, so the poster crossfades *to a picture*, never to a blank canvas ([hero3d.js#L28-L30](/src/hero3d.js#L28-L30)).

Sources: [hero3d.js](/src/hero3d.js#L1-L12), [hero3d.js](/src/hero3d.js#L15-L30), [hero3d.js](/src/hero3d.js#L32-L36), [hero3d.js](/src/hero3d.js#L39-L52), [landing.js](/src/landing.js#L15-L16)

## Lazy Construction Inside the Scene

Deferral reaches one level deeper than module loading: heavy *geometry* is also built on demand. The dissect-view organelle models are not constructed in the `CellScene` constructor — they are built by `buildDetails(this)` the first time `focus(id)` is called, then cached on the instance and reused for every subsequent focus. A visitor who never clicks a part never pays for those meshes, their pins, or their shadow configuration. This mirrors the module-level pattern (build only when the feature is first exercised) at the object-graph level, and it interacts correctly with the wake system because `focus()` is on the patched wake list.

Sources: [cell3d.js](/src/cell3d.js#L877-L893), [cell3d.js](/src/cell3d.js#L1205-L1209)

## Testability of the Laziness Machinery

The on-demand design creates a testing hazard — a test asserting on rendered pixels could deadlock against a gate that refuses to draw. The codebase addresses this on three fronts. The `?px=` URL parameter scales render resolution down for the software-GL drivers browser tests run on. The `window.__app` debug handle exposes `step(dt, n)`, which calls `advance(dt)` and then `scene.tick(dt)` directly — bypassing `requestAnimationFrame` entirely so tests can drive the scene deterministically frame by frame. And the `canvas.dataset.ready` flag plus the awaited `scene.ready` promise give tests synchronization points for engine load. The unit and browser layers that consume these hooks are documented in [Browser & Unit Test Suite](28-browser-and-unit-test-suite).

Sources: [cell3d.js](/src/cell3d.js#L18-L19), [main.js](/src/main.js#L406-L407), [scene-lazy.js](/src/scene-lazy.js#L9-L12)

## Pattern Summary

| Concern | Mechanism | File | Cost when idle |
|---|---|---|---|
| Engine download (~500 kB) | Dynamic `import()` of `cell3d.js` | [scene-lazy.js](/src/scene-lazy.js#L6) | Zero if page never reached |
| Calls before engine ready | Queued + replayed via `Proxy` | [scene-lazy.js](/src/scene-lazy.js#L13-L19) | Closure allocation per call |
| Hero module + data | `import('./hero3d.js')` + idle-start ladder | [landing.js](/src/landing.js#L15-L16), [hero3d.js](/src/hero3d.js#L41-L52) | Zero until idle/interaction |
| Frames while unchanged | Signature-gated `tick()` + wake frames | [cell3d.js](/src/cell3d.js#L1095-L1100) | One rAF callback, no GPU/DOM work |
| Camera sway while unattended | `swayUntil` amplitude decay | [cell3d.js](/src/cell3d.js#L995-L1000) | Decays to zero in ~2 s |
| Whole scene while hidden | `pause()` flag + `IntersectionObserver` / stage switch | [cell3d.js](/src/cell3d.js#L946), [hero3d.js](/src/hero3d.js#L32-L33) | Boolean check per frame |
| Sustained slow GPUs | `watchSpeed` → `setQuality` step-down | [cell3d.js](/src/cell3d.js#L286-L290) | One-way degradation (locked by `?q=`) |
| Focus-view geometry | `buildDetails` on first `focus()` | [cell3d.js](/src/cell3d.js#L880-L886) | Zero until part clicked |

The unifying principle across all eight rows is the same: **every expensive resource — bytes, geometry, GPU frames, DOM updates — is tied to an observable reason to exist** (a stage element, a user gesture, a state change, a visible viewport), never to a timer or an import graph. That is what allows a post-processed, ambient-occluded 3D scene to coexist with a page that "uses almost no power" when left alone.

## Where to Go Next

The render gate operates on state produced by the scene's visual system, described in [3D Cell Scene & Organelles](8-3d-cell-scene-and-organelles); the geometry it reveals is the domain of [SDF Geometry Engine](7-sdf-geometry-engine). The proxy pattern's consumer side — how `main.js` and the UI layer are organized without a framework — continues in [Framework-Free UI Architecture](10-framework-free-ui-architecture). For how the hero's poster-and-lazy-load strategy relates to the static landing page's SEO surface, see [Static Pages, SEO & OG Images](27-static-pages-seo-and-og-images), and for the test hooks exposed by this machinery, see [Browser & Unit Test Suite](28-browser-and-unit-test-suite).