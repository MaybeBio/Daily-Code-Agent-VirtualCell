

The **Interactive Landscape Map** is the repo's visual discovery layer: a self-contained, dependency-free SVG mind map that turns `data/papers.json` into an explorable topology of 578 research papers across six thematic branches. It is generated — never hand-edited — by a single 17-line script, published twice (repo root and `docs/`), and wired into the searchable catalog via URL-parameter deep links. This page covers the generator mechanics, the config schema that defines the map's shape, the client-side interaction model, and the CI contract that keeps every artifact reproducible.

Sources: [build_landscape.py](/scripts/build_landscape.py#L1-L17), [config/landscape.json](/config/landscape.json#L1-L115), [README.md](/README.md#L24-L26)

## Architecture: One Command, Two Artifacts

The landscape follows the same **single-source-of-truth** discipline as every other generated view in this repository: content lives only in the data layer, and the map is a pure function of that data. Running `python scripts/build_landscape.py` reads three inputs and writes **byte-identical copies** to two locations — the root `landscape.html` (which GitHub Pages serves at `https://boom5426.github.io/Awesome-Virtual-Cell/landscape.html`) and `docs/landscape.html` (used for local preview via `python -m http.server 8000`). Because the entire visualization — CSS, SVG scaffolding, and JavaScript — is baked into the template before data injection, the final artifact has **zero runtime dependencies**: no CDN fetches, no build-time bundler, and it works offline.

```mermaid
flowchart LR
    A["data/papers.json"] --> B["build_landscape.py<br/>compact projection + placeholder splice"]
    C["config/landscape.json<br/>branches, sides, tag mapping"] --> B
    D["docs/landscape.template.html<br/>CSS + SVG + vanilla JS"] --> B
    B --> E["landscape.html<br/>repo root"]
    B --> F["docs/landscape.html<br/>local preview"]
    E --> G["GitHub Pages badge entry point"]
    F --> H["docs/ preview via http.server"]
```

Sources: [build_landscape.py](/scripts/build_landscape.py#L6-L15), [architecture.md](/docs/architecture.md#L96-L103), [README.md](/README.md#L24-L26)

## The Generator: `build_landscape.py`

The generator's job is deliberately narrow: **project and splice**. From every paper record it extracts only five fields — `id`, `label`, `title`, `year`, and `tags` — discarding abstracts, venues, and links to keep the injected payload minimal. It then performs two string replacements on the template: `__LANDSCAPE_DATA__` receives the compact paper array, and `__LANDSCAPE_CONFIG__` receives the raw `config/landscape.json` contents. Both replacements serialize with `separators=(",",":")` for minimum payload size and apply a `.replace("</", "<\\/")` escape before insertion. Finally, `main()` writes the rendered string to both output paths in one loop, guaranteeing they can never drift apart.

| Role | File | What it contributes |
| --- | --- | --- |
| Data input | `data/papers.json` | Source of truth; projected to `{id, label, title, year, tags}` |
| Shape input | `config/landscape.json` | Branch names, left/right placement, display-name → tag mapping |
| Skin input | `docs/landscape.template.html` | All CSS, SVG scaffolding, interaction JS, with two placeholders |
| Outputs | `landscape.html`, `docs/landscape.html` | Fully inlined, byte-identical artifacts |

> [!TIP]
> The `.replace("</", "<\\/")` on both injected payloads is an injection-safety pattern: it prevents any `</script>` sequence inside paper titles or labels from terminating the inline `<script>` block early, which would corrupt or hijack the page. If you ever add new placeholder substitutions to this pipeline, apply the same escape.

Sources: [build_landscape.py](/scripts/build_landscape.py#L8-L15)

## Config-Driven Topology: `config/landscape.json`

The map's shape is entirely declarative. A `branches` array defines each top-level node with a `name`, a `side` (`"left"` or `"right"` for the radial left/right layout), and `children` that map a human-readable `name` to a catalog `tag`. The tag is the operative field: it is what the client uses for paper counting and deep-link filtering, and it must exactly match a tag assigned in `data/papers.json` — a constraint the test suite actively verifies (see the CI section below). The current topology places the three methodological branches on the left and the three assessment/infrastructure branches on the right:

| Branch | Side | Children (catalog tag) |
| --- | --- | --- |
| Representation & Foundation | left | Foundation Model, Representation Learning, JEPA, Multimodal |
| Prediction & Simulation | left | Perturbation, Dynamics, Gene Regulation, World Model |
| Design & Automation | left | Intervention Design, Agent |
| Evaluation | right | Benchmark, Evaluation & Measurement |
| Biological Readouts | right | Spatial, Morphology, Protein |
| Research Infrastructure | right | Dataset, Tool, Review |

That's six branches and seventeen leaf nodes. Note that this mapping is intentionally thinner than the full [Topic Taxonomy](7-topic-taxonomy): the landscape curates the field's high-level structure, while the tag definitions themselves are documented separately.

Sources: [config/landscape.json](/config/landscape.json#L5-L115), [test_landscape.py](/tests/test_landscape.py#L8-L9)

**Counts overlap across branches** — the header says so explicitly, and the mechanism confirms it. The client computes each leaf's count by filtering the paper array for tag membership (`PAPERS.filter(p => (p.tags || []).includes(tag))`). Because Schema v2 allows each paper to carry multiple independent tags, a paper about spatial foundation models contributes to both the *Spatial* and *Foundation Model* counts. Branch totals are therefore **per-tag memberships, not partitions** — the sum across branches exceeds the catalog size by design, not by bug.

Sources: [docs/landscape.template.html](/docs/landscape.template.html#L2), [docs/landscape.template.html](/docs/landscape.template.html#L6-L7)

## Inside the Template: A Zero-Dependency SVG Mind Map

The template is a fully inlined HTML document: global styles in a `<style>` block, an SVG viewport of `viewBox="0 0 1600 900"` containing a single `<g id="scene">` root, and one `<script>` block where the placeholders get replaced. At load, the injected data binds to `PAPERS` and `MAP`, and a small transform state object `tr = {x: 800, y: 450, s: 1}` tracks pan offset and scale. The layout pass splits `MAP.branches` by `side`, positions each branch column, and draws edges as cubic Bézier paths (`M a b C (a+c)/2 b, (a+c)/2 …`) — the classic horizontal mind-map curve. Every node is a `<g>` group combining a rounded rectangle (`rx=11`), a label, and a count badge.

The interaction model is compact but complete:

| Interaction | Behavior | Implementation anchor |
| --- | --- | --- |
| Scroll wheel | Zoom ×1.12 toward the cursor, mapped into viewBox coordinates | `svg.onwheel` handler |
| Toolbar `−` / `+` | Zoom ×1.2 steps | `zoom()` click bindings |
| Scale clamp | Hard limits between 0.35× and 2.8× | `Math.max(.35, Math.min(2.8, …))` inside `zoom()` |
| Drag | Pan the scene by updating `tr.x` / `tr.y` | drag state + `apply()` |
| `Fit` button | Compute scene `getBBox()`, scale to fit ~1420×760, capped at 1.3×, recenter | `fit()` |
| Click a branch | Toggle its ID in the `collapsed` Set, re-render | `collapsed` Set + `render()` |
| Click a leaf | Navigate: `location.href = "./?tag=" + encodeURIComponent(tag)` | deep-link handler |

```mermaid
flowchart TD
    U["User event"] --> T{"Event type"}
    T --> "wheel or buttons" --> Z["zoom()<br/>clamp scale 0.35x-2.8x<br/>anchor at cursor"]
    T --> "drag" --> P["update tr.x, tr.y"]
    T --> "Fit" --> F["fit()<br/>bbox scale, cap 1.3x"]
    T --> "click branch" --> C["toggle collapsed Set<br/>then render()"]
    T --> "click leaf" --> L["./?tag=encoded-tag<br/>to searchable catalog"]
    Z --> A["apply()<br/>set scene transform"]
    P --> A
    F --> A
    C --> R["render()<br/>rebuild nodes + edges"]
```

Sources: [docs/landscape.template.html](/docs/landscape.template.html#L4-L10)

The leaf deep link is the landscape's bridge to the rest of the system. Clicking a leaf node performs a plain navigation to `./?tag=<encoded tag>` — a sibling URL of the generated catalog views. On the deployed site, that resolves to the public searchable interface (the root `index.html`, itself generated from the same structured catalog), with the tag carried as a URL parameter for preselected filtering; the template's header also exposes a plain `./` link labeled "Search catalog". This makes the map a **navigation hub**: browse spatially, then land in a filtered, faceted view. The filtering side of that contract — multi-label AND/OR matching, facets, code-availability filters — is covered in [Searchable Catalog Web UI](12-searchable-catalog-web-ui).

Sources: [docs/landscape.template.html](/docs/landscape.template.html#L2-L4), [test_landscape.py](/tests/test_landscape.py#L10), [architecture.md](/docs/architecture.md#L31-L52)

## The CI Contract: Byte-Identical Reproducibility

`tests/test_landscape.py` enforces three invariants, and all three are load-bearing. First, **tag validity**: every `child.tag` in `config/landscape.json` must exist in the union of tags across all papers — a config typo or a renamed tag fails the suite immediately, so the map can never render a permanently empty leaf. Second, **deep-link integrity**: the exact string `location.href="./?tag="+encodeURIComponent(tag)` must be present in the template, protecting the catalog-navigation contract against regressions. Third, **reproducibility**: the test re-runs `build_landscape.render()` and asserts both committed HTML outputs are byte-identical to a fresh render. The Validate Catalog workflow extends this to "byte-identical rebuilds of every generated view", meaning a stale or hand-edited `landscape.html` fails CI.

Sources: [test_landscape.py](/tests/test_landscape.py#L6-L12), [automation.md](/docs/automation.md#L5-L7)

This contract dictates the maintenance loop. Any change to `data/papers.json` or `config/landscape.json` must be followed by a rebuild of all views — the documented chain runs `build_landscape.py` between the catalog and export generators — then validation and the full test suite:

```bash
python scripts/build_readme.py && python scripts/build_catalog.py && python scripts/build_landscape.py
python scripts/build_exports.py && python scripts/build_facets_doc.py
python scripts/validate_catalog.py && python -m unittest discover -s tests && node tests/test_catalog_ui.cjs
```

> [!TIP]
> Never hand-edit `landscape.html` — not even for a quick visual fix. CI recomputes `render()` and diffs bytes; any manual touch fails the gate. Change the template or config, rebuild, and commit both regenerated outputs together.

Sources: [automation.md](/docs/automation.md#L59-L66), [architecture.md](/docs/architecture.md#L22-L29)

## Extending the Landscape

Adding a topic to the map is a four-step, fully verified loop: (1) ensure at least one paper in `data/papers.json` carries the new tag — the test's `assertIn(c['tag'], tags)` makes an orphan leaf impossible; (2) add a `{name, tag}` child to the appropriate branch in `config/landscape.json`, choosing `side` to balance the left/right columns; (3) run `python scripts/build_landscape.py` to regenerate both artifacts; (4) run the test suite and commit everything in one change so the byte-identical check passes in CI. If a branch grows crowded, remember that counts overlap — a leaf whose tag is a subset of another's (e.g., *JEPA* within *Foundation Model*) intentionally double-counts papers, so merge or rename leaves based on semantics rather than arithmetic.

| Symptom | Likely cause | Fix |
| --- | --- | --- |
| Test fails on `assertIn(c['tag'], tags)` | Config tag not present on any paper | Assign the tag to papers first, or fix the spelling |
| CI fails on byte-identical check | Outputs committed stale, or hand-edited | Re-run `build_landscape.py`, commit fresh outputs |
| Map renders but a leaf shows 0 papers | Tag exists in config and on papers, but case mismatch | Tags are exact-match strings; align casing with `taxonomy.json` |
| Injected script breaks in browser | A new payload bypassed the `</` escape | Route all substitutions through the escaping replace |

For where to go next: the tag semantics behind every leaf are defined in [Topic Taxonomy](7-topic-taxonomy), the richer per-paper filters (task, modality, perturbation type) live in [Evidence-Backed Facets](8-evidence-backed-facets), the sibling generator that maintains the README's paper sections is documented in [Generators & Bilingual README](10-generators-and-bilingual-readme), and the CI gates described above are detailed in [Validation & CI Gates](11-validation-and-ci-gates). To understand how new papers continuously flow into `papers.json` — and therefore into this map's counts — continue with [Publication Watcher Sources](14-publication-watcher-sources).
