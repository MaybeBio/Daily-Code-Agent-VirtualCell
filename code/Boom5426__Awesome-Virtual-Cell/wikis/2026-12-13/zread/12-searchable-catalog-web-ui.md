

The Searchable Catalog Web UI is the public, interactive front door to the Awesome-Virtual-Cell corpus: a single self-contained HTML page that lets readers find papers by free text, topic, year, publication status, five evidence-backed facets, and a three-tier code-availability model — then export exactly what they filtered. It is one of three **generated views** derived from `data/papers.json` (alongside the README and the landscape map), which means the page itself is never hand-edited: it is rebuilt from a template on every catalog change. This page covers the build-time generation contract, the runtime filtering architecture, shareable URL state, client-side exports, and the unusual testing strategy that executes the shipped JavaScript in a Node sandbox.

## Build-Time Rendering: One Template, Three Identical Artifacts

The generator `scripts/build_catalog.py` implements a deliberately minimal rendering strategy — string substitution, no templating engine. It reads the `papers` array from `data/papers.json`, serializes it as compact JSON, escapes `</` to `<\/` to prevent premature script-tag termination, and splices the result into the template in place of the `__PAPERS_JSON__` placeholder. If the placeholder is missing, the build fails fast rather than silently producing a broken page.

```mermaid
flowchart LR
    A["data/papers.json<br/>(Schema v2, 578 papers)"] --> B{"scripts/build_catalog.py<br/>placeholder injection"}
    C["docs/catalog.template.html<br/>__PAPERS_JSON__ + inline CSS/JS"] --> B
    B --> D["docs/catalog.html"]
    B --> E["docs/index.html"]
    B --> F["index.html (repo root)"]
    F --> G["GitHub Pages<br/>public searchable UI"]
```

The critical consequence is that the **root `index.html` is the same searchable catalog**, not a landing page — GitHub Pages serves it directly at the public URL, so visitors land inside the filter interface immediately. All three outputs are byte-identical, and the test suite enforces this parity. Regeneration follows the standard pipeline order: validate first, then build.

```bash
python scripts/validate_catalog.py
python scripts/build_catalog.py
```

Sources: [build_catalog.py](scripts/build_catalog.py#L17-L33), [papers.json](data/papers.json#L1-L5), [architecture.md](docs/architecture.md#L50-L73)

## Runtime Architecture: A Zero-Dependency Single-File Application

The generated page ships **no framework, no external assets, and no network calls**. All styling (CSS custom properties, responsive breakpoints at 820px and 520px) and all logic live inline in `docs/catalog.template.html`, with the dataset baked in as the `PAPERS` constant. The application boots by deriving its own control vocabulary from the data: years are collected and sorted descending, topic tags are unioned across papers, and every advanced-facet dropdown is populated by flattening each paper's `facets` object and deduplicating the values.

| Derived state | Construction | Feeds |
|---|---|---|
| Year options | unique `p.year` values, sorted descending | year dropdown |
| Topic vocabulary | union of all `p.tags` arrays | topic picker, quick chips |
| Facet options | union of all `p.facets[key]` per dimension | five advanced dropdowns |
| Header stats | counts of total / published / `hasCode` / distinct topics | four stat pills |

The client-side **data contract** is the per-paper object defined by Schema v2: identity fields (`id`, `label`, `title`), bibliographic fields (`year`, `venue`, `status`, `doi`, `paper_url`, `preprint_url`), the code-audit pair (`code_url`, `code_status`), provenance fields (`tag_review_basis`, `facet_review_basis`, `code_sources`), and the `facets` map with `task`, `modality`, `perturbation_type`, `generalization`, and `paper_type` arrays. Note an important separation of concerns: `config/facets.json` defines the controlled vocabulary upstream (enforced during validation), but the browser dropdowns are **data-driven** — they reflect what actually exists in the catalog rather than the full config vocabulary.

> [!TIP]
> The UI's filter vocabularies self-adapt to the dataset. Because dropdown options are computed from `PAPERS` at boot time rather than from `config/facets.json`, adding a paper with a new facet value automatically extends the filter interface on the next build — with zero UI code changes, but only for values the validator permitted into the data layer.

Sources: [catalog.template.html](docs/catalog.template.html#L80-L99), [catalog.template.html](docs/catalog.template.html#L84-L91), [facets.json](config/facets.json#L1-L6), [papers.json](data/papers.json#L6-L45)

## The Filtering Pipeline: A Cascading Predicate

Every input event re-runs one pure function, `filteredRows()`, which applies a fixed cascade of predicates over the baked-in dataset before passing survivors to `sortedRows()`. The free-text search builds a **haystack per paper** by joining title, label, venue, DOI, all tags, and all flattened facet values into one lowercased string; every whitespace-separated query term must appear in it (implicit AND). Topic selection uses a `Set` combined by the `match` mode — `all` requires every selected tag, `any` requires at least one.

```mermaid
flowchart LR
    P["All PAPERS"] --> T{"Every search term<br/>hits haystack?"}
    T -- "no" --> X["Excluded"]
    T -- "yes" --> Y{"Year equal?"}
    Y -- "no" --> X
    Y -- "yes" --> S{"Status matches?"}
    S -- "no" --> X
    S -- "yes" --> M{"Topics: all / any"}
    M -- "no" --> X
    M -- "yes" --> F{"All chosen facets<br/>present in p.facets?"}
    F -- "no" --> X
    F -- "yes" --> C{"Code tier satisfied?"}
    C -- "no" --> X
    C -- "yes" --> Z["sortedRows() → render()"]
```

The **code-availability filter** is the most nuanced control because it encodes the audit semantics of the catalog rather than mere link presence. It offers three tiers, implemented by two predicates — `hasCode(p)` and `documented(p)` — that reason over both `code_url` and the `code_status` classification:

| Tier | URL value | Predicate logic | Treats as "no code" |
|---|---|---|---|
| Has a code link | `linked` | `code_url` present AND `code_status` outside the denylist | `not_found`, `related_only`, `release_pending`, `data_only` |
| Documented correspondence | `documented` | `hasCode` AND `code_status` in {`paper_linked`, `repository_linked`} | also excludes `project_match` |
| No established code link | `missing` | `!hasCode(p)` | — |

This three-tier model means a paper citing "the matching project repository" (`project_match`) is *linked but not documented*, keeping audit-grade filtering honest. Once filtered, five sort modes order the result set:

| Mode | `sort` value | Ordering rule |
|---|---|---|
| Recently added (default) | `recent` | `added_at` descending, stable by array position |
| Newest publication | `publication` | year descending, then title A–Z |
| Published first | `published` | published status first, then year descending |
| Code available | `code` | `hasCode` first, then year descending |
| Title A–Z | `title` | lexicographic `localeCompare` |

Sources: [catalog.template.html](docs/catalog.template.html#L130-L142), [catalog.template.html](docs/catalog.template.html#L122-L129), [catalog.template.html](docs/catalog.template.html#L89-L90), [architecture.md](docs/architecture.md#L50-L58)

## Shareable State, Interaction Model, and Accessibility

Every filter combination is serialized into the URL query string via `history.replaceState` — text and single-selects as plain parameters, topics as repeated `?tag=` entries, and defaults (sort `recent`, match `all`) deliberately omitted to keep URLs clean. On load and on every `popstate` event, `loadState()` reverses the mapping, restoring controls and the topic `Set` from `URLSearchParams`. A pragmatic guard skips state serialization under the `file:` protocol, so the page works when opened directly from disk where `replaceState` would throw.

The interaction model is **bidirectional between cards and filters**: clicking a tag button on any paper card toggles that topic into the active selection (with a smooth scroll back to the controls), the quick-filter chips in the hero do the same with `aria-pressed` state, and removable topic pills appear next to the AND/OR selector. Accessibility is wired throughout — labeled inputs, an `aria-live="polite"` results grid, `aria-pressed` toggles, and a `/` keyboard shortcut that focuses the search box whenever focus is outside a form element. Empty result states render a hint ("switch to Match any topic") and disable both export buttons.

| Control | DOM id | URL parameter | Scope |
|---|---|---|---|
| Free-text search | `q` | `q` | title + label + venue + DOI + tags + facets |
| Year | `year` | `year` | exact match |
| Topic picker / chips | `tag`, `quickFilters` | `tag` (repeated) | multi-select, AND/OR via `match` |
| Status | `status` | `status` | `published` / `preprint` |
| Code availability | `code` | `code` | `linked` / `documented` / `missing` |
| Advanced facets | `task` … `paperType` | `task`, `modality`, `perturbation_type`, `generalization`, `paper_type` | one value per dimension |

Sources: [catalog.template.html](docs/catalog.template.html#L100-L121), [catalog.template.html](docs/catalog.template.html#L164-L171), [catalog.template.html](docs/catalog.template.html#L187-L188), [catalog.template.html](docs/catalog.template.html#L49-L77)

## Client-Side Exports: Filtered CSV and BibTeX

Beyond the build-time exports generated by `build_exports.py` (see [Exports: CSV & BibTeX](18-exports-csv-and-bibtex)), the UI generates downloads **in the browser** from the currently filtered and sorted rows — the same `filteredRows()` result displayed on screen. The CSV writer emits 21 fixed columns, joining multi-valued tags and facets with pipes and applying standard CSV quoting. The BibTeX writer chooses `@article` for published work and `@misc` otherwise, maps `venue` to `journal` or `howpublished` accordingly, and escapes LaTeX-special characters.

| Aspect | UI filtered export | Repository export (`exports/`) |
|---|---|---|
| Scope | current filtered/sorted rows only | complete catalog |
| Trigger | button click → `Blob` + `URL.createObjectURL` download | build pipeline |
| Multi-values | pipe-joined within cells | per schema convention |
| Entry key | paper `id` (e.g., `nov26-comm-sis`) | same `id` namespace |

Sources: [catalog.template.html](docs/catalog.template.html#L172-L186), [architecture.md](docs/architecture.md#L93-L95)

## Rendering Guardrails: Escaping and URL Whitelisting

Because every paper field is interpolated into HTML strings, the template funnels all dynamic content through a single escape helper that neutralizes `&`, `<`, `>`, `"`, and `'`. Link rendering adds a second guardrail: the `link()` helper returns an empty string unless the URL matches `^https?:\/\//i`, which structurally excludes `javascript:` and other dangerous schemes from paper links, DOI anchors, and code links alike. Card rendering also encodes provenance visually — the `tag_review_basis` field surfaces a tooltip distinguishing "Provisional classification from title and metadata" from classification "from abstract or substantive project documentation", and `project_match` code links are labeled "Code (project)" with an explanatory tooltip so audit semantics stay visible to readers.

Sources: [catalog.template.html](docs/catalog.template.html#L83), [catalog.template.html](docs/catalog.template.html#L143-L146), [catalog.template.html](docs/catalog.template.html#L147-L163)

## Testing Strategy: Executing the Shipped Artifact in a Node Sandbox

The test suite takes an unusual and rigorous approach: instead of testing the template, `tests/test_catalog_ui.cjs` extracts the `<script>` block **from the generated root `index.html`** and executes it inside a Node `vm` context equipped with minimal DOM stubs (`getElementById` returning mock elements that record event handlers, stubbed `location` seeded with a query string, stubbed `history` and `window`). This means the tests validate exactly the JavaScript that ships to users — template edits that break the build or drift between the three outputs fail immediately, because the suite also asserts byte equality across `index.html`, `docs/index.html`, and `docs/catalog.html`.

```mermaid
flowchart TD
    A["Read generated index.html"] --> B["Extract script block"]
    B --> C["vm.createContext with DOM stubs<br/>location = '?tag=Perturbation&tag=Multimodal'"]
    C --> D["vm.runInContext: boot + bind handlers"]
    D --> E["Drive state via els + evaluate()"]
    E --> F["Assert filtering, exports, parity, XSS guards"]
```

The coverage matrix below maps each UI behavior to its verification:

| Behavior | Test verification |
|---|---|
| URL state restore | `?tag=Perturbation&tag=Multimodal` seeds the selection `Set` before first render |
| AND/OR topic semantics | `any`-mode result count must be ≥ `all`-mode count |
| Facet filtering | `task=Intervention Design` and `generalization=Cross-Species` subset assertions |
| Free-text search | every returned row's haystack contains the query term |
| Code-tier semantics | synthetic fixtures prove each denylist status defeats `hasCode`/`documented` |
| Audit regressions | specific paper IDs pinned as linked (e.g., `regformer`) vs unlinked (e.g., `biom-jepa`) |
| Empty state | export buttons disabled when zero rows match |
| Export content | CSV contains `code_status` and `facet_review_basis`; BibTeX entry count equals `paper_count` |
| XSS guard | `link("bad", "javascript:alert(1)")` returns the empty string |
| Output parity | all three generated HTML files byte-identical |

> [!TIP]
> Testing the **generated artifact** rather than the source template is what makes this suite trustworthy: it simultaneously verifies runtime behavior, catches placeholder-substitution failures, and enforces the three-file parity invariant — three failure classes a template-level test would miss entirely.

Sources: [test_catalog_ui.cjs](tests/test_catalog_ui.cjs#L1-L17), [test_catalog_ui.cjs](tests/test_catalog_ui.cjs#L18-L36), [test_catalog_ui.cjs](tests/test_catalog_ui.cjs#L37-L51)

## Operating the UI Locally

Because the page is fully static with no fetch layer, local preview requires only a static server from the repository root (the direct file path also works — the `file:` protocol guard handles it):

```bash
python -m http.server 8000
# open http://localhost:8000/docs/
```

The operational loop for UI-affecting changes is: edit `docs/catalog.template.html` or `data/papers.json` → run `python scripts/validate_catalog.py` → run `python scripts/build_catalog.py` → run `node tests/test_catalog_ui.cjs` → commit all three regenerated HTML files together with the source change. Data-layer changes flow through the full pipeline described in [Validation & CI Gates](11-validation-and-ci-gates), and per-field semantics are specified in [Paper Catalog Schema v2](6-paper-catalog-schema-v2) and [Evidence-Backed Facets](8-evidence-backed-facets).

For the complementary visualization of the same dataset — an interactive SVG mind map with zoom, pan, and filtered deep links back into this catalog — continue to [Interactive Landscape Map](13-interactive-landscape-map).
