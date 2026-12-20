

Every prediction this server returns is a list of gene symbols and numbers — which is meaningless unless you can find out what those genes are and how much real data stands behind the model. This page documents the two features that answer exactly those questions: the **gene card** (a one-gene encyclopedia fetched live from NCBI Gene via MyGene.info) and the **live sources panel** (real, public numbers about the model and its training corpora). Both live in one small, heavily cached server module, `server/sources.py`, and are surfaced by two FastAPI routes and a pair of frontend views. By the end you will know where the data comes from, how caching and failure handling work, and how the page renders it.

Sources: [sources.py](server/sources.py#L1-L9), [live.js](src/live.js#L308-L319)

## Two Reality Anchors for a Prediction Page

The model returns ranked gene lists, but the app is written for people who are not necessarily biologists. After a run, the "What to do with it" guidance explicitly tells visitors: *"Read the genes: tap a name to see what it does, then ask whether that fits the effect you expect."* That tap opens a **gene card** — the official scientific description of the gene, not OpenCell's own wording. Before any run, the form card shows a **"Real data behind the model"** receipt: how many human cells are in CZ CELLxGENE Discover, how many cells are in the Tahoe-100M drug screen, and how many downloads `google/cellgemma-e4b` has. Together these ground an abstract prediction in verifiable public data.

Both features share one design decision: the **server fetches, not the browser**. The module docstring states this directly — live numbers are "fetched server-side and cached," from three public, read-only sources plus one per-gene lookup. This gives OpenCell one place to cache (the numbers barely change hour to hour), one polite User-Agent string, and no browser CORS or rate-limit surprises.

Sources: [sources.py](server/sources.py#L1-L9), [live-utils.js](src/live-utils.js#L285-L299)

## Architecture at a Glance

The whole feature is a straight pipeline: frontend views call a small API client, the client hits two FastAPI routes, and each route delegates to `sources.py`, which fronts public web APIs with an in-memory, one-hour cache. The diagram below shows the full path; note that both routes work **without the model loaded** — they only need outbound internet access.

```mermaid
flowchart LR
    subgraph browser["Browser — live panel (src/live.js)"]
        SV["sourcesView — 'Real data behind the model'"]
        CV["cardView — one gene card"]
    end
    subgraph client["API client (src/api.js)"]
        AS["sources() — 60 s timeout"]
        AG["gene(symbol) — 25 s timeout"]
    end
    subgraph srv["Model server (server/server.py)"]
        R1["GET /sources"]
        R2["GET /gene/:symbol + symbol validation"]
        K1["_cache — per source, TTL 1 h"]
        K2["_gene_cache — per symbol, TTL 1 h"]
    end
    subgraph web["Public read-only sources"]
        P1["Hugging Face model API — google/cellgemma-e4b"]
        P2["Hugging Face datasets API — Tahoe-100M size"]
        P3["CZ CELLxGENE Discover — dataset index"]
        P4["MyGene.info — NCBI Gene lookups"]
    end
    SV --> AS --> R1 --> K1
    K1 --> P1
    K1 --> P2
    K1 --> P3
    CV --> AG --> R2 --> K2 --> P4
```

On the client side, `createClient` exposes two dedicated methods with unusually long timeouts — 60 seconds for `/sources` (the CELLxGENE index is large) and 25 seconds for `/gene/...` — against the 15-second default. The response shape is a plain dict/JSON object, which keeps the frontend rendering code trivial.

Sources: [api.js](src/api.js#L74-L78), [api.js](src/api.js#L35-L44), [server.py](server/server.py#L182-L200)

## The Three Live Sources

Each source gets its own **pure parser function** — a function that takes the saved JSON payload and returns only the fields the panel needs. Purity is deliberate: the tests can replay saved payloads without touching the network. The table below summarizes what is fetched and what is extracted.

| Key | Public source (read-only) | What the parser extracts |
|---|---|---|
| `model` | Hugging Face model API for `google/cellgemma-e4b` | id, downloads, likes, last-modified, created-at, license, number of files |
| `tahoe` | Hugging Face datasets-server `size` endpoint for `tahoebio/Tahoe-100M` | total rows, **cells** = `num_rows` of the `expression_data` config, original bytes |
| `cellxgene` | CZ CELLxGENE Discover dataset index | dataset count; cell counts summed over **Homo sapiens** entries only (total and primary cells) |

The Tahoe parser is the most interesting: the dataset size response contains several configs, and `parse_tahoe` deliberately picks the `expression_data` config's row count as the "cells" figure — the number the panel displays as the fine-tuning drug screen's scale. The CELLxGENE parser filters entries whose `organism` labels include `Homo sapiens`, so mouse rows never inflate the human count. All three are gathered by `all_sources()`, which adds one UTC `fetched_at` timestamp for the whole snapshot.

Sources: [sources.py](server/sources.py#L20-L24), [sources.py](server/sources.py#L33-L58), [sources.py](server/sources.py#L77-L83), [test_sources.py](server/tests/test_sources.py#L20-L28)

## One Caching Pattern, Two Uses

`sources.py` implements the same cache discipline twice, with the same 1-hour TTL (`TTL = 3600`) and the same graceful-degradation philosophy. In-memory dicts hold entries keyed by source name or uppercase gene symbol; every check is timestamp-based and testable, because the fetch function and the clock are both injectable parameters.

| Behavior | Aggregate sources (`_get`) | Gene card (`gene_card`) |
|---|---|---|
| Cache key | `"model"` / `"tahoe"` / `"cellxgene"` | `symbol.upper()` |
| TTL | 3600 s | 3600 s |
| Failure while cache is warm | serves old value, flags `stale: true` | serves old card |
| Failure with nothing cached | returns `{ok: false, error: ...}` — **never raises** | **raises** (the route turns this into HTTP 503) |
| Unknown / missing data | — | caches `None` (negative caching) |
| Extra metadata | `cached`, `stale` flags | `fetched_at` timestamp |

The `_get` docstring-worthy comment says it plainly: *"a source being down must not break the page."* The sources panel therefore always renders something — either fresh numbers, cached numbers, or a per-item "Could not be reached" line. The gene card uses the opposite convention on a cold outage (raise), because a card cannot be faked; the route layer catches that and answers 503.

> [!TIP]
> The `fetch` and `now` parameters of `gene_card` and `_get` exist purely for tests: tests inject a fake fetcher and a fixed clock, so cache behavior is verified deterministically without monkeypatching time.

Sources: [sources.py](server/sources.py#L16-L21), [sources.py](server/sources.py#L61-L74), [sources.py](server/sources.py#L122-L138)

## The Gene Card Data Contract

A gene card is one MyGene.info query away. The URL template requests exactly the fields the card shows: `symbol, name, summary, type_of_gene, map_location, entrezgene, ensembl.gene`, for human, top hit only.

| Field | Meaning | Example (MYC) |
|---|---|---|
| `symbol` | Official gene symbol | `MYC` |
| `name` | Full official name | `MYC proto-oncogene, bHLH transcription factor` |
| `summary` | NCBI description, ≤ 420 chars, cut at a sentence end, source tag stripped | "This gene is a proto-oncogene. It plays a role in cell cycle progression…" |
| `type` | `type_of_gene` | `protein-coding` |
| `location` | Cytogenetic map location | `8q24.21` |
| `entrez` | NCBI Gene ID (as string) | `4609` |
| `ensembl` | Ensembl gene ID (first element if a list is returned) | `ENSG00000136997` |
| `source` / `source_url` | Attribution and deep link | `NCBI Gene, through MyGene.info` → `https://www.ncbi.nlm.nih.gov/gene/4609` |
| `fetched_at` | When the server fetched it (UTC) | `2026-01-15T10:00:00Z` |

Three parsing rules deserve attention. First, `trim_summary` removes the trailing `[provided by RefSeq, …]` tag and cuts at a **sentence boundary** so a description "never stops mid-thought" — falling back to a word boundary plus ellipsis only when no sentence end is found. Second, **aliases are rejected**: MyGene.info may answer a query for `P53` with a hit whose official symbol is `TP53`; `parse_gene` compares the returned symbol with the requested one, case-insensitively, and returns `None` on mismatch, so the visitor is told the gene was not found rather than silently shown a different gene. Third, the Ensembl field is normalized because MyGene.info sometimes returns a list rather than a dict — the first element wins.

> [!TIP]
> `gene_card` also performs **negative caching**: a `None` result (unknown symbol) is stored in the cache like any other value. A visitor mistyping gene names repeatedly costs the upstream source nothing beyond the first miss within the TTL.

Sources: [sources.py](server/sources.py#L87-L88), [sources.py](server/sources.py#L91-L99), [sources.py](server/sources.py#L102-L119), [test_sources.py](server/tests/test_sources.py#L116-L118)

## Serving the Endpoints

Two routes in `server/server.py` expose this machinery, plus a sibling `/genes` endpoint that serves a different purpose (the knowledge-graph gene list used to build perturbation prompts — covered in [Prompt Building & Output Parsing](15-prompt-building-and-output-parsing)).

| Route | Access key required? | Model loaded required? | Returns |
|---|---|---|---|
| `GET /sources` | Yes (Bearer) | No | `sources.all_sources()` snapshot |
| `GET /gene/{symbol}` | Yes (Bearer) | No | One gene card, or 404/422/503 |
| `GET /genes?q=&limit=` | Yes (Bearer) | Yes (`_need_ready()`) | Prefix-searched KG gene names, limit ≤ 200 |

Notice the docstring on the gene route: *"Works without the model."* Neither `/sources` nor `/gene/{symbol}` calls `_need_ready()`, so they answer even while the GPU model is still loading or failed to load — the only thing they need is outbound internet and a valid access key (the same Bearer scheme every model-server route uses; key management is covered in [Access Guard & Rate Limits](17-access-guard-and-rate-limits)).

The route wraps `sources.gene_card` with three explicit error mappings, and the symbol itself is pre-validated against `GENE_RE` (`^[A-Z0-9][A-Z0-9\-\.]{0,24}$`) before any network call:

| Situation | HTTP response | Detail message |
|---|---|---|
| Symbol fails the gene-symbol regex | `422` | "'…' does not look like a gene name." |
| Valid symbol, unknown or alias-only | `404` | "No gene called X was found." |
| MyGene.info unreachable, nothing cached | `503` | "The public gene source could not be reached. Try again in a moment." |
| MyGene.info unreachable, cached copy exists | `200` | Stale card served silently |

You can try both endpoints directly once the server is running on its default port 8811:

```bash
curl -H "Authorization: Bearer $CELLGEMMA_KEY" http://localhost:8811/sources
curl -H "Authorization: Bearer $CELLGEMMA_KEY" http://localhost:8811/gene/MYC
```

Sources: [server.py](server/server.py#L182-L185), [server.py](server/server.py#L188-L200), [server.py](server/server.py#L202-L209), [core.py](server/core.py#L33), [core.py](server/core.py#L161-L162)

## Rendering on the Page: Sources Panel and Gene Card

The frontend fetches both features **lazily and non-blockingly**. When the live panel enters, it first checks `/health` and loads datasets; only then does it fire the `/sources` request without awaiting it — the form renders immediately, and the panel fills in (or skeleton-spins, or reports unreachable) when the answer lands. Both fetch results live in the panel's state object (`S.sources`, `S.sourcesErr`, `S.card`) and drive re-renders.

```mermaid
flowchart TD
    A["Visitor taps a gene name<br/>in a result bar or the ranked list"] --> B["openGene(symbol)<br/>S.card = loading"]
    B --> C["Skeleton card with progress lines"]
    B --> D["api.gene(symbol) — 25 s timeout"]
    D -->|"200 card JSON"| E["cardView renders: symbol, full name,<br/>summary, kind, chromosome, protein location,<br/>predicted change, NCBI source link"]
    D -->|"404 unknown symbol"| F["Error card: no entry for this symbol"]
    D -->|"422 malformed / 503 source down"| F
    E --> G["Left pane switches to the ranked<br/>gene list so you can jump between genes"]
    G -->|"tap another gene"| A
```

The **sources panel** (`sourcesView`) has four states, all styled as a small "receipt": an error message when the fetch failed entirely, a skeleton while in flight, the three-item list when data arrives, and a per-item `"Could not be reached"` line for any individual source whose `ok` flag is false. Each item explains *why* the number matters — e.g., CELLxGENE cells are what "CellGemma learned what a normal cell looks like" from, Tahoe-100M is the drug screen it was fine-tuned on — and a footer note reminds visitors the control cells are real cells shipped with the model, not simulations. Numbers are humanized by `fmtCount` (318,627,124 → "318.6 million").

The **gene card** (`cardView`) is the richer of the two. Its three states are loading (skeleton lines plus a screen-reader status), error (`role="alert"`), and data. In the data state it combines the server card with two client-side enrichments:

- **"Where the gene sits"** — derived from the card's `location` field: genes with an `MT-` symbol prefix or `MT` location are labeled "Mitochondrial DNA, in the mitochondria"; anything else becomes "Chromosome 8q24.21, in the nucleus"; missing location falls back to "In the nucleus."
- **"Where its protein works"** — supplied by the injected `placeOf` callback, which looks the gene up in a build-time table of protein subcellular locations. That table is produced by `scripts/build-locations.mjs` from Human Protein Atlas (CC BY 4.0) with UniProt filling gaps, encoded as compact integers by `src/locations.js`; the card shows the main compartment, any secondary compartments, and the data source.
- **"Predicted change"** — if the gene appears in the current run's `top_changes` (up or down), the card shows its predicted log-fold change with direction, directly linking the encyclopedia entry to the prediction.

The footer always credits the source ("This is the official scientific description, not our wording") with a link to NCBI Gene and the fetch date as hover text. Meanwhile the left pane swaps the run summary for a ranked gene list (`geneList`) with the open gene highlighted, so a visitor can walk down the prediction one gene at a time. Every gene button — in result bars and in this list — carries a `data-gene` attribute that the panel's click handler routes to `openGene`; the same signal is forwarded through the `onGene` callback so the 3D cell can react (that visualization belongs to [Gene Dots & Chromosome Mapping](9-gene-dots-and-chromosome-mapping)). In hosted mode the panel works unchanged — the same client calls are simply aimed at the hosted base URL (see [Hosted Mode & Session Gate](13-hosted-mode-and-session-gate)).

Sources: [live.js](src/live.js#L25-L31), [live.js](src/live.js#L37-L57), [live.js](src/live.js#L275-L294), [live.js](src/live.js#L295-L300), [live.js](src/live.js#L308-L319), [live.js](src/live.js#L336-L349), [live.js](src/live.js#L380-L381), [live.js](src/live.js#L207), [live-utils.js](src/live-utils.js#L104-L112), [locations.js](src/locations.js#L1-L8), [locations.js](src/locations.js#L50-L63)

## What the Tests Pin Down

`server/tests/test_sources.py` is the executable specification of everything above, organized in three layers: pure-parser tests against saved payloads, cache-behavior tests with injected clocks and fake fetchers, and one opt-in real-network test.

| Test group | What it verifies | Lines |
|---|---|---|
| Parser tests (`parse_model`, `parse_tahoe`, `parse_cellxgene`) | Field extraction, missing-field tolerance, `expression_data` config selection, human-only counting | [test_sources.py](server/tests/test_sources.py#L8-L42) |
| Aggregate cache tests | One fetch within TTL, refetch after TTL, failure reported as `ok: false` without raising, stale-serve on outage | [test_sources.py](server/tests/test_sources.py#L52-L83) |
| Snapshot shape | `all_sources()` returns exactly `fetched_at`, `model`, `tahoe`, `cellxgene` | [test_sources.py](server/tests/test_sources.py#L86-L89) |
| Real-network test (`@pytest.mark.network`) | Model downloads > 0, Tahoe cells > 90M, human CELLxGENE cells > 100M | [test_sources.py](server/tests/test_sources.py#L92-L97) |
| Gene-card parser tests | Card fields, source-tag stripping, **alias rejection** (`P53` ≠ `TP53`), no-hit and junk payloads, Ensembl-list normalization, sentence-boundary trimming | [test_sources.py](server/tests/test_sources.py#L106-L139) |
| Gene-card cache tests | Cache hit within TTL, stale-serve beats failing, raise when cold and down, unknown symbols remembered | [test_sources.py](server/tests/test_sources.py#L142-L166) |

The autouse `clean_cache` fixture clears the module-level cache around every test, keeping runs isolated. Marker usage follows the repository-wide convention described in [Python Test Layers & Markers](29-python-test-layers-and-markers), and the browser-side assertions on `data-testid="sources"` and `data-testid="gene-card"` belong to the Playwright suite covered in [Browser & Unit Test Suite](28-browser-and-unit-test-suite).

Sources: [test_sources.py](server/tests/test_sources.py#L45-L49), [test_sources.py](server/tests/test_sources.py#L100-L104)

## Key Takeaways and Where to Go Next

Gene Cards & Live Sources is deliberately the simplest subsystem in the model server — no GPU, no model weight, no rate-limited generation — yet it demonstrates the patterns the rest of the codebase relies on: pure parsers that can be tested against saved payloads, one-hour TTL caching keyed by a stable identifier, stale-on-outage serving, negative caching, and error mapping from Python exceptions to precise HTTP status codes. On the frontend, the same pattern appears as non-blocking fetches with skeleton, data, and error render states, plus progressive enrichment of raw API data (chromosome phrasing, protein location) done client-side.

Where to go next in the catalog:

- The upstream context for these endpoints: [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving) and key enforcement in [Access Guard & Rate Limits](17-access-guard-and-rate-limits).
- How the gene symbols on a card are chosen: [Live Run Pipeline & Results](14-live-run-pipeline-and-results) and [Prompt Building & Output Parsing](15-prompt-building-and-output-parsing) (including the sibling `/genes` endpoint's knowledge-graph sentences).
- The visual counterpart of the gene card: [Gene Dots & Chromosome Mapping](9-gene-dots-and-chromosome-mapping).
- Continuing the Model Server tour: [Google Sign-In & Session Tokens](19-google-sign-in-and-session-tokens).
