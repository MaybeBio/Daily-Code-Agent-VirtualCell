

A repository that tracks 578 papers cannot afford hand-edited lists: counts drift, years fall out of order, and two languages diverge. This page explains how Awesome-Virtual-Cell solves that problem with a **generator-driven README pipeline**: `data/papers.json` is the single structured source of truth, `scripts/build_readme.py` deterministically re-renders the human-facing views, and a deliberately asymmetric bilingual design (a full English catalog + a compact Chinese navigation index) keeps both languages in sync from one dataset. We cover the marker-block replacement mechanism, the three generated regions, entry rendering, the bilingual contract and its tests, the two discovery updaters that feed the pipeline, and the `--check` drift detection that CI enforces.

Sources: [README.md](README.md#L73-L77), [architecture.md](docs/architecture.md#L26-L31)

## Position in the Build Pipeline

The repository's architecture separates **content**, **discovery**, **rendering**, **validation**, and **delivery**. README generation sits in the rendering layer: it consumes structured data and produces Markdown, but never stores rendered Markdown back into the data layer. The documented build order runs the validator first, then the README generator, then the other view builders (catalog HTML, landscape map, exports, facets doc):

```bash
python scripts/validate_catalog.py
python scripts/build_readme.py
python scripts/build_catalog.py
python scripts/build_landscape.py
python scripts/build_exports.py
python scripts/build_facets_doc.py
```

The flowchart below uses Mermaid `flowchart TD` notation (top-down boxes with labeled arrows; `-.` dashed lines denote check-only relationships). It shows how `build_readme.py` fans one dataset out into two language facades:

```mermaid
flowchart TD
    subgraph SOURCES["Structured data layer"]
        P["data/papers.json (schema v2)"]
        C["data/challenges.json (schema v1)"]
    end
    subgraph GEN["scripts/build_readme.py"]
        R["render(): year-grouped paper list"]
        CH["render_challenges(): live table"]
        CN["render_recent_cn(): latest batch index"]
        RB["replace_block(): marker-region swap"]
    end
    P --> R
    P --> CN
    C --> CH
    R --> RB
    CH --> RB
    CN --> RB
    RB --> EN["README.md: RESEARCH-PAPERS + LIVE-CHALLENGES regions"]
    RB --> ZH["README_CN.md: RECENT-PAPERS-CN region"]
    EN -. "--check: byte-compare" .-> CI["CI: drift gate"]
    ZH -. "--check: byte-compare" .-> CI
```

Two schema guards sit at the entry of this pipeline: `load_papers()` refuses to run unless `data/papers.json` declares `schema_version == 2`, and `load_challenges()` requires `schema_version == 1`. A wrong-shaped dataset fails loudly instead of silently regenerating a wrong README.

Sources: [architecture.md](docs/architecture.md#L3-L48), [build_readme.py](scripts/build_readme.py#L29-L33), [build_readme.py](scripts/build_readme.py#L141-L145)

## The Marker-Block Contract

The generator never rewrites the whole README. Instead, hand-written prose (intro, reading tracks, news log) and machine-generated regions coexist, separated by HTML comment markers embedded in the files themselves:

| Generated region | Marker pair | Lives in | Renderer | Input |
| --- | --- | --- | --- | --- |
| Research Papers (full catalog) | `<!-- GENERATED:RESEARCH-PAPERS:START/END -->` | README.md | `render()` | `data/papers.json` |
| Live challenges table | `<!-- GENERATED:LIVE-CHALLENGES:START/END -->` | README.md | `render_challenges()` | `data/challenges.json` |
| Chinese latest-papers index | `<!-- GENERATED:RECENT-PAPERS-CN:START/END -->` | README_CN.md | `render_recent_cn()` | `data/papers.json` |

Sources: [build_readme.py](scripts/build_readme.py#L17-L23), [README.md](README.md#L54-L58), [README.md](README.md#L73-L75), [README_CN.md](README_CN.md#L54-L96)

The swap itself is a three-line primitive, `replace_block()`: split the document at the START marker, split the remainder at the END marker, and reassemble with fresh generated content in between. Crucially, if either marker is missing, it raises `SystemExit` — the build refuses to proceed rather than guessing where content belongs. This turns the comment markers into an enforced contract between manual editing and automation.

> [!TIP]
> Marker integrity is enforced by failure, not convention: deleting a `GENERATED:...` marker pair from a README does not just produce a cosmetic diff — it makes `build_readme.py` exit immediately with "Generated ... markers are missing from README.md". This is why hand-edits inside generated regions cannot silently survive a rebuild.

Sources: [build_readme.py](scripts/build_readme.py#L181-L186)

In its default mode, `main()` regenerates all three regions and writes both files; the Chinese README is always processed in the same run as the English one, which structurally guarantees the two languages are refreshed together.

Sources: [build_readme.py](scripts/build_readme.py#L193-L219)

## Rendering the English Catalog

The full English region is a year-grouped list. `render()` groups papers by year, sorts years descending, builds a navigation line with per-year counts (`**578 papers** · [2026 (428)](#2026) · ...`), and emits a stable year anchor (`<a id="2026"></a>`) before each `### 🗓️ YYYY — N papers` heading. Those anchors are load-bearing: the auto-updater later inserts new entries directly beneath them, so renderer and updater agree on the same structural vocabulary.

Sources: [build_readme.py](scripts/build_readme.py#L83-L95), [README.md](README.md#L75-L80)

Each entry is one Markdown line produced by `render_entry()`. Decomposing a real entry (`- **[CoMM / SIS]** \`[Foundation Model]\` \`[Multimodal]\` ... (**Nature Machine Intelligence 2026**) [[paper](...)] [[code](...)] ![GitHub stars](...)`) against the code:

| Entry component | Source field | Code behavior |
| --- | --- | --- |
| `**[Label]**` | `paper.label` | Optional; bold model/dataset name |
| `` `[Tag]` `` | `paper.tags[]` | One inline-code chip per topic tag |
| Title + venue | `title`, `venue`, `year` | Venue falls back to `"Unknown venue"` if absent |
| `[[paper]]` / `[[preprint]]` | `paper_url`, `preprint_url` | Status-appropriate primary link |
| `[[code]]` or `[[code (project)]]` | `code_url`, `code_status` | Label upgrades to `code (project)` for `project_match` |
| `![GitHub stars]` shield | `code_url` parsed to `owner/repo` | Star badge auto-attached for GitHub repos |
| Extra `[[label]]` links | `paper.links[]` | Arbitrary labeled resources (datasets, project pages) |

Sources: [build_readme.py](scripts/build_readme.py#L43-L68), [build_readme.py](scripts/build_readme.py#L36-L40)

The function is deliberately the only place entry formatting lives — the test suite asserts against it directly (`test_render_entry_uses_structured_fields`), and the v2 updater reuses the same discovery module's formatting conventions, so catalog, README, and tests reference one renderer.

Sources: [test_auto_update_readme.py](tests/test_auto_update_readme.py#L57-L70)

## Rendering the Live Challenges Region

`render_challenges()` handles an empty state explicitly ("**Live challenges**: none open right now.") and otherwise emits a four-column table (Challenge, Phase now, Next milestone, Final call) from `data/challenges.json`, prefixed with a human-readable "checked on" date derived from the oldest `checked_on` value.

Sources: [build_readme.py](scripts/build_readme.py#L148-L158), [README.md](README.md#L54-L58)

A second function, `challenge_warnings()`, implements a staleness policy that **warns but never fails**: it flags challenges whose last milestone has already passed (prompting a move to the update log), rows not re-checked within `stale_after_days`, and milestones that passed after the last check. On GitHub Actions the messages are prefixed with `::warning::` so they surface as annotations; locally they print as `WARN:`. This design keeps a stale challenge from blocking a paper-only rebuild while still making staleness visible in CI.

Sources: [build_readme.py](scripts/build_readme.py#L161-L178), [build_readme.py](scripts/build_readme.py#L204-L206)

## The Bilingual README: One Catalog, Two Facades

The bilingual design is the most consequential architectural decision on this page, and it is stated explicitly in README_CN.md itself: the Chinese version is positioned as a **navigation entry (中文导航入口)**, not a translation of the list. Because the full catalog is machine-generated and continuously updated, maintaining a second full Chinese long-list would guarantee eventual divergence — so the English README plus the online searchable catalog remain the only complete versions. The consequence is visible in file size: `README.md` is ~1,754 lines; `README_CN.md` is ~233 lines.

Sources: [README_CN.md](README_CN.md#L31-L32), [README_CN.md](README_CN.md#L50-L53)

The Chinese file still carries a generated region, but a different one: `render_recent_cn()` selects every paper whose `added_at` equals the **latest single ingestion date** (the whole most-recent batch, not an arbitrary top-N) and renders it as two compact tables split by publication status — 正式发表 vs 预印本（未经同行评审） — with a summary line counting papers, statuses, and verified-code items. Title, journal, and model names intentionally stay in their original language per the stated policy.

Sources: [build_readme.py](scripts/build_readme.py#L99-L139), [README_CN.md](README_CN.md#L56-L96)

Code availability is rendered with a three-state policy that never overclaims:

| `papers.json` state | Chinese rendering |
| --- | --- |
| `code_url` pointing to a GitHub repo | `[GitHub](url)` |
| `code_url` that is not a GitHub link | `[代码](url)` |
| `code_status == "release_pending"` | plain text `代码待公开` |
| no code and not release-pending | plain text `未核实公开代码` |

Sources: [build_readme.py](scripts/build_readme.py#L127-L137)

The sync invariant is test-enforced, not aspirational. `test_readme_cn.py` extracts the block between `CN_START`/`CN_END` from the actual file and asserts it **byte-equals** `render_recent_cn(papers)` computed fresh from the JSON; further tests assert every latest-batch paper (title, code URL, or pending-code notice) appears. Notably, one test pins a specific paper (`nov26-lingocell`) whose `code_status` is `release_pending`, guarding against regressions that would present unreleased code as available.

Sources: [test_readme_cn.py](tests/test_readme_cn.py#L1-L41)

> [!TIP]
> When evaluating bilingual awesome-lists, note this repo's asymmetric pattern: translate *navigation and guidance*, generate *data* once. The Chinese README even deep-links its paper/dataset/challenge anchors back into the English README (`README.md#research-papers`), spending links instead of duplicating content.

One observed inconsistency worth a maintainer's glance: the language-switcher badge at the top of the English README links to `README.zh-CN.md`, while the file on disk is named `README_CN.md`.

Sources: [README.md](README.md#L4-L9), [README_CN.md](README_CN.md#L20-L29)

## The Discovery Updaters: Markdown-First vs. Data-First

Two scripts automate *finding* papers; they differ by which layer they write to. The diagram (Mermaid `flowchart LR`, left-to-right) shows how the legacy module was absorbed into the v2 pipeline as a reusable discovery library:

```mermaid
flowchart LR
    RULES["config/auto_update_rules.json"] --> LEG
    API["CrossRef API + seeded_manual_candidates()"] --> LEG
    LEG["auto_update_readme.py: discovery"]
    LEG --> DED["dedupe_candidates()"]
    DED --> INS["apply_candidates(): anchor insertion"]
    INS --> RM["README.md (markdown-first, legacy path)"]
    LEG --> V2["auto_update_catalog.py: imports discovery + all builders"]
    V2 --> REC["candidate_to_record(): schema v2 record"]
    REC --> PJ["data/papers.json"]
    PJ --> BR["build_readme.py re-render"]
    BR --> RM2["README.md + README_CN.md"]
```

The legacy script, `auto_update_readme.py`, models a paper as a `Candidate` dataclass carrying `dedupe_keys()` — normalized forms of the title, label, DOI, and all links — so deduplication survives URL scheme and punctuation differences. Discovery merges two sources: `seeded_manual_candidates()` (a curated list of foundational entries) and `crossref_candidates()`, which runs the configured CrossRef queries, filters by a 180-day publication cutoff, requires the venue to start with an allowlisted name, and requires both a topic keyword and a domain keyword to hit the title.

Sources: [auto_update_readme.py](scripts/auto_update_readme.py#L31-L55), [auto_update_readme.py](scripts/auto_update_readme.py#L197-L245), [auto_update_readme.py](scripts/auto_update_readme.py#L256-L364)

Candidate acceptance is entirely rule-driven from `config/auto_update_rules.json`:

| Rule key | Purpose | Contents |
| --- | --- | --- |
| `crossref_queries` | What to search | 6 curated queries (e.g., "virtual cell perturbation") |
| `crossref_venue_allowlist` | Where it may appear | 13 venues (Nature*, Cell*, Science) |
| `topic_keywords` + `domain_keywords` | Both must match title | Topic: perturb/crispr/spatial…; Domain: cell/omics/gene… |
| `tag_rules` | Title keyword → topic tag | e.g., "crispr" → `Perturbation`; "morpholog" → `Morphology` |
| `max_additions_per_run` | Blast-radius cap | `10` per run |

Sources: [auto_update_rules.json](config/auto_update_rules.json#L1-L85), [auto_update_readme.py](scripts/auto_update_readme.py#L120-L157)

Insertion is structural, not positional: research candidates are spliced immediately after the matching `### {year}` heading (the same anchors `render()` emits), datasets after the `### Datasets` anchor, historical works after the `## Historical and Foundational Works` anchor. Candidates are applied in a deterministic order — section (research → datasets → historical), then year descending, then title — so reruns are stable. The run also writes `auto_update_summary.md`, a review document that labels the output a **draft** PR and asks maintainers to verify relevance, metadata, and placement before merging.

Sources: [auto_update_readme.py](scripts/auto_update_readme.py#L379-L420), [auto_update_readme.py](scripts/auto_update_readme.py#L423-L461)

The v2 script, `auto_update_catalog.py`, wraps the same discovery module but redirects the write target to the data layer: `candidate_to_record()` converts a `Candidate` into a full schema v2 record — inferring `published`/`preprint` status from the venue, splitting `paper_url` vs `preprint_url`, and initializing empty, explicitly `unreviewed` facets and review-basis fields — then `merge_records()` prepends new records and recomputes `paper_count`. After that, the standard builder chain (including `build_readme`) re-renders every view from the JSON. The test suite locks this contract in both directions: dedupe must work against structured catalog keys, a candidate must become a schema v2 record with empty facets, and every seeded research candidate must already be deduped away by the existing catalog.

| Dimension | `auto_update_readme.py` (legacy) | `auto_update_catalog.py` (v2) |
| --- | --- | --- |
| Writes to | `README.md` directly | `data/papers.json` |
| Dedupe keys | Text mined from existing README lines | Structured catalog fields (title/DOI/URLs) |
| Output format | One Markdown line | Schema v2 record with facets + review basis |
| Downstream views | Only README | All views rebuilt from JSON |
| Role today | Manual-dispatch only; kept for seeded additions | Manual-dispatch legacy discovery writing to v2 |

Sources: [auto_update_catalog.py](scripts/auto_update_catalog.py#L12-L13), [auto_update_catalog.py](scripts/auto_update_catalog.py#L66-L110), [test_auto_update_readme.py](tests/test_auto_update_readme.py#L6-L55), [automation.md](docs/automation.md#L75-L81)

The architecture doc's ASCII diagram captures the resulting principle in one line: *automation proposes, a maintainer decides* — every automated path ends at a draft PR, and nothing pushes to `main` or adds a paper on its own.

Sources: [architecture.md](docs/architecture.md#L5-L24), [automation.md](docs/automation.md#L3-L7)

## Drift Detection and the Contributor Workflow

Because generated views are committed artifacts, the system needs a way to prove they match the data. `build_readme.py --check` re-renders both READMEs in memory and compares byte-for-byte, exiting `1` with the exact fix command (`README.md is out of date. Run: python scripts/build_readme.py`) if anything differs — the mode used by CI, which performs "byte-identical rebuilds of every generated view" on every push and PR.

| Script | Flag | Behavior |
| --- | --- | --- |
| `build_readme.py` | *(default)* | Rewrite README.md + README_CN.md generated regions |
| `build_readme.py` | `--check` | Exit 1 with fix hint if either file is out of sync |
| `auto_update_readme.py` | `--dry-run` | Print the summary without touching files |
| `auto_update_readme.py` | `--max-additions N` | Cap insertions (defaults to `max_additions_per_run`) |
| `auto_update_catalog.py` | `--dry-run` | Legacy discovery dry run (`python -m scripts.auto_update_catalog`) |

Sources: [build_readme.py](scripts/build_readme.py#L207-L215), [automation.md](docs/automation.md#L3-L7), [automation.md](docs/automation.md#L59-L73)

For contributors, the documented workflow inverts the instinct to edit Markdown. A paper addition or metadata fix follows this sequence (documented as house style in CONTRIBUTING.md):

1. Edit `data/papers.json` — never the generated Research Papers block.
2. Run `python scripts/validate_catalog.py` (venue policy, curation receipts, duplicates).
3. Run `python scripts/build_readme.py` — this regenerates the English block **and** the Chinese latest-papers index in one pass.
4. Run the remaining builders (`build_catalog`, `build_landscape`, `build_exports`, `build_facets_doc`).
5. Add a curation receipt for the new paper under `data/curation/`.
6. Commit the structured data and all generated views **together**.

CI then rejects duplicate normalized titles/DOIs, malformed metadata, policy-violating venues, missing receipts, or any README/catalog/facet doc out of sync with the data. Challenge edits follow the same pattern via `data/challenges.json` + `build_readme.py`, and the Schema v2 note is unambiguous: "Do not add rendered Markdown fields."

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L32-L47), [CONTRIBUTING.md](CONTRIBUTING.md#L56), [CONTRIBUTING.md](CONTRIBUTING.md#L64-L66)

## Where to Go Next

This page covered the rendering half of the pipeline. To continue through the Build Pipeline section in dependency order: see how the same JSON drives the interactive store in [Searchable Catalog Web UI](12-searchable-catalog-web-ui) and how CI enforces all rebuild guarantees in [Validation & CI Gates](11-validation-and-ci-gates). To understand what the generators consume, read the data-layer pages [Paper Catalog Schema v2](6-paper-catalog-schema-v2) and [Topic Taxonomy](7-topic-taxonomy). To see where automated candidates come from before they reach `data/papers.json`, continue to [Publication Watcher Sources](14-publication-watcher-sources), [Weekly Candidate Digest](15-weekly-candidate-digest), and [Venue Policy Enforcement](16-venue-policy-enforcement); the machine-readable derived views (CSV/BibTeX) are covered in [Exports: CSV & BibTeX](18-exports-csv-and-bibtex). For a conceptual top-down view of the whole system, start at [Architecture Overview](5-architecture-overview).
