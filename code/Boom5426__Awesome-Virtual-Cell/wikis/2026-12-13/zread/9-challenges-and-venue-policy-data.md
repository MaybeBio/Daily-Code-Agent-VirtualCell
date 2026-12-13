

This page documents the two auxiliary data contracts that sit beside the main paper catalog: `data/challenges.json`, a self-expiring registry of live competitions rendered into the README News section, and `config/venue_policy.json`, the owner-approved venue allowlist that decides which `status=published` records may exist in `data/papers.json`. Both files are deliberately tiny, hand-curated (never generated), and enforced by dedicated test suites — a "small data, hard invariants" philosophy that contrasts with the large, generated views built from the paper catalog.

Sources: [challenges.json](data/challenges.json#L1-L7), [venue_policy.json](config/venue_policy.json#L1-L5), [data/README.md](data/README.md#L1-L19)

## Architecture: Two Contracts, Three Consumers

Both contracts follow the same pattern: a JSON file with explicit schema-versioning, a Python consumer that guards the version at load time, and a test module that pins behavioral invariants. `challenges.json` flows into the README generator; `venue_policy.json` flows into both the catalog validator (a hard CI gate) and the publication watcher (a soft classification stage). The curation receipt file acts as the audit ledger that ties policy decisions to removed records.

```mermaid
flowchart LR
    subgraph Data Layer
        CH["data/challenges.json<br/>schema_version=1"]
        VP["config/venue_policy.json<br/>version=1, decided_at=2026-10-28"]
        CR["data/curation/2026-09-26.json<br/>removed[] receipts"]
    end
    subgraph Rendering
        BR["scripts/build_readme.py<br/>load_challenges / render_challenges<br/>challenge_warnings"]
        RM["README.md<br/>LIVE-CHALLENGES block"]
    end
    subgraph Enforcement
        VC["scripts/validate_catalog.py<br/>hard gate: exit 1"]
        PW["scripts/publication_watcher.py<br/>proposals / outside / hints"]
    end
    subgraph Tests
        TC["tests/test_challenges.py"]
        TV["tests/test_venue_policy.py"]
    end
    CH --> BR --> RM
    CH --> TC
    BR --> TC
    VP --> VC
    VP --> PW
    VP --> TV
    CR --> TV
    VC --> TV
```

Sources: [build_readme.py](scripts/build_readme.py#L141-L158), [validate_catalog.py](scripts/validate_catalog.py#L23-L23), [publication_watcher.py](scripts/publication_watcher.py#L123-L125), [test_venue_policy.py](tests/test_venue_policy.py#L9-L14)

## Live Challenges: A Self-Expiring Registry

`data/challenges.json` is currently an *empty registry* — and that emptiness is itself meaningful state. The file carries a `schema_version: 1` guard, a human-readable `description` stating that text fields are rendered as written and milestone dates drive staleness warnings, a `stale_after_days: 14` freshness threshold, and a `challenges` array that is empty today. The update log explains why: the Virtual Embryo Challenge table was closed on 2026-11-26 after submissions ended, and closed competitions move into the update log rather than lingering in the live registry.

Sources: [challenges.json](data/challenges.json#L1-L7), [updates.md](docs/updates.md#L5-L5)

Each challenge entry follows a flat, renderer-facing schema (exercised by the test fixture, since no live entries exist):

| Field | Type | Purpose |
| --- | --- | --- |
| `name` | string | Competition name, link text in the table |
| `anchor` | string | README anchor (e.g. `#demo`) the name links to |
| `checked_on` | ISO date | When the row was last verified against organizers |
| `phase_now` | string | Current phase, rendered verbatim |
| `next_milestone` | string | Human-readable next milestone text |
| `final_call` | string | Winners/announcement text |
| `milestones` | list of `{date, label}` | Machine-readable dates that drive warnings |
| `sources` | list of URLs | Where the row was verified |

Sources: [test_challenges.py](tests/test_challenges.py#L9-L13)

Rendering is marker-based block replacement in `README.md` between `<!-- GENERATED:LIVE-CHALLENGES:START -->` and `...:END -->`. The renderer computes the header check-date from the *oldest* `checked_on` across entries (conservative freshness), emits a four-column table (`Challenge | Phase now | Next milestone | Final call`), and falls back to the empty-state string `**Live challenges**: none open right now.` — exactly what the README shows today. A companion test asserts this block always sits above the Research Papers section, keeping deadlines visually first.

Sources: [build_readme.py](scripts/build_readme.py#L19-L20), [build_readme.py](scripts/build_readme.py#L148-L158), [README.md](README.md#L49-L58), [test_challenges.py](tests/test_challenges.py#L21-L23)

The registry follows an explicit lifecycle where expiry is data-driven, not manual:

```mermaid
stateDiagram-v2
    [*] --> Active : add entry to data/challenges.json
    Active --> Stale : checked_on older than stale_after_days (14)
    Active --> MilestonePassed : milestone date in (checked_on, today]
    Stale --> Closed : last milestone date < today
    MilestonePassed --> Closed
    Closed --> [* : ] move row to docs/updates.md, empty the registry
```

Sources: [build_readme.py](scripts/build_readme.py#L161-L178)

## Staleness Warnings: Soft Signals That Never Fail a Build

`challenge_warnings()` applies three escalating rules, and its docstring states the design contract outright: *"they warn and never fail a build."* This is a deliberate asymmetry with the venue validator — a stale deadline is an editorial nuisance, not a data-integrity violation.

| Condition | Trigger | Warning intent |
| --- | --- | --- |
| Registry finished | max milestone `date` < today | "move it to the update log and remove it from data/challenges.json" |
| Stale check | `today − checked_on` > `stale_after_days` (14) | "last checked … (N days ago); re-check <sources>" |
| Milestone passed post-check | `checked_on < milestone date ≤ today` | "update the row" |

Sources: [build_readme.py](scripts/build_readme.py#L161-L178)

Warnings surface in CI using GitHub Actions annotation syntax: the prefix is `::warning::` when `GITHUB_ACTIONS=true`, otherwise `WARN: `. A synchronization test pins the hardest invariant — the rendered README block must byte-match what `render_challenges(load_challenges())` would produce, so the registry can never silently drift from its public view.

Sources: [build_readme.py](scripts/build_readme.py#L204-L206), [test_challenges.py](tests/test_challenges.py#L16-L19), [test_challenges.py](tests/test_challenges.py#L29-L43)

> [!TIP]
> Because warnings print but never return a nonzero exit code, a stale challenge will not block a PR merge — the sync test (`test_readme_block_matches_data`) is the only hard gate. If you automate challenge updates, regenerate the README block in the same commit as the JSON edit, or CI will reject the drift instead.

## Venue Policy: One Allowlist, Three Tiers

`config/venue_policy.json` encodes an owner decision dated 2026-10-28 as executable data. Its `rule` field states the policy prose: a `status=published` record must use a venue listed in `published_venues` or `other_venues`, or be a first-party technical report named `'<Organization> Technical Report'`; papers in ordinary journals (naming MDPI, Frontiers, BMC, Scientific Reports, and Heliyon titles as examples) are not included. The `report_suffix` field, `" Technical Report"`, is the machine-checkable encoding of that exception — validators and the watcher match venues with `endswith(report_suffix)`.

Sources: [venue_policy.json](config/venue_policy.json#L1-L5), [validate_catalog.py](scripts/validate_catalog.py#L49-L50)

The policy classifies venues into three disjoint tiers:

| Tier | Count | Semantics | Examples |
| --- | --- | --- | --- |
| `published_venues` | 68 | Peer-reviewed venues accepted as published | Nature, Cell, Bioinformatics, NeurIPS, ICLR, KDD, PNAS |
| `other_venues` | 1 | Non-journal sources accepted as published | `Stanford University PhD Thesis` |
| `excluded_venues` | 10 | Explicitly rejected journals | Cells, BMC Bioinformatics, Frontiers in Cell and Developmental Biology, iCell |

Sources: [venue_policy.json](config/venue_policy.json#L6-L75), [venue_policy.json](config/venue_policy.json#L76-L78), [venue_policy.json](config/venue_policy.json#L79-L90)

The exclusion tier is not decorative: a test asserts `excluded_venues` and the allowed union are disjoint and spot-checks three specific journals, so an "allowed" journal can never be quietly re-added to the exclusion list (or vice versa) without a failing test.

Sources: [test_venue_policy.py](tests/test_venue_policy.py#L21-L24)

## Where the Policy Bites: Validator Gate vs. Watcher Filter

The same policy file serves two consumers with opposite failure semantics — this split is the core architectural pattern of the page.

| Surface | Script | On violation | Failure mode |
| --- | --- | --- | --- |
| Catalog validator | `validate_catalog.py` | `ERROR: published venue 'X' is not in config/venue_policy.json`, exit code 1 | Hard CI gate |
| Publication watcher | `publication_watcher.py` | Upgrade routed to the `outside` list, reported, **never applied** | Soft classification |
| Discovery pre-filter | `auto_update_rules.json` → `crossref_venue_allowlist` | Candidate skipped before ingestion | Narrowing filter (13 venues, subset of policy) |

Sources: [validate_catalog.py](scripts/validate_catalog.py#L23-L53), [publication_watcher.py](scripts/publication_watcher.py#L335-L343), [auto_update_rules.json](config/auto_update_rules.json#L10-L24)

The validator loads the policy as `venues = set(published_venues) | set(other_venues)` and, for every `status=published` record, requires the venue to be in that union (or a recognized preprint server, or end with the technical-report suffix). It also enforces directional rules: a published record claiming a preprint-server venue (`bioRxiv`, `medRxiv`, `arXiv`, `Research Square`, `ChemRxiv`, `SSRN`) is an error; a preprint record with a non-preprint venue is only a warning; and "Proceedings of …" venue strings trigger a style warning to use short names. The watcher mirrors the same predicate when deciding whether a discovered preprint-to-publication upgrade may be auto-applied.

```mermaid
flowchart TD
    A["Watcher finds candidate publication for a preprint"] --> B{"Hint?<br/>(similarity 0.75–0.90)"}
    B -->|yes| H["hints list — review only"]
    B -->|no| C{"venue in published_venues ∪ other_venues<br/>or endswith ' Technical Report'"}
    C -->|yes| P["proposals list — applied on --apply"]
    C -->|no| O["outside list — reported, never applied<br/>'Decide whether to remove each record<br/>or to add the venue to the policy'"]
```

Sources: [publication_watcher.py](scripts/publication_watcher.py#L8-L9), [publication_watcher.py](scripts/publication_watcher.py#L123-L125), [publication_watcher.py](scripts/publication_watcher.py#L335-L340), [publication_watcher.py](scripts/publication_watcher.py#L426-L431)

> [!TIP]
> The validator's allowlist check deliberately unions `PREPRINT_VENUES` into the permitted set *before* the suffix check, but a dedicated earlier rule already rejects preprint-server venues on published records. The ordering means each violation class gets its most specific error message rather than a generic "not in venue_policy" — keep this precedence in mind when adding new venue special cases.

## Venue Aliasing: Bridging Crossref Names to Catalog Names

Real-world venue strings rarely match allowlist entries verbatim. Crossref returns containers like "Proceedings of the 32nd ACM SIGKDD Conference on Knowledge Discovery and Data Mining", while the policy lists `KDD`. The watcher solves this with a `VENUE_ALIASES` regex table (SIGKDD→KDD, ACM BCB, ACL, NeurIPS, ICML, ICLR, AAAI, RECOMB, PNAS) applied by `normalize_venue()` before the allowlist predicate. Without this aliasing layer, legitimately accepted conference papers would be misrouted to the `outside` list.

Sources: [publication_watcher.py](scripts/publication_watcher.py#L56-L66), [publication_watcher.py](scripts/publication_watcher.py#L93-L97), [publication_update_summary.md](publication_update_summary.md#L19-L23)

## The Receipt Trail: Removals Are Records, Not Deletions

When the 2026-10-28 policy tightened inclusion rules, 11 published records were removed — but none vanished silently. Each removal was appended to the `removed` section of `data/curation/2026-09-26.json` with `removed_at`, the offending `venue`, `title`, `doi`, a human-readable `reason` ("Published venue is outside config/venue_policy.json; owner decision 2026-10-28 that papers in ordinary journals are not included"), and a full `receipt` preserving the record's prior curation state (tags, rationale, verification sources). Examples include `computational-landscape` (Journal of Advanced Research) and `virtual-organs` (iCell).

Sources: [2026-09-26.json](data/curation/2026-09-26.json#L14791-L14823), [2026-09-26.json](data/curation/2026-09-26.json#L14857-L14890), [updates.md](docs/updates.md#L10-L10)

A dedicated test pins this audit trail: exactly 11 removals dated `2026-10-28` must exist, none of their ids may appear in the live catalog, every removed venue must be in `excluded_venues`, reasons must be non-empty, and each receipt's id must match its removal record. This converts a one-time editorial decision into a permanently verifiable invariant.

Sources: [test_venue_policy.py](tests/test_venue_policy.py#L41-L49)

## Test-Pinned Invariants at a Glance

| Test module | Invariant | Consequence if broken |
| --- | --- | --- |
| `test_challenges.py` | README block equals rendered registry data | Stale deadlines shown to users |
| `test_challenges.py` | News block precedes Research Papers | Layout contract violated |
| `test_challenges.py` | Warnings: age, passed milestones, finished registry | Silent staleness |
| `test_venue_policy.py` | Every published venue ∈ allowlist ∪ report-suffix | Policy regression |
| `test_venue_policy.py` | `excluded_venues` disjoint from allowed set | Tier corruption |
| `test_venue_policy.py` | Validator rejects injected `Cells` venue (exit 1) | Enforcement surface untested |
| `test_venue_policy.py` | 11 dated removal receipts intact | Audit trail broken |

Sources: [test_challenges.py](tests/test_challenges.py#L15-L45), [test_venue_policy.py](tests/test_venue_policy.py#L16-L49)

## Extending the Data

To add a live challenge, append an entry with all fields from the schema table, run `python scripts/build_readme.py` to regenerate the README block in the same change, and let `test_challenges.py` verify sync. To change venue policy, edit `config/venue_policy.json`, then run `python scripts/validate_catalog.py` immediately — any live record in a newly excluded venue will fail the gate and must be removed with a receipt entry, mirroring the 2026-10-28 pattern. When the watcher reports venues in its `outside` list, its own summary text prescribes the decision procedure: remove the record or add the venue to the policy.

Sources: [build_readme.py](scripts/build_readme.py#L193-L219), [validate_catalog.py](scripts/validate_catalog.py#L20-L64), [publication_watcher.py](scripts/publication_watcher.py#L426-L431)

## Where to Go Next

This page covered the data contracts themselves. For how the venue policy executes inside CI workflows — scheduled watcher runs, digest generation, and gate wiring — continue with [Venue Policy Enforcement](16-venue-policy-enforcement). For the upstream sources feeding the watcher's upgrade discovery, see [Publication Watcher Sources](14-publication-watcher-sources) and [Weekly Candidate Digest](15-weekly-candidate-digest). For the validator's full rule set beyond venues, see [Validation & CI Gates](11-validation-and-ci-gates), and for how rendered README blocks fit the broader generation pipeline, see [Generators & Bilingual README](10-generators-and-bilingual-readme).