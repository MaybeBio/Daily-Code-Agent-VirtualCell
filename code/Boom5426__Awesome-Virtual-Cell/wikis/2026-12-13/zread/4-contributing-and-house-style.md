

This page is the contributor contract for `Awesome-Virtual-Cell`: what belongs in the catalog, what evidence a submission must carry, which files you actually edit, and how the repository's "house style" is enforced — partly by CI, partly by convention. The core mental model: **you contribute structured data, not rendered Markdown**. Everything a reader sees (README, web catalog, CSV, BibTeX, landscape) is a generated view rebuilt from `data/papers.json`, and house style is enforced at that data layer.

The contributing surfaces form a small, deliberate architecture:

```
Awesome-Virtual-Cell/
├── CONTRIBUTING.md              # the contributor contract (this page's backbone)
├── data/
│   ├── papers.json              # single source of truth for Research Papers (578 entries)
│   ├── challenges.json          # live competitions → "Live challenges" News table
│   └── curation/                # evidence receipts, one record per reviewed paper
├── config/
│   └── venue_policy.json        # allowlist of acceptable publication venues
├── scripts/
│   ├── validate_catalog.py      # the pre-CI gate that enforces house style
│   └── build_*.py               # regenerate all rendered views
└── skills/aivc-curator/         # house style encoded as an executable review skill
```

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L29-L45), [data/papers.json](data/papers.json#L1-L3)

## The Data-First Contribution Model

The most important convention to internalize before touching anything: Research Papers are **not** edited in `README.md`. The rendered Research Papers block, the web catalog, CSV/BibTeX exports, and the landscape map are all downstream artifacts. Editing a generated view directly guarantees that CI rejects your PR as out of sync. Instead, you edit `data/papers.json`, then regenerate every view in one commit.

```mermaid
flowchart LR
    A[Edit data/papers.json<br/>structured entry] --> B[validate_catalog.py<br/>schema + policy + receipts]
    B -- errors --> A
    B -- passes --> C[build_readme.py<br/>README.md + README_CN.md]
    C --> D[build_catalog.py<br/>build_landscape.py<br/>build_exports.py<br/>build_facets_doc.py]
    D --> E[Append curation receipt<br/>to data/curation/2026-09-26.json]
    E --> F[Run tests<br/>single complete commit]
    F --> G{CI gates}
    G -- violation --> H[PR rejected]
    G -- pass --> I[Merged]
```

The repository states this explicitly: "Do not add rendered Markdown fields. After changing paper metadata, regenerate README, catalog, CSV, and BibTeX outputs before submitting a PR." Note also that this structured workflow currently covers **Research Papers only** — other resource sections remain Markdown-first during migration.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L29-L45), [CONTRIBUTING.md](CONTRIBUTING.md#L64-L66)

## What to Submit — and How to Frame It

Submissions fall into three categories: new papers relevant to virtual cells, perturbation modeling, cellular foundation models, spatial/morphology modeling, evaluation, or biological AI agents; new datasets, benchmarks, challenges, reports, talks, blogs, or project pages useful to the community; and link fixes, metadata corrections, and removals of low-confidence or broken entries.

| Submission field | Required? | Purpose |
|---|---|---|
| Title | Yes | Duplicate detection via normalized title |
| Venue and year | Yes | Venue-policy allowlist check; year-bucket placement |
| Primary paper / project link | Yes | Primary-source requirement |
| Code link | When available | `code_status` consistency check |
| Dataset or benchmark link | When available | Completes the artifact trail |
| Relevance note | Yes | Defensible connection to virtual cell research |

The relevance note is not decoration — the repository's own escalation path says: "If you are not sure whether something fits, explain the connection to virtual cell research in the Issue or PR description." Process-wise: open an **Issue** for suggestions, corrections, or link reports; open a **Pull Request** for direct edits.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L5-L9), [CONTRIBUTING.md](CONTRIBUTING.md#L11-L18), [CONTRIBUTING.md](CONTRIBUTING.md#L58-L62)

## The Quality Bar

The quality bar differs by resource type, and it is deliberately asymmetric — published papers face venue policy, while preprints face a substantive-novelty test:

| Resource type | Rule |
|---|---|
| Published paper | Venue **must** appear in `config/venue_policy.json`; other journals are not accepted |
| Preprint | Must present a new method compared against established baselines, **or** a new dataset/benchmark; reviews, perspectives, and position papers wait for formal publication |
| Company/institute technical report | Must be first-party **and** release a model, dataset, or code, or report a quantitative evaluation; a blog announcing a listed paper becomes a link *on* that paper |
| All entries | Primary-source links preferred; no duplicates; no low-confidence sources, broken links, or overly broad biomedical AI resources with weak virtual-cell connection |

This is not just prose policy — the venue rule is enforced mechanically by `validate_catalog.py` and CI (see the validation gates section below). A Chinese-summary link is acceptable only as a secondary link, never as the primary source.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L20-L27), [skills/aivc-curator/references/aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L36-L52)

## The V2 Structured Catalog Workflow, Step by Step

For paper additions or metadata updates, the six-step sequence is fixed. Order matters: validation must pass **before** you generate views, because generators consume the validated data.

1. **Edit `data/papers.json`** — never the generated Research Papers block in `README.md`.
2. **Run `python scripts/validate_catalog.py`** — the schema, venue-policy, and receipt gate.
3. **Run `python scripts/build_readme.py`** — regenerates the English Research Papers block and the latest-papers index in `README_CN.md`.
4. **Run the remaining generators**: `build_catalog.py`, `build_landscape.py`, `build_exports.py`, `build_facets_doc.py`.
5. **Add a curation receipt** for every new paper to `data/curation/2026-09-26.json` (tags, evidence basis, sources, code status) — the validator rejects reviewed papers without one.
6. **Commit structured data and all generated views together** as one complete commit, after running the tests.

> [!TIP]
> The receipt requirement is *conditional* in an important way: a paper whose `facet_review_basis` is `"unreviewed"` only triggers a **warning** for a missing receipt, while any reviewed basis (`abstract`, `project_documentation`, `title_and_metadata`) missing a receipt is a hard **error**. This is how the evidence trail is enforced without blocking bulk imports of not-yet-reviewed entries.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L29-L45), [scripts/validate_catalog.py](scripts/validate_catalog.py#L54)

## Anatomy of a Compliant Paper Entry

Every entry in `data/papers.json` must carry the full required-field set — there are no optional-unless-used fields at the top level. This real entry from the catalog shows the complete shape:

| Field | Example value | House rule |
|---|---|---|
| `id` | `"nov26-comm-sis"` | Stable slug; duplicates rejected |
| `label` | `"CoMM / SIS"` | Short scanning label (acronym/alias) |
| `title` | Full paper title | Duplicate-checked after normalization |
| `year` | `2026` | Drives year-bucket rendering |
| `venue` | `"Nature Machine Intelligence"` | Must be in `venue_policy.json` when `status=published` |
| `status` | `"published"` | Only `published` or `preprint` allowed |
| `tags` | `["Foundation Model", "Multimodal", "Spatial", ...]` | Non-empty subset of `config/taxonomy.json`, no repeats |
| `doi` | `"10.1038/s42256-026-01328-3"` | Preprint DOIs (`10.1101/...`, `10.64898/...`, arXiv) forbidden on published records |
| `paper_url` / `preprint_url` / `code_url` | HTTPS URLs | `http(s)` scheme with netloc required |
| `links` | `[]` | Secondary links list |
| `added_at` / `updated_at` | `"2026-11-22"` | ISO-8601 dates only |
| `code_status` | `"paper_linked"` | Must agree with `code_url` presence/absence |
| `code_sources` | Evidence URLs | Audit trail for the code claim |
| `tag_review_basis` / `facet_review_basis` | `"abstract"` | One of `abstract`, `project_documentation`, `title_and_metadata`, `unreviewed` |
| `facets` | `{task, modality, perturbation_type, generalization, paper_type}` | Keys must cover **all** dimensions; values ⊆ `config/facets.json` allowlists |
| `facet_sources` | `["https://doi.org/10.1038/..."]` | Evidence links backing facet assignments |

Two subtle consistency rules worth internalizing: if `code_status` is `paper_linked`, `repository_linked`, or `project_match`, a `code_url` must exist; if it is `not_found`, `related_only`, `release_pending`, or `data_only`, a `code_url` must **not** exist. And an entry whose `facet_review_basis` is merely `title_and_metadata` is forbidden from asserting the fine-grained facets `perturbation_type` or `generalization` — evidence level gates claim granularity.

Sources: [data/papers.json](data/papers.json#L4-L52), [scripts/validate_catalog.py](scripts/validate_catalog.py#L9-L12), [scripts/validate_catalog.py](scripts/validate_catalog.py#L32-L42)

## Curation Receipts: The Evidence Discipline

The receipt file is the repository's audit trail — it records not just the current state of an entry but the **transition**: what the tags were, what they became, on what evidence, and how the code claim was verified. Each record captures:

| Receipt field | Example | Meaning |
|---|---|---|
| `id` | `"speciesformer"` | Links receipt to catalog entry (validator joins on this) |
| `reviewed_at` | `"2026-09-26"` | Review date |
| `old_tags` → `tags` | `["Virtual Cell", "Foundation Model"]` → 5 tags | Before/after tag state |
| `tag_basis` | `"abstract"` | Evidence basis for the tag assignment |
| `tag_rationale` | One-line justification, e.g. "Cross-species transcriptomic pretraining…" | Human-readable reasoning |
| `sources` | EuropePMC API URLs | Verifiable evidence links |
| `old_code_url` / `code_url` | `null` / GitHub URL | Code-claim transition |
| `code_status` | `"project_match"` | Verification outcome |
| `code_sources` / `code_note` | README URLs / caveat text | How the match was established, plus honest limits ("this does not mean that no code exists") |
| `repository_http_status` / `repository_readme_status` | `200` / `200` | Mechanical verification of link health |

The receipt even encodes epistemic humility as a house value: a `code_note` explicitly distinguishes "no matching public implementation established from the sources inspected" from "no code exists." That distinction — claim scoped to evidence — is the defining trait of the house style.

Sources: [data/curation/2026-09-26.json](data/curation/2026-09-26.json#L3-L31)

## Validation Gates: What CI Rejects

CI rejects duplicate normalized titles, duplicate DOIs, malformed core metadata, published records using a preprint DOI or preprint-server venue, records whose venue is absent from `config/venue_policy.json`, missing curation receipts, and README/catalog/facet documents out of sync with the structured data. The full enforcement surface, as implemented in `validate_catalog.py`:

| Violation | Severity |
|---|---|
| Missing any required field | Error |
| `schema_version` ≠ 2, `facet_schema_version` ≠ 1, or `paper_count` mismatch | Error |
| `status` outside `{published, preprint}` | Error |
| Empty tags, tags outside taxonomy, or duplicated tags | Error |
| Facet keys not covering all dimensions; facet values outside allowlist | Error |
| `title_and_metadata` basis with fine facets (`perturbation_type`/`generalization`) asserted | Error |
| `code_status` ↔ `code_url` inconsistency | Error |
| `status=published` with preprint-server venue (bioRxiv, medRxiv, arXiv, Research Square, ChemRxiv, SSRN) | Error |
| `status=published` with preprint DOI | Error — "keep it in preprint_url" |
| Venue not in `venue_policy.json` (and not matching the report suffix) | Error |
| Missing curation receipt on a reviewed paper | Error |
| Duplicate `id`, duplicate normalized title, duplicate DOI | Error |
| Malformed URL (non-HTTP/S) or non-ISO date | Error |
| Preprint with unusual venue string | Warning |
| Venue written as "Proceedings of …" | Warning — use a short venue name |
| Missing receipt on `unreviewed` paper | Warning |

The script exits `1` on any error, which is what turns these rules into a CI gate rather than advice.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L29-L45), [scripts/validate_catalog.py](scripts/validate_catalog.py#L24-L64)

## House Style: Placement, Tags, and Entry Writing

### The placement decision tree

The house style defines a three-tier scope: **core** topics (virtual cell perspectives and roadmaps, perturbation modeling, single-cell/multimodal foundation models, spatial and morphology modeling tied to cellular systems, biological AI agents that materially connect to virtual-cell workflows, supporting datasets/benchmarks/challenges); **adjacent** (broad biological AI infrastructure that directly supports cell-modeling workflows, foundation-model work useful for cellular representation learning without virtual-cell branding); and **out of scope** (generic biomedical AI, low-credibility sources, broken links, purely indirect relevance).

```mermaid
flowchart TD
    A[New candidate item] --> B{Already present by title,<br/>acronym, DOI, or repo name?}
    B -- yes --> C[update-existing / no-op]
    B -- no --> D{Defensible virtual-cell relevance<br/>+ credible source?}
    D -- no --> E[Exclude]
    D -- yes --> F{Paper-shaped?}
    F -- yes --> G{Advances a main line?}
    G -- yes --> H[Research Papers<br/>core placement]
    G -- no --> I[Research Papers<br/>with `[Related]` marker]
    F -- no --> J{Useful to a serious reader?}
    J -- yes --> K[Related Resources<br/>or matching resource section]
    J -- no --> E
```

Two placement subtleties are codified. First, `[Related]` is a *lightweight in-section marker*: a credible paper that is adjacent to the main path but still worth seeing while browsing papers stays inside `Research Papers` with `[Related]`, whereas non-paper-shaped items (infrastructure, commentary, general pointers) go to `Related Resources`. Second, the decision bias is conservative: "If you are unsure, prefer `Related Resources` over forcing a weak or non-paper-shaped item into the main paper flow," and "If an item would force the repository's scope to drift, exclude it even if it is broadly interesting."

Sources: [skills/aivc-curator/references/aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L11-L52), [skills/aivc-curator/references/aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L278-L285)

### Tag discipline and the anti-overclaiming rule

Tags are assigned from the **controlled vocabulary** in the topic taxonomy, with an evidence basis from an abstract, methods section, or project documentation — not from vibes. The repository codifies three specific overclaiming traps to avoid: do not treat an arbitrary transformer as a foundation model, do not treat protein priors as measured proteomics, and do not treat diffusion time as biological dynamics. Contributor-facing guidance adds that tags are "browsing hints, not strict taxonomy," and that entries must land in the correct year bucket.

> [!TIP]
> Notice the enforcement split: tag *membership* is machine-checked (tags must be a subset of `taxonomy.json`), but claim *calibration* (transformer ≠ foundation model) lives in prose and in the AI skill contracts. House style is enforced at the syntax layer by CI and at the semantics layer by review convention.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L68-L72), [CONTRIBUTING.md](CONTRIBUTING.md#L49-L56)

### Entry-writing patterns

Entries follow fixed templates so the catalog scans consistently. The bracketed `[Label]` leads for scanability, lightweight tags appear only inside `Research Papers`, venue and year stay concise, link labels come from a fixed set (`paper`, `code`, `dataset`, `project`, `homepage`, `video`, `中文解读`), and long annotations are avoided inside the entry itself.

| Resource type | Entry pattern |
|---|---|
| Research paper | `- **[Label]** \`[Tag]\` Title (**Venue Year**) [[paper](...)] [[code](...)]` |
| Dataset | `- **[Label]** Title (**Venue Year**) [[paper](...)] [[dataset](...)] [[code](...)]` |
| Report / blog | `- **[Label]** Title (**Source Year**) [[media](...)] [[中文解读](...)]` |

Sources: [skills/aivc-curator/references/aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L233-L276)

### Maintenance over duplication

Before proposing a new entry, check existing coverage by exact title, common acronym, DOI, and project/code repository name. If the work already exists, the house style prefers a maintenance outcome over an addition:

| Outcome | Apply when |
|---|---|
| `update-existing` | Same work under a variant title/acronym; stale venue, year, title, or link; or the suggestion mostly adds missing code/dataset links |
| `duplicate` / `no-op` | Nothing new would be added |
| `move` | Right item, wrong section |
| `demote` | Keep it, but mark `[Related]` or relocate to `Related Resources` |

This bias is explicit at both layers: "Prefer updating an existing entry over adding a near-duplicate."

Sources: [skills/aivc-curator/references/aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L244-L258), [skills/aivc-curator/SKILL.md](skills/aivc-curator/SKILL.md#L97-L105)

## Pull Request Conventions

Beyond the data workflow, several review-hygiene conventions apply to every PR. Keep the entry style consistent with its surrounding section, keep changes focused and easy to review, and regenerate all views plus run tests before pushing **one complete commit** — the atomic unit is "data change + all regenerated views," never a partial sync.

Two log-keeping conventions are precise:

| Artifact | Rule |
|---|---|
| README `News` → `Updates` table | Add **one dated row** (one-line summary); keep at most the **three newest rows**; older entries are preserved in `docs/updates.md` only |
| `docs/updates.md` | Full entry goes at the **top** of the file |
| Competitions with deadlines | Edit `data/challenges.json` (it renders the `Live challenges` News table), then run `build_readme.py`; when the competition closes, add a dated update-log line and remove the entry |

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L49-L56), [CONTRIBUTING.md](CONTRIBUTING.md#L68-L72)

## AI-Assisted Curation: House Style as a Skill Contract

The repository encodes its review judgment as a reusable skill, `skills/aivc-curator`, which applies "the current README scope and inclusion rules rather than generic biology curation instincts." Its workflow is a nine-step procedure: load the curation rules → duplicate-check against the README by title, alias, acronym, DOI, or project name → classify item type → classify maintenance action → verify minimum metadata → judge fit against scope → return a structured decision → explain boundaries for borderline items rather than forcing confidence → default to Chinese unless the user writes in English.

The output contract is fixed, so every curation decision arrives in the same shape:

```text
Decision:
- Recommendation: include / update-existing / hold / exclude
- Suggested section:
- Placement: core / related
- Duplicate check:

Rationale:
- ...

If updating existing:
- Fields to fix:

Still needed:
- ...

Suggested README entry:
- ...
```

The four-way recommendation vocabulary (`include` / `update-existing` / `hold` / `exclude`) mirrors the maintenance outcomes above, and the `hold` outcome exists precisely so that central-but-unverifiable items are parked with a stated verification need instead of being admitted on incomplete evidence. Human contributors are free to reuse this same decision vocabulary in PR descriptions — it is the shared language of the project's review process.

Sources: [skills/aivc-curator/SKILL.md](skills/aivc-curator/SKILL.md#L27-L65), [skills/aivc-curator/SKILL.md](skills/aivc-curator/SKILL.md#L67-L105)

## Where to Go Next

This page gave you the contract; the Deep Dive section explains the machinery behind each clause. A natural progression:

1. **[Paper Catalog Schema v2](6-paper-catalog-schema-v2)** — the complete field-by-field schema you just saw summarized.
2. **[Topic Taxonomy](7-topic-taxonomy)** — the controlled vocabulary that constrains your `tags`.
3. **[Evidence-Backed Facets](8-evidence-backed-facets)** — how facet dimensions, values, and review bases work.
4. **[Challenges & Venue Policy Data](9-challenges-and-venue-policy-data)** — the venue allowlist and competitions data behind the quality bar.
5. **[Generators & Bilingual README](10-generators-and-bilingual-readme)** — what each `build_*.py` script produces and how the bilingual README stays in sync.
6. **[Validation & CI Gates](11-validation-and-ci-gates)** — the full test suite and CI pipeline beyond `validate_catalog.py`.
7. **[AI Curation Skills](17-ai-curation-skills)** — the complete skill suite (curator, literature scout, awesome builder) and its reference rules.

If your contribution is a competition entry or a preprint promotion, revisit **[Venue Policy Enforcement](16-venue-policy-enforcement)** — it covers the automated side of the same rules this page described from the contributor's side.
