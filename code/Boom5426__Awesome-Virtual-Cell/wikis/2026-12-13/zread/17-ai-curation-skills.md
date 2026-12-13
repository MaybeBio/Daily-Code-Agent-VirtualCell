

This page documents the three AI agent skills that live in `skills/` — `aivc-curator`, `aivc-literature-scout`, and `awesome-builder` — and explains how they slot into the Awesome-Virtual-Cell curation system. Where the scripted workflows ([Publication Watcher Sources](14-publication-watcher-sources), [Weekly Candidate Digest](15-weekly-candidate-digest)) *propose* candidates mechanically, the skills encode the *judgment* half of the loop: whether an item belongs, where it goes, and how the repository itself should be structured. Each skill is a self-contained package following the agent-skills convention: a `SKILL.md` entry point plus a `references/` directory holding the deep rules. This page covers the skill layer only; the executable pipeline, validation gates, and data schemas are documented on their own pages.

Sources: [SKILL.md](skills/aivc-curator/SKILL.md#L1-L127), [automation.md](docs/automation.md#L1-L3)

## Skill Layer at a Glance

The three skills are deliberately partitioned by decision altitude, so a single request routes to exactly one workflow. `aivc-literature-scout` is the **recall layer** — it finds recent, high-signal candidates before any commitment is made. `aivc-curator` is the **precision layer** — it makes the final per-item call on inclusion, placement, and wording. `awesome-builder` operates one level up: it diagnoses the repository's structure, scope, and browseability rather than judging any individual paper. All three read the live `README.md` as ground truth, and the scout's reference map explicitly hands off to the curator's rules when a scouting task matures into a curation decision.

Sources: [SKILL.md](skills/aivc-literature-scout/SKILL.md#L28-L49), [SKILL.md](skills/awesome-builder/SKILL.md#L6-L11), [aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L1-L7)

```mermaid
graph TD
    subgraph Skills["skills/ — agent skill packages"]
        SC["aivc-literature-scout<br/>recall: find candidates"]
        CU["aivc-curator<br/>precision: decide inclusion"]
        AB["awesome-builder<br/>structure: diagnose the repo"]
    end

    subgraph Refs["references/ — deep rule payloads"]
        R1["literature-scout-rules.md<br/>104 lines"]
        R2["aivc-curation-rules.md<br/>285 lines"]
        R3["awesome-guidelines.md<br/>192 lines"]
    end

    subgraph Ctx["shared repository context"]
        README["README.md — scope and entry style"]
        CONTRIB["CONTRIBUTING.md — submission flow"]
    end

    subgraph Artifacts["decision artifacts"]
        SWEEP["docs/literature-sweep-*.md"]
        CUR["data/curation/*.json"]
    end

    SC -->|"shortlist handoff"| CU
    SC --- R1
    CU --- R2
    AB --- R3
    SC --- README
    CU --- README
    CU --- CONTRIB
    AB --- README
    AB --- CONTRIB
    SC --> SWEEP
    CU --> CUR
```

| Skill | Decision layer | Typical question | Reference payload | Evidence in repo |
| --- | --- | --- | --- | --- |
| `aivc-literature-scout` | Recall | "What recent work is the README missing?" | `literature-scout-rules.md` (104 lines) | `docs/literature-sweep-2026-10-02.md` |
| `aivc-curator` | Precision | "Does this item belong, and where exactly?" | `aivc-curation-rules.md` (285 lines) | `data/curation/2026-09-26.json` |
| `awesome-builder` | Structure | "Why is this list hard to browse, and what's the smallest fix?" | `awesome-guidelines.md` (192 lines) | README/CONTRIBUTING restructuring advice |

Sources: [literature-scout-rules.md](skills/aivc-literature-scout/references/literature-scout-rules.md#L1-L104), [aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L1-L285), [awesome-guidelines.md](skills/awesome-builder/references/awesome-guidelines.md#L1-L192)

> [!TIP]
> The `SKILL.md` files are intentionally thin (~90–130 lines) routers. All heavy domain rules live in `references/` and are loaded on demand — every skill states "Load only the files needed for the current task" in its Reference Map. This progressive-disclosure design keeps the agent's context budget spent on rules relevant to the request, not on the entire curation doctrine.

## Shared Skill Anatomy

Despite covering different domains, the three `SKILL.md` files follow an identical five-part contract, which is what makes them predictable to invoke and safe to extend. The YAML frontmatter `description` is written as a trigger condition ("Use when the user wants to…"), letting the agent match a request to the right skill before loading anything. The **When to Use** section then pairs positive triggers with explicit *negative* triggers ("Do not use this skill as the main workflow when…") — this is the routing protocol that keeps scout, curator, and builder from bleeding into each other's jobs. Every workflow begins with step 1: read the skill's reference file, so rules are always loaded before judgment.

Sources: [SKILL.md](skills/aivc-curator/SKILL.md#L12-L27), [SKILL.md](skills/aivc-literature-scout/SKILL.md#L12-L26), [SKILL.md](skills/awesome-builder/SKILL.md#L12-L24)

| Section | Purpose | Example from `aivc-curator` |
| --- | --- | --- |
| YAML frontmatter | Trigger matching by the agent runtime | "Use when the user wants to judge whether a paper… belongs in Awesome-Virtual-Cell" |
| When to Use / Do not use | Positive and negative routing | Don't use for "general advice on building an awesome project" (that's `awesome-builder`) |
| Workflow | Numbered procedure, reference-loading first | Read rules → duplicate check → classify item type → judge fit → return structured decision |
| Output Contract | Bilingual response templates | Chinese template by default; English variant for English requests |
| Quality Rules | Guardrails against drift | "Follow the repository's current `Scope` and `Inclusion Rules`, not personal preference" |
| Reference Map | Context-loading manifest | Which `references/` files plus which repo files (`README.md`, `CONTRIBUTING.md`) to consult |

Sources: [SKILL.md](skills/aivc-curator/SKILL.md#L1-L11), [SKILL.md](skills/aivc-curator/SKILL.md#L66-L97), [SKILL.md](skills/aivc-curator/SKILL.md#L108-L127)

Two conventions deserve emphasis. First, **all three skills default to Chinese output** ("Default to Chinese unless the user is writing in English") and each ships paired bilingual Output Contract templates, reflecting the maintainer community's working language. Second, the **Output Contract is a schema, not prose advice** — the curator must return machine-checkable fields (verdict, suggested section, core-vs-related, duplicate status, rationale, exact fields to fix), which is what allows skill output to be transcribed into the repository's structured records rather than paraphrased loosely.

Sources: [SKILL.md](skills/aivc-curator/SKILL.md#L60-L64), [SKILL.md](skills/aivc-literature-scout/SKILL.md#L44-L48), [SKILL.md](skills/awesome-builder/SKILL.md#L44-L48)

## aivc-curator: The Inclusion Decision Engine

The curator skill is invoked when a concrete item needs a verdict: should it be included, updated, held, or excluded — and if included, in which section, as core or related, with what exact README wording. Its workflow forces evidence before judgment: check for duplicates by title, alias, acronym, DOI, or project name; extract the item type (overview paper, research paper, dataset, benchmark, report/blog, video, historical work, related resource); verify minimum metadata (canonical title, venue and year, primary link); and only then judge fit against the repository's executable scope. If the item is borderline, the skill is instructed to *explain the boundary* rather than force a confident decision.

Sources: [SKILL.md](skills/aivc-curator/SKILL.md#L29-L64)

| Verdict | Meaning | When it fires |
| --- | --- | --- |
| `include` | Add a new entry | Clear main-topic advance, credible venue, defensible virtual-cell connection |
| `update-existing` | Correct a stale entry | Same work already present under another label/acronym/title variant, or stale venue/year/links |
| `hold` | Return with verification list | Plausible but weak relevance; source too new or unclear; artifact quality unverified |
| `exclude` | No entry, with rationale | Mostly generic biomedical AI; superficial cellular connection; scope drift |

Sources: [aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L147-L210), [aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L225-L247)

The 285-line rule payload behind the skill makes "scope" executable rather than vibes-based. It grades topics into core (perturbation modeling, single-cell foundation models, spatial/morphology modeling), adjacent-but-acceptable (biological AI infrastructure that directly supports cell-modeling workflows), and out-of-scope (generic biomedical AI, low-provenance sources). It then maps item types to sections with explicit do/don't lists — for instance, evaluation frameworks belong in `Datasets and Benchmarks` rather than `Research Papers` when the main contribution is data infrastructure — and defines a lightweight `[Related]` tag for paper-shaped items that are adjacent but still worth scanning inline. The decision-bias section is the tie-breaker: route non-central items to `Related Resources`, prefer `update-existing` over near-duplicates, and return `hold` when evidence is incomplete.

Sources: [aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L9-L46), [aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L88-L145), [aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L279-L285)

> [!TIP]
> The curator's rule file also prescribes the exact entry grammar for suggested text — `- **[Label]** \`[Tag]\` Title (**Venue Year**) [[paper](...)] [[code](...)]` — so skill output lands in README-ready form. This is why the repository's README entries and its generated catalog views ([Paper Catalog Schema v2](6-paper-catalog-schema-v2)) stay stylistically consistent even when many different contributors run the skill.

The skill's imprint is visible in the repository's curation audit record. `data/curation/2026-09-26.json` is a 14,893-line ledger where every reviewed paper carries structured, source-linked fields: `old_tags` → `tags` with a `tag_basis` and `tag_rationale`, `old_code_url` → `code_url` with a `code_status` (`project_match`, `not_found`), `code_sources`, and HTTP verification statuses. That is precisely the "structured decision with rationale, exact fields to correct, and missing information to verify" shape the curator's Output Contract demands — the skill produces, the ledger preserves.

Sources: [2026-09-26.json](data/curation/2026-09-26.json#L1-L60), [SKILL.md](skills/aivc-curator/SKILL.md#L54-L62)

## aivc-literature-scout: The Recall Layer

The scout skill answers a different question: *what is the README missing?* Its workflow reads the scout rules and the current README coverage first (to avoid re-scouting known items), then infers a search frame — time window, topic emphasis, venue emphasis, lab emphasis — before searching primary sources and de-duplicating by title, DOI, acronym, and repository name. Crucially, the scout never edits the README directly: "If the user wants README edits, show the shortlist first and wait for approval before writing."

Sources: [SKILL.md](skills/aivc-literature-scout/SKILL.md#L28-L49)

| Search frame | Default window |
| --- | --- |
| Unspecified update request | Last 12–18 months |
| Suspected repository coverage gap | Widen to 24 months |
| "Latest work" request | Narrow to 3–6 months |

Sources: [literature-scout-rules.md](skills/aivc-literature-scout/references/literature-scout-rules.md#L12-L18)

Its rule payload encodes field-specific scouting intelligence: a source-priority ladder (official journal pages → preprint pages → project/lab pages → code repositories), eleven priority venue buckets (the Nature family plus Cell, Cell Genomics, Cell Research), and a named major-lab checklist (Arc Institute, CZI, Broad Institute, Satija Lab, Theis Lab, Emma Lundberg, and others) with person-specific heuristics — for morphology- or image-based-proteomics queries, Lundberg becomes a priority scan target. The output contract sorts candidates into four buckets: `add now`, `maybe`, `already listed`, and `skip`, each `add now` item carrying canonical title, venue/year, primary link, a one-line relevance note, and the likely README section.

Sources: [literature-scout-rules.md](skills/aivc-literature-scout/references/literature-scout-rules.md#L1-L33), [literature-scout-rules.md](skills/aivc-literature-scout/references/literature-scout-rules.md#L35-L62)

The separation of concerns is enforced by the reference graph itself: the scout's Reference Map points to `skills/aivc-curator/references/aivc-curation-rules.md` for "final fit and placement criteria when the task moves from scouting to curation," and its quality rules state plainly that "finding a paper does not automatically mean it belongs in the README." The repository preserves the scout's output as dated sweep documents — `docs/literature-sweep-2026-10-02.md` records a sweep that expanded the catalog from 285 to 327 papers, sectioned by topic buckets that mirror the curator's placement taxonomy.

Sources: [SKILL.md](skills/aivc-literature-scout/SKILL.md#L98-L114), [literature-sweep-2026-10-02.md](docs/literature-sweep-2026-10-02.md#L1-L13)

## awesome-builder: Repository-Level Diagnosis

The third skill changes altitude entirely. `awesome-builder` is maintainer-facing and never answers "does this paper belong" — its negative triggers explicitly exclude item-level and live-search questions. Instead, it treats the repository as a design problem: read the actual `README.md` (and `CONTRIBUTING.md` when contribution flow is part of the issue), infer the problem shape from a fixed diagnostic vocabulary (weak onboarding, unclear scope, poor section order, inconsistent entry formatting, too many flat items, weak contribution guidance), and *diagnose before prescribing* — identify the top 2–5 problems before recommending anything.

Sources: [SKILL.md](skills/awesome-builder/SKILL.md#L12-L49)

Its reference payload (`awesome-guidelines.md`, 192 lines) distills awesome-list design patterns: an entry layer near the top (one-sentence description, Contents, Scope, Inclusion Rules), goal-based rather than source-type-based section design, and explicit inclusion/exclusion rules. The skill's quality rules bias it strongly toward minimal interventions — "prefer light taxonomy over rigid over-classification," "recommend a `Start Here` layer when the repository is large or newcomer-heavy," and "favor small, high-leverage changes before proposing a full rewrite" — and every recommendation must be tied to a concrete consequence in the *current* repository, not to a generic awesome-list principle. When a rewrite is warranted, the output contract includes a numbered "minimum rework path."

Sources: [awesome-guidelines.md](skills/awesome-builder/references/awesome-guidelines.md#L1-L70), [SKILL.md](skills/awesome-builder/SKILL.md#L64-L72)

## Skills in the Curation Loop

The skills are not a replacement for the scripted pipeline — they are its decision tier. The repository's automation doctrine is stated in one line: "Automation proposes, a maintainer decides. No workflow pushes to `main` or adds a paper on its own." The weekly digest and publication watcher ([Weekly Candidate Digest](15-weekly-candidate-digest), [Venue Policy Enforcement](16-venue-policy-enforcement)) generate ranked candidates and upgrade hints as issues and draft PRs; the skills give the maintainer a consistent, auditable procedure for acting on that queue — or on anything else a contributor brings. Decisions then flow into the structured records and dated sweep documents, which the build and validation gates ([Validation & CI Gates](11-validation-and-ci-gates)) verify with byte-identical rebuilds.

Sources: [automation.md](docs/automation.md#L1-L11), [automation.md](docs/automation.md#L33-L50)

```mermaid
flowchart LR
    A["bioRxiv / arXiv / Europe PMC"] --> B["candidate_digest.py<br/>weekly ranked issue"]
    P["data/papers.json preprints"] --> W["publication_watcher.py<br/>venue-policy upgrades"]
    B --> H{"Maintainer decision"}
    W --> H
    H -->|"sweep request"| S1["aivc-literature-scout"]
    H -->|"per-item call"| S2["aivc-curator"]
    H -->|"structure concern"| S3["awesome-builder"]
    S1 -->|"approved shortlist"| S2
    S2 --> D["decision record<br/>include / update / hold / exclude"]
    D --> C["data/curation/*.json<br/>docs/literature-sweep-*.md"]
    C --> R["rebuild + validate_catalog.py<br/>CI byte-identical gates"]
```

| Layer | Actor | Proposes | Decides | Guardrail |
| --- | --- | --- | --- | --- |
| Scripted workflows | GitHub Actions | Candidates, upgrades, digests | Nothing (draft PRs and issues only) | Venue policy allowlist in `config/venue_policy.json` |
| AI skills | Agent + maintainer | Shortlists, verdicts, entry drafts, structure plans | Human approves every write | Output Contracts; conservative hold/exclude biases |
| Build & validation | CI | Rebuilt views | Nothing | Rejections on out-of-policy venues; byte-identical rebuild checks |

Sources: [automation.md](docs/automation.md#L13-L20), [automation.md](docs/automation.md#L60-L72)

## Working With the Skills

If you extend or fork a skill, preserve its anatomy: keep `SKILL.md` a thin router, move new doctrine into `references/`, add the new file to the Reference Map, and update the Output Contract if the decision shape changes. When adding routing behavior, prefer *negative* triggers ("do not use when…") over vague scope language — that is what keeps the three skills from overlapping. And when a skill produces a decision, land it where the repository expects it: per-item audits in `data/curation/`, sweeps in `docs/`, so the evidence trail matches the format CI and future audits consume. For the contributor-facing side of entry formatting, see [Contributing & House Style](4-contributing-and-house-style); for how skill-produced records map to catalog fields, see [Paper Catalog Schema v2](6-paper-catalog-schema-v2).

Sources: [SKILL.md](skills/aivc-curator/SKILL.md#L108-L127), [SKILL.md](skills/awesome-builder/SKILL.md#L74-L92), [2026-09-26.json](data/curation/2026-09-26.json#L1-L60)

**Where to go next**: the preceding page [Venue Policy Enforcement](16-venue-policy-enforcement) covers the machine-readable allowlist that scripted enforcement reads; the follow-up [Exports: CSV & BibTeX](18-exports-csv-and-bibtex) shows where curated records ultimately surface for external consumers.
