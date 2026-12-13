

This page documents who builds Virtual Tissue and how the work is partitioned. It covers three layers of organization: the **Unaite Fellowship** context that brings the team together, the **five proposed research workstreams** that partition the benchmark effort, and the **cross-cutting interpretability stream** that spans all of them. It also records an important status caveat — the workstream-to-person mapping is still an open question — and describes the repository workflow the team uses to coordinate contributions.

## Organisational Context: An Inaugural Fellowship Cohort

Virtual Tissue is the flagship project of the **Unaite Fellowship for AI in Biology**, inaugural cohort, Paris, 2026–27. The project is scoped for a **planned duration of nine months**, and the governing document — the project proposal — is currently marked "Draft for team review", meaning the entire structure described here is being actively shaped by the people it names. The team follows a classic **mentor–fellow** topology: three mentors set the brief and provide domain guidance, while five fellows carry out the engineering and research work as equal contributors.

Sources: [README.md](README.md#L19), [project_proposal.md](project_proposal.md#L1-L6)

**Mentors** each cover one pillar of the project's technical surface, and the coverage is deliberate:

| Mentor | Role | Area | Relevance to the project |
|---|---|---|---|
| Jérémie Kalfon | Main mentor | Single-cell foundation models | Directly relevant to the RNA-encoder axis and the encoder inventory |
| Cécile Badoual | Mentor | Pathology, Gustave Roussy | The anchor dataset originates from the **Badoual Lab**, so data provenance questions route through her |
| Quentin Garrido | Mentor | Representation learning, AMI Labs | Relevant to the fusion, alignment and interpretability questions that define the benchmark's metrics |

Sources: [README.md](README.md#L97-L105), [project_proposal.md](project_proposal.md#L341)

The brief itself was "set by our mentors" and demands an interpretable, cell-resolved reconstruction from incomplete spatial multi-omics, validated against same-section PhenoCycler ground truth. This mentor-set brief is the upstream constraint that the fellows' workstreams decompose.

Sources: [README.md](README.md#L69-L93)

The **five fellows** are: Gary Klajer, Christian Langridge, Faith Ogundimu, Amine Ould, and Raphaël Rubrice. The proposal treats them as symmetric units of work — its division-of-labour section is explicitly titled "across 5 equal contributors".

Sources: [README.md](README.md#L107-L109), [project_proposal.md](project_proposal.md#L316)

```mermaid
graph TB
    JK["Jérémie Kalfon — main mentor<br/>single-cell foundation models"]
    CB["Cécile Badoual — mentor<br/>pathology, Gustave Roussy"]
    QG["Quentin Garrido — mentor<br/>representation learning, AMI Labs"]
    subgraph COHORT["Fellows — five equal contributors, 9-month scope"]
        direction LR
        F1["Gary Klajer"]
        F2["Christian Langridge"]
        F3["Faith Ogundimu"]
        F4["Amine Ould"]
        F5["Raphaël Rubrice"]
    end
    JK --> COHORT
    CB --> COHORT
    QG --> COHORT
```

## The Five Proposed Workstreams

The proposal partitions the benchmark into five workstreams whose boundaries mirror the benchmark design itself: one workstream per **modality axis** (data, H&E, RNA, protein), plus one for **evaluation and fusion**. Each modality workstream owns a *wrapper layer* — a uniform programmatic interface over a family of pretrained encoders — while the data workstream owns everything upstream of encoding, and the evaluation workstream owns everything downstream.

Sources: [project_proposal.md](project_proposal.md#L316-L324)

| # | Workstream | Scope |
|---|---|---|
| 1 | **Data & registration** | Ingest the Badoual anchor data and public supporting sets into a common format (SpatialData); registration QC; pseudospot generation; spatial splits |
| 2 | **H&E encoders** | Wrappers for all image encoders; patch extraction at fixed µm/px; embedding cache |
| 3 | **RNA encoders** | Wrappers for expression encoders; preprocessing and tokenisation harmonised and documented |
| 4 | **Protein encoders** | Wrappers for KRONOS and others; marker-panel mapping; cell and pseudospot embeddings |
| 5 | **Evaluation & fusion** | Probe library, fusion strategies and integration-method wrappers, Aim 1 integration metrics (including PID), controls, results dashboard |

Sources: [project_proposal.md](project_proposal.md#L318-L324)

Three further responsibilities are declared **shared across all five**: maintaining the encoder inventory (weights, licence, pretraining corpus, input requirements), documentation, and the final write-up. This is a deliberate hedge — no single workstream owns the comparative knowledge that the benchmark's credibility depends on.

Sources: [project_proposal.md](project_proposal.md#L326)

```mermaid
graph LR
    WS1["WS1 · Data and registration<br/>SpatialData ingest · registration QC<br/>pseudospots · spatial splits"]
    WS2["WS2 · H&E encoders<br/>image wrappers · fixed µm/px<br/>embedding cache"]
    WS3["WS3 · RNA encoders<br/>expression wrappers · harmonised<br/>preprocessing"]
    WS4["WS4 · Protein encoders<br/>KRONOS wrappers · marker-panel<br/>mapping · embeddings"]
    WS5["WS5 · Evaluation and fusion<br/>probe library · fusion wrappers<br/>Aim 1 metrics · dashboard"]
    COMMON["Common latent format<br/>+ encoder inventory"]
    BENCH["Open benchmark<br/>results for every encoder ×<br/>fusion strategy"]
    WS1 --> COMMON
    WS2 --> COMMON
    WS3 --> COMMON
    WS4 --> COMMON
    WS5 --> BENCH
    COMMON --> BENCH
```

The dependency structure in this diagram is the key architectural insight of the workstream split: modality workstreams (2–4) produce embeddings that must terminate in a **common latent format** before the evaluation workstream (5) can consume them, and the data workstream (1) is the sole upstream producer of registered, split-ready inputs for everyone else. Workstream 1 is therefore the critical path at project start, and the common format is the contract that prevents the four parallel streams from diverging.

> [!TIP]
> The proposal requires each modality lead to expose their encoders' latents "in a common format" — treat this as an interface contract, not a convention. If you contribute a wrapper to a modality workstream, its output shape and metadata must match the shared latent format, or the evaluation workstream's probe library and metrics cannot run on your embeddings.

## The Cross-Cutting Interpretability Stream

**Aim 2** — testing whether the latents capture known biology — is deliberately *not* a sixth workstream. The proposal designates interpretability (the known-biology concept ledger, sparse autoencoders, LEACE concept erasure, and intervention where decoders exist) as a **cross-cutting stream** that draws on every modality workstream's outputs, with each modality lead responsible for exposing latents in the shared format. This design prevents the common failure mode where interpretability becomes a downstream afterthought bolted onto one person's codebase.

Sources: [project_proposal.md](project_proposal.md#L328)

In practice this means a fellow owning, say, the protein workstream contributes in two modes: building KRONOS wrappers as their primary deliverable, and simultaneously acting as the interpretability stream's supplier for protein-latent probing. The shared-responsibility items (inventory, documentation, write-up) follow the same dual-mode pattern.

## Assignment Status: A Proposal Under Review, Not a Roster

This is the most important caveat on this page. Three independent signals in the repository establish that **no fellow-to-workstream assignment is final**:

1. The section title hedges: "One way we could divide up the work across 5 equal contributors" — one option among alternatives, not an org chart.
2. The proposal's open-questions section lists **"Solidifying contributor assignments"** as question #2, explicitly still unresolved by the team.
3. The document itself is marked "Draft for team review", so even the workstream boundaries above are subject to revision.

Sources: [project_proposal.md](project_proposal.md#L316), [project_proposal.md](project_proposal.md#L331-L336), [project_proposal.md](project_proposal.md#L3)

The repository does, however, already contain one observable per-person artifact: the notebooks directory uses a `{person}_EDA/{person}_{paper}.ipynb` naming convention, and its sole occupant is `Christian_EDA/Christian_Causer_et_al_2023.ipynb`, headed "Christian EDA — working with the Causer et al 2023 paper". This notebook loads Visium and CODEX data and imports masked phase cross-correlation registration tooling from `skimage` — activities squarely in the territory of workstream 1's data-and-registration scope and the supporting-dataset audits. It is evidence of an **exploratory workstream forming**, not proof of formal assignment.

Sources: [Christian_Causer_et_al_2023.ipynb](notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L8), [Christian_Causer_et_al_2023.ipynb](notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L18-L39)

> [!TIP]
> Do not infer workstream ownership from directory names or notebook prefixes. The proposal explicitly leaves contributor assignments open, and exploratory notebooks are audit work (examining candidate datasets) that any workstream might commission. Verify assignment status against the latest revision of the proposal before routing questions or reviews.

## How the Team Coordinates in the Repository

Whatever the final assignment map looks like, the coordination mechanism is already fixed in `CONTRIBUTING.md`: all changes flow through **pull requests** — direct pushes to `main` are blocked, work happens on prefixed branches (`feat/…`, `fix/…`, `exp/…`, `docs/…`), work-in-progress uses draft PRs, and merges require **one approval plus green CI** followed by a squash-merge. The prefix taxonomy maps naturally onto workstream activity types: `exp/` for encoder-wrapper experiments, `feat/` for infrastructure shared across streams, `docs/` for the shared documentation duty.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L18-L28)

Two rules have direct workstream implications. First, **no data, model weights, or credentials may ever enter the repo** — which matters because four of the five workstreams produce wrappers around externally-hosted weights and large datasets; those stay referenced, never committed. Second, dependency changes require updating both `environment.yml` and the regenerated `conda-lock.yml` in the same PR, keeping every workstream's environment reproducible as the wrapper dependencies evolve.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L38-L53)

| Coordination rule | Effect on the workstreams |
|---|---|
| Branch prefixes + draft PRs | Lets parallel workstreams signal intent (`exp/` vs `feat/`) and review incrementally |
| One approval + green CI before squash-merge | Every workstream's code is reviewed outside its own stream — a built-in cross-check |
| No data/weights/credentials | Wrappers must load external artefacts by path/config; embedding caches live outside git |
| `environment.yml` + `conda-lock.yml` updated together | Encoder wrappers (heavy GPU/ML dependencies) cannot silently fork the shared environment |

## Where This Fits in the Documentation

This page completes the **Project Foundations** group. For the full picture of how the team's structure maps onto the technical plan:

- **Upstream in this group**: the mission statement and success criteria live in [Project Brief and Success Criteria](6-project-brief-and-success-criteria); the reason each workstream owns one modality is grounded in [Modality Complementarity: H&E, Visium, PhenoCycler](7-modality-complementarity-hande-visium-phenocycler); and the benchmark gap that motivates the encoder-audit structure is covered in [Related Benchmarks and the Research Gap](8-related-benchmarks-and-the-research-gap).
- **Downstream**: workstream 1's domain begins with [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc) and its exposure auditing in [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology); workstreams 2–4 map onto [Encoder Landscape: Candidates and Baselines](14-encoder-landscape-candidates-and-baselines); workstream 5 onto [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods) and the metrics family starting at [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information).
- **Mechanics**: for the day-to-day development workflow this team uses, see [Contributing Workflow](4-contributing-workflow), and for the code structure the workstreams will grow into, see [Repository Layout and Current Status](3-repository-layout-and-current-status).