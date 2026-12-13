

This page specifies the **target architecture** the Virtual Tissue team is building toward: not a single model, but a *benchmark harness* that runs a controlled grid of pretrained encoders and fusion strategies over the same data, and then interrogates the resulting latent spaces from two independent directions — integration quality (Aim 1) and captured biology (Aim 2). Since the repository today is a scaffold (an empty `src/model` package, one import-only smoke test), the architecture lives as design intent in `project_proposal.md` and `README.md`; this page extracts its structure, its data flow, and the interface contracts that will govern the code to come.

Sources: [project_proposal.md](/project_proposal.md#L24-L28), [pyproject.toml](/pyproject.toml#L1-L5), [test_smoke.py](/tests/test_smoke.py#L1-L5)

## Architectural First Principles: A Benchmark Harness, Not a Monolith

The proposal's deliverable is explicitly two-sided: **infrastructure** (data loaders, a fixed evaluation protocol, integration metrics, an interpretability toolkit) and **results** (numbers for every encoder × fusion combination, plus a write-up). The system is therefore designed as a four-layer pipeline: *ingest and standardise* the data, *embed* it through interchangeable encoder wrappers, *fuse* those embeddings through interchangeable integration strategies, and *evaluate* every resulting latent through a shared measurement layer. Holding everything except the encoder and fusion choices constant is what makes the comparison scientific — the proposal names this explicitly as the missing element in prior work.

The README adds a second, product-level principle that shapes the same architecture: the eventual model must accept **whichever modalities exist** for a sample and produce a cell-resolved tissue map whose **uncertainty widens honestly** when a measurement is missing. The benchmark harness and this "incomplete-modality" model share the same spine — modality-wise encoders feeding one joint representation — which is why the data flow below routes every modality through the same latent interface regardless of availability.

Sources: [project_proposal.md](/project_proposal.md#L24-L28), [project_proposal.md](/project_proposal.md#L53-L63), [README.md](/README.md#L41-L56)

![Concept sketch: three modalities feed one shared representation; uncertainty widens as modalities are removed](https://github.com/unaite-bio/virtual-tissue/blob/main/assets/readme/concept.gif?raw=true)

## The Benchmark Grid: Axes of Variation

To read the architecture diagram below, you first need its axes. The proposal defines **six axes of variation** (§4.1): three *modality* axes (H&E encoders, RNA encoders, protein encoders), two *cross-modal* axes (joint H&E+protein encoders like Eva, and H&E→protein translators as cross-modal baselines), and one *fusion* axis ranging from trivial (single modality) to learned integrators. The fusion axis deliberately absorbs established integration methods — SpatialGlue, MISO, SpaMV in Tier 1 — because they "perform the same function" as simple fusion: take per-modality features and return one joint latent. Running every encoder against every fusion strategy (an *encoder × fuser grid*) is what turns the repository from a modelling project into an audit.

| Axis | Candidates (from §4.1) | Role in the grid |
|---|---|---|
| (i) H&E encoders | UNI/UNI2, CONCH, Virchow2, H-Optimus-0/1, Phikon/-v2, Prov-GigaPath, CTransPath; molecularly aligned: SEAL, H2O, STORM; baselines: ImageNet ResNet50, handcrafted morphology | Morphology plane |
| (ii) RNA encoders | scGPT, Geneformer, UCE, CellPLM, Nicheformer, scGPT-spatial, Novae; baselines: log-normalised HVGs, PCA | Transcriptome plane |
| (iii) Protein encoders | KRONOS, VirTues-sp32; baselines: mean marker intensity, PCA, astir/MAPS cell-typing | Proteome plane |
| (iv) Joint H&E+protein | Eva (H&E as extra MIF channels) | Pre-fused reference point |
| (v) H&E→protein translators | ROSIE, GigaTIME, MIPHEI-ViT, HistoPlexer | Cross-modal baselines |
| (vi) Fusion strategies | Single; pairwise ×3; tri-modal early / late / cross-attention; learned integrators as fusion operators (Tier 1: SpatialGlue, MISO, SpaMV; Tier 2: GROVER, spEMO, PHARAOH, …); MaxFuse for cell↔spot matching | Integration axis |

Sources: [project_proposal.md](/project_proposal.md#L170-L203), [project_proposal.md](/project_proposal.md#L193-L198)

```mermaid
flowchart LR
    subgraph AXES["Encoder axes - what varies"]
        direction TB
        X1["H and E encoders"]
        X2["RNA encoders"]
        X3["Protein encoders"]
        X4["Joint H and E + protein: Eva"]
        X5["H and E to protein translators"]
    end
    subgraph FUSION["Fusion axis - what also varies"]
        direction TB
        FU1["single / pairwise"]
        FU2["early - late - cross-attention"]
        FU3["learned integrators<br/>SpatialGlue - MISO - SpaMV"]
    end
    AXES -->|"per-modality embeddings"| FUSION
    FUSION -->|"one joint latent per combination"| LAT["Common latent interface"]
    LAT --> AIM1["Aim 1: integration metrics"]
    LAT --> AIM2["Aim 2: interpretability"]
```

## What Is Held Constant: The Control Surface

A grid is only meaningful if everything *off* the grid is pinned. The proposal fixes **five confounders** (§4.2): the specimens and their registration, the spatial units of comparison (Visium spot / pseudospot, and single cell where available), the probe types used for read-out (linear/ridge plus one non-linear probe such as TabPFN or a small MLP), the embedding dimension (PCA to a fixed dimension, following HEST's protocol), and the splits and random seeds. These constants are architectural requirements, not analysis preferences: every encoder wrapper must accept a fixed-µm/px patch specification, every latent must be reduced to a common dimensionality before comparison, and every experiment must run on the same leave-one-sample-out folds (§4.5 — six folds across the cohort, spatial-block splits within samples, no random spot splits because of spatial autocorrelation).

Sources: [project_proposal.md](/project_proposal.md#L204-L209), [project_proposal.md](/project_proposal.md#L302-L306)

## The Common Latent Contract

> [!TIP]
> The single load-bearing design decision in this architecture is the **common latent contract**: every method on the grid "must expose a joint latent usable by probes, SAEs and LEACE", and methods that only output cluster labels are excluded (§4.1 scope note). Every Aim 1 metric is computed on each joint latent **and** on each unimodal latent, so every number has a unimodal reference (§4.3). This means encoder wrappers cannot return just an embedding — they must return modality-specific latents *alongside* any fused output, or the underlap and over-alignment metrics (families B and C) become uncomputable.

The contract is reinforced organisationally in the work-division plan: each modality lead is "responsible for exposing their encoders' latents in a common format", while Aim 2 (probes, SAEs, LEACE erasure) is a cross-cutting stream that consumes whatever that format delivers. The same standardisation philosophy appears one layer down in the data plane, where workstream 1's mandate is to ingest everything "into a common format (SpatialData)". Two formats, one rule: interoperability is enforced at the interface, not per-method.

Sources: [project_proposal.md](/project_proposal.md#L200-L203), [project_proposal.md](/project_proposal.md#L316-L328), [project_proposal.md](/project_proposal.md#L212-L214)

## End-to-End Data Flow

The flowchart below traces a sample through the planned pipeline. The prerequisite intuition: data enters once through a standardisation gate, embeddings are *generated and cached* (never recomputed per fusion experiment), and all scientific measurement happens downstream of the latent interface — so adding a new encoder or fusion strategy extends the grid without touching the evaluation layer.

```mermaid
flowchart TD
    subgraph INGEST["1. Ingestion and standardisation - workstream 1"]
        A1["Badoual anchor: raw QPTIFF, Visium, H and E"] --> A2["Registration, segmentation, QC"]
        S1["Public support sets: HEST, spora, 10x, Causer"] --> A3["Probe-fit stores"]
        A2 --> A4["Common format: SpatialData"]
        A4 --> A5["Pseudospot generation + spatial splits"]
    end
    subgraph ENCODE["2. Encoder layer - workstreams 2-4"]
        A5 --> B1["H and E wrappers<br/>fixed um/px"]
        A5 --> B2["RNA wrappers<br/>harmonised preprocessing"]
        A5 --> B3["Protein wrappers<br/>marker-panel mapping"]
        B1 --> C[("Embedding cache<br/>PCA to fixed dimension")]
        B2 --> C
        B3 --> C
    end
    subgraph FUSE["3. Fusion layer - workstream 5"]
        C --> D1["early / late / cross-attention"]
        C --> D2["integration methods as operators"]
        D1 --> E[("Joint + unimodal latents")]
        D2 --> E
    end
    subgraph EVAL["4. Evaluation planes"]
        E --> F1["Aim 1: metric families A-E"]
        E --> F2["Aim 2: probes, SAEs, LEACE"]
        F1 --> G["Results dashboard + write-up"]
        F2 --> G
    end
```

Note where the two data sources diverge: public datasets (HEST, spora, 10x, Causer, and others) flow only into the **probe-fit stores**, never into headline evaluation. This split is codified as a rule — "public data may be used to fit probes or heads. All headline results should be reported on the Badoual dataset" — and it has a metric-level consequence: when two modalities come from different studies there are no true matches, so only distribution-level comparisons (Wasserstein, MMD) and within-dataset probes are admissible, not FOSCTTM.

Sources: [project_proposal.md](/project_proposal.md#L316-L328), [project_proposal.md](/project_proposal.md#L107-L131)

## Data Governance and the Held-Out Premise

The data flow above is constrained by a governance layer that is unusual and central to this project's credibility. Before any encoder runs, the team maintains a **held-out status audit** (§3.3): each candidate dataset's release date is compared against each encoder's release, and membership in published training lists (HEST, STimage-1K4M, scGPT-spatial, Novae, and others) is checked — producing a per-dataset, per-encoder admissibility matrix with explicit `Y/N/?/n/c` statuses. Two known contamination risks are flagged for resolution before any data freeze: possible overlap between the Badoual PhenoCycler data and Eva's Enable Medicine training corpus, and possible overlap between spora's head-and-neck cohorts and the anchor samples. Architecturally, this audit is an *input gate*: it determines which encoder–dataset pairs may legally enter the grid.

The second governance rule shapes storage: **"No data, model weights, or credentials in the repo — ever"** (CONTRIBUTING.md). The architecture therefore must treat all raw data as external (Zenodo, HuggingFace, 10x, author requests) and all embeddings as generated caches, with only code, configuration, and results metadata under version control.

Sources: [project_proposal.md](/project_proposal.md#L133-L164), [project_proposal.md](/project_proposal.md#L99-L105), [CONTRIBUTING.md](/CONTRIBUTING.md#L40-L49)

## Two Evaluation Planes over Shared Latents

Both aims consume the same latents, which is what makes their eventual comparison meaningful. **Aim 1** organises measurement into five families, each answering a different question about integration:

| Family | Question answered | Representative metrics |
|---|---|---|
| **A. Overlap** | What is shared across modalities? | Linear CKA, mutual-kNN alignment, FOSCTTM, Recall@k, cross-modal R², PID redundancy |
| **B. Underlap** | What stays modality-specific or is lost? | Retention ratio, kNN Jaccard, PID uniqueness/synergy + LSMI, modality-reliance perceptual score, shared/private decomposition |
| **C. Over-alignment** | Does integration force agreement where biology disagrees? | Discordance preservation score, residual recovery, alignment-vs-uniqueness plot |
| **D. Conventional** | Sanity and comparability with literature | ARI, NMI, ASW, cLISI (scIB); iLISI, kBET; Moran's I, PAS, CHAOS |
| **E. Robustness** | What happens when inputs are incomplete? | Missing-modality degradation, feature masking, noise, coordinate jitter |

**Aim 2** asks whether those latents encode known biology, operationalised through two primary questions: **Q1** (can the RNA–protein discordance exemplified by PD-L1 be recovered, preserved, and localised in the latent?) and the conditional **Q2** (are sub-dominant Treg and B-cell populations detectable, with a test 0 that first quantifies whether the premise even holds?), plus a ledger of secondary concepts governed by an explicit circularity rule — concepts defined from one modality are only informative when tested in latents from *other* modalities. The interpretability toolkit is layered: linear probes as baseline, sparse autoencoders for unsupervised feature discovery, LEACE for provable linear concept erasure, and intervention/steering only where a decoder exists. The proposal names the **key comparison linking both aims**: for PD-L1 discordance and sub-dominant populations specifically, is the signal better recovered in the integrated latent than in the best single-modality latent — i.e., does integration add biology, or only alignment?

Sources: [project_proposal.md](/project_proposal.md#L212-L247), [project_proposal.md](/project_proposal.md#L249-L289), [project_proposal.md](/project_proposal.md#L292-L300)

## Missing Modality and Uncertainty by Design

The README's project brief lists the data-science challenges that the architecture must absorb natively: learning "across different spatial resolutions", handling modalities that are "strongly paired, on adjacent sections, or missing altogether", and quantifying "the uncertainty of every reconstruction". In the benchmark framing, missing-modality behaviour is not a future model feature but a **present measurement**: family E drops one modality at inference time and reports the change in the A–C families, and the fusion axis's pairwise and single-modality configurations are themselves incomplete-modality runs. The methods named in the brief — cross-modal contrastive learning, morphology-guided deconvolution, optimal transport or graph-based spatial alignment — map onto the fusion axis's design space, while MaxFuse's weak-linkage cell↔spot matching addresses exactly the weak RNA–protein correlation situation that makes PD-L1 hard.

Sources: [README.md](/README.md#L69-L93), [project_proposal.md](/project_proposal.md#L245-L247), [project_proposal.md](/project_proposal.md#L203)

## From Plan to Code: The Current Scaffold

> [!TIP]
> The repository is a deliberate placeholder, and its few configuration lines already encode architectural commitments: the hatch wheel target is `src/model` (the package that will hold the harness), runtime dependencies are empty with the comment "add as we go" (heavy encoder stacks will be added per workstream, then locked via conda-lock), and pytest ships with `gpu` and `slow` markers excluded by default — reserved for the encoder-embedding workloads that will dominate compute.

Mapping planned components to what exists today makes the gap — and therefore the workstream sequencing — explicit:

| Planned component | Architectural layer | Evidence in plan | Repository today |
|---|---|---|---|
| `src/model` package | whole harness | wheel target in pyproject | empty `__init__.py`; only `import model` smoke test passes |
| Ingestion → SpatialData → pseudospots | layer 1 | workstream 1 | not present |
| Encoder wrappers + embedding cache | layer 2 | workstreams 2–4 | not present |
| Fusion + integration wrappers, metrics, dashboard | layers 3–4 | workstream 5 | not present |
| Dependency/environment management | cross-cutting | contributing rules | `environment.yml` + `conda-lock.yml` in place |

The workstream table (§5) is effectively the build order for this architecture: data & registration first (nothing downstream runs without the SpatialData layer), then the three modality wrapper streams in parallel, then evaluation & fusion. Note the caching discipline already specified in workstream 2 — patch extraction "at fixed µm/px; embedding cache" — which prevents the encoder grid from recomputing embeddings for every fusion experiment.

Sources: [pyproject.toml](/pyproject.toml#L14-L22), [pyproject.toml](/pyproject.toml#L5), [test_smoke.py](/tests/test_smoke.py#L1-L5), [project_proposal.md](/project_proposal.md#L316-L328), [CONTRIBUTING.md](/CONTRIBUTING.md#L44-L49)

## Suggested Reading Path

This page gave you the skeleton. Follow these routes to flesh it out, in recommended order: start with [Repository Layout and Current Status](3-repository-layout-and-current-status) to ground the scaffold mapping above in the actual tree, then [Data Infrastructure Roadmap](17-data-infrastructure-roadmap) for the layer-1 ingestion plan. The grid's axes are detailed in [Encoder Landscape: Candidates and Baselines](14-encoder-landscape-candidates-and-baselines) and [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods); the evaluation planes in [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information), [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information), and [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation). The biological tests driving Aim 2 are specified in [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) and [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection), with the ledger rules in [Concept Ledger and Circularity Rules](24-concept-ledger-and-circularity-rules). Finally, the engineering realisation of this architecture — environment locking, test markers, and review gates — lives in [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock), [Testing Strategy and Pytest Markers](26-testing-strategy-and-pytest-markers), and [Repository Rules and Review Process](27-repository-rules-and-review-process).