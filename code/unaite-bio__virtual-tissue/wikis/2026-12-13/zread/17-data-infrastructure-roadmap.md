

This page specifies how the Virtual Tissue team will build the data layer that the encoder benchmark depends on: a canonical store for three modalities, a gated data-freeze process, deterministic splits, and a loader API that encoder workstreams consume without ever touching raw deposits. It is the engineering plan behind the benchmark design documented in [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls) and [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods).

## Why Data Infrastructure Is a First-Class Deliverable

The project proposal lists infrastructure among the four deliverables: "data loaders, a fixed evaluation protocol, integration metrics, an interpretability toolkit" are to live in this GitHub repository. Data infrastructure is therefore not scaffolding around the science — it is one of the four things the project ships.
Sources: [project_proposal.md](project_proposal.md#L24-L28)

Two properties of the anchor dataset make this infrastructure unusually demanding. First, the Badoual samples are unprocessed, so "segmentation, registration and QC for the unprocessed samples fall to us. These choices must be standardised and documented, because they affect every downstream encoder" — the pipeline itself becomes part of the experimental method. Second, the value of the benchmark rests on the held-out premise, which is only verifiable if provenance (release dates, training-list membership, licences) is tracked as rigorously as the pixel data.
Sources: [project_proposal.md](project_proposal.md#L89-L93), [project_proposal.md](project_proposal.md#L133-L137)

The repository today provides none of this stack. `pyproject.toml` declares an empty dependency list with the comment "add as we go", `src/model/` contains only a package `__init__`, and the sole test asserts that the package imports. The environment file pins Python 3.11 plus tooling (pytest, ruff, pre-commit, conda-lock) but no data libraries. This is the honest Phase-0 baseline from which the roadmap below departs.
Sources: [pyproject.toml](pyproject.toml#L1-L8), [tests/test_smoke.py](tests/test_smoke.py#L1-L6), [environment.yml](environment.yml#L1-L13)

## Target Architecture: Four Tiers Behind a Freeze Gate

The proposal's data workstream states the target format explicitly: "Ingest Badoual data and public sets into a common format (SpatialData); registration QC; pseudospot generation; spatial splits". The architecture below organises those four responsibilities into tiers, with a **data-freeze gate** separating canonical storage from benchmark serving.
Sources: [project_proposal.md](project_proposal.md#L320)

```mermaid
flowchart TB
    subgraph T0["Tier 0 · raw deposits (outside the repo)"]
        BAD["Badoual same-section HNSCC<br/>unprocessed, sourcing TBC"]
        PUB["Public sets: HEST · SPATCH · spora<br/>10x CytAssist / Xenium · Causer · CORAL"]
    end
    subgraph T1["Tier 1 · canonical store (SpatialData)"]
        ING["source adapters"]
        REG["registration + QC"]
    end
    GATE{"data-freeze gate:<br/>held-out re-audit · Enable overlap<br/>spora overlap · panel coverage"}
    subgraph T2["Tier 2 · derived artifacts"]
        PSEUDO["pseudospots"]
        PATCH["fixed µm/px patches"]
        PANEL["marker-panel maps"]
    end
    subgraph T3["Tier 3 · benchmark serving"]
        SPLITS["deterministic splits + seeds"]
        PERT["perturbations"]
        LOAD["loader API"]
    end
    T0 --> ING --> REG --> GATE
    GATE -->|pass| T2 --> T3
    GATE -->|fail| BLOCK["block: resolve overlap or<br/>request missing files"]
    BLOCK --> T0
```

SpatialData is the right canonical layer for this project because a single section must simultaneously carry pixels (H&E, PhenoCycler QPTIFF), points and spot-level tables (Visium), per-cell tables with compartment statistics, and per-element coordinate transforms — exactly the heterogeneous structure the prototype notebook had to hand-assemble manually. Registration is placed inside Tier 1, before the gate, because same-section alignment is the ground truth on which Aim 1 and Aim 2 metrics are computed; a latent-scale error here would silently corrupt every downstream number.
Sources: [project_proposal.md](project_proposal.md#L320), [project_proposal.md](project_proposal.md#L253-L254)

> [!TIP]
> Order matters at the gate: the held-out re-audit must rerun at freeze time, not only at dataset-selection time. The proposal records that Eva's checkpoint was re-uploaded on 19 Aug 2026 "with no changelog", and that its pretraining list is still partly undisclosed — exposure can change silently between audit and freeze, so the audit is a recurring gate check, not a one-off [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology).

## The Ingestion Pipeline

Each source enters through the same six-stage path. The branching points encode the two structural differences between datasets: whether we must produce the processing ourselves (anchor data) or inherit it (public data), and whether the freeze-gate checks pass.

```mermaid
flowchart TD
    A["1 · acquire deposit:<br/>record licence, release date, checksum"] --> B["2 · adapter: parse native format<br/>Space Ranger · QuPath TSV · QPTIFF"]
    B --> C["3 · normalise into SpatialData:<br/>µm coordinates, bit-depth, marker names"]
    C --> D{"4 · anchor or public?"}
    D -->|anchor| E["segmentation, registration, QC<br/>standardised and documented"]
    D -->|public| F["inherit published processing,<br/>record provenance"]
    E --> G{"5 · freeze gate checks pass?"}
    F --> G
    G -->|no| H["resolve overlap / request<br/>missing files from authors"]
    H --> A
    G -->|yes| I["6 · emit derived artifacts and<br/>pin store version (freeze)"]
```

Stages 1–3 already have a working prototype for one public source: the Causer notebook loads Space Ranger outputs (`filtered_feature_bc_matrix.h5`, `tissue_positions_list.csv`, `scalefactors_json.json`, `tissue_hires_image.png`) into AnnData, and parses the QuPath cell table into a second AnnData object with compartment means stored as layers and µm centroids in `obsm["spatial"]`. These conventions — what goes in `X`, `obs`, `layers`, `obsm` — are exactly what the production adapters will formalise.
Sources: [notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb](notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L56-L87), [notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb](notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L129-L141)

Anchor ingestion (stage 4, anchor branch) is the hardest and cannot start until data lands: sourcing in the proposal is still marked "TBC", and the one documented contact is Cécile Badoual's reply confirming 6-plex panels on the first samples. The proposal commits these processing choices to documentation precisely because they "affect every downstream encoder".
Sources: [project_proposal.md](project_proposal.md#L83-L93)

## Lessons from the Prototype → Infrastructure Requirements

The EDA notebook doubles as a requirements document: every manual fix it performs is a defect class the adapters must handle systematically.

| Prototype observation | Evidence | Required infrastructure behaviour |
|---|---|---|
| Visium needs four files assembled by hand into one object | notebook loading cell | One `load_visium` adapter returning SpatialData with images + spots |
| QuPath export carries 4 repeated header rows and duplicate cells; ~268k rows collapse to 53,697 unique cells | notebook cleanup comments | Defensive ingestion with row-count QC assertions |
| Marker strings embed lot codes (`CD8-BX026` → `CD8`) | notebook normalisation | Canonical marker vocabulary shared with panel-coverage checks (KRONOS accepts only pretrained markers) |
| Compartment statistics (nucleus / cytoplasm / cell means) exist alongside whole-cell values | notebook layer construction | Layer conventions in the canonical store, not ad-hoc choices |
| Centroids are in µm; intensities are 8-bit "smaller values" | notebook comments | Documented coordinate unit and dtype/bit-depth metadata |
| Masked phase cross-correlation already imported for registration | notebook import | Reusable registration service, proven in prototype |
| Data lives at `../../data/…`, outside the repository | notebook path constant | Data-root convention + in-repo manifest with checksums |

Sources: [notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb](notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L56-L141), [project_proposal.md](project_proposal.md#L181), [project_proposal.md](project_proposal.md#L118-L121)

Two further gaps in the Causer deposit define adapter *fallback* behaviour. The public H&E is only the Space Ranger image at 3.28 µm/px — "too coarse for pathology encoders that expect about 0.5 µm per pixel" — and there is no registration file, so perhaps a third to a half of spots will have matching protein even after alignment. The patch extractor must therefore carry a fixed µm/px resampling policy, and registration QC must be a mandatory, reported step rather than an assumption. The missing assets (full-resolution H&E, registration, cell-type labels) were requested from the authors on 9 Nov 2026 and belong on an acquisition backlog.
Sources: [project_proposal.md](project_proposal.md#L120-L123)

> [!TIP]
> Keep large deposits outside git but make them reproducible: the notebook's `../../data` path shows the implicit convention already in use. The infrastructure counterpart is a manifest file inside the repo recording, per dataset: source URL/DOI, licence, public release date, checksum, and adapter version — the same fields the held-out audit consumes.

## Data Tiers and Their Usage Rules

The infrastructure must enforce the proposal's data governance rules mechanically, not by convention. Two tiers with different permissions flow through the same pipeline but diverge at the serving layer.

| | Anchor tier | Public tier |
|---|---|---|
| Contents | Badoual same-section HNSCC (+ adjacent-section control) | HEST-1k, SPATCH, spora, 10x CytAssist/Xenium, Causer, Jenkins, Simkin, IN-DEPTH, CORAL, UnumLocalia |
| Allowed use | All headline results | "fit probes or heads" only |
| Cross-source pairing | True same-section matches | "no true matches" between studies: FOSCTTM and match-based metrics not computable; only distribution-level comparisons (Wasserstein, MMD) |
| Gate checks | Enable Medicine overlap, spora overlap, panel coverage | Held-out status per encoder, recorded in the audit table |

Sources: [project_proposal.md](project_proposal.md#L129-L131), [project_proposal.md](project_proposal.md#L139-L152)

The loader API should make the tier visible: a loader flagged `tier=public` can serve probe-training tensors freely, while anchor tensors route through the frozen store only. This prevents the most damaging class of benchmark error — headline results leaking onto probe-fitted public data — at the type level rather than by reviewer vigilance.

## Invariants the Infrastructure Must Enforce

The benchmark holds five factors constant while encoders and fusion strategies vary ([Encoder Landscape](14-encoder-landscape-candidates-and-baselines)). Each constant maps to one infrastructure mechanism; if the mechanism is absent, the constant is aspirational.

| Held constant (proposal §4.2) | Infrastructure mechanism |
|---|---|
| Specimens and registration | One canonical registration per section; every latent keyed to shared coordinates |
| Spatial units (pseudospot default, cell where available) | Single pseudospot generator; all metrics computed per pseudospot (or cell) on the same tessellation |
| Embedding dimension control (PCA to a fixed dimension, as in HEST) | Standardised PCA step in the serving layer, applied identically to every encoder output |
| Splits and random seeds | Deterministic split factory — leave-one-sample-out over 6 folds plus spatial-block splits within samples; no random spot splits, due to spatial autocorrelation |
| Equal hyperparameter budget across fusion methods | Config-tracked experiment runs over the frozen store |

Sources: [project_proposal.md](project_proposal.md#L204-L209), [project_proposal.md](project_proposal.md#L304), [project_proposal.md](project_proposal.md#L214)

The perturbation engine extends this determinism to robustness evaluation: missing-modality degradation (drop one modality at inference), feature masking, noise and coordinate jitter must be reproducible transformations of the frozen artifacts, so that the robustness metrics in Aim 1 section E are comparable across encoders.
Sources: [project_proposal.md](project_proposal.md#L245-L247)

## The Serving Layer

Frozen artifacts are consumed by a loader API organised around the encoder families, which maps directly onto the proposal's division of work across contributors.

```mermaid
graph LR
    STORE[("frozen SpatialData store")] --> SPLIT["split factory:<br/>6-fold LOSO + spatial blocks"]
    STORE --> PERT["perturbation engine:<br/>mask · noise · jitter"]
    SPLIT --> LOAD["loader API"]
    PERT --> LOAD
    LOAD --> HE["H&E patch loader<br/>fixed µm/px"]
    LOAD --> RNA["RNA loader:<br/>harmonised preprocessing"]
    LOAD --> PROT["protein loader:<br/>marker-panel mapping"]
    HE --> CACHE["embedding cache"]
    RNA --> CACHE
    PROT --> CACHE
    CACHE --> EVAL["probes · fusion · metrics · dashboard"]
```

Each branch corresponds to a named workstream: patch extraction at fixed µm/px with an embedding cache (H&E), harmonised preprocessing and tokenisation (RNA), and marker-panel mapping producing cell and pseudospot embeddings (protein). Two serving requirements are easy to miss. First, fusion methods that accept raw counts (the proposal cites totalVI) must be reportable end-to-end, so the protein and RNA loaders must expose raw tensors, not only cached embeddings. Second, Aim 2 is cross-cutting: "each modality lead responsible for exposing their encoders' latents in a common format" — the common format is the cache schema, and it must be agreed before any encoder wrapper is written.
Sources: [project_proposal.md](project_proposal.md#L320-L328), [project_proposal.md](project_proposal.md#L194-L196)

## Phased Roadmap

The phases sequence the tiers above against real-world dependencies: public data is already accessible, anchor data is not, and the freeze gate cannot run until both land.

| Phase | Scope | Exit criterion |
|---|---|---|
| 0 — Bootstrap (current state) | Empty `dependencies` today; add data stack (spatialdata, scanpy/anndata, tifffile, scikit-image, squidpy) through the conda-lock workflow; define manifest schema and package layout | Reproducible environment; smoke tests extended beyond bare import |
| 1 — Canonicalise public sets | Adapters for Causer (fully characterised) and the downloadable public sets; provenance manifest populated with licence + release date | Every public set loads through one API with recorded provenance |
| 2 — Anchor acquisition & processing | Badoual data lands; standardised segmentation, registration and QC; adjacent-section control pairing; 6-plex panel recorded | QC report per sample, documented decisions |
| 3 — Freeze | Rerun gate checks (held-out re-audit, Enable overlap, spora overlap, panel coverage vs KRONOS/VirTues vocabularies); emit pseudospots, patches, panel maps; pin store version | Tagged, immutable store; open audit questions from §3.3 resolved or documented as limitations |
| 4 — Serve | Loader API, split factory, perturbation engine, embedding caches, results dashboard | Encoder and fusion workstreams consume loaders without touching raw deposits |

Sources: [project_proposal.md](project_proposal.md#L316-L328), [project_proposal.md](project_proposal.md#L104-L105), [project_proposal.md](project_proposal.md#L164)

Phase 3 carries the highest coordination cost because its checks cross-reference several still-open items: which Xenium samples HEST v1.3 added (metadata behind HEST terms), Eva's region-level pretraining list, whether IN-DEPTH CODEX images sit in KRONOS's private pretraining data, and COSIE-Foundation's training data. These are dataset-governance questions documented in detail in [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology); the roadmap's job is only to place them on the critical path.
Sources: [project_proposal.md](project_proposal.md#L164)

## How This Page Connects to the Rest of the Catalog

The roadmap is the delivery plan for data described elsewhere: the anchor dataset's biology and constraints live in [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc), the full public catalog in [Public Supporting Dataset Landscape](11-public-supporting-dataset-landscape), and the notebook-level detail of the Causer prototype in [Causer Dataset Exploratory Analysis Notebook](13-causer-dataset-exploratory-analysis-notebook). Downstream, the loader API's branches feed [Encoder Landscape: Candidates and Baselines](14-encoder-landscape-candidates-and-baselines), while split and perturbation semantics are specified in [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls). For the environment bootstrap in Phase 0, see [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock), and for how Phase 4's CLI-facing components should be tested, see [Testing Strategy and Pytest Markers](26-testing-strategy-and-pytest-markers).
