

This page specifies the architectural blueprint of **Genesis** — the foundation multimodal ovarian dataset that constitutes AthenaBIO's first deliverable. It covers the four pillars of the design: the donor cohort, the compartment-level sampling architecture, the modality matrix, and the coordinate framework that binds every measurement into one queryable resource. Assay protocols, QC implementation, and benchmark evaluation are owned by their dedicated pages and are cross-referenced here only at the design level.

Sources: [README.md](/README.md#L26-L27)

## Design Thesis: A Reference, Not a Study

Genesis is not designed to answer a single hypothesis; it is designed to be a **uniformly processed, community-shareable multimodal atlas of the aging human ovary**. That framing drives every downstream decision in this document: processing must be uniform (one pipeline, not lab-specific variants), the artifact must be community-shareable (open and FAIR-compliant), and the modality coverage must be multimodal (expression, chromatin, protein, and spatial context measured on matched tissue). The explicit intent is that the same resource serves two constituencies at once — researchers asking hypothesis-driven questions and teams pretraining multimodal foundation models of the ovary.

This is a deliberate response to a structural gap: ovarian biology has no reference dataset that private markets will build, because no single sponsor can capture the value of a public reference. Genesis is the fund's first proof that philanthropic coordination can produce one. For the full field-level diagnosis, see [Field Bottleneck Analysis](3-field-bottleneck-analysis).

Sources: [README.md](/README.md#L26-L27), [README.md](/README.md#L37-L39)

## The Cohort: 161 Donor Ovaries as the Sampling Frame

The atlas draws on an **existing biobank of cryopreserved tissue from 161 donor ovaries**. Two properties of this sampling frame carry most of the design weight. First, the tissue comes from post-mortem organ donors **without known gynecological pathology** — the brief flags this explicitly as extremely valuable, because it yields a normal-tissue reference in which aging trajectories are not confounded by disease lesions. Second, the cohort's age structure is deliberately non-uniform: coverage begins at age 12 and is dense across the 20s, giving the atlas statistical depth where ovarian reserve decline begins to register, rather than a thin uniform spread across the whole age axis.

| Design parameter | Specification | Architectural role |
|---|---|---|
| Tissue source | Existing cryopreserved biobank | No prospective collection delay; the atlas starts from banked, validated material |
| Donor count | 161 donor ovaries | Single-cohort scale target for the first release |
| Donor type | Post-mortem organ donors | Normal ovary reference, not a disease cohort |
| Pathology filter | No known gynecological pathology | Removes confounding pathology from aging signals |
| Age coverage | From age 12, dense across the 20s | Trajectory modeling with depth where reserve loss begins |
| Compartments | Cortical and medullary, both sampled | Preserves compartment-specific biology end to end |

The 161-donor frame also has a reserved structural role beyond the visible atlas: **30 of the 161 donors are withheld** as a hidden test set for the ovarian biology benchmark, so every model trained on the released atlas has a blind evaluation path. The benchmark scheme itself is specified in [Ovarian Biology Benchmark](7-ovarian-biology-benchmark).

Sources: [README.md](/README.md#L26-L29), [README.md](/README.md#L35-L35), [README.md](/README.md#L67-L67)

## Sampling Architecture: Two Compartments, One Pipeline, Adjacent Sections

The tissue-level architecture resolves a core tension in multimodal atlases: spatial context and deep molecular profiling pull material in opposite directions. Genesis resolves it through three coupled mechanisms, all visible in the design text.

**Compartment-level dissection.** Samples are taken from both the **cortical and medullary compartments** of each ovary, so follicle-dense cortex and stromal medulla are carried through the pipeline as separately identified materials rather than homogenized together.

**A single standardized pipeline.** All tissue, from all donors and compartments, runs through **one standardized pipeline specifically to minimize batch effects**. This is a design constraint fixed before the first sample — the alternative (each site processing its own tissue) is exactly the fragmentation the fund exists to eliminate.

**Adjacent-section assay assignment.** Cryosections are assigned to **adjacent-section assays**, with high-resolution **single-cell spatial transcriptomics** positioned to preserve follicular architecture on the section series. Because serial cryosections interrogate nearly the same tissue region, the dissociated single-cell modalities profile material matched to the spatially imaged section.

> [!TIP]
> Adjacent-section assignment is the linchpin of the whole design. It converts "matched tissue" from a loose biological claim into a geometric one: modalities measure the same tissue region displaced only by section thickness, which is what later makes cell-level registration between spatial and dissociated data defensible rather than aspirational.

The flow from biobank to modality assignments is summarized below — each branch shows where the design fixes a decision before execution.

```mermaid
flowchart TD
    A["Existing cryopreserved biobank<br/>161 donor ovaries · no known gynecological pathology"] --> B["Compartment dissection"]
    B --> C["Cortical compartment"]
    B --> D["Medullary compartment"]
    C --> E["Single standardized pipeline<br/>batch-effect minimization by construction"]
    D --> E
    E --> F["Cryosectioning"]
    F --> G["Adjacent-section series<br/>high-res single-cell spatial transcriptomics<br/>follicular architecture preserved"]
    E --> H["Cells / nuclei from matched tissue"]
    H --> I["scRNA-seq · snRNA-seq"]
    H --> J["snATAC-seq · scATAC-seq"]
    H --> K["MS-based proteomics"]
```

Sources: [README.md](/README.md#L31-L33)

## The Modality Matrix

The modality set is chosen so that each layer of ovarian biology is measured, and the layers are jointly interpretable. The design text is explicit about the linking intent: paired single-cell and single-nucleus methods exist **to link gene expression with chromatin accessibility and gene regulatory programs**, and the **mass spectrometry-based proteomics** layer extends the linkage to protein abundance.

| Modality | Biological layer captured | Design role in the atlas |
|---|---|---|
| High-resolution single-cell spatial transcriptomics | Transcriptomes in intact tissue context | Anchors cell identity to follicular architecture via adjacent sections |
| scRNA-seq / snRNA-seq (joint or paired) | Gene expression and cell states | Deep profiling of matched tissue, nuclear and whole-cell views |
| snATAC-seq / scATAC-seq | Chromatin accessibility | Connects expression to gene regulatory programs |
| MS-based proteomics | Protein abundance | Completes the RNA → regulation → protein chain |

Note the deliberate symmetry in the assay pairs: **sc/sn** coverage on both the RNA and ATAC axes means the atlas captures biology in whole cells *and* in nuclei isolated from the same matched tissue, hedging against the dissociation biases of either preparation alone. The protocol-level details of each assay — platforms, depth, and chemistry — are out of scope here and are specified in [Multi-Omics Assay Stack](5-multi-omics-assay-stack).

Sources: [README.md](/README.md#L31-L33)

## Registration: The Common Coordinate Framework

Measurements only become an atlas when they can be co-queried, and the design states the integration contract precisely: study design **balances age, batch, and compartment across runs**, embeds **shared reference controls and bridging samples** with **rigorous QC**, so that **modalities can be registered into a common coordinate framework at the donor, sample, and cell level**.

Three design elements make that registration possible rather than nominal:

| Mechanism | What it controls | Registration effect |
|---|---|---|
| Single standardized pipeline | Pre-analytical batch effects | All samples enter downstream analysis identically processed |
| Age / batch / compartment balancing | Confounded study design | Aging signals separable from run and compartment effects |
| Shared reference controls | Run-to-run drift | Cross-run comparability against common anchors |
| Bridging samples | Modality and batch joins | Modalities and runs stitchable into one framework |
| Rigorous QC | Data integrity before registration | Only QC-passed measurements enter the coordinate system |

The coordinate framework itself is hierarchical — the design fixes identity at **three levels**, so any measurement can be addressed from coarse to fine:

```mermaid
flowchart TB
    subgraph L1["Level 1 · Donor"]
        D["Donor identity, age, pathology status"]
    end
    subgraph L2["Level 2 · Sample"]
        S["Compartment, section ID, batch assignment"]
    end
    subgraph L3["Level 3 · Cell"]
        C["Spatial coordinate + assay-specific barcode"]
    end
    D --> S --> C
    M1["Spatial transcriptomics"] --> C
    M2["sc/sn RNA-seq"] --> C
    M3["sn/sc ATAC-seq"] --> C
    M4["MS proteomics"] --> C
```

> [!TIP]
> Bridging samples are the join key of this architecture. Shared controls make runs comparable, but bridging samples are what let an RNA measurement from one run and an ATAC measurement from another be attributed to the same donor–sample–cell address — without them, the coordinate framework fragments into batch-local islands that no foundation model can traverse.

The operational QC protocols and metadata standards that implement this framework are detailed in [Harmonization and QC Framework](6-harmonization-and-qc-framework).

Sources: [README.md](/README.md#L35-L35)

## Dual Use: Hypothesis Science and Foundation-Model Pretraining

The release model is engineered for two consumption modes from day one. The resource is **deposited with open, FAIR-compliant data access**, and the release includes not just raw data but **processed objects and detailed protocols** — the packaging choice that determines whether outside teams can actually reuse the atlas.

**Mode 1 — hypothesis-driven research.** The design names concrete query classes the atlas is built to answer: which **cell states, regulatory programs, or stromal changes track ovarian reserve loss**. These are cross-modality questions by construction — answering any of them requires the expression–chromatin–protein–spatial linkage the modality matrix provides.

**Mode 2 — foundation-model pretraining.** The same resource is explicitly framed as the corpus for **pretraining a multimodal foundation model of the ovary**. The coordinate framework is what makes this tractable: a model needs donor/sample/cell-aligned measurements across modalities, which is exactly what registration at three levels produces.

```mermaid
graph LR
    A["Balanced design<br/>age · batch · compartment"] --> R["Registered, FAIR-open atlas<br/>processed objects + protocols"]
    B["Common coordinate framework<br/>donor → sample → cell"] --> R
    R --> U1["Hypothesis-driven research<br/>reserve-loss trajectories"]
    R --> U2["Multimodal foundation model<br/>pretraining corpus"]
    U2 -. blind evaluation .-> H["Hidden test set<br/>30 withheld donors"]
```

The evaluation path for pretrained models — task definitions and submission mechanics for the withheld-donor benchmark — is specified in [Ovarian Biology Benchmark](7-ovarian-biology-benchmark), and the six release criteria the dataset must satisfy are defined in [AI-Ready Data Criteria](8-ai-ready-data-criteria).

Sources: [README.md](/README.md#L37-L37), [README.md](/README.md#L46-L46), [README.md](/README.md#L67-L67)

## Delivery Milestones Within the Atlas Program

Genesis is framed as a **feasibility probe for the larger vision** — a first clear deliverable that lets the fund build iteratively rather than commit to the full program on faith. The design carries two concrete early milestones: **by year 2**, the program targets the **largest single ovarian multimodal dataset available** together with a **first version of a common standard for recording ovarian data**, which turns the atlas into the de facto template the funded labs adopt. The year-5 horizon completes the arc: the Genesis tissue reference released with the hidden benchmark test set in use by outside groups.

The gating logic — how these milestones map onto the fund's three phases and go/no-go decisions — is covered in [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates).

Sources: [README.md](/README.md#L39-L39), [README.md](/README.md#L45-L50)

## Where to Go Next

The atlas design defines *what* is built; the remaining Genesis Reference Dataset pages specify *how*. Recommended progression:

1. **[Multi-Omics Assay Stack](5-multi-omics-assay-stack)** — protocol-level detail on the spatial, RNA, ATAC, and proteomic assays summarized in the modality matrix above.
2. **[Harmonization and QC Framework](6-harmonization-and-qc-framework)** — the operational QC, metadata, and harmonization machinery behind the common coordinate framework.
3. **[Ovarian Biology Benchmark](7-ovarian-biology-benchmark)** — task definitions and evaluation scheme for the 30-donor hidden test set.
4. **[AI-Ready Data Criteria](8-ai-ready-data-criteria)** — the six release criteria that formalize what "AI-ready" means for the deposited resource.