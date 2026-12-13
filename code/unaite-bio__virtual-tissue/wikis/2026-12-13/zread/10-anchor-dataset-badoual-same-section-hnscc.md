

This page documents the benchmark's anchor dataset: where it comes from, how its three modalities are arranged on tissue, why it satisfies the project's held-out tri-modal premise, which known limitations the evaluation design must absorb, and how its documented biology seeds the benchmark's two primary questions. It is the data-side counterpart to the benchmark design pages — everything downstream (encoders, fusion, metrics) is calibrated against this one dataset.

## Why One Dataset Anchors the Whole Benchmark

The proposal fixes a strict rule: public supporting datasets may be used to fit probes or heads, but **all headline results must be reported on the Badoual dataset**. This is what makes the project an encoder audit rather than a multi-dataset survey — by holding specimens, spatial units, probes and splits constant, differences in results are attributable to encoder and fusion choices alone. The proposal's gap analysis found no published study that varies pretrained encoders and fusion strategies across all three modalities on same-section tri-modal data held out from every tool's training and validation.

The dataset earns the "anchor" role through a combination of properties no single public alternative matches: true same-section alignment of H&E, Visium and PhenoCycler; a matched adjacent-section control; biology documented in the source preprint that converts directly into evaluation tasks; and an unprocessed state that supports the held-out premise.

Sources: [project_proposal.md](project_proposal.md#L129), [project_proposal.md](project_proposal.md#L55), [project_proposal.md](project_proposal.md#L94-L97)

## Section Design: Three Modalities, One Tissue Section

The defining property is spatial: PhenoCycler protein imaging and Visium transcriptomics are measured on **the same tissue section**, with H&E acquired after PhenoCycler cycling, and a **matched adjacent section** assayed with Visium alone serving as a control for the assay-induced perturbation of the triple-assayed workflow. This same-section vs adjacent-section contrast is deliberately preserved in evaluation — results are reported separately for the two section types rather than pooled.

```mermaid
flowchart LR
    subgraph T["HNSCC patient tumour"]
        S1["Section A — triple-assayed"]
        S2["Section B — adjacent, ST-only control"]
    end
    S1 --> PC["PhenoCycler<br/>single-cell protein"]
    PC --> HE["H&E<br/>acquired after cycling"]
    S1 --> VI["Visium<br/>whole transcriptome, spot-level"]
    S2 --> VIC["Visium<br/>same-site RNA control"]
    PC -. "same-section<br/>ground truth pairing" .-> VI
    S1 -. "~75% top-HVG overlap<br/>with ST-only section" .- S2
```

Each modality contributes a different resolution layer, which is exactly the structure the Virtual Tissue model is designed to exploit — H&E at single-cell morphology, Visium at spot-level transcriptomics, PhenoCycler at single-cell protein:

| Modality | What it measures | Spatial unit | Caveat specific to this dataset | Public availability |
|---|---|---|---|---|
| H&E | tissue morphology | single cell, by shape | acquired after PhenoCycler cycling; may differ from routine H&E | part of the sample package, unprocessed |
| Visium | whole transcriptome | spots holding several cells | openly on Zenodo since Dec 2024 — release-date exposure risk | public (Zenodo, Dec 2024) |
| PhenoCycler | multiplexed protein imaging | single cell | panel is **6-plex** on the team's samples (vs ~33 markers in the preprint) | unprocessed; platform overlap open question |

Sources: [project_proposal.md](project_proposal.md#L99-L105), [project_proposal.md](project_proposal.md#L62), [project_proposal.md](project_proposal.md#L306), [README.md](README.md#L59-L66)

## Provenance and Sourcing Status

Formal sourcing is marked **TBC** in the proposal. What is confirmed comes from a reply from Cécile Badoual (project mentor, Gustave Roussy), captured as a screenshot in the proposal: the team's samples number **6**, span a **cancer vs precancer axis**, are **unprocessed**, and carry a **6-plex** protein panel. Because the data is unprocessed, segmentation, registration and QC fall to the team — these processing choices must be standardised and documented, since they affect every downstream encoder identically and are therefore held constant across the benchmark.

![Screenshot of Cécile Badoual's email reply confirming 6 unprocessed samples and a 6-plex panel](https://github.com/unaite-bio/virtual-tissue/blob/main/assets/project_proposal/Screenshot%202026-10-27%20at%2017.27.56.png?raw=true)

The source study itself is the Badoual Lab preprint of same-section PhenoCycler + Visium in HPV-positive head and neck tumours ([bioRxiv 10.1101/2024.10.03.616510](https://doi.org/10.1101/2024.10.03.616510)), which is listed as the first reference in the proposal.

Sources: [project_proposal.md](project_proposal.md#L83-L87), [project_proposal.md](project_proposal.md#L89-L90), [project_proposal.md](project_proposal.md#L92-L93), [project_proposal.md](project_proposal.md#L341)

## What the Samples Imply for the Project

Three structural consequences follow directly from the sample properties. First, **processing becomes part of the project** — the unprocessed state means the team owns segmentation, registration and pseudospot generation, and these steps are part of the held-constant design surface. Second, **the cancer vs precancer axis is a new biological dimension**: whether PD-L1 discordance and spatially dispersed immune populations differ between precancerous lesions and cancer extends the primary questions naturally, though with 6 samples the analysis is descriptive, not statistical. Third, **the 6-plex panel constrains question scope**: the Q1 discordance atlas covers at most 6 markers on these samples, and Q2 is feasible only if the panel includes Treg markers (e.g. FOXP3, CD4) and B-cell markers (e.g. CD20).

> [!TIP]
> Held-out status is **per modality, not per dataset**. The Visium data has been openly on Zenodo since December 2024, so any model released after that date could in principle have seen it — yet as of the 3 Nov 2026 check, these samples appear in no HEST version (the public file listing names all 1,276 samples). The PhenoCycler arm is unprocessed, making prior exposure unlikely but not provable, because the Enable Medicine platform question still applies to any samples already processed on that platform.

Sources: [project_proposal.md](project_proposal.md#L89-L93), [project_proposal.md](project_proposal.md#L96), [project_proposal.md](project_proposal.md#L97)

## The Documented Biology the Benchmark Tests

The dataset is not just held-out data — its preprint documents biology that the proposal converts into two primary evaluation questions, both grounded in observations made **in this exact dataset**, where same-section measurement provides direct ground truth.

**Q1 — RNA–protein discordance.** PD-L1 protein (PhenoCycler) appeared more localised and intense than *CD274* RNA (Visium), while podoplanin, TCF-1 and CD14 showed concordant RNA and protein patterns (Fig 3 of the preprint). PD-L1 is clinically consequential as the main biomarker for immunotherapy response, making this the highest-stakes discordance case.

**Q2 — sub-dominant immune populations (conditional).** The preprint states that Tregs and B cells, typically sparsely distributed, were rarely the dominant cell type in any single Visium spot and were therefore hard to distinguish in Visium — while PhenoCycler resolves them at single-cell level. Q2 is explicitly conditional: its first deliverable is quantifying per-spot Treg and B-cell fractions from PhenoCycler pseudospots, and it proceeds only if enough spots exist where these populations are present but sub-dominant.

Both cases are adversarial by construction: a model that simply aligns modalities could score well while destroying exactly the biology that matters. Detailed test designs live on their own pages — see [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) and [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection).

```mermaid
flowchart TD
    DS["Badoual same-section HNSCC"]
    DS --> P1["True tri-modal<br/>same-section alignment"]
    DS --> P2["Unprocessed samples"]
    DS --> P3["Preprint-documented biology"]
    DS --> P4["6 samples, cancer + precancer"]
    P1 --> R1["Pseudospot pairing =<br/>FOSCTTM / cross-modal ground truth"]
    P2 --> R2["Held-out premise plausible;<br/>processing owned by team"]
    P3 --> R3["Q1 discordance tests +<br/>conditional Q2 immune tests"]
    P4 --> R4["Leave-one-sample-out,<br/>6-fold spatial splits"]
```

Sources: [project_proposal.md](project_proposal.md#L65-L75), [project_proposal.md](project_proposal.md#L253), [project_proposal.md](project_proposal.md#L262-L264)

## Known Limitations and Design Responses

The proposal is explicit that the anchor dataset is small and assay-shifted, and pairs each limitation with a design response rather than ignoring it. Understanding this mapping is essential for developers implementing the controls and split logic:

| Limitation | Why it matters | Design response |
|---|---|---|
| Very few patients and sections | underpowered for generalisation claims on its own | headline dataset only; supporting public data for probe training; leave-one-sample-out reporting |
| Triple-assayed section has higher mitochondrial fraction; only ~75% top-HVG overlap with ST-only section | assay-induced shift confounds same-section vs adjacent comparisons | report PP+ST vs ST-only results separately; assay-shift robustness control |
| H&E acquired after PhenoCycler cycling | may differ from routine H&E that encoders were pretrained on | benign perturbation stability controls (stain jitter); section-identity shortcut test |
| HNSCC is represented in TCGA | patients unseen, but the tissue type may have been seen by pathology encoders | acknowledged as residual exposure in the held-out audit |
| Possible Enable Medicine overlap | PhenoCycler data processed on Enable's platform; Eva's training includes Enable-platform data plus unspecified "additional multiplexed images" | **must resolve before data freeze**; flagged via the "?" status in the held-out table |
| Possible spora overlap | spora includes head-and-neck multiplex cohorts; VirTues-sp32 trained on 32 named cohorts | confirm none contains the Badoual or UPMC-HNC samples **before data freeze** |

The adjacent-section effect itself was measured by the source study: same-section and consecutive Visium sections shared ~75% of their top 3,000 highly variable genes, with differences concentrated in tumour spots and attributed to the use of consecutive sections. The negative-control suite (label-shuffle, random-feature, section-identity shortcut, assay-shift robustness) is adapted from the training-free audit and HESCAPE.

Sources: [project_proposal.md](project_proposal.md#L99-L105), [project_proposal.md](project_proposal.md#L62), [project_proposal.md](project_proposal.md#L308-L314)

## Held-Out Status Snapshot

The proposal maintains a per-dataset, per-encoder-family exposure audit (checked 3 Nov 2026). For the Badoual Visium row — the modality with public exposure — every checkable encoder family is clear except one:

| Encoder family | Badoual Visium (Dec 2024) |
|---|---|
| H&E foundation models (UNI/UNI2, CONCH, Phikon, CTransPath) | N — released after, or not in corpora |
| SEAL, H2O | N |
| STORM | n/c — no public weights or full training list |
| RNA foundation models (scGPT, Geneformer, UCE, CellPLM, Nicheformer, Novae) | N |
| KRONOS | N |
| VirTues-sp32 | N |
| **Eva** | **?** — PhenoCycler processed on Enable Medicine platform; Eva checkpoint re-uploaded 19 Aug 2026 with no changelog |
| Translators (ROSIE, GigaTIME, MIPHEI-ViT, HistoPlexer) | N |

This is a snapshot, not the methodology. How release dates are compared, how training lists are checked, and why some cells are marked "?" or "n/c" is documented in [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology).

Sources: [project_proposal.md](project_proposal.md#L133-L141), [project_proposal.md](project_proposal.md#L157)

## From Samples to Splits: What Lands in the Repo

For developers, the anchor dataset defines the shape of the first engineering workstream. Workstream 1 owns ingesting Badoual data (and public sets) into a common **SpatialData** format, registration QC, pseudospot generation, and spatial splits. The split design derives directly from the cohort structure: **leave-one-sample-out with 6 folds** across the cohort as the primary split, with spatial-block splits within samples — random spot splits are explicitly forbidden because of spatial autocorrelation. Results are reported for cancer and precancerous samples separately as well as pooled, and for same-section (PP+ST) versus adjacent-section (ST-only) separately.

At the current repository state there is no data-loading code yet (`src/model/` contains only a package stub), so this page describes the dataset contract that future ingestion code must satisfy. The infrastructure plan is tracked in [Data Infrastructure Roadmap](17-data-infrastructure-roadmap) and the full pipeline design in [Planned Architecture and Data Flow](5-planned-architecture-and-data-flow).

Sources: [project_proposal.md](project_proposal.md#L320), [project_proposal.md](project_proposal.md#L302-L306), [src/model/\_\_init\_\_.py](src/model/__init__.py#L1-L1)

## Where to Read Next

The anchor dataset sits at the centre of the Data Landscape section, and each neighbouring page expands one of its facets:

- **Before this page**: [Modality Complementarity: H&E, Visium, PhenoCycler](7-modality-complementarity-hande-visium-phenocycler) explains why tri-modal same-section data matters at all.
- **Next**: [Public Supporting Dataset Landscape](11-public-supporting-dataset-lantscape-11) — actually [Public Supporting Dataset Landscape](11-public-supporting-dataset-lantscape) — covers the probe-training and comparison datasets listed under the "headline results on Badoual only" rule. Use the catalog link [Public Supporting Dataset Landscape](11-public-supporting-dataset-landscape).
- **Depth on exposure**: [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology) documents how the per-modality held-out table is produced and maintained.
- **Question design**: [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) and [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection) turn the preprint's observations into concrete test protocols.
- **Evaluation consequence**: [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls) details the split and control logic summarised above.