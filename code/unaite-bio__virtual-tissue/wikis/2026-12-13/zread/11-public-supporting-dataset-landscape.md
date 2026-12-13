

This page maps the thirteen public datasets catalogued in §3.2 of the project proposal — everything the benchmark draws on **besides** the Badoual anchor. The core tension to internalise before touching any of this data: these sources exist to *train interpretation machinery* (probes, heads) and to *support external comparison*, never to host headline results.
Sources: [project_proposal.md](/project_proposal.md#L107-L108)

## Role in the Benchmark: Probe Fuel, Not Headline Stage

The proposal draws a hard two-tier boundary. The anchor dataset (six same-section tri-modal HNSCC samples) carries every headline number; the public sets feed the tools that interrogate the anchor's latent spaces. The proposal states it as a one-line rule: *"public data may be used to fit probes or heads. All headline results should be reported on the Badoual dataset."* This is not bureaucratic caution — the entire held-out premise of the benchmark (§2.2) collapses if evaluation data leaks into training.
Sources: [project_proposal.md](/project_proposal.md#L129-L129), [project_proposal.md](/project_proposal.md#L53-L56)

```mermaid
flowchart TB
    PUB["Public supporting data §3.2<br/>13 candidate sources"]
    ANCHOR["Badoual anchor §3.1<br/>same-section H&E + Visium + PhenoCycler"]
    PUB -->|"fit probes / heads only"| PROBE["Fitted probes, SAEs, heads"]
    ANCHOR -->|"latents from every<br/>encoder x fusion cell"| EVAL["Aim 1 + Aim 2 evaluation"]
    PROBE --> EVAL
    EVAL --> RESULT["Headline benchmark numbers"]
    PUB -.->|"external comparison:<br/>distribution-level metrics only"| RESULT
```

> [!TIP]
> When you add a loader or notebook for any §3.2 dataset, keep its outputs structurally separated from anchor evaluation runs. A probe or head fitted on public data is legitimate; a headline metric computed on public data invalidates the benchmark's held-out claim.

Sources: [project_proposal.md](/project_proposal.md#L129-L129)

## The Catalogue at a Glance

The proposal enumerates thirteen sources. Note the spread: some are tri-modal (rare), some RNA-only partners, one is a massive protein-only corpus, and one — the COSIE periodontal dataset — is flagged as possibly nonexistent in public form.
Sources: [project_proposal.md](/project_proposal.md#L109-L127)

| # | Dataset | Modalities | Cohort / tissue | Access | Landscape role |
|---|---|---|---|---|---|
| 1 | HEST-1k | H&E + ST (incl. Visium) | multi-tissue | public (Hugging Face listing) | the standard H&E↔ST pairing corpus |
| 2 | COSIE periodontal | H&E + Visium HD (section 1); PhenoCycler/CODEX + Visium HD (section 2) | periodontal | **no download found** (checked 2 Nov 2026) | only candidate pairing PhenoCycler with Visium HD |
| 3 | SPATCH (Ren et al., 2025) | Visium HD + other ST + adjacent CODEX + annotated H&E | human tumours | published with study | platform-spanning ST with protein adjacency |
| 4 | spora (EPFL) | multiplex protein, 5 technologies (incl. CODEX) + H&E on ~31% of tiles | 13,546 images, 5,477 patients, 35 cohorts, 14 tissue origins | spora.bioimagearchive.org | protein-scale corpus with masks and cell types |
| 5 | 10x Visium CytAssist G&P | same-spot RNA + 35-antibody ADT (31 targets + 4 isotype controls) + H&E | human tonsil, breast cancer | 10x Genomics, CC BY 4.0 | PD-L1/CD4/CD8/CD20 present, **no FOXP3**; sequencing-based protein |
| 6 | 10x Xenium Protein | same-cell RNA (405/477-gene panels) + 27 proteins + H&E, same section | RCC; clear cell RCC | 10x Genomics, CC BY 4.0 | panel includes PD-L1, PD-1, LAG-3 |
| 7 | UnumLocalia | Xenium 5k + COMET 16-plex + H&E, same FFPE section | 4 TMA cores (HCC, non-tumour liver, tonsil, hepatocellular adenoma) | Zenodo 21713660 | independently generated same-section tri-modal, with alignment matrices |
| 8 | Haist et al. 2026 | 53-plex CODEX + H&E same section; 98-gene RNA panel adjacent (one TMA) | 78 HNSCC patients, 3 TMAs, 390 cores | study publication | HNSCC with PD-L1, FOXP3, CD4, CD8, CD20 |
| 9 | Causer et al. 2023 | Visium + H&E (same section); 11-plex PhenoCycler (adjacent section) | HPV+ oropharyngeal SCC (sample MAR21) | UQ eSpace, open | already ingested — see dedicated section below |
| 10 | Jenkins et al. 2025 | Visium CytAssist; PhenoCycler-Fusion on request | 10 HNSCC (7 HPV+) | Zenodo 14284038, CC BY 4.0 | HNSCC RNA cohort near the anchor's tissue type |
| 11 | Simkin et al. 2026 | Visium (fresh frozen) + Visium HD (FFPE), RNA only | 26 HNSCC tumours, HPV+/− | GEO GSE268014 | candidate Visium partner for Haist protein |
| 12 | IN-DEPTH (Yiu et al. 2026) | CODEX + CosMx/GeoMx + H&E, same slide | DLBCL + tonsil | Zenodo 14639480, CC BY 4.0 (~86 GB) | same-slide tri-modal, non-head-and-neck; COSIE's tutorial 10 |
| 13 | CORAL (He et al. 2025) | CODEX (48 regions, ~1.5M cells) + Visium on adjacent sections (22 samples) | 13 HCC patients, pre/post checkpoint inhibition | Zenodo 15392699, CC BY 4.0 | FOXP3/CD4/CD20 + adjacent Visium — the named public example for Q2 |

Sources: [project_proposal.md](/project_proposal.md#L109-L127), [project_proposal.md](/project_proposal.md#L372-L375), [project_proposal.md](/project_proposal.md#L264-L264)

## Composition: Four Clusters and What Each Buys You

The catalogue is not a flat list — it clusters by modality topology, and each cluster serves a different function in the benchmark. Same-section tri-modal sets (UnumLocalia, 10x Xenium Protein, IN-DEPTH) are the closest structural analogues to the anchor's central premise — all modalities resolved on one section — and UnumLocalia is explicitly valued for being *"independently generated same-section"* despite its small size.
Sources: [project_proposal.md](/project_proposal.md#L114-L115), [project_proposal.md](/project_proposal.md#L126-L126)

The adjacent/partial cluster (Haist, CORAL, SPATCH, COSIE periodontal, Causer) trades perfect alignment for scale or tissue match: Haist brings 78 HNSCC patients with a 53-plex panel covering the exact Q2 markers (FOXP3, CD4, CD20), CORAL supplies Visium on *adjacent* sections for the same cells, and Causer is the one set already under analysis. The H&E+RNA cluster (HEST-1k, Jenkins, Simkin) provides pairing depth without protein, and the protein-scale cluster (spora, 10x CytAssist G&P) contrasts imaging-based protein with sequencing-based ADT readouts.
Sources: [project_proposal.md](/project_proposal.md#L110-L117), [project_proposal.md](/project_proposal.md#L125-L127)

```mermaid
flowchart LR
    subgraph TRI["Same-section tri-modal"]
        UL["UnumLocalia<br/>Xenium 5k + COMET 16-plex + H&E"]
        XE["10x Xenium Protein<br/>RNA + 27 proteins + H&E"]
        IN["IN-DEPTH<br/>CODEX + CosMx/GeoMx + H&E"]
    end
    subgraph ADJ["Adjacent / partial tri-modal"]
        HA["Haist<br/>53-plex CODEX + H&E, RNA adjacent"]
        CO["CORAL<br/>CODEX + Visium adjacent"]
        SP["SPATCH<br/>Visium HD + adjacent CODEX"]
        CU["Causer<br/>Visium + H&E, PhenoCycler adjacent"]
        CS["COSIE periodontal<br/>modalities split across sections"]
    end
    subgraph HR["H&E + RNA"]
        HE["HEST-1k"]
        JS["Jenkins / Simkin"]
    end
    subgraph PR["Protein-scale corpora"]
        SPO["spora<br/>13,546 images"]
        CY["10x CytAssist G&P<br/>RNA + 35-Ab ADT"]
    end
```

One dataset deserves a double-take: **HEST-1k appears on both sides of the project's ledger** — as a related benchmark in §2.1 and as supporting data here. It is also the pretraining ground of most molecularly aligned pathology encoders under consideration, which is precisely why its membership lists matter for the held-out audit.
Sources: [project_proposal.md](/project_proposal.md#L36-L38), [project_proposal.md](/project_proposal.md#L173-L174)

Sources: [project_proposal.md](/project_proposal.md#L109-L127)

## Access, Licensing and Availability Risks

Three entries carry explicit risk flags that any developer ingesting data must clear first. The COSIE periodontal dataset has **no public download found** as of the 2 Nov 2026 check — the tutorials load local files and no data availability statement exists — so its entry is marked *"confirm or remove"*. Jenkins' PhenoCycler-Fusion layer is available only on request, and Causer's most valuable artefacts (full-resolution H&E, registration, cell-type labels) were formally requested from the authors on 9 Nov 2026 and remain pending.
Sources: [project_proposal.md](/project_proposal.md#L110-L110), [project_proposal.md](/project_proposal.md#L123-L124)

| Dataset | Access route | Licence | Open risk |
|---|---|---|---|
| HEST-1k | public file listing (Hugging Face) | — (check per-sample) | v1.3 Xenium additions behind terms |
| COSIE periodontal | none found | — | confirm or remove |
| spora | spora.bioimagearchive.org | — | H&E coverage only ~31% of tiles |
| 10x CytAssist G&P / Xenium Protein | 10x Genomics | CC BY 4.0 | fixed panels (no FOXP3 on CytAssist) |
| UnumLocalia | Zenodo 21713660 | — | small (4 TMA cores) |
| Causer | UQ eSpace | re-use with attribution | missing H&E resolution, registration, labels |
| Jenkins | Zenodo 14284038 | CC BY 4.0 | protein layer on request |
| Simkin | GEO GSE268014 | — | RNA only |
| IN-DEPTH | Zenodo 14639480 | CC BY 4.0 | ~86 GB; possibly seen by KRONOS |
| CORAL | Zenodo 15392699 | CC BY 4.0 | protein images not public (tables only) |

Sources: [project_proposal.md](/project_proposal.md#L109-L127), [project_proposal.md](/project_proposal.md#L159-L162)

## Causer et al. 2023: The One Already Ingested

Causer is the only §3.2 entry with a file-level audit in the proposal and the only one physically present in the working environment. The deposit is open on UQ eSpace and covers one HPV+ oropharyngeal tumour (sample MAR21) with Visium + H&E on the same section and an 11-plex PhenoCycler on an adjacent section — but the panel **lacks PD-L1 and FOXP3**, so it cannot serve Q1 or Q2 directly.
Sources: [project_proposal.md](/project_proposal.md#L117-L117)

| Component | What the deposit gives | Gap found |
|---|---|---|
| PhenoCycler | QPTIFF, DAPI + 11 markers, 0.38 µm/px, 8-bit, ~4.3 × 3.6 mm; QuPath table of 268,485 cells | no cell-type labels; four repeated header rows to strip |
| Visium | 2,077 spots × 17,943 genes; *CD274* and *FOXP3* in the gene list; pathologist annotations | — |
| H&E | Space Ranger high-resolution image only, 3.28 µm/px | too coarse for encoders expecting ~0.5 µm/px; the ~0.93 µm/px input image is absent |
| Alignment | — | no registration file; an estimated one-third to one-half of spots may have matching protein |
| Other archives | SEP21 and P5 zips (7–19 MB) | not opened — too small to hold full scans |

Sources: [project_proposal.md](/project_proposal.md#L118-L123)

Sources: [project_proposal.md](/project_proposal.md#L117-L123)

## The Combining-Sources Constraint

This is the quiet structural rule that shapes every analysis touching two datasets at once. When modalities come from different studies, they come from **different patients** — there are no true spot-level matches. The consequence is stated explicitly: FOSCTTM and any metric requiring a known cross-modal match cannot be computed on combined sources; only distribution-level comparisons (Wasserstein distance, MMD) and within-dataset probes remain available.
Sources: [project_proposal.md](/project_proposal.md#L131-L131)

| Analysis on public data | Computable? | Why |
|---|---|---|
| FOSCTTM / cross-modal retrieval across studies | No | different patients → no ground-truth pairs |
| Wasserstein / MMD between modality distributions | Yes | distribution-level, no pairing needed |
| Within-dataset probes | Yes | pairing preserved inside a single source |
| Cross-study fitting, anchor evaluation | Yes (probes/heads only) | permitted by the Rule; headline numbers stay on the anchor |

> [!TIP]
> If you are prototyping a fusion strategy on public data, budget for the metric downgrade up front: paired-match diagnostics are anchor-only, so public-data experiments validate on distributional and within-dataset signals, then confirm on the anchor.

Sources: [project_proposal.md](/project_proposal.md#L129-L131)

## Current Repository Footprint

The repository reflects this landscape in exactly one place: the `notebooks/Christian_EDA/` directory contains the Causer exploratory analysis, which resolves data from `../../data/Causer_et_al_2023` with Visium folders `S01_MAR21`, `S01_SEP21`, `P5` and a `CODEX_S01` image directory. Notably, the notebook imports `cross_correlate_masked` from `skimage.registration` — the team is attempting registration themselves, precisely because the deposit ships no registration file.
Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L57-L60), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L21-L39)

Everything else in the pipeline is placeholder: `src/model/` holds only an `__init__.py`, and the proposal's workstream 1 assigns "ingest Badoual data and public sets into a common format (SpatialData)" as future work. There is no data directory in the committed tree — the notebook's relative path points outside the repository as it stands.
Sources: [project_proposal.md](/project_proposal.md#L316-L324)

## Held-Out Status: Audited, Not Assumed

Every catalogue entry above carries a per-encoder held-out determination, checked 3 Nov 2026 by comparing release dates against encoder releases and membership in published training lists (HEST, STimage-1K4M, scGPT-spatial, Novae and others). For example, both Haist and Causer are marked "N" (not seen) across the H&E, RNA and protein encoder families listed. The methodology and the full status table — including the flagged exceptions — are documented on the next page.
Sources: [project_proposal.md](/project_proposal.md#L133-L143)

## Where to Go Next

- **Upstream**: [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc) — the dataset these public sources exist to support.
- **Downstream**: [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology) — how every entry above was cleared against encoder training lists.
- **Hands-on**: [Causer Dataset Exploratory Analysis Notebook](13-causer-dataset-exploratory-analysis-notebook) — the working analysis of the one ingested source.
- **Forward**: [Data Infrastructure Roadmap](17-data-infrastructure-roadmap) — where common-format (SpatialData) ingestion of these sets is planned, and [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection) — the question for which CORAL's FOXP3/CD4/CD20 panel with adjacent Visium is the designated public rehearsal set.
