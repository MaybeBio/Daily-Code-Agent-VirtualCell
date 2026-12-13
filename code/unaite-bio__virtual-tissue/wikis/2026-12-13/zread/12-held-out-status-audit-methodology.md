

This page documents the procedure the Virtual Tissue team uses to establish, for every candidate dataset and every encoder family under consideration, whether that encoder has plausibly seen that data during pretraining or validation. The audit is the mechanism that converts the benchmark's central marketing claim — evaluation on a *shared, held-out dataset that none of the tools have seen* — into a verifiable, per-cell evidence table. It lives today as a documented protocol in `project_proposal.md` §3.3, dated and re-run as new evidence arrives; nothing in `src/` automates it yet.

Sources: [project_proposal.md](project_proposal.md#L12-L14), [project_proposal.md](project_proposal.md#L133-L164)

## Why Held-Out Status Is the Load-Bearing Claim

The proposal defines the gap it attacks precisely: no published study holds specimens, spatial units, probes and splits constant while varying pretrained encoders and fusion strategies across all three modalities, and none does so on **same-section tri-modal data held out from all tools' training and validation**. This makes "held-out" a property the benchmark must *prove*, not assume — because the motivating failures in the literature are contamination-shaped. Eva's own authors acknowledge restricted availability of out-of-distribution data and note that a gold-standard dataset would enable more objective comparison, which is exactly the role the Badoual anchor is meant to play.

```mermaid
flowchart LR
    subgraph Claim["Benchmark claim"]
        C["shared, held-out dataset<br/>that none of the tools have seen"]
    end
    subgraph Audit["Held-out status audit"]
        direction TB
        D["12 candidate datasets"] --- M{"exposure matrix<br/>N / Y / ? / n/c / n/a"}
        E["8 encoder families"] --- M
    end
    C -.->|"must be backed by<br/>verifiable evidence"| M
    M -->|"all rows N or justified"| V["valid held-out premise"]
    M -->|"any row Y"| F["demote dataset or<br/>reroute headline claims"]
```

Sources: [project_proposal.md](project_proposal.md#L53-L55), [project_proposal.md](project_proposal.md#L63-L63)

## What the Audit Is Up Against: Exposure Varies by Modality and by Encoder

Held-out status is not a property of a dataset; it is a property of a **(dataset, encoder) pair**. The proposal states this explicitly for the anchor: the Visium arm has been openly available on Zenodo since December 2024, so any model released after that date could in principle have seen it — meaning the same sample can be held out for one encoder and exposed for another. The HEST check was correspondingly exhaustive: as of 3 Nov 2026 the Badoual samples appear in no HEST version, verified because the public file listing names all 1,276 samples and the check is done by name.

Sources: [project_proposal.md](project_proposal.md#L95-L96)

A second complication is that the anchor's strength for the held-out premise comes from being **unprocessed raw data** — prior inclusion in any model's training is less likely for unprocessed samples, but this only weakens the probability, it does not eliminate it. The email from Cécile Badoual confirming the samples are unprocessed is preserved as evidence in the proposal itself. The known exception is already named: any samples previously processed on the Enable Medicine platform remain under suspicion regardless of processing state.

![Screenshot of Cécile Badoual's email confirming unprocessed samples](https://github.com/unaite-bio/virtual-tissue/blob/main/assets/project_proposal/Screenshot%202026-10-27%20at%2017.27.56.png?raw=true)

Sources: [project_proposal.md](project_proposal.md#L87-L91)

The third complication is **tissue-level** rather than sample-level exposure. HNSCC is represented in TCGA, which some pathology encoders were pretrained on: the individual patients are unseen, but the tissue type is not. An encoder can therefore encode domain-general head-and-neck morphology learned elsewhere — a subtler advantage than memorising the test set, and one no membership check can detect.

Sources: [project_proposal.md](project_proposal.md#L103-L103)

## The Audit Procedure

Each cell of the exposure matrix is produced by chaining three evidence operations, in decreasing order of strength. First, **temporal precedence**: compare the dataset's public release date with the encoder's release; a dataset released after the encoder cannot have been seen, which requires no further checking. Second, **training-list membership**: when the encoder predates the data or is silent on dates, check published training lists — HEST across all versions via its public Hugging Face file listing, STimage-1K4M, the scGPT-spatial source table, Novae's training files, and per-cohort named lists where they exist (the released VirTues-sp32, for instance, names its 32 training cohorts explicitly). Third, **indirect inference**: where no list exists, fall back on corporate platform overlap, private-corpus descriptions, and co-authorship signals — each downgrade in evidence strength is footnoted rather than silently absorbed.

Sources: [project_proposal.md](project_proposal.md#L133-L135), [project_proposal.md](project_proposal.md#L105-L105)

Every verdict is **date-stamped** ("checked 3 Nov 2026"), because both sides of the comparison move: encoders are re-uploaded and retrained, and new datasets enter the candidate pool. The audit trail in the repository reflects this cadence — the references section records public-data checks added on 4 Nov 2026 and CORAL/Causer checks added on 9 Nov 2026, each a re-execution of the same protocol against new material. The failure mode this guards against is real and was caught once already: Eva's checkpoint was re-uploaded on 19 Aug 2026 with no changelog, meaning a static audit snapshot can silently go stale.

```mermaid
flowchart TD
    S["for each dataset d, encoder family e"] --> T{"d released after e?"}
    T -->|"yes"| N1["N — temporal precedence,<br/>exposure impossible"]
    T -->|"no or unknown"| L{"d present in e's<br/>published training list?"}
    L -->|"present"| Y["Y — exposure confirmed"]
    L -->|"absent, list exists"| N2["N — checked and not found"]
    L -->|"no usable list"| I{"indirect evidence<br/>of exposure?"}
    I -->|"platform, private corpus<br/>or co-authorship overlap"| Q["? — possible, footnote the mechanism"]
    I -->|"none"| NC{"is exposure checkable<br/>at all?"}
    NC -->|"not checkable"| NCX["n/c — not checkable"]
    NC -->|"encoder needs a modality<br/>d does not expose"| NAA["n/a — modality not public"]
    N1 --> STAMP["date-stamp the verdict<br/>e.g. checked 3 Nov 2026"]
    N2 --> STAMP
    Y --> STAMP
    Q --> STAMP
    NCX --> STAMP
    NAA --> STAMP
```

Sources: [project_proposal.md](project_proposal.md#L133-L137), [project_proposal.md](project_proposal.md#L157-L157), [project_proposal.md](project_proposal.md#L406-L416)

## The Five-Grade Status Notation

The protocol compresses each (dataset, encoder) verdict into one of five symbols, defined once and used across the whole matrix:

| Symbol | Definition | Evidence strength |
|---|---|---|
| **N** | Released after the encoder, **or** checked against its training list and not found | Two distinct grades collapsed into one symbol (see tip below) |
| **Y** | Present in the encoder's training data | Confirmed exposure — strongest claim, requires a citable list |
| **?** | Possible exposure; mechanism footnoted | Indirect inference only; unresolved |
| **n/c** | Not checkable | No public list or no public weights to audit against |
| **n/a** | Modality not public | Structural: the encoder needs a modality this deposit does not provide |

> [!TIP]
> Read **N** as two different epistemic claims wearing one symbol. "Released after the encoder" is temporal precedence — exposure is *impossible*, a knowledge-level argument that needs no list. "Checked against its list and not found" is verified absence — stronger in effort, but only as good as the list's completeness. When the audit feeds a headline claim about the anchor dataset, prefer the second grade: that is why §3.1 reports the HEST result as an exhaustive 1,276-sample name check rather than a date comparison.

Sources: [project_proposal.md](project_proposal.md#L137-L137), [project_proposal.md](project_proposal.md#L96-L96)

## The Exposure Matrix: 3 November 2026 Snapshot

The audit's output is a single table: twelve candidate datasets as rows, eight encoder families as columns. Row labels carry public-since dates (the input to temporal precedence); column labels group encoders sharing a training corpus or governance regime (H&E foundation models are audited as a set under footnote ¹ because their corpora overlap). Reproduced verbatim from the proposal:

| Dataset (public since) | H&E FMs ¹ | SEAL, H2O | STORM | RNA FMs ² | KRONOS | VirTues-sp32 | Eva | Translators ³ |
|---|---|---|---|---|---|---|---|---|
| Badoual Visium (Dec 2024) | N | N | n/c | N | N | N | ? ᵃ | N |
| Haist (Jan 2026) | N | N | N | N | N | N | n/c | N |
| Causer (2023) | N | N | n/c | N | N | N | n/c | N |
| Jenkins (Dec 2024) | N | N | n/c | N | n/a | n/a | n/a | n/a |
| SPATCH (May 2025) | N | N | n/c ᵇ | N | N | N | n/c | N |
| IN-DEPTH (Jan 2025) | N | N | n/c | N | ? ᶜ | N | n/c | N |
| UnumLocalia (Jul 2026) | N | N | N | N | N | N | N | N |
| 10x Gene and Protein (2023) | N | N | ? ᵈ | N | n/a | n/a | n/a | n/a |
| 10x Xenium Protein RCC (Jul 2025) | N | N | n/c | N | N | N | n/c | N |
| UPMC-HNC (Aug 2024, tables only) | n/a | n/a | n/a | n/a | N | N | **Y** ᵉ | N |
| Simkin (Jun 2026) | N | N | N | N | n/a | n/a | n/a | n/a |
| CORAL liver cancer data (May 2025, tables only) | n/a | n/a | n/a | N | n/a | n/a | n/a ᶠ | n/a |

Sources: [project_proposal.md](project_proposal.md#L139-L152)

The footnote apparatus is what makes the matrix honest — each non-trivial verdict carries its evidence chain:

| Marker | Evidence chain | Consequence for the benchmark |
|---|---|---|
| ¹ | UNI/UNI2, CONCH, Phikon/Phikon-v2, CTransPath: public corpora checked or older than the data. Virchow2, H-Optimus-0/1, Prov-GigaPath describe internal clinical archives and cannot be checked | TCGA head-and-neck slides are still seen by public pathology corpora, so tissue-type exposure persists regardless |
| ² | RNA FMs in scope: scGPT, Geneformer, UCE, CellPLM, Nicheformer, scGPT-spatial, Novae | Defines the audited column membership |
| ³ | Translators in scope: ROSIE, GigaTIME, MIPHEI-ViT, HistoPlexer | Defines the audited column membership |
| ᵃ | Badoual PhenoCycler processed on the Enable Medicine platform; Eva co-developed by Enable and trained on Enable PhenoCycler data plus undisclosed "additional multiplexed images"; checkpoint re-uploaded 19 Aug 2026 with no changelog | The **anchor dataset's protein arm carries a live "?"** |
| ᵇ | SPATCH is STORM's own evaluation set; STORM lists only example training sections and has no public weights | n/c that is structural, not a gap in diligence |
| ᶜ | KRONOS pretrained on private BIDMC CODEX lymph node and tonsil data; corresponding author Sizun Jiang leads IN-DEPTH; IN-DEPTH is also COSIE's tutorial 10 | "?" on IN-DEPTH × KRONOS via three converging signals |
| ᵈ | STORM's data statement names lymphoid tissues from the 10x portal; the COSIE-Foundation checkpoint contains the 10x 35-antibody panel | 10x G&P data is not held out for COSIE-Foundation |
| ᵉ | 327 UPMC-HNC regions were used in Eva's training (Eva v2 Methods) | The **single confirmed Y** in the entire matrix — UPMC-HNC is disqualified from headline use |
| ᶠ | Protein encoders require images; CORAL is public as tables only. If images are ever released, re-check Eva and ROSIE, since a deposit author is at Enable Medicine | A pre-registered **conditional re-audit trigger** |

Sources: [project_proposal.md](project_proposal.md#L154-L162)

Read as a whole, the snapshot yields three structural observations. The only **Y** in the matrix is UPMC-HNC × Eva — one dataset already eliminated from headline consideration, which is the audit working as intended. The **"?" cluster concentrates around two actors**: Eva/Enable Medicine (footnote ᵃ, hitting the anchor dataset itself) and private corpora (KRONOS footnote ᶜ). And **UnumLocalia is the only row that is uniformly N** — released July 2026, after every audited encoder, so temporal precedence alone clears it across all eight columns.

Sources: [project_proposal.md](project_proposal.md#L139-L152)

## Open Checks: The Residual-Risk Surface

The protocol distinguishes checks that are merely pending from leak vectors that are *structurally unclosable*. Four checks are explicitly listed as still open, each with a named acquisition route:

| Open check | Barrier | Route to resolution |
|---|---|---|
| Which Xenium samples HEST v1.3 added | Metadata sits behind HEST's data-use terms on Hugging Face | Accept terms, re-run the name check |
| Eva's region-level pretraining list | Never published | Request from Enable Medicine, jointly with ROSIE |
| Whether IN-DEPTH CODEX images sit in KRONOS's private pretraining | Private BIDMC corpus, no list | Indirect only: co-authorship and cohort description |
| COSIE-Foundation's training set | Unpublished | Locate checkpoint card or contact authors |

Sources: [project_proposal.md](project_proposal.md#L164-L164)

The unclosable vectors form a residual-risk surface that the benchmark discloses rather than resolves:

| Leak vector | Affected encoders | Why no list-check closes it | Handling |
|---|---|---|---|
| Tissue-type exposure | Public H&E FMs (footnote ¹) | TCGA HNSC slides are inside public pretraining corpora; patients differ, tissue does not | Disclosed residual, reported alongside results |
| Internal clinical archives | Virchow2, H-Optimus-0/1, Prov-GigaPath | Training corpora are private and undescribed beyond "internal clinical archives" | Marked n/c by construction |
| Private institutional corpora | KRONOS (BIDMC CODEX) | No public list exists to check against | "?" with footnoted indirect signals |
| Corporate platform overlap | Eva (Enable Medicine) | Undisclosed "additional multiplexed images"; checkpoint churn without changelog | Live "?" on the anchor's protein arm, gate on data freeze |
| Downstream checkpoints absorbing data | COSIE-Foundation (10x 35-antibody panel) | A fine-tune or derivative checkpoint can ingest a dataset the original FM never saw — leaks orthogonal to pretraining corpora | Flagged in footnote ᵈ |
| Snapshot decay | Any encoder | Checkpoints get re-uploaded after audits run (Eva, 19 Aug 2026) | Date-stamped re-audit discipline |

> [!TIP]
> Note the leak vector most teams miss: **downstream checkpoints**. The audit flags that the COSIE-Foundation checkpoint *contains* the 10x 35-antibody panel — meaning a dataset can be compromised for a tool even when the base model it derives from never saw it. Any contamination audit for a foundation-model ecosystem must enumerate derivative checkpoints, not just base pretraining corpora, or it will clear data that is functionally exposed.

Sources: [project_proposal.md](project_proposal.md#L154-L162)

## From Audit to Policy: Data Freeze and Result Routing

The audit is not an end in itself — it gates three downstream decisions. First, **data freeze**: the Enable Medicine overlap on the anchor's PhenoCycler arm is marked "must resolve before data freeze", and the spora head-and-neck cohort check ("confirm none of them contains the Badoual or UPMC-HNC samples") is marked "check before data freeze" — the freeze cannot proceed while live "?" entries touch the anchor. Second, **result routing**: the proposal's rule is that public data may be used to fit probes or heads, while *all headline results must come from the Badoual dataset* — so any dataset the audit cannot clear is quarantined to supporting roles automatically. Third, **metric admissibility**: when two modalities are combined across different studies they come from different patients, so no true matches exist — FOSCTTM and match-dependent metrics become incomputable, and only distribution-level comparisons (Wasserstein distance, MMD) and within-dataset probes remain admissible.

```mermaid
flowchart LR
    AUD["held-out audit<br/>dated snapshot, section 3.3"] --> RES["resolve live ? rows<br/>Enable list, KRONOS corpus,<br/>HEST v1.3 metadata"]
    RES --> FRZ["data freeze"]
    AUD -->|"UPMC-HNC confirmed Y"| DEMO["demote to non-headline use"]
    FRZ --> HEAD["headline results:<br/>Badoual only"]
    FRZ --> PROB["public datasets:<br/>probes and heads only"]
    PROB -.->|"no true matches across sources<br/>FOSCTTM incomputable"| HEAD
    HEAD --> CLAIM["defensible claim:<br/>held-out tri-modal evaluation"]
```

Sources: [project_proposal.md](project_proposal.md#L104-L105), [project_proposal.md](project_proposal.md#L129-L131)

The audit results also propagate into the encoder inventory itself: §4.1 notes that the molecularly aligned pathology encoders (SEAL, H2O, STORM) were mostly trained on HEST-1k, and leans on the audit's finding that the Badoual Visium release is in no HEST version to justify their inclusion as candidates. In other words, the matrix is consumed in two directions — it qualifies datasets for the benchmark, and it qualifies encoders as fair contestants on that data.

Sources: [project_proposal.md](project_proposal.md#L174-L174)

## Current State: A Documented Protocol, Not Yet Tooling

The audit exists today as a manual protocol executed against public evidence, recorded in dated prose and matrices within `project_proposal.md`. Nothing in the codebase automates it: `src/` contains only an empty package initialisation and the test suite is a single import smoke test. For a team preparing a data freeze this is workable — the checks are name comparisons against public listings plus documented correspondence — but the snapshot-decay risk (checkpoint re-uploads, new HEST versions) makes the protocol a natural candidate for scripted re-execution, which belongs to the infrastructure roadmap rather than this page.

Sources: [src/model/__init__.py](src/model/__init__.py), [tests/test_smoke.py](tests/test_smoke.py#L1-L6), [project_proposal.md](project_proposal.md#L133-L137)

## Where This Fits in the Documentation

This page is the verification layer sitting between the data inventory and the benchmark design. Upstream, the [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc) establishes why same-section data is the right thing to hold out, and the [Public Supporting Dataset Landscape](11-public-supporting-dataset-landscape) enumerates the rows of the matrix; downstream, the [Causer Dataset Exploratory Analysis Notebook](13-causer-dataset-exploratory-analysis-notebook) works one of the matrix's rows hands-on. The audit's outputs feed directly into the [Encoder Landscape: Candidates and Baselines](14-encoder-landscape-candidates-and-baselines) (which encoders may compete) and the [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls) (which samples may appear in which fold). The conceptual sibling of this audit is the [Concept Ledger and Circularity Rules](24-concept-ledger-and-circularity-rules) — one governs *data* leakage into pretraining, the other governs *concept* leakage into evaluation — and any automation of the re-audit cadence belongs to the [Data Infrastructure Roadmap](17-data-infrastructure-roadmap).
