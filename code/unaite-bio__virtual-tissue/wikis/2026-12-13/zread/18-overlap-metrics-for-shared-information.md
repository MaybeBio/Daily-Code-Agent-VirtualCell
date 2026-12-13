

This page documents **family A of the Aim 1 integration-quality metric suite**: four metric families that quantify how much information the H&E, Visium and PhenoCycler latents genuinely share — before and after fusion. It is an explanation of the benchmark's overlap protocol as specified in `project_proposal.md` §4.3. The repository currently contains this metric suite as a reviewed design, not as implemented code, and this page states precisely what is specified versus what remains to be built. It assumes you have read how the joint latents under measurement are produced — see [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods).

## Why Shared Information Gets a Dedicated Metric Family

The project's first aim is to "measure integration quality" by decomposing it into three questions: what information is **shared** across modalities (overlap), what is **lost or modality-specific** (underlap), and whether integration **wrongly forces agreement** (over-alignment) [project_proposal.md](/project_proposal.md#L18-L22). Overlap comes first because it is the quantity that every fusion objective optimizes toward, directly or indirectly: contrastive alignment explicitly rewards shared information, while methods with explicit shared-versus-specific latents treat it as one component among several [project_proposal.md](/project_proposal.md#L193-L198).

This is also why overlap scores must never be read in isolation. Recent work cited in the proposal finds that maximizing cross-modal alignment helps when information is mostly redundant but hurts when it is mostly modality-specific — which is exactly the PD-L1 situation in the anchor dataset [project_proposal.md](/project_proposal.md#L235-L238). A fusion strategy can post excellent overlap numbers while destroying the discordant biology the benchmark exists to detect. The suite therefore reports families separately rather than collapsing them into one aggregate score, because rankings depend on the metric — a finding the proposal inherits from PathScaleBench, where no pathology encoder dominated every evaluation dimension [project_proposal.md](/project_proposal.md#L57-L63).

The overlap measurement sits in a pipeline like this. Read it as: frozen encoders produce unimodal latents; each fusion strategy collapses them into a joint latent; family A triangulates shared information at four levels of strictness; and two of its outputs feed directly into the over-alignment analysis and the Q1 biology tests.

```mermaid
flowchart LR
    subgraph U["Frozen unimodal latents"]
        HE["Z_he - H and E morphology"]
        ST["Z_st - Visium transcriptome"]
        PP["Z_pp - PhenoCycler protein"]
    end
    subgraph F["Fusion operators - one joint latent per encoder x fuser pair"]
        J["Z_joint"]
    end
    HE --> J
    ST --> J
    PP --> J
    subgraph A["Family A - overlap metrics"]
        A1["Geometry: linear CKA<br/>mutual-kNN alignment"]
        A2["Correspondence: FOSCTTM<br/>Recall at k"]
        A3["Prediction: cross-modal R2<br/>per feature"]
        A4["Information: PID redundancy"]
    end
    A1 -->|"alignment axis"| C["Family C<br/>over-alignment analysis"]
    A3 -->|"same probe protocol"| Q1["Q1 - PD-L1<br/>discordance recovery"]
    J --> A
    U --> A
```

The three modalities being compared see the same tissue at different resolutions — H&E resolves single cells by shape, Visium reads whole-transcriptome expression in multi-cell spots, and PhenoCycler reads a fixed protein panel per cell [README.md](/README.md#L48-L54). "Shared information" therefore always means: structure or signal that two of these views agree on for the *same spatial units*. For the full biological rationale of this complementarity, see [Modality Complementarity: H&E, Visium, PhenoCycler](7-modality-complementarity-hande-visium-phenocycler).

Sources: [project_proposal.md](/project_proposal.md#L18-L28), [project_proposal.md](/project_proposal.md#L193-L198), [README.md](/README.md#L48-L54)

## The Measurement Protocol: Every Number Has a Unimodal Reference

The protocol clause that governs the whole suite is stated once in §4.3: **all metrics are computed on each joint latent and on each unimodal latent**, so every number carries a unimodal reference rather than an absolute meaning [project_proposal.md](/project_proposal.md#L212-L214). For overlap this matters concretely — the geometry and correspondence metrics computed between unimodal latents establish how much shared structure existed *before* fusion, at the intrinsic alignment ceiling of the chosen encoders. A joint latent is then judged against that ceiling, which is what later lets the benchmark ask whether integration added biology or "only alignment" [project_proposal.md](/project_proposal.md#L298-L300).

Three further protocol decisions constrain implementation. First, the unit of analysis is the **pseudospot by default and the single cell where available** — the spatial unit at which modalities are registered to each other [project_proposal.md](/project_proposal.md#L212-L214). Second, every method on the fusion axis must expose a joint latent usable by probes; methods that only output cluster labels are excluded, because there would be nothing to compute metrics on [project_proposal.md](/project_proposal.md#L200-L202). Third, comparability is enforced by holding probe type constant (linear/ridge as primary, plus one non-linear probe) and reducing embeddings to a fixed PCA dimension, as in HEST [project_proposal.md](/project_proposal.md#L204-L209). The dimension control is not cosmetic for this family: geometry metrics and per-feature regression are sensitive to embedding dimensionality, so a fixed dimension is what makes an encoder × fuser grid comparable.

> [!TIP]
> The refusal to aggregate is an architectural decision, not a reporting preference. Because FOSCTTM lower-is-better while Recall@k and R² higher-is-better, and because a fusion method can trade geometry alignment against discordance preservation, any single composite score would silently re-weight these trade-offs. Build the metrics library around a "family × method" results table from day one, not around a scalar score.

Sources: [project_proposal.md](/project_proposal.md#L212-L214), [project_proposal.md](/project_proposal.md#L200-L209)

## The Four Overlap Families at a Glance

The proposal defines overlap with four rows, each operating at a different level of what "shared" can mean [project_proposal.md](/project_proposal.md#L216-L223):

| Metric | What it measures | Data requirement | Canonical source |
|---|---|---|---|
| Linear CKA; mutual-kNN alignment | Similarity of representational geometry between unimodal latents | Same ordered set of spatial units; no labels, no matches | Kornblith et al., 2019; Huh et al., 2024 |
| FOSCTTM; cross-modal retrieval Recall@k | Whether a spot's representation in one modality finds the same spot in the other | Known one-to-one matched pairs | Liu J. et al., 2019 (MMD-MA); HESCAPE |
| Cross-modal prediction R² (per feature) | How much of modality B is predictable from modality A's latent | Paired units with per-feature targets | HEST; Q1 test 1 |
| PID redundancy | Task-relevant information present in both modalities | A supervised task with labels | Liang et al., 2023 |

The four families triangulate shared information with increasing semantic commitment: geometry compares *structure*, correspondence compares *instance identity*, prediction compares *feature-level signal*, and PID compares *task-relevant information content*. They are complementary, not redundant — high geometry alignment with low cross-modal R² is a real and diagnostic outcome, not a contradiction.

Sources: [project_proposal.md](/project_proposal.md#L216-L223), [project_proposal.md](/project_proposal.md#L396-L404)

## Family A.1 — Representational Geometry: Linear CKA and Mutual-kNN Alignment

Linear CKA compares two representation matrices through their similarity structure: with a linear kernel it is invariant to orthogonal rotations and isotropic rescaling of either space, so it asks whether the two latents carve the tissue into the same neighbourhood geometry — which spots are close to which — rather than whether coordinates match. Mutual-kNN alignment, drawn from the Platonic Representation Hypothesis line of work, computes each spot's k nearest neighbours independently within each latent and measures the overlap of the two neighbour sets. Both are cheap, unsupervised, and need only that both latents cover the same ordered list of pseudospots [project_proposal.md](/project_proposal.md#L218-L223).

Their role in this benchmark is the **pre-fusion alignment ceiling**. Computed between unimodal latents, they report how much neighbourhood structure the H&E and expression or protein encoders already share; computed against the joint latent, they show whether a fusion operator preserved, inflated, or destroyed that geometry. Because the encoder axis includes molecularly aligned pathology encoders (SEAL, H2O) alongside generic pathology FMs, these numbers are also the instrument for detecting whether molecular alignment during pretraining leaves a measurable geometric fingerprint — one of the benchmark's core questions.

Sources: [project_proposal.md](/project_proposal.md#L216-L223), [project_proposal.md](/project_proposal.md#L397-L398)

## Family A.2 — Instance Correspondence: FOSCTTM and Cross-Modal Retrieval

FOSCTTM (fraction of samples closer than the true match) is, for each spot, the fraction of spots from the other modality that rank closer than its true registered counterpart — averaged over the section, **lower is better**. Cross-modal retrieval Recall@k asks the same question at one operating point: is the true counterpart among the k nearest retrievals, **higher is better**. Both come from the MMD-MA lineage and are standard in cross-modal embedding evaluation [project_proposal.md](/project_proposal.md#L397-L399).

These are the strictest family members: they require **known one-to-one pairing of spatial units**, which exists only because the anchor dataset aligns all three modalities on the same section [project_proposal.md](/project_proposal.md#L94-L97). Instance-level correspondence is also the family most exposed to registration quality — since segmentation and registration fall to the team rather than arriving preprocessed, registration QC errors propagate directly into FOSCTTM [project_proposal.md](/project_proposal.md#L89-L93).

Sources: [project_proposal.md](/project_proposal.md#L216-L223), [project_proposal.md](/project_proposal.md#L89-L97)

## Family A.3 — Cross-Modal Prediction R²

For each feature of modality B — a PhenoCycler marker or a Visium gene — this family fits a predictor from modality A's latent to that feature and reports R² per feature: how much of modality B one modality's latent explains. Under the held-constant rules, the primary predictor is linear/ridge with one non-linear probe for comparison [project_proposal.md](/project_proposal.md#L204-L209).

Per-feature resolution is what makes this family the connective tissue between the metric suite and the biology tests: the identical protocol doubles as **Q1 test 1 (recovery)**, which predicts protein per marker per pseudospot from the RNA latent, the H&E latent and each joint latent, comparing performance on discordant markers such as PD-L1 against concordant ones [project_proposal.md](/project_proposal.md#L253-L260). The design consequence is deliberate: the same code path produces both an overlap number and the headline recovery test, eliminating any discrepancy between "metric performance" and "task performance." The full biology interpretation of those numbers belongs to [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests).

Sources: [project_proposal.md](/project_proposal.md#L216-L223), [project_proposal.md](/project_proposal.md#L253-L260)

## Family A.4 — PID Redundancy

Partial Information Decomposition, in the quantification framework of Liang et al., decomposes the task-relevant information two modalities carry about a target into **redundancy** (available from both), uniqueness (available from only one), and synergy (available only from their combination) [project_proposal.md](/project_proposal.md#L355-L357). The redundancy component is the overlap entry; uniqueness and synergy are computed by the same decomposition but reported under the underlap family [project_proposal.md](/project_proposal.md#L225-L233).

PID is the only family that requires a **designated supervised task** — "redundancy" is meaningless without a target to be redundant *about*. In this benchmark those targets come from the ground-truth definitions in §4.4 (marker intensities, immune fractions, malignant states) and are governed by the circularity rules that prevent concepts defined from one modality from validating that same modality's latent; those rules are specified in [Concept Ledger and Circularity Rules](24-concept-ledger-and-circularity-rules). PID is also the family that motivates the dedicated workstream assignment: the evaluation workstream explicitly owns "Aim 1 integration metrics (including PID)" [project_proposal.md](/project_proposal.md#L316-L328).

Sources: [project_proposal.md](/project_proposal.md#L216-L233), [project_proposal.md](/project_proposal.md#L316-L328)

## Applicability: Which Metrics Can Actually Be Computed on Which Data

Not every overlap metric is computable on every dataset, and the proposal makes this a hard rule rather than an implementation detail: **when two modalities come from different studies, there are no true matches, so FOSCTTM and any metric needing a known match cannot be computed** — only distribution-level comparisons such as Wasserstein distance or MMD, and within-dataset probes, remain [project_proposal.md](/project_proposal.md#L129-L131). This constraint is one of the reasons the anchor dataset's same-section design is load-bearing for the whole evaluation suite [project_proposal.md](/project_proposal.md#L94-L97).

| Family | Needs matched pairs | Needs task labels | Computable on cross-study data |
|---|---|---|---|
| Geometry (CKA, mutual-kNN) | No | No | Yes |
| Correspondence (FOSCTTM, Recall@k) | Yes | No | No — [project_proposal.md](/project_proposal.md#L129-L131) |
| Cross-modal R² | Paired units | No | Within-dataset probes only |
| PID redundancy | No | Yes | With task labels present |

A second applicability trap is the **adjacent-section control**. Same-section and consecutive Visium sections share only ~75% of their top 3,000 highly variable genes, with differences concentrated in tumour spots — an assay-induced shift documented in the source study [project_proposal.md](/project_proposal.md#L59-L63). Correspondence and prediction metrics computed across adjacent sections will therefore be depressed by biology and assay drift, not by encoder quality. The protocol anticipates this by reporting same-section and adjacent-section results separately, under leave-one-sample-out splits with no random spot splits because of spatial autocorrelation [project_proposal.md](/project_proposal.md#L302-L306).

The following decision flow is the applicability contract the metrics library should enforce. Prerequisite: inputs are two modality latents indexed over the same spatial units, with registration metadata attached.

```mermaid
flowchart TD
    S["Two modality latents over<br/>the same spatial units"] --> M{"True one-to-one<br/>spot or cell matches?"}
    M -->|"Yes - Badoual anchor,<br/>same section"| ALL["All four families computable:<br/>CKA, mutual-kNN, FOSCTTM,<br/>Recall at k, cross-modal R2, PID"]
    M -->|"No - modalities from<br/>different studies"| PART["Geometry and PID only,<br/>plus distribution-level<br/>Wasserstein and MMD"]
    ALL --> R["Report per family -<br/>never one aggregate score"]
    PART --> R
```

> [!TIP]
> Design the metric API around a capability flag, not a try/except: each metric should declare `requires_matches` and `requires_labels` up front, so that a cross-study evaluation fails at plan time rather than producing a silently invalid FOSCTTM from misregistered pseudo-pairs. The proposal's combining-sources rule [project_proposal.md](/project_proposal.md#L129-L131) is exactly this contract expressed in prose.

Sources: [project_proposal.md](/project_proposal.md#L129-L131), [project_proposal.md](/project_proposal.md#L59-L63), [project_proposal.md](/project_proposal.md#L302-L306)

## How Overlap Numbers Are Consumed Downstream

Two consumers make the overlap family more than a leaderboard. The **alignment vs uniqueness plot** uses the geometry metrics (CKA, mutual-kNN) as its alignment axis against a uniqueness measure, positioning each fusion method on the redundancy–specificity trade-off — the analysis that answers whether alignment was the right objective for this data [project_proposal.md](/project_proposal.md#L235-L238). And cross-modal prediction R² reappears as the recovery test of Q1, where the decisive comparison is whether PD-L1 protein is better recovered from the joint latent than from the best single-modality latent — evidence that integration added biology rather than only alignment [project_proposal.md](/project_proposal.md#L298-L300).

The complementary half of every overlap number — what the modalities do *not* share, and what fusion loses — is specified in the underlap family and covered in [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information); the failure mode overlap metrics cannot see (forced agreement over discordance) is covered in [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation).

Sources: [project_proposal.md](/project_proposal.md#L235-L238), [project_proposal.md](/project_proposal.md#L298-L300)

## Implementation Status in This Repository

The overlap suite exists today as a reviewed design, not as code. The `src/model` package is the sole build target and is currently an empty placeholder [pyproject.toml](/pyproject.toml#L14-L15); project dependencies are deliberately empty with an "add as we go" note [pyproject.toml](/pyproject.toml#L4-L8); and the only test is an import smoke test asserting the `model` package resolves [tests/test_smoke.py](/tests/test_smoke.py#L1-L6). Two signals show the evaluation workloads are already anticipated: pytest defines `gpu` and `slow` markers that are excluded by default, ready for embedding-generation and metric-computation runs [pyproject.toml](/pyproject.toml#L20-L22), and the work plan assigns the entire metric family — probes, fusion wrappers, Aim 1 metrics including PID, controls, and a results dashboard — to a single evaluation workstream, with each modality lead required to expose their encoders' latents in a common format [project_proposal.md](/project_proposal.md#L316-L328).

The practical build order that falls out of the specification: (1) the common latent format with spatial-unit indexing and registration metadata, (2) the geometry family, which has the fewest data dependencies, (3) cross-modal R² sharing its probe infrastructure with the underlap retention ratio, (4) correspondence metrics gated on registration QC sign-off, and (5) PID, which additionally requires the task-label pipeline from §4.4.

Sources: [pyproject.toml](/pyproject.toml#L4-L22), [tests/test_smoke.py](/tests/test_smoke.py#L1-L6), [project_proposal.md](/project_proposal.md#L316-L328)

## Where to Go Next

Upstream of this page, the joint latents being measured are defined in [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods), the split design that every metric inherits is detailed in [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls), and the datasets each metric can legally run on are audited in [Data Infrastructure Roadmap](17-data-infrastructure-roadmap). Continuing through the evaluation suite, the natural next reads are [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information) — computed by the same PID decomposition that yields redundancy — followed by [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation), which consumes the geometry numbers as its alignment axis, and [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests), where cross-modal prediction R² becomes a biology test.
