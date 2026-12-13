

This page documents the **Concept Ledger** — the registry of biological concepts that Aim 2 ("do the latents capture known biology?") will test — and the **circularity rules** that govern how those concepts may be used without turning the evaluation into a self-fulfilling exercise. Both exist today as a design specification in `project_proposal.md` §4.4; the repository contains no ledger implementation yet (the `src/model` package is empty and the only test is an import smoke check), so everything here describes the intended contract that future code must satisfy.

Sources: [project_proposal.md](/project_proposal.md#L249-L300), [test_smoke.py](/tests/test_smoke.py#L1-L6)

## Why Circularity Is the Central Epistemic Risk

Aim 2 asks whether encoder and integration latents represent biology that is already established for this dataset. But the "known biology" largely comes from the source paper's own analyses of the same specimens — Visium differential expression, SpaCET-derived malignant states, and qualitative observations about immune populations. This creates a structural hazard: a concept that was *defined* by analysing modality *m* will, trivially, be decodable from a latent trained on modality *m*. A positive probe result there proves nothing about representation quality; it proves only that information flows were consistent.

The proposal makes the stakes explicit: Q1 (PD-L1 discordance) and Q2 (sub-dominant immune populations) were chosen precisely because they are cases where "a model that simply aligns modalities could look good while losing exactly the biology that matters." An evaluation framework without circularity controls would reward exactly this failure mode — strong alignment scores that average the discordance away.

The ledger is the response to this: every concept gets an explicit **provenance record** (how it was derived) and an **orthogonal ground-truth assessment** (whether it can be verified independently of the modalities being audited). Together, these two fields determine where the concept may legitimately be tested and how much weight a positive result carries.

Sources: [project_proposal.md](/project_proposal.md#L18-L22), [project_proposal.md](/project_proposal.md#L69-L75), [project_proposal.md](/project_proposal.md#L275-L277)

## The Ledger Schema: Concept, Provenance, Ground Truth

The ledger is specified as a three-column table: the **concept** itself, the **evidence in the source paper** that established it, and whether an **orthogonal ground truth** exists. Reading the third column as a validation-strength field is the key interpretive move — the proposal explicitly states that these secondary concepts "supply additional checks, especially for concepts with orthogonal validation."

The seven registered concepts, transcribed from the proposal:

| Concept | Evidence in the source paper | Orthogonal ground truth? |
|---|---|---|
| Three malignant states (A, B, C) | Defined from Visium via SpaCET; matched to PhenoCycler malignant clusters | Partly: protein clusters and pathologist annotation independent of RNA |
| Malignant A is SOX9-high and CD70-high | DE on Visium | **Yes**: confirmed by IHC |
| Malignant A: *TCF7*, *PDPN*; TGF-β and JAK-STAT pathway enrichment | DE and GSEA on Visium | TCF-1 and podoplanin also on the PhenoCycler panel |
| Malignant B/C: focal adhesion and ECM–receptor pathways | GSEA on Visium | No |
| Malignant A is "poorly differentiated" | Blinded pathologist annotation | **Yes**: independent of all omics |
| RNA–protein concordance (podoplanin, TCF-1, CD14) and discordance (PD-L1) | Visium vs PhenoCycler pseudospots | Built-in cross-modal check |
| Tregs and B cells rarely dominant in Visium spots | Qualitative statement in text on Fig. 3c; not quantified | Built-in cross-modal check, once quantified |

Two design observations follow from this table. First, the two entries marked with an unqualified **Yes** (IHC confirmation of SOX9/CD70; blinded pathology for differentiation state) are the only concepts whose truth does not depend on any omics measurement — they anchor the entire ledger. Second, the last two entries carry a *conditional* qualifier ("once quantified"): the Treg/B-cell observation exists only as a qualitative statement in the source paper's figure caption, so the ledger anticipates that the premise itself must be quantified before the concept becomes testable. This mirrors Q2's conditional design, where test 0 is to quantify per-spot Treg and B-cell fractions before any latent is probed.

Sources: [project_proposal.md](/project_proposal.md#L275-L287), [project_proposal.md](/project_proposal.md#L262-L267)

## Validation Tiers and Reporting Weight

The ground-truth column induces a natural four-tier hierarchy, which determines both where a concept may be probed and how much a positive result counts:

| Tier | Ground-truth status | Reporting weight | Ledger examples |
|---|---|---|---|
| 1 — Fully orthogonal | Confirmed by evidence independent of all omics (IHC, blinded pathology) | Highest | SOX9/CD70-high malignant A; "poorly differentiated" malignant A |
| 2 — Built-in cross-modal | Defined by comparing two modalities on the same section | High, once quantified | PD-L1 discordance; concordant podoplanin/TCF-1/CD14; sub-dominant Tregs/B cells |
| 3 — Partially orthogonal | Defined in one modality, but matched to independent annotations in another | Medium | Three malignant states; *TCF7*/*PDPN* malignant-A signature (TCF-1 and podoplanin also on the protein panel) |
| 4 — Single-modality only | Derived from one modality's analysis with no independent check | Lowest; strictest circularity constraint | Focal adhesion and ECM–receptor GSEA pathways |

The following diagram summarises how provenance flows to tier and then constrains the test surface. Prerequisite: each node in the "Where the concept may be probed" block refers to a frozen latent produced by the benchmark's encoder × fusion grid (see [Planned Architecture and Data Flow](5-planned-architecture-and-data-flow)); "the RNA latent" means the embedding produced by a Visium expression encoder, which is exactly the modality whose analysis defined the Tier-3/4 concepts.

```mermaid
flowchart TB
    subgraph DEF["Concept provenance (source paper)"]
        direction LR
        V["Visium-only analysis<br/>SpaCET · DE · GSEA"]
        XM["Cross-modal comparison<br/>Visium vs PhenoCycler pseudospots"]
        IND["Omics-independent evidence<br/>IHC · blinded pathology"]
    end

    V -->|"matched to protein clusters<br/>or pathologist annotation"| T3["Tier 3<br/>partially orthogonal"]
    V -->|"no independent check"| T4["Tier 4<br/>single-modality"]
    XM --> T2["Tier 2<br/>built-in cross-modal"]
    IND --> T1["Tier 1<br/>fully orthogonal"]

    T1 --> W1["Any latent ·<br/>highest reporting weight"]
    T2 --> W1
    T3 --> W2["Any latent except the defining<br/>modality's latent · joint latent allowed"]
    T4 --> W2
```

Sources: [project_proposal.md](/project_proposal.md#L279-L287), [project_proposal.md](/project_proposal.md#L289)

## The Circularity Rule Itself

The rule is stated in the proposal as a single normative sentence with two operative clauses:

1. **Modality exclusion.** "Concepts defined from one modality (e.g. malignant states from Visium) are only informative when tested in latents from *other* modalities or in the joint latent." A Visium-defined concept probed on a Visium-encoder latent is circular by construction and is not admissible evidence.
2. **Orthogonal weighting.** "Concepts with orthogonal validation across modalities (IHC for SOX9 and CD70, blinded pathology) carry the most weight." When results are reported, a positive finding on a Tier-1 concept outranks the same finding on a Tier-3 or Tier-4 concept, regardless of probe score magnitude.

> [!TIP]
> The joint latent's admissibility has a subtle catch. Allowing a Visium-defined concept to be probed on the *joint* latent is legitimate only because the benchmark pairs every such result with the proposal's "key comparison linking the aims": for the discordance and immune-population concepts, the signal must be **better recovered in the integrated latent than in the best single-modality latent**. If the joint latent merely inherits the defining modality's features through fusion, probe success reflects leakage, not integration adding biology — this comparison is the control that separates the two.

This is also why the rule connects forward to Aim 1's over-alignment family: the **discordance preservation score** and **residual recovery** metrics are computed on joint latents, so a joint latent that passes the circularity rule (detects a Visium-defined concept) can still fail Aim 1 if it detects the concept by averaging rather than by preserving it. The rule governs *where* a concept may be tested; the over-alignment metrics govern *whether the test means what it appears to mean*.

Sources: [project_proposal.md](/project_proposal.md#L289), [project_proposal.md](/project_proposal.md#L235-L238), [project_proposal.md](/project_proposal.md#L300)

## How the Interpretability Toolkit Consumes the Ledger

The ledger is not free-standing — it is the declaration file that four toolkit methods read from. Prerequisite for the diagram: the toolkit is specified in §4.4's "latent surgery" list, and each method operates on frozen latents produced by the encoder and fusion grid; "decoder models" refers only to models that reconstruct or predict a modality (e.g. H&E→protein translators), which is why steering has a conditional role.

```mermaid
flowchart LR
    LEDGER["Concept Ledger<br/>concept · provenance · orthogonal ground truth"]

    subgraph TOOLKIT["Latent-surgery methods"]
        PROBE["Linear concept probes<br/>(+ one non-linear probe)"]
        SAE["Sparse autoencoders<br/>unsupervised features"]
        LEACE["LEACE concept erasure"]
        STEER["Intervention / steering<br/>decoder models only"]
    end

    subgraph LAT["Frozen latents under audit"]
        UNI["Unimodal latents<br/>H&E · RNA · protein"]
        JOINT["Joint latents<br/>fusion strategies"]
    end

    LEDGER -->|"declares decode targets<br/>and their admissible latents"| PROBE
    LEDGER -->|"match discovered features<br/>against declared concepts"| SAE
    LEDGER -->|"erase one concept,<br/>test survival of another"| LEACE
    LEDGER -->|"surgery targets"| STEER
    PROBE --> LAT
    SAE --> LAT
    LEACE --> LAT
    STEER --> LAT
```

Each pairing carries its own circularity risk and mitigation:

| Method | Ledger role | Circularity risk | Mitigation specified in the proposal |
|---|---|---|---|
| Linear concept probes | Defines decode targets | Probing a latent trained on the concept's defining modality | Modality-exclusion clause; label-shuffle and random-feature negative controls |
| Sparse autoencoders | Alignment target for unsupervised features | Post-hoc cherry-picking of features that happen to correlate with biology | SAE features are only interpreted by checking "whether any align to ledger concepts" — discovered features must be declared against the registered list, weighted by ground-truth tier |
| LEACE concept erasure | Erasure target and survival test | Erasure removing genuinely independent signals | Q2 test 4 survival check (see below) |
| Intervention / steering | Surgery targets where a decoder exists | Over-claiming causal control | Framing rule (below) |

> [!TIP]
> Q2 test 4 is the most elegant circularity detector in the specification: erase the **dominant cell type** from a latent with LEACE, then re-test whether the Treg/B-cell abundance signal survives. If erasing the dominant type also erases that signal, "the latent only carries these cells as a side-effect of their neighbours" — the concept was never independently represented, and any earlier probe success on it was context leakage, not biology.

The **claim framing rule** completes the contract: because SAE studies of single-cell foundation models "found organised biological knowledge but little causal regulatory logic," all ledger results must be phrased as "the latent represents / linearly encodes X," never as causal claims. For intermediate developers, the practical consequence is that any results table, notebook output or dashboard cell derived from this toolkit should carry this qualifier by default.

Sources: [project_proposal.md](/project_proposal.md#L292-L298), [project_proposal.md](/project_proposal.md#L271), [project_proposal.md](/project_proposal.md#L308-L310)

## Governance: Ownership, Data-Level Rules, and Related Controls

The ledger is governed as a **cross-cutting stream**: Aim 2 (the "known-biology ledger, SAEs, LEACE erasure, steering") is not assigned to a single workstream; instead each modality lead is responsible for exposing their encoders' latents in a common format, while workstream 5 (Evaluation & fusion) owns the probe library, integration metrics and controls. In practice this means ledger changes — adding a concept, re-grading its ground truth — require coordination across workstream owners, since a new concept constrains which latents every modality's audit may touch.

The proposal also contains a **data-level twin of the circularity rule**: "public data may be used to fit probes or heads. All headline results should be reported on the Badoual dataset." A probe fitted on the anchor dataset itself would be the data-geometry analogue of probing a defining modality's own latent — the rule keeps the fitting surface (public supporting sets like HEST-1k or spora) disjoint from the reporting surface (the held-out anchor). Dataset exposure itself was audited modality-by-modality before this rule was written, per the held-out status audit; that audit (see [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology)) is the upstream input that makes the ledger's ground-truth column trustworthy.

Finally, the probe controls that guard every ledger test — label-shuffle, random features, section-identity shortcuts — are shared infrastructure with the broader robustness plan; their full catalogue lives in [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls).

Sources: [project_proposal.md](/project_proposal.md#L129), [project_proposal.md](/project_proposal.md#L316-L328)

## Implementation Status and Reading Path

As of the current `main` branch, the ledger exists only in the proposal document: `src/model/` contains no module yet, and the sole test verifies package importability. When implementation begins, the natural shape is a declarative registry (concept → provenance → ground-truth tier → admissible latents) that the probe library, SAE alignment check and LEACE erasure harness all read from — the schema in this page is already sufficient to specify that interface.

To see where the ledger sits in the evaluation pipeline, read in this order: the metric families that the rule interacts with — [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information), [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information) and [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation) — then the two primary questions whose tests the ledger adjudicates, [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) and [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection), followed by the methods themselves in [Interpretability Toolkit: Probes, SAEs, LEACE](23-interpretability-toolkit-probes-saes-leace).
