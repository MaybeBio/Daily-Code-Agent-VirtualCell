

Q2 is the second of two primary biological questions anchoring the evaluation side of this benchmark: **can encoder and fusion latents detect immune populations that are present in a Visium spot but do not dominate it?** It is deliberately specified as a *conditional* question — its first deliverable is an audit that determines whether Q2 is even answerable on the anchor dataset. This page explains where the question comes from, how its ground truth is constructed, what the four evaluation tests measure, and how the circularity rules constrain interpretation. It is an explanation of the evaluation design; nothing here is implemented yet, and we point to the exact specification lines throughout.

## What Q2 Tests, and Where the Question Comes From

The question originates from a qualitative statement in the Badoual Lab HNSCC preprint (the anchor dataset, same-section PhenoCycler + Visium + H&E). In the text accompanying Figure 3c, the authors state that Tregs and B cells — which they describe as typically **sparsely distributed** — were rarely the dominant cell type in any single Visium spot and were therefore hard to distinguish in Visium. Because Visium spots each hold several cells, a spot's transcriptomic profile is dominated by its majority population, and minority immune cells contribute a faint signature that standard analysis (assigning each spot a dominant cell type) discards by construction. The proposal records this as a task-grade observation: it is documented qualitatively in the paper but never quantified, which is exactly why it makes a good benchmark test.

The strategic framing matters for evaluation design. Both Q1 and Q2 are cases where a model that simply **aligns modalities** could score well on conventional integration metrics while losing precisely the biology that matters — so they serve as strong tests of encoder and integration quality beyond generic alignment scores. This is the same philosophy as the underlap and over-alignment metric families elsewhere in the benchmark.

Sources: [project_proposal.md](/project_proposal.md#L71-L75), [project_proposal.md](/project_proposal.md#L97)

## The Conditional Gate: Quantify the Premise First

Q2's first deliverable is not a model comparison — it is **Test 0: quantify the premise**. Compute per-spot Treg and B-cell fractions from PhenoCycler pseudospots (same section as the Visium) and measure how often each population is *present but not dominant*. The paper asserts the sub-dominance claim only qualitatively; if the audit shows too few such spots exist, Q2 is **dropped or merged** into the supporting cell-phenotyping task. This gate-before-benchmark structure is unusual and worth internalizing as a team convention: a biological question is only promoted to a primary test if its premise survives quantitative verification against ground truth.

```mermaid
flowchart TD
    A["Badoual preprint Fig. 3c text:<br/>Tregs & B cells rarely dominant in Visium spots<br/>(qualitative, unquantified)"] --> B["Test 0: Premise audit<br/>per-spot Treg/B-cell fractions from<br/>PhenoCycler pseudospots (same section)"]
    B -->|enough present-but-sub-dominant spots| C["Q2 proceeds:<br/>Tests 1-4"]
    B -->|too few sub-dominant spots| D["Q2 dropped or merged into<br/>supporting cell-phenotyping task"]
    C --> E["Key comparison: is the signal better recovered<br/>and better represented in the integrated latent<br/>than in the best single-modality latent?"]
```

The diagram's terminal node encodes the benchmark's central question for Q2 specifically: for sub-dominant immune populations, is the signal better recovered and better represented in the **integrated latent** than in the **best single-modality latent**? A positive answer shows integration adds biology rather than only alignment. Note the asymmetry with Q1, where the premise (PD-L1 protein/RNA discordance) is already quantified in the source figures — Q2's premise is not, hence the gate.

Sources: [project_proposal.md](/project_proposal.md#L71-L73), [project_proposal.md](/project_proposal.md#L267), [project_proposal.md](/project_proposal.md#L300)

## Panel Feasibility: Marker Coverage Across Datasets

The premise audit and the tests both depend on the PhenoCycler panel containing the right markers. This is the sharpest practical constraint on Q2: **on Cécile Badoual's six newly processed samples, the panel is only 6-plex**, so Q2 is feasible there *only if* the panel includes Treg markers (FOXP3, CD4) and B-cell markers (CD20). The original preprint cohort uses a larger (~33-marker) panel that does include FOXP3, CD8, and CD20/*MS4A1*, so the preprint samples support Q2 even if the new 6-plex samples may not. The proposal tracks this constraint explicitly as an implication of the data-sourcing reply, alongside its consequences for the Q1 discordance atlas.

For external validation and probe training on public data, panel coverage varies substantially across the candidate datasets, and the proposal curates which ones can and cannot support Q2:

| Dataset | Treg markers | B-cell markers | Spatial relationship to Visium | Q2 usability |
|---|---|---|---|---|
| Badoual preprint cohort (~33-plex) | FOXP3, CD8 | CD20/*MS4A1* | Same section | Primary ground truth |
| Badoual new samples (6-plex) | Only if FOXP3, CD4 present | Only if CD20 present | Same section | Conditional — feasibility must be checked |
| Haist et al. 2026 (53-plex CODEX) | FOXP3, CD4 | CD20 | H&E same section; RNA adjacent | Strong external validation |
| CORAL liver cancer (48 CODEX regions) | FOXP3, CD4 | CD20 | Visium on adjacent sections | Explicitly named external Q2 support |
| 10x Visium CytAssist Gene+Protein | CD4 (no FOXP3) | CD20 | Same-spot sequencing-based ADT | Partial — spot-level ADT, not imaging |
| Causer et al. 2023 (11-plex, sample MAR21) | **No FOXP3** | Not on panel | PhenoCycler adjacent section | Limited; Visium gene list does include *FOXP3* |

Two panel-related facts are worth flagging when reading the Causer EDA notebook: the Causer PhenoCycler panel lacks PD-L1 and FOXP3 entirely, while its Visium data (2,077 spots, 17,943 genes) does contain *FOXP3* and *CD274* in the gene list — meaning RNA-side signals for these populations exist without protein ground truth. That asymmetry is a live example of why Q2 requires protein-imaging ground truth rather than RNA alone.

Sources: [project_proposal.md](/project_proposal.md#L93), [project_proposal.md](/project_proposal.md#L113), [project_proposal.md](/project_proposal.md#L116-L119), [project_proposal.md](/project_proposal.md#L255), [project_proposal.md](/project_proposal.md#L264)

## Ground-Truth Construction and External Validation

Q2's ground truth is **per-pseudospot Treg and B-cell counts and fractions derived from PhenoCycler single-cell annotations on the same section**, paired with single-cell labels for the cell-level H&E tests. This follows the benchmark's unit convention: pseudospot by default, single cell where available, always with a unimodal reference. The PhenoCycler modality is the only one with per-cell protein phenotyping, so it is the only source capable of labeling a population that Visium cannot resolve — which is precisely what makes it usable as ground truth for a detection task.

> [!TIP]
> On public data, the proposal names the CORAL liver cancer dataset as the designated external Q2 support: it supplies FOXP3, CD4, and CD20 with Visium on adjacent sections, and its supplied cell types include the relevant populations. But per the benchmark's data rule, public data may only be used to fit probes or heads — **all headline Q2 results must be reported on the Badoual dataset** — and cross-study combinations break match-based metrics (no true patient matches), restricting external comparisons to distribution-level statistics and within-dataset probes.

Sources: [project_proposal.md](/project_proposal.md#L264), [project_proposal.md](/project_proposal.md#L129), [project_proposal.md](/project_proposal.md#L131)

## The Four-Test Protocol After the Gate

Once Test 0 clears, Q2 runs four tests that escalate from *detection* to *representation*. Each test targets a different failure mode of a multimodal latent, and together they form a ladder: if a method fails Test 1 it cannot meaningfully be assessed on Test 4. Every test operates on the held-constant evaluation substrate — linear/ridge probes plus one non-linear probe (TabPFN or small MLP), PCA dimension control, fixed splits and seeds — so results are comparable across the encoder × fusion grid.

| Test | Question | Artifact | Fails when |
|---|---|---|---|
| 1. Detection limit curves | At what true abundance fraction does each latent stop detecting the population? | Sensitivity vs. true fraction curve per method | Latent only detects populations above a high threshold |
| 2. Baselines | Does the latent beat standard Visium deconvolution and dominant-type assignment? | Comparison table | No improvement over deconvolution |
| 3. Cell level | Can H&E encoders identify Tregs/B cells per cell from PhenoCycler labels? | Per-cell phenotyping metrics | Fine-grained phenotyping fails, per PhenoBench's findings |
| 4. Representation | Is sub-dominant abundance a real latent direction, or a neighbor side-effect? | SAE feature / probe direction surviving LEACE erasure | Erasing dominant cell type also erases the signal |

```mermaid
flowchart LR
    subgraph Inputs["Benchmark pipeline (held constant)"]
        D["Data & pseudospots<br/>(SpatialData, registration QC)"] --> E["Encoders<br/>H&E / RNA / protein"]
        E --> F["Fusion / integration<br/>joint latent"]
    end
    F --> G["Test 0 gate:<br/>premise audit"]
    G --> H["Test 1<br/>detection limit curves"]
    G --> I["Test 2<br/>deconvolution + dominant-type baselines"]
    G --> J["Test 3<br/>cell-level H&E phenotyping<br/>(PhenoCycler labels)"]
    G --> K["Test 4<br/>probes / SAE features +<br/>LEACE erasure of dominant type"]
```

The module layout above is the *planned* interaction map, not existing code: Workstream 5 (Evaluation & fusion) owns the probe library, fusion strategies and controls, and Aim 2 is explicitly a cross-cutting stream requiring each modality lead to expose their encoders' latents in a common format consumable by probes, SAEs and LEACE. Methods that only output cluster labels are excluded from the fusion scope precisely because they cannot feed this protocol.

Sources: [project_proposal.md](/project_proposal.md#L204-L209), [project_proposal.md](/project_proposal.md#L200), [project_proposal.md](/project_proposal.md#L266-L271), [project_proposal.md](/project_proposal.md#L324-L328)

## Detection Limit Curves: The Primary Comparative Artifact

Test 1 produces the benchmark's most interpretable Q2 comparison. For each latent, predict Treg and B-cell abundance per spot and plot **sensitivity against true abundance fraction**; the abundance at which each method stops detecting the population is a single, directly readable number per encoder. This design has three properties worth appreciating: it yields a curve rather than a point estimate, so methods can be compared at multiple operating points; it converts the abstract question "does the latent encode sub-dominant populations?" into a threshold measurable in physical units (fraction of cells in a spot); and it composes cleanly with the benchmark's split discipline — **leave-one-sample-out across the six-sample cohort as the primary split, with spatial-block splits within samples and no random spot splits** because of spatial autocorrelation, with cancer and precancerous samples reported separately and same-section versus adjacent-section results kept apart.

> [!TIP]
> The splits rule matters more for Q2 than for most tasks: Tregs and B cells are *spatially dispersed*, so random spot splits would leak neighborhood context between train and test and inflate sensitivity curves. The spatial-block constraint is what makes a detection-limit number trustworthy.

Sources: [project_proposal.md](/project_proposal.md#L268), [project_proposal.md](/project_proposal.md#L302-L306)

## Baselines That Fail by Construction

Test 2 establishes what "better than trivial" means. The comparison set has two members: standard Visium deconvolution, and **the source paper's own approach — assigning each spot its dominant cell type — which by construction misses these populations**. Including a baseline that cannot succeed is deliberate: it anchors the sensitivity axis and demonstrates quantitatively exactly how much information the dominant-type convention discards, which is the benchmark's own restatement of the paper's qualitative observation. For advanced readers, note the relationship to the encoder landscape: since PCA remains competitive with single-cell foundation models in some settings, a Q2 method only earns its complexity if it beats both deconvolution *and* simple-latent baselines on the detection-limit curve.

Sources: [project_proposal.md](/project_proposal.md#L269), [project_proposal.md](/project_proposal.md#L60)

## Cell-Level H&E Phenotyping: The Demanding Extension

Test 3 moves from spot resolution to single cells: on the same section, can H&E encoders identify Tregs and B cells per cell using PhenoCycler-derived labels? The proposal explicitly calibrates expectations with PhenoBench/PathoCellBench findings that **fine-grained H&E cell phenotyping is much harder than older benchmarks suggested**, so this test is framed as demanding rather than expected-to-pass. It also connects Q2 to the H&E encoder axis of the grid (pathology foundation models versus molecularly aligned encoders versus ImageNet and handcrafted-morphology baselines), giving those encoders a biologically grounded stress case beyond generic cell-type accuracy.

Sources: [project_proposal.md](/project_proposal.md#L270), [project_proposal.md](/project_proposal.md#L172-L175)

## Representation Test: Surviving LEACE Erasure of the Dominant Type

Test 4 is the interpretability centerpiece and the subtlest test in the protocol. The question: is there a latent **direction or SAE feature that tracks Treg or B-cell abundance**, and does that signal **survive LEACE erasure of the dominant cell type**? The reasoning is a confound test. A latent could "detect" sub-dominant populations merely as a side-effect of encoding their neighbors — the population's presence inferred indirectly from the dominant type's absence or the neighborhood composition. LEACE provably blocks all linear classifiers from recovering an erased concept, so if erasing the dominant cell type also erases the sub-dominant signal, the latent never carried these cells independently; if the signal survives, the latent holds a genuinely distinct representation of the minority population.

The tooling comes from the cross-cutting Aim 2 methods: linear concept probes against random-feature and label-shuffle controls, sparse autoencoders to find interpretable latent features without supervision (with precedent from SAE studies recovering cell-type-count-correlating features in pathology foundation models), and LEACE concept erasure. Expected limits are stated in the proposal: claims must be framed as *"the latent represents / linearly encodes X"*, not as causal regulatory logic, consistent with SAE findings that single-cell foundation models encode organized biological knowledge but minimal causal structure.

Sources: [project_proposal.md](/project_proposal.md#L271), [project_proposal.md](/project_proposal.md#L294-L298)

## Circularity Rules and Interpretation Limits

Q2 sits under the benchmark's concept ledger discipline. In the secondary-concepts table, the row *"Tregs and B cells rarely dominant in Visium spots"* is classified as a qualitative statement from the preprint text on Fig. 3c — **not quantified**, with a built-in cross-modal check available only *once quantified*. The governing circularity rule: concepts defined from one modality (here, an RNA-side observation about Visium spots) are only informative when tested in latents from *other* modalities or in the joint latent. Q2 satisfies this structurally — its ground truth comes from PhenoCycler protein, its premise comes from Visium behavior, and its tests probe H&E, RNA, protein and joint latents against that protein-derived ground truth. Concept erasure then sharpens the claim beyond mere presence of signal, which is why Tests 1 and 4 together carry the interpretive weight.

Sources: [project_proposal.md](/project_proposal.md#L279-L289)

## Implementation Status and Reading Path

No Q2 code exists yet. The repository is at the design-stage boundary described in the repository-layout page: `src/model/` is an empty package whose only test asserts that the module imports (`tests/test_smoke.py` lines 1-6), and the entire evaluation apparatus — probe library, pseudospot generation, fusion wrappers, SAE/LEACE tooling — lives in the proposal text. The practical on-ramp for implementing Q2 is the data infrastructure roadmap: pseudospot generation and spatial splits are Workstream 1 deliverables that Test 0 depends on, and the anchor-dataset page tracks the panel-composition resolution that gates feasibility on the 6-plex samples.

Suggested progression through the catalog:

- **Prerequisites**: [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc) for the data context, and [Causer Dataset Exploratory Analysis Notebook](13-causer-dataset-exploratory-analysis-notebook) for the pseudospot/protein-processing patterns Q2's ground-truth builder will reuse.
- **Sibling question**: [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) shares the ground-truth machinery (PhenoCycler pseudospots) and the same integration-vs-alignment verdict logic.
- **Tooling depth**: [Interpretability Toolkit: Probes, SAEs, LEACE](23-interpretability-toolkit-probes-saes-leace) for Test 4's methods, and [Concept Ledger and Circularity Rules](24-concept-ledger-and-circularity-rules) for the ledger entry this page classified.
- **Metric context**: [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information) formalizes the "information one modality holds alone" family that Q2 instantiates biologically, while [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls) details the label-shuffle and random-feature controls that Test 1 and Test 4 inherit.
