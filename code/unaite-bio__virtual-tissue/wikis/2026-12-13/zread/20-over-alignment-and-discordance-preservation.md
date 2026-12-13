

This page documents the third metric family in the benchmark's integration-quality system: **over-alignment** — the failure mode where an integration method forces cross-modal agreement on spots where the biology genuinely disagrees. It covers the concept, the three metrics that detect it (the discordance preservation score, residual recovery, and the alignment–uniqueness plot), the ground truth they consume, and the protocol guarantees that make their numbers falsifiable. Everything here is design-stage specification from the project proposal; no metric code exists in the repository yet. The companion families are covered in [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information) and [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information).

Sources: [project_proposal.md](/project_proposal.md#L212-L214), [pyproject.toml](/pyproject.toml#L5-L15)

## The failure mode: alignment that erases the biology you are looking for

Start from first principles. Every integration objective — contrastive alignment, joint embedding, learned fusion — rewards shared structure between modality latents. That is usually desirable, but it embeds a silent assumption: that agreement between modalities reflects truth. The anchor dataset contains a case where it does not. In the Badoual same-section HNSCC study, PD-L1 protein (PhenoCycler) appeared more localised and intense than its RNA counterpart *CD274* (Visium), while podoplanin, TCF-1 and CD14 showed concordant RNA and protein patterns in the same tissue. The proposal states the trap directly: a model that simply aligns modalities could look good while losing exactly the biology that matters — and PD-L1 matters clinically. Over-alignment is therefore not an abstract pathology; on this dataset, it is the specific mechanism by which a well-scored model would destroy the highest-stakes signal.

Sources: [project_proposal.md](/project_proposal.md#L67-L70), [project_proposal.md](/project_proposal.md#L73-L75)

The following concept map shows how over-alignment arises structurally and where the family-C metrics intervene. Read it left to right: per-modality latents enter a fusion operator whose objective applies pressure toward shared structure; concordant spots benefit from that pressure, but discordant spots are where forced agreement falsifies biology; family C checks whether the joint latent still separates the two cases.

```mermaid
flowchart TD
    R["Visium RNA latent<br/>spot profile of CD274"] --> F["Fusion operator or<br/>integration method"]
    P["PhenoCycler protein latent<br/>spot profile of PD-L1"] --> F
    OBJ["Alignment objective:<br/>reward shared structure"] -.->|"pressure on every spot"| F
    F --> Z["Joint latent"]
    C1["Concordant spot<br/>RNA and protein agree"] -->|"true agreement<br/>reinforced"| Z
    C2["Discordant spot<br/>PD-L1 high, CD274 low"] -->|"false agreement<br/>if forced"| Z
    Z --> FC["Family C checks:<br/>is C2 still separable from C1 in the joint latent?"]
```

Sources: [project_proposal.md](/project_proposal.md#L67-L75), [project_proposal.md](/project_proposal.md#L235-L238)

The failure mode is asymmetric with respect to the other metric families, which is why it gets its own. A model that over-aligns scores *well* on overlap metrics (high CKA, good cross-modal retrieval) because it maximises exactly what those metrics reward. Only underlap metrics hint at the loss (a low retention ratio), and they cannot distinguish "information lost" from "information that never mattered". Family C closes that gap by anchoring modality-specific information to a **named biological identity** — post-transcriptional PD-L1 regulation — so that its loss is detectable and interpretable rather than merely measurable.

Sources: [project_proposal.md](/project_proposal.md#L216-L233), [project_proposal.md](/project_proposal.md#L235-L238)

## Family C's position in the Aim 1 metric system

Aim 1's metric preamble establishes two rules that apply to the whole system and are load-bearing for family C. First, **every metric is computed on each joint latent and on each unimodal latent**, so every number carries a unimodal reference. Second, families are reported separately rather than aggregated into one score, because rankings depend on the metric — a finding imported from PathScaleBench, where no pathology encoder dominated every evaluation dimension. Family C inherits both rules: its scores are always ratios against unimodal performance, and a high family-C score never compensates for a low family-A or family-B score in reporting.

Sources: [project_proposal.md](/project_proposal.md#L212-L214), [project_proposal.md](/project_proposal.md#L59-L63)

The full Aim 1 taxonomy gives family C its context:

| Family | Question it answers | Representative metrics | Failure mode it detects |
|---|---|---|---|
| A — Overlap | What is shared across modalities? | Linear CKA, FOSCTTM, cross-modal R², PID redundancy | Shared information unrecovered |
| B — Underlap | What stays modality-specific or is lost? | Retention ratio, neighbourhood preservation, PID uniqueness/synergy | Unimodal information destroyed by fusion |
| C — Over-alignment | Does integration force agreement where the biology disagrees? | Discordance preservation score, residual recovery, alignment–uniqueness plot | **True discordance averaged away** |
| D — Conventional quality | Sanity and literature comparability | ARI/NMI/ASW/cLISI, iLISI/kBET, Moran's I | Regression against known-good behaviour |
| E — Robustness | Degradation under missing inputs and perturbations | Missing-modality deltas on A–C; feature masking, noise, coordinate jitter | Fragile integration |

Sources: [project_proposal.md](/project_proposal.md#L216-L247)

Families B and C are complementary lenses on the same underlying quantity — modality-specific information. Family B measures it generically (how much survives fusion); family C measures it diagnostically (does the specific discordance with clinical consequence survive). A method can pass family B on average and still fail family C on PD-L1 specifically, which is precisely the distinction the benchmark exists to make.

Sources: [project_proposal.md](/project_proposal.md#L225-L238)

## Metric 1: Discordance preservation score

The discordance preservation score is **Q1 test 2 expressed as a metric**: probe performance separating discordant from concordant pseudospots in the joint latent, normalised by the best unimodal latent. A score below 1 means integration averaged the discordance away. The construction has three stages. First, build ground truth by aggregating PhenoCycler marker intensity to Visium pseudospots on the same section and pairing each marker with its matched gene's Visium expression. Second, label pseudospots as discordant or concordant per marker — the source study supplies the anchor cases (PD-L1 discordant; podoplanin, TCF-1, CD14 concordant), and the extension plan enumerates RNA counterparts across the panel: PD1/*PDCD1*, LAG3, FOXP3, CD8, CD20/*MS4A1*, Ki67/*MKI67*, podoplanin/*PDPN*, TCF-1/*TCF7*, CD14. Third, train probes of held-constant type on the joint latent and on every unimodal latent, and report the ratio.

Sources: [project_proposal.md](/project_proposal.md#L235-L236), [project_proposal.md](/project_proposal.md#L251-L259)

The planned computation pipeline below shows the dataflow from ground truth to score. No implementation exists yet — this is the contract that Workstream 5 (Evaluation & fusion) owns.

```mermaid
flowchart LR
    A["PhenoCycler intensity<br/>aggregated to pseudospots"] --> B["Pair with matched gene<br/>expression per pseudospot"]
    B --> C["Label spots per marker:<br/>discordant vs concordant"]
    C --> D["Probe on joint latent"]
    C --> E["Probe on each<br/>unimodal latent"]
    E --> F["Best unimodal score<br/>becomes the normaliser"]
    D --> G["Discordance preservation score<br/>joint divided by best unimodal"]
    F --> G
    G -->|"below 1"| H["Integration averaged<br/>the discordance away"]
    G -->|"near 1"| I["Discordance preserved<br/>in the joint latent"]
```

Sources: [project_proposal.md](/project_proposal.md#L236), [project_proposal.md](/project_proposal.md#L253-L259), [project_proposal.md](/project_proposal.md#L318-L324)

> [!TIP]
> The normalisation against the **best unimodal latent** is what makes the score falsifiable rather than merely descriptive. A raw probe accuracy conflates encoder strength with integration behaviour — a strong RNA encoder scores high on its own latent regardless of what fusion does. Because every family A/B/C number is computed on joint and unimodal latents alike (a preamble-level rule, not a family-C add-on), the ratio isolates the *integration's contribution*: a ratio near 1 says fusion neither added nor destroyed the discordance signal; a ratio below 1 attributes the loss specifically to the fusion step.

Sources: [project_proposal.md](/project_proposal.md#L212-L214), [project_proposal.md](/project_proposal.md#L236)

## Metric 2: Residual recovery

Residual recovery approaches over-alignment from the regression side. For each protein marker, regress its pseudospot intensity on its RNA counterpart **and on the RNA neighbourhood**; the residual is the protein signal unexplained by local RNA. The evaluation then asks how well each latent predicts that residual. The prediction logic is sharp: a latent that only aligns modalities should score near zero, because by construction the residual contains exactly the information alignment removes; a latent that keeps protein-specific information scores above that floor. Note the role of the RNA-neighbourhood term — the residual is not merely "protein minus the same spot's RNA" but "protein minus everything local RNA context explains", which prevents the metric from being gamed by latents that copy nearby expression patterns rather than encoding genuine protein structure.

Sources: [project_proposal.md](/project_proposal.md#L237)

The proposal's cell-matching choice reinforces that the weak-linkage regime is central, not incidental: MaxFuse — the tool selected to match PhenoCycler cells to Visium spots — is designed for few, weakly correlated linked features, and the proposal notes that weak RNA–protein linkage is exactly the PD-L1 situation. Residual recovery is the family-C counterpart of Q1 test 1 (recovery): test 1 asks whether latents can *predict* discordant protein better when integration is added; residual recovery asks whether latents *retain* the part of protein that RNA never explained. Both feed the interpretation that [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) develops into a full test battery.

Sources: [project_proposal.md](/project_proposal.md#L203), [project_proposal.md](/project_proposal.md#L257-L258)

## Metric 3: The alignment–uniqueness plane

The third instrument is a plot rather than a scalar, grounded in recent representation-learning theory: maximising cross-modal alignment helps when information across modalities is mostly redundant and hurts when it is mostly modality-specific (Tjandrasuwita et al., 2025; "To Align or Not to Align", 2025). The proposal operationalises this by plotting each method's alignment — measured with the same CKA / mutual-kNN statistics that family A uses — against how much of its modality-specific information survives (the family-B quantities). The plot turns family C from three isolated numbers into a coordinate system: methods in the high-alignment, low-uniqueness region are the ones whose good overlap scores should be read as evidence of over-alignment, and the position of the anchor's ground truth (high unique information in protein) marks the region where alignment stops being free.

Sources: [project_proposal.md](/project_proposal.md#L238), [project_proposal.md](/project_proposal.md#L402-L404)

The three metrics compared:

| Metric | Construction | Ground truth required | Healthy reading | Over-alignment signature |
|---|---|---|---|---|
| Discordance preservation score | Probe separating discordant vs concordant pseudospots in joint latent, ÷ best unimodal latent | Same-section pseudospot pairing with per-marker discordance labels | Score near 1 | Score below 1 alongside strong family-A overlap |
| Residual recovery | Predict the RNA-regression residual of each protein from each latent | Same-section pairing, per-marker regressions | Joint latent predicts residuals above chance | Residual predictability near zero while alignment is high |
| Alignment–uniqueness plot | Alignment (CKA / mutual-kNN) vs surviving modality-specific information | None beyond families A and B | Position matches the redundancy structure of the data | High alignment coupled with collapsed uniqueness |

Sources: [project_proposal.md](/project_proposal.md#L235-L238)

## Why the fusion axis decides this family: objectives and their predicted signatures

The benchmark treats learned integration methods as fusion operators on top of fixed encoder outputs, and the proposal's rationale makes explicit that this axis is where over-alignment lives: whether integration forces agreement where the biology disagrees depends on the integration objective — contrastive alignment rewards shared information, while methods with explicit shared and modality-specific latents (e.g. SpaMV) are a direct test of whether unique structure survives. This framing also explains why integration methods are in scope at all: they are the established baselines that any new fusion of foundation-model embeddings must beat, just as PCA is the baseline for expression encoders.

Sources: [project_proposal.md](/project_proposal.md#L193-L198)

The family-C metrics exist to arbitrate between objective classes. The predicted signatures below are hypotheses the benchmark is designed to test — not established results, since the proposal explicitly declines to aggregate rankings into a single score.

| Objective class | Mechanism | Predicted family-C risk | Arbitrated by |
|---|---|---|---|
| Contrastive alignment (HESCAPE-style) | Maximises shared structure across all spots, including discordant ones | High — forced agreement is the objective | Discordance preservation score, residual recovery |
| Early fusion (concatenation) | No explicit agreement pressure; information retained mechanically | Low on retention; geometry effects untested | Alignment–uniqueness plot |
| Late fusion (prediction averaging) | Per-modality predictions averaged | Averaging can blur per-spot discordance | Discordance preservation score |
| Explicit shared + private latents (SpaMV) | Dedicates latent capacity to modality-specific structure | Low — described as a direct test of underlap | Score + family-B retention jointly |
| Graph/attention integrators (SpatialGlue, MISO) | Learned pairwise interactions and dual attention | Empirical question; SpatialGlue was developed on Visium RNA + protein, the closest setting to the anchor | Full family-C battery |

Sources: [project_proposal.md](/project_proposal.md#L188-L191), [project_proposal.md](/project_proposal.md#L196-L197), [project_proposal.md](/project_proposal.md#L200-L203)

The Tier-1 selection follows the same logic: SpatialGlue (graph + dual attention, developed on Visium RNA + protein), MISO (histology features added to omics with pairwise interaction modelling) and SpaMV (explicit shared vs modality-specific latents) span the objective space from alignment-maximising to decomposition-explicit, giving the family-C metrics maximally contrasting subjects in the first evaluation round.

Sources: [project_proposal.md](/project_proposal.md#L200-L203)

## Protocol guarantees and known limits

Family-C numbers are only trustworthy under the benchmark's held-constant protocol. Probe type is fixed (linear/ridge, plus one non-linear probe such as TabPFN or a small MLP) so that a low score reflects the latent, not probe capacity. Splits are leave-one-sample-out across the six-sample cohort with spatial-block splits inside samples — no random spot splits, because spatial autocorrelation would leak discordant spots' neighbourhood context into training. Label-shuffle and random-feature negative controls calibrate the floor. Results are reported same-section and adjacent-section separately, and per metric family.

Sources: [project_proposal.md](/project_proposal.md#L204-L209), [project_proposal.md](/project_proposal.md#L302-L313)

> [!TIP]
> Family C is **only computable where RNA and protein are physically co-measured on the same spatial unit** — the ground truth is same-section pseudospot pairing of PhenoCycler intensity with Visium expression. Adjacent-section rows (protein absent) cannot carry any family-C number, which is a structural reason the same-section anchor dataset is load-bearing for the entire over-alignment axis, not just convenient.

Sources: [project_proposal.md](/project_proposal.md#L253), [project_proposal.md](/project_proposal.md#L302-L306)

Two limits bound statistical power and must be stated with any result. The six newly processed samples carry a **6-plex panel**, capping the discordance atlas at six markers on those samples (the full preprint panel is ~33 markers, most with RNA counterparts). And the ground truth for discordance is currently anchored on one marker with a clinical stake (PD-L1) plus three named concordant controls; the proposal's own secondary-concept table classifies RNA–protein concordance/discordance as a built-in cross-modal check that remains qualitative in the source paper until quantified first. Any per-marker score on a small marker set is a diagnostic, not a population-level estimate.

Sources: [project_proposal.md](/project_proposal.md#L89-L93), [project_proposal.md](/project_proposal.md#L255), [project_proposal.md](/project_proposal.md#L279-L287)

Finally, family C supplies the discriminating half of the proposal's key cross-aim comparison: for PD-L1 discordance specifically, is the signal better recovered and better represented in the integrated latent than in the best single-modality latent? A positive answer shows integration adds biology; a negative one shows it added only alignment. That single comparison is the cleanest summary statistic the whole evaluation system can produce.

Sources: [project_proposal.md](/project_proposal.md#L300)

## Implementation status

All of the above is contract, not code. The repository's runtime surface is a bare scaffold: the `virtual-tissue` package declares no dependencies, ships only `src/model` as an empty package target, and the test suite is a single import smoke test. Workstream 5 in the work-division plan owns the probe library, fusion and integration-method wrappers, and the Aim 1 integration metrics — family C included — as its stated scope, so this page's specifications are the acceptance criteria for that workstream's first deliverables.

Sources: [pyproject.toml](/pyproject.toml#L1-L15), [tests/test_smoke.py](/tests/test_smoke.py#L1-L6), [project_proposal.md](/project_proposal.md#L318-L324)

## Where to go next

- [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) — the full three-test battery (recovery, preservation, localisation) that family C's score and residual metric are extracted from.
- [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information) — the generic counterpart that measures what family C measures diagnostically.
- [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information) — the metrics over-alignment inflates; read together to avoid misreading good alignment scores.
- [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods) — the objective classes whose predicted signatures the family-C metrics arbitrate.
- [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc) — the source of the discordance ground truth and its 6-plex constraint.
- [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls) — the protocol guarantees under which family-C numbers are valid.
- [Concept Ledger and Circularity Rules](24-concept-ledger-and-circularity-rules) — how cross-modal checks like RNA–protein concordance are kept free of circular validation.
