

Q1 is the primary biological question of the benchmark's evaluation science layer: **can encoder and fusion latents recover RNA–protein relationships that disagree, rather than averaging them away?** This page specifies the ground truth construction, the three concrete tests, their mapping onto the Aim 1 metric families, and the protocol constraints that make the results comparable across every encoder × fusion combination in the grid. It is the operational page behind the conceptual treatment of over-alignment in [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation), and it is the direct counterpart to the conditional question in [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection).

## Why Discordance Is the Benchmark's Sharpest Test

The question is not invented — it is read off the source data itself. In the Badoual Lab same-section HNSCC study (bioRxiv [10.1101/2024.10.03.616510](https://doi.org/10.1101/2024.10.03.616510)), the authors observed that **PD-L1 protein (PhenoCycler) appeared more localised and intense than *CD274* RNA (Visium)** in Figure 3, while podoplanin, TCF-1 and CD14 showed concordant RNA and protein patterns in the same figure. PD-L1 matters clinically: it is the main biomarker for checkpoint-inhibitor decisions, which makes this specific disagreement a clinical failure mode, not a statistical curiosity. The proposal's framing is precise: a model that simply aligns modalities could look good while losing exactly the biology that matters, which is what makes discordant markers strong tests of encoder and integration quality.

The conceptual structure is worth internalising before reading the tests, because every Q1 artefact derives from one asymmetry: on the same section, two measurements of nominally the same target tell different spatial stories.

```mermaid
flowchart LR
    subgraph SECTION["Same HNSCC section, two measurements"]
        PC["PhenoCycler<br/>PD-L1 protein<br/>localised · intense"]
        VIS["Visium<br/>CD274 RNA<br/>diffuse · weak"]
    end
    PC -- "disagree" --> D["Discordant pair<br/>PD-L1 vs CD274"]
    VIS -- "disagree" --> D
    PC -- "agree" --> C["Concordant pairs<br/>podoplanin · TCF-1 · CD14"]
    VIS -- "agree" --> C
    D --> T["Q1 test suite"]
    C --> T
    T -- "score below unimodal reference" --> F["Over-alignment:<br/>integration averaged the<br/>discordance away"]
```

This is also why Q1 is immune to the circularity concern documented for concepts defined from a single modality: the discordance ground truth spans both modalities on the same section, so it functions as a built-in cross-modal check in the concept ledger, carrying maximal evidential weight under the project's circularity rule.

Sources: [project_proposal.md](project_proposal.md#L65-L75), [project_proposal.md](project_proposal.md#L275-L289)

## Ground Truth: Same-Section Pseudospot Pairing

The ground truth is deliberately simple and is stated as a one-line contract: **PhenoCycler marker intensity aggregated to Visium pseudospots (same section), paired with the matched gene's Visium expression**. Because protein and RNA are measured on the *same* section, every pair has direct ground truth — no registration-across-sections inference is required for the anchor comparison. The unit of analysis is the pseudospot by default (cell where available), consistent with the evaluation protocol's unit convention.

Beyond PD-L1, the proposal sketches a full discordance atlas. Most markers on the preprint's ~33-marker PhenoCycler panel have an RNA counterpart, which converts a single anecdote into a family of paired tests:

| Protein (PhenoCycler) | RNA (Visium) | Role in Q1 |
|---|---|---|
| PD-L1 | *CD274* | Discordant — the primary test case |
| podoplanin | *PDPN* | Concordant — positive-control pairing |
| TCF-1 | *TCF7* | Concordant — positive-control pairing |
| CD14 | CD14 | Concordant — positive-control pairing |
| PD1 | *PDCD1* | Atlas extension candidate |
| LAG3 | LAG3 | Atlas extension candidate |
| FOXP3 | FOXP3 | Atlas extension candidate |
| CD8 | CD8 | Atlas extension candidate |
| CD20 | *MS4A1* | Atlas extension candidate |
| Ki67 | *MKI67* | Atlas extension candidate |

Two scope constraints bound this atlas and are documented explicitly. First, the anchor cohort's own panel is **6-plex**, so on those samples the discordance atlas covers at most 6 markers — the full atlas requires the preprint's larger panel. Second, the cancer-vs-precancer axis in the cohort extends Q1 naturally (does PD-L1 discordance differ between precancerous lesions and cancer?), but with only 6 samples this is descriptive, not a statistical comparison.

> [!TIP]
> The discordance atlas's effective size is a function of which samples you are standing on: ~33 markers on the preprint panel, ≤6 on the anchor cohort's 6-plex panel. Any Q1 results table must therefore be read against the marker coverage of the section it was computed on, or atlas sizes will silently differ between rows.

Sources: [project_proposal.md](project_proposal.md#L249-L255), [project_proposal.md](project_proposal.md#L92-L93), [README.md](README.md#L41-L47)

## The Three Tests

Q1 decomposes into three ordered tests, each interrogating a different failure surface of a latent. Tests 1 and 2 are quantitative gates on recovery and preservation; test 3 asks whether the recovered signal is attached to the correct cell state.

```mermaid
flowchart TD
    subgraph LAT["Latents under audit"]
        L1["RNA latent"]
        L2["H&E latent"]
        L3["Joint latent<br/>per fusion strategy"]
    end
    L1 --> T1["Test 1 · Recovery<br/>predict protein per marker<br/>per pseudospot"]
    L2 --> T1
    L3 --> T1
    T1 --> Q1{"Does H&E or integration<br/>rescue PD-L1 where<br/>RNA alone fails?"}
    L3 --> T2["Test 2 · Preservation<br/>probe separates high-protein /<br/>low-RNA from concordant spots"]
    T2 --> Q2{"Normalised score<br/>at or above 1?"}
    L3 --> T3["Test 3 · Localisation<br/>PD-L1-high Malignant B<br/>cell state in latent"]
    T3 --> Q3{"Recovery and cell state<br/>co-encoded?"}
```

**Test 1 — Recovery.** Predict protein (per marker, per pseudospot) from the RNA latent, the H&E latent and each joint latent. The key comparison is performance on **discordant markers vs concordant ones** — not aggregate performance, which concordant markers would dominate. The operative question: does adding H&E or integration rescue PD-L1 where RNA alone fails? This test is computed for every latent against the same targets, which is what makes cross-encoder and cross-fusion comparison valid.

**Test 2 — Preservation.** In the joint latent, is the discordance still detectable — concretely, can a probe still separate high-protein/low-RNA locations from concordant ones — or has integration averaged it away? As a metric this is the **discordance preservation score**: probe performance separating discordant from concordant pseudospots in the joint latent, normalised by the best unimodal latent. The normalisation is what gives the score its teeth: **below 1 means integration averaged the discordance away**, even if absolute probe performance looks acceptable in isolation.

**Test 3 — Localisation.** Which cells carry the discordant PD-L1 signal? The source paper describes a PD-L1-high malignant cluster (Malignant B). A latent that recovers PD-L1 should also encode that cell state; a latent that predicts PD-L1 from generic morphology without representing the malignant subpopulation is passing the metric while missing the mechanism.

| # | Test | Latents audited | Readout | Failure signature |
|---|---|---|---|---|
| 1 | Recovery | RNA, H&E, each joint latent | Protein prediction performance per marker per pseudospot, discordant vs concordant subsets | H&E/integration does not rescue PD-L1 where RNA alone fails |
| 2 | Preservation | Joint latent | Discordance preservation score, normalised by best unimodal latent | Score < 1: integration averaged the discordance away |
| 3 | Localisation | Joint latent | Co-encoding of PD-L1 recovery with the Malignant B cell state | PD-L1 recoverable without the malignant subpopulation being represented |

> [!TIP]
> Tests 1 and 2 are deliberately asymmetric: test 1 runs on all latents and asks whether *any* modality can supply the missing signal, while test 2 runs only on joint latents and asks whether fusion *destroyed* a signal one of its inputs contained. A fusion strategy can pass test 1 and fail test 2 simultaneously — that combination is the precise signature of over-alignment.

Sources: [project_proposal.md](project_proposal.md#L257-L261)

## How Q1 Maps onto the Aim 1 Metric Families

Q1 is not a separate evaluation silo — its tests are registered members of the Aim 1 metric families, which guarantees that every Q1 number has a unimodal reference and is reported per family rather than aggregated into one score (rankings depend on the metric, so the benchmark reports families separately).

| Q1 artefact | Aim 1 family | Operational definition |
|---|---|---|
| Test 1 | A. Overlap | Cross-modal prediction R², per feature — protein predicted from each latent |
| Test 2 | C. Over-alignment | Discordance preservation score — probe separating discordant from concordant pseudospots, normalised by the best unimodal latent |
| Residual recovery | C. Over-alignment | Regress each protein on its RNA counterpart (and RNA neighbourhood); the residual is the RNA-unexplained protein signal; report how well each latent predicts that residual |
| Alignment vs uniqueness | C. Over-alignment | Plot each method's alignment (CKA / mutual-kNN) against recovery of modality-specific signal; alignment helps when information is mostly redundant and hurts when it is mostly modality-specific |
| Retention ratio | B. Underlap | Probe performance for modality-*m* targets from the joint latent divided by performance from modality *m*'s own latent |

The residual-recovery metric deserves emphasis because its null behaviour is explicitly specified: **a latent that only aligns modalities should score near zero** on the RNA-unexplained protein residual, while one that keeps protein-specific information scores above that floor. Together with the preservation score, it gives Q1 two independent operationalisations of over-alignment.

The proposal also names the single comparison that connects the two project aims: for PD-L1 discordance specifically, **is the signal better recovered and better represented in the integrated latent than in the best single-modality latent?** An affirmative answer shows integration adds biology; the negative answer shows it delivers alignment only. That one contrast is the headline deliverable of this page.

Sources: [project_proposal.md](project_proposal.md#L212-L243), [project_proposal.md](project_proposal.md#L300)

## Protocol Constraints: Splits, Controls, Fixed Variables

Q1 numbers are only comparable across the encoder × fusion grid if the evaluation surface is held constant. Three constraint sets apply directly to the Q1 tests.

**Splits.** Leave-one-sample-out (6 folds across the cohort) is the primary split, with spatial-block splits within samples. **No random spot splits**, because of spatial autocorrelation — a random spot split would leak neighbouring pseudospots into training and inflate recovery scores on exactly the localised PD-L1 signal Q1 cares about. Results are reported for cancer and precancerous samples separately as well as pooled, and same-section (PP+ST) and adjacent-section (ST-only) results are reported separately.

**Controls.** Each control closes a specific loophole in the Q1 readouts:

| Control | Loophole closed for Q1 |
|---|---|
| Label-shuffle negative control | Chance floor for recovery and preservation probes |
| Random-feature negative control | Detects probes latching onto embedding artefacts rather than discordance |
| Section-identity shortcut test | Prevents "recovery" scores that actually decode assay batch rather than PD-L1 biology |
| Assay-shift robustness (PP+ST vs ST-only H&E) | Isolates whether H&E contributions to recovery survive the PhenoCycler-cycling-induced H&E shift |
| Benign perturbation stability (stain jitter, small rotations) | Ensures recovery is robust to preprocessing noise |

**Held constant.** Probe type (linear/ridge plus one non-linear probe such as TabPFN or a small MLP), embedding dimension control (PCA to a fixed dimension, as in HEST), spatial units, specimens and registration, and splits and random seeds are all fixed across the grid — so an encoder change, not a protocol change, is the only variable that can move a Q1 score.

Sources: [project_proposal.md](project_proposal.md#L302-L314), [project_proposal.md](project_proposal.md#L204-L209)

## Implementation Status and the Prototyping Trail

The repository is at the specification stage: the model package contains only its module initialiser and the test suite is a single import smoke test, so the Q1 harness has no implementation yet — this page documents the contract that implementation must satisfy.

| Q1 component | Status | Evidence |
|---|---|---|
| Test harness (recovery, preservation, localisation) | Specified, not implemented | `src/model/` contains only the package init; `tests/test_smoke.py` asserts nothing beyond import |
| Ground-truth construction | Prototyped in EDA on the Causer supporting dataset | `pseudo_spots()` aggregates CODEX cells to Visium spots; `score()` computes Spearman ρ between pseudospot protein and RNA |
| Cell ↔ spot matching | Planned — MaxFuse | Chosen for weak linkage (few, weakly correlated linked features); weak RNA–protein linkage is exactly the PD-L1 situation |

The Causer EDA notebook is the working prototype of the Q1 ground-truth pipeline on a public dataset. It bins CODEX cells into 25 µm grids (with a note to try 55 µm to match the Visium spot size), then — after registration — assigns each CODEX cell to the nearest Visium spot within a 27.5 µm radius, requires a minimum of 3 cells per spot, and scores each registration orientation by Spearman correlation between mean PanCK protein per pseudospot and a log-transformed keratin RNA score (KRT5/KRT14/KRT13). Two details from that prototype transfer directly to the anchor implementation: **minimum-cell thresholds per pseudospot** control noise in the protein aggregation, and **correlation-verified registration** (content agreement, not just outline Dice) validates the same-section pairing that Q1's ground truth depends on.

Sources: [tests/test_smoke.py](tests/test_smoke.py#L1-L6), [Christian_Causer_et_al_2023.ipynb](notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L818-L847), [Christian_Causer_et_al_2023.ipynb](notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L855-L898), [project_proposal.md](project_proposal.md#L203)

## Where Q1 Sits in the Evaluation Stack

Q1 is the highest-weight question in Aim 2 and the convergence point of the evaluation science track. Its inputs come from the encoder and fusion axes documented in [Encoder Landscape: Candidates and Baselines](14-encoder-landscape-candidates-and-baselines) and [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods); its test-2 metric elaborates the conceptual frame in [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation); its probes and erasure machinery are specified in [Interpretability Toolkit: Probes, SAEs, LEACE](23-interpretability-toolkit-probes-saes-leace); and its marker atlas obeys the ledger rules in [Concept Ledger and Circularity Rules](24-concept-ledger-and-circularity-rules). The ground truth it consumes is produced by the anchor dataset pipeline in [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc), with the Causer data serving as the public rehearsal set described in [Causer Dataset Exploratory Analysis Notebook](13-causer-dataset-exploratory-analysis-notebook).

For a systematic pass through this track, read in order: [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information) → [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information) → [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation) → **this page** → [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection) → [Interpretability Toolkit: Probes, SAEs, LEACE](23-interpretability-toolkit-probes-saes-leace). If you are implementing next, start from the notebook prototype's pseudospot aggregation and the protocol constraints above — the recovery, preservation and localisation tests are the three deliverables the harness must expose for every latent in the grid.