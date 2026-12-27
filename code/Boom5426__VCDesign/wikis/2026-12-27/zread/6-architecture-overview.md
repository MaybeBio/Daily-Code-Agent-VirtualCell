

VCDesign is a research codebase for **finite-budget intervention design over virtual cells**: it ranks which CRISPRi perturbation experiments are worth running for a source-to-target transcriptional transition, then grades the executable top-B prefix against independently measured held-out outcomes. This page explains how the repository is architected to make that workflow trustworthy — a layered pipeline in which every experimental stage is a versioned module governed by a frozen contract. The aim is not the mathematics of any single stage (those live in the Deep Dive pages), but the structural pattern that binds all stages together.

![VCDesign framework overview](https://github.com/Boom5426/VCDesign/blob/main/assets/vcdesign_overview.png?raw=true)

Sources: [README.md](README.md#L17-L31), [assets/vcdesign_overview.png](assets/vcdesign_overview.png)

## The Governing Pattern: Contracts Before Numbers

The single most important architectural decision in this repository is that **every module carries a `contract.py` that freezes its constants and data-legality rules before any experiment runs**. These files are executable pre-registration: the CED contract opens with the declaration *"Frozen before the first number"*, then states its hypothesis, what data access is legal, and every hyperparameter — basis rank 256, ridge penalty grid, fold seeds — as fixed code constants rather than tunables [candidate_effect_distillation_v1/contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L1-L21). The four-context contract extends this discipline to cross-context claims, fixing `CONTEXT_DIM`, penalties, seeds and the row-budget rule *"before the first model result"* and forbidding any post-hoc grid search [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L45-L52). Pairing each `contract.py` with a `test_protocol.py` turns these promises into enforced checks: protocol assertions fail under `pytest -q` rather than only in standalone runners [README.md](README.md#L126-L135).

Three structural mechanisms give contracts teeth. First, **legality compartments**: the code distinguishes `G_fit` (training population where measured responses are legally readable), `G_select` (deployment candidates whose measured response is used *only* for grading, never as input) and `G_check` (sealed — never opened) [candidate_effect_distillation_v1/contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L14-L19). Second, **deterministic hash-based splitting**: instead of a stored random split, batch-to-view assignment is a pure SHA-256 hash of `namespace|seed|batch`, so the A/B measurement views and their quarter refinement are reproducible from names alone, with an assertion that the refinement strictly refines the frozen A/B split [measurement_v2_quad/split.py](src/gene_open_inverse/measurement_v2_quad/split.py#L16-L57). Third, **inheritance over reinvention**: new contexts must reproduce the frozen K562 measurement lock verbatim — the A/B hash, cell thresholds, and eligibility gate are *"reproduced, not redesigned"* — so scaling results remain interpretable [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L15-L26).

> [!TIP]
> The `contract.py` + `test_protocol.py` pairing means scientific governance is enforced by the test suite, not by documentation discipline. If you modify a frozen constant, `python3 -m pytest -q` fails — the repository detects its own protocol violations.

Sources: [candidate_effect_distillation_v1/contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L1-L77), [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L1-L52), [measurement_v2_quad/split.py](src/gene_open_inverse/measurement_v2_quad/split.py#L1-L57), [README.md](README.md#L126-L135)

## Layered Architecture

The codebase decomposes into five layers plus a cross-cutting governance layer. Data flows strictly upward: measurement structure feeds the base scorer, the base scorer and frozen knowledge features feed effect distillation, and all scoring routes converge on a single evaluation contract. Comparators attach sideways to evaluation, never into the scoring path.

```mermaid
flowchart TB
    subgraph GOV["Governance and Integrity (cross-cutting)"]
        RC["configs/paper_run_v1.json — run contract:<br/>asset paths, checkpoint rules, SHA-256"]
        MAN["DATA_MANIFEST.json + tools/verify_processed_data.py"]
    end

    subgraph DATA["Layer 1 · Data Foundation"]
        FC["four_context_v1<br/>K562 / RPE1 / HepG2 / Jurkat packs"]
        MQ["measurement_v2_quad<br/>SHA-256 A/B views, quarter refinement"]
        KN["model/candidate_knowledge_v1 · model/mapkg_candidate_adjudication_v1<br/>frozen STRING and MAP-KG features"]
    end

    subgraph MODEL["Layer 2 · Base Scorer"]
        DUE["model/open_vocab_dual_encoder_v1<br/>8248-D transition and 513-D STRING encoders, 512-D shared space"]
        FCM["final_clean_model_v1<br/>train → select → lock → score"]
    end

    subgraph CED["Layer 3 · Candidate Effect Distillation"]
        CEDM["candidate_effect_distillation_v1<br/>basis → ridge predictor → fusion"]
        REV["revision_v1 — gene-grouped fold correction"]
    end

    subgraph EVAL["Layer 4 · Decision and Evaluation"]
        DCE["decision_consistent_effect_v1<br/>four-arm consistency study"]
        EC["evaluation_contract_v1<br/>BU@B primary, adoption gates"]
        UGT["utility_gt_v2 — two-view latent candidate value"]
    end

    subgraph CMP["Layer 5 · Comparators and Analyses"]
        EB["external_baselines_v1<br/>GEARS · CellNavi · ridge"]
        OV["open_vocab_generalization_v1<br/>response-masking analyses"]
    end

    DATA --> MODEL
    MODEL --> CED
    MODEL --> EVAL
    CED --> EVAL
    CMP --> EVAL
    GOV -. binds every stage .-> DATA
    GOV -. -> MODEL
    GOV -. -> CED
    GOV -. -> EVAL
```

Sources: [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L3-L17), [configs/paper_run_v1.json](configs/paper_run_v1.json#L1-L43)

### What Each Layer Owns

The layers map cleanly onto modules, and each module's contract names the architectural question it exists to answer — for example, the four-context contract is framed around *"Q2: does the improvement come from more training rows or more biological contexts?"* with row-count-matched controls required for every scaling claim [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L5-L14). The dual encoder at the model layer is deliberately **candidate-independent**: it contains no candidate IDs, no candidate-count-shaped parameters, and no response-prediction heads, which is precisely what makes it open-vocabulary over a variable candidate set [model/open_vocab_dual_encoder_v1/model.py](src/gene_open_inverse/model/open_vocab_dual_encoder_v1/model.py#L16-L25). At the evaluation layer, `utility_gt_v2` derives candidate value from *two independent measurement views* so that no utility term is a self inner product of one noisy vector — an unbiasedness guarantee built into the data flow, not added as a correction afterwards [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L12-L48).

| Layer | Modules | Architectural role |
|---|---|---|
| Data foundation | `four_context_v1`, `measurement_v2_quad`, `model/candidate_knowledge_v1`, `model/mapkg_candidate_adjudication_v1` | Four-context data packs, hash-deterministic measurement views, frozen knowledge features |
| Base scorer | `final_clean_model_v1`, `model/open_vocab_dual_encoder_v1` | Train → select → lock pipeline producing the single reference scorer |
| Effect distillation | `candidate_effect_distillation_v1`, `revision_v1`, `rwed_v1`, `decision_consistent_effect_v1` | Compress historical responses into a basis; predict effects from static knowledge; post-review corrections |
| Decision & evaluation | `evaluation_contract_v1`, `utility_gt_v2`, `action_conditioned_utility_v1` | Frozen metrics, budgets, adoption gates, latent utility |
| Comparators | `external_baselines_v1`, `open_vocab_generalization_v1`, `external_context_v1` | GEARS/CellNavi adapters, masking and transfer analyses |

Sources: [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L5-L14), [model/open_vocab_dual_encoder_v1/model.py](src/gene_open_inverse/model/open_vocab_dual_encoder_v1/model.py#L16-L25), [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L12-L48), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L3-L17)

## Repository Layout and Entry Points

The physical layout mirrors the layered logic. The `src/gene_open_inverse/` package holds one directory per stage, `model/` holds shared model components, and the top level separates configuration, a synthetic demo, and integrity tooling from biological code [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L3-L17):

```text
src/gene_open_inverse/
├── candidate_effect_distillation_v1/  CED basis, predictor, fusion, evaluation
├── final_clean_model_v1/              base scorer, selection, locked evaluation
├── four_context_v1/                   K562/RPE1/HepG2/Jurkat data contracts
├── external_baselines_v1/             comparator adapters and reporting
├── open_vocab_generalization_v1/      masking and open-vocabulary analyses
├── revision_v1/                       corrections made after external review
├── measurement_v2_quad/               deterministic quarter assignment
└── model/                             knowledge features and model components

configs/    paper-run configuration      examples/   synthetic end-to-end demo
tools/      integrity and release utilities          paper/      manuscript PDF
```

Six entry points cover the whole architecture — a synthetic end-to-end check (`examples/ced_demo.py`), protocol tests (`pytest -q`), and one module invocation per major stage, from `four_context_v1.build` through `final_clean_model_v1.train` to `candidate_effect_distillation_v1.run` [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L19-L28). Two entry points serve governance rather than science: the training command **refuses to overwrite an existing output directory**, and the locked reference checkpoint `final_clean_epoch_008.pt` has its SHA-256 recorded in both the run configuration and the processed-data manifest [README.md](README.md#L179-L191). The exact verification workflow is covered in [Verifying the Frozen Data Release](4-verifying-the-frozen-data-release).

Sources: [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L1-L32), [README.md](README.md#L179-L214)

## Two Decision Routes, One Evaluation Interface

The architecture explicitly supports two information regimes at decision time, and both converge on the identical downstream interface — a candidate pool, an experimental budget, and outcome-based evaluation [README.md](README.md#L60-L67). This is the conceptual core of the framework: the *decision layer does not care where scores came from*, which is what makes direct retrieval and learned prediction comparable under the same contract. In both routes, the deployment candidate's measured response is never an input, and candidates missing all knowledge modalities receive a frozen exactly-neutral score defined by the protocol rather than a learned one [README.md](README.md#L110-L122).

| Candidate information at decision time | Route | Architectural path |
|---|---|---|
| Measured candidate responses available | Direct response-profile retrieval | Base scorer scores against measured response profiles |
| Candidate responses unavailable | VCDesign-CED predicted-effect scoring | `knowledge → basis-space effect → cosine alignment` pipeline |

Sources: [README.md](README.md#L60-L67), [README.md](README.md#L110-L122)

## The Evaluation Layer: Frozen Metrics and Gates

Evaluation is itself a contract, not a procedure. The evaluation contract pins the budget grid (10/20/50 with BU@20 primary), five metric families with declared roles, the bootstrap design (10,000 replicates clustered on query gene), and — critically — **decision rules**: a minimum worthwhile gain of 0.005, a two-of-three-context majority requirement, and explicit `ADOPT_NEW_METHOD` / `KEEP_INCUMBENT` outcomes [evaluation_contract_v1/contract.py](src/gene_open_inverse/evaluation_contract_v1/contract.py#L1-L32). Anchoring is also structural: K562 is the locked, sealed anchor context evaluated only on its pre-registered metric, while RPE1/HepG2/Jurkat are the primary decision contexts under the `MASKED` regime [evaluation_contract_v1/contract.py](src/gene_open_inverse/evaluation_contract_v1/contract.py#L21-L25). The decision-layer contracts push this one level deeper — `decision_consistent_effect_v1` defines a four-arm experiment where arms share predictors and differ only in one normalization step, so any measured difference is attributable by construction [decision_consistent_effect_v1/contract.py](src/gene_open_inverse/decision_consistent_effect_v1/contract.py#L20-L31).

| Metric family | Role in the contract |
|---|---|
| `BU` | Primary (budget utility at budget B) |
| `MU` | Secondary |
| `HvHit` | Experimental efficiency |
| `PHR` | Validity guardrail |
| `QWR` | Consistency |

Sources: [evaluation_contract_v1/contract.py](src/gene_open_inverse/evaluation_contract_v1/contract.py#L1-L32), [decision_consistent_effect_v1/contract.py](src/gene_open_inverse/decision_consistent_effect_v1/contract.py#L1-L31)

## Governance: The Run Contract That Binds Stages

The glue that makes the layered pipeline reproducible is `configs/paper_run_v1.json` — a run contract that declares the frozen asset paths (response caches, STRING/MAP-KG features, candidate-knowledge freezes), the checkpoint registry with selection rules (e.g., `FINAL_CLEAN_EPOCH_008` selected *"for CLEAN_BASE and CLEAN_EFFECT"*), cached comparator scores, and the SHA-256 of the selected checkpoint [configs/paper_run_v1.json](configs/paper_run_v1.json#L1-L43). Together with the Hugging Face release (`inputs/`, `checkpoints/`, `records/`, `DATA_MANIFEST.json`), this makes the entire architecture byte-verifiable: download the frozen artifacts, run the verifier, and every number downstream is anchored to identified bytes [README.md](README.md#L148-L174). The architecture even preserves its own history — the submitted (`release/`) and corrected versions are kept side by side precisely so the two can be diffed [README.md](README.md#L124-L135), and that revision story is documented in [Post-Review Corrections and Revision History](21-post-review-corrections-and-revision-history).

> [!TIP]
> The `paper_run_v1.json` `rule` fields are decision provenance: each checkpoint records *why* it was selected, so the model registry doubles as an auditable experiment log. When reading any number in the paper, trace it back through this file first.

Sources: [configs/paper_run_v1.json](configs/paper_run_v1.json#L1-L43), [README.md](README.md#L124-L174)

## Where to Go Next

This overview established the structural skeleton: contract-governed modules, a hash-deterministic measurement foundation, a locked base scorer, distillation into predicted effects, and a frozen evaluation contract. The natural next steps follow the data flow:

- Deepen the CED stage: start with [Response Basis via Randomized SVD](7-response-basis-via-randomized-svd), then the [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor) and [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion).
- Understand the base scorer: [Dual-Encoder Capability Model](11-dual-encoder-capability-model) and [Training Pipeline and Locked Checkpoints](12-training-pipeline-and-locked-checkpoints).
- Ground the data layer: [Four-Context Data Packs](13-four-context-data-packs) and [STRING and MAP-KG Knowledge Features](14-string-and-map-kg-knowledge-features).
- Study the governance pattern itself: [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern), [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls), and [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-contracts).
- For the problem being solved before the code that solves it, read [Problem Formulation: Finite-Budget Intervention Design](5-problem-formulation-finite-budget-intervention-design).
