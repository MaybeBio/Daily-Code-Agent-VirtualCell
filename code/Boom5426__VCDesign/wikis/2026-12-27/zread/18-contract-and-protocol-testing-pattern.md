

This page documents the repository's central engineering discipline: **every computational module ships as a two-file pair** — a `contract.py` that freezes experimental decisions *as code before any number exists*, and a `test_protocol.py` whose tests each name a specific failure that would otherwise masquerade as a valid result. The pattern appears in 14 contract modules and 11 protocol test suites across `src/gene_open_inverse/`, extends upward into artifact verifiers, synthetic end-to-end self-tests, and a SHA-256 release manifest gate, and is executed as part of the standard reproduction command `python3 -m pytest -q`. Understanding this pattern is a prerequisite for reading any module in the repository, because the contracts define not just schemas but *what is legal* — which data may flow where — and the protocol tests enforce those legality statements mechanically.

Sources: [candidate_effect_distillation_v1/test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L1), [four_context_v1/test_protocol.py](src/gene_open_inverse/four_context_v1/test_protocol.py#L1-L7), [REPRODUCE.md](REPRODUCE.md#L19-L24)

## The Two-File Pair: Contract as Pre-Registration, Test as Failure-Mode Documentation

The contract module is not a schema validator; it is **pre-registration rendered as Python**. The repository-wide evaluation contract declares a version identifier, a freeze date, and every decision that downstream analyses depend on — budgets, the primary metric, statistic choice, bootstrap seed and replicate count, clustering unit, decision regime, and adoption thresholds — before any analysis runs:

```python
VERSION = "VCDESIGN_EVALUATION_CONTRACT_V1"
FROZEN = "2026-09-18"
BUDGETS = (10, 20, 50)
PRIMARY_BUDGET = 20
BOOTSTRAP_REPLICATES = 10000
BOOTSTRAP_SEED = 20260916
DECISION_REGIME = "MASKED"
```

Module-level contracts follow the same discipline but add a **legality section** in the docstring. The candidate-effect-distillation contract opens with "Frozen before the first number," then states precisely which reads are permitted: training may use `G_fit` static knowledge with `G_fit` measured responses; inference may read only static knowledge; a `G_select` candidate's own measured response grades but never feeds the model; `G_check` is sealed. It also names what is *barred* and why — TEXT-derived features are excluded under `GENE_INFORMATION_POLICY_v1`, with the policy identifier and reaffirmation date recorded as a constant (`TEXT_EXCLUSION_REASON`). Hyperparameters are frozen with their selection protocol: the ridge penalty grid and fold seed are declared constants, and the penalty is chosen by held-out mean cosine — not squared error — because the deployment use is a direction comparison; the file says so explicitly so the choice cannot be silently re-litigated.

Sources: [evaluation_contract_v1/contract.py](src/gene_open_inverse/evaluation_contract_v1/contract.py#L4-L31), [candidate_effect_distillation_v1/contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L1-L37), [candidate_effect_distillation_v1/contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L51-L68)

The protocol test suite is the enforcement half, and its defining convention appears in each file's module docstring: **"Each names a failure that would otherwise look like a valid gain."** Tests are numbered (`test_01`…`test_NN`) with names that read as refuted hypotheses — `test_05_out_of_fold_predictions_are_not_in_sample`, `test_09_cross_validation_never_scores_a_fold_with_its_own_predictor` — and many carry a docstring stating the exact invalid conclusion the defect would produce, e.g. "An in-sample effect would make beta be chosen for a model that does not exist." The suite for the four-context programme (979 lines) opens the same way: "a split that is not a refinement, a weighted solver that quietly disagrees with the frozen one, a self-exclusion that deletes the wrong candidate, a stratum whose two halves overlap, a fusion that reorders a row it should not." The docstrings make the test files *auditable*: a reviewer can read the enumerated failure modes and check that each is genuinely covered.

Sources: [candidate_effect_distillation_v1/test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L73-L74), [candidate_effect_distillation_v1/test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L139-L150), [four_context_v1/test_protocol.py](src/gene_open_inverse/four_context_v1/test_protocol.py#L1-L7)

## A Taxonomy of Protocol Assertions

Examining the suites across modules, five recurring assertion classes emerge, each targeting a defect class that produces *plausible-looking numbers* rather than exceptions:

| Assertion class | Representative test | What the silent defect would look like |
|---|---|---|
| **Leakage guards** | `test_09_cross_validation_never_scores_a_fold_with_its_own_predictor`; out-of-fold vs. in-sample cosine comparison | Beta chosen for a model that does not exist; optimistic scores read as method gains |
| **Structural invariants** | Orthonormal basis Gram ≈ `I`, idempotent projection, folds partition exactly | Subtle basis drift corrupting every downstream cosine |
| **Degenerate-input semantics** | All-missing candidates score *exactly* zero and are mutually indistinguishable per query | A shared learnable token ranking 92 information-free genes at the top |
| **Regression anchors against frozen references** | `test_03_weighted_ridge_reduces_to_the_frozen_path_at_equal_weights` within float64 tolerance | A "refactored" solver quietly reordering results |
| **Refusal paths** | `pytest.raises(ValueError/KeyError)`; pools too small for the declared rank must fail | A fixture silently scored with an ill-fitted predictor |

Two tests deserve special attention as exemplars of the pattern's depth. First, `test_05` in the distillation suite asserts `optimistic > honest`: it verifies that in-sample reconstructions are *measurably more optimistic* than held-out ones, confirming the out-of-fold protocol is discriminating something real rather than merely running. Second, `test_02` in the four-context suite functions as a **deliberate-contract-change detector**: it asserts that only the anchor context has differing train/query rules, with a comment stating "If a future edit reintroduced a split for the other three, this asserts it was a deliberate contract change" — turning the test suite into the enforcement mechanism for the freeze itself. Edge-case handling is equally explicit: the self-exclusion test checks that `excluded_index=-1` (query absent) never deletes the last candidate, because a regression there would make "the highest-utility candidate silently vanish from every ordering."

Sources: [candidate_effect_distillation_v1/test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L40-L48), [candidate_effect_distillation_v1/test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L83-L93), [four_context_v1/test_protocol.py](src/gene_open_inverse/four_context_v1/test_protocol.py#L36-L43), [four_context_v1/test_protocol.py](src/gene_open_inverse/four_context_v1/test_protocol.py#L46-L59), [four_context_v1/test_protocol.py](src/gene_open_inverse/four_context_v1/test_protocol.py#L70-L82)

## The Verification Stack: Five Layers from Unit Invariant to Frozen Release

The contract-test pair is the innermost layer of a five-layer verification stack, each layer catching defects the previous layer cannot see:

```mermaid
flowchart TD
    L1["Layer 1 — Data-free invariant tests<br/>model/*/test_protocol.py<br/>(e.g. ridge path vs. closed form)"] --> L2
    L2["Layer 2 — Protocol suites<br/>*/test_protocol.py<br/>fixture-based failure-mode guards"] --> L3
    L3["Layer 3 — Synthetic self-tests<br/>selftest_phases.py<br/>end-to-end with planted answers"] --> L4
    L4["Layer 4 — Artifact verifiers<br/>verify_build.py, verify_masking.py,<br/>verify.py per module"] --> L5
    L5["Layer 5 — Release manifest gate<br/>tools/verify_processed_data.py<br/>schema + SHA-256 over all files"]

    C["contract.py (frozen constants + legality)"] -.enforced by.-> L1
    C -.enforced by.-> L2
    C -.enforced by.-> L3
```

The model layer demonstrates the purest form — **data-free invariant tests**. `candidate_knowledge_v1/test_protocol.py` verifies the ridge solver against the augmented closed form via `np.linalg.solve` to 1e-11, checks that the metric excludes the diagonal and breaks ties pessimistically toward lower relevance, and proves the donor-shuffle derangement draws only from fit donors — all on synthetic arrays with no dataset dependency, so they run in milliseconds anywhere.

Sources: [model/candidate_knowledge_v1/test_protocol.py](src/gene_open_inverse/model/candidate_knowledge_v1/test_protocol.py#L1-L15), [REPRODUCE.md](REPRODUCE.md#L13-L14)

At the release boundary, `tools/verify_processed_data.py` enforces the data contract that every downstream number inherits. It first gates the schema — a manifest whose `schema` field is not `VCDESIGN_PROCESSED_DATA_V1` is rejected outright — then applies per-file checks that are hardened against both corruption and tampering: size comparison, streaming SHA-256 digest (16 MB blocks), and explicit refusal of absolute paths, `..` traversal, symlinks, and duplicate manifest entries. Failures are accumulated and reported individually (`FAIL <reason>`) rather than raised early, so a single run surfaces every mismatch in the snapshot. This tool is the first command in the reproduction guide, meaning the frozen-data contract is verified *before* any code executes; correspondingly, the frozen checkpoint identity is double-anchored — its SHA-256 is recorded in both `configs/paper_run_v1.json` and the manifest itself.

Sources: [tools/verify_processed_data.py](tools/verify_processed_data.py#L26-L38), [tools/verify_processed_data.py](tools/verify_processed_data.py#L40-L48), [REPRODUCE.md](REPRODUCE.md#L36-L39)

> [!TIP]
> The manifest verifier's exit path returns `bool(failures)` as the process exit code, so `tools/verify_processed_data.py --root .` is directly composable into CI or shell pipelines — a failing file list fails the command without any wrapper logic.

## Synthetic Self-Tests with Planted Answers

The third layer solves a problem pytest fixtures cannot: long pipeline phases that are only reachable once every real context is built would otherwise execute for the first time on production data, where "a shape or key error costs hours and looks like a result that failed to appear." `four_context_v1/selftest_phases.py` constructs four synthetic `ContextPack`s sharing a candidate vocabulary with a **planted static-knowledge-to-effect map of known direction**: one candidate axis carries the planted map so the method under test *must* beat a random ranker, and a context residual is planted with a known variance share so the residual measurement must recover approximately that share. The docstring states the epistemic boundary precisely: "This asserts nothing about biology… It is not part of the result record" — the self-test validates mechanical executability and direction-correctness, and deliberately makes no scientific claim.

Sources: [four_context_v1/selftest_phases.py](src/gene_open_inverse/four_context_v1/selftest_phases.py#L1-L13), [four_context_v1/selftest_phases.py](src/gene_open_inverse/four_context_v1/selftest_phases.py#L36-L47)

A notable implementation variant appears in `open_vocab_generalization_v1/test_protocol.py`, whose module docstring enumerates the mission-specific defect classes — "a masked candidate whose rows survive in one of the three training contexts, a leverage that silently drops its null-space term and so declares every candidate well supported, a matched comparison whose two pools end up different sizes" — and implements a **dual-mode check harness**: each assertion routes through a `check()` helper appending to a `RESULTS` list and raising `CheckFailed`, so the same file runs under pytest *and* as a standalone script that reports the full pass/fail table. This design matters when verification must happen on a compute host without pytest installed, or when a phase-wise report of all failures is more useful than fail-fast.

Sources: [open_vocab_generalization_v1/test_protocol.py](src/gene_open_inverse/open_vocab_generalization_v1/test_protocol.py#L1-L10), [open_vocab_generalization_v1/test_protocol.py](src/gene_open_inverse/open_vocab_generalization_v1/test_protocol.py#L30-L40)

## Contracts That Compute: Evidence Specifications as Code

One further expression of the pattern blurs the line between contract and executable spec: `evidence_v1/contract.py` does not merely declare constants but **generates the full experiment matrix programmatically**. Its `specs(held)` function enumerates every subset of the three training contexts (natural and row-count-matched), the modality ablations, and the companion ranks, each tagged with its experiment family — with the constraint that every spec is the frozen A1 recipe with *exactly one* input changed. This is the ablation design enforced structurally: a reviewer can verify isolation-of-variables by reading the generator rather than by auditing a hand-written configuration list, and the generated names (`full@matched`, `STRING_only`, `rank128`) become self-documenting artifact keys. The same philosophy governs inherited parameters: the four-context contract records `INHERITED_FROM = "the frozen K562 lock"` and mandates that Phase 2 of the protocol reproduce the measurement contract rather than redesign it — provenance of every inherited constant is a first-class contract entry.

Sources: [evidence_v1/contract.py](src/gene_open_inverse/evidence_v1/contract.py#L1-L19), [evidence_v1/contract.py](src/gene_open_inverse/evidence_v1/contract.py#L19-L37), [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L67-L74)

## Pattern Assessment: Strengths and Trade-offs

| Dimension | Behavior in VCDesign | Trade-off accepted |
|---|---|---|
| Mutation resistance | A contract edit that changes behavior is caught by a numbered protocol test, often by name | Tests must be written *for each defect class*, not just each function |
| Auditability | Docstrings enumerate failure modes; a reviewer reads prose, then verifies coverage | Docstrings can drift if tests are added without updating the enumeration |
| Reproducibility | Seeds, grids, freeze dates, and policy identifiers live in importable modules | Hyperparameters cannot be tuned post hoc without a visible contract diff |
| Cost | Self-tests and fixture suites run CPU-only and data-free | Long phases need separate synthetic plumbing (`selftest_phases.py`) |
| Scope boundary | Biology claims are never asserted by tests — only mechanics and direction | Scientific validity rests on the contract's pre-registration, not on test green-ness |

The pattern's deepest property is the **division of epistemic labor**: contracts freeze decisions before numbers exist, protocol tests guard mechanical validity, and the suite explicitly refuses to certify biology ("asserts nothing about biology"). The `final_clean_model_v1` suite shows how this division reaches the model architecture itself — `test_01_the_clean_model_has_no_learnable_unknown_token` asserts the absence of a shared unknown token, with a docstring citing the incumbent defect it prevents ("The incumbent's shared token put 92 information-free genes at the top of every prior") — so even a representation-learning design choice is pinned by a test whose failure means a specific, named, historically-real defect has returned.

Sources: [four_context_v1/selftest_phases.py](src/gene_open_inverse/four_context_v1/selftest_phases.py#L12-L13), [final_clean_model_v1/test_protocol.py](src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L1-L21)

> [!TIP]
> When extending any module here, read its `contract.py` docstring first: the "What is legal" section defines the input/output legality you must preserve, and the numbered protocol tests tell you exactly which silent failure your change risks introducing.

## Where This Pattern Meets the Rest of the System

The protocol tests are the *mechanical implementation* of the evaluation firewalls described conceptually elsewhere in this catalog: the leakage guards (out-of-fold effect construction, fold-local predictor selection, donor-shuffle restrictions) enforce the firewall you will read about in [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls), and the release-manifest gate plus `pytest -q` step belong to the workflow detailed in [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-contracts). For the user-facing walkthrough of the Layer-5 manifest verification, see [Verifying the Frozen Data Release](4-verifying-the-frozen-data-release); for how the frozen contracts feed the metric definitions they govern, see [Budget Utility Metrics (BU@B)](15-budget-utility-metrics-buatb). The evaluation contract's `BUDGETS`, `PRIMARY`, and bootstrap settings referenced throughout this page are defined in full in the contract file itself, and their interpretation is covered on the metrics page.
