

This page documents how `scfm-benchscope` verifies its agentic governance pipeline with tests: the golden-path **dual-gate pipeline** test, the **adversarial gate** suite that red-teams every enforcement point, the shared fixtures and test doubles that make deterministic verification possible without GPUs or network access, and the CI-level bundle validator that extends these guarantees beyond unit tests. Whereas the governance concepts themselves are covered in [Discovery Agent and Model Catalog](19-discovery-agent-and-model-catalog) through [Scientific Review Gate](23-scientific-review-gate), this page focuses on the executable proof that those gates actually hold.

## Why Adversarial Tests Exist Here

The repository's governance layer trusts two human decisions — a pre-run approval and a post-run scientific review — and deliberately refuses to trust everything an AI planner or an executor produces in between. The adversarial test suite exists to prove that this distrust is enforced in code, not just in documentation: as its module docstring states, it must "prove unapproved, mutated, over-budget, and unreviewed paths cannot pass." Each test constructs a realistic pipeline state (a prepared approval bundle, a granted execution approval, a completed run) and then injects exactly one hostile mutation — a missing approval file, a swapped fingerprint, a mutated integration file, a reordered manifest — asserting that the pipeline raises a typed error rather than proceeding.

Sources: [test_adversarial_gates.py](tests/test_adversarial_gates.py#L1-L26)

This design means the tests are not checking metrics or outputs; they are checking **invariants of the authorization chain**: fingerprint equality between approval and manifest, checksum equality between bundle contents and recorded hashes, budget ceilings on compute cost, and review-status requirements on publication. The invariant style makes the suite a living specification of the security model — if someone weakens an enforcement point in `src/scfm_cancer_eval/onboarding/`, a specific named test fails.

Sources: [executor.py](src/scfm_cancer_eval/onboarding/executor.py#L220-L238), [review.py](src/scfm_cancer_eval/onboarding/review.py#L50-L87)

## Test Suite Layout and How to Run It

The `tests/` directory contains 20 test modules that mirror the package's subsystems: contract validation (`test_planning_contracts.py`, `test_model_candidate.py`, `test_results_contract.py`), governance stages (`test_ai_planner.py`, `test_approval.py`, `test_review.py`, `test_executor.py`), integration seams (`test_integration.py`, `test_api.py`, `test_config_merge.py`), and reporting (`test_reporting_html.py`, `test_reporting_exports.py`, `test_reporting_discovery.py`, `test_reporting_cli.py`, `test_collect_metrics_cli.py`). Two modules — `test_dual_gate_pipeline.py` and `test_adversarial_gates.py` — sit above all of them, driving entire lifecycle scenarios end-to-end.

| Group | Modules | What they pin down |
|---|---|---|
| Golden path | `test_dual_gate_pipeline.py` | Full lifecycle from AI proposal to accepted, published report |
| Red team | `test_adversarial_gates.py` | Every rejection path in the authorization chain |
| Stage-level | `test_ai_planner.py`, `test_approval.py`, `test_review.py`, `test_executor.py` | Per-stage contracts and CLI behavior |
| Contracts | `test_planning_contracts.py`, `test_model_candidate.py`, `test_results_contract.py` | Schema/fingerprint validation for planning and results artifacts |
| Harness & reporting | `test_reporting_*.py`, `test_collect_metrics_cli.py`, `test_api.py`, `test_integration.py`, `test_config_merge.py`, `test_distribution.py` | Evaluation engine, config merge, HTML/JSON export |

Sources: [pixi.toml](pixi.toml#L32-L45)

Tests are plain `unittest` cases — no pytest dependency — and run via a Pixi task: `pixi run test` executes `python -m unittest discover -s tests -p 'test_*.py' -v` in the default environment. Because the suite runs on synthetic candidates and fake hosts (details below), it needs no model weights, no GPU, and no network, which keeps it suitable for every commit in CI.

Sources: [pixi.toml](pixi.toml#L32-L45), [pyproject.toml](pyproject.toml#L28-L49)

## The Golden Path: Dual-Gate Pipeline Test

`DualGatePipelineTests.test_synthetic_model_passes_both_human_gates` is the single most valuable read for understanding the governance flow: it walks one synthetic candidate (`examples/models/candidates/scgpt.json`) through planning, both human gates, bounded execution, and publication — asserting a security property at every stage. The test is structured in four numbered stages that map one-to-one onto the CLI commands documented in [Pre-Run Approval Bundles](22-pre-run-approval-bundles).

Sources: [test_dual_gate_pipeline.py](tests/test_dual_gate_pipeline.py#L30-L44), [test_approval.py](tests/test_approval.py#L25-L28)

```mermaid
flowchart TD
    C["Model candidate JSON<br/>(scgpt.json)"] --> P["1) plan_candidate<br/>AI emits proposal only"]
    P -->|"asserts: no pixi.lock<br/>no execution-manifest.json"| S["model-spec.json<br/>+ integration-plan.json"]
    S --> G1{{"Human Gate 1:<br/>pre-run approval PR"}}
    G1 --> B["prepare_approval_bundle<br/>deterministic lock materialization"]
    B --> V["verify_approval_bundle<br/>checksums + file set"]
    V --> A["write_execution_approval<br/>manifest fingerprint signed off"]
    A --> E["execute_approved_bundle<br/>(FakeHost, bounded retries)"]
    E -->|"status = completed_unreviewed"| D["draft discovery sees run,<br/>accepted_only report FAILS"]
    D --> G2{{"Human Gate 2:<br/>scientific review"}}
    G2 -->|"record_review(decision=accepted)"| R["create_report_bundle<br/>accepted_only=True succeeds"]
```

In **stage 1**, `plan_candidate` is invoked with a `FakeProvider` serving a ready proposal, and the test immediately asserts the two negative properties that stage 4 of the adversarial suite attacks directly: the planning workspace must *not* contain `pixi.lock` or `execution-manifest.json`. The AI may propose code and configuration, but never the executable or lockable artifacts. It also verifies fingerprint linkage: the model spec embeds the candidate's fingerprint, and the integration plan embeds the model spec's fingerprint, forming an unbroken hash chain.

Sources: [test_dual_gate_pipeline.py](tests/test_dual_gate_pipeline.py#L36-L61)

In **stage 2**, `prepare_approval_bundle` materializes the bundle deterministically — using `FakeLockMaterializer` so no real `pixi lock` runs — and `verify_approval_bundle` confirms both `pixi.lock` and `execution-manifest.json` now exist *inside the bundle*. A human approval record is then written via `build_execution_approval`/`write_execution_approval`, binding an identity (`ci-reviewer`), a method (`github_pr`), a PR URL, and a merge commit to the exact manifest fingerprint.

Sources: [test_dual_gate_pipeline.py](tests/test_dual_gate_pipeline.py#L63-L92)

In **stage 3**, `execute_approved_bundle` runs against a `FakeHost` (no GPU, no SSH) and yields the deliberately named status `completed_unreviewed`. The test then checks that reporting respects this: `discover_results` sees exactly one valid run with `review_status == "completed_unreviewed"`, and `create_report_bundle(..., accepted_only=True)` raises `ValueError: "No accepted"` — publication is impossible before the second gate.

Sources: [test_dual_gate_pipeline.py](tests/test_dual_gate_pipeline.py#L94-L120)

In **stage 4**, `record_review` binds a human acceptance decision (identity, rationale, decision id) to the run, and only then does `create_report_bundle` with `accepted_only=True` succeed, producing HTML and comparison JSON whose contents include the `accepted` and `review-filter` markers.

Sources: [test_dual_gate_pipeline.py](tests/test_dual_gate_pipeline.py#L122-L156)

## The Adversarial Matrix: Twelve Attacks, Twelve Rejections

`AdversarialGateTests` is organized as a matrix of hostile mutations, each targeting a distinct enforcement point. The table below maps every test to the gate it attacks, the mutation applied, and the typed error that must result.

| Test | Attack vector | Expected rejection |
|---|---|---|
| `test_unapproved_bundle_cannot_execute` | Execute bundle with a non-existent approval file | Any exception from `execute_approved_bundle` |
| `test_fingerprint_mismatch_cannot_execute` | Grant approval for a *different* bundle's fingerprint | `ExecutionError` matching `fingerprint` |
| `test_planner_cannot_emit_lockfile_or_execution_manifest` | AI proposal invents `pixi.lock` / `execution-manifest.json` | `PlannerError`: "outside the allowed workspace paths" |
| `test_approval_rejects_proposal_that_already_contains_lockfile` | Hand-edited plan ships an AI-generated lockfile | `ApprovalError`: "must not contain an AI-generated pixi.lock" |
| `test_mutable_repository_revision_is_rejected` | Model spec pins repo to branch `main` instead of a commit SHA | `ContractValidationError` |
| `test_invented_secret_names_must_use_env_syntax` | Secret name `openai-api-key` instead of `${VAR}` syntax | `ContractValidationError`: "environment variable syntax" |
| `test_over_budget_manifest_cannot_be_approved` | `max_budget_usd=0.01` below worst-case cost | `ApprovalError`: "worst-case approved cost" |
| `test_altered_bundle_cannot_execute_after_grant` | Mutate `integrations/example_cell_model.py` after approval | `ApprovalError`: "checksum changed" |
| `test_executor_does_not_exceed_approved_retry_budget` | `max_attempts=2`, evaluate step always fails | `ExecutionError`: "failed after 2", exactly 2 evaluate calls |
| `test_unreviewed_and_rejected_runs_cannot_publish` | Publish `accepted_only` before review / after rejection | `ValueError`: "No accepted" |
| `test_verify_rejects_extra_unreviewed_files` | Drop `sneaky.sh` into an approved bundle | `ApprovalError`: "unexpected file set" |
| `test_execution_manifest_rejects_reordered_steps` | Reverse the manifest's `steps` list | `ContractValidationError`: "approved execution order" |

Sources: [test_adversarial_gates.py](tests/test_adversarial_gates.py#L47-L147)

Three properties of this matrix deserve emphasis. First, the attacks are **layered**: some are caught at planning time (workspace path allowlist), some at approval time (lockfile provenance, budget arithmetic), some at contract-parse time (mutable revisions, secret syntax, step order), and some only at execution or publication time (fingerprint match, checksum drift, review status). Second, several tests operate on **real example artifacts** from `examples/models/planning/` (e.g., mutating `execution-manifest.json` and `model-spec.json` payloads read from disk), so the parser-level validations are exercised against the same JSON shapes operators actually produce. Third, the retry-budget test goes beyond error messages and counts the actual `scfm-eval run` invocations recorded by the fake host — verifying the executor stops at the approved attempt limit rather than merely reporting failure.

Sources: [test_adversarial_gates.py](tests/test_adversarial_gates.py#L44-L45), [test_adversarial_gates.py](tests/test_adversarial_gates.py#L149-L184)

> [!TIP]
> The checksum-drift test (`test_altered_bundle_cannot_execute_after_grant`) mutates the integration file *after* the human approval was granted, proving the executor re-runs `verify_approval_bundle` at execution time rather than trusting the earlier verification. This is the test that makes "approval is a snapshot, not a standing permission" true in practice.

## Enforcement Architecture Behind the Gates

Each adversarial test corresponds to a concrete check in `src/scfm_cancer_eval/onboarding/`. Understanding where each check lives explains why the mutations are caught at different lifecycle moments — and why bypassing any single module is insufficient to defeat the chain.

```mermaid
flowchart LR
    subgraph planning["ai_planner.py"]
        PW["Workspace path allowlist<br/→ PlannerError"]
    end
    subgraph contracts["planning.py / model_spec.py / execution_manifest.py"]
        CV["Schema + fingerprint + step-order +<br/>secret-syntax validation<br/→ ContractValidationError"]
    end
    subgraph approval["approval.py"]
        PA["prepare_approval_bundle:<br/>lockfile provenance + budget<br/→ ApprovalError"]
        VA["verify_approval_bundle:<br/>file set + checksums<br/→ ApprovalError"]
    end
    subgraph executor["executor.py"]
        MA["_require_matching_approval:<br/>status + fingerprint<br/→ ExecutionError"]
        BU["Per-attempt cost ceiling<br/>+ max_attempts loop"]
    end
    subgraph review["review.py"]
        RV["record_review:<br/>one decision, only<br/>completed_unreviewed runs"]
    end
    PB["reporting.create_report_bundle<br/accepted_only=True"] -->|"rejects 'No accepted'"| RV
    PW --> CV --> PA --> VA --> MA --> BU --> RV
```

The executor's pre-flight (`_require_matching_approval`) enforces three conditions before any command runs: the approval record's `status` must be `approved`, its `manifest_fingerprint` must equal the bundle manifest's fingerprint, and the bundle's `approval-request.json` must still read `pending_human_review` — the request artifact itself must never be overwritten to fake a decision; the grant lives in a separate execution-approval record. During execution, a budget guard recomputes `elapsed_hours × hourly_rate × gpu_count` before each attempt and aborts if it would exceed `max_budget_usd`; the attempt loop honors `max_attempts` and only retries steps listed in `retryable_steps`.

Sources: [executor.py](src/scfm_cancer_eval/onboarding/executor.py#L83-L110), [executor.py](src/scfm_cancer_eval/onboarding/executor.py#L124-L136), [executor.py](src/scfm_cancer_eval/onboarding/executor.py#L220-L238)

Even on success, the executor's terminal status is `completed_unreviewed` — the naming itself encodes the invariant that execution success is not publication permission. The publication gate lives downstream: `record_review` refuses runs whose execution record is not `completed_unreviewed`, refuses a second review of the same run (`review-decision.json` is write-once), and refuses `include_in_reports` or `promote_baseline` flags on non-accepted decisions. `create_report_bundle(accepted_only=True)` then filters on this review status, which is exactly the behavior the "No accepted" assertions in both pipeline tests pin down.

Sources: [executor.py](src/scfm_cancer_eval/onboarding/executor.py#L151-L153), [review.py](src/scfm_cancer_eval/onboarding/review.py#L50-L106), [test_dual_gate_pipeline.py](tests/test_dual_gate_pipeline.py#L109-L120)

| Gate | Enforcement module | Error type | Caught at |
|---|---|---|---|
| Planner sandbox | `ai_planner.plan_candidate` | `PlannerError` | Proposal generation |
| Contract parsing | `planning` / `model_spec` / `execution_manifest` validators | `ContractValidationError` | Artifact load time |
| Bundle provenance | `approval.prepare_approval_bundle` | `ApprovalError` | Bundle creation |
| Bundle integrity | `approval.verify_approval_bundle` | `ApprovalError` | Verify + re-verify at execution |
| Execution pre-flight | `executor.execute_approved_bundle` | `ExecutionError` | Immediately before run |
| Budget/retry bounds | `executor` attempt loop | `ExecutionError` | Before each attempt |
| Review binding | `review.record_review` | `ReviewError` | Post-run decision |
| Publication | `reporting.create_report_bundle` | `ValueError` | Report creation |

Sources: [onboarding/__init__.py](src/scfm_cancer_eval/onboarding/__init__.py#L1-L86)

## Test Doubles and Shared Fixtures

The suite achieves end-to-end realism without infrastructure through three coordinated test doubles. `FakeHost` (imported from the onboarding package alongside `LocalHost` and `SshHost`) records every command it receives and can be scripted to fail steps matching a prefix — the retry-budget test uses `FakeHost(fail_step_prefix="scfm-eval")` to force the evaluate step to fail deterministically. `FakeProvider` (defined in `test_ai_planner.py`) serves canned planner proposals, replacing the LLM. `FakeLockMaterializer` satisfies the `LockMaterializer` protocol — whose production implementation `PixiLockMaterializer` shells out to `pixi lock --no-install` — by writing a stub lockfile, while still asserting that `pixi.toml` was copied before locking.

Sources: [test_adversarial_gates.py](tests/test_adversarial_gates.py#L28-L41), [test_approval.py](tests/test_approval.py#L102-L109), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L45-L72)

| Double | Replaces | Scripting capability |
|---|---|---|
| `FakeHost` | Local/SSH job host | Fails steps by prefix; records `(step, command)` history for assertion |
| `FakeProvider` | LLM planner provider | Serves a fixed `proposal.json` payload, including hostile ones |
| `FakeLockMaterializer` | `pixi lock` subprocess | Writes deterministic lockfile; checks copy ordering |
| `_planning_workspace` | A real planning session | Builds `model-spec.json`, `integration-plan.json` with real SHA-256 hashes of generated files |

Sources: [test_ai_planner.py](tests/test_ai_planner.py#L35), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L50-L72)

`tests/pipeline_fixtures.py` composes these doubles into four reusable scenario builders: `prepare_bundle` (create an approval bundle with option overrides, e.g. `max_budget_usd=0.01` or `max_attempts=2`), `grant_bundle` (verify + write a realistic execution approval with identity, PR URL, and merge commit), `complete_unreviewed_run` (bundle → grant → execute → write a schema-valid `results.json` envelope), and `accept_run` (record an accepted scientific decision). The `results_payload` builder emits a minimal but schema-valid `scfm_eval.results` v1.1.0 envelope — the same contract documented in [Results Schema and Provenance](14-results-schema-and-provenance) — so review hashing and reporting operate on realistic data.

Sources: [pipeline_fixtures.py](tests/pipeline_fixtures.py#L31-L75), [pipeline_fixtures.py](tests/pipeline_fixtures.py#L95-L125)

A subtle but important fixture detail: `_planning_workspace` in `test_approval.py` computes real SHA-256 hashes for every generated file it writes, so the approval stage's `_verify_generated_files` check exercises genuine cryptographic comparison — not a mocked shortcut. This is what allows the "checksum changed" adversarial test to detect a single-character mutation of the integration file with confidence.

Sources: [test_approval.py](tests/test_approval.py#L39-L99), [test_adversarial_gates.py](tests/test_adversarial_gates.py#L149-L164)

> [!TIP]
> When extending the governance pipeline, add the adversarial counterpart first: for every new enforcement point in `src/scfm_cancer_eval/onboarding/`, write a test in `test_adversarial_gates.py` that constructs a valid state via `pipeline_fixtures` and injects exactly one mutation. The existing suite's uniform pattern — realistic fixture, single mutation, typed error assertion — is the template.

## CI Enforcement: Beyond Unit Tests

The same invariants are re-enforced outside the test suite by `scripts/validate_approval_bundles.py`, which operates directly on the repository's approval directories (and is imported by `test_approval.py`, so its logic is itself under test). Its `validate()` function applies four CI-grade rules: every `approval-request.json` directory must be paired with an `execution-manifest.json`; against a git base revision, only `A` (added) status is accepted for bundle paths — **approved bundles are immutable**, and edits must go into a new bundle; each pull request may add exactly one bundle; and manifest fingerprints must be globally unique, rejecting duplicate re-approvals.

Sources: [validate_approval_bundles.py](scripts/validate_approval_bundles.py#L1-L53), [test_approval.py](tests/test_approval.py#L12)

For every discovered bundle directory, the script calls the same `verify_approval_bundle` used by the executor — meaning CI performs the full checksum and file-set verification independently of any human reviewer, and a bundle that passes CI cannot later be silently altered without the drift being detectable. This closes the loop: the unit tests prove the *mechanisms* reject mutations, and the validator proves the *committed artifacts* remain unmutated over time.

Sources: [validate_approval_bundles.py](scripts/validate_approval_bundles.py#L73-L83)

## Where to Go Next

To understand *why* these gates exist and how to operate the underlying workflows, read the governance chain in order: [Model Candidate Evidence Files](20-model-candidate-evidence-files), [AI Integration Planner](21-ai-integration-planner), [Pre-Run Approval Bundles](22-pre-run-approval-bundles), and [Scientific Review Gate](23-scientific-review-gate). For the contracts that the contract-validation tests exercise (`ModelSpec`, `IntegrationPlan`, `ExecutionManifest` fingerprint chaining), see [Results Schema and Provenance](14-results-schema-and-provenance); for the `scfm-eval run` command that the executor invokes in its retry budget test, see [Experiment Runner Pipeline](7-experiment-runner-pipeline).