

A ready integration plan produced by the AI planner is still a draft — nothing has been installed, no weights downloaded, no GPU-hour spent. The approval bundle is the artifact that converts that draft into a **deterministic, budget-bounded, human-mergeable unit of execution intent**: a directory containing the full planning chain, a Pixi-resolved lockfile, and an execution manifest that a person approves by merging a pull request. This page covers the bundle format, the `prepare`/`verify`/`grant` lifecycle, the manifest contract's invariants, and the CI rules that make approval immutable.

Sources: [pre-run-approval.md](docs/integration/pre-run-approval.md#L1-L6), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L99-L102)

## Role in the Governance Chain

The approval bundle sits at the exact boundary between machine-generated planning artifacts and human authority. Every document upstream of it is a proposal with a SHA-256 fingerprint; the bundle freezes those fingerprints into an `execution-manifest.json`, and the merged pull request approves that one fingerprint — nothing more. The executor later refuses to run unless the on-disk bundle still reproduces the approved fingerprint exactly.

```mermaid
flowchart LR
    C[candidate.json<br/>evidence] --> MS[model-spec.json<br/>fingerprint A]
    MS --> IP[integration-plan.json<br/>fingerprint B]
    IP -->|pixi lock --no-install| PL[pixi.lock]
    IP --> EM[execution-manifest.json<br/>fingerprint D]
    PL --> EM
    EM --> AR[approval-request.json<br/>pending_human_review]
    AR -->|human merges PR| GA[execution-approval grant<br/>bound to fingerprint D]
    GA --> EX[executor: run steps D]
```

The `approval-request.json` deliberately stays in status `pending_human_review` inside the bundle; the merge decision is recorded in a *separate* grant contract. This split keeps the reviewed artifact immutable while approval state lives in a file that only humans create.

Sources: [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L488-L520), [execution_approval.py](src/scfm_cancer_eval/onboarding/execution_approval.py#L1-L2), [executor.py](src/scfm_cancer_eval/onboarding/executor.py#L220-L238)

## Anatomy of a Bundle

Verification enforces a **closed file set**: the bundle must contain exactly the control files, the lockfile, and the generated files declared by the integration plan — no extras, no missing entries, no symlinks anywhere in the tree. An attacker cannot smuggle an additional module or swap a file without failing `_verify_bundle_file_set`'s set equality check.

| File | Origin | Purpose |
|---|---|---|
| `candidate.json` | Copied from candidate evidence | Anchors the chain start |
| `model-spec.json` | Planner workspace | Model contract with candidate fingerprint |
| `proposed-integration-plan.json` | Planner workspace | Plan as proposed, before locking |
| `integration-plan.json` | Derived | Plan with `pixi.lock` hash folded into `generated_files` |
| `pixi.lock` | `pixi lock --no-install` | Deterministically resolved environment |
| `execution-manifest.json` | Derived from spec + finalized plan | Bounded execution input |
| `approval-request.json` | Derived | Human review record with planner-evidence hashes |
| `proposal.json`, `planning-status.json` | Planner workspace | AI planner evidence, hashed into the request |
| *(plan-declared generated files)* | Planner workspace, checksummed | Adapter, `pixi.toml`, experiment YAML |

The proposal link validation also rejects two structural cheats up front: a plan with **unresolved fields**, and any plan that already contains an *AI-generated* `pixi.lock` — the lockfile must be produced by Pixi itself during `prepare`.

Sources: [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L326-L350), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L247-L274), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L313-L323)

## Preparing a Bundle (`scfm-eval approval prepare`)

`prepare` takes three inputs — the validated candidate JSON, the ready planner workspace, and the output directory — plus the resource and budget options that will become the manifest's `resources` block. It stages everything in a sibling temp directory, resolves the lockfile, derives the final contracts, verifies its own output, and only then swaps the staging directory into place with `os.replace`. If any step fails, staging is deleted and no partial bundle exists.

```bash
scfm-eval approval prepare docs/candidates/<date>/<model>.json planning/<model> \
  --output approvals/<model>/<model>-attempt-1 \
  --manifest-id <model>-attempt-1 \
  --gpu-type A10G --gpu-count 1 --disk-gb 80 \
  --max-runtime-minutes 120 --hourly-rate-usd 1.20 --max-budget-usd 2.40
```

| CLI flag | Maps to | Constraint |
|---|---|---|
| `--manifest-id` | `manifest_id` | Identifier; drives `output_subdir = model_id/manifest_id` |
| `--gpu-type`, `--gpu-count`, `--disk-gb` | `resources` | `gpu_count ≥ 1`, integers enforced by schema |
| `--max-runtime-minutes` | `resources` | Hard per-execution wall clock, `> 0` |
| `--hourly-rate-usd`, `--max-budget-usd` | `resources` | Budget invariant (below) checked at validation time |
| `--max-attempts` | `retry_policy` | Bounded 1–3, default 1 |
| `--retryable-step` (repeatable) | `retry_policy` | Any step except `collect_results` |
| `--secret`, `--allow-host` | `permissions` | Only if the model needs them |
| `--experiment-path` | `evaluation` | Required unless the plan has exactly one experiment YAML |

The lockfile is materialized through the `PixiLockMaterializer`, which shells out to `pixi lock --no-install` — packages are resolved, never installed. Model code never executes during `prepare`. Repository and weight-host URLs are extracted automatically into `permissions.network_hosts`; datasets are hard-coded `dataset_read_only: true`. The lockfile itself must be a non-empty regular file under 50 MB (`MAX_LOCK_BYTES`).

Sources: [cli.py](src/scfm_cancer_eval/cli.py#L206-L243), [pre-run-approval.md](docs/integration/pre-run-approval.md#L8-L31), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L47-L62), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L399-L411), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L353-L360)

> [!TIP]
> Because `prepare` refuses to write into an existing output directory and finalizes via an atomic `os.replace` from staging, re-running the command can never mutate an approved bundle — any change to code, deps, sources, weights, runtime, retries, or budget mandates a *new* bundle and a *new* pull request. [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L158-L165), [pre-run-approval.md](docs/integration/pre-run-approval.md#L57-L60)

## The Execution Manifest Contract

The manifest is the schema-validated, worst-case-bounded statement of "what running this model costs and touches." Its `steps` field must equal the canonical pipeline order exactly — the validator rejects any reordering or omission:

| Step | Retryable? |
|---|---|
| `checkout` | yes |
| `create_environment` | yes |
| `install` | yes |
| `download_weights` | yes |
| `smoke_test` | yes |
| `evaluate` | yes |
| `collect_results` | **no** — finalization is never retried |

Three invariants are enforced structurally, not by convention. First, **retry bounds**: `max_attempts` must be an integer in `[1, 3]`, and `retryable_steps` must be a subset of the retryable set. Second, **permissions**: `dataset_read_only` must be `true`; anything else is a validation error, making read-only dataset access non-negotiable in every manifest. Third, the **budget invariant** — the manifest is rejected unless

```text
gpu_count × (max_runtime_minutes / 60) × hourly_rate_usd × max_attempts ≤ max_budget_usd
```

which is exactly the "at least" formula in the user docs. A budget of $2.40 with 1 GPU × 2h × $1.20/h × 1 attempt passes at equality; two attempts under the same budget fails validation *before* any PR exists.

Sources: [execution_manifest.py](src/scfm_cancer_eval/onboarding/execution_manifest.py#L17-L29), [execution_manifest.py](src/scfm_cancer_eval/onboarding/execution_manifest.py#L242-L254), [execution_manifest.py](src/scfm_cancer_eval/onboarding/execution_manifest.py#L208-L231), [execution_manifest.py](src/scfm_cancer_eval/onboarding/execution_manifest.py#L257-L283), [pre-run-approval.md](docs/integration/pre-run-approval.md#L33-L37)

The manifest also fixes the **expected outputs** (`results.json`, `resolved_config.yaml`, `execution.log`) and embeds the parent fingerprints (`model_spec_fingerprint`, `integration_plan_fingerprint`, `lock_sha256`), so the manifest is transitively bound to every upstream artifact.

Sources: [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L417-L466)

## Verification Semantics (`scfm-eval approval verify`)

`verify_approval_bundle` is not a spot check — it **re-derives the entire bundle from its own contents** and demands byte-level equality with what was written:

```mermaid
flowchart TB
    A[Load candidate, model-spec,<br/>proposed + final plans, manifest] --> B{plan fingerprint ==<br/>finalize(proposed, lockfile hash)?}
    B -->|no| X[ApprovalError]
    B -->|yes| C{validate_planning_chain<br/>candidate → spec → plan → manifest}
    C -->|no| X
    C -->|yes| D{generated file sha256s<br/>match plan? regular files only?}
    D -->|no| X
    D -->|yes| E{approval-request.json ==<br/>rebuilt request incl. evidence hashes?}
    E -->|no| X
    E -->|yes| F{file set exact,<br/>zero symlinks?}
    F -->|no| X
    F -->|yes| OK[valid ApprovalBundle]
```

The most paranoid check is the request rebuild: the verifier recomputes the SHA-256 of `proposal.json` and `planning-status.json` on disk and regenerates the full `approval-request.json` — schema, fingerprints, budget, and the four `review_checks` categories (`sources_and_licenses`, `generated_code_and_dependencies`, `datasets_tasks_and_permissions`, `runtime_retries_and_budget`) — then requires dictionary equality. Editing a single character anywhere in the bundle breaks verification.

Sources: [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L167-L244), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L281-L298), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L488-L520), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L523-L530)

| Tampering attempt | Detection point |
|---|---|
| Edit a generated adapter file | SHA-256 mismatch in `_verify_generated_files` |
| Swap the lockfile after approval | Final plan fingerprint ≠ locked proposal |
| Add an extra file to the bundle | Exact-set failure in `_verify_bundle_file_set` |
| Symlink into the bundle | Explicit symlink rejection in file walk |
| Forge a different `approval-request.json` | Rebuild-equality failure |
| Two bundles reusing one manifest fingerprint | Duplicate-fingerprint check in CI validation |
| Budget understated for retries | Worst-case budget validator at manifest load |

Sources: [scripts/validate_approval_bundles.py](scripts/validate_approval_bundles.py#L71-L84), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L326-L350)

## CI Enforcement: Immutability by Construction

The `Validate model approval` CI check runs `scripts/validate_approval_bundles.py` with a `--base` revision and applies git-level rules on top of bundle-level verification: `git diff base...HEAD` under the approvals root must contain **only additions** (`A` status) — any modified or deleted bundle file fails with "approved bundles are immutable" — and the changes must touch **exactly one** bundle directory. Additionally, every `approval-request.json` must be paired 1:1 with an `execution-manifest.json` in the same directory, and no two bundles in the tree may share a manifest fingerprint.

The docs are explicit about the trust model: the workflow rejects extra bundles and edits, but reliable approval also requires GitHub configuration *outside this package* — at least one human approval, the validation check as required, and stale-review dismissal on new pushes. Without those branch-protection settings, a merge is not a cryptographic guarantee, merely a button press.

Sources: [scripts/validate_approval_bundles.py](scripts/validate_approval_bundles.py#L41-L84), [scripts/validate_approval_bundles.py](scripts/validate_approval_bundles.py#L17-L39), [pre-run-approval.md](docs/integration/pre-run-approval.md#L39-L56)

> [!TIP]
> The CI validator's duplicate-fingerprint scan operates on the *whole* approvals tree, not just the PR diff — so even a historically merged fingerprint cannot be re-bundled under a different directory to double-spend one approval. [scripts/validate_approval_bundles.py](scripts/validate_approval_bundles.py#L71-L84)

## Downstream Binding: The Grant and Execution Refusal

After the PR merges, a human records the decision as a separate `scfm_eval.execution_approval` contract via `scfm-eval approval grant`, carrying the approver identity, method (`github_pr` or `manual`), PR URL, and merge commit. At execution time, `execute_approved_bundle` applies a three-way refusal gate before any host contact: the grant's status must be `approved`, the grant's `manifest_fingerprint` must equal the bundle manifest's fingerprint as re-verified from disk, and the bundle's `approval-request.json` must still read `pending_human_review` — someone who hand-edits the bundle to declare itself approved fails gate three.

```mermaid
sequenceDiagram
    participant H as Human
    participant R as Repo (default branch)
    participant E as Executor
    H->>R: merge PR (approves fingerprint D)
    H->>E: approval grant → fingerprint D
    E->>E: verify_approval_bundle(bundle)
    E->>E: grant.status == approved ∧ grant.fp == D ∧ request == pending
    loop each attempt (≤ max_attempts)
        E->>E: estimated cost > max_budget_usd? → abort
        E->>E: run EXECUTION_STEPS in order, timeout-capped
    end
    E->>E: write execution-record.json (status completed_unreviewed)
```

Budget enforcement is not advisory: at the start of every attempt, the executor computes `elapsed_hours × hourly_rate × gpu_count` and raises `ExecutionError` the moment it exceeds `max_budget_usd`, mirroring the manifest invariant at runtime. Even a successful run terminates in status `completed_unreviewed` — results remain unofficial until a human records a scientific decision.

Sources: [execution_approval.py](src/scfm_cancer_eval/onboarding/execution_approval.py#L89-L155), [executor.py](src/scfm_cancer_eval/onboarding/executor.py#L220-L238), [executor.py](src/scfm_cancer_eval/onboarding/executor.py#L130-L136), [executor.py](src/scfm_cancer_eval/onboarding/executor.py#L171-L205), [approved-execution.md](docs/integration/approved-execution.md#L1-L19)

The adversarial surface of this lifecycle is exercised directly in `tests/test_approval.py`, which uses a `FakeLockMaterializer` that asserts `pixi.toml` was copied into staging *before* locking — encoding the invariant that the lockfile is derived from bundle-declared inputs, never from ambient workspace state.

Sources: [test_approval.py](tests/test_approval.py#L102-L109)

## Where to Go Next

Upstream, bundles are produced from artifacts described in [Model Candidate Evidence Files](20-model-candidate-evidence-files) and [AI Integration Planner](21-ai-integration-planner); the lockfile mechanics they depend on are detailed in [Pixi Environment Isolation](16-pixi-environment-isolation). Downstream, once an approved run completes, its results must pass [Scientific Review Gate](23-scientific-review-gate) before appearing in official reports — and the refusal paths above are stress-tested further in [Test Suite and Adversarial Gates](25-test-suite-and-adversarial-gates).