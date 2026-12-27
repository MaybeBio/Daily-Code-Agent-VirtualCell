

The Scientific Review Gate is the **second of two mandatory human gates** in scfm-benchscope's agentic model governance pipeline. While the pre-run approval gate controls *what* may be executed before any compute is spent, this gate controls *what may be claimed* after execution finishes: a completed run enters the world as `completed_unreviewed` and is structurally invisible to official reports until a named human binds a decision — `accepted`, `needs_tuning`, or `rejected` — to the exact byte-level fingerprints of that run's artifacts. This page covers the decision lifecycle, the immutable `review-decision.json` contract, tuning lineage, and how review status flows into draft versus official reporting.

Sources: [scientific-review.md](/docs/integration/scientific-review.md#L1-L11), [review.py](/src/scfm_cancer_eval/onboarding/review.py#L1-L15)

## Position in the Dual-Gate Governance Chain

The review gate is deliberately isolated in `src/scfm_cancer_eval/onboarding/review.py` and consumes the output of the entire upstream chain: a discovery-validated model candidate feeds the AI Integration Planner, whose workspace is materialized into an approval bundle, granted via a merged PR, and executed under bounded retries. Only when the executor finishes successfully does it stamp `status: "completed_unreviewed"` into `execution-record.json` — the exact precondition the review gate requires. The gate is therefore not an ad-hoc checklist but a **state machine transition** enforced by code: the executor literally cannot emit a publishable terminal state, and the reporter literally cannot surface one.

```mermaid
flowchart LR
    A[Model Candidate<br/>evidence files] --> B[AI Integration Planner<br/>proposal-only]
    B --> C[Pre-Run Approval Bundle<br/>Human Gate 1: merged PR]
    C --> D[Bounded Execution<br/>budget + retry caps]
    D --> E["execution-record.json<br/>status = completed_unreviewed"]
    E --> F{{"Scientific Review Gate<br/>Human Gate 2"}}
    F -->|accepted| G[Official reports]
    F -->|needs_tuning| H[tuning-lineage.json<br/>new pre-run approval]
    F -->|rejected| I[Blocked permanently]
```

Sources: [executor.py](/src/scfm_cancer_eval/onboarding/executor.py#L127-L141), [test_dual_gate_pipeline.py](/tests/test_dual_gate_pipeline.py#L13-L22), [cli.py](/src/scfm_cancer_eval/cli.py#L655-L662)

## The Decision Lifecycle as a State Machine

The lifecycle is enforced at three independent points, which is what makes the gate adversarial-resistant rather than merely advisory. First, `record_review` refuses any run whose execution record is not `status == "completed_unreviewed"` and whose `review_status` is already set. Second, the run directory may contain **at most one** `review-decision.json` — a second invocation raises `ReviewError("review-decision.json already exists; create a new run for another decision")`, so decisions are immutable and re-litigation requires a fresh run. Third, publication flags (`include_in_reports`, `promote_baseline`) are only legal when the decision is `accepted`; a `rejected` decision with `include_in_reports=True` is rejected at both the API layer and the schema validator.

```mermaid
stateDiagram-v2
    [*] --> completed_unreviewed : execute_approved_bundle succeeds
    [*] --> local : YAML run without execution record
    completed_unreviewed --> accepted : record_review(accepted)
    completed_unreviewed --> needs_tuning : record_review(needs_tuning)
    completed_unreviewed --> rejected : record_review(rejected)
    accepted --> accepted_unpublished : accepted + include_in_reports=false
    needs_tuning --> [*] : tuning-lineage.json + new pre-run approval PR
    rejected --> [*]
    accepted --> [*] : publishable
```

| Transition guard | Enforcement site | Error behavior |
|---|---|---|
| Run directory exists | `review.py#L73-L75` | `ReviewError` |
| No prior `review-decision.json` | `review.py#L77-L81` | `ReviewError: already exists` |
| Execution status is `completed_unreviewed` | `review.py#L86-L99` | `ReviewError` naming found status |
| Publication flags only on `accepted` | `review.py#L101-L116` + validator | `ReviewError: only accepted decisions may set publication flags` |
| `needs_tuning` completeness | `review.py#L106-L116` | Requires `--change`, `--expected-improvement`, `--max-additional-budget-usd` |

Sources: [review.py](/src/scfm_cancer_eval/onboarding/review.py#L67-L116), [review_decision.py](/src/scfm_cancer_eval/onboarding/review_decision.py#L58-L75), [test_review.py](/tests/test_review.py#L205-L228)

## Recording a Decision: API Surface and CLI

Both a Python API and a CLI funnel into the same `record_review` function, so automated agents and human operators produce byte-identical artifacts. The `ReviewOptions` dataclass is the full decision vocabulary; the CLI mirrors it one-to-one via `scfm-eval review decide`. The reviewer identity is recorded with a `method` of `github_pr` or `manual`, allowing teams to distinguish PR-based collective review from an individual sign-off.

| `ReviewOptions` field | CLI flag | Constraint |
|---|---|---|
| `decision_id` | `--decision-id` (required) | Unique decision identifier |
| `decision` | `--decision` (required) | `accepted` \| `needs_tuning` \| `rejected` |
| `identity` | `--identity` (required) | Human reviewer identity |
| `rationale` | `--rationale` (required) | Scientific justification text |
| `method` | `--method` | `github_pr` \| `manual` (default `manual`) |
| `include_in_reports` | `--include-in-reports/--no-include-in-reports` | Defaults to `true` only for `accepted` |
| `promote_baseline` | `--promote-baseline` | `accepted` only |
| `tuning_changes` | `--change` (repeatable) | Required for `needs_tuning` |
| `expected_improvement` | `--expected-improvement` | Required for `needs_tuning` |
| `max_additional_budget_usd` | `--max-additional-budget-usd` | Required for `needs_tuning` |
| `previous_run_id` / `attempt` | `--previous-run-id` / `--attempt` | Lineage metadata for retries |

Acceptance binds the run into official reporting:

```bash
scfm-eval review decide runs/scgpt-attempt-1 \
  --decision-id scgpt-attempt-1-accepted \
  --decision accepted \
  --identity alice \
  --rationale "Cell-type metrics and controls look scientifically sound."
```

A tuning verdict additionally quantifies the proposed iteration path:

```bash
scfm-eval review decide runs/scgpt-attempt-1 \
  --decision-id scgpt-attempt-1-tuning \
  --decision needs_tuning \
  --identity alice \
  --rationale "Batch effect remains too strong." \
  --change "retune preprocessing" \
  --change "add donor covariate" \
  --expected-improvement "Higher batch-mixed NMI" \
  --max-additional-budget-usd 3.0
```

Sources: [scientific-review.md](/docs/integration/scientific-review.md#L13-L41), [review.py](/src/scfm_cancer_eval/onboarding/review.py#L26-L46), [cli.py](/src/scfm_cancer_eval/cli.py#L296-L346), [cli.py](/src/scfm_cancer_eval/cli.py#L665-L691)

> [!TIP]
> The decision payload is hashed *before* it is written: `record_review` computes the SHA-256 of the run's `results.json` and the manifest fingerprint from `execution-record.json`, then validates the full envelope via `ReviewDecision.from_payload` and stores the resulting `decision.fingerprint` back into `execution-record.json`. Any later mutation of results or of the decision file breaks the fingerprint chain and is detectable downstream.

## Anatomy of `review-decision.json`

The artifact is a versioned contract (`scfm_eval.review_decision` v1.0.0) validated by `validate_review_decision` in `review_decision.py`, sharing the same `ImmutableContract`/`validate_envelope` machinery as every other governance document. The `run` block is the tamper-evidence core: `results_sha256` (SHA-256 hex of the located `results.json`), `manifest_fingerprint` (inherited from the pre-run approval), and `attempt` (derived from the executor's attempt list) together prove that the reviewer judged *this* artifact bundle and no other.

| Payload field | Validator rule | Purpose |
|---|---|---|
| `schema.name/version` | Envelope check | Versioned contract identity |
| `decision_id`, `decided_at` | Identifier + ISO timestamp | Unique, time-bound decision |
| `reviewer.identity` / `reviewer.method` | Non-empty text / enum `{github_pr, manual}` | Attribution |
| `run.run_id` | Identifier | Matches execution record |
| `run.results_sha256` | SHA-256 hex | Binds decision to result bytes |
| `run.manifest_fingerprint` | SHA-256 hex | Chains back to approved manifest |
| `run.attempt` | Integer ≥ 1 | Retry lineage |
| `decision` | Enum `{accepted, needs_tuning, rejected}` | The verdict itself |
| `tuning.*` | Present **iff** decision is `needs_tuning` | Conditional block |
| `publication.*` | Must be `false` unless `accepted` | Publication guard |

Resolution of `results.json` for hashing is deterministic and defensive: `record_review` checks the run root, then `output/results.json`, then falls back to a recursive glob that must yield exactly one match — ambiguity is an error, not a guess (`_find_results_json`, review.py#L239-L251). The standalone CLI `scfm-eval contract validate review-decision <path>` re-validates any stored decision and prints its fingerprint, giving auditors a fingerprint-only verification path that never touches execution code.

Sources: [review_decision.py](/src/scfm_cancer_eval/onboarding/review_decision.py#L17-L75), [review.py](/src/scfm_cancer_eval/onboarding/review.py#L118-L197), [review.py](/src/scfm_cancer_eval/onboarding/review.py#L239-L251), [cli.py](/src/scfm_cancer_eval/cli.py#L507-L526)

## Tuning Lineage: Closing the Loop Back to Gate 1

A `needs_tuning` verdict is not a dead end — it emits a second artifact, `tuning-lineage.json` (schema `scfm_eval.tuning_lineage` v1.0.0), that connects the failed attempt to the next iteration. Critically, the lineage record hard-codes `requires_new_pre_run_approval: true` with an explicit note that any material change to dependencies, commands, sources, weights, datasets, or budget must open a **new pre-run approval PR** before re-execution. This is the architectural guarantee that tuning iterations cannot silently bypass Gate 1: the review gate's output is literally a pointer back into the approval pipeline.

```mermaid
flowchart TD
    R[needs_tuning decision] --> L["tuning-lineage.json<br/>source_run_id + source_decision_fingerprint<br/>changes + expected_improvement + budget cap"]
    L --> M[requires_new_pre_run_approval: true]
    M --> P[New pre-run approval PR<br/>see Pre-Run Approval Bundles]
    P --> E[Re-execution as a new run]
    E --> R2[New scientific review]
```

| Lineage field | Value semantics |
|---|---|
| `lineage_id` | `<decision_id>-lineage` |
| `source_run_id` | Run that failed review |
| `source_decision_fingerprint` | Fingerprint of the tuning decision |
| `changes` | Non-empty list of proposed changes |
| `expected_improvement` | falsifiable improvement claim |
| `max_additional_budget_usd` | Cost ceiling for the next attempt |
| `requires_new_pre_run_approval` | Always `true` |

Sources: [review.py](/src/scfm_cancer_eval/onboarding/review.py#L154-L184), [scientific-review.md](/docs/integration/scientific-review.md#L43-L47), [test_review.py](/tests/test_review.py#L146-L168)

## Publication Semantics: Draft vs Official Reports

The gate's enforcement surface on the reporting side is `load_run_review_status`, which every `RunSummary` resolves at discovery time. The resolution order is precise: a nearby `review-decision.json` wins (yielding the decision, or `accepted_unpublished` if an accepted run opts out of reports); otherwise the execution record's `review_status` is used (`completed_unreviewed` for valid gated runs, `not_applicable` for failed ones); and plain local YAML runs with no execution record are labeled `local` — visible in drafts, excluded from official output. The single publishable status is `accepted`, enforced by `is_publishable_review_status`; `--accepted-only` reports over a tree with no accepted runs fail hard with `ValueError("No accepted ...")` rather than emitting an empty official report.

| Status | Origin | In draft report | In `--accepted-only` |
|---|---|---|---|
| `accepted` | Review decision, `include_in_reports=true` | ✅ | ✅ |
| `accepted_unpublished` | Accepted but opted out | ✅ (labeled) | ❌ |
| `needs_tuning` | Review decision | ✅ (labeled) | ❌ |
| `rejected` | Review decision | ✅ (labeled) | ❌ |
| `completed_unreviewed` | Executor terminal state | ✅ (labeled) | ❌ |
| `local` | No execution record (direct YAML run) | ✅ (labeled) | ❌ |

Operationally, drafts are the default — `scfm-eval report "$SCFM_OUTPUT_PATH"` labels every valid run with its `review_status` — while official publication is opt-in and filtered:

```bash
scfm-eval report "$SCFM_OUTPUT_PATH" \
  --accepted-only \
  --output ./published-report \
  --title "Accepted model comparison"
```

The comparison export carries `review_status` per record, and the HTML report includes a `review-filter` marker so dashboards can partition accepted from unaccepted rows.

Sources: [review.py](/src/scfm_cancer_eval/onboarding/review.py#L199-L217), [discovery.py](/src/scfm_cancer_eval/reporting/discovery.py#L30-L58), [discovery.py](/src/scfm_cancer_eval/reporting/discovery.py#L105-L133), [scientific-review.md](/docs/integration/scientific-review.md#L49-L62), [test_review.py](/tests/test_review.py#L111-L144)

## Test Guarantees and Adversarial Coverage

The gate's invariants are pinned by a dedicated test suite plus the end-to-end dual-gate pipeline test, which walks a synthetic candidate through planning, both human gates, and an accepted-only report. Coverage includes the publication-negative paths: tuning blocking official reports, second decisions being rejected, and publication flags on non-accepted decisions being refused at both API and validator layers.

| Test | Invariant verified |
|---|---|
| `test_accept_enables_accepted_only_report` | `accepted` flips `review_status` and unlocks `--accepted-only`; empty trees error |
| `test_needs_tuning_writes_lineage_and_blocks_publication` | Lineage written with `requires_new_pre_run_approval`; official report blocked |
| `test_rejects_second_decision_and_publication_for_rejected` | Decision immutability; publication flags refused for `rejected` |
| `test_cli_review_and_accepted_only_report` | Full CLI path `review decide` → `report --accepted-only` |
| `test_synthetic_model_passes_both_human_gates` | Whole chain: planner → approval → execution → review → accepted HTML/JSON report |

Sources: [test_review.py](/tests/test_review.py#L111-L263), [test_dual_gate_pipeline.py](/tests/test_dual_gate_pipeline.py#L22-L161)

> [!TIP]
> When automating the gate from an agent or CI job, prefer `--method github_pr` with a merged-PR identity so the reviewer attribution is auditable in the same way as pre-run approvals — `manual` is the default precisely to keep ad-hoc sign-offs explicit rather than accidental.

## Where to Go Next

The review gate is the terminal enforcement point of the governance chain, but its contracts interlock with its neighbors: the manifest fingerprint it consumes is minted in [Pre-Run Approval Bundles](22-pre-run-approval-bundles), the candidate evidence it ultimately validates originates in [Model Candidate Evidence Files](20-model-candidate-evidence-files) produced by the [Discovery Agent and Model Catalog](19-discovery-agent-and-model-catalog), and the accepted-only reporting semantics it enables are detailed in [Reporting and Comparison Tools](15-reporting-and-comparison-tools). For the adversarial testing philosophy that underpins all gates, continue to [Test Suite and Adversarial Gates](25-test-suite-and-adversarial-gates).
