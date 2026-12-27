

The AI Integration Planner is the second stage of the agentic model governance pipeline: given one validated model candidate, it asks an external LLM (with web research access) to draft a complete integration proposal — model identity, pinned commit, weight checksums, environment, adapter, and experiment YAML — and then subjects that proposal to deterministic validation before anything touches disk. The critical design boundary: the planner is **proposal-only**. It never clones repositories, installs packages, downloads weights, executes generated code, or fabricates a `pixi.lock`. Its output is a reviewable workspace that humans (and subsequent pipeline stages) inspect before any execution occurs.

Sources: [ai-integration-planner.md](docs/integration/ai-integration-planner.md#L1-L6), [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L1-L2)

## What the Planner Is — and What It Deliberately Is Not

The planner's contract is asymmetric by design. It *writes* a draft workspace describing how to identify the model, which commit and weights to use, and how to install and evaluate it. It *does not* perform any of those steps. This separation is enforced structurally: `plan_candidate()` invokes exactly one provider call, validates the returned proposal against schemas and path constraints, and writes files — nothing more. The runtime materialization of the plan (resolving `pixi.lock`, building an execution manifest) belongs to `approval prepare`, which is documented separately.

Sources: [ai-integration-planner.md](docs/integration/ai-integration-planner.md#L1-L6), [ai-integration-planner.md](docs/integration/ai-integration-planner.md#L53-L56)

Two terminal states exist. A `ready` proposal produces the full workspace: `proposal.json` (raw model output), `planning-status.json` (status, issues, fingerprints), `model-spec.json`, `integration-plan.json`, `pixi.toml`, plus generated adapter, experiment YAML, and optional tests. A `needs_input` proposal means the agent could not verify required facts after research; only `proposal.json` and `planning-status.json` are written, preserving the research notes for human resolution without generating any executable artifacts.

Sources: [ai-integration-planner.md](docs/integration/ai-integration-planner.md#L39-L56), [test_ai_planner.py](tests/test_ai_planner.py#L127-L151)

## Planning Pipeline Architecture

The pipeline is a single-function orchestration (`plan_candidate`) with five sequential validation gates between the LLM and the filesystem. Each gate raises `PlannerError` (a `ValueError` subclass) on violation, and the atomic write stage guarantees that a failed validation never leaves a partial workspace on disk.

```mermaid
flowchart TD
    A["Validated ModelCandidate"] --> B["build_planner_prompt()"]
    B --> C["provider.generate(prompt)<br/>LLM + web research"]
    C --> D{"Returns Mapping?"}
    D -- "no" --> E["PlannerError"]
    D -- "yes" --> F{"proposal.status?"}
    F -- "needs_input" --> G["Write proposal.json +<br/>planning-status.json only"]
    F -- "ready" --> H["Gate 1: _generated_files()<br/>path safety, scope, size limits"]
    H --> I["Gate 2: _model_spec()<br/>schema + candidate linkage"]
    I --> J["Gate 3: _integration_plan()<br/>schema + fingerprint stamping"]
    J --> K["Gate 4: _check_required_files()<br/>pixi.toml, adapter, experiment YAML"]
    K --> L["Gate 5: _write_outcome()<br/>staging dir + os.replace (atomic)"]
    G --> M["PlannerOutcome<br/>status=needs_input"]
    L --> N["PlannerOutcome<br/>status=ready"]
```

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L137-L231), [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L393-L457)

The function signature makes the dependency direction explicit: `plan_candidate(candidate: ModelCandidate, provider: PlannerProvider, output_dir, *, created_at=None) -> PlannerOutcome`. The candidate comes from the upstream discovery stage, the provider is injected (never imported globally), and the outcome is a frozen dataclass carrying `status`, `provider`, `model`, `workspace`, `proposal_path`, `issues`, optional `model_spec_path`/`integration_plan_path`, and `generated_files`. A pre-existing output directory is rejected outright — the planner never mutates an existing workspace.

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L36-L47), [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L137-L146)

> [!TIP]
> The write path uses a staging directory (`.{name}.<random>` created via `tempfile.mkdtemp` in the output's parent) followed by `os.replace(staging, output)`. Because `os.replace` on directories is atomic within a filesystem, downstream consumers either see a fully-formed workspace or nothing at all — a failed proposal leaves the workspace path nonexistent, which tests explicitly assert.

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L404-L439), [test_ai_planner.py](tests/test_ai_planner.py#L153-L163)

## The Provider Contract

All LLM backends satisfy one minimal `runtime_checkable` Protocol: attributes `name: str` and `model: str`, plus `generate(prompt: str) -> Mapping[str, Any]`. This is the entire integration surface — the planner never imports an SDK itself, which is why core tests run without OpenAI or Anthropic installed.

Sources: [providers/base.py](src/scfm_cancer_eval/onboarding/providers/base.py#L13-L22), [ai-integration-planner.md](docs/integration/ai-integration-planner.md#L70-L76)

Two built-in providers ship behind lazy imports (resolved inside `generate()`, so the SDK is only required when that provider is actually selected):

| Provider | Default model | Model override | API surface | Research tool | Token budget |
|---|---|---|---|---|---|
| `openai` | `gpt-5.5` | `--model` / `SCFM_PLANNER_OPENAI_MODEL` | Responses API | `web_search` (`search_context_size: high`) | `max_output_tokens: 16000` |
| `anthropic` | `claude-sonnet-4-20250514` | `--model` / `SCFM_PLANNER_ANTHROPIC_MODEL` | Messages API | `web_search_20250305` | `max_tokens: 12000` |

Sources: [providers/openai.py](src/scfm_cancer_eval/onboarding/providers/openai.py#L9-L50), [providers/anthropic.py](src/scfm_cancer_eval/onboarding/providers/anthropic.py#L9-L47), [ai-integration-planner.md](docs/integration/ai-integration-planner.md#L9-L36)

Both providers share the same system instruction discipline — *"You research software integrations and return only valid JSON. Never invent commits, checksums, licenses, or benchmark results"* — and both funnel raw responses through `parse_json_object()`, a tolerant extractor that strips Markdown code fences, locates the outermost `{...}` span, and requires a JSON object result. This handles providers that wrap JSON in prose or fenced blocks.

Sources: [providers/openai.py](src/scfm_cancer_eval/onboarding/providers/openai.py#L11-L14), [providers/anthropic.py](src/scfm_cancer_eval/onboarding/providers/anthropic.py#L36-L42), [providers/base.py](src/scfm_cancer_eval/onboarding/providers/base.py#L25-L43)

Custom providers are loaded via `module:attribute` dotted paths: `--provider my_package.providers:MyPlannerProvider`. The loader instantiates the class with `model=model` when a model override was supplied, verifies the instance satisfies `PlannerProvider` via the runtime-checkable Protocol, and rejects unknown bare names. A provider only needs `name`, `model`, and a `generate()` returning a dict:

```python
class MyPlannerProvider:
    name = "my-provider"

    def __init__(self, model=None):
        self.model = model or "default-model"

    def generate(self, prompt):
        return my_api_call_that_returns_a_dict(prompt)
```

Sources: [providers/base.py](src/scfm_cancer_eval/onboarding/providers/base.py#L46-L73), [ai-integration-planner.md](docs/integration/ai-integration-planner.md#L58-L76)

## Driving the Planner from the CLI

The `scfm-eval plan` command wraps the library path end-to-end:

```bash
# OpenAI (default)
scfm-eval plan candidate.json --provider openai --output planning/my-model

# Anthropic
scfm-eval plan candidate.json --provider anthropic --output planning/my-model

# Custom provider
scfm-eval plan candidate.json --provider my_package.providers:MyPlannerProvider
```

Sources: [ai-integration-planner.md](docs/integration/ai-integration-planner.md#L9-L36), [ai-integration-planner.md](docs/integration/ai-integration-planner.md#L70-L76)

| CLI / environment knob | Effect | Default |
|---|---|---|
| `candidate` (positional) | Path to a validated model-candidate JSON | required |
| `--provider` | `openai`, `anthropic`, or `module:attribute` | `SCFM_PLANNER_PROVIDER` env, else `openai` |
| `--model` | Provider model override (forwarded to provider constructor) | provider-specific default |
| `-o/--output` | New workspace directory | `planning/<candidate_id>-<UTC timestamp>` |
| `SCFM_PLANNER_PROVIDER` | Default provider selection | `openai` |

Sources: [cli.py](src/scfm_cancer_eval/cli.py#L186-L204), [cli.py](src/scfm_cancer_eval/cli.py#L529-L552)

The CLI handler loads the candidate, resolves the provider, invokes `plan_candidate`, then prints `Planning status`, `Provider (<model>)`, `Workspace`, and one `Issue:` line per issue, always exiting 0 when a workspace was produced (issues are data, not errors). When `--output` is omitted, the handler timestamps the directory as `planning/<candidate_id>-YYYYMMDDTHHMMSSZ`, so repeated planning runs never collide.

Sources: [cli.py](src/scfm_cancer_eval/cli.py#L544-L559)

## The Research Prompt Contract

`build_planner_prompt(candidate)` is provider-independent: it serializes the candidate evidence to JSON and wraps it in a structured research request. The prompt encodes the anti-hallucination policy directly: *"Never invent a Git commit, weight checksum, license expression, dependency pin, or hardware measurement. Prefer verifying a field over leaving it unresolved."* It also declares the work proposal-only — the model must not claim it ran installation, tests, or evaluation.

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L59-L75)

Four candidate-evidence fields are designated *hard fields* with explicit resolution rules:

| Hard field | Resolves to | Verification rule |
|---|---|---|
| `immutable_repository_revision` | `repository.commit` | Full 40-char git SHA from the repository; branch names like `main` rejected |
| `weight_file_checksums` | `weights[].sha256` | 64-char hex digests for concrete weight-file URLs; a directory page without published digests is insufficient |
| `license_compatibility` | `license.expression` + `license.status` | Read LICENSE/SPDX text; status ∈ {`compatible`, `review_required`, `incompatible`} |
| `gpu_memory_estimate` | `constraints.min_gpu_memory_gb` | Only if the paper/docs report a figure; otherwise leave unresolved |

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L75-L84), [_planning_fields.py](src/scfm_cancer_eval/onboarding/_planning_fields.py#L13-L15)

The prompt then spells out the exact required key sets for a `ready` verdict — the model-spec skeleton (`model`, `license`, `repository`, `weights`, `adapter`, `tasks`, `constraints` with mandatory `linux-64` platform) and the integration-plan skeleton (`environment`, `installation` with method `pixi`, `smoke_tests` of kind `import`/`adapter`/`tiny_evaluation`, `resources`, `assumptions`, `risks`). Crucially, the prompt tells the model which fields it *may* omit or placeholder — schema, `created_at`, candidate linkage, fingerprints, planner identity, and generated-file hashes — because the framework overwrites those deterministically. The model supplies facts; the framework supplies provenance.

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L84-L120)

The prompt concludes with a canonical `needs_input` example and the required top-level JSON shape, so even non-JSON-native backends have a structural target. Tests pin this behavior: the prompt must contain the candidate id, all four hard-field names, the `needs_input` status example, the repository shape hint, and the verification-first directive.

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L120-L134), [test_ai_planner.py](tests/test_ai_planner.py#L181-L194)

## Safety Envelope: Validating Generated Proposals

Because the provider output is untrusted, every artifact passes through deterministic gates. Generated files face the tightest constraints — an allowlist, not a blocklist:

| Constraint | Rule | Enforcement |
|---|---|---|
| Allowed destinations | `pixi.toml` exactly, or paths under `integrations/`, `experiments/`, `tests/` | Anything else rejected |
| Reserved names | `proposal.json`, `planning-status.json`, `model-spec.json`, `integration-plan.json` | Never overwritable by the model |
| Path safety | No absolute paths, no `..` segments, no backslashes, no NUL bytes in content | `PlannerError: unsafe path` |
| Duplication | Duplicate file paths rejected | Set-based check |
| Per-file size | ≤ 500,000 bytes UTF-8 | `MAX_FILE_BYTES` |
| Total size | ≤ 1,000,000 bytes | `MAX_TOTAL_BYTES` |
| File count | ≤ 20 files | `MAX_GENERATED_FILES` |
| Item shape | Each entry exactly `{path, purpose, content}`, all non-empty strings | Structural check |

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L15-L23), [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L244-L300)

Beyond the allowlist, a `ready` proposal must satisfy coherence requirements linking the *declared* spec to the *generated* files: `pixi.toml` must exist; the adapter module path from `model_spec.adapter.module` (converted via `module.replace(".", "/") + ".py"`) must appear in the generated files; and at least one `experiments/*.yaml`|`.yml` file must be present. This means the model cannot declare an adapter without producing its source file, and cannot claim a working integration without a runnable experiment configuration.

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L370-L390)

The framework then stamps provenance onto both contracts before schema validation: `_model_spec` injects the `scfm_eval.model_spec` v1.0.0 schema descriptor, `created_at`, and the candidate linkage (`candidate_id` + fingerprint); `_integration_plan` injects `scfm_eval.integration_plan` v1.0.0, the candidate and model-spec fingerprints, a planner identity block (`agent`, `backend`, and a `run_id` derived from the candidate id plus the first 12 hex chars of the proposal's SHA-256 digest), the hash-stamped `generated_files` list, and forces `unresolved_fields` to empty. Only after stamping does `ModelSpec.from_payload` / `IntegrationPlan.from_payload` perform full contract validation — any schema violation surfaces as `PlannerError` with the underlying reason.

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L303-L367)

> [!TIP]
> The overwrite-stamping order is the provenance guarantee: the LLM may return any `schema`, `created_at`, `candidate`, or `fingerprint` values it likes, but `_model_spec` and `_integration_plan` replace them with framework-computed values *before* validation. A model cannot forge its own lineage — the fingerprints that downstream gates (`validate_planning_chain`) verify are always locally computed from the actual documents.

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L310-L323), [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L337-L361)

## Planning Workspace Artifacts

The workspace layout differs sharply between the two terminal statuses:

| Aspect | `ready` | `needs_input` |
|---|---|---|
| `proposal.json` | Raw model output | Raw model output |
| `planning-status.json` | Status + issues (research notes) + both fingerprints | Status + issues (unresolved fields + research notes) + null fingerprints |
| `model-spec.json` | Validated `scfm_eval.model_spec` v1.0.0 | absent |
| `integration-plan.json` | Validated `scfm_eval.integration_plan` v1.0.0 | absent |
| Generated files (`pixi.toml`, adapters, YAML) | Written | never |
| `unresolved_fields` invariant | Must be empty (else `PlannerError`) | Must be non-empty (else `PlannerError`) |

Sources: [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L195-L231), [ai_planner.py](src/scfm_cancer_eval/onboarding/ai_planner.py#L412-L435)

In the `needs_input` branch, the status document's `issues` array concatenates the unresolved field names with the model's `research_notes`, and both document fingerprints are `null`. The bundled real-world example (`planning/my-model/`, produced by `gpt-5.5` against the scGPT candidate) illustrates the intended epistemic behavior: the agent verified the candidate identity, the MIT license, a resolvable commit SHA, and the model-loading code path — but correctly refused to fabricate weight SHA256 digests (the official Google Drive checkpoints publish none, and a third-party Hugging Face artifact was explicitly rejected as non-authoritative) and refused to invent a GPU memory figure. The proposal therefore lands with exactly `unresolved_fields: ["weight_file_checksums", "gpu_memory_estimate"]`, explanatory prose in `research_notes` with citations, and `files: []`.

Sources: [planning-status.json](planning/my-model/planning-status.json#L1-L21), [proposal.json](planning/my-model/proposal.json#L1-L22)

A `ready` workspace, by contrast, contains fingerprint-chained documents. The illustrative example (`examples/models/planning/`) shows the full `model_spec` shape — including the candidate fingerprint linkage and a 40-character placeholder commit — and the full `integration_plan` shape with its `planner` identity block, hash-stamped `generated_files`, typed `smoke_tests`, and resource estimates. Note that the example's `generated_files` includes a `pixi.lock` entry with a hash: in real execution that lock comes from `approval prepare`, not from the planner — the example merely demonstrates the schema the later stage must satisfy.

Sources: [model-spec.json](examples/models/planning/model-spec.json#L1-L52), [integration-plan.json](examples/models/planning/integration-plan.json#L1-L78), [ai-integration-planner.md](docs/integration/ai-integration-planner.md#L53-L56)

## Position in the Governance Chain

The planner is stage two of a fingerprint-chained pipeline. `validate_planning_chain()` in the planning facade makes the linkage explicit: the model spec's `candidate` block must match the source candidate's id and fingerprint; the integration plan's `candidate_fingerprint` and `model_spec_fingerprint` must match the upstream documents; and a future execution manifest must exactly reproduce the proposed repository, weights, generated files (including the environment lock hash), environment name, adapter, and tasks. The chain additionally requires `integration_plan.unresolved_fields` to be empty before any manifest can be approved — a `needs_input` workspace is a hard stop for execution.

```mermaid
flowchart LR
    A["Discovery Agent<br/>candidate JSON"] --> B["AI Integration Planner<br/>(this page)"]
    B --> C["Planning workspace<br/>model-spec + integration-plan"]
    C --> D["approval prepare<br/>pixi.lock + execution manifest"]
    D --> E["Approval bundle<br/>human review + grant"]
    E --> F["execute<br/>bounded retries"]
    F --> G["Scientific review<br/>accept / tune / reject"]
```

Sources: [planning.py](src/scfm_cancer_eval/onboarding/planning.py#L50-L185), [ai-integration-planner.md](docs/integration/ai-integration-planner.md#L6)

The packaged JSON Schemas (`scfm_eval.model_spec` 1.0.0, `scfm_eval.integration_plan` 1.0.0, and their downstream siblings) are loaded via `planning_schema(name)`, and standalone validation of any document is available without planning: `scfm-eval contract validate model-spec path.json` prints the document id and `sha256:` fingerprint. This makes the contracts independently inspectable — useful when auditing a workspace produced by an unfamiliar provider.

Sources: [planning.py](src/scfm_cancer_eval/onboarding/planning.py#L21-L44), [cli.py](src/scfm_cancer_eval/cli.py#L507-L526)

## Verifying Behavior: The Test Contract

`tests/test_ai_planner.py` pins the planner's behavioral contract using a `FakeProvider` that records prompts and replays a canned proposal — no LLM SDK required. The core assertions:

- **Ready path**: produces a workspace whose model spec carries the candidate's fingerprint, whose integration plan links the model-spec fingerprint and records the planner agent name, and which contains `pixi.toml` plus the adapter file — while explicitly asserting `execution-manifest.json` does *not* exist.
- **Needs-input path**: writes exactly `planning-status.json` and `proposal.json`, with empty generated files and null spec paths.
- **Security gates**: a proposal with `../proposal.json` as a file path raises `PlannerError` matching "unsafe path" and leaves the workspace nonexistent; a `ready` proposal carrying unresolved fields is rejected outright.
- **Prompt fidelity**: the generated prompt embeds the candidate id, all four hard-field names, the needs-input example, and the verification-first directive.
- **Provider plumbing**: built-in defaults (`gpt-5.5`), model overrides, custom `module:attribute` loading, and fenced-JSON parsing all behave as specified; the CLI runs end-to-end against an unknown "future-provider" string, proving the SDK decoupling.

Sources: [test_ai_planner.py](tests/test_ai_planner.py#L90-L151), [test_ai_planner.py](tests/test_ai_planner.py#L153-L179), [test_ai_planner.py](tests/test_ai_planner.py#L196-L271)

## Next Steps

The planner sits mid-pipeline: it consumes candidate evidence and produces a draft that requires materialization and human sign-off before anything runs. Continue with:

- [Model Candidate Evidence Files](20-model-candidate-evidence-files) — the input contract the planner consumes
- [Pre-Run Approval Bundles](22-pre-run-approval-bundles) — where `approval prepare` resolves `pixi.lock`, builds the execution manifest, and assembles the reviewable bundle
- [Scientific Review Gate](23-scientific-review-gate) — the post-run accept/tune/reject decision layer
