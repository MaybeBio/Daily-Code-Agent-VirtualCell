

Model candidate evidence files are the versioned JSON artifacts through which discovery agents hand model findings to the AI integration planner. Each file records *what is known* about a candidate single-cell foundation model — its provenance, paper, repository, and weight links — while explicitly declaring what remains unknown. They are **evidence only**: not install recipes, and not approval to run any job. This page dissects the file format, its validation contract, security gates, and the tooling that surrounds it.

## Position in the Governance Pipeline

The candidate file is the first *machine-consumable* artifact in the agentic governance chain. The discovery agent produces it autonomously; everything downstream is gated by progressively stronger human oversight. This separation is deliberate — the candidate captures *discovery facts*, while installation planning, execution, and publication each live in their own later contracts.

```mermaid
flowchart LR
    A["Discovery Agent<br/>(docs/agent.py)"] -->|"writes one JSON<br/>per new model"| B["Model Candidate<br/>Evidence File"]
    B --> C{"scfm-eval candidate validate<br/>(stdlib-only checks)"}
    C -->|"pass: SHA-256<br/>fingerprint issued"| D["AI Integration Planner<br/>scfm-eval plan"]
    C -->|"CandidateValidationError"| B
    D --> E["Planning Contract"]
    E --> F["Pre-Run Approval Bundle"]
    F --> G["Approved Execution"]
    G --> H["Scientific Review Gate"]
```

The discovered evidence is intentionally sparse: bad or private links are left unresolved rather than invented, and the planner must later pin an exact repository commit and resolve immutable weight files with checksums. Human approval only begins at the planning and execution stages, never at discovery time.

Sources: [docs/candidates/README.md](docs/candidates/README.md#L1-L9), [docs/integration/model-candidates.md](docs/integration/model-candidates.md#L1-L5), [docs/discovery-agent.md](docs/discovery-agent.md#L14-L23), [docs/discovery-agent.md](docs/discovery-agent.md#L35-L40)

## Anatomy of an Evidence File

Every candidate file conforms to schema `scfm_eval.model_candidate` version `1.0.0`. Production evidence written by the discovery agent lands in date-stamped folders under `docs/candidates/YYYY-MM-DD/`, named `{candidate_id}-{12-hex-suffix}.json`, while `examples/models/candidates/scgpt.json` serves as the canonical hand-written reference. The table below maps each top-level field to its role:

| Field | Required | Constraint | Purpose |
|---|---|---|---|
| `schema` | Yes | `name` + `version` pinned exactly | Version guard against format drift |
| `candidate_id` | Yes | Lowercase id syntax, ≤128 chars | Stable machine identifier |
| `discovered_at` | Yes | RFC 3339 timestamp **with timezone** | When the find occurred |
| `discovery` | Yes | `agent`, `source_type`, `confidence` (0–1) | Who found it, how, and how confident |
| `model` | Yes | `name` required, `summary` optional | Human-readable identity |
| `sources` | Yes | ≥1 of paper / repository / weights | Verifiable provenance links |
| `suggested_tasks` | Yes | Unique lowercase id-format strings | Candidate evaluation tasks |
| `unresolved_fields` | Yes | Array of names | Explicit worklist of gaps |
| `notes` | No | Free text | Context for the planner |

Nested enums are tightly constrained: `source_type` ∈ {scheduled_search, manual, citation, repository, other}; weight `kind` ∈ {checkpoint, tokenizer, vocabulary, config, archive, other}; weight `access` ∈ {public, gated, private, unknown}. The `discovery.source_url` is optional but, when present, must be a public HTTPS URL. A real production example — `docs/candidates/2026-12-07/cellgenomeai-f7aa32640ec3.json` — shows the agent declaring `"suggested_tasks": []` and pushing `evaluation_tasks`, `license_compatibility`, `immutable_repository_revision`, and `weight_file_checksums` into `unresolved_fields` rather than fabricating values.

> [!TIP]
> Notice how `unresolved_fields` acts as a machine-readable *deferred-decision log*. Downstream contracts can enumerate exactly which fields a discovery agent declined to guess — this is what makes sparse evidence safe to hand to an AI planner later.

Sources: [src/scfm_cancer_eval/schemas/model-candidate-v1.0.0.json](src/scfm_cancer_eval/schemas/model-candidate-v1.0.0.json#L6-L12), [src/scfm_cancer_eval/schemas/model-candidate-v1.0.0.json](src/scfm_cancer_eval/schemas/model-candidate-v1.0.0.json#L13-L112), [src/scfm_cancer_eval/onboarding/candidate.py](src/scfm_cancer_eval/onboarding/candidate.py#L16-L27), [examples/models/candidates/scgpt.json](examples/models/candidates/scgpt.json#L1-L48), [docs/candidates/2026-12-07/cellgenomeai-f7aa32640ec3.json](docs/candidates/2026-12-07/cellgenomeai-f7aa32640ec3.json#L1-L44), [docs/integration/model-candidates.md](docs/integration/model-candidates.md#L9-L22)

## The Versioned Contract: Dual-Layer Enforcement

The format is enforced through two synchronized layers. The **packaged JSON Schema** (`schemas/model-candidate-v1.0.0.json`, draft 2020-12) is exposed to external producers via `model_candidate_schema()`, so discovery agents can validate before submitting. The **runtime validator** (`validate_model_candidate()` in `candidate.py`) independently re-checks every rule using only the Python standard library — deliberately avoiding JSON-Schema library dependencies so validation works inside minimal CI environments. The test suite even asserts that the packaged schema and the runtime contract stay aligned with the shipped example.

```mermaid
flowchart TD
    subgraph Producer["Producer side"]
        J["Candidate JSON"] --> PS["Packaged JSON Schema<br/>model_candidate_schema()"]
    end
    subgraph Consumer["Consumer side"]
        J2["Candidate JSON"] --> RV["validate_model_candidate()<br/>stdlib re-validation"]
        RV -->|"errors accumulate"| CVE["CandidateValidationError<br/>(all violations listed)"]
        RV -->|"clean"| MC["ModelCandidate<br/>(frozen dataclass)"]
    end
    PS -.->|"same rules"| RV
```

Validation is **strictly additive-error**: rather than failing on the first problem, the validator collects every violation into a single `CandidateValidationError` message with JSON-path-qualified locations (e.g., `$.discovery.confidence must be a number from 0 to 1`). Unknown top-level fields are rejected outright — `additionalProperties: false` in the schema, mirrored by `_known_fields()` at runtime — and any schema version other than `1.0.0` is refused. The documented evolution policy is simple: add a new version if the format needs to change, never mutate the old one.

Sources: [src/scfm_cancer_eval/onboarding/candidate.py](src/scfm_cancer_eval/onboarding/candidate.py#L37-L46), [src/scfm_cancer_eval/onboarding/candidate.py](src/scfm_cancer_eval/onboarding/candidate.py#L305-L365), [src/scfm_cancer_eval/schemas/model-candidate-v1.0.0.json](src/scfm_cancer_eval/schemas/model-candidate-v1.0.0.json#L158-L161), [docs/integration/model-candidates.md](docs/integration/model-candidates.md#L45-L61), [tests/test_model_candidate.py](tests/test_model_candidate.py#L86-L97)

## Built-in Safety Gates

Because candidate files are produced by LLM-driven web-search agents, the contract treats every link as untrusted input. The `_public_https_url()` validator performs four independent checks on each URL, and the test suite proves each one with adversarial payloads:

| Gate | Rejected input example | Rationale |
|---|---|---|
| HTTPS-only | `http://...` | Prevents insecure transport |
| No embedded credentials | `https://user:secret@host/...` | Blocks secret leakage in evidence |
| Public hostname only | `https://localhost/private` | Blocks loopback targets |
| Global IP addresses only | Private/reserved address literals | SSRF-style internal-network probes |

Beyond URL safety, structural completeness is enforced: at least one paper, repository, or weight source must be present (an entirely null `sources` object is invalid), `confidence` must be within `[0, 1]` with booleans explicitly excluded, `discovered_at` must carry timezone information, and duplicate entries in `suggested_tasks` or `sources.weights` URLs are rejected. Malformed enum values (e.g., a list where a string is expected) produce clean error messages instead of crashes — a resilience property the tests verify explicitly.

> [!TIP]
> The zero-network guarantee matters operationally: `validate_model_candidate()` performs no downloads and no DNS lookups — every check is local string and stdlib parsing. GitHub automation workflows therefore validate candidates *without installing any scientific dependencies*, keeping the discovery pipeline cheap and hermetic.

Sources: [src/scfm_cancer_eval/onboarding/candidate.py](src/scfm_cancer_eval/onboarding/candidate.py#L96-L119), [src/scfm_cancer_eval/onboarding/candidate.py](src/scfm_cancer_eval/onboarding/candidate.py#L285-L303), [tests/test_model_candidate.py](tests/test_model_candidate.py#L113-L137), [tests/test_model_candidate.py](tests/test_model_candidate.py#L139-L163), [docs/discovery-agent.md](docs/discovery-agent.md#L31-L33)

## Canonical Fingerprints and Immutability

Once validated, a candidate is wrapped in `ModelCandidate` — a **frozen dataclass** whose integrity rests on canonical JSON serialization. On construction, the payload is re-serialized with sorted keys, compact separators, `ensure_ascii=False`, and finite-value enforcement; the SHA-256 of that canonical text becomes the read-only `fingerprint` property (64 hex characters). Because canonicalization erases key order and whitespace differences, two byte-different but semantically identical files always produce the same fingerprint — a property the tests verify by comparing payloads before and after key reordering.

```mermaid
flowchart LR
    P["Raw payload dict"] --> V["validate_model_candidate"]
    V --> C["Canonical JSON<br/>(sort_keys, compact)"]
    C --> H["SHA-256 → fingerprint"]
    C --> D["to_dict() → fresh copy<br/>(mutations stay isolated)"]
    D --> P2["Planner input"]
```

`to_dict()` deliberately returns a *fresh* object parsed from the canonical text, so a downstream consumer mutating the returned dict cannot corrupt the fingerprint or the frozen candidate instance. This gives the planner a stable reference value: the same fingerprint can be echoed into later planning artifacts to prove that the plan was derived from exactly this evidence.

Sources: [src/scfm_cancer_eval/onboarding/candidate.py](src/scfm_cancer_eval/onboarding/candidate.py#L367-L420), [tests/test_model_candidate.py](tests/test_model_candidate.py#L99-L111)

## Producing Evidence: The Discovery Agent Workflow

Two scripts write candidate files: `docs/agent.py`, an OpenAI web-search agent run on a schedule, and `docs/agent_claude.py`, a manual Anthropic fallback. Each run emits two artifact families — the public catalog (`docs/models.json` / `docs/models.html`) and one evidence card per *new* model under `docs/candidates/YYYY-MM-DD/`. The separation of concerns is explicit in the evidence notes: catalog classifications remain in `docs/models.json`, while candidate files carry only what the integration planner needs. Crucially, the catalog may list a model even when fields are missing, but candidate files never invent links — gaps go to `unresolved_fields`.

GitHub automation (`.github/workflows/update.yml`) runs the OpenAI agent every three days, with `update_claude.yml` as a manual fallback; the repository instructs running only one scheduled provider to avoid double-writing the catalog. The dated folder structure visible in `docs/candidates/` — spanning `2026-10-04` through `2026-12-07` with 3–5 candidates per batch — reflects this scheduled cadence directly.

Sources: [docs/discovery-agent.md](docs/discovery-agent.md#L1-L23), [docs/discovery-agent.md](docs/discovery-agent.md#L25-L33), [docs/candidates/2026-12-07/cellgenomeai-f7aa32640ec3.json](docs/candidates/2026-12-07/cellgenomeai-f7aa32640ec3.json#L39-L40), [docs/candidates/README.md](docs/candidates/README.md#L1-L9)

## Validating a Candidate

Validation is available at two levels. The CLI command performs the full contract check and prints identity plus fingerprint, exit code 0 on success:

```bash
scfm-eval candidate validate examples/models/candidates/scgpt.json
```

| Output line | Meaning |
|---|---|
| `Valid candidate: scgpt` | Contract passed; stable id echoed |
| `Model: scGPT` | Human-readable model name |
| `Fingerprint: sha256:<64 hex>` | Canonical content digest |

Failures surface as a `ValueError` routed through the CLI's parser error path, printing the accumulated violation list. The Python API mirrors this with `load_model_candidate(path)`, which reads, validates, and returns the immutable `ModelCandidate`; `candidate.candidate_id`, `candidate.model_name`, and `candidate.fingerprint` expose the same identity triple programmatically, and `to_dict()` hands the planner a working copy. Both paths are covered end-to-end by tests, including the exact stdout assertions for CLI success.

Sources: [src/scfm_cancer_eval/cli.py](src/scfm_cancer_eval/cli.py#L136-L147), [src/scfm_cancer_eval/cli.py](src/scfm_cancer_eval/cli.py#L492-L500), [src/scfm_cancer_eval/onboarding/candidate.py](src/scfm_cancer_eval/onboarding/candidate.py#L417-L420), [docs/integration/model-candidates.md](docs/integration/model-candidates.md#L24-L43), [tests/test_model_candidate.py](tests/test_model_candidate.py#L165-L177)

## From Evidence to an Integration Plan

The candidate file's lifecycle ends at the planner boundary. The CLI's `plan` command accepts a validated candidate JSON as its first argument and forwards its canonical `to_dict()` payload to a selected AI provider, which then produces a proposal-only integration plan. Everything the candidate left open — pinned commits, checksums, license compatibility, GPU memory estimates — becomes the planner's required work, and the planner output flows onward through planning contracts, approval bundles, execution, and review.

To continue through the governance chain, read the upstream producer in [Discovery Agent and Model Catalog](19-discovery-agent-and-model-catalog), then follow the consumed evidence into [AI Integration Planner](21-ai-integration-planner), and continue with [Pre-Run Approval Bundles](22-pre-run-approval-bundles) and [Scientific Review Gate](23-scientific-review-gate). The broader integration-stage documentation lives in [Integration Agent](docs/integration/README.md) alongside the format reference you just explored.
