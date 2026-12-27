

This page documents the automated discovery layer of scfm-benchscope: two scheduled LLM agents that scan the literature for new single-cell foundation models, maintain a public catalog (`docs/models.json` → `docs/models.html`), and emit structured evidence files under `docs/candidates/`. Discovery is deliberately the *narrowest* stage of the agentic governance pipeline — it finds and records models, but never installs packages, downloads weights, or runs evaluations. Everything downstream (planning, approval, execution, review) begins from the evidence it leaves behind.

## Position in the Governance Pipeline

The discovery agent is the automated front door of the model governance flow. It runs without human interaction and produces two artifact families: the human-browsable catalog and the machine-readable candidate cards. The candidate cards — not the catalog — are what the integration pipeline consumes. The catalog is a classification record ("what exists in the field"); the candidate is an evidence contract ("what we verified about this one model").

```mermaid
flowchart LR
    A["GitHub Actions schedule<br/>update.yml · every 3 days"] --> B["Discovery Agent<br/>docs/agent.py"]
    B --> C["Public catalog<br/>docs/models.json + models.html"]
    B --> D["Candidate evidence<br/>docs/candidates/YYYY-MM-DD/*.json"]
    D --> E["AI Integration Planner"]
    E --> F["Pre-Run Approval"]
    F --> G["Approved Execution"]
    G --> H["Scientific Review Gate"]
    style B fill:#e8f4fd,stroke:#2196f3
    style C fill:#e8f4fd,stroke:#2196f3
    style D fill:#e8f4fd,stroke:#2196f3
```

The discovery stage ends at the boundary of the blue nodes: no network access beyond web search, no installs, no runs. Human approval explicitly starts *later*, at planning time, not at discovery time. The module `src/scfm_cancer_eval/discovery.py` opens with a one-line self-description: a "small bridge from the existing catalog agent to model candidates" — that bridge role is the architectural key to this subsystem.

Sources: [discovery-agent.md](docs/discovery-agent.md#L1-L9), [discovery.py](src/scfm_cancer_eval/discovery.py#L1), [discovery-agent.md](docs/discovery-agent.md#L45-L46), [README.md](docs/integration/README.md#L11-L12)

## The Two Scheduled Agents

Two functionally parallel scripts drive discovery, differing in provider and search strictness. `docs/agent.py` is the OpenAI scheduled agent; `docs/agent_claude.py` is the Anthropic fallback. Both cap each run at 15 new models and share the same downstream bridge (`export_candidate_records`) and HTML renderer.

| Dimension | `docs/agent.py` (OpenAI) | `docs/agent_claude.py` (Anthropic) |
|---|---|---|
| Model | `gpt-4o-search-preview` with `web_search_options` | `claude-sonnet-4-20250514` with `web_search_20250305` tool |
| Inclusion policy | Adds all found models, even with missing GitHub/weights URLs | Skips models missing either `github_url` or `weights_url` |
| Enrichment pass | Dedicated second web-search call per model missing URLs | None — strict rules enforce completeness up front |
| JSON robustness | Brace-scan repair + truncation recovery (`try_repair_json`) | Fence-stripping + array extraction only |
| Agent identity in candidates | `openai-discovery` | `anthropic-discovery` |
| Scheduling | `.github/workflows/update.yml`, every three days | Documented as manual fallback (`ANTHROPIC_API_KEY`) |

Both prompts share the same search strategy: ten fixed keyword angles spanning scRNA-seq, ATAC, spatial transcriptomics, perturbation, and cross-species models, an explicit exclusion list of names already in the catalog, and per-model hunting instructions for paper, GitHub, HuggingFace, and Zenodo/Figshare sources. Both force `benchmarked=False` on every merged row — that flag is reserved for the research team and is never overwritten by an agent.

Sources: [agent.py](docs/agent.py#L1-L8), [agent.py](docs/agent.py#L24-L43), [agent_claude.py](docs/agent_claude.py#L33-L53), [agent.py](docs/agent.py#L314-L348), [agent_claude.py](docs/agent_claude.py#L211-L220), [discovery-agent.md](docs/discovery-agent.md#L35-L40)

### The Run Loop

Each run follows four phases: load, search, merge, render — with candidate export woven into the merge phase.

```mermaid
flowchart TD
    S["[1/4] Load catalog<br/>docs/models.json"] --> T["[2/4] Web-search call<br/>10 keyword angles + known-name exclusion"]
    T --> U{"JSON array<br/>parses cleanly?"}
    U -- "no (OpenAI agent)" --> V["try_repair_json:<br/>brace scan + truncation recovery"]
    U -- yes --> W["URL enrichment pass<br/>(OpenAI agent only):<br/>second search per incomplete model"]
    V --> W
    W --> X["[3/4] Merge:<br/>dedupe by lowercase name,<br/>apply FIELD_DEFAULTS,<br/>force benchmarked = false"]
    X --> Y["Save catalog<br/>docs/models.json"]
    X --> Z["Export candidate records<br/>via discovery bridge"]
    Y --> H["[4/4] Render models.html<br/>from template.html"]
    Z --> C["docs/candidates/YYYY-MM-DD/*.json"]
```

The repair routine is worth noting for anyone extending the agent: rather than failing on a malformed LLM response, `try_repair_json` walks the raw text, balances braces, attempts per-object JSON parses, and can even salvage individual objects with trailing-comma fixes before falling back to truncating at the last complete object.

Sources: [agent.py](docs/agent.py#L362-L412), [agent.py](docs/agent.py#L143-L189), [agent.py](docs/agent.py#L222-L259), [agent_claude.py](docs/agent_claude.py#L246-L284)

## The Public Model Catalog

The catalog is a flat JSON array at `docs/models.json` — one object per model — rendered into a static, filterable page at `docs/models.html` by substituting placeholders (`__MODELS_JSON__`, `__UPDATED_AT__`, `__TOTAL_COUNT__`) in `docs/template.html`. Each row mixes bibliographic, link, and pretraining-taxonomy fields:

| Field group | Fields | Example (scGPT row) |
|---|---|---|
| Bibliography | `paper_title`, `status`, `journal`, `year`, `paper_url` | Nature Methods, 2024 |
| Access | `github_url`, `weights_url`, `weights_size`, `has_github`, `has_weights` | HuggingFace `bowang-lab/scGPT`, ~1.5 GB |
| Scope | `modalities`, `category`, `domain` | `["scRNA-seq","ATAC-seq","Protein"]`, `"FM"` |
| Pretraining taxonomy | `architecture`, `loss_functions`, `prior_knowledge`, `prior_knowledge_detail` | GPT, Autoregressive + Masked Gene Modelling, `["None"]` |
| Provenance | `added_date`, `source`, `confidence`, `benchmarked` | `web-search-agent` or curated source list |

The `benchmarked` flag is the catalog's single curated field: manually set to `true` only for models actually evaluated by this benchmark suite, and never touched by the agents. The rendered HTML embeds the full catalog as JSON inside a `<script>` block, so the agent serializes through `safe_json_for_html`, which escapes `<`, `>`, and `&` into `\u003c`, `\u003e`, `\u0026` — preventing a malicious model description from closing the script tag and injecting markup into the published page.

Sources: [models.json](docs/models.json#L1-L46), [agent.py](docs/agent.py#L351-L359), [discovery.py](src/scfm_cancer_eval/discovery.py#L30-L37), [agent.py](docs/agent.py#L115-L127)

> [!TIP]
> The catalog and the candidate files answer different questions. `models.json` keeps the full classification taxonomy (architecture, loss functions, prior knowledge) for the comparison website; candidate files deliberately drop it. The bridge even writes an explicit note that "Catalog classifications remain in docs/models.json" — so treat the catalog as the browsing layer and candidates as the contract layer.

## The Candidate Bridge: From Catalog Row to Evidence File

`src/scfm_cancer_eval/discovery.py` is the only connection between the LLM agents and the validated onboarding contracts. Its core function, `catalog_model_to_candidate`, translates one catalog row into a `scfm_eval.model_candidate` payload under a strict "do not invent missing evidence" rule, while `export_candidate_records` writes the resulting files idempotently.

The translation applies three deliberate transformations:

1. **URL triage.** Every incoming link passes `_public_https`, which accepts only absolute HTTPS URLs on public hostnames — rejecting credentials-in-URL, `localhost`/`.local`, and non-global IP addresses. A failed link is not repaired or guessed; it simply becomes absent, and its absence is recorded in `unresolved_fields` (e.g., `repository_url`, `weights_url`).
2. **Evidence minimization.** Weights links become a single entry with `access: "unknown"` and a note that the integration planner must resolve exact files and checksums. The always-unresolved set is `evaluation_tasks`, `license_compatibility`, plus `immutable_repository_revision` (when a repo exists) and `weight_file_checksums` — encoding the fact that discovery can never pin revisions or checksums.
3. **Confidence derivation.** If the agent reported a numeric confidence in [0, 1] it is kept; otherwise a heuristic floor is computed as `0.35 + 0.2 × source_count` (capped at 0.95), where sources are the paper, repository, and weights links that survived triage.

Sources: [discovery.py](src/scfm_cancer_eval/discovery.py#L86-L177), [discovery.py](src/scfm_cancer_eval/discovery.py#L40-L64), [discovery.py](src/scfm_cancer_eval/discovery.py#L75-L83), [discovery.py](src/scfm_cancer_eval/discovery.py#L131-L141)

### Idempotent, Atomic Export

`export_candidate_records` writes one file per model to `docs/candidates/<discovery-date>/{candidate_id}-{fingerprint[:12]}.json`. Candidate IDs are slugs derived from the model name (`New Cell Model` → `new-cell-model`), with a SHA-256-suffix fallback for names that normalize to nothing. Writes are atomic — a `NamedTemporaryFile` + `os.replace` with `fsync` — and re-running the same batch never overwrites or duplicates: pre-existing paths are reported in the `existing` bucket of the returned `CandidateExport` (written / existing / errors tuples), while per-model validation failures surface as strings in `errors` without aborting the batch.

Sources: [discovery.py](src/scfm_cancer_eval/discovery.py#L207-L250), [discovery.py](src/scfm_cancer_eval/discovery.py#L67-L72), [discovery.py](src/scfm_cancer_eval/discovery.py#L180-L204), [discovery.py](src/scfm_cancer_eval/discovery.py#L23-L27)

## The Model Candidate Contract

Every exported file validates against a versioned schema, `scfm_eval.model_candidate` v1.0.0, whose JSON Schema ships inside the package (`scfm_cancer_eval/schemas/model-candidate-v1.0.0.json`) so discovery producers can validate offline. The frozen `ModelCandidate` dataclass wraps the payload, computes a SHA-256 fingerprint over its canonical JSON (sorted keys, compact separators), and exposes `to_dict()` for handoff to the planner.

The example below, produced by a real scheduled run, shows the shape: provenance block, minimized sources, and an honest gap list.

```json
{
  "candidate_id": "cellgenomeai",
  "discovered_at": "2026-12-07T21:24:33.695748Z",
  "discovery": {
    "agent": "openai-discovery",
    "confidence": 0.8,
    "source_type": "scheduled_search",
    "source_url": "https://www.biorxiv.org/content/early/2025/06/15/2025.06.12.547919"
  },
  "model": { "name": "CellGenomeAI", "summary": "…transformers to integrate scRNA-seq and ATAC-seq data…" },
  "sources": {
    "paper":    { "title": "…", "url": "https://www.biorxiv.org/…" },
    "repository": { "url": "https://github.com/researcher123/CellGenomeAI" },
    "weights":  [ { "access": "unknown", "kind": "checkpoint", "url": "https://huggingface.co/researcher123/CellGenomeAI" } ]
  },
  "unresolved_fields": [
    "evaluation_tasks", "license_compatibility",
    "immutable_repository_revision", "weight_file_checksums"
  ]
}
```

Validation is a pure, offline operation — the docstring states it performs no network access — and enforces a known-fields-only policy at every level:

| Rule | Enforcement |
|---|---|
| Schema identity | `schema.name` must be `scfm_eval.model_candidate`, `schema.version` must be `1.0.0` |
| Identifier | `candidate_id`: lowercase id syntax, ≤ 128 chars |
| Timestamp | `discovered_at`: RFC 3339 with timezone |
| Provenance | `discovery.source_type` ∈ {scheduled_search, manual, citation, repository, other}; `confidence` ∈ [0, 1] (booleans rejected) |
| URLs | Public HTTPS only; no embedded credentials; no localhost/`.local`/private-reserved IP targets |
| Sources | At least one of paper, repository, or weights must be present |
| Weights entries | `kind` ∈ {checkpoint, tokenizer, vocabulary, config, archive, other}; `access` ∈ {public, gated, private, unknown}; no duplicate URLs |
| Lists | `suggested_tasks` and `unresolved_fields` must be unique text arrays |

Invalid payloads raise `CandidateValidationError` with the full error list — this is what populates the `errors` bucket during export. You can validate any candidate by hand with `scfm-eval candidate validate <file>` or programmatically via `load_model_candidate`.

Sources: [candidate.py](src/scfm_cancer_eval/onboarding/candidate.py#L16-L35), [candidate.py](src/scfm_cancer_eval/onboarding/candidate.py#L310-L336), [candidate.py](src/scfm_cancer_eval/onboarding/candidate.py#L381-L419), [cellgenomeai-f7aa32640ec3.json](docs/candidates/2026-12-07/cellgenomeai-f7aa32640ec3.json#L1-L43), [model-candidates.md](docs/integration/model-candidates.md#L9-L44)

## Security and Integrity Guarantees

Because discovery output is LLM-generated and published automatically, the subsystem layers several defensive mechanisms:

- **SSRF-resistant link triage** — both the bridge (`_public_https`) and the contract validator (`_public_https_url`) reject credential-bearing, localhost, and private/reserved-address URLs, so a hallucinated or malicious link cannot become a fetch target downstream.
- **XSS-safe HTML embedding** — `safe_json_for_html` escapes script-terminating sequences before template substitution; the test suite pins this with a literal `</script><script>unsafe()</script>` payload.
- **No invented evidence** — missing links become `unresolved_fields` entries rather than placeholders; the test suite asserts that a `localhost` GitHub link and an `http://` weights link degrade to absent sources plus unresolved markers, never to fabricated values.
- **Curated-field immutability** — both agents force `benchmarked = false` and the Claude agent's prompt marks it "set manually by the research team"; a discovered model can never self-declare benchmark status.
- **Atomic, idempotent persistence** — tempfile + `os.replace` writes and fingerprinted filenames mean reruns cannot corrupt or duplicate evidence.

Sources: [discovery.py](src/scfm_cancer_eval/discovery.py#L40-L64), [candidate.py](src/scfm_cancer_eval/onboarding/candidate.py#L93-L112), [discovery.py](src/scfm_cancer_eval/discovery.py#L30-L37), [agent_claude.py](docs/agent_claude.py#L111-L119), [discovery.py](src/scfm_cancer_eval/discovery.py#L180-L204)

## Running Discovery Locally

To reproduce a scheduled run on your machine, you need only an LLM API key and an editable install of the package without scientific dependencies — candidate validation uses the Python standard library alone.

```bash
export OPENAI_API_KEY=sk-...          # or ANTHROPIC_API_KEY for the fallback
python -m pip install "openai>=1.76.0"
python -m pip install --no-deps -e .
python docs/agent.py                  # or: python docs/agent_claude.py
```

Both scripts guard against a missing key and exit non-zero before doing any work. A run appends to `docs/models.json`, writes new candidate files under today's date folder, and re-renders `docs/models.html`. Note the operational constraint from the docs: run only **one** scheduled provider (the OpenAI workflow), because two agents writing the catalog concurrently would produce double entries.

Sources: [discovery-agent.md](docs/discovery-agent.md#L11-L21), [agent.py](docs/agent.py#L415-L419), [agent_claude.py](docs/agent_claude.py#L301-L306), [discovery-agent.md](docs/discovery-agent.md#L23-L33), [discovery-agent.md](docs/discovery-agent.md#L37-L40)

## Verifying the Contract with Tests

`tests/test_discovery_agent.py` pins the bridge behavior — including verifying that the real OpenAI agent script imports and uses the bridge without ever making an API call (by stubbing the `openai` module):

| Test | Behavior pinned |
|---|---|
| `test_translates_catalog_row_without_creating_execution_details` | Catalog row → candidate with correct id, confidence passthrough, `access: "unknown"` weights, unresolved revision/checksum fields; no `architecture` or `commands` invented |
| `test_invalid_or_private_links_become_unresolved_evidence` | `localhost` and `http://` links degrade to `None`/empty sources plus `repository_url`/`weights_url` unresolved markers |
| `test_exports_immutable_date_partitioned_records` | Second identical export writes nothing, reports `existing`; files land under the discovery-date folder |
| `test_html_json_escapes_script_terminators` | `</script>` and `&` are escaped in HTML embedding |
| `test_existing_openai_agent_uses_bridge_without_api_call` | `docs/agent.py` `merge_models`/`render_html` run with a stubbed OpenAI client, applying defaults and escaping |

Sources: [test_discovery_agent.py](tests/test_discovery_agent.py#L34-L109), [test_discovery_agent.py](tests/test_discovery_agent.py#L111-L145)

## Where Discovery Ends

Discovery's output is intentionally inert: candidate files are "evidence only — not install recipes and not approval to run a job." The governance chain continues when a human picks a candidate up:

- Inspect and validate the evidence format in [Model Candidate Evidence Files](20-model-candidate-evidence-files)
- Generate a workspace draft with [AI Integration Planner](21-ai-integration-planner)
- Lock packages and budget via [Pre-Run Approval Bundles](22-pre-run-approval-bundles)
- Close the loop with human judgment in [Scientific Review Gate](23-scientific-review-gate)
