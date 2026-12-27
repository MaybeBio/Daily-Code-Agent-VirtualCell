

Every evaluation run in scfm-benchscope terminates in a single, self-describing artifact: a `results.json` file written into the run's output directory. This page explains the contract that governs that file — the `scfm_eval.results` v1.1.0 schema, how the envelope is assembled from raw run artifacts, how provenance is captured, and why writes are validated and atomic before touching disk. The design goal is explicit: a results file written today must remain interpretable by reporting tools, notebooks, and external automation months later, without access to the original working tree.

## The results-v1.1.0 Envelope

The contract is defined twice, deliberately: once as a packaged JSON Schema document for external validators, and once as a runtime validator inside the package. The envelope requires seven top-level members — `schema`, `run`, `provenance`, `inputs`, `artifacts`, `evaluations`, and `timing` — and sets `additionalProperties: true` at every level. This is an **open-world contract**: consumers may rely on the required fields forever, while producers may attach extra metadata without breaking validation or forcing a version bump.

The `schema` block pins identity through JSON Schema `const` assertions — `name` must be exactly `"scfm_eval.results"` and `version` exactly `"1.1.0"` — so a reader can dispatch on the version before interpreting anything else. The `run` block carries `run_id`, `status`, and `errors`, establishing per-run identity and outcome independently of any filesystem naming convention.

Sources: [results-v1.1.0.json](/src/scfm_cancer_eval/schemas/results-v1.1.0.json#L1-L75), [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L14-L16)

```mermaid
flowchart LR
    A[Raw run artifacts<br/>cv/*_cv_metrics.csv<br/>cls_metrics_*.csv<br/>embedding_bootstrap_runs.csv<br/>metrics.json legacy] --> B[build_results_json<br/>envelope assembly]
    C[run_summary.json<br/>resolved_config.yaml] --> B
    D[Provenance probes<br/>git rev-parse HEAD<br/>git status --porcelain<br/>python version<br/>PIXI_ENVIRONMENT] --> B
    B --> E[validate_results_payload]
    E -- valid --> F[Atomic write<br/>temp + fsync + os.replace]
    F --> G[results.json]
    G --> H[RunResult.from_path<br/>public API]
    G --> I[Reporting / collection]
```

The diagram above assumes familiarity with the runner described in [Experiment Runner Pipeline](7-experiment-runner-pipeline); here it is shown only from the artifacts-outward perspective. The assembly step is centralized in one function so that every producer of results — the live runner and any retrospective rebuild tool — constructs byte-compatible envelopes.

Sources: [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L376-L396)

## Dual-Layer Validation: Packaged Schema and Runtime Guard

Validation happens on both write and read. `write_results_json` calls `validate_results_payload` before opening any file, and `read_results_json` validates by default, so a corrupt or foreign payload cannot silently enter downstream processing. The runtime validator mirrors the JSON Schema's required structure — schema name/version constants, non-empty `run_id` and `status`, list-typed `errors`, and per-evaluation checks on `kind`, `variant`, `split`, `aggregate.metrics`, and `folds` — but raises a single `ResultsValidationError` that aggregates **all** violations into one message with JSON-Path-style locations (`$.run.run_id`, `$.evaluations[0].aggregate.metrics`). This makes failure diagnosis a single read rather than an iterative fix-validate loop.

A dedicated test pins the packaged JSON Schema file to the runtime constants, preventing the two layers from drifting apart during refactors. Because the schema file is loaded via `importlib.resources` from inside the installed package, external validators receive exactly the contract the runtime enforces.

Sources: [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L27-L87), [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L472-L510), [test_results_contract.py](/tests/test_results_contract.py#L108-L123)

## Anatomy of an Evaluation Record

Each entry in `evaluations` is a self-contained result unit with a stable identity tuple: `kind` (`embedding` or `classification`), `variant` (`base`, `subsample_repeated`), and `split` (`all`, `cv`, `test`). The `aggregate` object holds `metrics` and, when dispersion was computed, optional `metrics_std` and `metrics_median` keys. Per-fold detail lives in the `folds` array.

| Field | Type | Role |
|---|---|---|
| `kind` | string | Benchmark family: `embedding` or `classification` |
| `variant` | string | Evaluation protocol: `base` or `subsample_repeated` (bootstrap) |
| `split` | string | Data slice: `all`, `cv`, `test` |
| `target` | object | Evaluation anchor, e.g. `{"embedding_key": "X_test"}` |
| `aggregate` | object | `metrics` plus optional `metrics_std` / `metrics_median` |
| `folds` | array | `FoldResult` records: fold index, metrics, optional seed and label |
| `status` / `errors` | string / array | Per-evaluation outcome, decoupled from run-level status |

Three producers feed this array. The legacy embedding metrics dictionary from `metrics.json` becomes a `kind="embedding", variant="base"` record. A bootstrap CSV (`embedding_bootstrap_runs.csv`) is parsed into a `variant="subsample_repeated"` record with per-run folds and mean/std/median aggregates. Classification metrics come from either `cv/*_cv_metrics.csv` files (parsed per fold, split `cv`) or flat `cls_metrics_*.csv` files (split `test`). All numeric values pass through a coercion helper that unwraps NumPy/Pandas scalars to plain JSON numbers, so no run can emit unserializable payloads.

Sources: [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L150-L189), [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L196-L269), [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L285-L373), [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L435-L458)

## Provenance Capture

The `provenance` object answers "exactly what code and environment produced this number?" at read time. It records four things: the package version from the `SCFM_EVAL_VERSION` environment variable, a **git snapshot** (`commit` plus a `dirty` flag derived from `git status --porcelain`), the Python version and platform string, and the active pixi environment name. The git probe is deliberately failure-tolerant — if git is unavailable or the directory is not a repository, it returns an empty object rather than aborting the run. This means provenance is best-effort by design: a missing field signals "unknowable in this environment," never a corrupted run.

Sources: [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L90-L111), [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L408-L416)

> [!TIP]
> The `dirty` flag is the field that saves forensic debugging: a `commit` hash alone proves nothing if uncommitted edits were live during the run. When comparing results across machines, check `provenance.git.dirty` before treating two commits as equivalent.

## Input Fidelity and the Resolved Configuration

The `inputs` object freezes the complete experimental context: paths to the source and resolved config files, the fully merged `dataset`, `embedding`, and `task` configuration dictionaries, and the RNG seed. Critically, the entire resolved configuration is embedded inline in `inputs.config.resolved_config` when available — a run's results are therefore interpretable without access to the original YAML chain or the [YAML Composition System](8-yaml-composition-system). Seed capture at the envelope level complements per-fold seeds recorded inside `folds` entries.

Sources: [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L417-L432), [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L460-L467)

## The Artifact Ledger

Rather than duplicating data, the `artifacts` object points at files that remain next to `results.json`: the run directory itself, plus `resolved_config.yaml`, `run_summary.json`, and the legacy `metrics.json` when they exist. The ledger only includes files verified present at assembly time, so it doubles as a **manifest of what a consumer may expect** on disk. Per-evaluation `artifacts` entries (e.g., `cv_metrics` tables) follow the same `{name, path}` convention, keeping references relative to the run directory.

Sources: [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L272-L282), [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L427-L431)

## Atomic Write Semantics

`write_results_json` implements validate-then-atomic-replace. The payload is validated first; only then is it serialized into a hidden sibling temp file (`.{name}.*.tmp`), flushed and `fsync`'d, and moved into place with `os.replace`. Two failure modes are covered by tests: an invalid payload leaves the previous results file byte-identical on disk, and a non-JSON-serializable payload triggers cleanup of the temp file with no partial state remaining. The runner test additionally proves that a write failure (simulated disk-full `OSError`) propagates out of the experiment's report-writing step rather than being swallowed — a silent success with no results file would be worse than a loud failure.

Sources: [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L472-L501), [test_results_contract.py](/tests/test_results_contract.py#L54-L106), [test_results_contract.py](/tests/test_results_contract.py#L125-L162)

> [!TIP]
> Because validation precedes serialization, never mutate a loaded payload in place and call `write_results_json` on a path you cannot afford to lose — the atomic swap only protects you if the new payload validates. Treat `ResultsValidationError` as a signal to fix the payload, not to bypass validation via a raw `json.dump`.

## Post-Hoc Reconstruction and Bootstrap Refresh

Two functions support workflows that outlive the original process. `read_run_inputs_for_results_json` rebuilds the full `build_results_json` argument set from a finished run directory by re-reading `run_summary.json`, `resolved_config.yaml`, and legacy `metrics.json` — enabling envelope regeneration for runs predating the v1.1.0 format. `merge_embedding_bootstrap_into_results_json` refreshes an existing `results.json` in place: it drops any prior `embedding`/`subsample_repeated` evaluation, re-parses the bootstrap CSV, appends the fresh record, and back-fills the artifact ledger — all through the same validated atomic write path. This keeps the bootstrap extension described in [Benchmark Metrics Suite](11-benchmark-metrics-suite) incremental rather than requiring a full rerun.

Sources: [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L513-L566), [results_json.py](/src/scfm_cancer_eval/utils/results_json.py#L569-L609)

## Consuming Results Through RunResult

The public API surface wraps the envelope in a frozen `RunResult` dataclass. `RunResult.from_path` loads and validates a `results.json`, extracts the `run_id`, optionally cross-checks it against an expected value, and exposes `status` and `evaluations` as typed properties. The returned object also resolves conventional sibling paths — `metrics.json` and the containing output directory — so downstream consumers never re-derive file locations by string concatenation. This is the same object returned by the `evaluate` entry point documented in [Adapter Protocol and Evaluate API](13-adapter-protocol-and-evaluate-api).

Sources: [contracts.py](/src/scfm_cancer_eval/contracts.py#L56-L99), [contracts.py](/src/scfm_cancer_eval/contracts.py#L66-L90)

## Where Results Go Next

A validated `results.json` per run is the atomic unit; repository-level artifacts such as `results/classification.metrics.json` and `results/embedding.metrics.json` are aggregate collections built on top of it. The consumption side — collection, comparison tables, and HTML reports — is covered in [Reporting and Comparison Tools](15-reporting-and-comparison-tools). To see where the raw CSV/JSON inputs to the envelope originate, continue to [Experiment Runner Pipeline](7-experiment-runner-pipeline); for the governance-side schemas that share this validation philosophy (`model-candidate`, `execution-manifest`, `review-decision`), see [Model Candidate Evidence Files](20-model-candidate-evidence-files).
