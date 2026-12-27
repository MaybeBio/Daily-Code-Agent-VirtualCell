
![scFM BenchScope logo](https://github.com/marakeby/scfm-benchscope/blob/main/docs/assets/scfm-benchscope-logo.png?raw=true)

# Architecture Overview

This page explains how **scFM BenchScope** (`scfm-cancer-eval`) is structured as a system: the layers, the contracts that bind them, and the design decisions that make evaluations reproducible. It gives intermediate developers a mental map before diving into the engine internals — configuration composition, embedding extraction, metrics, and the agentic governance pipeline each get their own deep-dive page.

Sources: [pyproject.toml](pyproject.toml#L12-L16), [README.md](README.md#L6-L9)

## Design Principles: What Shapes This Architecture

Three principles drive nearly every structural decision in the codebase. **Reproducibility first**: every run pins its seed (`seed: int = 42` by default), writes the fully merged `resolved_config.yaml` to disk, and emits a validated `results.json` against a versioned schema (`results-v1.1.0`) so any historical run can be audited. **Contract-driven extensibility**: models integrate through a minimal runtime-checkable Protocol (`output_key` + `fit_transform(loader)`) rather than subclass inheritance requirements, meaning external packages can be benchmarked without forking the harness. **Dependency isolation**: each foundation model ships with a mutually incompatible scientific stack (old `transformers`, CUDA-specific PyTorch builds, git-only packages), so the architecture treats "one environment per model" as a first-class concern rather than an operational afterthought.

Sources: [api.py](src/scfm_cancer_eval/api.py#L23-L28), [contracts.py](src/scfm_cancer_eval/contracts.py#L15-L23), [pixi.toml](pixi.toml#L1-L10), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L99-L100)

## The Five Architectural Layers

The system decomposes into five layers with strictly decreasing abstraction, top to bottom: **entry points** (CLI and library API), **configuration composition** (YAML tree + merge engine), the **experiment runner** (sequential pipeline orchestrator), the **evaluation engine** (loaders, extractors, classifiers, metrics), and the **execution infrastructure** (Pixi environments, Docker images, governance gates). The public API deliberately keeps its import surface light — the heavyweight scientific stack (scanpy, torch, scIB) is only imported once an evaluation actually starts, which keeps `from scfm_cancer_eval import evaluate` cheap for downstream consumers.

```mermaid
flowchart TB
    subgraph L1["Layer 1 — Entry Points"]
        CLI["scfm-eval CLI<br/>(cli.py, 9 commands)"]
        API["evaluate() library API<br/>(api.py)"]
        PX["pixi run -e MODEL<br/>(run-exp task)"]
    end
    subgraph L2["Layer 2 — Configuration Composition"]
        YT["yaml/ tree<br/>datasets · models · tasks · exp · grids"]
        MG["exp_yaml_merge.py<br/>deep merge + cycle detection"]
    end
    subgraph L3["Layer 3 — Experiment Runner"]
        EX["Experiment.run()<br/>(run/run_exp.py)"]
    end
    subgraph L4["Layer 4 — Evaluation Engine"]
        DL["data/ loaders"]
        FE["features/ extractors"]
        MD["models/ classifiers"]
        EV["evaluation/ EmbeddingEvaluator"]
    end
    subgraph L5["Layer 5 — Infrastructure & Governance"]
        GOV["onboarding/ + discovery.py<br/>plan → approval → execute → review"]
        ENV["pixi named envs + scfm_docker/"]
    end
    CLI --> MG
    API --> MG
    PX --> CLI
    MG --> EX
    EX --> DL --> FE --> MD --> EV
    GOV -.gates.-> ENV
    ENV -.isolates.-> FE
    EV --> OUT["results.json · metrics.json · data.h5ad"]
```

Sources: [cli.py](src/scfm_cancer_eval/cli.py#L17-L27), [api.py](src/scfm_cancer_eval/api.py#L91-L96), [exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L50-L70), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L488-L503)

The component map below summarizes where each concern lives and its primary entry point — this table doubles as a navigation aid for the rest of the catalog:

| Layer | Location | Responsibility | Key entry point |
|---|---|---|---|
| Entry points | `cli.py`, `api.py` | CLI commands; `evaluate()` for installed adapters | `scfm-eval <command>` |
| Contracts | `contracts.py` | `ModelAdapter`, `EvaluationModelConfig`, `RunResult` | `ModelAdapter` Protocol |
| Config composition | `yaml/`, `utils/exp_yaml_merge.py` | Composable dataset/model/task YAML with deep merge | `load_merged_experiment_config` |
| Runner | `run/run_exp.py` | 8-stage pipeline, provenance, output layout | `Experiment` |
| Data | `data/` | Generic + model-specific loaders (`gf`, `scf`, `scgpt`) | `data_loader.py` |
| Embeddings | `features/` | 13 extractors behind one base class | `EmbeddingExtractor` |
| Classification | `models/` | kNN/RF classifiers, Geneformer finetuning, MIL | `classify.py`, `gf_finetune.py` |
| Metrics | `evaluation/eval.py` | scIB embedding metrics, Leiden clustering grid | `EmbeddingEvaluator` |
| Reporting | `reporting/` | Metric collection, bootstrap, HTML dashboards | `reporting/workflow.py` |
| Governance | `onboarding/`, `discovery.py` | Candidate vetting, approvals, bounded execution | `onboarding/executor.py` |
| Isolation | `pixi.toml`, `scfm_docker/` | Per-model envs and container images | `pixi run -e <model>` |

Sources: [contracts.py](src/scfm_cancer_eval/contracts.py#L1-L100), [extractor.py](src/scfm_cancer_eval/features/extractor.py#L11-L64), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L1-L35)

## The Evaluation Spine: From YAML to `results.json`

The `Experiment` class is a sequential orchestrator — its `run()` method is eight lines that read like a dataflow specification: `load_data → qc_data → preprocess_data → filter_hvg → extract_embeddings → visualize_embedding → evaluate_embedding → train_classifier`. Each stage is timed via a decorator that appends to a global timing log, and every stage is skippable through config flags (`eval`, `viz`, `classification.skip`), so the same pipeline serves quick embedding-only smoke tests and full classification benchmarks. Dynamic loading is central to the design: loaders, extractors, and classifiers are resolved at runtime from YAML strings via `importlib`, with a legacy-path resolver that transparently rewrites bare module roots (`data`, `features`, `models`, …) into fully-qualified `scfm_cancer_eval.*` imports.

```mermaid
flowchart LR
    A["load_data<br/>(loader class + max_cells subsampling)"] --> B["qc_data"]
    B --> C["preprocess_data"]
    C --> D{"hvg<br/>block?"}
    D -- yes --> E["filter_hvg"]
    D -- no --> F["extract_embeddings<br/>(adata.obsm[output_key])"]
    E --> F
    F --> G{"viz<br/>flag?"}
    G -- yes --> H["visualize_embedding"]
    G -- no --> I{"eval<br/>flag?"}
    H --> I
    I -- yes --> J["evaluate_embedding<br/>(scIB metrics)"]
    I -- no --> K["train_classifier"]
    J --> K
    K --> L["results.json · resolved_config.yaml<br/>metrics.json · data.h5ad"]
```

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L488-L503), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L131-L138), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L519-L580)

Configuration is never hand-written as a monolith. Experiment YAMLs are thin composites that pull in bases, datasets, models, and classification tasks by path; `load_merged_experiment_config` performs a recursive deep merge with cycle detection and returns one authoritative dictionary. The runner immediately serializes this as `resolved_config.yaml` into the run directory — meaning the merged truth travels with the results, not with the source tree. Output paths follow the config shape for relative paths (e.g. `output/exp/geneformer/.../brca_cell_type`) while absolute config paths get a content-hashed `external/{sha256[:16]}` layout to prevent path-escape out of `OUTPUT_PATH`.

Sources: [exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L11-L70), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L437-L442), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L148-L164)

## The Model Integration Seam

Two contracts define how any model plugs in. At the library boundary, `ModelAdapter` is a `@runtime_checkable` Protocol requiring only `output_key` and `fit_transform(loader)` — the API validates this via duck-typing and refuses anything else with a `TypeError`. At the runner boundary, all built-in extractors subclass `EmbeddingExtractor`, which centralizes three responsibilities: resolving the `output_key` (explicit YAML override → params → `DEFAULT_OUTPUT_KEYS` lookup → `X_{method}` fallback), auto-resolving filesystem params under `MODELS_PATH` via the `MODELS_PATH_KEYS` class attribute, and enforcing that embeddings land in `loader.adata.obsm[output_key]`. The extractor table below is the canonical method-to-key mapping that both the runner's legacy map and the extractor registry maintain:

| Method | `obsm` output key | Method | `obsm` output key |
|---|---|---|---|
| PCA | `X_pca` | scfoundation | `X_scfoundation` |
| HVG | `X_hvg` | scimilarity | `X_scimilarity` |
| scVI | `X_scVI` | cellplm | `X_CellPLM` |
| geneformer | `X_geneformer` | nicheformer | `X_nicheformer` |
| scgpt | `X_scGPT` | scconcept | `X_scconcept` |
| scbert | (subclass extractor) | state / mock | `X_state` / `X_mock` |

Sources: [contracts.py](src/scfm_cancer_eval/contracts.py#L15-L23), [extractor.py](src/scfm_cancer_eval/features/extractor.py#L19-L60), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L236-L238)

> [!TIP]
> Notice the deliberate redundancy: the legacy `embedding_method_map` dict in `run_exp.py` (line 238) and `EmbeddingExtractor.DEFAULT_OUTPUT_KEYS` (lines 19–33) encode the same mapping. The comment on the runner copy says it explicitly — new code should derive the key from the extractor, not the map. When adding a model, touch only the extractor class.

This two-contract design is why "evaluate your own model" needs no repository changes: an external class satisfying the Protocol passes straight through `evaluate()`, which synthesizes an `embedding` config section (`method` derived from `model.method` or the class name, empty `params`) and feeds the same runner. The frozen `EvaluationModelConfig` dataclass is the serializable variant — it converts to the identical internal config shape while validating that `adapter` is a fully-qualified `module.Class` path. Both paths converge on one truth: the runner only ever sees an `embedding` config dict, so in-process objects and YAML-declared models are architecturally indistinguishable downstream.

Sources: [api.py](src/scfm_cancer_eval/api.py#L32-L49), [contracts.py](src/scfm_cancer_eval/contracts.py#L26-L54), [api.py](src/scfm_cancer_eval/api.py#L98-L120)

## Execution Infrastructure: Isolation as Architecture

Dependency conflicts between foundation models are structural, not incidental — scGPT needs `torchtext` compiled against conda-forge's libtorch, Geneformer requires `transformers < 5` plus a pinned HuggingFace git revision, and several stacks demand CUDA-specific PyTorch builds. The architecture answers this with **two complementary isolation mechanisms**. Pixi named environments provide the day-to-day path: a shared `[dependencies]` default (the evaluation harness: Python 3.11, scanpy, sklearn, CPU torch, scIB) is overlaid with per-model `[feature.*]` blocks, each solved independently under `.pixi/envs/<name>/` with a committed `pixi.lock` for reproducible installs. Docker images in `scfm_docker/` handle the hard cases — models whose native environments resist conda resolution get dedicated `Dockerfile`s with pinned requirements and wrapper scripts (`run_geneformer.sh`, `run_scgpt.sh`).

| Mechanism | Unit of isolation | Lockfile | Typical use |
|---|---|---|---|
| Pixi features | Named env per model (`pixi run -e geneformer`) | Committed `pixi.lock` (frozen installs) | Local/batch runs; `run-exp` task |
| Docker images | One container per model family | Image digest; pinned `requirements.*.txt` | Upstream-env models (scGPT, scFoundation); VM bootstrap |
| Governance lockfiles | Per-candidate `pixi.lock` materialization | Generated via `pixi lock --no-install` | Approved onboarding bundles |

Sources: [pixi.toml](pixi.toml#L1-L59), [pixi.toml](pixi.toml#L61-L120), [Dockerfile](Dockerfile#L1-L1)

Critically, every Pixi environment installs the repo itself in editable mode (`"scfm-cancer-eval" = { path = ".", editable = true }`), so the harness code is identical across environments — only the model's scientific stack varies. This is what lets a single `run-exp` task definition work for all twelve experiment families, with the environment selection happening entirely at the `pixi run -e` layer rather than in Python.

Sources: [pixi.toml](pixi.toml#L55-L59), [pixi.toml](pixi.toml#L25-L36)

## The Agentic Governance Layer

Beyond the evaluation spine sits a separate subsystem for **AI-driven model onboarding**: discovering candidate models from external catalogs, planning their integration, and executing them only after human approval. The flow is a chain of versioned JSON artifacts, each with a schema in `schemas/` (`model-candidate`, `model-spec`, `integration-plan`, `approval-request`, `execution-approval`, `execution-manifest`, `review-decision` — all v1.0.0). Each artifact validates the previous one, so the chain functions as a cryptographic-audit trail rather than a procedural formality: `approval.py` materializes deterministic Pixi lockfiles without installing anything (`pixi lock --no-install`), hashes bundle contents, and `verify_approval_bundle` re-checks them before execution; `executor.py` then refuses to run anything lacking a verified human approval, dispatching to `JobHost` transports (`fake`, `local`, `ssh`) with bounded retries and cost accounting.

```mermaid
flowchart LR
    D["discovery.py<br/>catalog agent → candidate<br/>(SSRF-safe URL checks)"] --> C["model-candidate<br/>(evidence files)"]
    C --> P["integration-plan<br/>(AI planner · Claude/OpenAI providers)"]
    P --> A["approval bundle<br/>(deterministic pixi.lock)"]
    A --> H{"human<br/>approval"}
    H -- grant --> E["executor<br/>bounded retries, JobHost"]
    E --> R["execution record<br/>+ review-decision"]
    H -- deny --> X["halt"]
```

Sources: [discovery.py](src/scfm_cancer_eval/discovery.py#L1-L3), [approval.py](src/scfm_cancer_eval/approval.py#L1-L2), [approval.py](src/scfm_cancer_eval/onboarding/approval.py#L43-L57), [executor.py](src/scfm_cancer_eval/onboarding/executor.py#L1-L2), [executor.py](src/scfm_cancer_eval/onboarding/executor.py#L27-L56)

The CLI mirrors this split: its nine commands divide cleanly into evaluation (`run`, `report`, `compare`) and governance (`candidate`, `contract`, `plan`, `approval`, `execute`, `review`), making the two subsystems visible at the user-facing boundary. The governance layer also shows defensive-engineering habits unusual in research code — `discovery.py` sanitizes untrusted agent text for HTML embedding (`\u003c` escaping) and rejects non-HTTPS, credential-bearing, localhost, or non-global-IP URLs before a candidate ever enters the pipeline.

Sources: [cli.py](src/scfm_cancer_eval/cli.py#L17-L27), [discovery.py](src/scfm_cancer_eval/discovery.py#L26-L49)

## Cross-Cutting Architectural Invariants

**Determinism is enforced at import time.** `run_exp.py` caps OMP/MKL/OpenBLAS thread pools *before* NumPy and PyTorch are imported (later imports would not honor the caps), and `set_random_seed` seeds `random`, NumPy, and all CUDA devices while enabling `torch.use_deterministic_algorithms` with `CUBLAS_WORKSPACE_CONFIG=:4096:8`. These are preconditions for the "same config → same numbers" guarantee that makes cross-model comparison meaningful.

> [!TIP]
> When importing the runner for custom scripts, respect the import order: `run_exp.py`'s top-level statements must execute before your own torch import, or the thread caps silently won't apply. The library API sidesteps this entirely by deferring runner imports until `evaluate()` is called (`_runner_components()`), which is why importing `scfm_cancer_eval` alone is lightweight.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L11-L19), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L291-L323), [api.py](src/scfm_cancer_eval/api.py#L91-L96)

**Provenance and validation are opt-in but cheap.** Beyond the always-written `resolved_config.yaml`, runs carry an RFC3339 `started_at`, a run summary (dataset path, label/batch keys, embedding method, CLI overrides), and are validated against `results-v1.1.0` on both write and re-read (`RunResult.from_path` re-validates and cross-checks `run_id`). Setting `SCFM_VALIDATE_EXP=1` additionally runs the constraint validator against the merged config *before* any GPU time is spent, failing fast on embedding/data mismatches. Backward compatibility is handled by an explicit legacy shim (`_resolve_experiment_module`) rather than scattered conditionals — old YAML module references keep working while new code targets the package namespace.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L447-L459), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L471-L486), [contracts.py](src/scfm_cancer_eval/contracts.py#L70-L100), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L131-L138)

## Where to Go Next

With this map in hand, the natural descent follows the request path. To see the runner's stages in full detail, continue to [Experiment Runner Pipeline](7-experiment-runner-pipeline), then [YAML Composition System](8-yaml-composition-system) for the merge semantics behind `resolved_config.yaml`. The model-facing contracts are expanded in [Embedding Extractor Interface](10-embedding-extractor-interface) and [Adapter Protocol and Evaluate API](13-adapter-protocol-and-evaluate-api); the metrics engine in [Benchmark Metrics Suite](11-benchmark-metrics-suite). For the infrastructure layers summarized above, see [Pixi Environment Isolation](16-pixi-environment-isolation) and [Per-Model Docker Images](17-per-model-docker-images). The governance chain has its own sequence starting at [Discovery Agent and Model Catalog](19-discovery-agent-and-model-catalog) through [Scientific Review Gate](23-scientific-review-gate). If you'd rather run something first, [Quick Start](2-quick-start) and [Evaluating Your Own Model](5-evaluating-your-own-model) are the action-oriented counterparts to this page.
