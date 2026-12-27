

This page documents the `EmbeddingExtractor` contract that every foundation model in scfm-benchscope must satisfy to participate in the embedding evaluation pipeline. It covers the base-class anatomy, how the runner discovers and invokes extractors from YAML, the three-tier output-key resolution logic, the `MODELS_PATH_KEYS` path-resolution mechanism, and a verified recipe for adding your own extractor. It sits between the [Experiment Runner Pipeline](7-experiment-runner-pipeline) (which orchestrates it) and the [Adapter Protocol and Evaluate API](13-adapter-protocol-and-evaluate-api) (which wraps it for programmatic use).

Sources: [extractor.py](src/scfm_cancer_eval/features/extractor.py#L10-L64), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L612-L652)

## The Core Contract: One Method and One Side Effect

The entire interface is deliberately minimal: a concrete extractor is any class that **inherits from `EmbeddingExtractor`**, implements `fit_transform(loader)`, writes its embedding matrix into `loader.adata.obsm[output_key]`, and returns that matrix (as a numpy array, torch tensor, or similar — the runner persists it to h5ad). The base class codifies exactly this in its docstring, and enforces it at runtime by raising `NotImplementedError` in the default `fit_transform` implementation.

Sources: [extractor.py](src/scfm_cancer_eval/features/extractor.py#L10-L64)

The constructor receives the full `embedding` YAML section as `params`, from which it extracts three things: the `method` name, the nested `params` hyperparameter dictionary, and an optional `output_key` override. This means an extractor instance is fully determined by its YAML fragment — no registration API, no decorators, just configuration-driven instantiation.

Sources: [extractor.py](src/scfm_cancer_eval/features/extractor.py#L41-L54)

Two class-level extension points exist for subclasses. `validate_config(params)` is a static hook that subclasses override to assert required YAML keys before any expensive model loading occurs (the base implementation only checks that `method` exists). `MODELS_PATH_KEYS` is a `ClassVar[FrozenSet[str]]` that declares which parameter keys hold filesystem paths that should be auto-resolved relative to the shared `MODELS_PATH` root — the base class sets it to an empty frozenset, meaning no automatic resolution by default.

Sources: [extractor.py](src/scfm_cancer_eval/features/extractor.py#L37-L58)

> [!TIP]
> The contract's symmetry is its most important invariant: the returned matrix must match what was written into `obsm`. The runner actually uses the **return value** for downstream persistence and metrics, while the classifier later reads from `obsm` via `embedding_col` — if these two disagree (e.g., different row ordering after filtering), your run will fail downstream, not here.

## Output Key Resolution: Three Tiers of Precedence

Every embedding lands in `adata.obsm` under a string key, and the system resolves that key through a deterministic three-tier precedence chain. First, an explicit `embedding.output_key` (top-level or inside `params`) in YAML wins. Second, the class-level `DEFAULT_OUTPUT_KEYS` dictionary maps well-known method names to their canonical keys — a mapping the base class deliberately owns "here, not in the runner" to keep it centralized. Third, a fallback synthesizes `X_{method}` for any unregistered method name, which is what makes custom extractors work without touching the registry.

Sources: [extractor.py](src/scfm_cancer_eval/features/extractor.py#L22-L35), [extractor.py](src/scfm_cancer_eval/features/extractor.py#L48-L54)

The runner mirrors this logic defensively: when `extract_embeddings` runs, it prefers `extractor.output_key`, then `extractor.get_output_key()`, then falls back to a legacy `embedding_method_map` kept in `run_exp.py` "for backward compatibility only" — new code is expected to derive the key from the extractor itself.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L236-L238), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L629-L634)

The canonical registry currently covers twelve methods:

| `method` (YAML) | `obsm` key | Extractor family |
|---|---|---|
| `PCA` | `X_pca` | Classical baseline |
| `HVG` | `X_hvg` | Classical baseline |
| `scVI` | `X_scVI` | Deep generative |
| `geneformer` | `X_geneformer` | Transformer FM |
| `scgpt` | `X_scGPT` | Transformer FM |
| `scfoundation` | `X_scfoundation` | Transformer FM |
| `scimilarity` | `X_scimilarity` | Contrastive FM |
| `cellplm` | `X_CellPLM` | Transformer FM |
| `nicheformer` | `X_nicheformer` | Spatial-aware FM |
| `scconcept` | `X_scconcept` | Concept-bottleneck FM |
| `state` | `X_state` | State-space FM |
| `mock` | `X_mock` | Test double |

Sources: [extractor.py](src/scfm_cancer_eval/features/extractor.py#L22-L35)

## How the Runner Invokes Your Extractor

The runner's `extract_embeddings` stage is the single integration point between configuration and your class. Conceptually, the flow is:

```mermaid
flowchart TD
    A[YAML embedding section] --> B{model_adapter provided?}
    B -- yes --> C[Use adapter instance directly]
    B -- no --> D[importlib: load module.class]
    D --> E[Instantiate extractor with feat_config]
    C --> F[Resolve embedding_key via output_key chain]
    E --> F
    F --> G{load_cached true and cache hit?}
    G -- hit --> H[extractor.load_cashed from data.h5ad]
    H --> Z[Done: embedding from obsm]
    G -- miss or false --> I["extractor.fit_transform(loader)"]
    I --> J[Wrap matrix in AnnData with obs]
    J --> K[Write data.h5ad gzip-compressed]
    K --> Z
```

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L612-L652)

Three behaviors in this stage deserve attention. **Dynamic instantiation**: without an adapter, the runner imports `feat_config['module']` and `feat_config['class']` via `load_class`, normalizing legacy module roots like `features.` into the installed `scfm_cancer_eval.` package namespace — so YAML like `module: features.pca_extractor, class: PCAEmbeddingExtractor` just works. **Config injection**: before instantiation, the runner guarantees `feat_config['params']` exists and injects `params['save_dir']` so extractors can write auxiliary artifacts (tokenized datasets, caches) next to the run's outputs. **Cache round-trip**: with `load_cached: true`, the runner first tries `extractor.load_cashed(loader, data.h5ad_path)`; on any failure it silently recalculates — the cache is an optimization, never a correctness requirement.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L505-L517), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L621-L623), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L636-L646)

After `fit_transform` returns, the result is wrapped into a fresh `AnnData` carrying only the original `obs` metadata, stored under the resolved `embedding_key` in `obsm`, and written to `<save_dir>/data.h5ad` with gzip compression. This file is the durable hand-off artifact consumed by visualization, the embedding metrics suite, and the classifier stage that follows.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L648-L652)

> [!TIP]
> Within the full `Experiment.run()` sequence, your extractor executes **after** data loading, QC, preprocessing, and optional HVG filtering — so `loader.adata.X` arrives already normalized and possibly gene-subset. Extractors that need raw counts must access them via a `layer` (as scVI's `layer_name` parameter does), not assume `X` is unprocessed.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L488-L503)

## Path Resolution with MODELS_PATH_KEYS

Foundation models need checkpoint directories, token dictionaries, and vocabulary files. Rather than hardcoding absolute paths in YAML, a subclass declares which of its parameter keys are *paths relative to the shared `MODELS_PATH` root*. The base `__init__` checks this frozenset and, when non-empty, calls `resolve_models_path_params` with `recurse=True`, rewriting those keys to absolute paths before any subclass code runs.

Sources: [extractor.py](src/scfm_cancer_eval/features/extractor.py#L37-L47)

`GeneformerExtractor` is the reference implementation: it declares `MODELS_PATH_KEYS = frozenset({"model_dir", "dict_dir"})`, then composes version-specific dictionary files (`token_dictionary_gc30M.pkl` versus `gc104M` variants) from the resolved `dict_dir`. This pattern keeps deployment paths in exactly one place (`setup_path`) while each model stays free to structure its own files beneath it.

Sources: [gf_extractor.py](src/scfm_cancer_eval/features/gf_extractor.py#L59-L104)

## Anatomy of a Concrete Extractor: From Baseline to Foundation Model

The extractor family spans a wide complexity spectrum, but every member obeys the same contract. Comparing the reference implementations isolates what changes and what stays fixed:

| Aspect | `PCAEmbeddingExtractor` | `scVIEmbeddingExtractor` | `GeneformerExtractor` | `MockEmbeddingExtractor` |
|---|---|---|---|---|
| `validate_config` asserts | `params.n_components` | `batch_key`, `n_layers`, `n_latent`, `gene_likelihood` | (none — tolerant defaults) | (none) |
| `MODELS_PATH_KEYS` | empty | empty | `model_dir`, `dict_dir` | empty |
| Reads `X` or layer? | `X` (scaled in place) | configurable `layer` | tokenized loom pipeline | `X` |
| Writes obsm + returns? | ✔ `X_pca` copy | ✔ `X_scVI` copy | ✔ | ✔ `output_key` |
| Determinism hook | scanpy defaults | `params.seed` → `scvi.settings.seed` | model-load ordering | `params.seed` |

Sources: [pca_extractor.py](src/scfm_cancer_eval/features/pca_extractor.py#L9-L35), [scvi_extractor.py](src/scfm_cancer_eval/features/scvi_extractor.py#L10-L56), [gf_extractor.py](src/scfm_cancer_eval/features/gf_extractor.py#L59-L78), [mock_extractor.py](src/scfm_cancer_eval/features/mock_extractor.py#L31-L58)

The classical extractors show the minimal lifecycle clearly: `PCAEmbeddingExtractor.fit_transform` grabs `data_loader.adata`, optionally subsets to highly variable genes, applies `sc.pp.scale`, runs `sc.tl.pca`, and returns `data.obsm['X_pca'].copy()` — the copy matters, since scanpy now owns the original array in `obsm`.

Sources: [pca_extractor.py](src/scfm_cancer_eval/features/pca_extractor.py#L20-L35)

The scVI extractor adds two contract-relevant details: it seeds the stochastic trainer via `scvi.settings.seed` (defaulting to the historical value 9627, overridable through `params.seed` in YAML), and it writes the latent representation into `obsm["X_scVI"]` *before* returning its copy — demonstrating the write-and-return idiom that downstream stages rely on.

Sources: [scvi_extractor.py](src/scfm_cancer_eval/features/scvi_extractor.py#L35-L56)

## Adding Your Own Extractor

The `MockEmbeddingExtractor` module docstring documents the canonical four-step recipe, which the repository's own examples follow exactly:

1. **Implement the model wrapper** — a small class in `models/` that loads weights and maps an expression matrix to embeddings (the mock uses `MockEmbeddingModel`).
2. **Subclass `EmbeddingExtractor`** and implement `fit_transform(loader)`: read `loader.adata.X` (dense or sparse), write `loader.adata.obsm[self.output_key] = embeddings`, return the numpy array.
3. **Register the key mapping** — add `method → X_*` to `EmbeddingExtractor.DEFAULT_OUTPUT_KEYS` (and optionally the legacy `embedding_method_map` in `run_exp.py`); registration is optional because the `X_{method}` fallback covers you.
4. **Point YAML at it** — set `embedding.module` / `embedding.class` to your import path, set `method`, and pass hyperparameters under `embedding.params`.

Sources: [mock_extractor.py](src/scfm_cancer_eval/features/mock_extractor.py#L8-L17), [mock_extractor.py](src/scfm_cancer_eval/features/mock_extractor.py#L31-L58)

```mermaid
flowchart LR
    A[Write model wrapper in models dir] --> B[Subclass EmbeddingExtractor]
    B --> C[Implement validate_config]
    B --> D[Implement fit_transform]
    D --> E[Write obsm output_key and return matrix]
    B --> F["Optional: declare MODELS_PATH_KEYS"]
    E --> G[Point YAML module and class at extractor]
    F --> G
    G --> H[Runner imports and runs it automatically]
```

A minimal concrete extractor fits in ~30 lines:

```python
class MyModelExtractor(EmbeddingExtractor):
    MODELS_PATH_KEYS = frozenset({"checkpoint"})   # optional

    @staticmethod
    def validate_config(params):
        assert "checkpoint" in params["params"], "Missing 'checkpoint'"

    def __init__(self, params):
        super().__init__(params)          # resolves MODELS_PATH_KEYS here
        self.checkpoint = self.params["checkpoint"]

    def fit_transform(self, data_loader):
        data = data_loader.adata
        emb = my_model_embed(data, self.checkpoint)
        data.obsm[self.output_key] = emb  # output_key resolved from YAML/registry
        return np.asarray(emb)
```

Sources: [extractor.py](src/scfm_cancer_eval/features/extractor.py#L41-L64), [pca_extractor.py](src/scfm_cancer_eval/features/pca_extractor.py#L9-L35)

Because the runner invokes extractors by import string, your module can live anywhere importable — but placing it in `scfm_cancer_eval/features/` alongside the built-ins lets YAML use the short legacy form (`module: features.my_extractor`). For heavier dependency isolation (e.g., scGPT's conflicting requirements), the companion mechanism is per-model Docker images rather than extractor changes.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L131-L138)

## Bypassing YAML: the Adapter Path

The same contract doubles as the plugin boundary for the public API. When you pass a model object directly to `evaluate()`, the API validates that it provides `output_key` and a callable `fit_transform(loader)` — then synthesizes the identical embedding config dict (`method` from `model.method` or the class name, `viz`/`eval` flags from options) and hands the instance straight to the runner's `model_adapter` slot. In other words, an adapter *is* an extractor from the runner's point of view; YAML registration is skipped but nothing else changes. This is the fastest path for in-process experimentation and is covered in depth in [Adapter Protocol and Evaluate API](13-adapter-protocol-and-evaluate-api) and [Evaluating Your Own Model](5-evaluating-your-own-model).

Sources: [api.py](src/scfm_cancer_eval/api.py#L41-L63), [api.py](src/scfm_cancer_eval/api.py#L111-L159)

## Where the Embedding Goes Next

Once `extract_embeddings` completes, the runner fans the same `obsm` key out to three consumers, all parameterized by the single `embedding_key`: `EmbeddingVisualizer` (if `embedding.viz` is set), `EmbeddingEvaluator` (if `embedding.eval` is set — the quality metrics described in [Benchmark Metrics Suite](11-benchmark-metrics-suite)), and the classifier stage, which receives `embedding_col = self.embedding_key` for downstream finetuning tasks ([Classification and Finetuning Tasks](12-classification-and-finetuning-tasks)). Results land in the standard `results.json` record documented in [Results Schema and Provenance](14-results-schema-and-provenance). The mock extractor's role here is notable: because it satisfies the full contract without pretrained weights, it drives the pipeline smoke tests and adversarial gates described in [Test Suite and Adversarial Gates](25-test-suite-and-adversarial-gates).

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L654-L716), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L680-L683)

## Suggested Reading Progression

To place this page in context: read [YAML Composition System](8-yaml-composition-system) first to understand how the `embedding` section your extractor consumes is assembled from fragments; then this page; then [Benchmark Metrics Suite](11-benchmark-metrics-suite) to see how your embeddings are scored; finally [Per-Model Docker Images](17-per-model-docker-images) if your model's dependencies conflict with the base environment.
