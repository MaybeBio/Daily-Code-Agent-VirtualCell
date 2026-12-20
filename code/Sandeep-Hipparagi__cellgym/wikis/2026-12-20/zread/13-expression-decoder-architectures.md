

CellGemma speaks in *ranked residual tokens* — strings like `+GPNMB`, `-MYC`, `+CXCL10` — while the reinforcement-learning environment, reward functions, and downstream analytics all consume *continuous* log-fold-change (LFC) vectors aligned to a fixed gene panel. The Expression Decoder layer is the bridge between these two worlds. This page dissects the parser, the pluggable decoder contract, the three shipped decoder architectures (rank decay, quantile-calibrated, and official Hugging-Face-weight-projected), and the artifact-loading machinery that feeds them.

## The Decoding Pipeline: From Text Rollout to Expression Vector

Every backend — mock, HuggingFace, and llama.cpp — terminates its `predict()` rollout the same way: raw generated text is parsed into ranked residuals, then handed to an `ExpressionDecoder` together with the mean-shift baseline and gene panel. The result, a `DecodedPerturbation`, is embedded directly in the `CellGemmaPrediction` returned to the environment.

```mermaid
flowchart LR
    A[CellGemma raw text rollout] --> B["parse_cellgemma_output<br/>(regex + dedup + rank order)"]
    B --> C["tuple[RankedResidual]"]
    C --> D{ExpressionDecoder<br/>registry selection}
    D -->|rank_decay| E[RankDecayExpressionDecoder]
    D -->|quantile_calibrated| F[QuantileCalibratedDecoder]
    D -->|official_hf| G[OfficialExpressionDecoder]
    G --> H[CellGemmaArtifactStore<br/>safetensors + config + mean_delta_global]
    E --> I[DecodedPerturbation]
    F --> I
    G --> I
    I --> J["CellGemmaPrediction.decoded<br/>→ BioLabEnv reward & state update"]
```

The shared output contract is a frozen dataclass carrying four NumPy arrays: `residual_lfc` (perturbation-induced deltas), `mean_shift_baseline` (population prior), `lfc_vector` (their sum), and `predicted_expression` (LFC applied onto baseline expression and clipped to `[0, max_expression]`, default 16.0). Unmapped gene symbols that CellGemma hallucinated but the panel does not contain are preserved in `unmapped_genes` rather than silently dropped — a deliberate audit trail for reward-integrity inspection.

Sources: [decoder.py](/src/cellgym/backends/decoder.py#L82-L91), [base.py](/src/cellgym/backends/base.py#L58-L68), [cellgemma_hf.py](/src/cellgym/backends/cellgemma_hf.py#L174-L181)

## Residual Parsing: Strict Tokenization with Rank Preservation

`parse_cellgemma_output` is the single ingestion point for all model text. It scans line-by-line with the compiled pattern `RESIDUAL_TOKEN_RE` (`(?:^|[\s,;])([+-])([A-Za-z][A-Za-z0-9_.\-]*)`), which matches only sign-prefixed gene-like symbols. Three robustness behaviors matter for downstream fidelity:

- **Rank preservation** — the first occurrence of a gene defines its rank (`rank=len(residuals)`), reflecting CellGemma's strongest-first output ordering that every decoder magnitude model depends on.
- **Deduplication** — a `seen_genes` set guarantees each symbol appears exactly once, so stochastic sampling cannot inflate a gene's effect by repetition.
- **Format tolerance** — numbered list prefixes (`1.`, `2)`) are stripped, and trailing punctuation (`.,;:`) is removed from matched symbols, accommodating common LLM formatting drift.

Sources: [decoder.py](/src/cellgym/backends/decoder.py#L18-L18), [decoder.py](/src/cellgym/backends/decoder.py#L73-L78), [decoder.py](/src/cellgym/backends/decoder.py#L94-L116)

## The `ExpressionDecoder` Contract and `DecoderRegistry`

All decoders implement one abstract method — `decode(ranked_residuals, mean_shift_baseline, gene_names, *, baseline_expression=None, max_expression=16.0) -> DecodedPerturbation` — making them fully interchangeable across backends. Selection is centralized in `DecoderRegistry`, a class-level registry using a decorator-based factory:

| Registry API | Role |
|---|---|
| `@DecoderRegistry.register("name")` | Binds a decoder class to a string identifier at import time |
| `DecoderRegistry.create(name, **kwargs)` | Instantiates by name, raising a `KeyError` that lists all available decoders |
| `DecoderRegistry.available()` | Enumerates registered identifiers for introspection/UI |

Because registration happens at module import, any backend constructor accepting `decoder: ExpressionDecoder | None` can be wired to a custom decoder subclass without touching backend code — this is the extensibility seam the catalog's [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend) page builds upon.

Sources: [decoder.py](/src/cellgym/backends/decoder.py#L119-L157), [cellgemma_hf.py](/src/cellgym/backends/cellgemma_hf.py#L32-L42), [mock_backend.py](/src/cellgym/backends/mock_backend.py#L310-L320)

## Decoder Architecture 1: `rank_decay` — Exponential Rank Amplitude

The default architecture (`RankDecayExpressionDecoder`, and the fallback default in both the mock and HuggingFace backends) encodes the biological prior that **top-ranked residual genes carry the largest perturbation effect**. For a residual at rank *r* with sign *s ∈ {+1, −1}*:

```
residual_lfc[gene] = s · amplitude · exp(−decay_rate · r)
```

With the defaults `amplitude=3.2` and `decay_rate=0.035`, rank 0 gets ±3.2 LFC while rank 39 (the mock backend emits `top_residual_k=40` residuals) still contributes ±0.79 — a gentle decay that keeps the panel-wide expression shift physiologically bounded. Constructor validation rejects non-positive amplitude or negative decay rate up front, and the decode path validates `mean_shift_baseline.shape == (n_genes,)` before any arithmetic.

Sources: [decoder.py](/src/cellgym/backends/decoder.py#L160-L202), [mock_backend.py](/src/cellgym/backends/mock_backend.py#L315-L320)

## Decoder Architecture 2: `quantile_calibrated` — Gaussian Tail Quantiles

`QuantileCalibratedDecoder` replaces the exponential curve with a statistically grounded magnitude model built on `_norm_ppf`, a dependency-free **Acklam rational approximation of the standard normal inverse CDF** (chosen to avoid a SciPy requirement in CPU/CI environments). Each residual is assigned the quantile

```
q = 0.5 + 0.495 · (1 − rank / (total_ranked + 1)),    z = _norm_ppf(q) · effect_scale
```

so rank 0 lands near the ~99.5th percentile of the Gaussian and later ranks fall toward the median — a smooth, symmetric tail distribution scaled by `effect_scale` (default 1.15) and hard-clamped at `max_abs_residual=3.5`. Compared against rank decay:

| Property | `rank_decay` | `quantile_calibrated` |
|---|---|---|
| Magnitude model | `amplitude · e^(−decay·rank)` | `Φ⁻¹(q) · effect_scale` |
| Default max \|LFC\| | 3.2 (rank 0) | 3.5 (clamped) |
| Tail behavior | Exponential floor → asymptote at ~0 | Quantile-driven, never reaches 0 |
| Dependencies | Pure Python/NumPy | Pure Python/NumPy (no SciPy) |
| Tuning surface | `amplitude`, `decay_rate` | `effect_scale`, `max_abs_residual` |

Sources: [decoder.py](/src/cellgym/backends/decoder.py#L21-L70), [decoder.py](/src/cellgym/backends/decoder.py#L221-L278)

## Decoder Architecture 3: `official_hf` — Weight-Projected Decoding from `google/cellgemma-e4b`

`OfficialExpressionDecoder` is the only architecture that loads **trained parameters**: an artifact bundle from the official `google/cellgemma-e4b` Hugging Face repository (`decoders/<dataset_name>/`). It inherits the same rank-decay score generation but then projects scores through `model.safetensors` tensors, probing three projection modes in priority order:

1. **Diagonal gene scale** — a 1-D `gene_scale`/`scale` tensor of length `n_genes` scales per-gene: `raw_scores * weight * base_scale`.
2. **Full linear projection** — a square `(n_genes, n_genes)` matrix supports cross-gene interaction: `raw_scores @ W.T + b`.
3. **Rank-basis projection** — a `(n_genes, k)` matrix consumes the *rank basis* (direction-signed exponentials per rank position): `W @ rank_basis + b`, capturing dataset-specific rank-to-magnitude calibration.

All projected outputs are clipped to `±max_abs_residual` (config default 5.0). Three defensive behaviors make this architecture production-grade: `_validate_weight_keys` emits a `UserWarning` and **falls back to unprojected rank-decay scaling** when tensors are missing or shape-incompatible (with an explicit guarantee that the fallback never depends on arbitrary dict tensor ordering); `from_pretrained(dataset_name, ...)` provides a one-call constructor over the artifact store; and `mean_delta_global` priors from the bundle automatically substitute for an all-zero `mean_shift_baseline`, so callers need not thread dataset priors manually.

Sources: [decoder.py](/src/cellgym/backends/decoder.py#L281-L358), [decoder.py](/src/cellgym/backends/decoder.py#L364-L434), [decoder.py](/src/cellgym/backends/decoder.py#L452-L454)

## Artifact Store: Bundled Loading, Caching, and Assay Guardrails

`CellGemmaArtifactStore` resolves each decoder bundle as exactly three files — `config.json`, `mean_delta_global.json`, and `model.safetensors` — under the `decoders/<dataset_name>/` prefix. Its loading path is engineered for both local training rigs and serverless deployment:

```mermaid
flowchart TB
    S[CellGemmaArtifactStore] --> C{"cache_dir set?"}
    C -->|yes| D{"file exists in cache?"}
    D -->|yes| R1[Return cached file]
    D -->|no| H[hf_hub_download]
    C -->|no, VERCEL env| T["cache_dir = /tmp/cellgym_hf_cache<br/>(Vercel home is read-only)"]
    T --> H
    C -->|no, local| H
    H -->|success| R2[Return downloaded file]
    H -->|failure| O[Retry with local_files_only=True]
    O --> R2
    O -->|fail| E[FileNotFoundError]
```

`DecoderBundle` freezes the parsed artifacts and exposes `mean_delta_vector(gene_names)` to align the JSON prior (parsed across multiple schema conventions via `_parse_mean_delta_payload`) onto any ordered panel. Safetensors loading prefers `safetensors.numpy` and degrades to a Torch CPU bf16 conversion when bf16 tensors defeat the NumPy loader — no PyTorch required on the happy path. Finally, `validate_assay_compatibility` cross-checks the bundle's declared modality (e.g., `tahoe`/`k562`/`norman` → `single_cell`, `l1000` → `bulk_l1000`) against the runtime assay context and warns when a single-cell-calibrated decoder is paired with bulk data, since expression scales and dropout calibration would mismatch.

Sources: [hf_artifacts.py](/src/cellgym/backends/hf_artifacts.py#L18-L39), [hf_artifacts.py](/src/cellgym/backends/hf_artifacts.py#L110-L129), [hf_artifacts.py](/src/cellgym/backends/hf_artifacts.py#L132-L150), [hf_artifacts.py](/src/cellgym/backends/hf_artifacts.py#L153-L171), [hf_artifacts.py](/src/cellgym/backends/hf_artifacts.py#L207-L262)

## Module Interaction Map

The decoder subsystem sits deliberately *below* the backend abstraction: backends own parser invocation and decoder instantiation, the environment only ever sees `DecodedPerturbation`.

```mermaid
classDiagram
    class ExpressionDecoder {
        <<abstract>>
        +decode(residuals, baseline, genes) DecodedPerturbation
    }
    class RankDecayExpressionDecoder
    class QuantileCalibratedDecoder
    class OfficialExpressionDecoder
    ExpressionDecoder <|-- RankDecayExpressionDecoder
    ExpressionDecoder <|-- QuantileCalibratedDecoder
    ExpressionDecoder <|-- OfficialExpressionDecoder
    class DecoderRegistry {
        +register(name)$
        +create(name)$
        +available()$
    }
    DecoderRegistry o-- ExpressionDecoder
    class CellGemmaBackend {
        <<abstract>>
        #_decoder : ExpressionDecoder
        +predict(query) CellGemmaPrediction
    }
    CellGemmaBackend --> ExpressionDecoder : composes
    class CellGemmaArtifactStore {
        +load_decoder_bundle(dataset) DecoderBundle
    }
    OfficialExpressionDecoder --> CellGemmaArtifactStore : loads
    CellGemmaArtifactStore --> DecoderBundle
    class DecodedPerturbation {
        +lfc_vector
        +predicted_expression
        +unmapped_genes
    }
    ExpressionDecoder ..> DecodedPerturbation : produces
```

Note that the pre-trained `.npz` files under `api/weights/` are **PPO policy checkpoints** (built by [build_vercel_weights.py](/examples/build_vercel_weights.py#L20-L59)), not expression decoders — decoder weights arrive exclusively as safetensors bundles via `CellGemmaArtifactStore`.

## Design Rationale: Why Ranked Residuals Instead of Regression?

The ranked-token contract yields three architectural payoffs. **Determinism under stochastic rollouts**: despite temperature-sampled generation, decode outputs are deterministic functions of (rank, sign) pairs, so the ensemble variance quantified in [OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation) reflects genuine rollout disagreement, not decoder noise. **Graceful degradation**: every decoder degrades to a defined unprojected fallback rather than failing hard, keeping CPU/CI pipelines ([Mock Backend](10-backend-abstraction-and-mock-backend)) functional without artifacts. **Pluggability with shared invariants**: all three architectures share the identical composition rule `lfc = baseline + residual` and clip semantics, so swapping decoders changes *magnitude calibration* only — never the vector algebra the reward registry consumes in [Reward Registry & Task Design](15-reward-registry-and-task-design).

> [!TIP]
> Both `rank_decay` and `quantile_calibrated` normalize gene symbols to uppercase before lookup, but `mean_delta_global` alignment in `DecoderBundle.mean_delta_vector` also uppercases — so panel files must use consistent casing or residuals will silently accrue in `unmapped_genes` and dilute the perturbation signal.

> [!TIP]
> `OfficialExpressionDecoder` injects `mean_delta_global` only when the caller passes an all-zero baseline; if your environment supplies a nonzero mean-shift prior, the bundle prior is intentionally ignored — pass zeros to activate dataset priors.

Sources: [decoder.py](/src/cellgym/backends/decoder.py#L176-L218), [hf_artifacts.py](/src/cellgym/backends/hf_artifacts.py#L143-L150), [mock_backend.py](/src/cellgym/backends/mock_backend.py#L315-L320)

## Where to Go Next

- See how the mock backend's curated priors flow through `RankDecayExpressionDecoder` in production parity: [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend)
- Understand the prompt structure that produces the residual tokens these decoders consume: [CellGemma Interface Compliance](11-cellgemma-interface-compliance)
- Watch live model rollouts decode through this pipeline via GGUF inference: [llama.cpp GGUF Inference](12-llama-cpp-gguf-inference)
- Observe decoded LFC vectors drive GPNMB benchmark outcomes end-to-end: [Thyroid GPNMB Benchmark](16-thyroid-gpnmb-benchmark)