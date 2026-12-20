

Every intervention applied inside CellGym's virtual laboratory must be translated into a gene-level perturbation prediction. This is the job of the **inference backend layer**: a swappable component that sits between the RL environment and the biological foundation model. This page documents the two pillars of that layer — the `CellGemmaBackend` abstract contract in `base.py` and the `MockCellGemmaBackend`, a deterministic, CPU-only Perturb-seq-grounded simulator that serves as the repository's default backend for development, CI, and the quickstart workflow.

## Why Backends Are Abstracted

CellGym supports three fundamentally different inference runtimes — a GPU-hosted HuggingFace model, a CPU llama.cpp GGUF runtime, and a pure-NumPy mock — yet the environment code never branches on which one is active. This is achieved through the **Template Method + Dependency Injection** pattern: `BioLabEnv` accepts any `CellGemmaBackend` through its constructor and delegates all prediction work to the abstract interface, while each backend subclasses the same base and inherits the ensemble-uncertainty logic for free. The result is a clean swap point: moving from offline CI runs to GPU experiments changes exactly one constructor argument.

```mermaid
classDiagram
    class CellGemmaBackend {
        <<abstract>>
        +config() CellGemmaInferenceConfig*
        +predict(query, seed, temperature)* CellGemmaPrediction
        +predict_stochastic_ensemble(query, n_rollouts, base_seed) List~CellGemmaPrediction~
        +top_gene_tokens(expression, gene_names, top_k)$ Tuple~str~
    }
    class MockCellGemmaBackend {
        Perturb-seq priors · CPU · NumPy only
    }
    class HuggingFaceCellGemmaBackend {
        google/cellgemma-e4b · GPU 4-bit
    }
    class LlamaCppCellGemmaBackend {
        GGUF runtime · CPU
    }
    CellGemmaBackend <|-- MockCellGemmaBackend
    CellGemmaBackend <|-- HuggingFaceCellGemmaBackend
    CellGemmaBackend <|-- LlamaCppCellGemmaBackend
```

The backend registry, as exported from the package root:

| Backend | Class | Module | Runtime requirement | Primary use case |
|---|---|---|---|---|
| Mock (default) | `MockCellGemmaBackend` | `backends/mock_backend.py` | NumPy only, no model download | CI, quickstart, offline development |
| HuggingFace | `HuggingFaceCellGemmaBackend` | `backends/cellgemma_hf.py` | GPU, transformers, 4-bit quantization | Full-fidelity experiments — see [CellGemma Interface Compliance](11-cellgemma-interface-compliance) |
| llama.cpp | `LlamaCppCellGemmaBackend` | `backends/llamacpp_backend.py` | GGUF weights, llama.cpp runtime | Local CPU inference — see [llama.cpp GGUF Inference](12-llama-cpp-gguf-inference) |

Sources: [base.py](src/cellgym/backends/base.py#L71-L104), [__init__.py](src/cellgym/backends/__init__.py#L11-L34), [biolab_env.py](src/cellgym/envs/biolab_env.py#L12-L13)

## The `CellGemmaBackend` Contract

The abstract base class defines a deliberately minimal surface: an abstract `config` property exposing sampling settings, and one abstract method `predict()` that turns a `PerturbationQuery` into a `CellGemmaPrediction`. Everything beyond that is inherited behavior. The most important inherited member is `predict_stochastic_ensemble()`, which executes `n_rollouts` independent `predict()` calls with seeds `base_seed + i` to quantify epistemic uncertainty — every backend, including the mock, gets ensemble semantics without reimplementing them. The static helper `top_gene_tokens()` selects the top-expressed genes via `argpartition` for the prompt's `Source:` section, shared across all backends.

| Contract member | Kind | Responsibility |
|---|---|---|
| `config` | Abstract property | Expose the backend's `CellGemmaInferenceConfig` |
| `predict(query, *, seed, temperature)` | Abstract method | One inference rollout → `CellGemmaPrediction` |
| `predict_stochastic_ensemble(query, n_rollouts=3, *, base_seed=0)` | Concrete (Template Method) | Run `n_rollouts` predictions with derived seeds; rejects `n_rollouts < 1` |
| `top_gene_tokens(expression, gene_names, top_k=24)` | Concrete static | Top-k gene selection for prompt construction |

Sources: [base.py](src/cellgym/backends/base.py#L74-L117)

## Data Contracts: Config, Query, Prediction

The abstraction is anchored by three immutable dataclasses (`@dataclass(frozen=True, slots=True)`), giving every backend the same typed input and output envelope. `CellGemmaInferenceConfig` pins the sampling hyperparameters mandated by `google/cellgemma-e4b` and self-validates in `__post_init__` — for instance, `add_special_tokens=True` raises immediately, since CellGemma requires raw tokenization. `PerturbationQuery` carries the full biological context of a request, from intervention class and SMILES identity to passage number and stress load. `CellGemmaPrediction` returns the complete audit trail: the exact prompt sent, the raw model text, ranked residuals, the decoded log-fold-change vector, and free-form metadata.

| Dataclass | Role | Notable fields / constraints |
|---|---|---|
| `CellGemmaInferenceConfig` | Sampling & tokenization settings | `model_id="google/cellgemma-e4b"`, `temperature=0.7`, `max_new_tokens=8192`, `add_special_tokens=False` (enforced), `quantization="4bit"` |
| `PerturbationQuery` | Structured biological request | `intervention_class`, `target_id_or_smiles`, `dosage_normalized`, `cell_context`, `gene_names`, `baseline_expression`, optional `combinatorial_targets`, `smiles`, `passage_number`, `stress_load` |
| `CellGemmaPrediction` | Complete rollout output | `prompt`, `raw_text`, `ranked_residuals`, `decoded`, `rollout_seed`, `temperature`, `metadata` |

Sources: [base.py](src/cellgym/backends/base.py#L17-L68)

## Mock Backend: A Full-Pipeline Simulator, Not a Stub

The single most important design fact about `MockCellGemmaBackend` is that it is **not a passthrough stub**. Its `predict()` traverses exactly the same pipeline as the real model backend: it builds the prompt through the shared `CellGemmaPromptBuilder`, emits a synthetic `+GENE`/`-GENE` raw text response, parses it with `parse_cellgemma_output`, and decodes it through an injectable `ExpressionDecoder` (defaulting to `RankDecayExpressionDecoder`). Only the "model" in the middle is replaced — by curated Perturb-seq/SciPlex-inspired priors plus a seeded noise model. Because everything downstream of the model is shared code, swapping the mock for a live backend changes no downstream behavior.

> [!TIP]
> Backend parity is enforced by tests, not convention: the test suite validates that the mock's prompt and the HuggingFace backend's `format_query` output satisfy the same `validate_formatted_prompt` contract, including identical combinatorial-CRISPR `Gene knockdown:` sections. If the mock drifts from the real interface, CI fails before any GPU is involved.

```mermaid
flowchart TD
    A[PerturbationQuery] --> B{Prior resolution<br/>5-tier fallback}
    B --> C[latent_delta + novelty_sigma]
    C --> D[Dose scaling · overdose ER-stress genes · headroom damping]
    D --> E[residual_target = latent_delta − mean_shift]
    E --> F["CellGemmaPromptBuilder.build_prompt()"]
    F --> G["blake2b(prompt) hash XOR seed → np.random rng"]
    G --> H["Noise: temperature × novelty_sigma<br/>(curated genes vs. background sigma)"]
    H --> I["Top-40 residuals → emit ±GENE tokens with |score| ≥ 0.22"]
    I --> J[parse_cellgemma_output]
    J --> K["ExpressionDecoder.decode() → LFC vector"]
    K --> L["CellGemmaPrediction<br/>metadata: backend=mock, novelty_sigma, n_tokens"]
```

Sources: [mock_backend.py](src/cellgym/backends/mock_backend.py#L307-L320), [mock_backend.py](src/cellgym/backends/mock_backend.py#L442-L495)

## Prior Resolution Hierarchy

The mock's biological grounding comes from module-level prior tables encoding directional gene effects on the log2 fold-change scale — e.g., `trametinib` upregulates `GPNMB` (+3.4) and suppresses `MYC` (−1.8), while `crispr:myc` knocks its target down to −4.2. Resolution follows a deterministic five-tier fallback, with cell-line-specific thyroid benchmark priors taking precedence so the [Thyroid GPNMB Benchmark](16-thyroid-gpnmb-benchmark) can be swapped 1:1 onto live backends. The tier that resolves also determines `novelty_sigma`, the intrinsic uncertainty signal attached to the query.

| Priority | Resolution tier | Behavior | `novelty_sigma` |
|---|---|---|---|
| 1 | Thyroid cell-line match (`_resolve_thyroid_prior`) | Cell-context-aware lookup across B-CPAP / IHH-4 / TPC-1, falling back to `default` then `b-cpap` | 0.22 |
| 2 | Curated pathway prior (`_PATHWAY_PRIORS`) | Small molecules, cytokines, CRISPR single & combinatorial signatures | 0.22 |
| 3 | SMILES remap (`_SMILES_TO_TARGET_ID`) | Canonical SMILES → catalog target ID, then re-enters tiers 1–2 | 0.22 |
| 4 | `CRISPR` class fallback | Uniform −4.0 knockdown per target gene | 0.45 (≤2 targets), 1.45 (>2) |
| 5 | `PATIENT_TUMOR_BASELINE` / unknown | Gentle +0.08 passage drift on first 10 genes; unknown targets get a SHA-256-derived sparse signature over the first 80 genes | 0.15 / 0.95 |

Sources: [mock_backend.py](src/cellgym/backends/mock_backend.py#L26-L30), [mock_backend.py](src/cellgym/backends/mock_backend.py#L32-L304), [mock_backend.py](src/cellgym/backends/mock_backend.py#L326-L383)

## Deterministic Stochasticity: Seeding, Dose, and Saturation

The mock's noise model is engineered so that stochastic behavior is reproducible. Inside `predict()`, the prompt string is hashed with `blake2b` and XORed with the rollout seed to seed a NumPy generator — identical `(query, seed)` pairs produce bit-identical rollouts, while different queries receive independent noise streams. Noise magnitude is `temperature × novelty_sigma`, with per-gene sigma split between active curated genes (|residual| > 0.05) and background genes, and a lower background sigma when the query is in-distribution — so unperturbed genes stay clean while novel/OOD queries exhibit high variance. Dosage enters multiplicatively (`× 0.45 + 0.75·min(dose, 1.35)`), and concentrations above the physiological range (dose > 1.0) inflate `novelty_sigma` and push ER-stress/apoptosis genes (`ATF4`, `DDIT3`, `HSPA1A`, `CASP3`) upward, modeling toxicity. Finally, upregulated effects are damped by a saturation headroom factor derived from baseline expression, preventing unphysical accumulation.

> [!TIP]
> The `metadata` dict on every mock prediction (`backend`, `novelty_sigma`, `n_tokens`) is the intended observation point for downstream uncertainty consumers — the `novelty_sigma` emitted here feeds the same uncertainty channel that the environment's OOD assessment uses, so mock-mode uncertainty ranking mirrors live-backend behavior structurally.

Sources: [mock_backend.py](src/cellgym/backends/mock_backend.py#L386-L402), [mock_backend.py](src/cellgym/backends/mock_backend.py#L452-L488), [mock_backend.py](src/cellgym/backends/mock_backend.py#L497-L501)

## Selecting and Injecting a Backend

Backend selection flows through the [Configuration System](22-configuration-system). `BackendConfig` declares `type: Literal["mock", "huggingface"]` with `"mock"` as the default, plus `n_rollouts_uncertainty` (default 3) that parameterizes the ensemble. The packaged `configs/config.yaml` ships with `type: mock`, so `load_config()` and a bare `BioLabEnv()` produce a fully functional CPU environment with zero model downloads. For custom runtimes, the environment constructor exposes direct dependency injection: pass any `CellGemmaBackend` instance as `backend=`, and it takes precedence over the config default. The injected backend is then wrapped in `CellGemmaTransition`, which, at each environment step, assembles a `PerturbationQuery` from the live cell population state and invokes `predict_stochastic_ensemble()` — the abstract contract's inherited method — with the primary prediction taken as `ensemble[0]`.

```python
# Default (mock, zero-download):
env = BioLabEnv(config=load_config(task_name="sensitization"))

# Explicit injection (swaps to llama.cpp runtime):
env = BioLabEnv(config=config, backend=LlamaCppCellGemmaBackend())
```

Sources: [config.py](src/cellgym/config.py#L14-L24), [config.yaml](src/cellgym/configs/config.yaml#L6-L13), [biolab_env.py](src/cellgym/envs/biolab_env.py#L86-L99), [kinetics.py](src/cellgym/biology/kinetics.py#L124-L143)

## Contract Verification in the Test Suite

The mock's guarantees are pinned by `tests/test_cellgemma_interface.py`. The determinism test constructs a 256-gene trametinib query and asserts that two calls with identical `seed=123, temperature=0.7` yield identical `raw_text` and all-close `lfc_vector` — the property that makes CI flakes impossible. The same test file verifies that the mock produces interface-compliant prompts (including two `Gene knockdown:` sections for combinatorial CRISPR queries), and separately asserts the HuggingFace backend's formatted prompt passes `CellGemmaPromptBuilder.validate_formatted_prompt` with matching generation kwargs — closing the parity loop described above.

| Verified property | Test assertion | Lineage |
|---|---|---|
| Rollout determinism | Same seed → identical `raw_text` + `np.allclose` LFC vectors | [test_cellgemma_interface.py](tests/test_cellgemma_interface.py#L103-L120) |
| Config constraint enforcement | `add_special_tokens=True` raises `ValueError` | [test_cellgemma_interface.py](tests/test_cellgemma_interface.py#L23-L32) |
| Prompt format parity (mock vs. HF) | `validate_formatted_prompt` passes; identical kwargs | [test_cellgemma_interface.py](tests/test_cellgemma_interface.py#L122-L127) |
| Combinatorial CRISPR prompts | Two `Gene knockdown:` sections in mock output | [test_cellgemma_interface.py](tests/test_cellgemma_interface.py#L160-L161) |

Sources: [tests/test_cellgemma_interface.py](tests/test_cellgemma_interface.py#L103-L127)

## Try It: CPU Quickstart

The fastest way to observe the abstraction end-to-end is `examples/mock_quickstart.py`, which runs a three-step sensitization protocol (trametinib → IFNG → vorinostat) through `BioLabEnv` on the default mock backend, then exports the episode to Parquet and AnnData. Because the mock needs no GPU, no weights, and no network access, the entire workflow executes in seconds on any laptop — while exercising the identical prompt, parsing, decoding, and export paths a production run would use:

```bash
python examples/mock_quickstart.py
```

Sources: [examples/mock_quickstart.py](examples/mock_quickstart.py#L16-L62)

## Where to Go Next

With the contract and its default implementation covered, the natural progression through the catalog is:

1. **[CellGemma Interface Compliance](11-cellgemma-interface-compliance)** — the prompt format, tokenization constraints, and HF backend that the mock mirrors.
2. **[llama.cpp GGUF Inference](12-llama-cpp-gguf-inference)** — CPU-only inference as a middle ground between mock and GPU.
3. **[Expression Decoder Architectures](13-expression-decoder-architectures)** — the `ExpressionDecoder` stage the mock invokes at the end of its pipeline.
4. **[BioLabEnv POMDP Design](14-biolabenv-pomdp-design)** — how the environment orchestrates backends via `CellGemmaTransition`.