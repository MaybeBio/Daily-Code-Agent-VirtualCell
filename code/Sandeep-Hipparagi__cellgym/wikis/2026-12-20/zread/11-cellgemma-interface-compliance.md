

CellGym treats `google/cellgemma-e4b` not as a generic chat model but as a *biological foundation model with a hard input/output contract*. This page dissects the compliance layer that every inference backend — HuggingFace, llama.cpp, or the deterministic Mock — must satisfy: the frozen inference configuration, the strict Gemma 4 non-conversational prompt format, the ranked residual output parser, and the pluggable expression decoders that convert ranked `+GENE / -GENE` tokens into continuous log-fold-change vectors. All of this is verified by a dedicated test suite (`tests/test_cellgemma_interface.py`).

```mermaid
flowchart LR
    Q["PerturbationQuery<br/>(frozen dataclass)"] --> PB["CellGemmaPromptBuilder<br/>build_prompt()"]
    PB --> V{"validate_formatted_prompt()<br/>wrapper • order • forbidden tokens"}
    V -->|"compliant prompt"| B["CellGemmaBackend.predict()"]
    B -->|"raw_text"| P["parse_cellgemma_output()<br/>regex + dedupe + rank"]
    P --> RR["tuple[RankedResidual]"]
    RR --> D["ExpressionDecoder<br/>(rank_decay / quantile_calibrated / official_hf)"]
    D --> CP["CellGemmaPrediction<br/>prompt • raw_text • lfc_vector • predicted_expression"]
    HF["HuggingFaceCellGemmaBackend"] -.->|"implements"| B
    MK["MockCellGemmaBackend"] -.->|"implements"| B
    LC["LlamaCppCellGemmaBackend"] -.->|"implements"| B
```

Sources: [base.py](src/cellgym/backends/base.py#L71-L104), [prompt.py](src/cellgym/backends/prompt.py#L306-L390), [decoder.py](src/cellgym/backends/decoder.py#L94-L157), [cellgemma_hf.py](src/cellgym/backends/cellgemma_hf.py#L142-L193)

## The Inference Contract: Config, Query, Prediction

The contract lives in `src/cellgym/backends/base.py` and consists of three frozen dataclasses plus one abstract base class. `CellGemmaInferenceConfig` encodes the sampling and tokenization hyperparameters *mandated* by `google/cellgemma-e4b`: `model_id="google/cellgemma-e4b"`, `do_sample=True`, `temperature=0.7`, `max_new_tokens=8192`, `add_special_tokens=False`, plus deployment knobs (`quantization="4bit"`, `device_map="auto"`). Compliance is enforced at construction time — `__post_init__` raises `ValueError("CellGemma requires add_special_tokens=False.")` if you attempt to enable special-token injection, and rejects negative temperatures or non-positive token budgets. Because the dataclass is `frozen=True` and `slots=True`, an accepted config is immutable and memory-lean.

`PerturbationQuery` is the structured biological request every backend receives: intervention class, target ID or SMILES, normalized + display dosage, cell context, gene panel, baseline expression, and optional pre-computed `mean_shift_baseline`, `source_genes`, `mean_global_genes`, and `combinatorial_targets`. `CellGemmaPrediction` is what every backend must return: the exact prompt, raw model text, ranked residuals, the decoded `DecodedPerturbation` (continuous LFC + predicted expression), the effective rollout seed, temperature, and provenance metadata. This symmetry — identical in/out types for all backends — is what makes backends 1:1 swappable inside `BioLabEnv`.

The `CellGemmaBackend` ABC declares only two abstract members (`config` property and `predict(query, *, seed, temperature)`) but ships a concrete `predict_stochastic_ensemble()` that runs `n_rollouts` seeded predictions (`base_seed + i`) to quantify epistemic uncertainty, plus a `top_gene_tokens()` helper for selecting highly expressed genes.

| Contract element | Type | Compliance role |
|---|---|---|
| `CellGemmaInferenceConfig` | frozen dataclass | Mandated sampling/tokenization rules; rejects invalid config in `__post_init__` |
| `PerturbationQuery` | frozen dataclass | Canonical biological input, same shape for all backends |
| `CellGemmaPrediction` | frozen dataclass | Canonical rollout output incl. full provenance (`rollout_seed`, `temperature`, `metadata`) |
| `CellGemmaBackend` | ABC | `predict` + `config` abstract; `predict_stochastic_ensemble` inherited by all |

Sources: [base.py](src/cellgym/backends/base.py#L17-L36), [base.py](src/cellgym/backends/base.py#L38-L68), [base.py](src/cellgym/backends/base.py#L71-L118)

## Prompt Format Compliance: The Gemma 4 Turn Protocol

`CellGemmaPromptBuilder` is the single authority on prompt shape, and its docstring enumerates the enforced rules: no system prompts or chat history, no `<|think|>` reasoning tokens, exact section order `preamble → perturbation description → Source: → Mean Global prediction: → Target:`, the exact turn wrapper `<|turn>user\n{prompt}\n<|turn>model\n`, top-1,000 genes strictly > 0 ranked highest-to-lowest in both gene sections, and automatic knowledge-graph sentence injection for CRISPR knockdowns and cytokines. The constants anchoring these rules are module-level and importable: `TURN_USER_PREFIX`, `TURN_MODEL_SUFFIX`, `OFFICIAL_PROTEIN_CODING_GENE_COUNT = 19881`, `OFFICIAL_TOP_GENES_LIMIT = 1000`, and the `FORBIDDEN_TOKENS` tuple (`<|think|>`, `</|think|>`, `<|turn>system`, `<|system|>`, `System:`).

Gene-section construction is deterministic and auditable: `rank_positive_genes()` keeps only expression strictly greater than zero, sorts stably in descending order, caps at `top_k` (default 1,000), and uppercases all HGNC symbols; `compute_mean_global_genes()` first computes `np.maximum(0.0, control_expr + mean_delta_global)` before applying the same ranking, so the mean-global section is always a biologically plausible non-negative profile.

Validation is centralized in the static `validate_formatted_prompt()`: it checks the turn wrapper on both ends, scans for every forbidden token, locates `Perturbation:` / `Gene knockdown:`, `Source:`, `Mean Global prediction:`, and `Target:`, and asserts the strict ordering `0 < pert_pos < source_pos < mean_pos < target_pos` with a clean `Target:` termination. Crucially, `build_prompt()` itself calls the validator on its own output before returning — every prompt produced in CellGym is certified compliant at birth, and any backend re-validating externally (as the tests do) gets a no-op guarantee.

| Compliance rule | Enforcement point | Failure mode |
|---|---|---|
| `add_special_tokens=False` | `CellGemmaInferenceConfig.__post_init__` | `ValueError` at construction |
| Exact turn wrapper | `build_prompt` + `validate_formatted_prompt` | `ValueError` ("must start with '<\|turn>user\n'") |
| Forbidden tokens | `FORBIDDEN_TOKENS` scan in validator | `ValueError("Forbidden token detected…")` |
| Section order | `0 < pert < source < mean < target` check | `ValueError("Invalid section ordering…")` |
| Genes strictly > 0, ranked desc., ≤ 1,000 | `rank_positive_genes` / `compute_mean_global_genes` | Empty list if no positive expression |
| Clean `Target:` termination | trailing-body check in validator | `ValueError` |

> [!TIP]
> The validator is a static method on the builder, so any string can be certified independently of the builder instance. The test suite exploits this: `HuggingFaceCellGemmaBackend.format_query()` output is piped straight into `CellGemmaPromptBuilder.validate_formatted_prompt()` to prove that backend-level formatting (not just builder-level) satisfies the protocol.

Sources: [prompt.py](src/cellgym/backends/prompt.py#L14-L24), [prompt.py](src/cellgym/backends/prompt.py#L132-L149), [prompt.py](src/cellgym/backends/prompt.py#L164-L203), [prompt.py](src/cellgym/backends/prompt.py#L359-L390)

## Input Preprocessing: Pseudobulk Alignment

Before prompt assembly, raw count data must be aligned to CellGemma's pseudobulk specification. `preprocess_pseudobulk_counts()` performs the four-step official recipe: subset to the protein-coding panel (19,881 standard genes), library-size normalize to `target_sum` (default 10,000 CPM/CP10K), apply `log1p`, and uppercase all HGNC symbols. It accepts mappings (gene → count), 1D arrays (aligned to the panel), or 2D arrays (summed over axis 0 for pseudobulk aggregation), and handles re-alignment from arbitrary `input_genes` orderings via an uppercase-symbol lookup. The result is a frozen `PreprocessedPseudobulk` whose `as_dict()` yields the symbol → normalized-log1p mapping ready for prompt-side ranking. This stage guarantees that the gene symbols entering `Source:` and `Mean Global prediction:` match the token space the model was trained on.

Sources: [prompt.py](src/cellgym/backends/prompt.py#L36-L48), [prompt.py](src/cellgym/backends/prompt.py#L51-L106)

## Output Parsing and Residual Decoding

CellGemma's raw completion is a ranked list of residual differentially-expressed genes, e.g. `"1. +GPNMB, +HLA-A -MYC"`. Compliance on the output side starts with `parse_cellgemma_output()`: the `RESIDUAL_TOKEN_RE` regex captures signed gene symbols while the parser strips numbering prefixes (`^\s*\d+[.)]\s*`) and trailing punctuation, preserves first-seen rank order, and deduplicates repeated symbols. The regex's character class (`[A-Za-z][A-Za-z0-9_.\-]*`) deliberately excludes digit-leading tokens, so bare signed numbers like `+1` or `-0.5` can never masquerade as gene symbols — a property the tests pin down explicitly.

Parsing yields `tuple[RankedResidual]` (gene, direction ±1, integer rank), which decoders convert into continuous biology via the `ExpressionDecoder` ABC: `decode(ranked_residuals, mean_shift_baseline, gene_names, *, baseline_expression, max_expression=16.0) -> DecodedPerturbation`. Three implementations ship behind the `DecoderRegistry` factory:

| Decoder | Registered name | Magnitude law | Defaults | Notes |
|---|---|---|---|---|
| `RankDecayExpressionDecoder` | `rank_decay` | `amplitude · exp(-decay_rate · rank)` | amplitude=3.2, decay=0.035 | Default in both backends; strict rank-decay intuition |
| `QuantileCalibratedDecoder` | `quantile_calibrated` | `Φ⁻¹(q) · effect_scale`, q = 0.5 + 0.495·(1 − r/(n+1)) | effect_scale=1.15, max_abs=3.5 | Uses dependency-free Acklam inverse-normal approximation |
| `OfficialExpressionDecoder` | `official_hf` | Rank-decay scores projected through official HF `model.safetensors` tensors (diagonal scale or W/bias) | bundle config (`residual_scale`, `rank_decay`, `max_abs_residual`) | Validates tensor keys; falls back to unprojected decay with a `UserWarning` |

All decoders share the same closing algebra: `residual_lfc = mean_shift_baseline + signed_magnitude`, and `predicted_expression = clip(baseline_expression + lfc_vector, 0, 16.0)` when a baseline expression is supplied — guaranteeing physically bounded, non-negative expression in log scale regardless of decoder choice. Case-insensitive gene resolution (`gene.upper()`) is applied at lookup, and unmatched symbols are reported in `unmapped_genes` rather than silently dropped.

> [!TIP]
> The `OfficialExpressionDecoder` treats unexpected safetensors keys as a compatibility hazard, not a crash: it emits a `UserWarning` and uses deterministic unprojected scaling. The tests verify that two bundles with arbitrarily different "junk" weights decode identically — i.e., fallback behavior is fully deterministic and RMS heuristics are never applied to unknown tensors.

Sources: [decoder.py](src/cellgym/backends/decoder.py#L18-L116), [decoder.py](src/cellgym/backends/decoder.py#L119-L157), [decoder.py](src/cellgym/backends/decoder.py#L160-L218), [decoder.py](src/cellgym/backends/decoder.py#L221-L278), [decoder.py](src/cellgym/backends/decoder.py#L281-L306)

## Backend Swappability: One Contract, Three Runtimes

Because the ABC fixes the interface, the HuggingFace, Mock, and llama.cpp backends are interchangeable drop-ins, and their `__init__` signatures are deliberately parallel: `(config, decoder, prompt_builder, ...)`. `HuggingFaceCellGemmaBackend` implements the GPU path with compliance woven into every stage of `predict()`: it loads `google/cellgemma-e4b` via `AutoModelForCausalLM` with `torch_dtype=bfloat16` and optional NF4 4-bit double-quantized or 8-bit `bitsandbytes` configs; tokenizes with `add_special_tokens=False` (hard-coded at the call site); seeds `torch.manual_seed` and `torch.cuda.manual_seed_all`; slices generated tokens after the prompt length and decodes with `skip_special_tokens=True`; then routes raw text through the shared `parse_cellgemma_output` → decoder pipeline. `build_generation_kwargs()` returns exactly `{"do_sample": True, "temperature": 0.7, "max_new_tokens": 8192}` for the default config, and degrades gracefully to greedy semantics (`do_sample=False`, `temperature=1.0`) when temperature ≤ 0.

`MockCellGemmaBackend` is the compliance twin for CPU and CI: it builds its prompts through the *same* `CellGemmaPromptBuilder` instance (so mock prompts pass the same validator), derives Perturb-seq/SciPlex-grounded latent effects from curated priors (including per-cell-line Thyroid GPNMB benchmark priors), and reproduces sampling statistics: noise is scaled by `temperature × novelty_sigma`, where `novelty_sigma` rises for out-of-distribution or over-dosed queries. Reproducibility is structural, not incidental — the RNG seed is `blake2b(prompt) XOR rollout_seed`, so identical (query, seed) pairs yield byte-identical raw text and LFC vectors across runs and machines.

| Backend | Hardware | Real model | Determinism source | Prompt path |
|---|---|---|---|---|
| `MockCellGemmaBackend` | CPU / CI | No (curated priors) | `blake2b(prompt) ⊕ seed` RNG | Shared `CellGemmaPromptBuilder` |
| `HuggingFaceCellGemmaBackend` | CUDA GPU (4/8-bit optional) | Yes, `google/cellgemma-e4b` | `torch.manual_seed` (+CUDA) | Shared `CellGemmaPromptBuilder` |
| `LlamaCppCellGemmaBackend` | CPU / GGUF | Yes, GGUF quantized | llama.cpp sampler seed | Shared contract (see next pages) |

Sources: [cellgemma_hf.py](src/cellgym/backends/cellgemma_hf.py#L24-L46), [cellgemma_hf.py](src/cellgym/backends/cellgemma_hf.py#L52-L116), [cellgemma_hf.py](src/cellgym/backends/cellgemma_hf.py#L142-L193), [mock_backend.py](src/cellgym/backends/mock_backend.py#L307-L324), [mock_backend.py](src/cellgym/backends/mock_backend.py#L417-L510)

## Compliance Verification: What the Test Suite Pins Down

`tests/test_cellgemma_interface.py` converts the protocol into executable specification — five test functions, each guarding a distinct compliance facet:

| Test | Compliance facet verified |
|---|---|
| `test_inference_config_defaults_and_constraints` | Exact defaults; `add_special_tokens=True` raises `ValueError("add_special_tokens=False")` |
| `test_prompt_builder_enforces_strict_gemma4_format_and_section_order` | Wrapper prefix/suffix, no `<|think|>`, no `System:`, `P < S < M < T` ordering, forbidden-token preamble rejected |
| `test_residual_parser_and_decoders` | Rank/direction/dedup parsing; both decoders emit correctly-shaped vectors with `GPNMB > HLA-A > 0 > MYC` and clipping to [0, 16]; registry returns exact types |
| `test_mock_backend_determinism_and_hf_kwargs` | Same seed → identical raw text and LFC; HF `format_query` output passes `validate_formatted_prompt`; generation kwargs equal `{"do_sample": True, "temperature": 0.7, "max_new_tokens": 8192}` |
| `test_hf_backend_format_query_top1000_combinatorial_and_mocked_predict` | 1,200-gene panel truncates to exactly 1,000 tokens per section, descending order; combinatorial CRISPR emits one `Gene knockdown:` block per target; fake-torch harness asserts `model_id`, `add_special_tokens=False`, `skip_special_tokens=True` |
| `test_decoder_numeric_token_filtering_case_insensitive_and_safetensors_validation` | Bare numbers never parsed as genes; case-insensitive decoding; unexpected safetensors keys warn and decode deterministically |

The top-1,000 test is particularly instructive: given 1,200 genes with a descending expression ramp, both `Source:` and `Mean Global prediction:` sections contain exactly 1,000 space-separated symbols, ranked highest-to-lowest, with `GENE_1199` (the most-expressed gene) first — proving the official limit is a hard cap, not an approximation. The end-to-end mocked `predict()` confirms the full chain lands in a `CellGemmaPrediction` with `metadata["backend"] == "huggingface"`.

Sources: [test_cellgemma_interface.py](tests/test_cellgemma_interface.py#L23-L66), [test_cellgemma_interface.py](tests/test_cellgemma_interface.py#L103-L127), [test_cellgemma_interface.py](tests/test_cellgemma_interface.py#L130-L158), [test_cellgemma_interface.py](tests/test_cellgemma_interface.py#L242-L255), [test_cellgemma_interface.py](tests/test_cellgemma_interface.py#L258-L302)

## Consuming the Compliant Interface

From the outside, compliance is invisible: you construct a config, inject a backend into `BioLabEnv`, and step the environment. The GPU example shows the canonical configuration block — `model_id="google/cellgemma-e4b"`, `do_sample=True`, `temperature=0.7`, `max_new_tokens=8192`, `add_special_tokens=False` — followed by `HuggingFaceCellGemmaBackend(config=inf_cfg, lazy_load=False)` and `BioLabEnv(config=config, backend=backend)`. Swapping `HuggingFaceCellGemmaBackend` for `MockCellGemmaBackend` requires no other change, which is exactly why the mock backend is tagged "so they can be swapped 1:1 with live HF or llama.cpp backends" in its own source comments. All public symbols are re-exported from `cellgym.backends` (`__all__` spans the config, query/prediction types, backends, prompt builder, artifact store, registry, and decoders).

Sources: [gpu_cellgemma_run.py](examples/gpu_cellgemma_run.py#L24-L33), [mock_backend.py](src/cellgym/backends/mock_backend.py#L220-L223), [__init__.py](src/cellgym/backends/__init__.py#L45-L75)

## Where to Go Next

This page covered the *contract* and its enforcement. For the concrete runtimes that implement it, continue with [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend) for the ABC mechanics and CPU simulator internals, [llama.cpp GGUF Inference](12-llama-cpp-gguf-inference) for the third compliant runtime and its special-token handling, and [Expression Decoder Architectures](13-expression-decoder-architectures) for deeper mathematical treatment of the residual-to-LFC mappings.