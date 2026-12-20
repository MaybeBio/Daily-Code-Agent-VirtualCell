

Reimplementations are only useful if you can trust them. This page explains **how nanomirrors establishes that its from-scratch models produce the same numbers as the original implementations** — the verification protocol itself, the tolerance policy, the checkpoint-ingestion strategies that make comparison possible, and the input-pipeline details where equivalence is most often silently broken. It covers the reasoning behind the methodology rather than a runnable tutorial.

## Why Reimplementations Need a Trust Contract

Nanomirrors' value proposition — readable, single-file reimplementations of scGPT, Geneformer, and State — carries an inherent risk: a rewritten transformer can look correct, train without errors, and still be quietly wrong. The project addresses this by making **faithfulness an explicit, documented promise**: implementations are "tested for numerical equivalence against the official code and in reference to the paper." This is not a per-model afterthought; it is stated as one of the four pillars of the library, next to API unification and readability.

Sources: [README.md](/README.md#L28-L33), [README.md](/README.md#L231-L236)

The published guarantee is per-model and auditable: the README's *References and verification* table records, for each family, the source paper, the verification verdict, and an honest scope note — for example, scGPT is marked "Equivalent; 1.38× faster in our benchmark," which tells you equivalence and performance deltas are tracked as separate claims. Treating the verdict as a published artifact (rather than an internal checkbox) is what turns equivalence from a promise into a methodology.

Sources: [README.md](/README.md#L199-L205)

## The Core Protocol: Dual Loading, Fixed Inputs, Tolerance-Bounded Comparison

The methodology documented in the repository reduces to a three-step protocol:

1. **Dual loading** — load the official checkpoint into *both* the reference implementation and the nanomirrors implementation.
2. **Fixed inputs** — run both models on identical, frozen inputs.
3. **Tolerance-bounded comparison** — assert `torch.allclose(ours, ref, atol=1e-3)`.

Sources: [README.md](/README.md#L231-L236)

```mermaid
flowchart TD
    A["Official checkpoint (Hugging Face Hub)"] --> B["Load into reference implementation"]
    A --> C["Load into nanomirrors implementation"]
    B --> D["Freeze a fixed input batch<br/>(tokens, values, masks identical)"]
    C --> D
    D --> E["Forward pass, eval mode, both models"]
    E --> F["torch.allclose(ours, ref, atol=1e-3)"]
    F -->|pass| G["Record verdict: Equivalent"]
    F -->|fail| H["Bisect divergence:<br/>param mapping / preprocessing / attention path"]
    H --> C
```

The choice of `atol=1e-3` deserves explanation. `torch.allclose` checks `|ours − ref| ≤ atol + rtol·|ref|` element-wise (with `rtol` at its default `1e-5` when unspecified), so the absolute term dominates for near-zero activations. A strict bitwise comparison is unattainable and uninformative for float32 transformers: GPU reduction order is non-associative, fused kernels reassociate intermediate sums, and a flash-attention kernel computes softmax·V in a different numerical order than a manual `q @ kᵀ → softmax → @ v` path. An absolute tolerance of 1e-3 sits comfortably above this numerical noise floor for expression-scale activations while still being tight enough to expose real bugs — a mis-loaded layer, a transposed projection, or a wrong normalization epsilon produces deviations orders of magnitude larger.

Sources: [README.md](/README.md#L231-L236)

> [!TIP]
> The protocol's power comes from the *dual* load: because the reference model consumes the same checkpoint file, any equivalence failure localizes to the nanomirrors side — either the weight mapping or the forward computation. You never have to wonder whether the reference itself drifted.

## Checkpoint Ingestion Strategies: How Comparison Becomes Possible

Numerical comparison presupposes that both implementations can *consume the same weights*. The three model families take deliberately different ingestion routes, and each route shapes what the equivalence check can cover.

| Family | Weight source | Backbone | Remapping needed | Load policy |
|---|---|---|---|---|
| **scGPT** | Converted safetensors (`paradoxdan/nano-scGPT`) | From-scratch blocks (`scGPTBlock`, custom attention) | Parameter names rewritten to match the simplified module tree | `load_state_dict(..., strict=False)` |
| **Geneformer** | Original safetensors (`ctheodoris/Geneformer`), unmodified | Reused `BertForMaskedLM` from Hugging Face | None — key names are already the reference's own | `load_state_dict(..., strict=False)` |
| **State** | None — trained from scratch | Reused HF `LlamaModel` (bidirectional, NoRoPE) | N/A | No pretrained weights loaded |

```mermaid
flowchart LR
    subgraph Sources["Published checkpoints"]
        S1["wanglab/scGPT-human vocab.json"]
        S2["paradoxdan/nano-scGPT<br/>(converted safetensors)"]
        S3["ctheodoris/Geneformer<br/>(original safetensors)"]
    end
    S2 -->|"from_pretrained → strict=False"| M1["scGPTModel<br/>(from-scratch transformer)"]
    S3 -->|"from_pretrained → strict=False"| M2["GeneformerModel<br/>(wraps BertForMaskedLM)"]
    S1 -->|"vocab only"| T1["scGPTTokenizer<br/>(preprocessing parity)"]
    M1 --> G["Numerical gate:<br/>allclose(atol=1e-3)"]
    M2 --> G
    T1 --> G
    M3["StateForPerturbationResponsePrediction<br/>(HF LlamaModel + NoRoPE,<br/>scratch weights)"] --> G2["Structural parity:<br/>same backbone classes + patches"]
```

The scGPT route is the most demanding: the nanomirrors implementation is a genuine rewrite (`scGPTAttnention`, `scGPTBlock`, gene and continuous-value encoders), so the official weights must be converted into a safetensors file whose keys match the new module tree before `load_state_dict` can place them correctly. `from_pretrained` pins this converted artifact (`paradoxdan/nano-scGPT`) and loads it on CPU, making the ingestion path reproducible from a single `hf_hub_download` call.

Sources: [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L211-L222), [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L1-L10)

Geneformer takes the opposite trade-off: instead of rewriting BERT, it wraps `BertForMaskedLM` directly and loads the *original, unmodified* checkpoint files straight from the Geneformer Hub repo, selected per variant (`Geneformer-V2-104M`, `Geneformer-V1-10M`). With zero key remapping and zero architectural reinterpretation, the equivalence burden collapses to configuration parity — `GeneformerConfig.to_hf_config()` must reproduce the reference's hyperparameters exactly.

Sources: [modeling_geneformer.py](/src/nanomirrors/models/geneformer/modeling_geneformer.py#L4-L14), [modeling_geneformer.py](/src/nanomirrors/models/geneformer/modeling_geneformer.py#L53-L65)

State is structurally different: `from_pretrained` explicitly initializes from configuration and loads **no pretrained weights** ("No pretrained weights are loaded"). Its equivalence story therefore cannot rest on weight-level comparison at all. Instead it relies on **backbone reuse** — the transformer is Hugging Face's `LlamaModel`/`GPT2Model`, i.e., the same battle-tested kernels the original State builds on — restricted to identical patch semantics (details in the next section) plus task-level parity of training and evaluation.

Sources: [modeling_state.py](/src/nanomirrors/models/state/modeling_state.py#L208-L229), [modeling_state.py](/src/nanomirrors/models/state/modeling_state.py#L64-L99)

### The `strict=False` Contract

All checkpoint loading uses `strict=False`, which loads every key whose name matches and **silently skips** missing and unexpected keys. This policy is deliberate: the perturbation-prediction task wrappers attach freshly initialized heads on top of the pretrained base — scGPT's `AffineExprDecoder` and Geneformer's `delta_head`/`output_head` are printed as "randomly initialized" at load time — and `strict=False` is what allows a partially pretrained composite model to assemble without error. The cost is that a renamed or renamed-away encoder key would also be silently skipped. This is precisely why the protocol gates the *base* model with `allclose` immediately after ingestion: the tolerance check is the only detector for a silent key mismatch.

Sources: [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L276-L287), [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L291-L321), [modeling_geneformer.py](/src/nanomirrors/models/geneformer/modeling_geneformer.py#L67-L81)

> [!TIP]
> If you extend nanomirrors with a new model (or re-run a checkpoint conversion), treat the first `allclose` after `from_pretrained` as a *load-placement* test, not just a math test — with `strict=False`, a single wrong key name degrades to random weights with no warning except the tolerance failure.

## Architectural Fidelity Levers in the Rewritten Code

Where nanomirrors *does* rewrite computation, the code preserves explicit switch points that mirror the reference's behavior — these are the places an equivalence check would first fail if they drifted.

**scGPT** implements attention with two fully enumerated paths: an SDPA/flash path and a manual `q@kᵀ → scale → mask → softmax → dropout → @v` path, selected at construction time from `config.attention_imp` (with a runtime capability probe and an explicit fallback warning if flash attention is unavailable). Equivalence must therefore hold on *whichever path the verification environment takes* — the manual path is the canonical reference arithmetic, and the flash path must agree within the same tolerance. The transformer block similarly supports both pre-norm and post-norm residual ordering via `config.pre_norm`, preserving the reference architecture's configurability rather than hard-coding one variant.

Sources: [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L20-L33), [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L39-L62), [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L70-L96)

**State** demonstrates the highest-leverage fidelity technique in the codebase: *don't rewrite what you can reuse*. The bidirectional set transformer is constructed from stock `GPT2Model`/`LlamaModel` and then patched with surgical, auditable edits — `is_causal = False` on every attention block to convert causal into bidirectional attention, token and positional embeddings frozen and zeroed so that `inputs_embeds` alone carry information, and a `NoRoPE` module installed in place of rotary embeddings that returns all-ones cosines and all-zeros sines (documented in its own docstring as "removing positional information"). Each patch is a small, individually verifiable delta against a backbone whose numerics are shared with the original implementation — a far smaller divergence surface than a hand-written attention kernel.

Sources: [modeling_state.py](/src/nanomirrors/models/state/modeling_state.py#L28-L39), [modeling_state.py](/src/nanomirrors/models/state/modeling_state.py#L47-L61), [modeling_state.py](/src/nanomirrors/models/state/modeling_state.py#L92-L99)

| Fidelity lever | Applied to | Mechanism | Equivalence role |
|---|---|---|---|
| Converted checkpoint | scGPT | Key-renamed safetensors on the Hub | Makes reference weights loadable into rewritten modules |
| Backbone reuse | Geneformer, State | Stock HF `BertForMaskedLM` / `LlamaModel` | Inherits reference numerics directly |
| Behavioral patches | State | `is_causal=False`, zeroed embeddings, `NoRoPE` | Reproduces architecture deltas as minimal, reviewable diffs |
| Dual-path attention | scGPT | Flash vs. manual softmax path | Guarantees tolerance holds across hardware/kernel availability |
| Pre/post-norm switch | scGPT | `config.pre_norm` residual ordering | Preserves reference architecture configurability |

## Input-Pipeline Equivalence: The Hidden Half of the Methodology

Identical weights do not produce identical outputs unless the *inputs* are identical. For cell foundation models the input pipeline — vocab alignment, normalization, and tokenization — is where the original implementations encode most of their published behavior, so nanomirrors treats preprocessing as part of the equivalence surface.

**scGPT** tokenization mirrors the reference pipeline step for step: restrict the expression matrix to genes present in the official `wanglab/scGPT-human` vocabulary, keep only non-zero entries, prepend the `<cls>` token with the sentinel value, then bin expression values into quantiles with the same hyperparameters as the original (`num_bins=51`, `keep_first_n_tokens=1` so the CLS value is never binned, `pad_value=-2.0`). One subtle but critical detail: `binning_deterministic=False` reproduces the original scGPT's *stochastic* bin-edge assignment — `_digitize` computes both left-edge and right-edge bin indices and randomly interpolates between them for values that fall exactly on a bin boundary, exactly as the reference does. Sequences longer than `max_length=1200` are subsampled by random permutation (again preserving the CLS slot), with deterministic truncation available as a fallback.

Sources: [input_encoding_scgpt.py](/src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L9-L24), [input_encoding_scgpt.py](/src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L42-L75), [input_encoding_scgpt.py](/src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L94-L130), [input_encoding_scgpt.py](/src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L133-L138)

**Geneformer** rank-value tokenization documents its own equivalence chain in one line — "align vocab → median-normalize → drop zero exprs → descending rank" — and each stage has a reference-faithful implementation detail. Gene identity is canonicalized before vocab lookup: symbols are mapped to Ensembl IDs, version suffixes are stripped only from `ENS*` identifiers, and an alias-mapping table is applied. Duplicate canonical IDs are *summed* rather than deduplicated, matching the reference's treatment of multi-mapping genes. Cells are target-sum-normalized, divided by per-gene medians from the published dictionary, zero-expression genes dropped, and the surviving tokens ranked by descending normalized value via `np.argsort(-row)`. The `retain_genes` mechanism then guarantees perturbed genes survive truncation — a PRP-specific correctness constraint that mirrors the original's handling of perturbation targets.

Sources: [input_encoding_geneformer.py](/src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L17-L20), [input_encoding_geneformer.py](/src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L46-L59), [input_encoding_geneformer.py](/src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L109-L116), [input_encoding_geneformer.py](/src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L139-L196)

| Equivalence-sensitive input parameter | Family | Value | Why it matters |
|---|---|---|---|
| `num_bins` / `keep_first_n_tokens` | scGPT | 51 / 1 | Quantile binning must match the original's discretization; the CLS slot is exempt from binning |
| `binning_deterministic` | scGPT | `False` (stochastic edges) | Reproduces reference behavior for values on bin boundaries; randomizes a real input tensor |
| `pad_value` / `cls_value` | scGPT | `-2.0` / `-2.0` | Sentinel values feed the value encoder; wrong sentinels shift every padded activation |
| `target_sum` | Geneformer | `10000.0` | Normalization constant before median scaling; changes every rank |
| Ensembl version stripping | Geneformer | `ENS…\.(\d+)` only | Over-aggressive stripping would corrupt non-Ensembl identifiers |
| `max_genes = input_size − special tokens` | Geneformer | 4096 − 2 | Rank budget must match the reference context window |

> [!TIP]
> Stochastic binning and random over-length subsampling mean *identical inputs can yield different token sequences across runs*. Verification against a reference must therefore pin the RNG (`seed_everything`) or force deterministic binning — otherwise you are comparing two different tokenizations, and the tolerance check fails for reasons that have nothing to do with the model weights.

## From Weights to Task Metrics: The Outer Verification Layer

Token-and-weight-level equivalence certifies the module; the methodology closes the loop at the task level, where a trained model must reproduce the original's *published performance*. The PRP harness standardizes everything a reproduction needs: fixed benchmark datasets (`adamson2016`, `arc_replogle_nadig`) selected through the registry's checkpoint→family mapping, full-seed pinning via `seed_everything` (Python hash seed, `random`, NumPy, torch CPU/CUDA, and cuDNN determinism flags), and machine-readable artifacts — `eval_results.npz` holding predictions, ground truths, perturbation labels, and covariates, plus `eval_metrics.json` — that make an apples-to-apples comparison against a reference run possible after the fact.

Sources: [scgpt_prp.py](/src/nanomirrors/tasks/scgpt_prp.py#L18-L22), [scgpt_prp.py](/src/nanomirrors/tasks/scgpt_prp.py#L43-L51), [scgpt_prp.py](/src/nanomirrors/tasks/scgpt_prp.py#L160-L186), [registry.py](/src/nanomirrors/auto/registry.py#L24-L30)

The metrics computed over those artifacts form the comparison vocabulary: expression-level MSE, condition-grouped deltas, and the energy distance between predicted and ground-truth distributions. This layer matters especially for State, whose equivalence claim cannot rest on weight identity (none are loaded) and is therefore validated by whether the scratch-trained model lands in the same performance regime as the reference under identical splits and metrics. The metric definitions themselves are covered in depth in [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis); what concerns this page is their *role as the outermost equivalence gate*.

Sources: [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L13-L67), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L107-L123), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L125-L161)

```mermaid
flowchart TD
    subgraph L1["Layer 1 — Module equivalence"]
        A1["Same checkpoint loaded twice"] --> A2["Fixed inputs"]
        A2 --> A3["allclose(atol=1e-3)"]
    end
    subgraph L2["Layer 2 — Input parity"]
        B1["Tokenizer reproduces reference preprocessing"] --> B2["Seeded RNG or deterministic binning"]
    end
    subgraph L3["Layer 3 — Task parity"]
        C1["Standard splits + seed pinning"] --> C2["Metric artifacts (npz/json)"]
        C2 --> C3["Compare against published numbers"]
    end
    L1 --> L2 --> L3
```

## What "Equivalent" Claims — and What It Does Not

Reading the methodology precisely, the published verdict makes a bounded claim: *on fixed inputs, with the same checkpoint, the nanomirrors forward pass agrees with the reference within an absolute tolerance of 1e-3*. It does **not** claim bitwise determinism across hardware (the flash/manual attention paths alone forbid that), nor does it extend to the randomly initialized task heads, which are new modules with no reference counterpart to compare against. The verification table is correspondingly explicit where scope differs — State's "Equivalent" verdict sits next to a from-scratch trainer and an embedding pathway still marked as coming soon, and scGPT's entry records a 1.38× speedup as a separate fact from equivalence, so performance gains are never smuggled into the correctness claim.

Sources: [README.md](/README.md#L199-L205), [modeling_state.py](/src/nanomirrors/models/state/modeling_state.py#L208-L229), [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L276-L287)

This layering gives you, the advanced user, a practical trust model: *pretrained-base embeddings* are reference-faithful to within 1e-3; *task heads* are new parameters whose quality is bounded by the task-level metric reproduction rather than by tolerance checks; and *scratch-trained State* is bounded by structural parity plus benchmark reproduction. Each layer has a different verification instrument, and conflating them is the main misuse of the "Equivalent" label.

Sources: [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L211-L222), [modeling_geneformer.py](/src/nanomirrors/models/geneformer/modeling_geneformer.py#L53-L65)

## Applying the Methodology to a New Model

The three families triangulate a reusable checklist for anyone adding a fourth. Choose the cheapest ingestion route that permits weight comparison (direct original files, if keys match; converted safetensors, if not); decide the `strict=False` policy consciously and gate the base model immediately after load; enumerate every architectural switch the reference exposes (attention path, norm placement) and implement both branches; port the tokenizer stage-for-stage, including stochastic behavior and sentinel values; pin seeds and publish metric artifacts so downstream users can reproduce your verification; and record the verdict in the verification table with performance deltas kept separate. The mechanics of registration and facade wiring for a new family are covered in [Extending with New Models](21-extending-with-new-models), with registry resolution details in [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution) and Hub download mechanics in [Checkpoint Loading from Hugging Face Hub](9-checkpoint-loading-from-hugging-face-hub).

Sources: [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L211-L222), [modeling_geneformer.py](/src/nanomirrors/models/geneformer/modeling_geneformer.py#L53-L65), [modeling_state.py](/src/nanomirrors/models/state/modeling_state.py#L208-L229), [registry.py](/src/nanomirrors/auto/registry.py#L24-L30)

| Verification step | Instrument in nanomirrors | Failure signal |
|---|---|---|
| Weight placement | `from_pretrained` + `load_state_dict(strict=False)` | `allclose` fails right after load |
| Forward arithmetic | Dual-path attention / norm switches; backbone reuse | Tolerance failure on one path only |
| Input parity | Reference-parameterized tokenizers | Rank/bin/token drift; seed-dependent mismatches |
| Reproducibility | `seed_everything`, fixed dataset splits | Run-to-run variance in metrics |
| Task parity | `eval_results.npz` / `eval_metrics.json` artifacts | Divergence from published benchmark numbers |

## Where to Go Next

To see the modules this methodology certifies, read the implementation pages: [scGPT Transformer From Scratch](10-scgpt-transformer-from-scratch), [Geneformer Rank-Value Tokenization](11-geneformer-rank-value-tokenization), and [State Bidirectional Set Transformer](12-state-bidirectional-set-transformer). For the metrics that form the task-level gate, continue to [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis); for the training loop that produces the artifacts compared there, see [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping).