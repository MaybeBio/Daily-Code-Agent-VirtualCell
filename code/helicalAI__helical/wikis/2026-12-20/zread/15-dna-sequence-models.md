

This page covers Helical's three DNA sequence foundation models — **HyenaDNA**, **Caduceus**, and **Evo 2** — the models that operate directly on raw nucleotide strings rather than single-cell expression matrices. All three implement the same two-call contract (`process_data` → `get_embeddings`) inherited from `HelicalDNAModel`, while diverging sharply in architecture, scale, and downstream capabilities. By the end of this page you will know how the DNA model family is structured, how each model tokenizes and embeds sequences, which hardware each demands, and where fine-tuning is supported. For the counterpart models that operate on count matrices, see [Single-Cell RNA Foundation Models](14-single-cell-rna-foundation-models); for the hybrid DNA-to-mRNA implementations, see [State-Space and mRNA Models](16-state-space-and-mrna-models).

Sources: [base_models.py](/helical/models/base_models.py#L146-L187), [hyena_dna/model.py](/helical/models/hyena_dna/model.py#L18-L47), [caduceus/model.py](/helical/models/caduceus/model.py#L21-L51), [evo_2/model.py](/helical/models/evo_2/model.py#L36-L74)

## Family Taxonomy and the `HelicalDNAModel` Contract

Every DNA model in Helical descends from a single specialization layer that sits between the abstract foundation-model base and the concrete implementations. The hierarchy is deliberately shallow: `HelicalDNAModel` adds exactly one shared capability — sequence validation — and delegates everything else (tokenizer choice, model loading, pooling) to each implementation.

```mermaid
classDiagram
    class HelicalBaseFoundationModel {
        <<abstract>>
        +process_data()*
        +get_embeddings()*
    }
    class HelicalDNAModel {
        +get_valid_dna_sequence(sequences, enforce_characters) list~str~
    }
    class HyenaDNA {
        -CharacterTokenizer tokenizer
        +process_data(sequences) Dataset
        +get_embeddings(dataset) ndarray
    }
    class Caduceus {
        -CaduceusTokenizer tokenizer
        -_pool_hidden_states()
        +process_data(sequences) Dataset
        +get_embeddings(dataset) ndarray
    }
    class Evo2 {
        -CharLevelTokenizer tokenizer
        +score_sequences()
        +generate()
        +get_embeddings(dataset, embedding_layer)
    }
    class HyenaDNAFineTuningModel
    class CaduceusFineTuningModel

    HelicalBaseFoundationModel <|-- HelicalDNAModel
    HelicalDNAModel <|-- HyenaDNA
    HelicalDNAModel <|-- Caduceus
    HelicalDNAModel <|-- Evo2
    HyenaDNA <|-- HyenaDNAFineTuningModel
    Caduceus <|-- CaduceusFineTuningModel
```

The shared validation gate, `get_valid_dna_sequence`, enforces that inputs contain only the characters `A, C, T, G, N` (with case-insensitive matching) and accepts either a `list[str]` or a `DataFrame` carrying a `"Sequence"` column — failing fast with a `ValueError` or `KeyError` otherwise. This is the single point where the DNA family differs structurally from the RNA family: RNA models additionally validate integer count matrices, while DNA models never touch `AnnData` at all, because their input modality is the sequence itself rather than a gene-expression profile. The full lifecycle of how `Dataset` objects flow through the interface is documented in [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings), and the abstract contract itself in [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy).

Sources: [base_models.py](/helical/models/base_models.py#L146-L187), [base_models.py](/helical/models/base_models.py#L28-L55), [base_models.py](/helical/models/base_models.py#L58-L143)

## Model Comparison at a Glance

The three models occupy distinct points on the scale/capability frontier. HyenaDNA and Caduceus are lightweight research-grade encoders suitable for CPU or single-GPU workflows; Evo 2 is a frontier-scale autoregressive model that adds generative and likelihood-scoring capabilities but forfeits fine-tuning support in exchange.

| Dimension | HyenaDNA | Caduceus | Evo 2 |
|---|---|---|---|
| Core architecture | Hyena operator (long implicit convolution) | Bidirectional Mamba with reverse-complement equivariance | StripedHyena 2 (hyena + interleaved attention) |
| Tokenization | Character-level (`A C G T N`) | Character-level with special tokens | Character-level, 512-token vocab |
| Max context (largest variant) | 1,024 nt | 131,072 nt (`16L-seqlen-131k` variants) | 1,048,576 nt (`evo2-7b`) |
| Embedding output | Single final hidden state | Pooled hidden state (mean/max/last/first) | Any named layer via forward hooks |
| Extra capabilities | — | RCPS / conjoin training paths | `score_sequences`, `generate` |
| Fine-tuning support | ✅ `HyenaDNAFineTuningModel` | ✅ `CaduceusFineTuningModel` | ❌ Not provided |
| Hardware requirement | CPU or CUDA (`device` config) | **CUDA only** (hard-coded) | Multi-GPU-class (vortex runtime) |
| Upstream implementation | [HazyResearch/hyena-dna](https://github.com/HazyResearch/hyena-dna) | [kuleshov-group/caduceus](https://github.com/kuleshov-group/caduceus) | Arc Institute via `vortex` |

Sources: [hyena_dna_config.py](/helical/models/hyena_dna/hyena_dna_config.py#L90-L101), [caduceus_config.py](/helical/models/caduceus/caduceus_config.py#L48-L97), [evo_2_config.py](/helical/models/evo_2/evo_2_config.py#L21-L85), [caduceus/model.py](/helical/models/caduceus/model.py#L56-L59), [evo_2/model.py](/helical/models/evo_2/model.py#L24-L33)

## HyenaDNA: Single-Nucleotide Resolution Encoding

HyenaDNA is a long-range genomic foundation model pretrained at single-nucleotide resolution; the Helical wrapper instantiates it via `HyenaDNAPreTrainedModel().from_pretrained`, downloads the `.weights.ckpt` checkpoint through the unified `Downloader`, and constructs a `CharacterTokenizer` over exactly five characters (`A, C, G, T, N`).

```python
from helical.models.hyena_dna import HyenaDNA, HyenaDNAConfig

hyena_config = HyenaDNAConfig(model_name="hyenadna-tiny-1k-seqlen-d256")
model = HyenaDNA(configurer=hyena_config)

sequence = 'ACTG' * int(1024 / 4)
tokenized_sequence = model.process_data(sequence)
embeddings = model.get_embeddings(tokenized_sequence)
```

Sources: [hyena_dna/model.py](/helical/models/hyena_dna/model.py#L18-L68), [hyena_dna/model.py](/helical/models/hyena_dna/model.py#L24-L36)

Two implementation details in `process_data` shape how you should size inputs. First, `max_length` is computed dynamically as the longest input plus 2 to account for special tokens appended at the beginning and end of every sequence. Second, the tokenizer pads on the **left** — a direct consequence of HyenaDNA's causal (autoregressive) attention, which requires real tokens to sit adjacent to the final position for correct last-token embeddings.

> [!TIP]
> HyenaDNA's causal architecture means left-padding is not cosmetic — it guarantees the final sequence position always holds real nucleotide content, so per-sequence embeddings remain valid regardless of batch padding.

Sources: [hyena_dna/model.py](/helical/models/hyena_dna/model.py#L81-L123), [hyena_dna/model.py](/helical/models/hyena_dna/model.py#L62-L68)

`get_embeddings` runs batches through a `DataLoader` with the config's `batch_size` under `torch.inference_mode()`, detaches each output to CPU NumPy, and vertically stacks the results — returning one fixed-width vector per input sequence (width 128 or 256 depending on the `d_model` of the selected checkpoint). The configuration exposes two checkpoints only: `hyenadna-tiny-1k-seqlen` (d_model=128) and `hyenadna-tiny-1k-seqlen-d256` (d_model=256), both capped at 1,024 nucleotides, plus tunables for dropout, fused MLP kernels, and the hyena layer's filter order and local order.

Sources: [hyena_dna/model.py](/helical/models/hyena_dna/model.py#L125-L154), [hyena_dna_config.py](/helical/models/hyena_dna/hyena_dna_config.py#L57-L133)

## Caduceus: Reverse-Complement-Aware Bidirectional Encoding

Caduceus differs from HyenaDNA at initialization in three verifiable ways: it **rejects CPU-only environments outright** (raising `RuntimeError` when CUDA is unavailable, because its underlying `mamba_ssm` dependency requires it), it loads a HuggingFace-style `safetensors` checkpoint through `CaduceusModel.from_pretrained` with a `CaduceusPretrainedConfig`, and it forces `device` to `"cuda"` inside the config dict itself.

Sources: [caduceus/model.py](/helical/models/caduceus/model.py#L53-L81), [caduceus_config.py](/helical/models/caduceus/caduceus_config.py#L38-L41)

Its distinguishing embedding feature is the **pooling strategy** — unlike HyenaDNA's fixed final hidden state, Caduceus collapses the full `(batch, sequence, hidden)` tensor into `(batch, hidden)` using a strategy selected at config time: `mean` (default), `max`, `last`, or `first`. This makes Caduceus the DNA model whose embedding semantics you control without touching model code.

```python
from helical.models.caduceus import Caduceus, CaduceusConfig

caduceus_config = CaduceusConfig(
    model_name="caduceus-ph-4L-seqlen-1k-d118", batch_size=5
)
caduceus = Caduceus(configurer=caduceus_config)

processed_data = caduceus.process_data(['ACTG' * int(1024/4)])
embeddings = caduceus.get_embeddings(processed_data)
```

Sources: [caduceus/model.py](/helical/models/caduceus/model.py#L94-L113), [caduceus/model.py](/helical/models/caduceus/model.py#L161-L199), [caduceus/model.py](/helical/models/caduceus/model.py#L28-L39)

The config exposes **six checkpoints** spanning two architectural axes: prefix `ph` vs. `ps` (pretrained with and without reverse-complement handling, respectively), and scale — four 1k-context variants (d_model 118 or 256, 4 layers) versus two 131k-context variants (d_model 256, 16 layers, `input_size` of `1024 * 128`). Sequence processing truncates to `input_size` and pads to one past the longest batch sequence, so the same `process_data` call serves both the 1k and 131k checkpoints.

| Config axis | Options |
|---|---|
| `model_name` | `caduceus-ph-4L-seqlen-1k-d118`, `caduceus-ph-4L-seqlen-1k-d256`, `caduceus-ph-16L-seqlen-131k-d256`, `caduceus-ps-4L-seqlen-1k-d118`, `caduceus-ps-4L-seqlen-1k-d256`, `caduceus-ps-16L-seqlen-131k-d256` |
| `pooling_strategy` | `mean` (default), `max`, `last`, `first` — validated at construction |
| `batch_size` / `nproc` | Defaults 5 / 1, applied across all model operations |

Sources: [caduceus_config.py](/helical/models/caduceus/caduceus_config.py#L12-L23), [caduceus_config.py](/helical/models/caduceus/caduceus_config.py#L48-L97)

## Evo 2: Frontier-Scale Embedding, Scoring, and Generation

Evo 2 is the outlier of the family: an autoregressive StripedHyena 2 model that extends the base contract with three capabilities instead of one. Its import block fails fast with an `ImportError` if the `vortex` runtime is missing — installation differs from the rest of the package and is documented in the model's README.

Sources: [evo_2/model.py](/helical/models/evo_2/model.py#L24-L33), [evo_2/model.py](/helical/models/evo_2/model.py#L36-L95)

**Embeddings via forward hooks.** Evo 2's `get_embeddings` departs from the family signature by accepting an `embedding_layer` argument and returning a dictionary — `{"embeddings": ..., "original_lengths": ...}` — rather than a flat array. Internally, `_forward` registers temporary `forward` hooks on named submodules (`self.model.get_submodule(name)`), captures each layer's output, and removes the hooks in a `finally` block. The default layer is checkpoint-specific (`blocks.31.mlp.l3` for the 7b models, `blocks.24.mlp.l3` for 1b-base), but **any** layer in `evo2_model.model.state_dict().keys()` is addressable, making Evo 2 the family's probing workhorse. Because padding is right-appended, `original_lengths` tells you exactly where each unpadded sequence ends — the docstring's example slices `embeddings[0][original_lengths[0]-1]` to recover per-sequence last-token vectors.

> [!TIP]
> Evo 2's hook-based extraction means layer choice is a runtime decision, not a code change — swap `embedding_layer` per call to compare intermediate representations without reloading the model.

Sources: [evo_2/model.py](/helical/models/evo_2/model.py#L125-L175), [evo_2/model.py](/helical/models/evo_2/model.py#L202-L258), [evo_2_config.py](/helical/models/evo_2/evo_2_config.py#L21-L85)

**Likelihood scoring.** `score_sequences` wraps the `scoring.py` module, which computes per-position log-likelihoods via `log_softmax` gathered against the input tokens, then reduces with `sum` (pseudo-log-likelihood) or `mean` (mean PLL). A `average_reverse_complement=True` flag switches to `score_sequences_rc`, averaging forward-strand and reverse-complement scores — the same strand-symmetry idea Caduceus bakes into its architecture, but applied post-hoc.

Sources: [evo_2/model.py](/helical/models/evo_2/model.py#L260-L304), [evo_2/scoring.py](/helical/models/evo_2/scoring.py#L37-L89)

**Sequence generation.** `generate` delegates to `vortex.model.generation.generate` with sampling controls (`n_tokens`, `temperature`, `top_k`, `top_p`, `batched`, `cached_generation`) and a `force_prompt_threshold` that triggers teacher forcing past a prompt-length threshold — with defaults calibrated assuming 1×H100 for `evo2_7b` and 2×H100 for `evo2_40b`-class memory budgets — to avoid OOM failures.

Sources: [evo_2/model.py](/helical/models/evo_2/model.py#L306-L367)

One validation nuance distinguishes Evo 2 from its siblings: it calls `get_valid_dna_sequence(sequences, enforce_characters=False)`, deliberately skipping the `A/C/T/G/N` charset check — the 512-token vocabulary tolerates ambiguity characters beyond the five enforced elsewhere. Checkpoint weights are fetched from HuggingFace (`arcinstitute/evo2_7b`, `evo2_7b_base`, `evo2_1b_base`), with a fallback path that downloads, then joins, split `.partN` checkpoint shards into a single file.

Sources: [evo_2/model.py](/helical/models/evo_2/model.py#L97-L123), [evo_2/model.py](/helical/models/evo_2/model.py#L369-L399), [evo_2_config.py](/helical/models/evo_2/evo_2_config.py#L144-L200)

## The Unified Data Flow

Despite divergent internals, every DNA model shares one processing spine. The diagram below traces a raw string from validation through tokenization to embedding — the points where each implementation branches are annotated.

```mermaid
flowchart TD
    A[Raw input<br/>list of str or DataFrame with Sequence column] --> B{get_valid_dna_sequence}
    B -- HyenaDNA / Caduceus --> C[Enforce charset A C T G N]
    B -- Evo 2 --> D[Skip charset enforcement]
    C --> E[Tokenize<br/>HyenaDNA: CharacterTokenizer, left-pad<br/>Caduceus: CaduceusTokenizer, input_size cap<br/>Evo 2: CharLevelTokenizer, right-pad in collate]
    D --> E
    E --> F[HuggingFace Dataset]
    F --> G[DataLoader with config batch_size]
    G --> H[Model forward under inference mode]
    H --> I{Output collapse}
    I -- HyenaDNA --> J[Final hidden state, one vector per sequence]
    I -- Caduceus --> K[Pool hidden states: mean / max / last / first]
    I -- Evo 2 --> L[Layer embeddings dict + original_lengths]
```

Sources: [hyena_dna/model.py](/helical/models/hyena_dna/model.py#L81-L154), [caduceus/model.py](/helical/models/caduceus/model.py#L115-L199), [evo_2/model.py](/helical/models/evo_2/model.py#L97-L175)

## Fine-Tuning Coverage: Two of Three

Fine-tuning is available for HyenaDNA and Caduceus through the same composition pattern: each `*FineTuningModel` multiply-inherits from `HelicalBaseFineTuningModel` (which owns the head, optimizer plumbing, and `save_model`/`load_model` checkpointing) and the corresponding foundation class. Construction mirrors the base models — pass the same config object plus a `fine_tuning_head` of `"classification"` or `"regression"` (or a custom `HelicalBaseFineTuningHead`) and an `output_size`. The head dimension is wired to the backbone automatically (`d_model` for HyenaDNA, `embedding_size` for Caduceus). Head mechanics and composition rules are covered in [Fine-Tuning Heads](11-fine-tuning-heads) and [Fine-Tuning Model Composition](12-fine-tuning-model-composition).

```python
from helical.models.hyena_dna import HyenaDNAFineTuningModel, HyenaDNAConfig

hyena_dna_fine_tune = HyenaDNAFineTuningModel(
    hyena_config=hyena_dna_config,
    fine_tuning_head="classification",
    output_size=3,
)
train_dataset = hyena_dna_fine_tune.process_data(input_sequences)
hyena_dna_fine_tune.train(train_dataset=train_dataset, train_labels=labels)
outputs = hyena_dna_fine_tune.get_outputs(train_dataset)
```

Sources: [hyena_dna/fine_tuning_model.py](/helical/models/hyena_dna/fine_tuning_model.py#L20-L82), [hyena_dna/fine_tuning_model.py](/helical/models/hyena_dna/fine_tuning_model.py#L26-L46), [caduceus/fine_tuning_model.py](/helical/models/caduceus/fine_tuning_model.py#L21-L72), [base_models.py](/helical/models/base_models.py#L220-L297)

The `train` methods share a common skeleton — AdamW optimizer (default lr `1e-4`), configurable loss function (default `CrossEntropyLoss`), optional HuggingFace `get_scheduler` learning-rate schedules, per-epoch validation loops, and a `shuffle` toggle — differing only in their forward passes. HyenaDNA mean-pools the backbone output over the sequence dimension before the head; Caduceus branches three ways: standard forward, **RCPS mode** (when `model.config.rcps` is set, the doubled hidden channels are split, and the second half is flipped along both sequence and channel dims to realign the reverse-complement stream), and **conjoin mode** (a 3D input carrying forward and RC strands is passed through the model twice and stacked along the channel axis). Evo 2 ships no fine-tuning model — at its scale, task adaptation is out of scope for the Helical wrapper.

Sources: [hyena_dna/fine_tuning_model.py](/helical/models/hyena_dna/fine_tuning_model.py#L84-L195), [caduceus/fine_tuning_model.py](/helical/models/caduceus/fine_tuning_model.py#L74-L118)

## Configuration Surface Summary

All three config classes follow the repository-wide convention described in [Model Configuration System](9-model-configuration-system): a Python object exposing a `.config` dict, with variant-specific constants resolved from an internal `model_map` and weight files declared for the download cache (see [Weight Downloading and Caching](10-weight-downloading-and-caching)).

| Config class | Key parameters | Defaults |
|---|---|---|
| `HyenaDNAConfig` | `model_name` (2 checkpoints), `batch_size=5`, `device="cpu"/"cuda"`, dropout/fused-kernel flags, `layer` dict (`filter_order=64`, `l_max=1026`) | `hyenadna-tiny-1k-seqlen`, CPU |
| `CaduceusConfig` | `model_name` (6 checkpoints), `batch_size=5`, `pooling_strategy`, `nproc=1` | `caduceus-ph-4L-seqlen-1k-d118`, mean pooling, device forced `cuda` |
| `Evo2Config` | `model_name` (`evo2-7b`, `evo2-7b-base`, `evo2-1b-base`), `batch_size=1` | `evo2-7b`, default embedding layer `blocks.31.mlp.l3` |

Sources: [hyena_dna_config.py](/helical/models/hyena_dna/hyena_dna_config.py#L57-L133), [caduceus_config.py](/helical/models/caduceus/caduceus_config.py#L10-L97), [evo_2_config.py](/helical/models/evo_2/evo_2_config.py#L4-L19)

## Choosing Among the DNA Models

Decision heuristics, grounded strictly in verified code behavior:

- **Need a lightweight encoder that runs anywhere, including CPU notebooks?** → HyenaDNA; it is the only DNA model whose device is user-selectable rather than forced.
- **Need strand-aware embeddings or control over pooling semantics without code changes?** → Caduceus; accept the mandatory CUDA requirement, and pick a 131k-context checkpoint if your regulatory regions exceed 1 kb.
- **Need likelihood scores, sequence generation, or layer-wise probing of a frontier-scale genome model?** → Evo 2; budget for multi-GPU-class hardware and the `vortex` dependency, and treat it as inference-only.
- **Need task heads (classification/regression) on DNA inputs?** → HyenaDNA or Caduceus fine-tuning models only; Evo 2 has no head composition path.

For how these models slot into the wider catalog alongside RNA and mRNA alternatives, consult [Model Catalog and Selection Guide](4-model-catalog-and-selection-guide). End-to-end runnable scripts for each model live in `examples/run_models/` (`run_hyena_dna.py`, `run_caduceus.py`, `run_evo2.py`), and runnable tutorial notebooks (`HyenaDNA-Fine-Tuning.ipynb`, `Evo-2.ipynb`) are catalogued in [Hands-On Tutorial Notebooks](5-hands-on-tutorial-notebooks). For applying a trained head to real genomic tasks, continue to [Downstream Task Applications](23-downstream-task-applications).
