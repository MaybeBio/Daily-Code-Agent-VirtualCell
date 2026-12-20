

Every model in nanomirrors is consumed through the same one-liner: `AutoModel.from_pretrained("scGPT_human")`. This page explains what actually happens behind that call — how checkpoint names are resolved to concrete classes, which Hugging Face Hub repositories and files are downloaded, how safetensors weights are deserialized, and where the design deliberately deviates from a true "pretrained" load (the `State` family). This page sits at the center of the Unified API Layer: it builds on the name→class resolution described in [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution), is invoked by the facades documented in [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer), and feeds into the per-model behavior covered in [scGPT Transformer From Scratch](10-scgpt-transformer-from-scratch) and [Geneformer Rank-Value Tokenization](11-geneformer-rank-value-tokenization).

Sources: [modeling_auto.py](/src/nanomirrors/auto/modeling_auto.py#L1-L22), [registry.py](/src/nanomirrors/auto/registry.py#L24-L30)

## The Two-Stage Loading Pipeline

Checkpoint loading is deliberately split into two stages. The first stage is **name resolution**: a facade method like `AutoModel.from_pretrained(model_name, **kwargs)` passes the raw checkpoint string to `resolve_class(model_name, component, task_name)`, which looks the name up in the `_CHECKPOINTS` registry, maps it to a model family, and dynamically imports the concrete class from the corresponding `modeling_<family>` module. The second stage is **actual loading**: the facade immediately calls the resolved class's own `from_pretrained`, which is where the Hub interaction happens. The facades therefore contain no loading logic at all — they are pure dispatchers — and each model family owns the details of its own checkpoint format.

```mermaid
flowchart TD
    A["AutoModel.from_pretrained('scGPT_human')"] --> B["resolve_class('scGPT_human', 'model')"]
    B --> C{"model_name in _CHECKPOINTS?"}
    C -- "no" --> D["ValueError: Unsupported checkpoint"]
    C -- "yes" --> E["_CHECKPOINTS → family 'scgpt'"]
    E --> F["import_module('.models.scgpt.modeling_scgpt')"]
    F --> G["scGPTModel.from_pretrained(model_name)"]
    G --> H["hf_hub_download(repo_id='paradoxdan/nano-scGPT')"]
    H --> I["load_file(path, device='cpu')"]
    I --> J["model.load_state_dict(state_dict, strict=False)"]
    J --> K["ready-to-use model"]
```

Sources: [modeling_auto.py](/src/nanomirrors/auto/modeling_auto.py#L5-L9), [registry.py](/src/nanomirrors/auto/registry.py#L72-L84), [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L211-L222)

The registry's checkpoint table is the single source of truth for which names are loadable. Four public checkpoint names currently exist, each pinned to one of three families (`scgpt`, `geneformer`, `state`). A name that is not in this table fails fast with a `ValueError` that lists all available options, so typos surface immediately at the API boundary rather than producing an obscure import error later.

Sources: [registry.py](/src/nanomirrors/auto/registry.py#L25-L30), [registry.py](/src/nanomirrors/auto/registry.py#L76-L80)

| Checkpoint name | Family | Task-agnostic model class | Perturbation-response class |
|---|---|---|---|
| `scGPT_human` | `scgpt` | `scGPTModel` | `scGPTForPerturbationResponsePrediction` |
| `Geneformer-V2-104M` | `geneformer` | `GeneformerModel` | `GeneformerForPerturbationResponsePrediction` |
| `Geneformer-V1-10M` | `geneformer` | `GeneformerModel` | `GeneformerForPerturbationResponsePrediction` |
| `State` | `state` | *(from-scratch init)* | `StateForPerturbationResponsePrediction` |

Sources: [registry.py](/src/nanomirrors/auto/registry.py#L18-L30), [registry.py](/src/nanomirrors/auto/registry.py#L36-L42)

## The `from_pretrained` Contract per Family

Although every loadable class exposes a classmethod with the same name, the implementations share a common skeleton with family-specific variations. The skeleton is: validate the model name → build a config → instantiate the model → download a safetensors file via `hf_hub_download` → deserialize on CPU → `load_state_dict(strict=False)`. The table below compares how each family fills in that skeleton.

| Aspect | scGPT | Geneformer | State |
|---|---|---|---|
| Hub repo | `paradoxdan/nano-scGPT` | `ctheodoris/Geneformer` | *(none — no download)* |
| Filename | `model.safetensors` | `{model_name}/model.safetensors` | *(none)* |
| Config source | `scGPTConfig()` defaults | `GeneformerConfig.from_pretrained(name.lower())` (local lookup table) | `StateConfig(input_dim=n_genes, output_dim=n_genes, pert_dim=5120)` |
| Weights target | whole model (`model.load_state_dict`) | `model.bert` sub-module only | *(none — prints "No pretrained weights are loaded")* |
| Device at load | CPU (`device="cpu"`) | CPU (`device="cpu"`) | n/a |
| strict mode | `strict=False` | `strict=False` | n/a |

Sources: [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L211-L222), [modeling_geneformer.py](/src/nanomirrors/models/geneformer/modeling_geneformer.py#L53-L65), [modeling_state.py](/src/nanomirrors/models/state/modeling_state.py#L208-L229)

### scGPT: single-file weight download

`scGPTModel.from_pretrained` accepts only the `"scGPT_human"` type (enforced by an assert), builds a default `scGPTConfig`, then downloads `model.safetensors` from the `paradoxdan/nano-scGPT` repository with `hf_hub_download`. The safetensors file is deserialized with `safetensors.torch.load_file` explicitly pinned to the CPU, and the resulting state dict is applied to the freshly constructed model with `strict=False`. safetensors is used rather than pickle-based `torch.save`/`torch.load`, which means the checkpoint cannot execute arbitrary code on deserialization — a meaningful security property for weights pulled from a third-party repo.

Sources: [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L211-L222), [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L6-L7)

### Geneformer: nested file inside an upstream repo

Geneformer loads from the original `ctheodoris/Geneformer` Hub repository rather than a nanomirrors-specific one, addressing the checkpoint as a subdirectory path: `filename=f"{model_name}/model.safetensors"`. This means the same code loads both `Geneformer-V2-104M` and `Geneformer-V1-10M` — the model name parameterizes the file path. Note that the **config is not downloaded**: `GeneformerConfig.from_pretrained(model_name.lower())` resolves architecture hyperparameters from a local dictionary of per-checkpoint settings (including a third, unused-here `geneformer-v2-316m` variant), and only the weight tensors come from the Hub. The state dict is loaded into `model.bert` — the Hugging Face `BertForMaskedLM` backbone — rather than the top-level model.

Sources: [modeling_geneformer.py](/src/nanomirrors/models/geneformer/modeling_geneformer.py#L53-L65), [configuration_geneformer.py](/src/nanomirrors/models/geneformer/configuration_geneformer.py#L30-L74)

> [!TIP]
> Both weight loads use `load_state_dict(strict=False)`. This is intentional: nanomirrors reimplements model architectures from scratch, so key sets between the reimplemented modules and the upstream checkpoints are not guaranteed to align perfectly. The trade-off is that a silently mismatched key yields a randomly-initialized tensor instead of an error — if you swap in a custom checkpoint, verify loading completeness rather than trusting the absence of exceptions.

## Task-Specific Wrappers: Base Weights + Random Heads

For perturbation response prediction, the task classes do not have their own checkpoints. Instead, their `from_pretrained(n_genes, model_name)` methods load the **base** encoder weights by delegating to the base class's `from_pretrained` (which performs the Hub download described above), attach the loaded base to the wrapper, and leave the task heads randomly initialized. scGPT attaches a randomly-initialized `AffineExprDecoder`; Geneformer attaches a randomly-initialized `delta_head` plus `output_head`; both print a parameter-count summary distinguishing loaded base parameters from freshly initialized head parameters. This pattern means the fine-tuning trainers (see [Perturbation Prediction Heads and Decoders](13-perturbation-prediction-heads-and-decoders)) always start from pretrained representations with new prediction heads.

Sources: [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L276-L287), [modeling_geneformer.py](/src/nanomirrors/models/geneformer/modeling_geneformer.py#L100-L111)

## The `State` Exception: A Registry Entry Without a Hub Download

`State` is registered in `_CHECKPOINTS` and resolvable to `StateForPerturbationResponsePrediction`, but its `from_pretrained` performs **no network access and no weight loading**. The docstring-level note in the code states explicitly that pretrained weights from the upstream SE (state embedding) model are not yet supported; instead, the method builds a `StateConfig` sized to the caller's gene count (`input_dim=n_genes, output_dim=n_genes, pert_dim=5120`), allows a few overrides (`use_multi_hot`, `cell_set_size`, `pert_dim`) via kwargs, and prints `"No pretrained weights are loaded"`. This is why the perturbation example can run end-to-end offline: `AutoTrainerForPerturbationResponsePrediction.from_model(model_name="State", n_genes=...)` resolves and instantiates the model purely from configuration. Treat `State` as a from-scratch training entry point, not a pretrained checkpoint.

Sources: [modeling_state.py](/src/nanomirrors/models/state/modeling_state.py#L208-L229), [example_perturbation_response_prediction.py](/example_perturbation_response_prediction.py#L11-L16)

> [!TIP]
> The uniform facade API hides a heterogeneous reality: two of the four registry entries download from the Hub, and one (`State`) is configuration-only. If you are writing infrastructure that assumes network availability (e.g., CI), gate on model name — only `scGPT_human` and `Geneformer-*` will touch the Hub.

## Hub Assets Beyond Model Weights

Checkpoint loading extends beyond weight tensors: input encoders also fetch assets from the Hub. The scGPT tokenizer downloads `vocab.json` from the `wanglab/scGPT-human` repository via `hf_hub_download`, then augments the vocabulary with any missing special tokens (`<cls>`, `<pad>`, `<eoc>`) by appending them at the end before constructing the `scGPTTokenizer`. The `AutoInputEncoder.from_pretrained(model_name, gene_names=...)` facade routes through this tokenizer download, which is why the cell-embedding example triggers two separate Hub fetches in total: one for weights (`AutoModel`) and one for vocabulary (`AutoInputEncoder`). The Geneformer encoder similarly imports `hf_hub_download` for its tokenizer assets (gene-to-token, gene-median, and Ensembl mapping dictionaries), consistent with its rank-value tokenization scheme described in [Geneformer Rank-Value Tokenization](11-geneformer-rank-value-tokenization).

Sources: [input_encoding_scgpt.py](/src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L141-L157), [input_encoding_scgpt.py](/src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L191-L193), [input_encoding_geneformer.py](/src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L4-L7)

## Caching and the Trainer's Role in Loading

All Hub access funnels through `hf_hub_download`, so the standard huggingface_hub behavior applies: files are fetched once and served from the local Hub cache on subsequent calls, making repeated `from_pretrained` invocations effectively local operations. On the trainer side, `AutoTrainerForPerturbationResponsePrediction.from_model` is the composition point: it resolves the trainer config locally (no Hub access), resolves the task model class, and invokes that class's `from_pretrained(n_genes=n_genes, model_name=model_name, ...)` — which, for scGPT/Geneformer, triggers the base-weights download plus random-head initialization described earlier, and for `State`, the from-scratch path. The trainer facade then moves the model to the requested device **after** loading, keeping device placement orthogonal to checkpoint deserialization.

Sources: [training_auto.py](/src/nanomirrors/auto/training_auto.py#L17-L50), [modeling_auto.py](/src/nanomirrors/auto/modeling_auto.py#L12-L18)

## Putting It Together: Minimal Usage

The public surface for checkpoint loading is exported from `nanomirrors.auto` and consists of `AutoModel`, `AutoModelForPerturbationResponsePrediction`, `AutoInputEncoder` (+ task variant), `AutoTrainerForPerturbationResponsePrediction`, and `list_models()`. The canonical cell-embedding flow downloads weights and vocab in two facade calls, and the canonical perturbation flow collapses everything into a single trainer call:

```python
# Cell embedding (Hub: weights + vocab)
model = AutoModel.from_pretrained("scGPT_human")
encoder = AutoInputEncoder.from_pretrained("scGPT_human", gene_names=genes)

# Perturbation response (Hub: base weights only for scGPT/Geneformer; none for State)
trainer = AutoTrainerForPerturbationResponsePrediction.from_model(
    model_name="State", n_genes=data.shape[1], device=device
)
```

Sources: [auto/__init__.py](/src/nanomirrors/auto/__init__.py#L1-L14), [example.py](/example.py#L8-L13), [example_perturbation_response_prediction.py](/example_perturbation_response_prediction.py#L12-L18)

## Summary of Hub Touchpoints

| Asset | Hub repository | File | Triggered by |
|---|---|---|---|
| scGPT weights | `paradoxdan/nano-scGPT` | `model.safetensors` | `AutoModel.from_pretrained("scGPT_human")` |
| Geneformer weights | `ctheodoris/Geneformer` | `{name}/model.safetensors` | `AutoModel.from_pretrained("Geneformer-V1-10M"/"Geneformer-V2-104M")` |
| scGPT vocabulary | `wanglab/scGPT-human` | `vocab.json` | `AutoInputEncoder.from_pretrained("scGPT_human", ...)` |
| State weights | — | — | none (from-scratch initialization) |

Sources: [modeling_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L218), [modeling_geneformer.py](/src/nanomirrors/models/geneformer/modeling_geneformer.py#L60-L61), [input_encoding_scgpt.py](/src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L145), [modeling_state.py](/src/nanomirrors/models/state/modeling_state.py#L208-L229)

## Where to Go Next

To understand how checkpoint names were mapped to classes before the download ever happens, read [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution). For a guided walkthrough of using the loaded models for cell embeddings, continue to [Cell Embedding Workflow](3-cell-embedding-workflow); for the full training path that consumes these checkpoints, see [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow) and [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping). To add a new checkpoint of your own to this pipeline, the registration steps are covered in [Extending with New Models](21-extending-with-new-models).
