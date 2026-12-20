

This page is the contributor's recipe for integrating a new foundation model into Helical. It covers the full path: creating the model package, implementing the configuration and download contract, satisfying the `process_data`/`get_embeddings` interface, composing a fine-tuning variant, and delivering the tests, examples, and documentation that make a model a first-class citizen of the framework. Every convention shown here is reverse-engineered from existing implementations — primarily `Geneformer` (RNA) and `HyenaDNA` (DNA) — which serve as the canonical references for RNA and sequence models respectively.

For the conceptual background behind the contracts referenced below, read [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy), [Model Configuration System](9-model-configuration-system), and [Weight Downloading and Caching](10-weight-downloading-and-caching) first; this page focuses on the concrete integration steps.

Sources: [base_models.py](helical/models/base_models.py#L22-L55), [model.py](helical/models/geneformer/model.py#L19-L79), [model.py](helical/models/hyena_dna/model.py#L18-L51)

## The Contract: What Every Helical Model Must Implement

The framework's integration surface is deliberately minimal and expressed twice: once structurally via a runtime-checkable protocol, once via an abstract base class. `BaseModelProtocol` declares exactly two methods — `process_data(x: AnnData) -> Dataset` and `get_embeddings(dataset: Dataset) -> ndarray` — while `HelicalBaseFoundationModel(ABC, Logger)` enforces the same two methods as abstract members and anchors the logging infrastructure. Your model class must subclass one of the two domain base classes derived from it: `HelicalRNAModel` (which contributes `ensure_rna_data_validity` and `get_valid_rna_sequence`) or `HelicalDNAModel` (which contributes `get_valid_dna_sequence`).

```mermaid
classDiagram
    class BaseModelProtocol["BaseModelProtocol (Protocol)"] {
        <<runtime_checkable>>
        +process_data(x: AnnData) Dataset
        +get_embeddings(dataset: Dataset) ndarray
    }
    class HelicalBaseFoundationModel {
        <<abstract>>
        +process_data()*
        +get_embeddings()*
    }
    class HelicalRNAModel {
        +ensure_rna_data_validity(adata, gene_names, use_raw_counts)
        +get_valid_rna_sequence(sequences)
    }
    class HelicalDNAModel {
        +get_valid_dna_sequence(sequences, enforce_characters)
    }
    class HelicalBaseFineTuningModel {
        <<abstract, nn.Module>>
        +forward()*
        +train()*
        +get_outputs()*
        +save_model(path)
        +load_model(path)
    }
    class YourModel["YourModel (e.g. Geneformer)"] {
        +__init__(configurer)
        +process_data(...) Dataset
        +get_embeddings(...) ndarray
    }
    class YourFineTuningModel {
        +_forward(...)
        +train(...)
        +get_outputs(...)
    }
    HelicalBaseFoundationModel <|.. BaseModelProtocol
    HelicalRNAModel --|> HelicalBaseFoundationModel
    HelicalDNAModel --|> HelicalBaseFoundationModel
    YourModel --|> HelicalRNAModel
    YourFineTuningModel --|> HelicalBaseFineTuningModel
    YourFineTuningModel --|> YourModel
```

| Base class | Role | What you inherit | What you must implement |
|---|---|---|---|
| `HelicalBaseFoundationModel` | Abstract root for all foundation models | Logger wiring | `process_data`, `get_embeddings` |
| `HelicalRNAModel` | RNA-domain base | AnnData validity checks (gene column presence, integer counts) | Same two abstract methods |
| `HelicalDNAModel` | DNA-domain base | Nucleotide alphabet validation | Same two abstract methods |
| `HelicalBaseFineTuningModel` | Fine-tuning contract (torch `nn.Module`) | Head construction from `"classification"`/`"regression"` strings, `save_model`/`load_model` with checkpoint-format fallbacks | `forward`, `train`, `get_outputs` |
| `HelicalBaseFineTuningHead` | Task-head contract | — | `forward`, `set_dim_size` |

Task-specific models (e.g. classifiers not built on a foundation backbone) have a separate contract, `BaseTaskModel`, requiring `compile`, `train`, `predict`, `save`, and `load`.

Sources: [base_models.py](helical/models/base_models.py#L22-L55), [base_models.py](helical/models/base_models.py#L58-L101), [base_models.py](helical/models/base_models.py#L146-L187), [base_models.py](helical/models/base_models.py#L190-L217), [base_models.py](helical/models/base_models.py#L220-L281), [base_models.py](helical/models/base_models.py#L283-L345)

## Package Layout Convention

Every model lives in its own subdirectory under `helical/models/<model_name>/` with a fixed internal layout. The public surface of your model is defined by the package's `__init__.py`, which must export the model class, its config class, and the fine-tuning model class — users import via the submodule path (`from helical.models.geneformer import Geneformer`); the top-level `helical` package does not re-export models.

```
helical/models/<model_name>/
├── __init__.py            # exports: Model, ModelConfig, ModelFineTuningModel
├── model.py               # foundation model class (process_data, get_embeddings)
├── <model_name>_config.py # configuration class
├── fine_tuning_model.py   # fine-tuning composition
└── (optional) model-specific helpers: tokenizers, vendored architectures, utils
```

Two real examples confirm the pattern: Geneformer ships `model.py`, `geneformer_config.py`, `fine_tuning_model.py`, plus `geneformer_tokenizer.py`/`geneformer_utils.py`; HyenaDNA ships the same core trio plus vendored architecture files (`pretrained_model.py`, `standalone_hyenadna.py`). The `__init__.py` of Geneformer is exactly three import lines re-exporting the trio.

Sources: [__init__.py](helical/models/geneformer/__init__.py#L1-L4), [model.py](helical/models/geneformer/model.py#L1-L16), [model.py](helical/models/hyena_dna/model.py#L1-L16), [__init__.py](helical/__init__.py#L1-L19)

## End-to-End Integration Flow

The complete workflow has seven ordered steps. Steps 1–2 establish the artifact contract (which files live where), steps 3–5 implement the code, and steps 6–7 deliver the supporting infrastructure that CI and documentation expect.

```mermaid
flowchart TD
    A["1. Create package helical/models/<name>/"] --> B["2. Write config: model_map + list_of_files_to_download + files_config"]
    B --> C["3. Host weights at matching S3 keys (bucket helicalpackage)"]
    C --> D["4. Implement model.py: subclass HelicalRNAModel or HelicalDNAModel"]
    D --> E["5. Implement fine_tuning_model.py: subclass HelicalBaseFineTuningModel + your model"]
    E --> F["6. Export classes in __init__.py"]
    F --> G["7a. Tests: ci/tests/test_<name>/ + artifacts in ci/download_all.py"]
    G --> H["7b. Examples: run_<name>.py, fine_tune_<name>.py, configs/<name>_config"]
    H --> I["7c. Docs: docs/models/, docs/configs/, docs/model_cards/"]
    I --> J["Open PR against main branch"]
```

Sources: [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L57-L84), [model.py](helical/models/geneformer/model.py#L81-L106), [download_all.py](ci/download_all.py#L57-L148), [run_geneformer.py](examples/run_models/run_geneformer.py#L9-L36)

## Step 1 — Write the Configuration Class

The config class is a plain Python class (no framework base class) whose constructor validates user input and produces three artifacts the model class will consume: `config` (runtime hyperparameters), `files_config` (a dict mapping logical names to resolved cache `Path` objects), and `list_of_files_to_download` (the S3 keys for every required artifact). Study Geneformer's implementation: a `model_map` dict keyed by the `model_name` Literal encodes per-checkpoint parameters (`input_size`, `embsize`, `model_version`), unknown names raise `ValueError` immediately, and incompatible option combinations (e.g. `emb_mode="cls"` on a v1 checkpoint) are rejected at construction time — fail-fast validation belongs here, not in the model.

```python
class YourModelConfig:
    def __init__(self, model_name: Literal["your-model-v1"] = "your-model-v1",
                 batch_size: int = 24, device: str = "cpu", ...):
        self.model_map = {"your-model-v1": {"input_size": ..., "embsize": ...}}
        if model_name not in self.model_map:
            raise ValueError(f"Model name {model_name} not found ...")
        self.list_of_files_to_download = [f"your_model/{model_name}/config.json",
                                          f"your_model/{model_name}/model.safetensors"]
        self.model_dir = Path(CACHE_DIR_HELICAL, "your_model")
        self.files_config = {"model_files_dir": Path(CACHE_DIR_HELICAL, "your_model", model_name)}
```

| Artifact | Consumed by | Purpose |
|---|---|---|
| `config` | `model.py`, `fine_tuning_model.py` | Runtime hyperparameters (batch size, device, embedding mode/layer) |
| `files_config` | `model.py` | Resolved `Path`s under `CACHE_DIR_HELICAL` for `from_pretrained` and auxiliary files |
| `list_of_files_to_download` | Downloader loop in the model constructor | S3 keys of weights, tokenizers, vocabularies, configs |

Sources: [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L57-L84), [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L104-L169), [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L171-L200), [paths.py](helical/constants/paths.py#L4-L9)

## Step 2 — Host Weights and Wire the Downloader

Helical does not bundle weights; every artifact is fetched at first model construction from the S3 bucket `helicalpackage` (region `eu-west-2`), keyed by exactly the strings in `list_of_files_to_download`, and mirrored under `CACHE_DIR_HELICAL` (`~/.cache/helical/models` by default, overridable via the `CACHE_DIR_HELICAL_PREFIX` environment variable). `Downloader.download_via_name` validates a cached file against the remote object's `Content-Length` and ETag (MD5 for single-part uploads) before trusting it, re-downloads corrupted files, and writes downloads atomically via a `.part` file followed by a move — so your S3 keys must be stable and complete, because both end users and CI resolve them the same way.

> [!TIP]
> Every string in `list_of_files_to_download` is simultaneously a remote S3 key and a local cache path relative to `CACHE_DIR_HELICAL`. Naming is therefore a hard contract: `geneformer/{version}/{model_name}/model.safetensors` is both where the artifact must be uploaded and where users will find it cached. Any mismatch surfaces as a failed download during model construction, not at upload time.

For artifacts hosted outside the helical S3 bucket, use `download_via_link(output, link)` with an explicit URL — the CI fixture loader uses this for HuggingFace and CELLxGENE datasets.

Sources: [downloader.py](helical/utils/downloader.py#L92-L129), [downloader.py](helical/utils/downloader.py#L138-L176), [downloader.py](helical/utils/downloader.py#L43-L90), [download_all.py](ci/download_all.py#L132-L142)

## Step 3 — Implement the Foundation Model Class

The model class follows a strict constructor sequence, verifiable in both reference implementations: (1) call `super().__init__()` to wire logging, (2) store `configurer`, `config`, `files_config`, and `device`, (3) loop over `list_of_files_to_download` calling `Downloader().download_via_name(file)`, (4) instantiate the underlying architecture (HuggingFace `from_pretrained` for Geneformer's `BertForMaskedLM`, a vendored pretrained class for HyenaDNA), and (5) call `.eval()` and move to `self.device`. For transformer-based models, obtain the attention implementation and dtype via `select_attn_backend(device, output_attentions=...)` from `helical.utils.attn_backend` rather than hard-coding backend strings.

```python
class YourModel(HelicalRNAModel):  # or HelicalDNAModel
    default_configurer = YourModelConfig()

    def __init__(self, configurer: YourModelConfig = default_configurer) -> None:
        super().__init__()
        self.configurer = configurer
        self.config = configurer.config
        self.files_config = configurer.files_config
        self.device = self.config["device"]
        downloader = Downloader()
        for file in self.configurer.list_of_files_to_download:
            downloader.download_via_name(file)
        self.model = ...  # load architecture from self.files_config["model_files_dir"]
        self.model.eval()
        self.model.to(self.device)
```

`process_data` for an RNA model must: validate the AnnData via `self.ensure_rna_data_validity(adata, gene_names, use_raw_counts)`, normalize gene identifiers (Geneformer calls `ensure_ensembl_ids` when the input column is not already Ensembl-keyed, then `require_vocabulary_overlap` to catch silent zero-token failures), tokenize, and return a HuggingFace `Dataset`. DNA models instead accept `list[str] | DataFrame`, validate via `self.get_valid_dna_sequence(sequences)`, and tokenize the character sequences. `get_embeddings` consumes the processed `Dataset`, runs batched inference, and returns a NumPy array. Docstrings in this codebase follow a strict format — an `Example` block with a fenced code snippet, then `Parameters`/`Returns` sections — because these docstrings feed the rendered documentation.

Sources: [model.py](helical/models/geneformer/model.py#L79-L146), [model.py](helical/models/geneformer/model.py#L148-L211), [model.py](helical/models/geneformer/model.py#L213-L267), [model.py](helical/models/hyena_dna/model.py#L51-L119)

## Step 4 — Compose the Fine-Tuning Model

The fine-tuning class is a diamond: it inherits both `HelicalBaseFineTuningModel` and your foundation model, and because both define `__init__`, you must call each parent explicitly in the right order — head initialization first, backbone second. After both parents initialize, call `self.fine_tuning_head.set_dim_size(...)` with your embedding size; the stock heads deliberately defer creating their `torch.nn.Linear` until `set_dim_size` is invoked, so skipping this call yields a head with no projection layer.

```python
class YourModelFineTuningModel(HelicalBaseFineTuningModel, YourModel):
    def __init__(self, your_model_config, fine_tuning_head, output_size=None):
        HelicalBaseFineTuningModel.__init__(self, fine_tuning_head, output_size)
        YourModel.__init__(self, your_model_config)
        self.fine_tuning_head.set_dim_size(self.config["embsize"])
```

You must implement `forward`/`_forward` (backbone → pooling → head), `train` (Geneformer's signature is representative: `train_dataset`, `optimizer`, `optimizer_params`, `loss_function`, `label`, `epochs`, `freeze_layers`, `validation_dataset`, `lr_scheduler_params`, `silent`), and `get_outputs`. Persistence needs no extra work: `save_model`/`load_model` inherited from `HelicalBaseFineTuningModel` serialize the combined state dict — keys namespaced under both `model.*` and `fine_tuning_head.*` — and `load_model` transparently handles current, backbone-only, and legacy-pickle checkpoint formats.

| Method | Source of contract | Notes for implementers |
|---|---|---|
| `__init__` | Both parents, explicitly | Head init before backbone init; then `set_dim_size` |
| `_forward` / `forward` | Abstract on `HelicalBaseFineTuningModel` | Must route embeddings through `self.fine_tuning_head` |
| `train` | Abstract; signature modeled on Geneformer | Support `freeze_layers` and optional validation dataset |
| `get_outputs` | Abstract | Return raw logits on a processed dataset |
| `save_model` / `load_model` | Inherited free | State-dict based, backward-compatible loading |

Sources: [fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L26-L107), [fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L109-L166), [base_models.py](helical/models/base_models.py#L234-L281), [base_models.py](helical/models/base_models.py#L283-L345), [fine_tuning_heads.py](helical/models/fine_tune/fine_tuning_heads.py#L6-L70)

## Step 5 — Add Tests Under ci/tests

CI expects a per-model test package at `ci/tests/test_<model>/` containing `__init__.py` plus test modules such as `test_<model>_model.py`, `test_<model>_tokenizer.py`, and `test_fine_tuning.py`. The Geneformer suite demonstrates the conventions: module-level instantiation of the real model (config with `batch_size=1`) against a fixture dataset (`./yolksac_human.h5ad`), pytest fixtures for mock AnnData and mocked model outputs, parametrization over multiple checkpoint names, and explicit error-path tests using `pytest.raises` for invalid model names, missing gene columns, and identifiers with no vocabulary overlap. Test data artifacts are fetched by `ci/download_all.py`, which must be extended with `downloader.download_via_name(...)` calls for your model's files — this is what allows the CI runner to pre-populate the cache.

Sources: [test_geneformer_model.py](ci/tests/test_geneformer/test_geneformer_model.py#L13-L104), [download_all.py](ci/download_all.py#L8-L54)

## Step 6 — Examples, Configs, and Documentation

Three example surfaces are expected for parity with existing models: `examples/run_models/run_<model>.py` (a hydra entry point decorated with `@hydra.main(config_path="configs", config_name="<model>_config")` that builds `Config(**cfg)`, instantiates the model, and runs `process_data` → `get_embeddings`), an accompanying YAML in `examples/run_models/configs/`, and `examples/fine_tune_models/fine_tune_<model>.py`. Documentation follows the same per-model decomposition: `docs/models/<model>.md` (usage), `docs/configs/<model>_config.md` (configuration reference), and `docs/model_cards/<model>.md` (a card following the existing `template.md`). Model docstrings are themselves documentation — the `Example` block in each class docstring is the canonical usage snippet.

Sources: [run_geneformer.py](examples/run_models/run_geneformer.py#L9-L36), [model.py](helical/models/geneformer/model.py#L40-L64), [fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L31-L76)

## Troubleshooting: Failure Modes at Each Integration Stage

| Symptom | Stage | Root cause | Verified fix pattern |
|---|---|---|---|
| `ValueError: Data must have the provided key '<gene_names>' ...` | `process_data` | AnnData missing the gene-name column | Call `ensure_rna_data_validity` first; it raises `KeyError` with this message |
| `ValueError: The data in X must be integers` | `process_data` | Normalized counts passed with `use_raw_counts=True` | Document the raw-counts requirement, or validate before tokenization |
| Tokenized dataset silently empty / zero-overlap error | `process_data` | Gene IDs absent from the model vocabulary (e.g. wrong species) | Mirror Geneformer: `require_vocabulary_overlap` on the ID column |
| `ValueError: Model name ... not found in available models` | Config construction | `model_name` not in `model_map` | Fail fast in the config constructor, as Geneformer does |
| Head forward crashes with missing `linear` attribute | Fine-tuning init | `set_dim_size` never called | Call `set_dim_size(config["embsize"])` after both parent `__init__`s |
| Checkpoint loads but head weights ignored | `load_model` | Backbone-only legacy state dict | Expected: inherited loader falls back and leaves head at init weights |
| `ValueError` on `output_attentions=True` at inference | `get_embeddings` | Model loaded with a non-eager attention backend | Require `output_attentions=True` at config construction; pass through `select_attn_backend` |
| Download hangs or serves stale file | Constructor | S3 unreachable / ETag mismatch | Inherited behavior: falls back to cache with a warning, or deletes and re-downloads |

Sources: [base_models.py](helical/models/base_models.py#L58-L101), [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L161-L169), [fine_tuning_heads.py](helical/models/fine_tune/fine_tuning_heads.py#L62-L70), [model.py](helical/models/geneformer/model.py#L244-L248), [downloader.py](helical/utils/downloader.py#L104-L129)

## Submitting Your Model

The delivery checklist before opening a pull request: model package with the four-file layout; config class with validated `model_map`, `files_config`, and `list_of_files_to_download`; artifacts uploaded to the `helicalpackage` bucket at the exact keys referenced; foundation model class passing the protocol; fine-tuning variant (where applicable); `ci/tests/test_<model>/` suite; `ci/download_all.py` entries; examples and docs. Process requirements from `CONTRIBUTING.md`: ensure the code builds and passes existing tests, link related issues, and — critically — open the PR against the `main` branch; GitHub defaults to `release` as the base, which must be manually switched since `release` is maintained by the team. For substantial design decisions (e.g. a new base-class capability), open an issue first to align with the maintainers before implementing.

> [!TIP]
> The single highest-leverage reference for any new model is `helical/models/geneformer/`: it exercises every hook in the framework — gene-ID mapping, vocabulary validation, attention-backend selection, tokenizer infrastructure, parametrized checkpoints, and the full fine-tuning diamond. Diff your implementation against it stage by stage before submitting.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L15-L21), [CONTRIBUTING.md](CONTRIBUTING.md#L27-L31)

## Where to Go Next

Deepen each stage with the dedicated pages in this catalog: the class contracts in [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy), the `AnnData` → `Dataset` → embeddings conventions in [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings), config design in [Model Configuration System](9-model-configuration-system), the S3/cache mechanics in [Weight Downloading and Caching](10-weight-downloading-and-caching), head design in [Fine-Tuning Heads](11-fine-tuning-heads) and [Fine-Tuning Model Composition](12-fine-tuning-model-composition), checkpoint persistence in [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading), backend selection in [Attention Backends and GPU Acceleration](20-attention-backends-and-gpu-acceleration), identifier normalization in [Gene ID Mapping and Validation](19-gene-id-mapping-and-validation), and the test expectations in [Testing and CI Practices](22-testing-and-ci-practices).