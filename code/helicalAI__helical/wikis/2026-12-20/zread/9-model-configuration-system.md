

Every model in Helical is paired with a dedicated configuration class — a `GeneformerConfig`, a `scGPTConfig`, a `TahoeConfig` — that acts as the single declaration point for model variant selection, inference behavior, hardware targeting, and artifact acquisition. This page explains the architecture of that configuration system: the shared structural pattern all config classes follow, how static model catalogs are resolved into derived values, how configuration feeds weight downloading and device placement, and the validation contract enforced before any model is instantiated. The design goal is simple to state: **a config object is fully self-contained the moment it is constructed** — nothing is deferred, nothing is mutated later, and the consuming model can act on it without re-validation.

## The Configurer Pattern

Helical uses what we call the **Configurer pattern**: each model class receives a configurer object in its constructor and never accepts raw hyperparameters directly. The model unwraps the configurer's internal `config` dict, resolves the declared file list through the `Downloader`, and places the model on the configured device. This one-way flow — user → config → model — is the backbone of the entire catalog.

```mermaid
flowchart LR
    U["User code<br/>GeneformerConfig(device='cuda')"] --> C["Config construction<br/>validate + resolve"]
    C --> MM["model_map lookup<br/>architecture constants"]
    MM --> DR["Derived attributes<br/>list_of_files_to_download<br/>files_config · config dict"]
    DR --> M["Model __init__<br/>unwraps configurer.config"]
    M --> DL["Downloader<br/>fetch missing artifacts"]
    DL --> PT["from_pretrained<br/>local files_config paths"]
    PT --> DV["Device placement<br/>model.to(device)"]
```

The config classes are deliberately plain Python classes — not dataclasses and not pydantic models. This keeps the constructor signature identical to a kwargs dict, which is what enables the YAML/kwargs materialization pattern covered later. The only formal contract shared across all models is defined at the model level, not the config level: `BaseModelProtocol` requires `process_data` and `get_embeddings`, and `HelicalBaseFoundationModel` provides logging setup to every subclass [base_models.py](helical/models/base_models.py#L22-L55).

The contract between a config and its model is implicit but consistent. Every model's constructor takes a single `configurer` parameter, and the model reads exactly three surfaces from it: the `config` dict of runtime parameters, the `files_config` dict of resolved local paths, and the `list_of_files_to_download` of remote artifact paths. Geneformer's constructor is the canonical example — it stores the configurer, unwraps all three surfaces, triggers downloads, selects an attention backend from `device` and `output_attentions`, and loads pretrained weights from `files_config["model_files_dir"]` [model.py](helical/models/geneformer/model.py#L79-L106).

> [!TIP]
> The configurer is stored as `self.configurer` *in addition to* its unpacked contents (`self.config`, `self.files_config`). Keep this in mind when writing custom models: the original object remains the source of truth for the download list, which is never copied into the model itself.

## Anatomy of a Config Class

Every config class follows the same four-stage construction lifecycle: **typed parameters with defaults → static catalog lookup → validation → derived attribute computation**. Walking through `GeneformerConfig` shows each stage.

**Stage 1 — Typed constructor parameters.** The signature exposes only knobs a user should ever touch, with `Literal` types constraining model names and embedding modes, and safe defaults for everything else [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L57-L84). The docstring on each class mirrors the signature one-to-one — the constructor *is* the configuration API.

**Stage 2 — Static catalog resolution via `model_map`.** Architecture constants that a user must never override (context size, embedding dimension, model version) live in a private `model_map` dict keyed by model name. The user selects a *variant*; the config resolves its *numbers*. Geneformer's map spans three model generations and twelve variants [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L104-L159).

**Stage 3 — Validation at construction time.** Invalid model names raise `ValueError` immediately, listing the available keys [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L161-L164). Crucially, **cross-parameter invariants** are also checked here — v1 Geneformer models cannot be combined with `emb_mode="cls"`, and this impossibility is rejected before any model exists [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L166-L169).

**Stage 4 — Derived attribute computation.** The config computes three artifacts from the resolved variant: the download list, the files config, and the runtime config dict [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L171-L224). This is where configuration becomes actionable — covered in detail in the next section.

The same skeleton repeats across the catalog with model-specific flavor: `HyenaDNAConfig` validates its model names against a two-entry map of width variants [hyena_dna_config.py](helical/models/hyena_dna/hyena_dna_config.py#L90-L106), and `CaduceusConfig` additionally validates `pooling_strategy` against an explicit allowlist before anything else runs [caduceus_config.py](helical/models/caduceus/caduceus_config.py#L43-L78).

## Derived Configuration and Download Orchestration

The most consequential work a config class performs is translating a symbolic model name into **concrete filesystem paths and remote artifact URLs**. This is the bridge between configuration and the weight acquisition pipeline.

Every config declares a `list_of_files_to_download` — repo-relative paths for every artifact the variant needs. For Geneformer, this includes token dictionaries and ensembl mappings per model generation, plus variant-specific weights (`.safetensors` for newer generations, `pytorch_model.bin` for v1) — the file list itself is conditional on the resolved model version [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L171-L190). UCE takes this furthest: the species parameter alters the download list, because each species ships its own precomputed ESM2 gene-embedding table [uce_config.py](helical/models/uce/uce_config.py#L114-L120).

All local paths are anchored to a single cache root, `CACHE_DIR_HELICAL`, which resolves to `~/.cache/helical/models` or, when set, `$CACHE_DIR_HELICAL_PREFIX/.cache/helical/models` [paths.py](helical/constants/paths.py#L1-L9). The config resolves the exact per-variant directory structure up front into `files_config` — for Geneformer: the model files dir plus the three dictionary paths, all computed from cache root + generation + variant name [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L194-L210).

At model construction, the model iterates the declared list and calls `download_via_name` for each artifact; the `Downloader` is **idempotent** — existing files are skipped — and writes partial downloads under a randomized `.part` suffix moved into place only when complete, so concurrent processes can never observe a half-written file [model.py](helical/models/geneformer/model.py#L88-L90), [downloader.py](helical/utils/downloader.py#L43-L48).

> [!TIP]
> The runtime `config` dict may also contain constants that are *not* constructor parameters — scGPT pins `MAX_LENGTH: 1200` inside its dict alongside user-supplied values, making the config dict a mix of user knobs and frozen invariants [scgpt_config.py](helical/models/scgpt/scgpt_config.py#L80-L99). Read the config class source before assuming every dict key is settable.

## Configuration Styles Across the Catalog

The Configurer pattern is uniform, but config classes diverge in *how they acquire weights* and *how architecture is expressed*. Three styles exist:

| Style | Representative | Weight source | Architecture constants | Distinctive trait |
|---|---|---|---|---|
| **S3-mirror plain config** | `GeneformerConfig`, `scGPTConfig`, `UCEConfig`, `HyenaDNAConfig`, `CaduceusConfig` | `list_of_files_to_download` → `Downloader` | `model_map` in config class | Full self-contained path resolution |
| **HF Hub-backed config** | `TahoeConfig` | `hf_repo_id` parameter → HuggingFace Hub | `model_map` in config class | Model size ladder (`70m`/`1b`/`3b`) with attention-impl knob |
| **Dual-layer config** | `CaduceusConfig` + `CaduceusPretrainedConfig` | Outer config → `Downloader` | Outer `model_map` + inner `PretrainedConfig` | Separates *user config* from *model architecture config* |

The dual-layer style deserves explanation. Caduceus keeps two configs: the outer `CaduceusConfig` is the user-facing configurer (model name, batch size, pooling strategy) [caduceus_config.py](helical/models/caduceus/caduceus_config.py#L10-L97), while `CaduceusPretrainedConfig` extends `transformers.PretrainedConfig` and expresses the actual architecture — `d_model`, bidirectionality strategy, RCPS, complement maps — used to initialize the pretrained model from its `config.json` [pretrained_config.py](helical/models/caduceus/pretrained_config.py#L11-L60). The inner config is *deserialized from disk* rather than constructed by users; the outer config only decides *which* serialized inner config to fetch. This mirrors how the HuggingFace ecosystem separates runtime options from serialized model metadata.

Tahoe represents the newest style: rather than mirroring artifacts to a cache, it passes `hf_repo_id="tahoebio/Tahoe-x1"` through and lets the model load directly from the Hub, while still maintaining a `model_map` for parameter counts and a `Literal["flash", "torch"]` attention knob [tahoe_config.py](helical/models/tahoe/tahoe_config.py#L51-L98).

## Defaults Strategy and Compatibility Migration

Two design policies govern defaults. First, **defaults replicate the original publication settings** — scGPT states this explicitly in its docstring: the configuration contains all the default parameters used in the original scGPT repository [scgpt_config.py](helical/models/scgpt/scgpt_config.py#L48-L52). A default-constructed config reproduces the reference behavior of the source model.

Second, **renames are migrated, never broken.** Geneformer's catalog was renamed to better reflect model size, and old names are transparently remapped through a deprecation table with a logged warning directing users to the new name [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L86-L101). Configuration code carries forward-compatibility responsibility: upgrading a model catalog must not break existing user code.

Device defaults deserve special attention. Most configs default to `device="cpu"`, but `CaduceusConfig` hardcodes `"device": "cuda"` in its config dict — non-negotiable, because the underlying `mamba_ssm` package requires CUDA [caduceus_config.py](helical/models/caduceus/caduceus_config.py#L89-L97). When a hardware constraint exists at the architecture level, the config encodes it as a constant rather than a parameter, moving the failure mode from model-init to a deliberate design decision.

## Consuming Configs: Default Instances, Fine-Tuning, and External Orchestration

Three consumption patterns complete the system. Each model class defines a **`default_configurer`** class attribute — a default-constructed config instance created at class-definition time — used as the constructor's default parameter, so `Geneformer()` with no arguments works [model.py](helical/models/geneformer/model.py#L79-L84).

Fine-tuning models **reuse the identical base config**. `GeneformerFineTuningModel` accepts the same `GeneformerConfig` object a base model would, plus head-specific parameters (`fine_tuning_head`, `output_size`) handled separately in `HelicalBaseFineTuningModel`'s constructor dispatch — string head names are resolved to `ClassificationHead`/`RegressionHead` with `output_size` validation [fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L80-L85), [base_models.py](helical/models/base_models.py#L240-L269). One configurer thus drives both base and fine-tuned variants — the head is not part of configuration; see [Fine-Tuning Heads](11-fine-tuning-heads) and [Fine-Tuning Model Composition](12-fine-tuning-model-composition).

Because config constructors are plain kwargs functions, external orchestration tools can materialize configs declaratively. The example scripts pair Hydra YAML files with one-line unpacking — `GeneformerConfig(**cfg)` — where the YAML keys map directly onto constructor parameters [run_geneformer.py](examples/run_models/run_geneformer.py#L9-L12):

```yaml
# examples/run_models/configs/geneformer_config.yaml
model_name: "gf-12L-40M-i2048"
batch_size: 24
emb_layer: -1
emb_mode: "cell"
device: "cpu"
output_attentions: false
```

This works *only because* config classes impose no metaclass magic between kwargs and attributes. Every example config in `examples/run_models/configs/` follows this scheme.

Two config parameters have downstream consequences beyond the model itself: `device` and `output_attentions` jointly determine attention backend selection at model init — requesting attention outputs forces eager attention and excludes `flash_attention_2`/`sdpa`, a coupling resolved through `select_attn_backend` [model.py](helical/models/geneformer/model.py#L94-L97). The mechanics are covered in [Attention Backends and GPU Acceleration](20-attention-backends-and-gpu-acceleration); here, note the pattern: **config validation spans construction and first model use** — some constraints (like Geneformer's `emb_layer` range check against the actual loaded model's layer count [model.py](helical/models/geneformer/model.py#L108-L114)) can only be enforced once real architecture is present.

## Common Parameter Groups

Across all config classes, parameters cluster into five recurring groups:

| Group | Parameters | Examples |
|---|---|---|
| **Variant selection** | `model_name`, `model_size`, `species` | `GeneformerConfig(model_name=...)`, `UCEConfig(species=...)`, `TahoeConfig(model_size=...)` |
| **Performance** | `batch_size`, `nproc`/`num_workers`, `prefetch_factor` | `scGPTConfig(batch_size=24)`, `TahoeConfig(num_workers=8, prefetch_factor=48)` |
| **Output semantics** | `emb_mode`, `emb_layer`, `pooling_strategy`, `output_attentions` | `emb_mode: Literal["cls","cell","gene"]` in Geneformer and scGPT |
| **Hardware** | `device`, `accelerator`, `multi_gpu`, `attn_impl` | `device: Literal["cpu","cuda"]`, Tahoe's `attn_impl: Literal["flash","torch"]` |
| **Task-specific** | `custom_attr_name_dict`, `binning_seed`, `max_length` | Geneformer custom attributes, scGPT binning seed |

Only the first group varies per config class in *kind*; the rest repeat with model-appropriate defaults, which is what makes moving between models in the catalog predictable.

## Where Configuration Ends and Other Systems Begin

The configuration system deliberately stops at three boundaries, each owned by a neighboring page. It declares *which* files are needed but delegates *how* they are fetched, cached, and integrity-checked to the downloading pipeline — see [Weight Downloading and Caching](10-weight-downloading-and-caching). It selects a model *variant* but the loading, processing, and embedding lifecycle of the resulting object is the base model contract — see [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy). And it takes `device` and attention knobs as inputs, but backend negotiation between hardware and implementation is resolved downstream in [Attention Backends and GPU Acceleration](20-attention-backends-and-gpu-acceleration).

To choose which config to instantiate for your task, start with the [Model Catalog and Selection Guide](4-model-catalog-and-selection-guide); to see a config drive an end-to-end run, the [Quick Start](2-quick-start) notebook path is the fastest route.