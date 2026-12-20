

This page is the authoritative reference for BrainBeacon's configuration system: the Python dictionaries that define model architecture and training behavior, the shared token-registry constants, the YAML/JSON deployment artifacts, and the normalization layer that keeps legacy checkpoints compatible with current code. BrainBeacon deliberately avoids heavy config frameworks (Hydra, OmegaConf, argparse validation) — configuration is plain Python dicts as the single source of truth, with serialized files acting as deployment snapshots. Understanding this system is a prerequisite for pretraining, ablation studies, and running any inference pipeline.

Sources: [config.py](brainbeacon/configs/config.py#L1-L65), [stage1_config.py](brainbeacon/configs/stage1_config.py#L1-L67)

## Configuration Architecture at a Glance

The configuration system follows a **three-layer flow**: canonical Python dictionaries define defaults; a normalization/merge layer adapts serialized or checkpoint-embedded configs; and consumers (tokenizer, model constructors, pipelines) receive fully resolved dicts. YAML and JSON files never override the Python dicts at import time — they are inputs to the merge layer at runtime.

```mermaid
flowchart TD
    subgraph SOURCES["Layer 1: Config Sources"]
        A["config.py<br/>constants + DEFAULT_PATHS"]
        B["stage1_config.py<br/>Stage 1 model/training dict"]
        C["stage2_config.py<br/>Stage 2 model/training dict"]
        D["ablation_configs/*.yaml<br/>scale variants (legacy keys)"]
        E["bb_inference_batch_example.yaml<br/>batch inference driver"]
        F["Checkpoint files<br/>config embedded in ckpt"]
        G["cellformer.config.json<br/>Stage 2 snapshot"]
    end

    subgraph MERGE["Layer 2: Normalization / Merge"]
        N1["resolve_path()<br/>user dict → DEFAULT_PATHS fallback"]
        N2["normalize_brainbeacon_model_config()<br/>legacy key mapping + defaults"]
        N3["load_pretrain()<br/>in-place mutation of stage2 dict"]
    end

    subgraph CONSUMERS["Layer 3: Consumers"]
        C1["tokenizer.py"]
        C2["BrainBeaconCellCluster /<br/>CellEmbeddingPipeline"]
        C3["OmicsFormer(**config) /<br/>ReconstructPipeline"]
    end

    A --> N1
    A --> C1
    B --> C1
    B --> N2
    C --> N3
    D --> N2
    E --> N2
    F --> N2
    G --> N3
    N1 --> C2
    N1 --> C3
    N2 --> C2
    N3 --> C3
```

Three structural facts anchor everything else. First, `tokenizer.py` imports both the shared constants and the entire `stage1_config` dict at module level, deriving derived values like `single_context_length` from it. Second, `CellEmbeddingPipeline` and the `bbcellformer` pipelines import `stage1_config`/`stage2_config` as *defaults*, then normalize and merge user overrides on top. Third, checkpoints themselves carry configs forward, which is exactly why the normalization layer exists — older checkpoints embed older key names.

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L25-L33), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L16-L23), [bbcellformer/pipeline/__init__.py](brainbeacon/bbcellformer/pipeline/__init__.py#L12-L14)

## Shared Constants and Path Resolution

`config.py` is the smallest file in the configs package but serves as the **shared vocabulary** for the entire codebase. It defines four registries that map categorical values to consecutive token IDs, plus two context constants:

| Registry / Constant | Values | Role |
|---|---|---|
| `species_dict` | human: 3, mouse: 4, macaque: 5, marmoset: 6 | Species → token ID |
| `technology_dict` | merfish: 7, xenium: 8, starmap: 9, slideseqv2: 10, stereo: 11, snrna: 12 (with case variants) | Assay/platform → token ID |
| `cell_density_bin_dict` | `cell_density_bin_0`…`_4` → 15–19 | Cell-density bins → token ID |
| `MAX_LENGTH` | 1000 | Max tokens per cell context |
| `AUX_TOKEN` | 20 | Size of reserved auxiliary token band |

Sources: [config.py](brainbeacon/configs/config.py#L1-L32)

These IDs are not arbitrary — they occupy the **reserved auxiliary band** below `n_aux = 20` in `stage1_config`, alongside the special tokens defined in the model module (`MASK_TOKEN = 0`, `CLS_TOKEN = 2`). The tokenizer also defines platform-specific geometry tables (`platform_radius_map` for pretraining, `platform_radius_map_recommended` as an alternative), and `stage1_config['radius_map']` selects between them with the values `"pretrain"` or `"recommended"` — a config enum whose valid values are defined by the tokenizer, not the config file itself.

Sources: [brain_beacon.py](brainbeacon/brain_beacon.py#L14-L16), [stage1_config.py](brainbeacon/configs/stage1_config.py#L50-L50), [tokenizer.py](brainbeacon/tokenizer.py#L38-L61)

Path configuration is centralized in `DEFAULT_PATHS` (data root, base dir, pretrained weights, prior knowledge, gene dictionary, gene lookup, ESM embeddings) and resolved through a single function:

```python
def resolve_path(key: str, path_dict: dict | None = None) -> str:
    # Priority: 1) path_dict[key] if non-empty  2) DEFAULT_PATHS[key]
```

This two-tier fallback is the only path-override mechanism: callers pass a user dict (e.g., from a pipeline call), and empty/missing values silently fall back to the cluster defaults. Note that the checked-in defaults point to a specific cluster filesystem; the file also contains a commented template block with `/need_file_path/` placeholders for external deployment.

Sources: [config.py](brainbeacon/configs/config.py#L34-L65), [bbcellformer/pipeline/__init__.py](brainbeacon/bbcellformer/pipeline/__init__.py#L64-L65)

> [!TIP]
> `stage1_config` and `stage2_config` are module-level dicts imported by reference — `tokenizer.py` binds them directly (`config_train = stage1_config`), and `load_pretrain()` mutates the stage-2 dict **in place** (adds `gene_list`, `out_dim`, `gene_emb`, then deletes `gene_emb`). If you need an isolated configuration for experiments, deep-copy it (`dict(stage1_config)` at minimum); otherwise your edits leak into every consumer in the process.

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L30-L33), [bbcellformer/pipeline/__init__.py](brainbeacon/bbcellformer/pipeline/__init__.py#L56-L104)

## Stage 1 Configuration (`stage1_config`)

`stage1_config` is a flat dict of ~50 keys governing the intra-cell model: architecture, vocabulary sizes, token-feature switches, optimization, and readout. The keys group naturally into five clusters.

**Architecture and vocabulary.** The shipped default is a 16-layer, 16-head transformer with `dim_model = 1024` and `dim_feedforward = 1024`. Vocabulary sizes are the values you must never change without re-pretraining: `n_tokens = 92076` (gene + auxiliary tokens), `n_connect_comp = 46714` (homology groups), `n_aux = 20`, `n_rna_type = 33`. The commented-out alternates (`dim_model: 256`, `n_connect_comp: 46502`, `masking_p: 0.15`) document historical runs inline — this file doubles as an experiment log.

Sources: [stage1_config.py](brainbeacon/configs/stage1_config.py#L2-L19)

**Token-feature switches.** These booleans control which embedding components are summed into each gene token at the input layer — the levers behind the token-feature ablations discussed in [Tokenization Pipeline](6-tokenization-pipeline):

| Key | Default | Controls |
|---|---|---|
| `use_gene_id_emb` | `True` | Learned per-gene identity embedding |
| `use_homo_emb` | `True` | Homology-group embedding (cross-species) |
| `use_esm_emb` | `True` | Projected ESM2 protein embedding (`esm_emb_dim = 5120`) |
| `use_rna_type_emb` | `True` | RNA-type embedding |
| `use_gene_deviation` / `use_dev_abs` | `True` | Per-gene deviation features |
| `use_cell_density` | `True` | Cell-density bin token |
| `radius_map` | `"pretrain"` | Density radius map selection (`"pretrain"` \| `"recommended"`) |

Sources: [stage1_config.py](brainbeacon/configs/stage1_config.py#L38-L54), [tokenizer.py](brainbeacon/tokenizer.py#L47-L61)

**Calibration lists.** `homo_mean_targets`, `comp_mean_bias`, `comp_center`, and `comp_scale` post-adjust specific embedding components after checkpoint loading (component short-names: `gid`, `homo`, `rna`, `esm`, `pos`, `dev`). They are empty by default, and the inline comments document the accepted value sets. These lists are consumed by `apply_homo_mean_after_load()` / `apply_comp_center_after_load()` in the embedding pipeline — they are *post-load transforms*, not architecture parameters.

Sources: [stage1_config.py](brainbeacon/configs/stage1_config.py#L42-L52), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L379-L382)

**Optimization and data.** `batch_size = 64`, `num_workers = 4`, `lr = 1e-5` with `warmup = 1000` steps, `max_epoch = 100` / `total_steps = 100000`, and `masking_p = 0.0` (masking handled upstream by the pretraining dataset job, not at train time — see [Pretraining Dataset and Masking Strategy](9-pretraining-dataset-and-masking-strategy)). HVG tokenization defaults (`use_hvg = True`, `n_hvg = 5000`, `use_mean_norm = True`, `weight_mode = "expression"`) govern how raw adata is compressed into the 1000-token context at inference.

Sources: [stage1_config.py](brainbeacon/configs/stage1_config.py#L18-L27), [stage1_config.py](brainbeacon/configs/stage1_config.py#L59-L66)

**Training data registry.** The module-level `train_path` list enumerates 20 pretraining dataset directories spanning human, mouse, macaque (5 slices), and marmoset (5 slices) across MERFISH, Xenium, STARmap, and SlideSeqV2. Two commented-out older lists remain beneath it — when debugging "why does my run see different data," check which `train_path` block is active.

Sources: [stage1_config.py](brainbeacon/configs/stage1_config.py#L69-L90)

## Stage 2 Configuration (`stage2_config`)

`stage2_config` configures the inter-cell OmicsFormer: a flowformer encoder feeding a VAE latent space and a negative-binomial MLP decoder. Its structure mirrors the dual-stage split described in [Dual-Stage Architecture Overview](5-dual-stage-architecture-overview).

| Group | Keys (defaults) | Notes |
|---|---|---|
| Architecture | `architecture: "OmicsFormer"`, `enc_mod: "flowformer"`, `enc_hid: 1024`, `enc_layers: 4`, `latent_mod: "vae"`, `lamda: 5.0`, `post_latent_dim: 512`, `dec_mod: "nbmlp"`, `dec_hid: 1024`, `dec_layers: 2` | Encoder→VAE→decoder chain |
| Objective | `objective: "nb"`, `w_li: 5.0`, `w_en: 5.0`, `out_dim: 19374` | NB reconstruction + loss weights |
| Regularization | `model_dropout: 0.2`, `norm: "groupnorm"`, `mask_type: "hidden"`, `mask_node_rate: 0.75`, `mask_feature_rate: 0.25`, `drop_node_rate: 0.3` | Node/feature masking during training |
| Optimization | `epochs: 200`, `lr: 2e-4`, `wd: 1e-8`, `num_clusters: 16`, `ddp: True`, `val_num: 10` | — |
| Batch caps | `max_train_cells: 50000`, `max_batch_size: 2000`, `max_eval_batch_size: 2000` | Memory guards for slice-sized inputs |
| Spatial sampling | `sampling_mode: "spatial"`, `stage2_input_mode: "raw"`, `knn_k: 10`, `center_ratio: 0.5`, `eval_use_patch: True`, `eval_knn_k: 5`, `eval_center_ratio: 0.5`, `fit_only: False` | Train vs. eval sampling differ deliberately; see [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling) |
| Integration | `dar`, `input_covariate`, `beta: [2.0, 1.5]`, `batch_mixing`, `ecs`, `dsbn`, `dae: True`, `batch_flip: True`, `mask_beta: True`, `use_pretrain: True` | Batch-effect / domain-adaptation switches |
| Covariates | `covariate_fields: ["slice_cov", "dataset_cov", "platform_cov"]`, `slice_num: 3000`, `dataset_num: 300`, `platform_num: 10` | Embedding-table capacities per covariate |

Sources: [stage2_config.py](brainbeacon/configs/stage2_config.py#L1-L60)

Two entries deserve special attention. `label_transfer` is the only **nested dict** in the config system, holding five flags (`use_expr`, `use_cls`, `use_teacher`, `use_homo`, `recon_scope: "none"/"ref"/"joint"`) that condition the label-transfer training head. And `use_patch` carries an inline deprecation marker — `"Deprecated: Not used in training loop"` — a reminder that presence in the dict does not imply the training loop still honors it; check consumers before tuning a key.

Sources: [stage2_config.py](brainbeacon/configs/stage2_config.py#L40-L68)

The `bbcellformer` pipeline adds a second, finer-grained default tier on top: `ReconstructDefaultModelConfig` (objective/masking overrides for reconstruction tasks) and `ReconstructDefaultPipelineConfig` (scheduler, patience, halo ratio, workers). These are merged at pipeline-construction time, so a pipeline accepts your `stage2_config`-derived dict and fills reconstruction-specific gaps itself.

Sources: [bbcellformer/pipeline/reconstruction.py](brainbeacon/bbcellformer/pipeline/reconstruction.py#L20-L38)

## Serialized Configs: JSON Snapshot and Inference YAML

The configs directory ships two serialized artifacts, serving different lifecycle stages. `cellformer.config.json` is a **snapshot** of a historical Stage 2 run against the HLCA dataset (43 keys, JSON-null style for `gene_list`). Comparing it to the live `stage2_config` reveals drift that matters when reproducing that run:

| Key | `cellformer.config.json` | Live `stage2_config` |
|---|---|---|
| `dataset` | `HLCA` | `BrainST` |
| `dataset_num` | 484 | 300 |
| `platform_num` | 5 | 10 |
| `batch_num` | 12596 | *(absent — now `slice_num: 3000`)* |
| `max_batch_size` | 4000 | 2000 |
| `stage2_input_mode`, `sampling_mode`, `eval_*`, `max_train_cells` | *(absent)* | present |

The JSON predates the spatial-sampling keys entirely — it is a legacy-era OmicsFormer config, useful as a schema reference rather than a live default.

Sources: [cellformer.config.json](brainbeacon/configs/cellformer.config.json#L1-L43), [stage2_config.py](brainbeacon/configs/stage2_config.py#L23-L45)

`bb_inference_batch_example.yaml` is the operational driver for batch inference. Its 343 lines decompose into four functional zones:

| Zone | Lines | Contents |
|---|---|---|
| Input discovery | 1–270 | Three mutually exclusive styles: `adata_path` (single), `adata_paths` (explicit list — ~130 entries in the example), `adata_parent_dirs` (directory scan); template placeholders `{index}`, `{adata_stem}`, `{adata_parent}`, etc. |
| Runtime I/O | 272–278 | `pretrain_ckpt`, `gene_dict_path`, `token_data_path_template`, `output_h5ad_template`, `obsm_key: bb_emb`, `device` |
| Tokenization | 280–298 | `use_hvg`, `n_hvg: 1000`, `force_tokenize`, `use_dev_abs`; optional `tokenize_specie`/`tokenize_assay` overrides including per-file `*_by_path` maps, with a documented fallback chain and a path heuristic (`/private/` → `stereo`) |
| Model | 300–342 | Full Stage 1 architecture block **using legacy key names** (`gene_id`, `neighbor_enhance`, `use_esm_embedding`, `ems_embedding_dim`, `specie`), plus compatibility fields (`batch_size`, `lr`, …) kept for shared code paths |

The YAML's model section is the canonical example of the legacy-key problem described next: it intentionally mirrors older checkpoint configs so that `normalize_brainbeacon_model_config()` can translate it, rather than requiring users to know the current names.

Sources: [bb_inference_batch_example.yaml](brainbeacon/configs/bb_inference_batch_example.yaml#L1-L15), [bb_inference_batch_example.yaml](brainbeacon/configs/bb_inference_batch_example.yaml#L272-L342)

## Ablation Configurations

`ablation_configs/` contains three YAML training configs at reduced model scales — `train_small.yaml`, `train_medium.yaml`, and `train_xsmall.yaml`. The small variant is fully documented inline: `dim_model = 512`, `nheads = 8`, `dim_feedforward = 512`, `nlayers = 8` (~134M parameters vs. the ~600M-class default), `batch_size = 16`, and `masking_p = 0.15` (masking applied at train time here, unlike the current `stage1_config` default of `0.0`).

These files are **not** drop-in replacements for `stage1_config` — they use the legacy key vocabulary (`specie`, `gene_id`, `neighbor_enhance`, `use_esm_embedding`, `ems_embedding_dim`, `num_neighbors`, `root_path`) and predate several current switches (`use_homo_emb`, `comp_*` lists, `emb_layer`). Their purpose is ablation-scale pretraining through the normalization layer, not direct import.

Sources: [ablation_configs/train_small.yaml](brainbeacon/configs/ablation_configs/train_small.yaml#L1-L49)

## The Legacy-Key Normalization Layer

`normalize_brainbeacon_model_config()` in `cell_embedding.py` is the system's compatibility backbone. Every model-config dict entering the embedding pipeline — from YAML, from a checkpoint, or hand-built — passes through it. It performs four classes of transformation:

| Class | Transformation | Example |
|---|---|---|
| Bidirectional rename | Legacy ↔ current boolean switches | `gene_id` ↔ `use_gene_id_emb`, `neighbor_enhance` ↔ `use_gene_deviation`, `use_density_emb` ↔ `use_cell_density`, `use_esm_embedding` ↔ `use_esm_emb` |
| Default injection | `setdefault` for every feature switch | All `use_*_emb` flags default `True`; `use_pos_emb: True`; `density_token_idx: 2` |
| Nested coercion | Rename keys inside `comp_scale`; split comma-strings into lists | `comp_scale["gene_id"]` → `comp_scale["gid"]`; `"gid,homo"` → `["gid", "homo"]` |
| Type normalization | `emb_layer` accepts `'last'`, `'input'`, or a layer index string | `'0'` → `0`; unknown strings cast to `int` |

Sources: [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L25-L93)

The normalized dict then feeds `BrainBeaconCellCluster`, which unpacks it into explicit `BrainBeacon(...)` constructor kwargs — the normalization layer is what makes the constructor's exact parameter names safe to evolve, since only this one function knows the aliases.

Sources: [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L203-L231)

> [!TIP]
> When adding a new Stage 1 model switch, you must touch four places in lockstep: `stage1_config` (default), `normalize_brainbeacon_model_config` (`setdefault` + any legacy alias), the `BrainBeaconCellCluster` constructor unpack, and any YAML template. Skipping the `setdefault` breaks old checkpoints that lack the key; skipping the constructor unpack silently ignores the user's setting.

## Config Consumption and Checkpoint Round-Trip

The final piece is how configs meet weights. The embedding pipeline supports two loading disciplines controlled by `strict_load` in the model config: **strict** mode validates the full state dict and then applies the `comp_*` calibration transforms; **non-strict** mode filters checkpoint parameters by key-presence *and shape equality*, printing skipped keys with their shape mismatches — this tolerance is what lets ablation-scale configs load pieces of full-scale checkpoints and vice versa.

Sources: [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L360-L399)

On the Stage 2 side, `load_pretrain()` treats the config dict as an **accumulator**: it reads the gene dictionary from `DEFAULT_PATHS`, injects `gene_list` and (unless `head_type` is set) derives `out_dim` from the gene count, then either sets `gene_emb = None` (hidden-mask mode) or extracts a combined gene-embedding matrix from the Stage 1 checkpoint (gene-ID + homology + RNA-type + projected ESM2 embeddings summed). The dict is then splatted directly into the constructor as `OmicsFormer(**config)` — meaning any unexpected key in your stage-2 dict becomes a `TypeError`, not a silent ignore. `gene_emb` is deleted before the model is returned so the dict stays serializable.

Sources: [bbcellformer/pipeline/__init__.py](brainbeacon/bbcellformer/pipeline/__init__.py#L56-L104), [bbcellformer/pipeline/__init__.py](brainbeacon/bbcellformer/pipeline/__init__.py#L16-L54)

```mermaid
sequenceDiagram
    participant U as User config dict
    participant N as normalize_brainbeacon_model_config
    participant P as CellEmbeddingPipeline
    participant CK as Checkpoint (.pt)
    participant M as BrainBeacon model

    U->>N: raw config (any era, any naming)
    N->>P: normalized dict (aliases resolved, defaults filled)
    P->>M: construct from unpacked kwargs
    P->>CK: torch.load(pretrain_ckpt)
    CK->>P: state_dict + embedded config
    alt strict_load = True
        P->>M: load_state_dict (exact) + comp_* calibration
    else strict_load = False
        P->>M: shape-filtered partial load (skipped keys reported)
    end
```

## Where to Go Next

To see these parameters in architectural context, continue with [Dual-Stage Architecture Overview](5-dual-stage-architecture-overview); to understand what the `use_*` feature switches actually inject into tokens, read [Tokenization Pipeline](6-tokenization-pipeline) and [Prior Knowledge: Homology and ESM2 Embeddings](8-prior-knowledge-homology-and-esm2-embeddings). For the Stage 2 sampling parameters (`knn_k`, `center_ratio`, patch evaluation), see [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling); for end-to-end usage of the embedding configs in practice, see [Cell and Gene Embedding Pipelines](13-cell-and-gene-embedding-pipelines).