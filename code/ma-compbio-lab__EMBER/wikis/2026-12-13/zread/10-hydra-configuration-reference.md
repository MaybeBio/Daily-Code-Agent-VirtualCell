

Every experiment in EMBER — pretraining a model or evaluating embeddings on a benchmark — is launched as a Hydra application whose behavior is entirely determined by a YAML file under `configs/`. This page is the reference for that configuration surface: how the two config groups are bound to their entry points, how recipes compose and inherit, how interpolating resolvers keep paths relative, how the sweep grids drive hyperparameter search, and how a resolved config is persisted into checkpoints and reloaded at inference time. It sits between the trainer design and the checkpoint workflow in the deep dive; for the runtime behavior those configs drive, see [Training Loop and Trainer Design](9-training-loop-and-trainer-design).

## Configuration Architecture at a Glance

EMBER's config system is deliberately narrow: two entry points, two config groups, one shared path-anchoring file per group. `pretrain.py` binds to `configs/pretrain/` with `ember_base.yaml` as the default config, while `evaluate.py` binds to `configs/eval/` with `pert_response_unseen_pert.yaml` as the default — each `@hydra.main` decorator hard-wires its own group [pretrain.py](/pretrain.py#L24-L31), [evaluate.py](/evaluate.py#L28-L31). Within the eval group, a single `evaluator` key selects the driver module at runtime, making `evaluate.py` a thin dispatcher rather than a task implementation [evaluate.py](/evaluate.py#L24-L39).

```mermaid
flowchart TB
    subgraph CLI["Command line overrides"]
        A1["python pretrain.py<br/>data.batch_size=128"]
        A2["python evaluate.py --config-name genetic_interaction<br/>embed_name=my +folds=[1]"]
    end

    subgraph Groups["Hydra config groups"]
        B1["configs/pretrain/<br/>ember_base (default)<br/>ember_nograph<br/>overfit_smoke<br/>paths"]
        B2["configs/eval/<br/>6 task configs<br/>(default: pert_response_unseen_pert)<br/>paths"]
    end

    subgraph Comp["Composition and interpolation"]
        C1["defaults chaining<br/>ember_nograph ← ember_base ← paths"]
        C2["Resolvers<br/>root=${hydra:runtime.cwd}"]
        C3["Resolved DictConfig"]
    end

    subgraph Cons["Consumers"]
        D1["pretrain.py main()<br/>cfg.data → create_dataloader<br/>cfg.model → EmberModel kwargs<br/>cfg.training → trainer.fit"]
        D2["evaluator dispatch<br/>pairs → ember.eval.run_pairs<br/>drug → ember.eval.run_drug"]
        D3["sweep node → grid search"]
    end

    subgraph Pers["Persistence"]
        E1["checkpoints/name/config.yaml<br/>(resolved, written once)"]
        E2["checkpoint.pt<br/>model_config + data_config"]
    end

    A1 --> B1
    A2 --> B2
    B1 --> C1 --> C2 --> C3
    B2 --> C1
    C3 --> D1
    C3 --> D2
    C3 --> D3
    D1 --> E1
    D1 --> E2
```

Sources: [pretrain.py](/pretrain.py#L24-L31), [evaluate.py](/evaluate.py#L24-L39), [configs/pretrain/paths.yaml](/configs/pretrain/paths.yaml#L1-L11)

One deliberate exception to the Hydra pattern: `extract_embeddings.py` is argparse-driven, not Hydra-driven, because it needs no recipe — it recovers everything it needs about tokenization from the checkpoint itself. That asymmetry matters when wiring custom pipelines and is covered in [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models).

Sources: [extract_embeddings.py](/extract_embeddings.py#L1-L33), [ember/checkpoint.py](/ember/checkpoint.py#L70-L111)

## Entry-Point Binding and Shared Path Anchoring

Both entry points pass `version_base=None` to `@hydra.main`, which keeps legacy override semantics (no `/`-prefixed group syntax required) and means plain dotted keys like `data.batch_size=128` work as shown in the `pretrain.py` module docstring [pretrain.py](/pretrain.py#L1-L31). The config directory is relative to the script location, so the repo can be launched from anywhere as long as you invoke the scripts in place.

Sources: [pretrain.py](/pretrain.py#L1-L31), [evaluate.py](/evaluate.py#L28-L31)

Path anchoring is delegated to a `paths.yaml` file that is byte-identical in both groups. It defines `root: ${hydra:runtime.cwd}` — the directory you launch from — and, critically, sets `hydra.job.chdir: false` so the process stays in the repo root instead of Hydra switching into its timestamped output directory. Relative paths like `data/cxg_250K_train.h5ad` therefore resolve predictably, and the Hydra run directory itself is redirected to `outputs/hydra/<date>/<time>` [configs/pretrain/paths.yaml](/configs/pretrain/paths.yaml#L1-L11). If you launch from elsewhere, a single CLI override `root=/abs/path/to/Ember` re-anchors every downstream interpolated path at once.

Sources: [configs/pretrain/paths.yaml](/configs/pretrain/paths.yaml#L1-L11), [configs/eval/paths.yaml](/configs/eval/paths.yaml#L1-L11)

## Pretraining Recipe Schema

`ember_base.yaml` is the canonical recipe and the documentation of the pretraining schema: its header comment states the exact architecture it encodes (6-layer, 128-d transformer over 1280-gene contexts with a 50% masked-expression MSE loss plus a weight-3 InfoNCE PPI loss over 250K CELLxGENE cells) [configs/pretrain/ember_base.yaml](/configs/pretrain/ember_base.yaml#L1-L16). The file is organized into seven nodes; the table below maps every key to its consumer in `pretrain.py`.

| Node | Keys (defaults) | Consumed by |
|---|---|---|
| top-level | `seed: 42`, `name: "ember_base"` | `set_seed`; `results_dir` and wandb run name via `${name}` |
| `paths` | `anndata_path`, `val_anndata_path`, `graph_path`, `results_dir: ${root}/checkpoints/${name}` | `ad.read_h5ad`, graph loader, `PretrainTrainer(results_dir=...)` |
| `data` | `context_length: 1280`, `zero_genes: 256`, `prioritize_high_expr: false`, `mask_ratio: 0.5`, `log1p: true`, `gene_name_col: "feature_name"`, `graph_on_nonzero: true`, `batch_size: 64`, `train_ratio: 0.99`, `num_workers: 4` | `create_dataloader(..., cfg.data, ...)` |
| `model` | `embed_dim: 128`, `num_layers: 6`, `num_heads: 4`, `mlp_ratio: 4.0`, `dropout: 0.1`, `encoder_dropout: 0.0`, `decoder_dropout: 0.0`, `use_graph_loss: true`, `graph_loss_weight: 3.0`, `graph_proj_dim: 128`, `graph_proj_dropout: 0.1`, `graph_loss_batch_size: 1024`, `graph_neg_ratio: 5`, `neg_samp_strat: "per_pos_head"`, `graph_logit_scale: 5.0` | unpacked one-to-one as `EmberModel(**kwargs)` |
| `training` | `epochs: 100`, `accumulate_grad_batches: 1`, `grad_norm_clip: 1.0`, `val_epoch_freq: 1`, `save_epoch_freq: 1`, `early_stopping_patience: 25`, `early_stopping_tol: 1e-4`, `load_from_checkpoint: true`, `overfit: false` | `PretrainTrainer(...)` and `trainer.fit(...)` |
| `optimizer` | `name: "AdamW"`, `learning_rate: 1e-3`, `weight_decay: 0.01` | resolved via `getattr(torch.optim, cfg.optimizer.name)` — any torch optimizer class name works |
| `scheduler` | `warmup_steps: 1500`, `eta_min: 1e-6` | `LinearLR` + `CosineAnnealingLR` chained through `SequentialLR` |
| `wandb` | `enabled: false`, `project: "ember"`, `entity: null`, `name: "${name}"` | converted to a `wandb_config` dict only when `enabled` |

Sources: [configs/pretrain/ember_base.yaml](/configs/pretrain/ember_base.yaml#L17-L74), [pretrain.py](/pretrain.py#L110-L180)

The mapping from config to constructor is explicit rather than reflective: `pretrain.py` passes each `cfg.model.*` key as a named keyword to `EmberModel`, so adding a key to YAML without touching the entry point does nothing. The same is true for the optimizer, where `optimizer.name` is looked up on `torch.optim` with `getattr`, making the YAML value a class-name string rather than an enum [pretrain.py](/pretrain.py#L110-L138). Validation split semantics live entirely in config: a separate `val_anndata_path` takes precedence; otherwise `data.train_ratio` performs a random split with `random_state=cfg.seed`, and `training.overfit: true` bypasses validation altogether by training on every cell [pretrain.py](/pretrain.py#L79-L99).

Sources: [pretrain.py](/pretrain.py#L110-L138), [pretrain.py](/pretrain.py#L79-L99)

## Recipe Composition and Inheritance Deltas

The two auxiliary recipes demonstrate Hydra's defaults-list composition: both declare `defaults: [ember_base, _self_]`, inheriting everything from the base recipe and then applying their own overrides. The `_self_` entry is what guarantees the child's values win — without it, Hydra's default ordering could let the parent's node values override the child's [configs/pretrain/ember_nograph.yaml](/configs/pretrain/ember_nograph.yaml#L10-L13).

> [!TIP]
> `_self_` placement in the defaults list is the single most common Hydra composition pitfall. In these files it comes *after* the parent recipe, which is exactly what makes each child file a minimal delta rather than a full copy — change `ember_base.yaml` and both ablations track it automatically.

| Key | `ember_base` | `ember_nograph` | `overfit_smoke` |
|---|---|---|---|
| `paths.anndata_path` | 250K train cells | inherited | `${root}/data/cxg_overfit.h5ad` |
| `paths.val_anndata_path` | 250K val cells | `null` (random 1% split) | `null` |
| `paths.graph_path` | STRING edge list | `null` | inherited |
| `model.use_graph_loss` | `true` | `false` | inherited |
| `model.dropouts` | 0.1 / 0.1 | inherited | `0.0` / `0.0` |
| `data.batch_size` / `num_workers` | 64 / 4 | inherited | 2 / 0 |
| `training.epochs` | 100 | 250 | 30 |
| `training.overfit` | `false` | inherited | `true` |
| `training.save_epoch_freq` | 1 | 10 | 10 |
| `training.early_stopping_patience` | 25 | `99999` (full schedule) | inherited |
| `training.load_from_checkpoint` | `true` | `false` | `false` |
| `scheduler.warmup_steps` | 1500 | inherited | 10 |

Sources: [configs/pretrain/ember_nograph.yaml](/configs/pretrain/ember_nograph.yaml#L1-L26), [configs/pretrain/overfit_smoke.yaml](/configs/pretrain/overfit_smoke.yaml#L1-L32), [configs/pretrain/ember_base.yaml](/configs/pretrain/ember_base.yaml#L17-L74)

## Schema Coupling: Keys That Must Move Together

Several config keys are semantically coupled, and the codebase validates the couplings rather than hoping YAML stays consistent. The strongest one is `model.use_graph_loss` ↔ `paths.graph_path`: when the flag is true, `pretrain.py` raises immediately if the edge list file does not exist, which is why `ember_nograph.yaml` sets *both* `use_graph_loss: false` and `graph_path: null` together [pretrain.py](/pretrain.py#L50-L58), [configs/pretrain/ember_nograph.yaml](/configs/pretrain/ember_nograph.yaml#L15-L20).

Sources: [pretrain.py](/pretrain.py#L50-L58), [configs/pretrain/ember_nograph.yaml](/configs/pretrain/ember_nograph.yaml#L15-L20)

The second coupling is the validation-data triangle: `val_anndata_path`, `data.train_ratio`, and `training.overfit` interact such that exactly one validation source wins (separate file → random split → none). A third coupling is enforced as a hard arithmetic guard: `scheduler.warmup_steps` must be strictly smaller than `batches × epochs`, and `pretrain.py` raises a `ValueError` that states the computed total step count — this is why `overfit_smoke.yaml` shrinks `warmup_steps` to 10 alongside its 30-epoch schedule [pretrain.py](/pretrain.py#L134-L158), [configs/pretrain/overfit_smoke.yaml](/configs/pretrain/overfit_smoke.yaml#L23-L32).

Sources: [pretrain.py](/pretrain.py#L134-L158), [configs/pretrain/overfit_smoke.yaml](/configs/pretrain/overfit_smoke.yaml#L23-L32)

> [!TIP]
> When deriving a new pretraining recipe, treat `ember_nograph.yaml` as the template for *flag removal* (disable a loss and null its inputs) and `overfit_smoke.yaml` as the template for *scale reduction* (tiny data, zero dropout, truncated warmup). Both patterns preserve the coupling invariants above.

## Evaluation Config Schema and the `evaluator` Dispatch

Every eval config begins with `defaults: [paths]` and a single `evaluator` key — the pivot of the whole evaluation framework. `evaluate.py` maintains a literal registry mapping `"pairs"` to `ember.eval.run_pairs` and `"drug"` to `ember.eval.run_drug`, imports the selected module at runtime, and calls its `run(cfg)` function; an unknown value raises immediately with the allowed set in the message [evaluate.py](/evaluate.py#L24-L39). This design means adding a new benchmark driver requires only a new module and a new registry entry, with zero changes to the six existing YAML files.

Sources: [evaluate.py](/evaluate.py#L24-L39), [configs/eval/genetic_interaction.yaml](/configs/eval/genetic_interaction.yaml#L17-L19)

## The Six Benchmark Configs Side by Side

All six task configs share the same skeleton — a `paths` block built from `${root}`/`${task_dir}` interpolations, an embedding locator, model dimensions, training loop settings, and a `sweep` grid — but they differ in driver, selection criterion, and grid size.

| Config | `evaluator` | Task / selection criterion | `cell_line` domain | Sweep grid | Distinctive keys |
|---|---|---|---|---|---|
| `genetic_interaction` | `pairs` | qGI regression; `residual_auprc_any` | fixed HAP1 (nested pickle) | 4 combos (2 lr × 2 wd) | `gene_columns: [library_gene, query_gene]`, `residual_metrics`, `residual_fdr_col` |
| `pert_response_unseen_pert` | `pairs` | DE classification; `auroc` | hepg2 / jurkat / k562 / rpe1 | 24 combos (3×2×2×2) | `ct_specific: true`, `ct_column: cell_line` |
| `pert_response_cross_cellline` | `pairs` | DE classification; `auroc` | hepg2 / jurkat / k562 / rpe1 | 24 combos | cross-line split semantics |
| `pert_response_cross_cellline_unseen_pert` | `pairs` | DE classification; `auroc` | hepg2 / jurkat / k562 / rpe1 | 24 combos | strictest holdout (`exclude` rows) |
| `lincs_unseen_drugs` | `drug` | log2FC regression; `mse` | a375 / a549 / ht29 / mcf7 | 8 combos per fold | `drug_repr_mode`, `use_moa`, `moa_embed_dim`, `max_targets` |
| `tahoe_unseen_drugs` | `drug` | log2FC regression; `mse` | a172 / sw480 / ncih460 / bt474 | 8 combos per fold | `use_padj: false` opt-in |

Sources: [configs/eval/genetic_interaction.yaml](/configs/eval/genetic_interaction.yaml#L17-L56), [configs/eval/pert_response_unseen_pert.yaml](/configs/eval/pert_response_unseen_pert.yaml#L15-L60), [configs/eval/lincs_unseen_drugs.yaml](/configs/eval/lincs_unseen_drugs.yaml#L20-L56), [configs/eval/tahoe_unseen_drugs.yaml](/configs/eval/tahoe_unseen_drugs.yaml#L20-L56), [configs/eval/pert_response_cross_cellline.yaml](/configs/eval/pert_response_cross_cellline.yaml#L15-L63), [configs/eval/pert_response_cross_cellline_unseen_pert.yaml](/configs/eval/pert_response_cross_cellline_unseen_pert.yaml#L15-L63)

Two keys deserve special attention because they bind config to external artifacts. `embed_name` is both an interpolation anchor (`embed_path: ${root}/embeddings/${embed_name}.pkl`) and the stem of every output filename, so overriding it re-targets input and output simultaneously; and `cell_line` flows into the dataset path (`${task_dir}/${cell_line}.csv`), the split spec (`${cell_line}_split.json`), and the output directory in one interpolation chain [configs/eval/lincs_unseen_drugs.yaml](/configs/eval/lincs_unseen_drugs.yaml#L23-L31). The task-side artifacts these paths point at (atlas files, split JSONs, drug lookups) are documented in [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits).

Sources: [configs/eval/lincs_unseen_drugs.yaml](/configs/eval/lincs_unseen_drugs.yaml#L23-L31)

## Driver-Specific Key Semantics

The `pairs` and `drug` drivers read overlapping but non-identical key sets, and both practice defensive defaults via `cfg.get(...)`, which is what makes the "no `optimizer` key on purpose → Adam" note in `genetic_interaction.yaml` work: the pert-response configs set `optimizer: adamw` explicitly, while the pairs driver falls back to plain Adam when the key is absent [configs/eval/genetic_interaction.yaml](/configs/eval/genetic_interaction.yaml#L38-L40), [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L43-L70).

| Key | `pairs` driver (`run_pairs.py`) | `drug` driver (`run_drug.py`) |
|---|---|---|
| embedding input | `embed_path`, falling back to `Path(cfg.root)/embeddings/{embed_name}.pkl` | `cfg.embed_path` (required) |
| task data | `cfg.dataset` — CSV or Parquet with `split_N` columns | `atlas_path` + `hvg_path` + `split_spec` + `drug_lookup` |
| fold selection | `split_N`/`foldN` columns auto-detected from the CSV; `max_folds` caps count | `n_folds` from split spec; `folds` override restricts to a subset |
| `val_selection_criteria` | default `loss`; configs use `auroc`, `residual_auprc_any` | default `pearson_per_group`; supports `mse`, `pearson_per_group`, `pearson_per_group_delta` |
| model keys | `hidden_dim`, `n_layers` (with `model_type`/`fusion_strat` locked to `mlp`/`concat`) | `hidden_dim`, `n_layers`, `gene_embed_dim`, `drug_proj_layers`, `drug_repr_mode`, `use_moa`, `moa_embed_dim`, `max_targets` |
| extras | `ct_specific`/`ct_column`, `missing_gene_strategy`, `residual_fdr_col` | `use_padj`, `num_workers` |

Sources: [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L43-L70), [ember/eval/run_drug.py](/ember/eval/run_drug.py#L150-L187)

The pairs driver is intentionally rigid where the task semantics demand it: `model_type` must be `mlp`, `fusion_strat` must be `concat`, and `missing_gene_strategy` must be `filter` — anything else raises a `ValueError` naming the only supported value. This converts config typos into loud failures instead of silent metric drift [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L61-L66). Note also that the pairs driver accepts `split_N` *or* `foldN` column prefixes and orders folds numerically when `max_folds` truncates the list, so `max_folds=2` deterministically runs the first two folds [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L108-L117).

Sources: [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L61-L66), [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L108-L117)

## The `sweep` Node: Grid Search as Config Data

Each eval config carries a `sweep:` node whose values are lists; the drivers turn them into hyperparameter grids with different mechanics. The pairs driver packs the sweep into a `fold_cfg` dict, converting each list with `OmegaConf.to_container(v, resolve=True)` — which means interpolated sweep values would be resolved, not passed as raw interpolation strings [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L119-L132). The drug driver takes the more explicit route of `itertools.product` over `lr`, `batch_size`, `weight_decay`, and an *optional* `dropout` list that defaults to `[0.0]` if omitted, which is exactly how the documented "8 combinations per fold" arises from the 2×1×2×2 LINCS grid [ember/eval/run_drug.py](/ember/eval/run_drug.py#L183-L187).

Sources: [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L119-L132), [ember/eval/run_drug.py](/ember/eval/run_drug.py#L183-L187), [configs/eval/lincs_unseen_drugs.yaml](/configs/eval/lincs_unseen_drugs.yaml#L51-L56)

Determinism is built into the sweep loop of the drug driver: each (fold, hyperparameter-combination) pair is re-seeded as `base_seed + fold*100 + combo_index` before training, so any single grid cell reproduces bit-identically across runs [ember/eval/run_drug.py](/ember/eval/run_drug.py#L239-L256). The pairs driver instead seeds once per process from `cfg.seed` before iterating folds. Reproducibility implications of both schemes are covered in [Testing and Reproducibility](19-testing-and-reproducibility).

Sources: [ember/eval/run_drug.py](/ember/eval/run_drug.py#L239-L256), [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L43-L50)

## CLI Override Semantics

Because both entry points run under Hydra with `version_base=None`, the command line follows the standard override grammar — and the repo's own docstrings enumerate the patterns you will actually use.

| Pattern | Example | Effect |
|---|---|---|
| select recipe | `--config-name overfit_smoke` | loads a different file from the bound group |
| dotted override | `data.batch_size=128` | replaces one nested key |
| list replacement | `sweep.lr=[1e-3]` | shrinks the grid to the given list |
| force-add (`+`) | `+folds=[1]` | adds a key that exists *only* in the driver code, not in YAML |
| re-anchor paths | `root=/abs/path/to/Ember` | re-resolves the entire `${root}` interpolation chain |
| re-target embedding | `embed_name=my_run` | rewrites `embed_path` and all output filenames via interpolation |
| restrict folds | `max_folds=2` | caps the pairs driver to the first N `split_N` columns |

Sources: [pretrain.py](/pretrain.py#L1-L6), [evaluate.py](/evaluate.py#L12-L16), [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L12-L18)

> [!TIP]
> `+folds=[1]` needs the `+` because `folds` is never declared in any YAML — the drug driver reads it with `cfg.get('folds', None)` purely as a CLI affordance. Omitting the `+` makes Hydra reject the override as an unknown key; this is the clearest example in the repo of a config key that lives in code rather than in the schema.

Sources: [ember/eval/run_drug.py](/ember/eval/run_drug.py#L196-L197), [evaluate.py](/evaluate.py#L16-L16)

## Config Lifecycle: Resolution, Persistence, Reload

The lifecycle of a config does not end when training starts — it is serialized into every checkpoint directory and later reloaded by inference code that never touches Hydra. The flow below traces that round trip:

```mermaid
flowchart LR
    A["Resolved DictConfig<br/>inside main()"] --> B["PretrainTrainer.save_checkpoint<br/>on first save only"]
    B --> C["checkpoints/name/config.yaml<br/>OmegaConf.save of to_container(resolve=True)"]
    A --> D["checkpoint_epoch_N.pt<br/>model_config = model.model_config()<br/>data_config = cfg.data resolved<br/>gene_to_idx"]
    C --> E["ember.checkpoint.load_checkpoint<br/>fallback source for data_cfg + run_name"]
    D --> F["EmberModel(**kwargs)<br/>strict state_dict load"]
    E --> F
    F --> G["extract_embeddings.py<br/>(argparse — no Hydra needed)"]
```

Persistence happens inside `PretrainTrainer.save_checkpoint`: on the first save, the trainer writes `config.yaml` into `results_dir` using `OmegaConf.to_container(self.config, resolve=True)` — so the file on disk contains *final interpolated values*, not `${root}` placeholders — and the write is guarded by an existence check so resumes never clobber the original config [ember/trainer.py](/ember/trainer.py#L147-L183). In parallel, each `.pt` checkpoint embeds `model_config` (produced by `EmberModel.model_config()`, deliberately decoupled from the Hydra tree) and `data_config` (the resolved `cfg.data` node) so a checkpoint is self-describing even if the YAML is lost [ember/trainer.py](/ember/trainer.py#L163-L181).

Sources: [ember/trainer.py](/ember/trainer.py#L147-L183), [ember/trainer.py](/ember/trainer.py#L163-L181)

Reload is symmetric. `ember/checkpoint.py` reconstructs `EmberModel` kwargs from the checkpoint's embedded `model_config` — applying `.get(key, default)` for every key added after the original research codebase — and reads `data_config` from the checkpoint, falling back to `OmegaConf.load` on the sibling `config.yaml` when the checkpoint predates embedded configs [ember/checkpoint.py](/ember/checkpoint.py#L31-L64), [ember/checkpoint.py](/ember/checkpoint.py#L70-L111). The loader also enforces a legacy guard: checkpoints from the research codebase are only accepted if their loss-type flags match the exact set EMBER implements. The operational resume workflow built on these files is the subject of [Checkpointing and Resume Workflow](11-checkpointing-and-resume-workflow).

Sources: [ember/checkpoint.py](/ember/checkpoint.py#L31-L64), [ember/checkpoint.py](/ember/checkpoint.py#L70-L111)

The full resolved config also flows into observability: when `wandb.enabled: true`, the trainer injects `OmegaConf.to_container(self.config, resolve=True)` as wandb's `config` payload, so every logged run carries the same interpolation-free snapshot that lands in `config.yaml` [ember/trainer.py](/ember/trainer.py#L120-L130).

Sources: [ember/trainer.py](/ember/trainer.py#L120-L130)

## Validation Guard Rails Reference

The configuration surface is protected by a set of fail-fast checks that convert inconsistent configs into immediate `ValueError`s. Use this table when diagnosing a launch failure:

| Check | Enforced in | Trigger |
|---|---|---|
| `use_graph_loss=true` requires existing `graph_path` | `pretrain.py` | missing edge-list file |
| duplicate gene names in `adata.var` | `pretrain.py` | vocabulary construction |
| validation genes identical in order to training genes | `pretrain.py` | `val_anndata_path` supplied |
| `scheduler.warmup_steps < batches × epochs` | `pretrain.py` | LR schedule setup |
| `evaluator ∈ {pairs, drug}` | `evaluate.py` | driver dispatch |
| `model_type=mlp`, `fusion_strat=concat`, `missing_gene_strategy=filter` | `run_pairs.py` | pairs driver entry |
| at least one `split_N`/`foldN` column in the dataset | `run_pairs.py` | fold iteration |
| legacy checkpoint flags match EMBER's recipe set | `ember/checkpoint.py` | inference-time loading |

Sources: [pretrain.py](/pretrain.py#L50-L83), [pretrain.py](/pretrain.py#L134-L158), [evaluate.py](/evaluate.py#L30-L39), [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L56-L117), [ember/checkpoint.py](/ember/checkpoint.py#L11-L28)

Beyond validation, one eval-side behavior is *configured imputation*: `missing_gene_strategy: filter` drops train/val rows whose genes lack embeddings, but deliberately *keeps* test rows and scores them at the training base rate (classification) or per-gene train-mean (regression), so every embedding is evaluated on an identical test set. This is a config-guaranteed contract, not an implementation accident [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L144-L169).

Sources: [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L144-L169), [configs/eval/pert_response_unseen_pert.yaml](/configs/eval/pert_response_unseen_pert.yaml#L31-L34)

## Where to Go Next

This reference covered the static schema; the natural next steps depend on which half of the system you are working on. For how the `training` node values drive the actual loop, continue with [Training Loop and Trainer Design](9-training-loop-and-trainer-design); for the `results_dir` artifacts this page only pointed at, read [Checkpointing and Resume Workflow](11-checkpointing-and-resume-workflow). To understand the task-side files that eval configs interpolate into (`atlas_path`, `split_spec`, `drug_lookup`), see [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits), and for the pairwise-vs-DeepSet evaluation internals dispatched by `evaluator`, continue to [Gene-Pair MLP Probes](13-gene-pair-mlp-probes) and [Drug Response DeepSet Regression](14-drug-response-deepset-regression). If your goal is running a third-party embedding through the same configs, the input contract is specified in [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models).