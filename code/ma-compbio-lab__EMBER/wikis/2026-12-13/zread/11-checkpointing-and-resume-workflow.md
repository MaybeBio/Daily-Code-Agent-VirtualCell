

Long pretraining runs — the base recipe trains for 100 epochs over 250K cells — inevitably get interrupted. EMBER's checkpointing system is designed around two goals: **exact resumability** (an interrupted run continues as if it never stopped, down to the random number generator states) and **self-describing artifacts** (a checkpoint carries enough metadata to reconstruct and run the model for inference without any external configuration). This page covers the on-disk artifact layout, what goes inside a checkpoint file, the save cycle driven by the `milestone.txt` pointer, the resume mechanics in `PretrainTrainer`, and the separate inference-side loading path in `ember/checkpoint.py`.

## Checkpoint Directory Layout and Artifacts

Every pretraining run writes all of its durable artifacts into a single directory, `checkpoints/<name>/`, derived from the run's `name` config key. A run of `ember_base` therefore produces `checkpoints/ember_base/` containing up to six kinds of files: periodic checkpoint archives, a pointer file naming the newest archive, a frozen copy of the resolved Hydra config, the gene vocabulary, and two CSV loss-curve logs. This directory is simultaneously the **resume source** (for `PretrainTrainer`) and the **distribution unit** (the released model on the Hugging Face Hub ships as `ember_base.pt` plus its `config.yaml` from this same layout).

| Artifact | Written by | Purpose |
|---|---|---|
| `checkpoint_epoch_N.pt` | `save_checkpoint(epoch)`, every `save_epoch_freq` epochs | Full training state archive (model, optimizer, scheduler, RNG, metadata) |
| `milestone.txt` | `save_checkpoint`, after each archive | Single-line pointer naming the newest checkpoint file |
| `config.yaml` | First save only | Resolved full Hydra config, frozen next to the checkpoints |
| `gene_vocab.tsv` | First save only | `index\tgene_name` vocabulary dump |
| `log_train.csv` / `log_val.csv` | Every optimizer step / validation | Loss curves; **appended** on resume, overwritten on fresh runs |

Sources: [trainer.py](ember/trainer.py#L154-L163), [trainer.py](ember/trainer.py#L183-L186), [trainer.py](ember/trainer.py#L101-L110), [ember_base.yaml](configs/pretrain/ember_base.yaml#L14-L18), [README.md](README.md#L78-L80)

## Anatomy of a Checkpoint File

Each `checkpoint_epoch_N.pt` is a PyTorch archive built by `PretrainTrainer.save_checkpoint` on the main process only (rank 0 in multi-GPU runs; other ranks no-op). Beyond the obvious model and optimizer states, the archive embeds everything needed to resume training *or* to run inference in a fresh process — including a full RNG triplet (Python `random`, NumPy, and PyTorch CPU generators) and two self-describing metadata blocks.

| Key | Type | Content |
|---|---|---|
| `epoch` | `int` | The epoch just completed; resume restarts at `epoch + 1` |
| `global_step` | `int` | Total optimizer steps taken (drives LR logging and W&B step numbers) |
| `model_state_dict` | dict | State dict of the **unwrapped** model (`accelerator.unwrap_model`) |
| `optimizer_state_dict` | dict | Full optimizer state, including AdamW moment tensors |
| `lr_scheduler_state_dict` | dict | Present only when a scheduler exists |
| `python_rng_state` / `numpy_rng_state` / `torch_rng_state` | tuple/array | The complete RNG state triplet for deterministic continuation |
| `gene_to_idx` | dict | Gene symbol → model index vocabulary |
| `num_genes` | `int` | Vocabulary size |
| `model_config` | dict | `EmberModel.model_config()` — constructor kwargs for standalone reconstruction |
| `data_config` | dict | The resolved `data` config section, needed to tokenize cells identically at inference |

The `model_config` block is produced introspectively: instead of storing a copy of the config file, the model derives its own constructor kwargs from live module internals — `num_layers` from `len(self.blocks)`, `num_heads` from `blocks[0].attn.num_heads`, `mlp_ratio` from `blocks[0].mlp.fc1.out_features / embed_dim`, dropout probabilities from the actual `nn.Dropout` modules, and the graph projection dimension from `graph_proj[0].out_features`. This guarantees the recorded architecture always matches the serialized weights, even if CLI overrides changed hyperparameters mid-development.

Sources: [trainer.py](ember/trainer.py#L150-L186), [model.py](ember/model.py#L323-L342)

## The Save Cycle and Milestone Pointer

Checkpoint saving is **epoch-granular**: inside `fit`, after each epoch completes (and after the early-stopping check), the trainer saves whenever `epoch % save_epoch_freq == 0`. The default recipe saves every epoch; the smoke test and the no-graph ablation save every 10. On the first successful save, the trainer also freezes `config.yaml` and `gene_vocab.tsv` into the results directory — later saves skip these writes if the files already exist.

The design's key mechanism is the **milestone pointer**: rather than tracking "latest" by filesystem timestamps, `save_checkpoint` writes the archive under its epoch-stamped name and then overwrites the single-line `milestone.txt` with that filename. Resume logic never globs or guesses — it reads the pointer and opens exactly one file. This makes the "current" checkpoint an explicit, inspectable fact of the directory: to roll back to an older epoch, you edit one line in a text file.

```mermaid
flowchart LR
    subgraph P["Pretraining loop (fit)"]
        T["PretrainTrainer"] -- "epoch % save_epoch_freq == 0<br/>(main process only)" --> S["torch.save<br/>checkpoint_epoch_N.pt"]
        S --> M["overwrite milestone.txt<br/>with checkpoint_epoch_N.pt"]
    end
    S --> L
    subgraph I["Later processes"]
        M -- "resume" --> R["PretrainTrainer._load_checkpoint"]
        S -- "inference" --> L["load_checkpoint<br/>(ember/checkpoint.py)"]
        L --> E["extract_embeddings.py"]
    end
```

Sources: [trainer.py](ember/trainer.py#L325-L326), [trainer.py](ember/trainer.py#L183-L186), [ember_base.yaml](configs/pretrain/ember_base.yaml#L54), [overfit_smoke.yaml](configs/pretrain/overfit_smoke.yaml#L24-L28), [ember_nograph.yaml](configs/pretrain/ember_nograph.yaml#L22-L25)

## Resume Mechanics: From milestone.txt to a Running Loop

Resume is controlled by one config flag, `training.load_from_checkpoint` (default `true` for `ember_base`), which `pretrain.py` forwards into the trainer constructor. Because the flag defaults to on, re-running `python pretrain.py` in a directory that already contains checkpoints **automatically continues** the previous run; passing `training.load_from_checkpoint=true` on the CLI (as shown in the README) is only necessary for configs where it defaults to off, such as `overfit_smoke`.

The restoration sequence in `__init__` follows a deliberate ordering. First, `_load_checkpoint` reads `milestone.txt`, loads the archive onto CPU, and restores the model, optimizer, `global_step`, all three RNG states, and computes `start_epoch = checkpoint["epoch"] + 1`. Only *then* is the `Accelerator` constructed and the model, optimizer, and dataloaders prepared — and the LR scheduler's state is loaded into the scheduler *after* `accelerator.prepare` wraps it. If `milestone.txt` is missing, or the file it names is missing, the trainer prints a message and falls back gracefully to a fresh run at epoch 0 rather than crashing.

```mermaid
flowchart TD
    A["PretrainTrainer.__init__"] --> B{"training.load_from_checkpoint?"}
    B -- "false" --> C["start_epoch = 0<br/>global_step = 0"]
    B -- "true" --> D{"milestone.txt exists?"}
    D -- "no" --> C
    D -- "yes" --> E{"checkpoint file<br/>named in pointer exists?"}
    E -- "no" --> C
    E -- "yes" --> F["torch.load onto CPU<br/>restore model, optimizer,<br/>RNG triplet, global_step"]
    F --> G["start_epoch = epoch + 1"]
    C --> H["Accelerator created<br/>model / optimizer / loaders prepared"]
    G --> H
    H --> I{"scheduler present and<br/>lr_scheduler_state_dict in archive?"}
    I -- "yes" --> J["scheduler.load_state_dict"]
    I -- "no" --> K["fit: range(start_epoch, epochs)"]
    J --> K
```

Sources: [trainer.py](ember/trainer.py#L64-L82), [trainer.py](ember/trainer.py#L121-L148), [pretrain.py](pretrain.py#L168-L182), [ember_base.yaml](configs/pretrain/ember_base.yaml#L57), [README.md](README.md#L70-L73)

## Resume Semantics: What Is and Is Not Restored

The restored state is **epoch-level**, not batch-level. Everything that defines the trajectory *between* epoch boundaries — parameters, optimizer moments, learning-rate schedule position, step counter, and the RNG streams that determine data shuffling and any stochastic sampling — is captured exactly. What is deliberately *not* captured is the position inside a partially completed epoch: an interrupted epoch restarts from its beginning, and the dataloader iterator state is not serialized.

| Restored exactly | Not restored |
|---|---|
| Model weights, optimizer moments, LR scheduler state | Position within an interrupted epoch (epoch restarts) |
| `global_step` and `start_epoch` | `best_val_loss` / early-stopping counter — `fit` re-initializes `best_val_loss` to infinity on every call, so patience resets at the resume point |
| Python, NumPy, and PyTorch CPU RNG states | CUDA-side sampler state beyond the CPU generators |
| Gene vocabulary and both metadata blocks (re-embedded in every archive) | Any checkpoint for the "best" validation epoch — early stopping breaks the loop but never triggers a save, so `milestone.txt` always names the most recent *periodic* save |

Two consequences follow from this table. First, the best-epoch checkpoint does not exist as a distinct artifact: if you need the model from the best validation epoch rather than the latest one, save a copy of the relevant `checkpoint_epoch_N.pt` before resuming past it, or cross-reference `log_val.csv` (which records per-epoch validation losses) with the saved epoch stamps. Second, CSV logging is resume-aware: `_open_log` appends to existing logs only when `start_epoch > 0`, and otherwise overwrites — so a resumed run's loss curves continue the original files, while a fresh run cleanly restarts them.

> [!TIP]
> When resuming, early-stopping patience restarts from zero because `best_val_loss` resets to infinity in `fit`. A run stopped at epoch 40 with patience 20 gets a fresh 20-epoch patience budget after resuming — useful for extending converged runs, but it means the effective stopping point is not invariant under interruptions.

Sources: [trainer.py](ember/trainer.py#L296-L326), [trainer.py](ember/trainer.py#L286-L294), [trainer.py](ember/trainer.py#L101-L110), [trainer.py](ember/trainer.py#L139-L146)

## Loading Checkpoints for Inference

The inference path lives in a separate module, `ember/checkpoint.py`, because its requirements are the opposite of resume: it must reconstruct a working model from a single `.pt` file in a fresh process, with no Hydra context. `load_checkpoint(path, device, random_init=False)` does exactly this — it builds an `EmberModel` from the embedded `model_config` metadata, loads the weights with `strict=True`, moves to the target device in eval mode, and returns `(model, gene_to_idx, data_cfg, run_name)`. The `data_config` block is the crucial companion: `extract_embeddings.py` uses it to tokenize new cells with the same `context_length`, `zero_genes`, and `log1p` settings the model was trained with, which is what makes embeddings extracted downstream comparable to the pretraining distribution.

The module also implements a **loud-failure compatibility gate** for checkpoints produced by the original research codebase (detected by the presence of a `loss_type` key in `model_config`). Such archives are accepted only if their configuration matches the exact released recipe — `loss_type: mse`, no cell-type/tissue/CLS auxiliary losses, no unit-sphere embeds, no output projection — with additional graph-head requirements (`infonce` type, linear projection + MLP) enforced when the graph loss was active. Anything outside this whitelist raises a descriptive `ValueError` rather than loading silently-mismatched weights. For research-codebase archives, which lack an embedded `data_config`, the loader falls back to reading `config.yaml` from the checkpoint's parent directory — the same file the trainer freezes at first save; if neither source exists, it fails with `FileNotFoundError`. Passing `random_init=True` skips weight loading entirely, instantiating the architecture with fresh parameters for baseline comparisons.

| Concern | Training resume (`_load_checkpoint`) | Inference load (`load_checkpoint`) |
|---|---|---|
| Locates archive via | `results_dir/milestone.txt` pointer | Explicit path argument |
| Restores | Model + optimizer + scheduler + RNG + step/epoch counters | Model weights only, eval mode |
| Discovers data/tokenization config | Not needed (dataloader built from live config) | Embedded `data_config`, else `config.yaml` beside the archive |
| Validates compatibility | Implicit (strict `load_state_dict`) | Explicit legacy whitelist, raises on mismatch |
| `strict=True` load | Yes | Yes (`strict=True`, unless `random_init=True`) |

Sources: [checkpoint.py](ember/checkpoint.py#L72-L110), [checkpoint.py](ember/checkpoint.py#L13-L28), [checkpoint.py](ember/checkpoint.py#L31-L69), [extract_embeddings.py](extract_embeddings.py#L113-L143), [README.md](README.md#L53-L55)

## Configuration Reference

All checkpoint behavior is driven by a handful of Hydra keys in the `paths` and `training` sections. The three shipped recipes illustrate the intended policy space: `ember_base` auto-resumes and saves every epoch for maximal interruption safety; `ember_nograph` disables auto-resume and saves every 10 epochs for a long clean ablation run; `overfit_smoke` disables resume entirely since each invocation is expected to start from scratch.

| Config key | `ember_base` | `overfit_smoke` | `ember_nograph` | Effect |
|---|---|---|---|---|
| `paths.results_dir` | `${root}/checkpoints/${name}` | inherited | inherited | Directory receiving all artifacts |
| `training.load_from_checkpoint` | `true` | `false` | `false` | Auto-resume from `milestone.txt` if present |
| `training.save_epoch_freq` | `1` | `10` | `10` | Checkpoint cadence in epochs |
| `training.epochs` | `100` | `30` | `250` | Upper bound of the epoch loop |
| `training.early_stopping_patience` | `25` | inherited | `99999` (disabled) | Stops the loop early (no final save on break) |
| `name` | `ember_base` | `overfit_smoke` | `ember_nograph` | Selects the checkpoint subdirectory |

Sources: [ember_base.yaml](configs/pretrain/ember_base.yaml#L14-L18), [ember_base.yaml](configs/pretrain/ember_base.yaml#L49-L58), [overfit_smoke.yaml](configs/pretrain/overfit_smoke.yaml#L24-L28), [ember_nograph.yaml](configs/pretrain/ember_nograph.yaml#L22-L25)

> [!TIP]
> The scheduler state is restored *after* `accelerator.prepare` wraps it, not before. If you extend `PretrainTrainer`, preserve this ordering — restoring into a scheduler before `Accelerator` preparation can target the wrong object, while the current code loads the state dict into the fully prepared scheduler instance.

## Where to Go Next

The checkpoint workflow sits at the junction of three neighboring concerns in this documentation. Upstream, the config keys above are defined and resolved by the Hydra system covered in [Hydra Configuration Reference](10-hydra-configuration-reference), and the training loop that *calls* `save_checkpoint` is dissected in [Training Loop and Trainer Design](9-training-loop-and-trainer-design). To obtain the released `ember_base.pt` rather than training your own, see [Downloading Data and Checkpoints](3-downloading-data-and-checkpoints). Downstream, the consumer side of `load_checkpoint` — turning a checkpoint into per-gene embedding pickles — is walked through in [Extracting Contextual Gene Embeddings](4-extracting-contextual-gene-embeddings), with the exact pickle format documented in [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models). The released checkpoint owes its `strict=True` loadability to the module naming conventions established in [Architecture Overview](5-architecture-overview), and continuing past this page leads into the evaluation framework at [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits).
