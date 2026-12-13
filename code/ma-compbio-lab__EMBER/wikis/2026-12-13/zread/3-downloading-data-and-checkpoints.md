

EMBER deliberately keeps its repository small: everything needed to *run* the model that is large (the released checkpoint, 250K-cell training corpora, benchmark control cells, task atlases, precomputed embeddings) lives in a single data release on the Hugging Face Hub and is fetched on demand by one script. This page explains that download system — the five components, where each file lands locally, and the contract the released checkpoint follows — so you can assemble exactly the assets your workflow needs and nothing more.

![EMBER overview](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/overview.png?raw=true)

Sources: [README.md](README.md#L42-L46), [scripts/download_data.sh](scripts/download_data.sh#L1-L9)

## The Two-Channel Asset Strategy

EMBER distributes assets through two channels. **Channel 1 — git-tracked** files ship with the clone: the 10-cell `cxg_overfit.h5ad` smoke-test input, the STRING PPI edge list under `graphs/`, and all benchmark split definitions (`tasks/*/*_split.json`, `genes_eval.txt`, `drug_lookup.csv`). **Channel 2 — the Hugging Face dataset `NickDST/EMBER-data`** holds everything too large or too bulky for git: the model checkpoint, the two 250K-cell CELLxGENE corpora, per-task control-cell files, task atlases, and the precomputed embedding pickles from the paper. The split is clean — a fresh clone is immediately runnable for the smoke test, while heavyweight assets arrive only when requested.

Sources: [data/README.md](data/README.md#L3-L4), [README.md](README.md#L61-L63)

The following diagram shows how the single download entry point routes each Hub component to its local destination and which script consumes it:

```mermaid
flowchart LR
    subgraph HUB["Hugging Face Hub — dataset NickDST/EMBER-data"]
        CP["checkpoints/ember_base/*"]
        PT["data/cxg_250K_train.h5ad<br/>data/cxg_250K_val.h5ad"]
        CT["data/controls/*.h5ad"]
        TK["tasks/*/<task> atlases"]
        EM["gene_embeddings/*/*.pkl"]
    end
    DL["scripts/download_data.sh<br/>hf download --include ..."]
    subgraph LOCAL["Local repository layout"]
        CKPT["checkpoints/ember_base/"]
        DATA["data/"]
        TASKS["tasks/&lt;task&gt;/"]
        EMB["embeddings/*.pkl (symlinks)"]
    end
    CONS["pretrain.py · extract_embeddings.py · evaluate.py"]
    CP -- "checkpoint" --> DL
    PT -- "pretrain" --> DL
    CT -- "controls" --> DL
    TK -- "tasks" --> DL
    EM -- "embeddings" --> DL
    DL --> CKPT
    DL --> DATA
    DL --> TASKS
    DL --> EMB
    CKPT --> CONS
    DATA --> CONS
    TASKS --> CONS
    EMB --> CONS
```

Sources: [scripts/download_data.sh](scripts/download_data.sh#L15-L27), [README.md](README.md#L7-L17)

## The Download Script: One Entry Point, Five Components

`scripts/download_data.sh` is a thin, auditable wrapper around the `hf download` CLI from `huggingface_hub` (the same tool installed by `./install.sh` as part of the pinned environment). You pass one or more **component names** as arguments, and the script loops over them, mapping each name to a remote path pattern in `NickDST/EMBER-data` plus a local destination directory. Omitting arguments runs the default set `checkpoint controls tasks` — the minimal bundle for extracting your own embeddings and running evaluation, deliberately excluding the ~4 GB pretraining corpora.

```bash
./scripts/download_data.sh checkpoint controls tasks   # default: everything but pretraining data
./scripts/download_data.sh pretrain                    # cxg_250K_{train,val}.h5ad (~4 GB)
./scripts/download_data.sh embeddings                  # precomputed embeddings from the paper (~1 GB)
```

Sources: [scripts/download_data.sh](scripts/download_data.sh#L8-L17), [README.md](README.md#L47-L51)

The component table below is the authoritative map of the release. Use it to decide your download before spending disk space:

| Component | Remote contents | Lands at local path | Approx. size | Needed for |
|---|---|---|---|---|
| `checkpoint` | `ember_base.pt` + `config.yaml` + `gene_vocab.tsv` | `checkpoints/ember_base/` | model weights | embedding extraction |
| `pretrain` | `data/cxg_250K_train.h5ad`, `data/cxg_250K_val.h5ad` | `data/` | ~4 GB | pretraining |
| `controls` | `data/controls/*.h5ad` — control cells for each benchmark's cell lines | `data/controls/` | small | embedding extraction |
| `tasks` | task CSVs / atlases | `tasks/<task>/` | small–medium | evaluation |
| `embeddings` | `gene_embeddings/{ember,baselines}/*.pkl`, linked into `embeddings/` | `embeddings/` (symlinks) | ~1 GB | evaluation without extraction |

Sources: [README.md](README.md#L53-L59), [scripts/download_data.sh](scripts/download_data.sh#L19-L30)

One component deserves special attention: `embeddings` downloads the paper's precomputed Ember and baseline pickles and then **symlinks** each file into `embeddings/<name>.pkl`. This is not cosmetic — `evaluate.py` reads embeddings from `embeddings/<embed_name>.pkl`, so the symlink step is what makes names like `ember_base_lincs` or `scgpt_pan_cancer_lincs` instantly usable as `embed_name=` arguments without any manual path wiring.

> [!TIP]
> The symlink filenames created by the `embeddings` component are exactly the `embed_name` values consumed by `evaluate.py`. If you later add your own pickle, name the file identically to the `embed_name` you plan to pass and it drops into the same evaluation path with zero configuration.

Sources: [scripts/download_data.sh](scripts/download_data.sh#L25-L27), [README.md](README.md#L111-L116)

## Where Files Land: The Local Layout Contract

Every downloaded path is relative to the **repo root**, because both the pretraining and evaluation configs resolve `root` to the directory you launch from (`${hydra:runtime.cwd}`). The configs then compose concrete asset paths from it — for example, pretraining expects `${root}/data/cxg_250K_train.h5ad`, `${root}/data/cxg_250K_val.h5ad`, and the git-tracked graph at `${root}/graphs/9606.filtered_800_adaptive_gene_symbols.csv`. Since the download script `cd`s to the repo root before downloading, running it from anywhere produces the exact layout the configs assume. If you launch training from a different directory, override `root=/abs/path/to/Ember` on the CLI.

Sources: [configs/eval/paths.yaml](configs/eval/paths.yaml#L1-L4), [configs/pretrain/ember_base.yaml](configs/pretrain/ember_base.yaml#L14-L18), [configs/pretrain/paths.yaml](configs/pretrain/paths.yaml#L1-L4)

The `controls` component delivers one control-cell file per benchmark family. Each file is the *reference context* for that task's embeddings — extraction groups cells by the appropriate `obs` column (cell line, Cellosaurus id, DepMap id) and averages per-gene outputs across the group:

| Downloaded control file | Used by | Contents |
|---|---|---|
| `{K562,Jurkat,HepG2,RPE1}_controls.h5ad` | `pert-response-*` extraction | non-targeting controls of the four Perturb-seq lines; symbols in `var['gene_name']` |
| `hap1_controls.h5ad` | `genetic-interaction` extraction | HAP1 control cells; `var_names` are symbols |
| `lincs_cellline_controls.h5ad` | `lincs-unseen-drugs` extraction | A549/MCF7 (sci-Plex vehicle), A375, HT-29 controls; `obs['ach']` = DepMap id |
| `tahoe_controls.h5ad` | `tahoe-unseen-drugs` extraction | Tahoe-100M plate-12 DMSO cells; `obs['cell_line']` = Cellosaurus id |

Sources: [data/README.md](data/README.md#L8-L14)

Two invariants hold across every downloaded `.h5ad`: all control files store **raw UMI counts** in `.X`, and it is `extract_embeddings.py` — not you — that applies the model's own CP10K + log1p normalisation before tokenisation. Pre-normalising these files yourself would silently corrupt embedding extraction, so treat the downloaded matrices as read-only inputs.

Sources: [data/README.md](data/README.md#L16-L18)

The `tasks` component fills the missing half of each benchmark directory. The split definitions, landmark-gene lists, and drug lookups are already in git; what arrives via download is the heavyweight expression atlas. For example, `lincs-unseen-drugs` gains its `atlas.h5ad` (1088 cell-line × drug contrasts × 964 landmark genes) directly beside the git-tracked split JSONs, with no path edits needed.

Sources: [tasks/lincs-unseen-drugs/README.md](tasks/lincs-unseen-drugs/README.md#L14-L24)

## The Released Checkpoint and Its Contract

The `checkpoint` component downloads a **bundle**, not a lone weight file: `checkpoints/ember_base/` contains `ember_base.pt` (model weights + `model_config` + `gene_to_idx` vocabulary), a sibling `config.yaml` (the full training run configuration), and `gene_vocab.tsv`. The directory structure is part of the contract — keep the bundle intact after download.

Sources: [scripts/download_data.sh](scripts/download_data.sh#L21), [README.md](README.md#L55), [ember/checkpoint.py](ember/checkpoint.py#L72-L87)

Loading is handled by `ember/checkpoint.py::load_checkpoint`, which reconstructs the `EmberModel` from the checkpoint's `model_config`, loads the state dict with `strict=True` (any architecture mismatch fails loudly), and returns the gene vocabulary plus the **data configuration** — the tokenisation settings (context length, `zero_genes`, `log1p`, …) that extraction must reuse to see new cells exactly as pretraining saw them. Crucially, that data configuration is read from `config.yaml` *next to* the `.pt` file; the loader walks to `checkpoint_path.parent` to find it.

> [!TIP]
> Never move `ember_base.pt` out of its downloaded folder. If `config.yaml` is missing from the same directory and the checkpoint carries no embedded `data_config`, `load_checkpoint` raises `FileNotFoundError` — "cannot determine how to tokenise cells" — and inference cannot start.

Sources: [ember/checkpoint.py](ember/checkpoint.py#L88-L110)

The loader also serves as a guard rail against incompatible artifacts: checkpoints produced by the original research codebase (identified by a `loss_type` key in `model_config`) are checked against a fixed allowlist of supported settings, and anything deviating — alternate losses, output projections, non-default architectures — raises a descriptive `ValueError` instead of silently producing wrong embeddings. The released `ember_base.pt` passes all checks, so this only matters if you try to load third-party or historical checkpoints.

Sources: [ember/checkpoint.py](ember/checkpoint.py#L11-L28), [ember/checkpoint.py](ember/checkpoint.py#L36-L47)

## What Do You Actually Need? Minimal Download Recipes

The component design means you download only what your goal requires. Match your intent to the recipe:

| Goal | Command | Assets touched | Notes |
|---|---|---|---|
| Smoke test the install | *(no download needed)* | git-tracked `data/cxg_overfit.h5ad` | `python pretrain.py --config-name overfit_smoke` runs on CPU in ~1 min |
| Extract your own embeddings | `./scripts/download_data.sh checkpoint controls` | `checkpoints/ember_base/` + `data/controls/` | the default component set |
| Evaluate the paper's numbers directly | `./scripts/download_data.sh embeddings` | `embeddings/*.pkl` (symlinks) | ~1 GB, skips extraction entirely |
| Reproduce evaluation from scratch | `./scripts/download_data.sh` (default) | checkpoint + controls + task atlases | extraction + evaluation pipeline |
| Re-pretrain from the public corpora | `./scripts/download_data.sh pretrain` | `data/cxg_250K_{train,val}.h5ad` | ~4 GB; graph is already in git |

Sources: [configs/pretrain/overfit_smoke.yaml](configs/pretrain/overfit_smoke.yaml#L1-L15), [README.md](README.md#L47-L59)

## Step-by-Step Workflow and Troubleshooting

The complete download workflow, from environment setup to first consumed asset:

```mermaid
flowchart TD
    A["./install.sh<br/>(uv sync — installs hf CLI)"] --> B["source .venv/bin/activate"]
    B --> C{"Choose components<br/>for your goal"}
    C -->|Extract embeddings| D["./scripts/download_data.sh checkpoint controls"]
    C -->|Evaluate paper embeddings| E["./scripts/download_data.sh embeddings"]
    C -->|Re-pretrain| F["./scripts/download_data.sh pretrain"]
    D --> G["Verify: checkpoints/ember_base/<br/>ember_base.pt + config.yaml + gene_vocab.tsv"]
    E --> H["Verify: embeddings/*.pkl symlinks resolve"]
    F --> I["Verify: data/cxg_250K_{train,val}.h5ad present"]
    G --> J["Ready for extraction / evaluation"]
    H --> J
    I --> J
```

Sources: [install.sh](install.sh#L12-L16), [scripts/download_data.sh](scripts/download_data.sh#L19-L31)

Common failure modes and their fixes:

| Symptom | Root cause | Fix |
|---|---|---|
| `hf: command not found` | Virtual environment not activated, or install skipped | Run `./install.sh`, then `source .venv/bin/activate` |
| `Unknown component: <name>` | Typo in a component argument | Use only `checkpoint pretrain controls tasks embeddings` |
| `FileNotFoundError: ... no config.yaml beside it` | `.pt` moved out of `checkpoints/ember_base/` | Restore the bundle; loader reads `config.yaml` from the checkpoint's parent directory |
| `ValueError: Checkpoint uses <key>=...` | Non-released / legacy research-codebase checkpoint | Download the official `checkpoint` component instead |
| Config paths not resolving after download | Launched from a directory other than the repo root | Override `root=/abs/path/to/Ember` on the CLI |

Sources: [scripts/download_data.sh](scripts/download_data.sh#L28), [ember/checkpoint.py](ember/checkpoint.py#L40-L44), [ember/checkpoint.py](ember/checkpoint.py#L104-L108), [configs/pretrain/paths.yaml](configs/pretrain/paths.yaml#L1-L4)

## Where to Go Next

With assets on disk, the natural progression through the catalog is: run the environment smoke test from [Quick Start](2-quick-start), then turn the downloaded checkpoint and control cells into embedding pickles with [Extracting Contextual Gene Embeddings](4-extracting-contextual-gene-embeddings). To go deeper on what you just downloaded: [Checkpointing and Resume Workflow](11-checkpointing-and-resume-workflow) covers how training writes checkpoint bundles, [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits) explains the git-tracked split files and downloaded atlases in detail, and [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models) shows how to substitute your own pickles for the downloaded ones.
