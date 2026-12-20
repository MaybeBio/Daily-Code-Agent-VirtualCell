

This page covers everything you need to place on disk before running any BrainBeacon inference or analysis: the two **pretrained checkpoints** (downloaded from Zenodo), the **prior knowledge assets** (shipped with the repository), and the **AnnData input files** you prepare yourself. By the end you will have a verified directory layout, know which filenames must never change, and understand how the code resolves every path at runtime.

![overview](https://github.com/ChengmingZhang-CAS/BrainBeacon/blob/main/docs/_static/overview.png?raw=true)

*Overview of the BrainBeacon pretraining corpus, dual-stage architecture, and downstream applications — the two checkpoints you will download correspond to the intra-cell Transformer (Stage 1) and the inter-cell Transformer (Stage 2) shown here.*

Sources: [README.md](/README.md#L18-L23), [pretrained/README.md](/pretrained/README.md#L1-L15)

## Why Two Checkpoints (and One Dictionary)

BrainBeacon is a **dual-stage foundation model**, so "pretrained weights" means two separate `.pt` files (PyTorch checkpoint archives) rather than one: a **Stage 1 molecular encoder checkpoint** that models transcriptional dependencies *inside* each cell, and a **Stage 2 inter-cell spatial model checkpoint** that models spatial relationships *between* cells in a tissue slice. Inference always loads both — the notebook tutorials construct one path per stage and fail fast if either file is missing. A third asset, the **gene dictionary** `prior_knowledge/gene_dict.h5ad`, is not a weight at all: it maps genes to token IDs, homology groups, and gene types during tokenization, and unlike the checkpoints it ships directly with the Git repository.

The diagram below shows how the three asset streams converge on the pipeline entry point `run_brainbeacon_pipeline`:

```mermaid
flowchart LR
    subgraph DL["One-time download"]
        ZEN["Zenodo record<br/>brainbeacon_pretrained_checkpoints.zip"]
    end
    subgraph SHIP["Shipped with the repository"]
        GD["prior_knowledge/gene_dict.h5ad<br/>gene token dictionary"]
        ESM["prior_knowledge/esm2_embeddings_d5120.txt<br/>ESM2 protein embeddings"]
    end
    subgraph YOU["Your data"]
        H5["data/*.h5ad<br/>raw counts + Ensembl IDs + spatial coords"]
    end
    subgraph ROOT["BrainBeacon project root"]
        PRE["pretrained/<br/>stage1_fix_step_800000.pt<br/>stage2_ep280_200.pt"]
        PIPE["run_brainbeacon_pipeline"]
    end
    ZEN -- "extract both .pt files" --> PRE
    PRE -- "checkpoint loading" --> PIPE
    GD -- "tokenization / homology" --> PIPE
    ESM -- "5120-dim protein priors" --> PIPE
    H5 -- "AnnData input" --> PIPE
```

Sources: [pretrained/README.md](/pretrained/README.md#L7-L15), [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb#L100-L116), [brainbeacon/tokenizer.py](/brainbeacon/tokenizer.py#L202-L216)

## Step 1 — Install the Package

The checkpoints are consumed by the installed `brainbeacon` package, so install it first. BrainBeacon requires **Python 3.10 or newer** and is currently distributed as a development version from GitHub. In a clean virtual environment run:

```bash
pip install git+https://github.com/ChengmingZhang-CAS/BrainBeacon.git@main
```

For local development (recommended when you plan to edit configs or follow tutorials inside the checkout), clone instead:

```bash
git clone https://github.com/ChengmingZhang-CAS/BrainBeacon.git
cd BrainBeacon
pip install -e .
```

Sources: [README.md](/README.md#L26-L44)

## Step 2 — Download the Pretrained Checkpoints

Download `brainbeacon_pretrained_checkpoints.zip` from the Zenodo draft sharing link published in the repository README, then extract the archive and place **both** checkpoint files directly in the `pretrained/` directory of your project root.

| Checkpoint file | Stage | Role |
| --- | --- | --- |
| `stage1_fix_step_800000.pt` | Stage 1 | Pretrained intra-cell molecular encoder (Transformer with `dim_model=1024`, 16 layers, 16 heads) |
| `stage2_ep280_200.pt` | Stage 2 | Pretrained inter-cell spatial model |

Two important notes for beginners: the checkpoints are **not included in the GitHub repository** because of their file sizes, so a plain `git clone` gives you an empty `pretrained/` directory until you extract the archive into it; and the Zenodo link is currently a **temporary draft sharing link** — the permanent record and DOI will replace it once the deposit is formally published, so re-check the README if a download stops working. Licensing differs between artifacts: the checkpoints are released under **CC BY 4.0**, while the source code is **MIT** licensed.

> [!TIP]
> Keep the checkpoint filenames byte-for-byte identical to the table above. The repository configuration, examples, and tutorials hardcode the exact names `stage1_fix_step_800000.pt` and `stage2_ep280_200.pt`, and renaming them is the most common cause of `FileNotFoundError` at setup time.

Sources: [pretrained/README.md](/pretrained/README.md#L1-L43), [README.md](/README.md#L55-L86), [brainbeacon/configs/stage1_config.py](/brainbeacon/configs/stage1_config.py#L1-L18)

## Step 3 — Verify the Directory Layout

After extraction, your project root should look like this (matching the layout published in `pretrained/README.md`):

```text
BrainBeacon/
├── brainbeacon/          # Python package (installed via pip or -e .)
├── pretrained/
│   ├── README.md
│   ├── stage1_fix_step_800000.pt   ← Stage 1 checkpoint
│   └── stage2_ep280_200.pt         ← Stage 2 checkpoint
├── prior_knowledge/
│   ├── gene_dict.h5ad              ← gene dictionary (shipped with repo)
│   └── esm2_embeddings_d5120.txt   ← ESM2 embeddings (shipped with repo)
└── data/                 ← your input AnnData files (you create this)
```

A quick shell check confirms both checkpoints landed in the right place:

```bash
ls pretrained/
# stage1_fix_step_800000.pt  stage2_ep280_200.pt
```

Sources: [pretrained/README.md](/pretrained/README.md#L17-L36), [README.md](/README.md#L74-L85)

## Step 4 — Confirm the Shipped Prior Knowledge Assets

The `prior_knowledge/` directory arrives populated with your clone — no download needed — but it is worth knowing what each file does, because inference will fail if the dictionary is moved or replaced.

| Asset | Consumed by | Contract |
| --- | --- | --- |
| `gene_dict.h5ad` | Tokenizer and pipeline embedding tables | Must contain `gene_id`, `homo_connect_id`, `gene_type_id` in `.var` plus per-assay mean columns (`mean_xenium`, `mean_merfish`, `mean_starmap`, `mean_slideseqv2`, `mean_stereo`) |
| `esm2_embeddings_d5120.txt` | Stage 1 ESM embedding table (`esm_emb_dim=5120`) | Protein language model priors aligned to gene tokens |

The gene dictionary is validated at load time: `normalize_gene_dict_var` raises a `ValueError` listing any missing required column, and the pipeline computes token IDs as `gene_id + n_aux` (with `n_aux = 20`), so the dictionary rows and vocabulary size `n_tokens = 92076` in the checkpoint must stay consistent — which is why you should never substitute a different `gene_dict.h5ad` for the shipped one.

Sources: [brainbeacon/tokenizer.py](/brainbeacon/tokenizer.py#L202-L216), [brainbeacon/pipeline/cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L435-L461), [brainbeacon/configs/stage1_config.py](/brainbeacon/configs/stage1_config.py#L12-L56)

## Step 5 — Prepare Your Own Input Data

BrainBeacon consumes spatial transcriptomics slices stored as **AnnData** (`.h5ad`) files. The tutorials use the human Xenium XE4 sample from Kotah et al., downloadable from [Zenodo record 15425563](https://zenodo.org/records/15425563) (`XE4.zip`); processed example data for the full pretraining corpus will also be deposited on Zenodo once finalized. Whatever dataset you choose, it must satisfy this contract — the tutorial notebook enforces each item programmatically:

| AnnData field | Requirement | Automatic fallback in tutorials |
| --- | --- | --- |
| `adata.X` | **Raw counts** (not log-normalized) | Copies `adata.layers['counts']` into `.X` when present |
| `adata.var_names` | **Ensembl gene IDs** starting with `"ENS"` | Reads `var['ensembl_id']` or `var['gene_ids']`; invalid genes dropped; duplicates removed |
| `adata.obsm['spatial']` | 2D coordinates, shape `(n_cells, ≥2)`, finite values | Rebuilds from `obs` columns `x_centroid`/`y_centroid` or `x`/`y` |
| `adata.obs[label]` (optional) | `cell_label`, `celltype_broad`, or `cell_type` | Used **only** for display and evaluation, never for inference |

The notebook also applies the same minimal QC as the tokenization pipeline — filtering cells with fewer than 3 genes and genes seen in fewer than 3 cells (`sc.pp.filter_cells(min_genes=3)`, `sc.pp.filter_genes(min_cells=3)`). The supported species and platform vocabularies below come from the configuration module and determine which auxiliary tokens your data can receive:

| Vocabulary | Accepted values |
| --- | --- |
| Species | `human`, `mouse`, `macaque`, `marmoset` |
| Technologies | `merfish`, `xenium`, `starmap`, `slideseqv2` (alias `slideseq`), `stereo` (alias `stereoseq`), `snrna` (alias `scrna`) |

> [!TIP]
> Normalization is the enemy here: BrainBeacon's tokenizer performs its own size-factor scaling internally, so feeding it log-normalized or scaled matrices silently degrades embeddings. If your file stores raw counts in `layers['counts']`, the tutorial will pick them up — otherwise double-check that `.X` holds integer-like raw counts before inference.

Sources: [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb#L7-L15), [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb#L152-L237), [brainbeacon/configs/config.py](/brainbeacon/configs/config.py#L1-L23), [brainbeacon/tokenizer.py](/brainbeacon/tokenizer.py#L38-L74), [README.md](/README.md#L57-L61)

## How Paths Are Resolved Under the Hood

There are two supported ways to point the code at your files, and understanding both prevents the classic "works in the notebook, fails in my script" problem.

**Way 1 — explicit paths (recommended for tutorials).** The notebooks build every path with `os.path.join` from a single `project_root` variable, then assert all four critical files exist before doing anything else:

```python
project_root = "/path/to/BrainBeacon"
gene_dict_path   = os.path.join(project_root, "prior_knowledge", "gene_dict.h5ad")
stage1_ckpt_path = os.path.join(project_root, "pretrained", "stage1_fix_step_800000.pt")
stage2_ckpt_path = os.path.join(project_root, "pretrained", "stage2_ep280_200.pt")

for path in [data_path, gene_dict_path, stage1_ckpt_path, stage2_ckpt_path]:
    if not os.path.exists(path):
        raise FileNotFoundError(path)
```

**Way 2 — the `resolve_path` fallback chain (used by the config system).** When a path key is not supplied explicitly, `resolve_path` falls back to the module-level `DEFAULT_PATHS` dictionary:

| `DEFAULT_PATHS` key | Purpose |
| --- | --- |
| `PRETRAIN_DIR` | Directory containing the Stage 1 / Stage 2 checkpoints |
| `PRIOR_DIR` | Directory containing `gene_dict.h5ad` and ESM2 embeddings |
| `GENE_DICT_PATH` | Full path to the gene dictionary |
| `ESM_EMBED_PATH` | ESM2 embedding file (5120-dimensional) |
| `GENE_LOOKUP_DIR` | Auxiliary gene lookup tables |
| `DATA_PATH` | Pretraining corpus location (only needed for pretraining) |
| `BASE_DIR` | Project root used to derive the paths above |

> [!TIP]
> The shipped `DEFAULT_PATHS` values are absolute paths from the authors' compute cluster (e.g. `/raid/zhangchengming/BrainBeacon-master/pretrained`), not portable locations. On your own machine, always supply explicit paths as in Way 1 — or pass a `path_dict` override to `resolve_path` — rather than assuming the defaults will resolve.

Sources: [brainbeacon/configs/config.py](/brainbeacon/configs/config.py#L34-L65), [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb#L100-L133)

## Sanity Check Before Inference

A complete setup passes this checklist, which mirrors what the tutorial executes on first run:

```mermaid
flowchart TD
    A["Start: fresh clone"] --> B{"pretrained/ contains<br/>both .pt files?"}
    B -- No --> B1["Download Zenodo zip,<br/>extract into pretrained/"]
    B1 --> B
    B -- Yes --> C{"prior_knowledge/gene_dict.h5ad<br/>present and untouched?"}
    C -- No --> C1["Restore shipped file"]
    C1 --> C
    C -- Yes --> D{"Input .h5ad has raw counts,<br/>ENS var_names, obsm['spatial']?"}
    D -- No --> D1["Fix AnnData contract<br/>(see table above)"]
    D1 --> D
    D -- Yes --> E["run_brainbeacon_pipeline<br/>ready to load checkpoints"]
```

Once every box passes, running the cell-embedding tutorial will print your project root, input data path, and output directory before loading the model — a final human-readable confirmation that all three asset streams are wired correctly.

Sources: [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb#L125-L133), [brainbeacon/pipeline/cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L16-L22)

## Troubleshooting Setup Problems

| Symptom | Root cause | Fix |
| --- | --- | --- |
| `FileNotFoundError` on `stage1_ckpt_path` / `stage2_ckpt_path` | Checkpoint archive not extracted, or files placed outside `pretrained/` | Re-extract `brainbeacon_pretrained_checkpoints.zip` and move both `.pt` files into `pretrained/` |
| Checkpoint present but `FileNotFoundError` persists | Checkpoint was renamed (e.g. added a version suffix) | Restore the exact filenames `stage1_fix_step_800000.pt` and `stage2_ep280_200.pt` |
| `ValueError: gene_dict is missing required columns: ...` | Substituted or edited gene dictionary | Use the shipped `prior_knowledge/gene_dict.h5ad` (requires `gene_id`, `homo_connect_id`, `gene_type_id`) |
| `ValueError: Provide Ensembl IDs in var_names...` | Gene symbols instead of Ensembl IDs | Populate `var['ensembl_id']` or `var['gene_ids']`, or set `var_names` to `ENS...` identifiers |
| `KeyError: The input AnnData must contain obsm['spatial']...` | Missing 2D coordinates | Add `obsm['spatial']`, or provide `x_centroid`/`y_centroid` (or `x`/`y`) columns in `obs` |
| Embeddings look degraded / distributions off | Log-normalized data passed as `.X` | Load raw counts into `.X` (or store them in `layers['counts']`) |
| Config-driven script resolves to nonexistent paths | Relying on cluster-specific `DEFAULT_PATHS` | Pass explicit paths or a `path_dict` override as shown in the path-resolution section |

Sources: [pretrained/README.md](/pretrained/README.md#L14-L15), [brainbeacon/tokenizer.py](/brainbeacon/tokenizer.py#L202-L216), [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb#L198-L237), [brainbeacon/configs/config.py](/brainbeacon/configs/config.py#L34-L65)

## Where to Go Next

With weights, prior knowledge, and input data in place, continue through the catalog in this order:

1. **[Tutorial Notebooks Guide](4-tutorial-notebooks-guide)** — a guided tour of the runnable notebooks that consume exactly the assets you just set up.
2. **[Tokenization Pipeline](6-tokenization-pipeline)** — how your AnnData becomes tokens, and where `gene_dict.h5ad` is applied.
3. **[Prior Knowledge: Homology and ESM2 Embeddings](8-prior-knowledge-homology-and-esm2-embeddings)** — deep dive into the `prior_knowledge/` assets you verified in Step 4.
4. **[Cell and Gene Embedding Pipelines](13-cell-and-gene-embedding-pipelines)** — the `run_brainbeacon_pipeline` call that loads your two checkpoints and produces embeddings.

If you later need batch inference across many `.h5ad` files, the YAML-driven config (`bb_inference_batch_example.yaml`) supports single paths, explicit lists, and parent-directory discovery with template placeholders — see **[Configuration System Reference](19-configuration-system-reference)**.
