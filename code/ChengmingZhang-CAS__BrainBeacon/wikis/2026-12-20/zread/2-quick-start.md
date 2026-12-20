

This page gets you from a clean Python environment to your first BrainBeacon cell embeddings in five steps: install the package, download the pretrained checkpoints, verify the installation, prepare an AnnData object, and run the two-stage inference pipeline. It is written for beginners — every command and code block below is drawn directly from the repository's own README, tutorial notebook, and source code.

![BrainBeacon](https://github.com/ChengmingZhang-CAS/BrainBeacon/blob/main/docs/_static/logo_long.png?raw=true)

BrainBeacon is a cross-species foundation model for single-cell–resolved brain spatial transcriptomics. It provides unified cell embeddings that you can use immediately for clustering, visualization, and annotation — without training anything yourself. The high-level data flow you are about to run looks like this:

```mermaid
flowchart LR
    subgraph S1["Stage 1 — Intra-cell modeling"]
        A["AnnData input<br/>(raw counts + Ensembl IDs + spatial coords)"] --> B["Tokenization"]
        B --> C["Pretrained encoder<br/>→ bb_emb (1024-d)"]
    end
    subgraph S2["Stage 2 — Inter-cell modeling"]
        C --> D["CellFormer spatial context"]
        D --> E["X_emb (512-d)"]
    end
    E --> F["Clustering / UMAP /<br/>label transfer / perturbation"]
```

Sources: [README.md](/README.md#L8-L28), [docs/index.md](/docs/index.md#L11-L15)

## Prerequisites

Before starting, confirm your system meets the following requirements. BrainBeacon is a development-stage package distributed from GitHub — it is not yet on PyPI. The tutorial notebook itself was executed on a Tesla V100-SXM2-16GB GPU, and a CUDA-capable GPU is recommended for full-size samples, though the code falls back to CPU automatically.

| Requirement | Minimum version / value | Why it matters |
|---|---|---|
| Python | **3.10 or newer** | Enforced by `requires-python = ">=3.10"` in the package metadata |
| PyTorch | `torch>=2.0` | Model runtime; CUDA recommended |
| Scanpy / AnnData | `scanpy>=1.9`, `anndata>=0.11` | Reading and validating `.h5ad` inputs |
| Scientific stack | `numpy>=1.24`, `scipy>=1.10`, `scikit-learn>=1.2`, `umap-learn>=0.5` | Tokenization and downstream analysis |
| Hardware | CUDA GPU recommended | Tutorial example: 123,298 cells × 266 genes on a V100-16GB |

Sources: [pyproject.toml](/pyproject.toml#L9-L33), [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb)

## Step 1: Install BrainBeacon

Install the latest development version directly from the GitHub `main` branch. The maintainers recommend a **clean virtual environment** to avoid dependency conflicts with the large scientific stack.

```bash
pip install git+https://github.com/ChengmingZhang-CAS/BrainBeacon.git@main
```

If you plan to modify the code or run the bundled notebooks, clone the repository and install in editable mode instead — the tutorials are designed to be run "from a BrainBeacon checkout with its environment activated":

```bash
git clone https://github.com/ChengmingZhang-CAS/BrainBeacon.git
cd BrainBeacon
pip install -e .
```

> [!TIP]
> The editable (`pip install -e .`) install is not just for developers: it keeps the `pretrained/` and `prior_knowledge/` directories on disk next to your code, which is exactly the directory layout every tutorial and checkpoint-loading routine expects.

Sources: [docs/installation.md](/docs/installation.md#L3-L21), [README.md](/README.md#L30-L45), [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb)

## Step 2: Download the Pretrained Weights

BrainBeacon ships as **two pretrained checkpoints** plus a gene dictionary. The checkpoints are hosted as a temporary Zenodo draft archive (`brainbeacon_pretrained_checkpoints.zip`) linked from the README — the permanent DOI will replace this link once the record is formally published. The gene dictionary is already in the repository, so no download is needed for it.

| File | Stage | Role | Where it lives |
|---|---|---|---|
| `stage1_fix_step_800000.pt` | Stage 1 | Pretrained molecular (intra-cell) encoder | `pretrained/` (you place it here) |
| `stage2_ep280_200.pt` | Stage 2 | Pretrained inter-cell spatial model | `pretrained/` (you place it here) |
| `gene_dict.h5ad` | — | Gene dictionary required by Stage 1 tokenization | `prior_knowledge/` (already in repo) |

Download the zip archive, extract it, and place **both checkpoint files directly in the `pretrained/` directory**:

```text
BrainBeacon/
├── brainbeacon/
├── pretrained/
│   ├── stage1_fix_step_800000.pt
│   └── stage2_ep280_200.pt
├── prior_knowledge/
│   └── gene_dict.h5ad
└── ...
```

> [!TIP]
> Keep the checkpoint filenames exactly as distributed (`stage1_fix_step_800000.pt`, `stage2_ep280_200.pt`). The repository's configuration, examples, and tutorials reference these exact names — renaming them will break path resolution downstream.

The checkpoints are released under the CC BY 4.0 license, while the source code is MIT-licensed — both are cited together in the repository's LICENSE terms if you publish results built on them.

Sources: [pretrained/README.md](/pretrained/README.md#L1-L45), [README.md](/README.md#L48-L79)

## Step 3: Verify the Installation

The repository ships a minimal smoke test — if `import brainbeacon` works, your environment is correctly assembled. Run either of these from a terminal:

```bash
# Option A: run the repo's own test
pytest tests/test_basic.py

# Option B: check the version directly
python -c "import brainbeacon; print(brainbeacon.__version__)"
```

The package's `__version__` is read from installed package metadata and falls back to `0.0.1` when the metadata is missing (common with non-editable installs). At this point you have the code, but you still need example data — the tutorials use the **human Xenium XE4 sample from Kotah et al.**, downloadable from Zenodo record 15425563 (`XE4.zip`).

Sources: [tests/test_basic.py](/tests/test_basic.py#L1-L6), [brainbeacon/__init__.py](/brainbeacon/__init__.py#L1-L9), [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb)

## Step 4: Prepare Your Input AnnData

BrainBeacon reads standard `AnnData` objects, but it enforces a specific **input contract**. The tutorial notebook validates every one of these conditions before inference and raises a descriptive error if any is violated — mirroring these checks in your own data preparation will save you debugging time.

| Field | Requirement | How the tutorial handles it |
|---|---|---|
| `adata.X` | Raw counts (not log-normalized) | Copies from `adata.layers["counts"]` if that layer exists |
| `adata.var_names` | **Ensembl gene IDs** (strings starting with `"ENS"`) | Falls back to `var["ensembl_id"]` or `var["gene_ids"]`; duplicates are dropped |
| `adata.obsm["spatial"]` | 2-D coordinates, shape `(n_cells, ≥2)`, all finite | Recovers from `x_centroid`/`y_centroid` columns if missing |
| QC | Minimal filtering before inference | `filter_cells(min_genes=3)`, `filter_genes(min_cells=3)` |
| Labels (optional) | Cell-type annotations in `obs` | Used **only** for visualization and evaluation — never fed to the model |

```mermaid
flowchart TD
    A[Read .h5ad] --> B{counts layer exists?}
    B -- yes --> C["adata.X ← layers['counts']"]
    B -- no --> D[keep X as-is]
    C --> E{var_names are Ensembl IDs?}
    D --> E
    E -- no --> F["use var['ensembl_id'] / var['gene_ids']"]
    E -- yes --> G{obsm['spatial'] present?}
    F --> G
    G -- no --> H["rebuild from x_centroid / y_centroid"]
    G -- yes --> I[Min QC filter: min_genes=3, min_cells=3]
    H --> I
    I --> J[Ready for inference]
```

Sources: [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb)

## Step 5: Run Your First Inference

The entire two-stage workflow is exposed through a single top-level function, `run_brainbeacon_pipeline`, imported from `brainbeacon.pipeline.cell_embedding`. Its docstring describes it as *"the top-level user-facing function for the BrainBeacon workflow"*. Below is a complete, self-contained script assembled from the tutorial notebook:

```python
import os
import scanpy as sc
import torch
from brainbeacon.pipeline.cell_embedding import run_brainbeacon_pipeline

project_root = "/path/to/BrainBeacon"          # ← update this

data_path         = os.path.join(project_root, "data", "Xenium_Human_Kotah2025",
                                 "processed", "Kotah2025.h5ad")
gene_dict_path    = os.path.join(project_root, "prior_knowledge", "gene_dict.h5ad")
stage1_ckpt_path  = os.path.join(project_root, "pretrained", "stage1_fix_step_800000.pt")
stage2_ckpt_path  = os.path.join(project_root, "pretrained", "stage2_ep280_200.pt")
output_dir        = os.path.join(project_root, "downstream_tasks", "cell_clustering",
                                 "outputs", "tutorial_xe4")

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
adata  = sc.read_h5ad(data_path)
# ... apply the Step 4 validation/QC snippets here ...

stage1_config = {
    "n_hvg": 5000, "use_hvg": True,
    "weight_mode": "expression", "cd_weight": 0.02,
    "use_homo_emb": True, "use_esm_emb": True, "use_rna_type_emb": True,
    "use_gene_deviation": True, "use_cell_density": True,
    "use_dev_abs": True, "radius_map": "pretrain", "force_tokenize": False,
}
stage2_config = {
    "sampling_mode": "spatial", "use_patch": True, "eval_use_patch": True,
    "slice_num": 2000, "dataset_num": 200, "platform_num": 5,
}

adata = run_brainbeacon_pipeline(
    adata=adata, species="human", assay="xenium",
    gene_dict_path=gene_dict_path,
    stage1_ckpt_path=stage1_ckpt_path, stage2_ckpt_path=stage2_ckpt_path,
    output_dir=output_dir, output_prefix="kotah2025_xe4_brainbeacon",
    stage1_config=stage1_config, stage2_config=stage2_config,
    do_fit=False,            # zero-shot: keep both pretrained stages frozen
    fit_epochs=0,
    stage1_mode="memory",
    save_model=False,
    device=device, seed=42, deterministic=True,
)
```

The function performs strict argument validation before doing any work: exactly one of `adata`/`adata_path` must be given, and `species`, `assay`, `gene_dict_path`, `stage1_ckpt_path`, `output_dir`, and `output_prefix` are all **mandatory** — it raises `ValueError` immediately if any is missing. User-supplied `stage1_config`/`stage2_config` dictionaries are merged over the package defaults (`stage1_config`, `stage2_config` from `brainbeacon.configs`), so you only need to override what you actually want to change.

| Parameter | Required | Purpose |
|---|---|---|
| `adata` *or* `adata_path` | Exactly one | Input AnnData object or `.h5ad` file path |
| `species`, `assay` | Yes | Tokenization metadata; stored into `adata.obs["species"]` / `["platform"]` |
| `gene_dict_path` | Yes | Gene dictionary (`prior_knowledge/gene_dict.h5ad`) |
| `stage1_ckpt_path`, `stage2_ckpt_path` | Yes | Pretrained checkpoint paths (Step 2) |
| `output_dir`, `output_prefix` | Yes | Where and how to name saved artifacts |
| `stage1_config`, `stage2_config` | Optional | Flat dicts merged over package defaults |
| `do_fit` | Default `True` | Set `False` for **zero-shot** inference (tutorial behavior) |
| `stage1_mode` | Default `"disk"` | `"memory"` keeps tokenization in RAM; `"disk"` uses joblib bundles |
| `seed`, `deterministic` | Optional | Reproducibility controls (defaults `42`, `True`) |
| `save_model` | Default `True` | Set `False` when you don't need a fine-tuned Stage 2 dump |

Sources: [brainbeacon/pipeline/cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L1649-L1799), [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb)

## Understand the Outputs

After `run_brainbeacon_pipeline` finishes, results appear in two places: **in-memory** on your AnnData object (`adata.obsm`) and **on disk** in `output_dir`. For downstream embedding-based analyses (neighbors, UMAP, clustering, label transfer), use `X_emb` — it is the final spatially contextualized representation. The real shapes below come from the tutorial's XE4 run (123,298 cells).

| `adata.obsm` key | Shape (XE4 example) | Meaning |
|---|---|---|
| `bb_emb` | `(123298, 1024)` | Stage 1 representation (intra-cell, dimension = model's `dim_model`) |
| `X_emb` | `(123298, 512)` | **Stage 2 final embedding — use this for downstream tasks** |
| `X_pred` | `(123298, 266)` | Decoder-derived reconstructed expression (one value per input gene) |

| Saved artifact | File pattern |
|---|---|
| Stage 1 embeddings | `{output_prefix}_stage1_embeddings.npz` |
| Stage 2 embeddings | `{output_prefix}_stage2_embeddings.npz` |
| Stage 2 model (if `save_model=True`) | `{output_prefix}_cellformer.pt` |
| Stage 1 token cache | `{output_prefix}_tokens/` directory |

The notebook's verification cell checks that all three `obsm` keys exist and prints their shapes, then confirms the `.npz` files were written — replicating these assertions in your own script is the quickest sanity check that a run succeeded end to end.

Sources: [docs/notebooks/02_cell_embeddings.ipynb](/docs/notebooks/02_cell_embeddings.ipynb), [brainbeacon/pipeline/cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L1615-L1647)

## Complete Quick-Start Checklist

```mermaid
flowchart TD
    A["① Python 3.10+ environment"] --> B["② pip install from GitHub"]
    B --> C["③ Download checkpoint zip from Zenodo"]
    C --> D["④ Extract both .pt files into pretrained/"]
    D --> E["⑤ Verify: import brainbeacon"]
    E --> F["⑥ Get example data (Zenodo 15425563, XE4.zip)"]
    F --> G["⑦ Validate AnnData: raw counts + Ensembl IDs + spatial coords"]
    G --> H["⑧ run_brainbeacon_pipeline(do_fit=False)"]
    H --> I["⑨ Collect adata.obsm['X_emb']"]
    I --> J["⑩ Neighbors → UMAP → clustering"]
```

For orientation, here is the model at the center of this workflow — the dual-stage architecture that Stage 1 and Stage 2 checkpoint files correspond to:

![Overview](https://github.com/ChengmingZhang-CAS/BrainBeacon/blob/main/docs/_static/overview.png?raw=true)

Sources: [README.md](/README.md#L30-L79)

## Where to Go Next

You now have working embeddings. Follow the catalog's natural progression:

- **[Pretrained Weights and Data Setup](3-pretrained-weights-and-data-setup)** — deeper detail on checkpoint formats, the Zenodo archive, and the gene dictionary if Step 2 needs troubleshooting.
- **[Tutorial Notebooks Guide](4-tutorial-notebooks-guide)** — the repository ships 11 notebooks: beyond `02_cell_embeddings`, there are annotation workflows (`03_sn_to_st`, `03_st_to_st`), in-silico perturbation studies (`04_aging_ko/oe`, `05_depression`, `05_glioma`, `05_experimental_ko/oe`), and holdout evaluations (`05_target_holdout`, `05_spatial_holdout`).
- **[Dual-Stage Architecture Overview](5-dual-stage-architecture-overview)** — what happens inside those two checkpoints you just loaded.
- **[Configuration System Reference](19-configuration-system-reference)** — every key accepted by `stage1_config`/`stage2_config` dictionaries.
- **[Cell Label Transfer Methods](15-cell-label-transfer-methods)** — turn your `X_emb` into cell-type annotations.
- **[Cell and Gene Embedding Pipelines](13-cell-and-gene-embedding-pipelines)** — the full API surface beyond the zero-shot path (e.g., `do_fit=True` fine-tuning, disk-mode tokenization).
