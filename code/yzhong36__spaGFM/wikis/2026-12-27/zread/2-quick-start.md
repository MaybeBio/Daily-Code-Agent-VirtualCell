

This page gets you from a fresh machine to your first spaGFM embeddings with zero training required. spaGFM is a graph foundation model for spatial transcriptomics: it treats cells as nodes in a spatial graph, serializes cellular neighborhoods through random walks, and uses a transformer to produce embeddings that capture both gene expression and tissue context. Here you will install the environment, download a pretrained checkpoint, build a cellular graph from an AnnData object, and run zero-shot inference on the bundled CosMx human lung demo data — all in roughly 20 minutes. Deep architectural details are out of scope; each section ends with pointers to the dedicated pages in this catalog.

Sources: [README.md](/README.md#L7-L10), [pyproject.toml](/pyproject.toml#L7-L9)

## Prerequisites and Environment Setup

spaGFM targets Linux with an NVIDIA GPU. The canonical setup is three shell commands, and the maintainers estimate 10–15 minutes total. Before starting, make sure `git` and `conda` are installed on your system.

| Requirement | Detail | Why It Matters |
|---|---|---|
| Operating system | Linux (tested on RHEL 8/9, SLES 15 SP6) | The only validated platform |
| Python | 3.10 (pinned by conda) | Matches `torch==2.10.0` wheel availability |
| GPU | CUDA 12.6-capable, strongly recommended | CPU inference works but is far slower |
| Tooling | `git` and `conda` present | Submodule checkout + environment creation |
| Time budget | ~10–15 minutes | Mostly conda dependency resolution |

Sources: [README.md](/README.md#L12-L13), [environment.yaml](/environment.yaml#L7-L9), [environment.yaml](/environment.yaml#L13-L20)

**Step 1 — Clone with submodules.** The repository vendors two single-cell foundation models (scGPT and scConcept) as git submodules under `scFM/`. These provide the *node feature initializers* used before spaGFM inference, so a plain clone will leave the install broken.

```bash
git clone --recurse-submodules https://github.com/yzhong36/spaGFM.git
cd spaGFM
```

**Step 2 — Create the conda environment.** This installs Python 3.10, PyTorch 2.10.0 built for CUDA 12.6, the PyTorch Geometric stack, and pins both submodules as editable installs so their code is importable immediately.

```bash
conda env create -f environment.yaml
conda activate spaGFM
```

**Step 3 — Install spaGFM itself.** The editable install registers six console scripts (for example `spagfm-inference`, `spagfm-adata2pyg`, `spagfm-evaluate`) that give you command-line access to the same pipeline shown in this guide.

```bash
pip install -e .
```

> [!TIP]
> If you cloned without `--recurse-submodules`, run `git submodule update --init --recursive` before creating the conda environment — the environment.yaml ends with editable installs of `./scFM/scGPT` and `./scFM/scConcept`, which will fail on an empty `scFM/` directory.

Sources: [README.md](/README.md#L15-L21), [README.md](/README.md#L23-L31), [README.md](/README.md#L33-L37), [environment.yaml](/environment.yaml#L51-L52), [pyproject.toml](/pyproject.toml#L45-L51)

## Project Layout at a Glance

After installation, three directories matter for day-to-day work. `tutorials/` holds the two runnable notebooks this page distills; `spaGFM/stRoamer/` is the Python package with models, inference, training, evaluation, and utilities; `scFM/` holds the scGPT/scConcept feature models referenced during graph construction.

```
spaGFM/
├── tutorials/
│   ├── 01_zeroshot_inference.ipynb   ← distilled by this page
│   └── 02_ft_inference.ipynb         ← fine-tuning variant (see [Fine-Tuning Tutorial](5-fine-tuning-inference-tutorial))
├── spaGFM/stRoamer/
│   ├── inference/   ← load_checkpoint, run_inference, CLI_inference
│   ├── training/    ← fine-tuning entry points
│   ├── evaluation/  ← benchmarking CLIs
│   ├── models/      ← transformer encoder + fine-tuning heads
│   └── utils/       ← data_build (graph construction), samplers, plotting
└── scFM/
    ├── scGPT/       ← submodule: node feature initializer
    └── scConcept/   ← submodule: alternative feature initializer
```

The conceptual data flow of every spaGFM run — including the one you are about to execute — looks like this:

```mermaid
flowchart LR
    A["AnnData (.h5ad)<br/>expression + coordinates"] --> B["initial_pyG_graph<br/>scGPT node features<br/>+ Delaunay edges"]
    B --> C["Cellular graph<br/>stored in adata.uns"]
    C --> D["spaGFM transformer<br/>random-walk serialized<br/>neighborhoods"]
    D --> E["Cell embeddings<br/>.obsm"]
    D --> F["Neighborhood embeddings<br/>.obsm"]
    E --> G["KNN label transfer"]
    F --> G
```

Read the full architecture in [Architecture Overview](6-architecture-overview); the graph-construction mechanics are covered in [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion) and [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction).

Sources: [pyproject.toml](/pyproject.toml#L53-L55), [README.md](/README.md#L39-L40)

## Step 1 — Download a Pretrained Checkpoint

spaGFM publishes four checkpoints on Hugging Face (`tinywind123/spaGFM`), organized by species and size. The same repo bundles the demo CosMx lung dataset (`.h5ad` files under `demo_data/`) and the `scFM/scGPT_human` directory that `initial_pyG_graph` needs for node features — one download gives you everything for a first run.

| Checkpoint | Species | Parameters | Repo path |
|---|---|---|---|
| human_36M | Human | 36M | `spaGFM/human_36M.pt` |
| human_317M | Human | 317M | `spaGFM/human_317M.pt` |
| mouse_36M | Mouse | 36M | `spaGFM/mouse_36M.pt` |
| mouse_317M | Mouse | 317M | `spaGFM/mouse_317M.pt` |

```python
from huggingface_hub import snapshot_download

model_path = snapshot_download(
    repo_id="tinywind123/spaGFM",
    local_dir="spaGFM_model"
)
```

For your first run, mirror the official tutorial and use the large human model (`human_317M.pt`) on the demo human lung data. If you work with mouse tissue, swap in the mouse checkpoint — species matching matters because the gene vocabulary differs.

![spaGFM model architecture](https://github.com/yzhong36/spaGFM/blob/main/fig/model.png?raw=true)

Sources: [README.md](/README.md#L42-L47), [tutorials/01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L60-L71)

## Step 2 — Build the Cellular Graph from AnnData

spaGFM consumes AnnData objects (the standard `.h5ad` container for single-cell data). The function `initial_pyG_graph` does two jobs in one call: it embeds each cell's gene expression profile into an initial node feature vector using the scGPT feature model, and it builds the spatial adjacency via a Delaunay triangulation of cell coordinates. The result is stored back on your AnnData object, so no separate graph file management is needed at this stage.

```python
from spaGFM.stRoamer.utils.data_build import initial_pyG_graph

adata = initial_pyG_graph(
    adata,
    model_dir=os.path.join(model_path, 'scFM/scGPT_human'),
    gene_col='index',        # column in adata.var holding gene names
    batch_size=256,          # batch for scGPT feature embedding
    coord_x='raw_sdimx',     # obs column with x coordinate
    coord_y='raw_sdimy',     # obs column with y coordinate
)
```

The verified parameter surface:

| Parameter | Default | Purpose |
|---|---|---|
| `adata` | required | AnnData with expression matrix and spatial coordinates |
| `model_dir` | required | Feature model directory; path must contain `scGPT` or `scConcept` |
| `gene_col` | required | `adata.var` column with gene names (falls back to `var_names` if absent) |
| `gene_col_case_sensitive` | `True` | Set `False` to upper-case gene names before matching |
| `batch_size` | `512` | Batch size for node feature embedding |
| `coord_x`, `coord_y` | `None` | `adata.obs` columns for coordinates, ignored if `obsm['spatial']` exists |
| `threshold` | `0.99` | Delaunay edge-length filtering quantile |
| `preprocess` | `False` | Enable QC filtering + normalization + HVG selection |
| `min_counts`, `min_cells` | `10`, `5` | QC thresholds when `preprocess=True` |
| `counts_layer` | `None` | Layer to treat as raw counts during preprocessing |
| `n_top_genes` | `5000` | Highly-variable-gene count when `preprocess=True` |
| `species` | `None` | Species for scConcept features (defaults to `hsapiens`) |

Coordinate handling is flexible: if your AnnData already stores coordinates in `adata.obsm['spatial']` (the Scanpy convention), the `coord_x`/`coord_y` arguments are ignored; otherwise they are required. The constructed graph is persisted as `adata.uns['pyG_graph']` — a dict containing `edge_index` and a reference to the feature key — which is exactly what `run_inference` consumes in the next step.

Sources: [tutorials/01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L168-L182), [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L276-L286), [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L12-L20), [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L352-L355)

## Step 3 — Run Zero-Shot Inference

"Zero-shot" means you apply the pretrained model directly to new tissue with no training step. Two calls carry the whole stage: `load_checkpoint` materializes the model onto your device, and `run_inference` streams random-walk-serialized neighborhoods through the transformer. A `walk_length` of 8 is used in the tutorial; the authors suggest experimenting with longer walks (32, 64) since this parameter controls how much tissue context each embedding aggregates.

```python
from spaGFM.stRoamer.inference.run_inference import load_checkpoint, run_inference

device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
model = load_checkpoint(
    path=os.path.join(model_path, 'spaGFM/human_317M.pt'),
    device=device
)

model['params']['walk_length'] = 8          # context length per walk
adata = run_inference(
    input_data=adata,
    model=model,
    device=device,
    batch_size=32,                          # inference batch size
    use_amp=True                            # automatic mixed precision (bfloat16)
)
```

The full pipeline you just executed:

```mermaid
flowchart TD
    S0["Install environment<br/>conda + pip install -e ."] --> S1["snapshot_download<br/>checkpoints + demo data"]
    S1 --> S2["load_checkpoint<br/>human_317M.pt to GPU"]
    S2 --> S3["initial_pyG_graph<br/>scGPT features + Delaunay edges"]
    S3 --> S4["run_inference<br/>walk_length=8, AMP on"]
    S4 --> S5["Embeddings in .obsm"]
    S5 --> S6["KNN label transfer"]
```

`run_inference` is deliberately polymorphic for convenience: it accepts an in-memory AnnData, a `.h5ad` path, a `.pt` graph file, a PyG `Data` object, or lists of any of these — returning the same type you passed in, with embeddings attached. `load_checkpoint` defaults to `weights_only=True` for safe deserialization, with a fallback for older PyTorch versions.

Sources: [tutorials/01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L158-L190), [tutorials/01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L246-L259), [run_inference.py](/spaGFM/stRoamer/inference/run_inference.py#L178-L191), [run_inference.py](/spaGFM/stRoamer/inference/run_inference.py#L38-L45)

## Step 4 — Read Your Embeddings and Transfer Labels

Inference writes results directly onto your AnnData. The key naming convention encodes the walk length — with `walk_length=8`, cell-level embeddings land in `adata.obsm['X_node_emb_wl_8']` and neighborhood-level embeddings in `adata.obsm['X_subgraph_emb_wl_8']`. Change the walk length and the suffix changes accordingly.

| Key | Location | Meaning | Typical downstream use |
|---|---|---|---|
| `X_node_emb_wl_{N}` | `adata.obsm` | Per-cell embedding (one row per cell) | Cell-type classification, clustering |
| `X_subgraph_emb_wl_{N}` | `adata.obsm` | Per-cell neighborhood-context embedding | Niche/region analysis |
| `X_scGPT` | `adata.obsm` | Initial node features from Step 2 | Baseline comparison |
| `pyG_graph` | `adata.uns` | `edge_index` + feature key reference | Re-running inference without rebuild |

The tutorial closes the loop with a KNN label transfer: fit a 5-neighbor classifier on a labeled *reference* sample's embeddings, then predict cell-type and niche labels for *query* samples — no model training anywhere in the loop. Note that the authors recommend a multi-CPU machine for this step since KNN is CPU-bound.

```python
from sklearn.neighbors import KNeighborsClassifier

cell_knn = KNeighborsClassifier(n_neighbors=5, n_jobs=-1)
cell_knn.fit(reference.obsm['X_node_emb_wl_8'], reference.obs['cell_type'])
predictions = cell_knn.predict(query.obsm['X_node_emb_wl_8'])
```

Sources: [tutorials/01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L265-L267), [tutorials/01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L331-L348), [run_inference.py](/spaGFM/stRoamer/inference/run_inference.py#L120-L131)

## Configuration Cheat Sheet

The settings below are the only knobs you need to touch for a first successful run. Everything else has sensible defaults baked into the API.

| Setting | Tutorial value | Where it lives | Notes |
|---|---|---|---|
| `walk_length` | `8` | `model['params']['walk_length']` | Controls tissue context; try 32/64 |
| Inference `batch_size` | `32` | `run_inference(...)` | Increase if GPU memory allows |
| `use_amp` | `True` | `run_inference(...)` | bfloat16 mixed precision by default |
| Graph `batch_size` | `256` | `initial_pyG_graph(...)` | API default is 512 |
| `gene_col` | `'index'` | `initial_pyG_graph(...)` | Must match your `adata.var` layout |
| KNN `n_neighbors` | `5` | `KNeighborsClassifier` | Standard label-transfer choice |

> [!TIP]
> Prefer the command line over notebooks? The editable install registered `spagfm-inference --model-pattern <ckpt.pt> --graph-paths <graphs...> --save-path <dir> --walk-length 8`, which performs the same Step 3 on pre-built `.pt` graphs or `.h5ad` files. Full flag documentation lives in [Command-Line Tools Reference](21-command-line-tools-reference).

Sources: [tutorials/01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L246-L259), [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L276-L286), [CLI_inference.py](/spaGFM/stRoamer/inference/CLI_inference.py#L27-L99)

## Troubleshooting Your First Run

These are the failure modes a beginner is most likely to hit, each with a verified cause in the codebase:

| Symptom | Root Cause | Fix |
|---|---|---|
| `ValueError: coord_x and coord_y must be provided` | AnnData lacks `obsm['spatial']` and no coordinate columns were passed | Pass `coord_x`/`coord_y` naming your `adata.obs` columns |
| `KeyError: ... missing adata.uns['pyG_graph']` | Called `run_inference` on a raw AnnData that never went through Step 2 | Run `initial_pyG_graph` first |
| `ValueError: Unsupported model_dir` | The `model_dir` path doesn't contain `scGPT` or `scConcept` in its name | Use the bundled `scFM/scGPT_human` directory |
| Slow / hanging KNN transfer | KNN runs on CPU with default parallelism | Use `n_jobs=-1` and a multi-core machine |
| `TqdmWarning: IProgress not found` | Missing Jupyter progress widgets | Cosmetic warning; `pip install ipywidgets` to silence |

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L15-L16), [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L348-L349), [run_inference.py](/spaGFM/stRoamer/inference/run_inference.py#L59-L66), [tutorials/01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L321-L324)

## Where to Go Next

You now have a working installation, a downloaded checkpoint, and cell + neighborhood embeddings from real spatial data. The natural progression through this documentation:

1. **[Model Zoo and Pretrained Checkpoints](3-model-zoo-and-pretrained-checkpoints)** — choose the right checkpoint (species × size trade-offs) before scaling beyond the demo.
2. **[Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial)** — the full walkthrough of what you just ran, including multi-replicate label transfer and evaluation.
3. **[Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial)** — when zero-shot accuracy isn't enough, adapt the model to your labeled data (`tutorials/02_ft_inference.ipynb`).
4. **[Architecture Overview](6-architecture-overview)** — understand *why* random-walk serialization + a dual transformer produces these embeddings.

If you prefer terminals to notebooks, jump straight to **[Command-Line Tools Reference](21-command-line-tools-reference)** for the six installed CLI utilities, or **[Biological Applications Showcase](22-biological-applications-showcase)** to see what these embeddings enable downstream.
