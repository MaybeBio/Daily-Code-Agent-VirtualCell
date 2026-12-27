

This page walks you through **zero-shot inference** with spaGFM — applying a pretrained spatial transcriptomics foundation model to new tissue data *without any additional training*. You will reproduce the official notebook `tutorials/01_zeroshot_inference.ipynb`, which performs cell type and niche label transfer across three replicates of human CosMx lung cancer data, entirely from pretrained weights.

By the end of this tutorial you will be able to: download a pretrained checkpoint from Hugging Face, convert an AnnData object into a cellular graph, extract cell-level and neighborhood-level embeddings, and transfer biological labels from a reference sample to unseen query samples using a simple KNN classifier.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L8-L16)

## What "Zero-Shot" Means for spaGFM

In zero-shot mode, spaGFM is used as a pure **feature extractor**: the pretrained transformer weights are frozen, gradients are never computed, and the model simply maps each cell (plus its spatial neighborhood) to a vector embedding. The code enforces this discipline explicitly — the model is placed in `eval()` mode and every forward pass runs under `torch.no_grad()`. No fine-tuning head, optimizer, or loss function appears anywhere in this workflow.

The only "learning" that happens downstream is a lightweight K-Nearest-Neighbors classifier fit on the reference sample's embeddings — it learns nothing about spaGFM itself, only how to map embedding space to labels. This is why the workflow is called *label transfer*: labels from an annotated reference tissue are propagated to unannotated query tissues through shared embedding geometry.

Sources: [inference.py](spaGFM/stRoamer/inference/inference.py#L52-L70), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L316-L324)

## End-to-End Workflow at a Glance

The tutorial follows a linear seven-step pipeline. Every step operates on standard AnnData objects from [scanpy](https://scanpy.readthedocs.io/), so all intermediate results stay inspectable in a format the single-cell ecosystem already understands.

Before starting, make sure you have installed the environment per the [Quick Start](2-quick-start) guide — the tutorial requires the conda environment from `environment.yaml`, a GPU (recommended), and the repository cloned with submodules.

Sources: [README.md](README.md#L11-L36)

```mermaid
flowchart TD
    A["1. Download checkpoint + demo data<br/>(Hugging Face snapshot)"] --> B["2. Load pretrained weights<br/>load_checkpoint()"]
    B --> C["3. Build cellular graph per sample<br/>initial_pyG_graph()"]
    C --> C1["scGPT embeds each cell<br/>→ node features"]
    C --> C2["Delaunay triangulation<br/>→ spatial edges"]
    C1 --> D
    C2 --> D["4. Set walk_length in<br/>model params"]
    D --> E["5. run_inference()<br/>random walks + transformer encoding"]
    E --> F["6. Embeddings stored in adata.obsm<br/>X_node_emb_wl_8 / X_subgraph_emb_wl_8"]
    F --> G["7. KNN label transfer<br/>reference → query samples"]
    G --> H["Visualize predicted vs.<br/>ground-truth labels"]
```

**Reading the diagram**: steps 1–2 are one-time setup; step 3 runs once per tissue sample; steps 4–7 run per experiment. The tutorial processes three samples (Lung5_Rep1/2/3) but only ever loads *one* model checkpoint.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L36-L47)

## Step 1 — Download the Pretrained Model and Demo Data

All pretrained artifacts live in a single Hugging Face repository (`tinywind123/spaGFM`). One call to `snapshot_download` fetches 13 files: the four spaGFM checkpoints, the single-cell foundation model (scGPT/scConcept) directories used for graph initialization, and a `demo_data/` folder containing the three processed CosMx lung `.h5ad` samples. The download lands in a local directory named `spaGFM_model`.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L72-L77)

| Artifact in snapshot | Location | Role in this tutorial |
|---|---|---|
| spaGFM checkpoint | `spaGFM/human_317M.pt` | The frozen model producing embeddings |
| scFM weights | `scFM/scGPT_human/` | Initializes node features during graph building |
| Demo dataset | `demo_data/*.h5ad` | Three CosMx NSCLC lung replicates (~98k–106k cells, 960 genes each) |

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L120-L166), [README.md](README.md#L41-L46)

## Step 2 — Load the Pretrained Checkpoint

`load_checkpoint()` is a thin wrapper around `torch.load` with `weights_only=True` (falling back gracefully on older PyTorch versions). It returns a plain Python dictionary containing two keys: `model_state` (the weight tensors) and `params` (the model configuration, including `walk_length`). The device is selected with the standard CUDA-availability idiom, so the same code runs on GPU and CPU.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L38-L45), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L94-L98)

The checkpoint you pick determines both the species vocabulary and the capacity of your embeddings:

| Checkpoint | Size | Species | Checkpoint file |
|---|---|---|---|
| Small | 36M params | Human | `spaGFM/human_36M.pt` |
| **Large (used here)** | **317M params** | **Human** | **`spaGFM/human_317M.pt`** |
| Small | 36M params | Mouse | `spaGFM/mouse_36M.pt` |
| Large | 317M params | Mouse | `spaGFM/mouse_317M.pt` |

The tutorial uses `human_317M.pt` because the CosMx data is human; a mouse dataset would require one of the mouse checkpoints for best gene-vocabulary coverage. See [Model Zoo and Pretrained Checkpoints](3-model-zoo-and-pretrained-checkpoints) for guidance on choosing between sizes.

Sources: [README.md](README.md#L41-L46), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L84-L98)

## Step 3 — Build the Cellular Graph

`initial_pyG_graph()` transforms each AnnData object into a cellular graph and stores it back on the object in `adata.uns['pyG_graph']`. Internally it performs three jobs: (1) standardize coordinates into `adata.obsm['spatial']`, (2) run a single-cell foundation model over the expression matrix to produce per-cell features, and (3) build spatial edges via Delaunay triangulation. The result is a graph where **nodes are cells** (with scGPT features) and **edges connect spatially adjacent cells**.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L276-L357), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L168-L181)

| Parameter | Tutorial value | What it does |
|---|---|---|
| `adata` | one AnnData per sample | Input expression matrix + metadata |
| `model_dir` | `spaGFM_model/scFM/scGPT_human` | scFM directory used to embed cells; **path must contain `scGPT` or `scConcept`** |
| `gene_col` | `'index'` | `adata.var` column holding gene names |
| `batch_size` | `256` | Batching for scFM feature extraction |
| `coord_x` / `coord_y` | `'raw_sdimx'` / `'raw_sdimy'` | `adata.obs` columns with x/y coordinates — **ignored if `adata.obsm['spatial']` already exists** |
| `threshold` | `0.99` (default) | Delaunay edge-length filter quantile |
| `preprocess` | `False` (default) | Enables optional QC filtering, normalization, and HVG selection |

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L276-L286), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L12-L20), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L253-L259)

> [!TIP]
> The feature extractor is chosen by **directory-name dispatch**: if `model_dir` contains the substring `"scGPT"` the cell features are produced by scGPT (`X_scGPT`), if it contains `"scConcept"` they come from scConcept (`X_scConcept`). Any other path raises a `ValueError`, so keep the downloaded directory names intact.

Gene-name matching happens automatically against the scFM vocabulary — the tutorial logs `match 958/960 genes in vocabulary of size 60697`, meaning two genes were unknown and simply excluded from feature computation. This graceful degradation is normal for platform-specific panels.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L298-L315), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L120-L122)

The Delaunay edges are stored as an `edge_index` tensor alongside the feature key (`x_key`) in a serializable dictionary:

```python
adata.uns["pyG_graph"] = {
    "edge_index": edge_index.detach().cpu().numpy(),
    "x_key": feature_key   # e.g. "X_scGPT"
}
```

This design lets the graph travel inside the AnnData file — reload the `.h5ad` later and the graph comes back with it, which is exactly how `run_inference` reconstructs PyG objects from disk.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L351-L357), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L64-L73)

## Step 4 — Run Inference

Before calling `run_inference`, the notebook overrides one configuration value: `model['params']['walk_length'] = 8`. The walk length controls how many hops of spatial context each cell's neighborhood serialization covers — length 8 means each cell is described by random walks visiting 8 neighboring cells (9 nodes including itself). Longer walks (the notebook suggests trying 32 or 64) capture broader tissue context at higher compute cost.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L186-L189), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L246-L258)

| Parameter | Tutorial value | Effect |
|---|---|---|
| `input_data` | AnnData object | Must carry `adata.uns['pyG_graph']` from Step 3 |
| `model` | checkpoint dict | Supplies both weights (`model_state`) and config (`params`) |
| `device` | `cuda:0` / `cpu` | Where forward passes execute |
| `batch_size` | `32` | Number of cells encoded per forward pass |
| `use_amp` | `True` | Automatic mixed precision (bfloat16 by default) — faster on GPU |

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L178-L191), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L251-L257)

Under the hood, `run_inference` executes a fixed internal pipeline. Random walks are sampled once per graph (in batches of 8,192 starting nodes) with unbiased transition probabilities (`p = q = 1`), producing a pattern tensor of shape `[n_walks, num_nodes, walk_length+1]`. Each batch of cells then passes through the frozen stRoamer transformer, which reads the walk-serialized neighborhood and emits both a per-cell and a per-neighborhood vector. Randomness is anchored by `set_seed(12345)` for reproducibility.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L15-L25), [rw_sampler.py](spaGFM/stRoamer/utils/rw_sampler.py#L4-L36), [inference.py](spaGFM/stRoamer/inference/inference.py#L60-L78)

```mermaid
flowchart LR
    A["PyG graph rebuilt<br/>from adata.uns['pyG_graph']"] --> B["get_patterns(): sample<br/>n_total_rw random walks per cell"]
    B --> C["stRoamer model<br/>eval mode · no_grad · AMP"]
    C --> D["node embeddings<br/>(per-cell vectors)"]
    C --> E["subgraph embeddings<br/>(neighborhood vectors)"]
    D --> F["attached to adata.obsm<br/>keyed by walk length"]
    E --> F
```

The `run_inference` entry point is deliberately polymorphic — it accepts an AnnData object, an `.h5ad` path, a `.pt` file of PyG graphs, or lists of any of these. AnnData inputs get embeddings written into `.obsm`; raw graph inputs get them attached as graph attributes instead. This tutorial uses the in-memory AnnData path.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L186-L261)

## Step 5 — Inspect the Outputs

After inference, each AnnData object carries two new `.obsm` matrices whose **names encode the walk length** used to produce them. With `walk_length = 8`, the keys are `X_node_emb_wl_8` (cell-level embeddings) and `X_subgraph_emb_wl_8` (neighborhood-level embeddings). Row counts are validated against `adata.n_obs` at attachment time, so shapes always match your cell metadata.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L109-L131), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L261-L313)

| AnnData slot | Key | Contents | Used for |
|---|---|---|---|
| `obsm` | `X_scGPT` | scFM cell features from graph init | Node feature input |
| `obsm` | `spatial` | Standardized x/y coordinates | Visualization |
| `uns` | `pyG_graph` | `edge_index` + `x_key` graph record | Graph reconstruction |
| `obsm` | `X_node_emb_wl_{wl}` | **Cell embeddings** | Cell type label transfer |
| `obsm` | `X_subgraph_emb_wl_{wl}` | **Neighborhood embeddings** | Niche label transfer |
| `obs` | `pred_cell_type`, `pred_niche` | Transferred labels (written in Step 6) | Final results |

> [!TIP]
> The `_wl_8` suffix is generated dynamically from `model['params']['walk_length']` — the notebook builds key names as `'X_node_emb_wl_' + str(model['params']['walk_length'])`. If you change the walk length, every downstream lookup must use the new suffix, which is exactly why the notebook derives the names from the model config rather than hard-coding them.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L332-L339), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L116-L131)

## Step 6 — Transfer Labels with a KNN Classifier

The biological payoff: Lung5_Rep1 serves as the **reference** (it has expert annotations for cell type and niche), while Rep2 and Rep3 are **query** samples whose labels are predicted. Two independent KNN classifiers are fit — one on cell embeddings for cell type, one on neighborhood embeddings for niche — and predictions are written to `adata.obs['pred_cell_type']` and `adata.obs['pred_niche']`. The choice of `n_jobs=-1` parallelizes neighbor search across all CPU cores, which matters on ~100k-cell datasets.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L316-L324), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L332-L352)

The **embedding-to-task pairing is deliberate**: cell type is an intrinsic cell property, so it uses cell-level embeddings (`X_node_emb_wl_8`); niche identity is a property of the tissue micro-neighborhood, so it uses neighborhood embeddings (`X_subgraph_emb_wl_8`). Swapping the pairing would degrade performance because each embedding family encodes different biology.

| Transfer task | Reference label | Embedding source | Prediction target |
|---|---|---|---|
| Cell type | `reference.obs['cell_type']` | `obsm['X_node_emb_wl_8']` | `obs['pred_cell_type']` |
| Niche | `reference.obs['niche']` | `obsm['X_subgraph_emb_wl_8']` | `obs['pred_niche']` |

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L334-L352)

A shared category ordering is computed across all samples (`np.unique(np.concatenate(...))`) before plotting, guaranteeing that ground-truth and predicted labels receive identical colors in the visualization — a small detail that prevents misleading visual comparisons.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L354-L358)

## Step 7 — Visualize Ground Truth vs. Transferred Labels

The final cell plots a 4×2 grid: for each query sample, rows show ground-truth cell types, transferred cell types, ground-truth niches, and transferred niches, colored consistently via the `tab20` colormap and drawn in spatial coordinate space with inverted y-axis (image convention). Visual agreement between row pairs is your first qualitative quality check before computing quantitative metrics.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L374-L411)

![spaGFM architecture overview](https://github.com/yzhong36/spaGFM/blob/main/fig/model.png?raw=true)

*The spaGFM architecture: random walks serialize cellular neighborhoods, which the transformer encodes into the cell and neighborhood embeddings used throughout this tutorial.*

Sources: [README.md](README.md#L7-L9)

## Parameter Tuning and Troubleshooting

Two parameters dominate zero-shot quality in practice: **walk length** (spatial context horizon) and **checkpoint size**. The notebook explicitly encourages sweeping `walk_length` across values like 32 and 64 to see whether broader neighborhoods improve label transfer on your tissue. If you experiment, remember that the output keys change with each setting, so track which embedding belongs to which run.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L186-L189)

| Symptom | Likely cause | Fix |
|---|---|---|
| `KeyError: adata.uns['pyG_graph']` | AnnData passed to `run_inference` without graph init | Run `initial_pyG_graph()` first, or pass an AnnData that already contains the graph |
| `ValueError: Unsupported model_dir` | `model_dir` path lacks `scGPT`/`scConcept` | Point at the downloaded `scFM/scGPT_human` directory as-is |
| `ValueError: Embedding row count must match adata.n_obs` | Mismatched AnnData/graph pairing | Always run graph init and inference on the same object |
| Extremely slow KNN | Neighbor search on few CPU cores | Keep `n_jobs=-1` and provision multiple CPUs |
| Low label-transfer accuracy | Walk length too short for tissue scale | Try `walk_length` of 32 or 64 |
| CUDA out-of-memory | Large batch × long walks | Reduce `batch_size`; keep `use_amp=True` |

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L64-L73), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L124-L131), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L348-L349), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L186-L189)

## Where to Go Next

You have now produced labeled spatial maps from pretrained weights alone. Logical next steps, ordered by reading progression:

- [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial) — the follow-up tutorial showing how fine-tuned heads change the inference path (`run_inference_ft`).
- [Model Zoo and Pretrained Checkpoints](3-model-zoo-and-pretrained-checkpoints) — choosing between 36M/317M and species variants before your next zero-shot run.
- [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction) — a Deep Dive into exactly what Step 4 computed.
- [Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization) and [Random Walk Pattern Sampling](13-random-walk-pattern-sampling) — why walk length is the key tuning knob.
- [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion) and [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction) — the internals of Step 3.
- [Clustering and Label Transfer Metrics](20-clustering-and-label-transfer-metrics) — quantitative evaluation to complement the visual check in Step 7.
