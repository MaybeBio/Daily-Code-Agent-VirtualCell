

The spaGFM model zoo is the entry point for using the pretrained graph foundation models without any training of your own. This page explains exactly what each published checkpoint contains, how to download the full collection from Hugging Face in one command, what the internal file structure looks like, and which checkpoint to pick for your species and hardware. Everything here is beginner-oriented: no prior knowledge of checkpoints or PyTorch save formats is assumed.

Sources: [README.md](README.md#L37-L44)

## The Checkpoint Catalog at a Glance

spaGFM publishes **four pretrained checkpoints**, organized by a simple two-factor naming scheme: `species_size`. All of them live in a single public Hugging Face repository ([tinywind123/spaGFM](https://huggingface.co/tinywind123/spaGFM)), so you never need to hunt for download links. The checkpoint names encode everything you need for selection:

| Checkpoint | Species | Size class | Parameters | HF path | Used in tutorials as |
|---|---|---|---|---|---|
| `human_36M.pt` | Human | Small | 36M | `spaGFM/human_36M.pt` | Fine-tuning backbone |
| `human_317M.pt` | Human | Large | 317M | `spaGFM/human_317M.pt` | Zero-shot inference |
| `mouse_36M.pt` | Mouse | Small | 36M | `spaGFM/mouse_36M.pt` | — |
| `mouse_317M.pt` | Mouse | Large | 317M | `spaGFM/mouse_317M.pt` | — |

Sources: [README.md](README.md#L37-L44), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L84-L94), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L285-L299)

The naming convention maps directly to a practical trade-off. The **36M models** are lightweight: they load faster, use less GPU memory, and are the recommended starting point for fine-tuning (tutorial 02 uses `human_36M.pt` as its backbone). The **317M models** are the flagship scale: the zero-shot tutorial demonstrates them on human CosMx lung data, and the tutorials note that switching between sizes is a legitimate way to tune performance ("You can also try spaGFM-317M to see if it improves the performance").

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L281-L284), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L76-L79)

Each checkpoint stores a single species' gene vocabulary inside its input pipeline, so species selection is not optional — a human checkpoint cannot process mouse gene panels correctly. You will see exactly how this works in the [Downloading the Zoo](#downloading-the-zoo-one-command-thirteen-files) section below.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L324-L331)

## Downloading the Zoo: One Command, Thirteen Files

The zoo is distributed as one Hugging Face snapshot. Both official tutorials download it identically with `huggingface_hub.snapshot_download`, which fetches **13 files** into a local directory of your choosing:

```python
from huggingface_hub import snapshot_download

model_path = snapshot_download(
    repo_id="tinywind123/spaGFM",
    local_dir="spaGFM_model"
)
```

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L60-L75), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L55-L70)

The snapshot contains more than just the four checkpoints. It bundles **companion assets** that the checkpoints depend on at inference time — this is important for beginners to understand, because downloading only the `.pt` files is not enough to run the model:

```
spaGFM_model/                        # your local_dir
├── spaGFM/                          # the 4 pretrained checkpoints
│   ├── human_36M.pt
│   ├── human_317M.pt
│   ├── mouse_36M.pt
│   └── mouse_317M.pt
├── scFM/
│   └── scGPT_human/                 # gene feature initializer for human checkpoints
└── demo_data/
    └── *.h5ad                       # processed demo CosMx lung samples
```

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L41-L58), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L101-L117)

The `scFM/scGPT_human` directory deserves special attention. spaGFM does not consume raw gene expression directly — it first converts each cell's expression profile into a 512-dimensional vector using an external single-cell foundation model (scGPT), and *that* model's weights and gene vocabulary ship inside the snapshot. You pass this directory as `model_dir` to `initial_pyG_graph()`, which detects the `scGPT` substring in the path, runs the scGPT embedding pipeline, and stores the result as `X_scGPT` node features on your cellular graph:

```python
lung5_adata_dict[key] = initial_pyG_graph(
    adata,
    model_dir=os.path.join(model_path, 'scFM/scGPT_human'),  # from the snapshot
    gene_col='index',
    batch_size=256,
    coord_x='raw_sdimx',
    coord_y='raw_sdimy',
)
```

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L319-L331), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L101-L117)

> [!TIP]
> **Species pairing is critical.** The scGPT initializer directory and the spaGFM checkpoint must come from the same species — the tutorials pair `human_317M.pt` with `scFM/scGPT_human`. The gene vocabulary embedded in the initializer (60,697 genes in the demo) defines how your gene names are translated into features; feeding mouse gene symbols into a human initializer produces meaningless embeddings. When working with mouse data, select the mouse-matched initializer from the snapshot alongside `mouse_36M.pt` or `mouse_317M.pt`.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L101-L117), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L87-L105)

## Anatomy of a Checkpoint File

A spaGFM checkpoint is a single PyTorch file loaded with `torch.load()`. Unlike many projects that save raw state dicts, spaGFM checkpoints are **self-describing**: one file carries both the trained weights *and* the full architecture configuration needed to rebuild the network. This is why you never pass architecture hyperparameters (hidden size, layer count, etc.) when loading — they come from the file itself.

The library's canonical loader is `load_checkpoint()`, which defaults to PyTorch's safe `weights_only=True` mode:

```python
def load_checkpoint(path: str, device: torch.device, weights_only: bool = True) -> dict:
    if weights_only:
        try:
            return torch.load(path, map_location=device, weights_only=True)
        except TypeError:
            # Older torch versions may not support weights_only.
            return torch.load(path, map_location=device)
    return torch.load(path, map_location=device)
```

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L42-L48)

Conceptually, every checkpoint file in the zoo has exactly this two-key structure:

```mermaid
flowchart LR
    subgraph CKPT["human_317M.pt — loaded via load_checkpoint()"]
        direction TB
        MS["model_state<br/>OrderedDict of weight tensors<br/>(all encoder/decoder weights)"]
        PR["params — config dict<br/>hidden_dim, n_layers, n_heads,<br/>input_dim, walk_length, n_total_rw,<br/>mask ratios, loss settings"]
    end
    MS -->|"rebuilds"| NET["stRoamer network:<br/>rw_encoder + subgraph_encoder<br/>+ subgraph_decoder"]
    PR -->|"instantiates"| NET
    PR -->|"params['walk_length']"| OUT["Names output keys:<br/>X_node_emb_wl_8<br/>X_subgraph_emb_wl_8"]
```

Reading the diagram: `params` is consulted *first* to construct the `stRoamer` architecture (the encoder reads `hidden_dim`, `n_layers`, `n_heads` from it), then `model_state` is loaded into that architecture via `load_state_dict`. The `walk_length` entry in `params` is purely a naming convention for downstream outputs — inference attaches cell embeddings to `adata.obsm['X_node_emb_wl_{N}']` and neighborhood embeddings to `adata.obsm['X_subgraph_emb_wl_{N}']`, where `N` is whatever walk length the config (or you) specifies.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L20-L76), [encoder.py](spaGFM/stRoamer/models/encoder.py#L8-L20), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L119-L141)

The config-driven design means the same loading code handles both the 36M and 317M variants transparently — the difference between them lives entirely inside their `params` dicts (larger `hidden_dim`/`n_layers` translate to 9× the parameter count). During pretraining, the system logs the parameter decomposition per module (RW encoder, subgraph encoder, decoder), which is how the "36M" and "317M" labels in the zoo were derived.

Sources: [encoder.py](spaGFM/stRoamer/models/encoder.py#L8-L20), [run_train.py](spaGFM/stRoamer/training/run_train.py#L136-L141)

> [!TIP]
> **Security by default.** `load_checkpoint` uses `weights_only=True`, which tells PyTorch to deserialize only tensor data and reject arbitrary embedded Python objects. Unpickling downloaded `.pt` files without this flag is a known code-execution risk; spaGFM's default keeps the Hugging Face download safe to load on any machine. Only disable it (`--no-weights-only` on the CLI) if you fully trust the checkpoint's origin.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L42-L48), [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L94-L104)

## Four Supported Ways to Consume a Checkpoint

The same zoo files serve four distinct consumption paths. All four read the identical `model_state` + `params` structure — only the downstream component differs:

| Path | Entry point | What it does with the checkpoint | Typical use |
|---|---|---|---|
| **Zero-shot API** | `load_checkpoint()` → `run_inference()` | Rebuilds network from `params`, extracts embeddings | Label transfer, clustering, no training |
| **Command line** | `CLI_inference.py --model-pattern <path>` | Same as API, plus runtime overrides | Batch/scripted inference |
| **Fine-tuning** | `stRoamer_ft(model_file, ...)` | Weights become a frozen/partially-trainable backbone under a task head | Node-level classification with labels |
| **Adaptation** | `run_train.py --pretrained_model_path` | Strips DDP `module.` prefixes, checkpoint `params` override your config | Continued pretraining on new tissue/domain |

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L7-L19), [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L10-L48), [run_train.py](spaGFM/stRoamer/training/run_train.py#L33-L53)

**Path 1 — the zero-shot API** is the pattern every beginner should learn first. It is a two-liner after the snapshot download:

```python
device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
model = load_checkpoint(path=os.path.join(model_path, 'spaGFM/human_317M.pt'), device=device)
```

The returned `model` dict is then passed straight into `run_inference(adata, model=model, device=device, ...)`, which computes random-walk patterns, batches cells through the network, and writes embeddings back into your AnnData object under the walk-length-suffixed keys.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L82-L94), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L277-L293), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L143-L167)

**Path 2 — the CLI** accepts either a direct file path or a **glob pattern** via `--model-pattern` (e.g., `"run_dir/step_150000.pt"`), and exposes two runtime config overrides that beginners often need. Because `walk_length` controls the embedding granularity, you can raise it (the tutorials suggest trying 32 or 64) without touching any files:

```bash
python CLI_inference.py \
    --model-pattern "/path/to/spaGFM_model/spaGFM/human_317M.pt" \
    --graph-paths /path/to/sample1.h5ad /path/to/sample2.h5ad \
    --save-path /path/to/output \
    --walk-length 8 \
    --batch-size 256
```

Sources: [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L4-L23), [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L106-L118)

**Path 3 — fine-tuning** treats the checkpoint as a pretrained backbone. `stRoamer_ft.__init__` loads the file, rebuilds the original architecture from `pretrain_params = model_dict['params']`, then attaches a task head (`mlp_decoder`) sized by your fine-tuning config. Note the default training discipline built in: the random-walk encoder is always frozen, and the subgraph encoder is trainable only if `frozen_backbone=False` — so even "full" fine-tuning keeps the spatial serialization layer stable.

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L10-L48), [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L40-L47)

**Path 4 — adaptation mode** is the training-side equivalent: it loads a checkpoint, removes the `module.` prefix that distributed training adds to weight names, replaces your in-progress config with the checkpoint's own `params`, and then re-applies only the overrides you explicitly set. This guarantees continued training happens in exactly the architecture the weights were trained in.

Sources: [run_train.py](spaGFM/stRoamer/training/run_train.py#L33-L53), [run_train.py](spaGFM/stRoamer/training/run_train.py#L144-L152)

## Choosing the Right Checkpoint

With two decision axes (species, size), selection reduces to two questions:

| Your situation | Recommended checkpoint | Rationale |
|---|---|---|
| Human data, first experiment, limited GPU | `human_36M.pt` | Fastest load/inference; the fine-tuning tutorial's default backbone |
| Human data, best zero-shot quality | `human_317M.pt` | The zero-shot tutorial's flagship model; largest capacity |
| Mouse data, any task | `mouse_36M.pt` / `mouse_317M.pt` | Mouse gene vocabulary; never substitute human checkpoints |
| Fine-tuning a task head | Start with `*_36M.pt` | Smaller backbone trains faster; upgrade to 317M if metrics plateau |
| Very long random walks (wl 32/64) or huge samples | Try `*_317M.pt` | Tutorials encourage comparing sizes per dataset |

Sources: [README.md](README.md#L37-L44), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L277-L281), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L281-L284)

Three practical notes for beginners round out the picture:

1. **Device flexibility.** All loading paths accept CPU fallback (`cuda:0` if available, else `cpu`), and inference supports optional mixed precision (`use_amp=True` with `bfloat16`/`float16`) to cut memory and time — the zero-shot tutorial enables it by default in its `run_inference` call. GPU is recommended but not mandatory.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L84-L88), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L148-L165)

2. **Checkpoints are reproducible anchors, not stateful objects.** Each file re-instantiates the model from scratch on every load (seeded deterministically via `set_seed`), so there is no hidden session state to preserve between runs — you can reload the same checkpoint in fresh notebooks and get consistent behavior.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L7-L19)

3. **The demo data travels with the zoo.** The snapshot's `demo_data/*.h5ad` files (three CosMx lung 5 replicates, ~98k–106k cells each) let you validate a fresh download end-to-end before touching your own data — both tutorials start from exactly these files.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L41-L58), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L84-L86)

## Where to Go Next

Once your checkpoint is downloaded and loads successfully, follow the catalog's learning path in this order:

1. **[Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial)** — the complete walkthrough of Path 1: graph building, embedding extraction, and KNN label transfer with `human_317M.pt`.
2. **[Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial)** — Path 3 in full: attaching a classification head to the `human_36M.pt` backbone.
3. **[Command-Line Tools Reference](21-command-line-tools-reference)** — every CLI flag for scripted/batch checkpoint usage.
4. **[Architecture Overview](6-architecture-overview)** — when you want to understand *why* checkpoints carry `rw_encoder`/`subgraph_encoder`/`subgraph_decoder` components and what `walk_length` means biologically.
5. **[Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction)** — deep-dive into what `X_node_emb_wl_N` and `X_subgraph_emb_wl_N` actually represent.
