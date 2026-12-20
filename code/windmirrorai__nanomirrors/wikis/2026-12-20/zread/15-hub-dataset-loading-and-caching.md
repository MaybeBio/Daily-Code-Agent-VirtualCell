

Every training and evaluation run in nanomirrors starts with data. This page explains how the library fetches its curated perturbation-seq datasets from a central Hugging Face Hub repository, how the two-function API (`load_dataset` and `list_datasets`) works internally, and — crucially for anyone running repeated experiments — how downloads are cached locally so the same file is never fetched twice. This page covers the **dataset** path of the Hub integration only; model checkpoint downloading is a separate mechanism documented in [Checkpoint Loading from Hugging Face Hub](9-checkpoint-loading-from-hugging-face-hub).

## The Hub Loading Module at a Glance

The entire Hub dataset loading system lives in a single file, `src/nanomirrors/data/load.py`, and is only 37 lines long. Its design is a **thin, registry-driven facade**: a small dictionary maps short dataset names (like `"adamson2016"`) to file paths inside one central Hugging Face *dataset* repository, and the actual download-and-cache work is delegated to `hf_hub_download`, the standard download client from the `huggingface_hub` library. The `huggingface_hub` dependency itself arrives transitively through the pinned `transformers` package, so no extra installation step is needed.

Two module-level constants pin the remote side of the contract: `HF_REPO_ID = "windmirror/perturb_datasets"` identifies the repository, and `HF_REVISION = "main"` identifies which git revision of that repository to read from by default. The following diagram shows the complete journey of a dataset from your code to an in-memory `AnnData` object — note that "cache" here refers to the shared Hugging Face cache directory that `hf_hub_download` manages automatically (explained in detail in a later section):

```mermaid
flowchart LR
    A["Your code<br/>load_dataset('adamson2016')"] --> B["Registry lookup<br/>in _DATASETS"]
    B --> C["hf_hub_download<br/>repo_type='dataset'"]
    C --> D{"File already in<br/>local HF cache?"}
    D -- "cache hit" --> E["Reuse cached h5ad"]
    D -- "cache miss" --> F["Download from Hub<br/>windmirror/perturb_datasets"]
    F --> G["Store into cache<br/>~/.cache/huggingface/hub"]
    G --> E
    E --> H["sc.read_h5ad(path)"]
    H --> I["AnnData object"]
```

Sources: [load.py](src/nanomirrors/data/load.py#L1-L11), [pyproject.toml](pyproject.toml#L10-L17)

## The Built-in Dataset Registry

The `_DATASETS` dictionary is the single source of truth for what can be loaded by name. Each entry maps a short, human-friendly key to a relative path inside the `windmirror/perturb_datasets` repository, where every dataset lives in its own folder as a pre-processed `processed.h5ad` file. At the time of writing, three datasets are registered: the Adamson 2016 CRISPR perturbation dataset, the Arc Replogle / Nadig dataset, and the Norman 2019 combinatorial perturbation dataset.

| Registry key | Path inside the Hub repo | Notes |
|---|---|---|
| `"adamson2016"` | `adamson2016/processed.h5ad` | Default in the CLI and examples |
| `"arc_replogle_nadig"` | `arc_replogle_nadig/processed.h5ad` | Genome-scale CRISPR screens |
| `"norman2019"` | `norman2019/processed.h5ad` | Combinatorial (two-gene) perturbations |

Two companion functions make the registry discoverable at runtime. `list_datasets()` returns the sorted registry keys, which is exactly what powers the CLI's `--input_name` dropdown of valid choices. If you pass an unknown name to `load_dataset`, it raises a `ValueError` that helpfully lists every available option, so you never have to memorize the catalog.

| Function | Signature | Returns | Purpose |
|---|---|---|---|
| `load_dataset` | `load_dataset(name, revision="main", **kwargs)` | `sc.AnnData` | Validate name, download via Hub, read h5ad |
| `list_datasets` | `list_datasets()` | `list[str]` | Enumerate valid names for discovery and CLI choices |

Sources: [load.py](src/nanomirrors/data/load.py#L7-L11), [load.py](src/nanomirrors/data/load.py#L34-L37)

## How `load_dataset` Works, Step by Step

The function body executes four sequential steps. First, it validates your `name` argument against the registry and aborts early with an informative error if the name is unknown — this fail-fast behavior prevents pointless network calls. Second, it calls `hf_hub_download` with `repo_type="dataset"`, which tells the Hub client that `windmirror/perturb_datasets` is a *dataset* repository (not a model repository); the client resolves the `filename` and `revision` and returns a local file path. Third, it hands that path to `sc.read_h5ad`, Scanpy's reader for the h5ad (HDF5-based AnnData) format, producing a fully loaded `AnnData` object. Fourth, any extra keyword arguments you supply are forwarded verbatim to `sc.read_h5ad`, so you can use Scanpy reading options — for example `backed="r"` to memory-map the file instead of loading every matrix entry into RAM.

```python
def load_dataset(
    name: str,
    revision: str = HF_REVISION,
    **kwargs,
) -> sc.AnnData:
    if name not in _DATASETS:
        raise ValueError(
            f"Unknown dataset {name!r}. "
            f"Available: {sorted(_DATASETS)}"
        )

    path = hf_hub_download(
        repo_id=HF_REPO_ID,
        repo_type="dataset",
        filename=_DATASETS[name],
        revision=revision,
    )

    return sc.read_h5ad(path, **kwargs)
```

The flowchart below captures the same logic as decision points, which is useful for reasoning about where a failure can occur: a bad name fails at step 1 before any network activity, and network problems surface inside `hf_hub_download` — unless the file is already cached, in which case no download is attempted at all (subject to the revalidation behavior described in the next section):

```mermaid
flowchart TD
    A["load_dataset(name, revision)"] --> B{"name in _DATASETS?"}
    B -- "no" --> C["ValueError listing<br/>available datasets"]
    B -- "yes" --> D["hf_hub_download(repo_id,<br/>repo_type='dataset',<br/>filename, revision)"]
    D --> E{"Local cache has a<br/>valid snapshot?"}
    E -- "yes" --> F["Return cached path<br/>(no download)"]
    E -- "no / outdated" --> G["Download h5ad from Hub<br/>and write to cache"]
    G --> F
    F --> H["sc.read_h5ad(path, **kwargs)"]
    H --> I["Return AnnData"]
```

Sources: [load.py](src/nanomirrors/data/load.py#L13-L32)

## How Caching Works Under the Hood

`load_dataset` itself contains no caching code — and that is deliberate. All caching is inherited from `hf_hub_download`, which implements the standard Hugging Face cache protocol. On the first call for a given file, the client downloads the h5ad from the Hub and writes it into a **content-addressed cache** rooted at `~/.cache/huggingface/hub` (or the location you override — see the table below). On subsequent calls, the client consults this cache first and typically returns the stored file without any download.

The cache is organized per-repository, and because `load_dataset` passes `repo_type="dataset"`, the files land under a `datasets--…` prefix rather than a `models--…` one. The `blobs/` directory holds the raw downloaded bytes named by their content hash, while `snapshots/<commit>/` holds the paths your code actually receives, implemented as symlinks into `blobs/`:

```
~/.cache/huggingface/hub/
└── datasets--windmirror--perturb_datasets/
    ├── blobs/                      # raw file contents, keyed by hash
    ├── refs/                       # "main" → current commit hash
    └── snapshots/
        └── <commit-hash>/
            └── adamson2016/
                └── processed.h5ad  # symlink into blobs/
```

Because the default `revision` is `"main"` — a moving reference that tracks the newest commit — behavior differs slightly between an online and an offline machine, and you can make it fully deterministic by pinning an explicit commit hash as the `revision`. The table summarizes what to expect in each situation:

| Situation | What `hf_hub_download` does | What you experience |
|---|---|---|
| First-ever load (online) | Downloads the file, writes it to the cache, returns the snapshot path | Slowest call; one network download |
| Repeat load (online) | Re-checks the remote file's ETag against the cached blob | Near-instant; re-downloads only if the file changed on the Hub |
| Repeat load (offline) | Falls back to the cached snapshot without network access | Near-instant; works without connectivity |
| Pinned commit revision | Resolves to exactly that snapshot; cache hit guaranteed once downloaded | Fully reproducible path and content |

> [!TIP]
> On shared servers or clusters, point the cache at a common location by exporting `HF_HUB_CACHE` (or the broader `HF_HOME`) before running nanomirrors — then a dataset downloaded by one user is instantly available to everyone on the machine, and you never pay the download cost twice.

Two environment variables control where this cache lives, and one controls connectivity assumptions. None of them are set anywhere in nanomirrors' own code, so configuring them is purely a matter of your shell environment:

| Mechanism | Effect on `load_dataset` |
|---|---|
| `HF_HUB_CACHE` (or `HF_HOME`) | Redirects the cache root away from `~/.cache/huggingface/hub` |
| `HF_HUB_OFFLINE=1` | Forces cache-only resolution; useful on compute nodes without internet |
| `revision` argument | Pins a specific commit of `windmirror/perturb_datasets` for reproducible loads |

Sources: [load.py](src/nanomirrors/data/load.py#L4-L5), [load.py](src/nanomirrors/data/load.py#L23-L31)

## Loading Datasets from the CLI

You rarely call `load_dataset` directly when using the command-line task scripts; instead, the perturbation response prediction task resolves your input through a **three-tier priority chain**, and the Hub loader is the fallback tier. If you pass `--input`, your local h5ad is read as-is; if you instead pass `--input_url`, Scanpy downloads that URL into a temporary local file; only when neither is supplied does the task load a registered dataset by name via `load_dataset(args.input_name)`.

| Priority | CLI flag | Data source | Caching behavior |
|---|---|---|---|
| 1st | `--input <path>` | Local h5ad file | None needed — file is already local |
| 2nd | `--input_url <url>` | Arbitrary URL via Scanpy's `backup_url` | Downloads to `downloaded_data/tmp.h5ad` (a plain file, overwritten each run) |
| 3rd | `--input_name <name>` | Registered Hub dataset via `load_dataset` | Full `huggingface_hub` snapshot cache |

Notice how the integration stays loosely coupled: the CLI's valid `--input_name` choices are generated live from `choices=list_datasets()`, so adding a new entry to the `_DATASETS` registry automatically extends the CLI without any task-side changes. The Python API gives you the same one-liner, as shown in the repository's perturbation example:

```python
from nanomirrors.data import load_dataset

data = load_dataset("adamson2016")  # load preprocessed perturbation dataset from HF
```

Sources: [perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L16), [perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L65), [perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L108-L117), [example_perturbation_response_prediction.py](example_perturbation_response_prediction.py#L6)

## What Happens After Loading

Every dataset loaded from the Hub passes through one immediate quality gate: the task calls `validate_adata(data, type="perturbation")` right after loading, which checks that the downloaded `AnnData` carries all required annotations — perturbation labels, control-cell flags, gene identifier columns, and dataset-level metadata — before any training code runs. Because the Hub-hosted files are pre-processed to satisfy these conventions (the README links directly to the canonical `adamson2016/processed.h5ad` on the Hub), this validation acts as a guard against corrupted or outdated downloads rather than as a data-fixing step.

The validated `AnnData` then flows onward: it is split into train/validation/test partitions and wrapped by the trainer for perturbation response prediction. Those downstream mechanics — the schema fields themselves, the pairing strategies, and the training loop — are documented on their dedicated pages, listed below.

Sources: [perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L119), [schema.py](src/nanomirrors/data/schema.py#L48-L81), [README.md](README.md#L157-L185)

## Key Takeaways and Next Steps

Three ideas summarize this page. The Hub loader is intentionally minimal: one registry dictionary and two functions, with no bespoke caching logic. Caching is a solved problem delegated to `hf_hub_download`, giving you content-addressed, revision-aware, offline-capable snapshots under `~/.cache/huggingface/hub` for free. And the CLI's input chain treats Hub datasets as the convenient default — `python tasks/perturbation_response_prediction.py --input_name adamson2016 --model State` needs no download step on the second run.

> [!TIP]
> For fully reproducible experiments, pass an explicit `revision` (a commit hash from the `windmirror/perturb_datasets` repository) to `load_dataset` instead of relying on the default `"main"` — your cached snapshot then resolves to byte-identical data no matter when or where you rerun.

Where to go next in the Deep Dive:

- Understand the annotation fields that every Hub dataset and your custom data must satisfy: [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions)
- See how gene symbols and Ensembl IDs get filled in for data that lacks them: [Gene Identifier Normalization](16-gene-identifier-normalization)
- Follow the full end-to-end perturbation prediction flow that consumes these datasets: [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow)
- Compare with the other half of the Hub integration — model weights: [Checkpoint Loading from Hugging Face Hub](9-checkpoint-loading-from-hugging-face-hub)
