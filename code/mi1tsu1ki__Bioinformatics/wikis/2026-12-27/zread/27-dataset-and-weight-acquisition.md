

This page documents how scBridge-FM obtains every external artifact it depends on: **5 public human scRNA-seq atlases (71,658 cells, ≈509.6 MB)** and **5 pre-trained checkpoints (≈218.5 MB)**. The system follows a *registry-driven, verify-then-commit* philosophy — you never download raw bytes and hope they are correct; every file is checked against a pinned SHA256 digest before it is allowed to touch its final destination. Two acquisition paths exist: **Path A** (download converged weights, skip training entirely) and **Path B** (download the full corpus and re-train from scratch). Both end with artifacts stored in project-local directories, so nothing pollutes your home folder.

Sources: [download_datasets.py](scripts/download_datasets.py#L1-L30), [download_weights.py](scripts/download_weights.py#L1-L42), [README.md](README.md#L100-L128)

## Acquisition Architecture at a Glance

The acquisition layer is deliberately simple: a **declarative registry** (frozen Python dataclasses) defines *what* to fetch and *how to prove it is intact*; two thin CLI scripts define *how* to fetch; and a central path registry defines *where* everything lands. There is no hidden state — the manifest is code you can read, and the inventory is JSON you can diff.

```mermaid
flowchart TB
    subgraph Registry["Declarative Artifact Registry"]
        CF["configs.py<br/>DATASET_FILES: 8 RemoteDatasetFile records"]
        WM["download_weights.py<br/>WEIGHT_MANIFEST: 5 checkpoints"]
    end
    subgraph Fetch["Acquisition CLI"]
        DD["python scripts/download_datasets.py<br/>--datasets / --force"]
        DW["python scripts/download_weights.py<br/>--repo / --tag / --files"]
    end
    subgraph Remote["Remote Sources"]
        HF["HuggingFace Hub<br/>failover: hf-mirror.com → huggingface.co"]
        GH["GitHub Release<br/>mi1tsu1ki/Bioinformatics @ v0.1.0"]
    end
    subgraph Store["Project-Local Storage (paths.py)"]
        RAW["data/raw/&lt;dataset&gt;/"]
        CKPT["checkpoints/"]
        CACHE[".cache/ (torch, hf, numba… isolated)"]
    end
    IV["inspect_datasets.py<br/>column auto-detect + cross-organ gene overlap"]
    INV["outputs/summary/dataset_inventory.json"]
    CF --> DD --> HF --> RAW
    WM --> DW --> GH --> CKPT
    RAW --> IV --> INV
    DD -. cache isolation .-> CACHE
    DW -. cache isolation .-> CACHE
```

The comparison below summarizes the decision between the two paths. Beginners should almost always start with **Path A**, because the repository already ships three lightweight demo slices (`data/demo/`) that work immediately with downloaded weights — no 500 MB corpus required.

| Dimension | Path A: Weights Only | Path B: Full Reproduction |
| :--- | :--- | :--- |
| Command | `python scripts/download_weights.py` | `python scripts/download_datasets.py` → `inspect_datasets.py` → `run_experiments.py` |
| Downloads | 5 checkpoints (≈218.5 MB) | 8 .h5ad files (≈509.6 MB, 71,658 cells) |
| Source | GitHub Release `v0.1.0` | HuggingFace Hub (mirror failover) |
| Verification | SHA256 per file | SHA256 per file + statistical inventory |
| Gives you | Instant annotate / attribute / knockout via CLI or Web | Stage-1 pretraining, 3-organ benchmarks, 14 ablations |
| Needs training? | No | Yes (`run_experiments.py`) |

Sources: [configs.py](src/scbridge_fm/configs.py#L78-L156), [download_weights.py](scripts/download_weights.py#L21-L42), [paths.py](src/scbridge_fm/paths.py#L31-L61), [README.md](README.md#L22-L28), [README.md](README.md#L116-L128)

## Path A — Pre-Trained Checkpoints from GitHub Release

One command pulls all five converged checkpoints from the project's GitHub Release tag `v0.1.0`:

```bash
python scripts/download_weights.py --repo mi1tsu1ki/Bioinformatics --tag v0.1.0
```

Each checkpoint corresponds to a **model tier** (Light / Base / Large) — the same tiers defined in the architecture registry. The Light tier is the recommended entry point for beginners: at 6.72 MB it loads in seconds on any Mac 8 GB / CPU machine, while Large requires a discrete GPU. The manifest embeds a plain-language description, a pinned SHA256, and the download skips any file that already verifies cleanly — making the command safely **idempotent** (run it twice, the second pass just prints `[OK] already verified`).

| Checkpoint | Tier / Spec | Size | Hardware Target | SHA256 (prefix) |
| :--- | :--- | :---: | :--- | :--- |
| `scbridge_hpancreas_light.pt` | Light · 512 genes · 4L · 1.22M | 6.72 MB | Mac 8GB / CPU | `0fb4a7fb…` |
| `scbridge_hpancreas_base.pt` | Base · 1024 genes · 6L · 6.83M | 34.20 MB | MPS 16GB+ / GPU | `32dc8e98…` |
| `scbridge_hpancreas_large.pt` | Large · 2048 genes · 8L · 20.07M | 108.85 MB | Discrete GPU | `5bdbe802…` |
| `scbridge_myeloid_base.pt` | Pan-Cancer Myeloid Base | 34.38 MB | MPS 16GB+ / GPU | `8aa89c38…` |
| `scbridge_ms_base.pt` | Multiple Sclerosis CNS Base | 34.33 MB | MPS 16GB+ / GPU | `0257d6ce…` |

CLI parameters for this script:

| Flag | Default | Meaning |
| :--- | :--- | :--- |
| `--repo` | `mi1tsu1ki/Bioinformatics` | GitHub `owner/repo` hosting the Release |
| `--tag` | `v0.1.0` | Release tag containing the `.pt` assets |
| `--files` | all 5 manifest keys | Download only specific checkpoint filenames |

Sources: [download_weights.py](scripts/download_weights.py#L17-L42), [download_weights.py](scripts/download_weights.py#L56-L71), [README.md](README.md#L100-L115), [configs.py](src/scbridge_fm/configs.py#L24-L64)

## Path B — The Full Benchmark Corpus from HuggingFace Hub

For complete reproduction, `scripts/download_datasets.py` fetches 8 `.h5ad` files spanning 5 atlas keys. Each entry in `DATASET_FILES` declares a `dataset_key`, a `split_role` (`train` / `test` / `atlas`), the HuggingFace `repo_id` and `repo_path`, the local landing path under `data/raw/`, plus `sha256` and exact `size_bytes`. The three *benchmark* datasets follow a reference→query split (the classic scGPT transfer tasks), while the two *atlas* datasets (Lung, PBMC 10K) exist solely as Stage-1 multi-organ pretraining corpora.

```bash
python scripts/download_datasets.py                      # all 5 keys
python scripts/download_datasets.py --datasets hpancreas # just one key
python scripts/download_datasets.py --force              # re-download even if verified
```

The full registry (every row is pinned by digest, so these files cannot silently change):

| Local path (`data/raw/…`) | Key | Role | Remote repo / file | Size |
| :--- | :--- | :--- | :--- | :---: |
| `hpancreas/demo_train.h5ad` | hpancreas | train | `zjh3417/aivc-bench-dataset-scgpt-hpancreas` · `demo_train.h5ad` | 128.1 MB |
| `hpancreas/demo_test.h5ad` | hpancreas | test | same repo · `demo_test.h5ad` | 51.1 MB |
| `myeloid/reference_adata.h5ad` | myeloid | train | `…-scgpt-mye` · `reference_adata.h5ad` | 121.5 MB |
| `myeloid/query_adata.h5ad` | myeloid | test | same repo · `query_adata.h5ad` | 43.2 MB |
| `ms/c_data.h5ad` | ms | train | `…-scgpt-ms` · `c_data.h5ad` | 20.6 MB |
| `ms/filtered_ms_adata.h5ad` | ms | test | same repo · `filtered_ms_adata.h5ad` | 47.1 MB |
| `lung/Lung.h5ad` | lung | atlas | `…-cellfm-lung` · `Lung.h5ad` | 47.5 MB |
| `pbmc10k/PBMC_10K.h5ad` | pbmc10k | atlas | `…-pbmc-10k` · `PBMC_10K.h5ad` | 50.5 MB |

> [!TIP]
> The downloader honors the standard `HF_ENDPOINT` environment variable: if set, that endpoint is tried **first**, before the built-in failover chain. On networks where `huggingface.co` is unreachable, `export HF_ENDPOINT=https://hf-mirror.com` (or rely on the default chain, which already tries `hf-mirror.com` first) restores connectivity without touching any code.

Sources: [configs.py](src/scbridge_fm/configs.py#L67-L156), [configs.py](src/scbridge_fm/configs.py#L158-L161), [download_datasets.py](scripts/download_datasets.py#L83-L99), [README.md](README.md#L22-L28)

## The Integrity Verification Model: SHA256 + Atomic Commits

Every download — datasets and weights alike — flows through the same **verify-then-commit** state machine. Bytes stream in 1 MB chunks into a temporary `.part` file; only after the SHA256 of that temp file matches the pinned manifest digest is it atomically renamed onto the final path. This design yields two properties beginners often miss: a **crashed download can never masquerade as a valid file** (it's just an orphaned `.part`), and **a partially-corrupted file is detected on the next run** (existing files are re-hashed, and a mismatch triggers automatic re-download with a `[WARN] Checksum mismatch` message).

```mermaid
flowchart TD
    A["download_one(item, raw_dir)"] --> B{"final file<br/>already exists?"}
    B -- "yes" --> C{"SHA256 == manifest?"}
    C -- "match" --> Z1["skip — [OK] already verified"]
    C -- "mismatch" --> E["[WARN] re-download"]
    B -- "no" --> E
    E --> F["resolve endpoint order:<br/>$HF_ENDPOINT → hf-mirror.com → huggingface.co"]
    F --> G["GET …/datasets/{repo_id}/resolve/main/{repo_path}"]
    G --> H["stream 1 MB chunks into *.part temp file"]
    H --> I{"SHA256 matches?"}
    I -- "no" --> J["delete .part, log [FAIL], advance endpoint"]
    J --> K{"endpoints remaining?"}
    K -- "yes" --> G
    K -- "no" --> Z2["RuntimeError: all endpoints exhausted"]
    I -- "yes" --> L["atomic replace: .part → final destination"]
    L --> Z3["[DONE] print size, MB/s throughput, SHA256 OK"]
```

Because both scripts are digest-pinned end-to-end, the *entire experimental record* is reproducible: if the upstream HuggingFace repo ever re-uploads a modified file, the download **refuses** it rather than silently producing different benchmark numbers. This is the same discipline applied to the checkpoint manifest on the weights side.

Sources: [download_datasets.py](scripts/download_datasets.py#L33-L80), [download_weights.py](scripts/download_weights.py#L65-L86), [download_datasets.py](scripts/download_datasets.py#L22-L30)

## Path Resolution and Cache Isolation

All destinations come from a single frozen dataclass, `ProjectPaths`, built in `paths.py`. The project root resolves from the `SCBRIDGE_ROOT` environment variable if set, otherwise by walking two directories up from the module file — meaning the package works **before editable installation** (each script also injects `src/` into `sys.path` for this reason). A sibling function, `configure_local_caches()`, additionally redirects Torch, Matplotlib, Numba, and HuggingFace caches into the workspace-internal `.cache/` directory, so first runs never write into `~/.cache` on shared machines.

| Registry field | Directory | Purpose |
| :--- | :--- | :--- |
| `data_raw` | `data/raw/` | SHA256-verified downloaded atlases |
| `data_processed` | `data/processed/` | Intermediate processing outputs |
| `data_demo` | `data/demo/` | Repo-bundled demo slices |
| `checkpoints` | `checkpoints/` | Downloaded / trained `.pt` weights |
| `outputs_runs` | `outputs/runs/` | Training run logs |
| `outputs_summary` | `outputs/summary/` | Measured experiment JSONs (incl. inventory) |
| `outputs_figures` | `outputs/figures/` | Generated 300 DPI figures |
| `cache_dir` | `.cache/` (plus `torch/`, `hf/`, `numba/`, `matplotlib/`, `scanpy/` subdirs) | Isolated third-party caches |

| Environment Variable | Effect |
| :--- | :--- |
| `SCBRIDGE_ROOT` | Overrides project root detection for non-standard checkouts |
| `HF_ENDPOINT` | Prepends a custom HuggingFace endpoint to the failover chain |
| `TORCH_HOME`, `HF_HOME`, `MPLCONFIGDIR`, `NUMBA_CACHE_DIR`, `XDG_CACHE_HOME` | Set (with `setdefault`) to `.cache/` subdirectories to keep caches in-workspace |

Sources: [paths.py](src/scbridge_fm/paths.py#L10-L28), [paths.py](src/scbridge_fm/paths.py#L31-L72), [download_datasets.py](scripts/download_datasets.py#L13-L16)

## Post-Download Validation: inspect_datasets.py and the Inventory

Downloading correct bytes is not the same as knowing what those bytes contain. `scripts/inspect_datasets.py` closes the loop: it re-opens every file in the registry with `inspect_h5ad`, which **auto-detects** the cell-type and batch annotation columns by scanning well-known candidate names (e.g. `Celltype`, `cell_type`, `batch`, `cancer_type` — with case-insensitive fallback), then records cell/gene counts, cell-type frequency distributions, expression value ranges, and sparsity. It then computes the **cross-organ gene intersection** — the set of gene symbols shared by all five atlases — which is exactly what the multi-organ pretraining vocabulary is built on, and writes everything to `outputs/summary/dataset_inventory.json`.

```bash
python scripts/inspect_datasets.py
# [OK] hpancreas/demo_train.h5ad | cells=10600 | genes=3000 | ct_col=Celltype (13) | batch_col=batch (1) | x=[0.0, 8.725]
# === Corpus Summary ===
# Total real human single cells across all 5 atlases: 71,658
```

Key fields persisted in the inventory JSON (a sample is already committed to the repository for browser-only reproduction):

| Field | Example (hpancreas train) | Meaning |
| :--- | :--- | :--- |
| `n_obs` / `n_vars` | 10600 / 3000 | Cells and genes in the slice |
| `celltype_col`, `n_celltypes`, `celltype_counts` | `Celltype`, 13, alpha=3136… | Annotation column + class balance |
| `batch_col`, `n_batches`, `batch_counts` | `batch`, 1, pancreas=10600 | Batch structure for domain alignment |
| `x_min`, `x_max`, `nnz_ratio` | 0.0 / 8.725 / 0.1015 | Expression range & sparsity (confirms log1p normalization) |
| `_summary.total_cells` | 71658 | Corpus-wide cell count |
| `_summary.shared_genes_all_organs` | (computed at inspect time) | Genes common to all 5 organs |

Note that loading is normalization-safe by design: `load_normalized_h5ad` detects raw counts (`max > 30`) and applies 1e4 target-sum normalization + `log1p`, while skipping the transform for already-normalized matrices — so the inventory's `x_max ≈ 8–9` values verify the atlases arrived pre-normalized. The measured inventory also powers the experiments dashboard without any retraining:

![Benchmark and Scaling Dashboard](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab5_benchmarks.png?raw=true)

Sources: [inspect_datasets.py](scripts/inspect_datasets.py#L18-L64), [data.py](src/scbridge_fm/data.py#L96-L127), [data.py](src/scbridge_fm/data.py#L144-L167), [data.py](src/scbridge_fm/data.py#L67-L93), [dataset_inventory.json](outputs/summary/dataset_inventory.json#L1-L52)

## Built-In Demo Slices: Zero-Download Start

For instant experimentation, the repository bundles three lightweight real-data slices in `data/demo/`: `hpancreas_demo.h5ad`, `ms_demo.h5ad`, and `myeloid_demo.h5ad`. These are *not* placeholders — they are real cross-platform tissue data, small enough to clone-and-run, and they are the default inputs in the CLI examples and the FastAPI workbench. This means the fastest beginner path is: clone the repo → `download_weights.py` (Path A) → immediately run `scbridge annotate --input data/demo/hpancreas_demo.h5ad --dataset hpancreas`. The full 500 MB corpus is only needed when you want to re-run pretraining or the benchmark suite.

```bash
# The zero-training smoke test, using only repo demo data + Path A weights:
scbridge status
scbridge annotate --input data/demo/hpancreas_demo.h5ad --dataset hpancreas
```

Sources: [README.md](README.md#L39-L40), [README.md](README.md#L126-L127), [README.md](README.md#L138-L151)

## Troubleshooting Acquisition Failures

Most acquisition issues reduce to three root causes: network reachability, checksum drift, and wrong working directory. Use this table to map symptom → remedy:

| Symptom | Likely Cause | Fix |
| :--- | :--- | :--- |
| `[FAIL] https://hf-mirror.com: …` then `[FAIL] https://huggingface.co: …` → `RuntimeError` | Both endpoints unreachable (firewall / offline) | Set `HF_ENDPOINT` to a reachable mirror, or use a proxy |
| `[WARN] Checksum mismatch …, re-downloading` (repeats) | Upstream file changed, or corrupted local copy | Run with `--force`; if it persists, report upstream drift — digest-pinned files must match exactly |
| `SHA256 mismatch for <checkpoint>` | GitHub Release asset corrupted in transit | Delete the file from `checkpoints/` and re-run `download_weights.py` |
| `FileNotFoundError` for `data/raw/...` in `inspect_datasets.py` prints `[MISSING]` | Dataset not downloaded yet, or run outside repo root | Run `download_datasets.py` first; scripts are self-locating via `parents[1]`, but `SCBRIDGE_ROOT` must point at a valid checkout if overridden |
| Downloads succeed but training sees wrong cache paths | Environment variables `TORCH_HOME` / `HF_HOME` already set externally | `configure_local_caches()` uses `setdefault`, so pre-existing env vars win — unset them to get in-workspace `.cache/` isolation |
| Slow transfers from `huggingface.co` | Default endpoint chosen because mirror failed earlier in the same run | Force mirror-first ordering with `export HF_ENDPOINT=https://hf-mirror.com` |

Sources: [download_datasets.py](scripts/download_datasets.py#L44-L80), [download_weights.py](scripts/download_weights.py#L81-L86), [paths.py](src/scbridge_fm/paths.py#L64-L72), [inspect_datasets.py](scripts/inspect_datasets.py#L24-L28)

## Where to Go Next

With artifacts verified in place, the natural progression is: run your first inference from the CLI ([CLI Workflows](4-cli-workflows)), or tour the interactive workbench that consumes these weights ([Web Workbench Tour](3-web-workbench-tour)). To understand *which* checkpoint tier to pick for your hardware, read [Model Tier Configuration](10-model-tier-configuration). To reproduce the full experiment suite on the freshly downloaded corpus, continue to [Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline), then interpret the outputs in [Figures and Measured Results](29-figures-and-measured-results) and validate your environment with [Testing Strategy](30-testing-strategy).