

Every model in Helical ships as a set of remote artifacts — model weights, tokenizer dictionaries, vocabularies, and configuration files — hosted on a dedicated S3 bucket. This page documents the machinery that brings those artifacts onto your machine: how file lists are declared in model configs, how the `Downloader` utility fetches and validates them, where they land on disk, and how to pre-populate the cache for offline or CI environments. By the end, you will be able to predict exactly what happens on disk and over the network the first (and every subsequent) time you instantiate a model.

Sources: [downloader.py](helical/utils/downloader.py#L27-L41), [paths.py](helical/constants/paths.py#L4-L8)

## Architecture Overview

The downloading system follows a **declare → fetch → validate → cache → load** pipeline with a deliberate separation of concerns: *configuration classes* own the knowledge of *which* files a model needs, while a single shared *utility class* owns *how* files are fetched and verified. The flow below traces the complete path of a model weight from the S3 bucket to an in-memory model.

```mermaid
flowchart LR
    A["Model Config<br/>(e.g. GeneformerConfig)<br/>builds list_of_files_to_download"] --> B["Model __init__<br/>instantiates Downloader()"]
    B --> C{"File in cache<br/>and valid?"}
    C -- "yes (or already validated<br/>this process)" --> E["Load weights from cache<br/>from_pretrained / torch.load"]
    C -- "missing or corrupt" --> D["download_via_name<br/>S3: helicalpackage (eu-west-2)"]
    D --> F["Atomic write<br/>.part temp → shutil.move"]
    F --> G["Post-download<br/>ETag / MD5 validation"]
    G --> E
```

The consumption contract is remarkably uniform across the model zoo. Whether the model is a single-cell RNA foundation model (Geneformer), a DNA model (Caduceus), or a multi-checkpoint model with vocabularies (TranscriptFormer), its constructor performs the identical two-line dance: build a `Downloader`, then iterate over `configurer.list_of_files_to_download` calling `download_via_name` for each entry. Once the loop completes, weights are guaranteed to exist at the cache paths referenced by the config's `files_config`, and the model loads them locally via `from_pretrained` or `torch.load`.

Sources: [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L171-L190), [geneformer/model.py](helical/models/geneformer/model.py#L88-L100), [caduceus/model.py](helical/models/caduceus/model.py#L66-L75), [transcriptformer/model.py](helical/models/transcriptformer/model.py#L70-L90)

## Cache Location and Directory Layout

The cache root is defined in a single constant, `CACHE_DIR_HELICAL`, resolving to `~/.cache/helical/models` by default. The module first checks for a `CACHE_DIR_HELICAL_PREFIX` environment variable; if present, the cache root becomes `<prefix>/.cache/helical/models` instead. This is the supported escape hatch for shared filesystems, Docker volumes, or read-only home directories.

Sources: [paths.py](helical/constants/paths.py#L1-L9)

Under this root, each model family owns a subdirectory whose structure mirrors the S3 key layout one-to-one — because `download_via_name` uses the file name *as* the S3 key and *as* the relative cache path simultaneously:

| Cache path (relative to `CACHE_DIR_HELICAL`) | Contents |
|---|---|
| `geneformer/{v1,v2,v3}/` | Token/gene/Ensembl dictionaries + per-model `config.json`, `training_args.bin`, weights (`pytorch_model.bin` for v1, `model.safetensors` for v2+) |
| `transcriptformer/{tf_sapiens,tf_metazoa,tf_exemplar}/` | `config.json`, `model_weights.pt`, `vocabs/*.h5` and `assay_vocab.json` |
| `uce/` | `4layer_model.torch`, `all_tokens.torch`, species metadata, `protein_embeddings/*.pt` |
| `scgpt/scGPT_CP/` | `vocab.json`, `best_model.pt` |
| `hyena_dna/` | Per-context-length `*.weights.ckpt` checkpoints |
| `caduceus/{model_name}/` | `model.safetensors` + `config.json` per architecture variant |
| `genept/genept_embeddings/` | `genept_embeddings.json` |

Sources: [ci/download_all.py](ci/download_all.py#L61-L130), [transcriptformer_config.py](helical/models/transcriptformer/transcriptformer_config.py#L134-L173)

One timing subtlety matters for deployment: the prefix environment variable is read at **module import time**, not at first use, because `_prefix = os.environ.get(...)` executes at the top level of `paths.py`. Set `CACHE_DIR_HELICAL_PREFIX` *before* importing any `helical` module, or the default home-directory path is already frozen.

Sources: [paths.py](helical/constants/paths.py#L4-L8)

## The Downloader Utility

`Downloader` in `helical/utils/downloader.py` is the single gateway for all remote artifacts. Its constructor configures a `requests.Session` with a sized connection pool (`pool_maxsize=100, pool_connections=100`), so bursts of parallel model loads do not exhaust sockets. Module-level constants tune the transfer: `CHUNK_SIZE` of 10 MiB for streamed writes and a `HEAD_TIMEOUT_SECONDS` of 10 for validation probes.

Sources: [downloader.py](helical/utils/downloader.py#L18-L41)

The class exposes two public methods with clearly divided responsibilities:

| | `download_via_name(name)` | `download_via_link(output, link)` |
|---|---|---|
| **Source** | Fixed S3 bucket `helicalpackage` in `eu-west-2`; `name` is the S3 key | Any explicit URL supplied by the caller |
| **Destination** | Always `CACHE_DIR_HELICAL / name` | Arbitrary caller-supplied `Path` |
| **Integrity checks** | HEAD-based ETag/size/MD5 validation before and after download | HTTP status-code check (200) only |
| **Existing file** | Skipped if valid; deleted and re-downloaded if corrupt | Never overwritten — logs and returns |
| **Primary consumers** | Model configs via `list_of_files_to_download` | One-off assets, e.g. test datasets in CI |

Sources: [downloader.py](helical/utils/downloader.py#L43-L129)

The **declare-once, consume-everywhere** pattern is what makes the system maintainable. A config class builds `list_of_files_to_download` as plain S3-relative names; `GeneformerConfig`, for instance, derives the list from its `model_map` — common dictionaries per version, plus a per-model weight file whose format depends on the model version (`model.safetensors` for v2/v3, `pytorch_model.bin` for v1). Model code then never references URLs at all:

```python
downloader = Downloader()
for file in self.configurer.list_of_files_to_download:
    downloader.download_via_name(file)
```

This exact snippet appears in `Geneformer.__init__`, `Caduceus.__init__`, and `TranscriptFormer.__init__`. After the loop, each model resolves concrete paths from its config — Geneformer and Caduceus pass `files_config["model_files_dir"]` (a `CACHE_DIR_HELICAL`-rooted path) straight into Hugging Face's `from_pretrained`, while TranscriptFormer reads `config.json` from the cache, merges it with the user's config, and points `load_checkpoint` at the cached `model_weights.pt` before a `torch.load(..., weights_only=True)`.

Sources: [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L171-L190), [geneformer/model.py](helical/models/geneformer/model.py#L88-L90), [caduceus/model.py](helical/models/caduceus/model.py#L66-L68), [transcriptformer/model.py](helical/models/transcriptformer/model.py#L70-L98)

> [!TIP]
> The per-process validation memo `_validated: set[Path]` is a **class attribute**, deliberately shared by all `Downloader` instances. Since callers build a fresh `Downloader` for every model they load, this design ensures a file HEAD-checked and MD5-verified once in a process (e.g., loading two models that share a tokenizer dictionary) is never re-verified — the cost of a second instantiation is a set lookup, not a network round-trip.

## Integrity Validation: ETags, MD5 and Offline Fallback

Caching without verification invites silent corruption, so `download_via_name` is built around a tri-state validator. The private `_validate(url, file_path)` issues a `HEAD` request (10-second timeout) against the S3 object and returns one of three outcomes: `True` (local copy matches remote), `False` (local copy missing or mismatched), or `None` (the remote could not be asked at all). This tri-state is the crux of the design — it distinguishes *verified good* from *unverified but plausible*.

```mermaid
flowchart TD
    V["_validate(url, file_path)"] --> Q1{"Local file<br/>exists?"}
    Q1 -- no --> R["False"]
    Q1 -- yes --> Q2{"HEAD request<br/>succeeds within 10s?"}
    Q2 -- no --> N["None — fall back to cache<br/>(warning logged)"]
    Q2 -- yes --> Q3{"Content-Length matches<br/>local file size?"}
    Q3 -- no --> R["False — corrupt"]
    Q3 -- yes --> Q4{"Single-part ETag<br/>(no '-' suffix)?"}
    Q4 -- yes --> Q5{"Local MD5 == ETag?"}
    Q5 -- no --> R
    Q5 -- yes --> OK["True — cache valid"]
    Q4 -- no --> OK["True — size check sufficient"]
```

Sources: [downloader.py](helical/utils/downloader.py#L138-L176)

Two validation details are worth understanding precisely. First, the ETag comparison has a *multipart escape hatch*: S3 assigns multipart uploads an ETag containing a `-` (e.g., `"abc123-4"`), which is not a plain MD5 — in that case only the size check is applied, whereas single-part ETags are compared against a locally computed, chunked MD5 digest (`_md5_checksum` reads the file in 1 MiB chunks). Second, the `None` path is an intentional **offline resilience guarantee**: if the HEAD request raises or returns an error status, the cached copy is kept with a warning ("Could not check ... against the remote copy. Using the cached file.") rather than deleted. The module header explains why the timeout exists at all — without one, a firewall silently dropping packets would make the check hang forever and the cached file would never be used.

Sources: [downloader.py](helical/utils/downloader.py#L104-L119), [downloader.py](helical/utils/downloader.py#L162-L183), [downloader.py](helical/utils/downloader.py#L22-L24)

**Atomic publication** protects against a subtler failure mode: a half-written file being mistaken for a valid cache entry. `download_via_link` streams the response into a sibling temp file named `<output>.<uuid>.part`, then publishes it with `shutil.move` — a rename where the filesystem supports one, a copy where it does not. The `finally` block unlinks the temp file even on failure. Consequently, a process starting concurrently against the same model can never observe a partial file, and the corruption-cleanup path in `download_via_name` (which unlinks and re-downloads invalid files) can never race with an in-flight writer. When the remote's total length is unknown, the content is written directly without a progress bar; otherwise a `tqdm` bar tracks streamed 10 MiB chunks.

Sources: [downloader.py](helical/utils/downloader.py#L43-L90)

> [!TIP]
> Downloads are validated **again after download** (`check_file_valid`): if a freshly fetched file fails the ETag/size/MD5 comparison, `download_via_name` raises `ValueError` instead of caching the bad bytes. When debugging mysterious "failed validation after download" errors, check for proxies or mirrors that rewrite response bodies — the local copy will have the right name but a mismatched digest.

One import-time quirk completes the picture: the module opens with `requests_cache.uninstall_cache()`. The `pybiomart` dependency installs a global `requests-cache`, which would otherwise serve stale cached responses to the very HEAD requests the validator relies on. Uninstalling it at import guarantees validation always probes the live remote.

Sources: [downloader.py](helical/utils/downloader.py#L1-L3)

## Pre-Downloading Weights for Offline or CI Environments

First model instantiation triggers downloads transparently, but two scenarios call for explicit pre-population: air-gapped machines (where the first run must not touch the network) and CI pipelines (where warm caches cut runtime and flaky-network risk). The repository's own CI answers this with `ci/download_all.py`, a script that walks every supported model's file manifest and calls `download_via_name` for each — UCE, scGPT, Geneformer v1/v2 (with per-version common files and per-model weights), HyenaDNA, Caduceus, and GenePT — plus two evaluation datasets fetched with `download_via_link`.

Sources: [ci/download_all.py](ci/download_all.py#L57-L93)

To warm a cache for your own environment, you can reuse the same primitives directly:

```python
from helical.utils.downloader import Downloader

downloader = Downloader()
downloader.display = False  # suppress progress bars, as CI does

# S3 name = cache-relative path, e.g. resolves to:
# https://helicalpackage.s3.eu-west-2.amazonaws.com/geneformer/v2/gf-12L-38M-i4096/model.safetensors
downloader.download_via_name("geneformer/v2/gf-12L-38M-i4096/model.safetensors")
downloader.download_via_name("scgpt/scGPT_CP/best_model.pt")

# Arbitrary-URL assets go through download_via_link with an explicit output path
downloader.download_via_link(
    Path("yolksac_human.h5ad"),
    "https://huggingface.co/datasets/helical-ai/yolksac_human/resolve/main/data/17_04_24_YolkSacRaw_F158_WE_annots.h5ad?download=true",
)
```

Note the asymmetry in the last call: `download_via_link` writes wherever you point it — the CI script places test datasets in the working directory, not the cache — so it is the right tool only for non-model assets. Combined with `CACHE_DIR_HELICAL_PREFIX` (set before import), a warmed cache directory can be moved between machines, mounted as a volume, or shared read-only across a cluster.

Sources: [downloader.py](helical/utils/downloader.py#L43-L97), [ci/download_all.py](ci/download_all.py#L58-L61), [ci/download_all.py](ci/download_all.py#L132-L142)

## Behavior Matrix and Troubleshooting

The full decision logic of `download_via_name` compresses into a compact set of guarantees. Use this matrix to predict system behavior and diagnose anomalies:

| Scenario | What happens | Underlying mechanism |
|---|---|---|
| File cached, remote unreachable (offline/firewall) | Warning logged; cached file used as-is | `_validate` returns `None` → fallback branch |
| File cached and valid | Skipped; one HEAD (+MD5 for single-part ETags) paid once per process | Tri-state validator + `_validated` memo |
| Same file requested twice in one process | Immediate return, zero network traffic | Class-level `_validated` set |
| Cached file corrupted (size/MD5 mismatch) | Unlinked, re-downloaded, re-validated | `False` branch → `download_via_link` → post-check |
| Downloaded file still invalid | `ValueError: File ... failed validation after download` | `check_file_valid` after download |
| Crash mid-download | Nothing published; `.part` temp removed in `finally` | UUID temp file + `shutil.move` |
| Two processes fetching the same file concurrently | Neither observes a partial file | Atomic `.part` → rename publication |

Sources: [downloader.py](helical/utils/downloader.py#L99-L129), [downloader.py](helical/utils/downloader.py#L43-L90)

## Summary and Next Steps

The downloading layer is a study in contract-driven design: configs declare *what*, `Downloader` owns *how*, and model constructors merely orchestrate the two. Its guarantees — tri-state validation with offline fallback, atomic publication, process-wide memoization — mean the first `Geneformer(...)` call in a fresh environment is the only expensive one. To go further, the natural reading path is backward into the configuration layer that builds these file lists and forward into how the framework grows: [Model Configuration System](9-model-configuration-system) explains the config objects behind `list_of_files_to_download`; [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy) situates the model constructors that invoke it; [Adding a New Model](21-adding-a-new-model) shows how to wire a new model into this exact pattern; and [Testing and CI Practices](22-testing-and-ci-practices) covers how `ci/download_all.py` fits into the broader CI strategy.