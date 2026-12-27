

This page documents the data layer of **scfm-benchscope**: how raw single-cell datasets (H5AD/CSV) are ingested, how the shared Scanpy preprocessing chain (QC → normalization → HVG selection) is applied, how gene identifiers are harmonized across model vocabularies, and how model-specific serialization happens before embeddings are extracted. Everything here revolves around a single artifact — the `anndata.AnnData` object — which every downstream component (extractors, metrics, reporting) consumes. For orchestration of *when* this code runs, see [Experiment Runner Pipeline](7-experiment-runner-pipeline); for the feature matrices that come *after* this stage, see [Embedding Extractor Interface](10-embedding-extractor-interface).

## Pipeline Position and Core Concepts

The `scfm_cancer_eval/data` package implements a loader hierarchy with a deliberate contract split: **`load()`** materializes a raw AnnData from disk and harmonizes metadata, the **shared preprocessing chain** (`qc` / `scale` / `hvg`) lives on the base class so every loader inherits identical semantics, and **`prepare_data()`** performs model-specific finalization (binning, tokenization exports) in subclasses. This separation means the same dataset YAML produces the same intermediate AnnData regardless of which foundation model consumes it — only the last step diverges.

```mermaid
flowchart TD
    CFG["Experiment config (params dict)"] --> SEL{"Loader subclass"}
    SEL -->|CSV matrix + label column| CSVL["CSVDataLoader"]
    SEL -->|generic .h5ad| H5["H5ADLoader"]
    SEL -->|Geneformer| GF["GFLoader"]
    SEL -->|scGPT| SG["scgptLoader"]
    CSVL --> L1["load(): DataFrame to AnnData"]
    H5 --> L2["load(): read_h5ad + label/batch aliases + layer swap + obs filter"]
    GF --> L2
    SG --> L2
    L1 --> PP["Shared chain inherited from DataLoader"]
    L2 --> PP
    PP --> QC["qc(): filter_cells / filter_genes"]
    QC --> SC["scale(): normalize_total + log1p"]
    SC --> HVG["hvg(): highly_variable_genes"]
    HVG --> PD["prepare_data(): model-specific serialization"]
    PD --> EX["Embedding extractor consumes AnnData"]
```

Sources: [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L95-L143), [gf_loader.py](src/scfm_cancer_eval/data/gf_loader.py#L20-L26), [scgpt_loader.py](src/scfm_cancer_eval/data/scgpt_loader.py#L6-L30)

## Loader Class Hierarchy

`DataLoader` is the abstract base: its constructor reads the common parameter set (`path`, `layer_name`, `label_key`, `batch_key`, optional `train_test_split` / `cv_splits`), derives the dataset name from the file basename, and requires subclasses to implement `load()` and optionally `prepare_data()` [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L95-L143). Two concrete generic loaders exist — `CSVDataLoader` (wraps a `pd.read_csv` frame, splitting the `label` column into `obs`) and `H5ADLoader` [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L305-L327). Model-oriented loaders are intentionally thin: `GFLoader` and `scgptLoader` both subclass `H5ADLoader` and inherit all of its loading and harmonization logic, adding only a `prepare_data` override where the target model demands it.

| Class | Module | Input format | Target model family | `prepare_data` behavior |
|---|---|---|---|---|
| `DataLoader` | data_loader.py | — (contract) | — | abstract no-op |
| `CSVDataLoader` | data_loader.py | CSV with `label` column | tabular baselines | inherits no-op |
| `H5ADLoader` | data_loader.py | `.h5ad` | most extractors | writes processed `.loom`/`.h5ad` |
| `GFLoader` | gf_loader.py | `.h5ad` | Geneformer | loom/h5ad export for `TranscriptomeTokenizer` |
| `scgptLoader` | scgpt_loader.py | `.h5ad` | scGPT | value binning (51 bins) via scGPT `Preprocessor` |
| `scf_loader` | scf_loader.py | `.h5ad` | scFoundation | scFoundation-specific preparation |

Sources: [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L305-L384), [gf_loader.py](src/scfm_cancer_eval/data/gf_loader.py#L7-L26), [scgpt_loader.py](src/scfm_cancer_eval/data/scgpt_loader.py#L6-L35)

## Configuration Parameters

Loaders are pure configuration consumers — they accept a `params` dict validated by `validate_config` (only `path` is mandatory) and never reach into global state except for `BASE_PATH` when resolving split files [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L113-L121). The table below summarizes every key the data layer reads; these keys originate from the YAML composition system described in [YAML Composition System](8-yaml-composition-system).

| Key | Consumed by | Meaning |
|---|---|---|
| `path` | all loaders | dataset file path; dataset name = basename minus extension |
| `layer_name` | `DataLoader`, `H5ADLoader` | which `adata.layers` entry becomes `X` (`'X'` = keep default) |
| `label_key` | `H5ADLoader` | obs column aliased to the canonical `obs['label']` |
| `batch_key` | `H5ADLoader` | obs column aliased to the canonical `obs['batch']` |
| `load_raw` | `H5ADLoader` | if true, replaces data with `adata.raw.to_adata()` |
| `filter` | `H5ADLoader` | list of `{"column": ..., "values": [...]}` obs filters |
| `train_test_split` | `H5ADLoader` | path (relative to `BASE_PATH`) to a JSON split file |
| `cv_splits` | `H5ADLoader` | path to a JSON cross-validation split file |

Sources: [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L97-L111), [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L330-L342)

## The Loading Stage: H5ADLoader

`H5ADLoader.load()` performs five ordered transformations on a freshly read `ad.read_h5ad` object [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L344-L371). First, it creates canonical alias columns: `obs['label']` from `label_key` and `obs['batch']` from `batch_key`, so every downstream component can rely on fixed names regardless of dataset vocabulary. Second, if `load_raw` is set, the matrix is swapped for the `adata.raw` payload (typically the unprocessed counts preserved alongside a normalized analysis object). Third, if `layer_name` is not `'X'`, the current `X` is stashed as `layers['original_X']` and the requested layer is promoted. Fourth, an optional `filter` list is applied as successive `obs` subsetting. Fifth, split definitions are lazily loaded from JSON files resolved against `BASE_PATH` and kept in-memory (`train_test_split_dict`, `cv_split_dict`) rather than applied here — the splitting itself belongs to the classification tasks page [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L373-L384).

> [!TIP]
> AnnData slicing returns a **view**, not a copy. `_filter` explicitly detects `is_view` and calls `.copy()` because later steps (HVG writes to `.var`/`.uns`) would otherwise trigger `ImplicitModificationWarning` and silently mutate the parent object — a classic single-cell bug class this loader defends against at the boundary.

Sources: [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L344-L384), [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L145-L160)

## The Shared Preprocessing Chain

Three methods form the deterministic preprocessing backbone, each a thin, logged wrapper over Scanpy so that behavior is auditable from experiment logs. `qc(min_genes, min_cells)` computes `calculate_qc_metrics` then applies `sc.pp.filter_cells` and `sc.pp.filter_genes` [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L162-L177). `scale(normalize, target_sum, apply_log1p)` applies `normalize_total` and/or `log1p` to `X` [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L179-L202). `hvg(...)` is the most sophisticated: it supports batch-aware selection, computing from a specific layer, optional subsetting, and two protective modes detailed below [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L204-L302).

| Method | Scanpy operations | Key parameters | Notes |
|---|---|---|---|
| `_filter` | obs subsetting | `{column: [values]}` entries | copies views defensively |
| `qc` | `calculate_qc_metrics`, `filter_cells`, `filter_genes` | `min_genes`, `min_cells` | also produces `obs['total_counts']` used later by `prepare_data` |
| `scale` | `normalize_total`, `log1p` | `normalize`, `target_sum`, `apply_log1p` | mutates `X` in place |
| `hvg` | `highly_variable_genes` | see next table | layer-aware, non-destructive options |

The `hvg` method solves a real tension in foundation-model evaluation: Geneformer-family models need **raw counts**, while Seurat-flavor HVG selection expects **log-normalized** values. Two flags reconcile this. `preserve_counts=True` snapshots the current `X` into `layers[counts]` *before* any downstream transform runs, preserving the count matrix for later tokenization [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L239-L248). `normalize_before_hvg=True` copies the source matrix into a scratch layer (`hvg_working`), normalizes and log-transforms *that layer only*, and points `sc.pp.highly_variable_genes` at it — leaving raw counts in `X` untouched [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L250-L281).

| `hvg` parameter | Purpose | Default |
|---|---|---|
| `n_top_genes` | number of genes to keep | required |
| `flavor` | `seurat` / `seurat_v3` selection method | required |
| `batch_key` | batch-aware HVG selection | `None` |
| `subset` | drop non-HVG genes in place | `True` |
| `layer` | compute HVGs from this layer instead of `X` | `None` |
| `preserve_counts` | snapshot `X` → `layers[counts]` before transforms | `False` |
| `normalize_before_hvg` | normalize/log1p in a scratch layer for HVG computation | `False` |
| `counts_layer` | name of the preserved-counts layer | `"counts"` |

> [!TIP]
> The counts-preservation pattern is the linchpin of the whole pipeline: because `qc` → `scale` → `hvg` mutate `X` in place, `preserve_counts` must be set on the `hvg` call **before** normalization-heavy flows, or the count snapshot for Geneformer tokenization is lost.

Sources: [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L162-L302), [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L239-L281)

## Gene Identifier Harmonization

Foundation models speak different gene dialects: Geneformer wants symbol→Ensembl lookups, scFoundation expects HGNC symbols, scGPT reads `var['gene_name']`, and raw h5ads often carry versioned GENCODE labels like `ENSG00000237491.8_4`. The data layer normalizes all of this with regex-based stable-ID extraction (`_ENSEMBL_IN_VAR`) and case/suffix-insensitive normalization helpers at module scope [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L21-L48). A crucial robustness feature is `_coerce_to_ensembl_symbol_map`, which **auto-detects the orientation** of an incoming mapping by sampling whether keys or values look like Ensembl IDs, inverting symbol→Ensembl dicts on the fly (with collision warnings) [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L51-L92).

`H5ADLoader` exposes two complementary harmonization methods, visualized below:

```mermaid
flowchart LR
    subgraph INPUT["Input mapping sources"]
        P1[".pkl file (dict or Geneformer-style dict)"]
        P2["directory with gene_name_id_dict.pkl"]
        P3["inline dict"]
    end
    INPUT --> CO["Coerce + orientation auto-detection"]
    CO --> ME["map_ensembl: keep symbol var_names,<br/>write var ensembl_id column,<br/>drop unmapped genes"]
    CO --> MG["map_ensembl_to_gene_names:<br/>rename var_names Ensembl to symbols,<br/>var_names_make_unique"]
    ME --> OUT1["AnnData ready for Geneformer / CellPLM"]
    MG --> OUT2["AnnData ready for scFoundation / HGNC panels"]
```

`map_ensembl` resolves each `var_names` entry through a three-tier fallback — direct symbol lookup, uppercase-key retry (Geneformer dicts use uppercase symbols; h5ads mix case), then parsing embedded `ENSG…` IDs from versioned labels — writes the result into `var['ensembl_id']`, and drops unmapped genes with a logged warning [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L386-L458). Its inverse, `map_ensembl_to_gene_names`, resolves Ensembl stable IDs to symbols, renames `var_names`, and calls `var_names_make_unique()` because duplicated symbols are common after dropping version suffixes [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L460-L549). Both methods fail loudly (`ValueError`) if *every* gene is unmapped, with diagnostic examples of `var_names` and dict keys embedded in the message — this is the intended failure mode for a misconfigured `gene_name_id_dict` path rather than a silent empty matrix. The Geneformer dictionary itself is loaded by `get_gene_name_ensembl_map`, which returns both orientations from a single `gene_name_id_dict.pkl` [gf_loader.py](src/scfm_cancer_eval/data/gf_loader.py#L7-L18).

Sources: [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L21-L92), [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L386-L549), [gf_loader.py](src/scfm_cancer_eval/data/gf_loader.py#L7-L18)

## Model-Specific Data Preparation

The `prepare_data` contract is where the shared AnnData forks into model-ready artifacts. The generic `H5ADLoader.prepare_data` writes the processed object to `processed_data/<dataset>.loom` or `.h5ad`, first aliasing `obs['n_counts'] = obs['total_counts']` (produced by the `qc` step) and recording `obs['adata_order']` so cell identity survives tokenization [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L551-L570). `GFLoader` relies on exactly this inherited method — the Geneformer `TranscriptomeTokenizer` consumes the exported loom, which is why `GFLoader` is only three lines of subclass [gf_loader.py](src/scfm_cancer_eval/data/gf_loader.py#L20-L26).

`scgptLoader.prepare_data` instead runs the official **scGPT `Preprocessor`** with `n_bins=51`, writing discretized values to `layers['X_binned']`, passing the loader's `batch_key` through for batch-aware binning, and densifying sparse `X` first since the preprocessor requires dense input [scgpt_loader.py](src/scfm_cancer_eval/data/scgpt_loader.py#L13-L30). An analogous `scf_loader.py` module serves scFoundation; its tensorization contract extends further into the features package, where `main_gene_selection` zero-pads expression matrices to the fixed 19,264-gene scFoundation vocabulary (recording a `mask` marking padded genes) [load.py](src/scfm_cancer_eval/features/load.py#L157-L179), and the inference entrypoint dispatches across npz/h5ad/npy/csv inputs, applies `log1p(x/sum × 10⁴)` normalization with per-cell `log10(total count)` appended as resolution tokens when `pre_normalized='F'` [get_embedding.py](src/scfm_cancer_eval/features/get_embedding.py#L75-L99), [get_embedding.py](src/scfm_cancer_eval/features/get_embedding.py#L156-L182).

| Model | Loader | `prepare_data` artifact | Key detail |
|---|---|---|---|
| Geneformer | `GFLoader` | `.loom` / `.h5ad` in `processed_data/` | `n_counts` + `adata_order` aliases required by tokenizer |
| scGPT | `scgptLoader` | binned values in `layers['X_binned']` | 51 bins, batch-aware, dense input |
| scFoundation | `scf_loader` + features pkg | 19,264-gene padded matrix | zero-padding mask; log-normalized + resolution tokens |

Sources: [data_loader.py](src/scfm_cancer_eval/data/data_loader.py#L551-L570), [gf_loader.py](src/scfm_cancer_eval/data/gf_loader.py#L20-L26), [scgpt_loader.py](src/scfm_cancer_eval/data/scgpt_loader.py#L13-L30), [load.py](src/scfm_cancer_eval/features/load.py#L157-L179), [get_embedding.py](src/scfm_cancer_eval/features/get_embedding.py#L75-L99)

## Summary and Next Steps

The data layer's design principle is **progressive specialization**: one shared AnnData pipeline guarantees that QC, normalization, HVG selection, and gene-ID harmonization are identical across all foundation models, while thin `prepare_data` overrides absorb the only legitimate point of divergence — model-specific input formats. When extending the benchmark with a new model, you typically add one loader subclass with a single `prepare_data` method rather than touching the shared chain; the full integration workflow is covered in [Evaluating Your Own Model](5-evaluating-your-own-model) and [Adapter Protocol and Evaluate API](13-adapter-protocol-and-evaluate-api).

Recommended reading order from here:

- [Embedding Extractor Interface](10-embedding-extractor-interface) — how the prepared AnnData is transformed into cell embeddings
- [Benchmark Metrics Suite](11-benchmark-metrics-suite) — how embeddings are scored (neighbor graphs, scIB metrics)
- [Classification and Finetuning Tasks](12-classification-and-finetuning-taskss) — how `train_test_split` / `cv_splits` JSONs are actually applied
- [Experiment Runner Pipeline](7-experiment-runner-pipeline) — how loaders are instantiated and sequenced per experiment
