

Gene identifier normalization is the process that guarantees every gene axis in an `AnnData` object carries **two synchronized annotations** — the official gene symbol (`gene_symbol`) and its Ensembl Gene ID (`gene_ensembl`) — regardless of what format the source data provides. This page explains why nanomirrors enforces this dual contract, how the normalization pipeline fills in missing identifiers using the MyGene.info service, how schema validation gates the process, and how each downstream model resolves these identifiers against its own vocabulary. It sits at the boundary between the [AnnData Input Schema](14-anndata-input-schema-and-conventions) contract and model-specific input encoding.

Sources: [schema.py](src/nanomirrors/data/schema.py#L19-L20), [utils.py](src/nanomirrors/data/utils.py#L4-L12)

## The Dual-Identifier Contract

nanomirrors standardizes on two reserved column names in `adata.var`: `gene_symbol` and `gene_ensembl`. These constants are defined once in the schema module and mirrored in the dataset module, so every layer of the library references identifiers by the same name. The contract exists because different foundation models resolve gene identity differently — Geneformer tokenizes by canonical Ensembl ID, scGPT matches strings against a fixed vocabulary, and State looks up perturbation features by gene symbol — so carrying both identifiers lets a single dataset feed every model without manual re-annotation.

Sources: [schema.py](src/nanomirrors/data/schema.py#L19-L20), [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L11-L12), [data/__init__.py](src/nanomirrors/data/__init__.py#L1-L15)

The normalization functions are exported directly from the package root of the data layer, making them first-class public API alongside `validate_adata`, `load_dataset`, and the dataset classes. This signals the intended workflow: load or receive an `AnnData`, run normalization, then validate — in that order — before handing data to any trainer.

Sources: [data/__init__.py](src/nanomirrors/data/__init__.py#L1-L15)

## Schema Enforcement at Ingestion

`validate_adata` requires both `gene_symbol` and `gene_ensembl` in `adata.var` for **every** validation mode — even the lightweight (non-perturbation) check, which only additionally requires `organism` in `adata.uns`. If either gene column is absent, validation raises a `ValueError` immediately. This design makes normalization a hard precondition: a dataset that skips the `add_gene_symbol_and_ensembl` step cannot silently pass into training.

Sources: [schema.py](src/nanomirrors/data/schema.py#L22-L41), [schema.py](src/nanomirrors/data/schema.py#L53-L55)

In the perturbation-response-prediction entry point, validation is invoked right after data loading — whether the data came from a local file, a URL, or the bundled Hub datasets — so identifier completeness is verified before splits are computed or encoders are constructed.

Sources: [tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L108-L120)

Note that the `organism` key in `adata.uns` matters here too: normalization and validation are organism-aware (the schema defines the `organism` uns key), because MyGene.info mapping quality depends on correct species selection.

Sources: [schema.py](src/nanomirrors/data/schema.py#L10-L13), [utils.py](src/nanomirrors/data/utils.py#L4-L6)

## The Normalization Pipeline: `add_gene_symbol_and_ensembl`

The function inspects `adata.var` and dispatches over four possible states, ultimately guaranteeing that both columns exist. Its decision logic follows this flow:

```mermaid
flowchart TD
    A[adata.var inspection] --> B{gene_ensembl exists?}
    B -- "no" --> C{gene_symbol exists?}
    B -- "yes" --> D{gene_symbol exists?}
    C -- "no" --> E[var_names_make_unique]
    E --> F{var_names start with 'ENS'?}
    F -- "yes" --> G[Assume Ensembl:<br/>var_names → gene_ensembl<br/>convert → gene_symbol]
    F -- "no" --> H[Assume symbol:<br/>var_names → gene_symbol<br/>convert → gene_ensembl]
    C -- "yes" --> I[Derive gene_ensembl<br/>via symbol→ensembl]
    D -- "no" --> J[Derive gene_symbol<br/>via ensembl→symbol]
    D -- "yes" --> K[No-op: both present]
    G --> L[assert both columns exist]
    H --> L
    I --> L
    J --> L
    K --> L
```

Sources: [utils.py](src/nanomirrors/data/utils.py#L4-L42)

| State on entry | `var_names_make_unique()`? | Identifier source | Conversion invoked |
|---|---|---|---|
| Neither column exists, names look like Ensembl (`ENS…`) | Yes | `var_names` → `gene_ensembl` | `convert_ensembl_to_symbol` |
| Neither column exists, names look like symbols | Yes | `var_names` → `gene_symbol` | `convert_symbol_to_ensembl` |
| Only `gene_ensembl` | No | Existing column | `convert_ensembl_to_symbol` |
| Only `gene_symbol` | No | Existing column | `convert_symbol_to_ensembl` |
| Both exist | No | — | None (no-op) |

Sources: [utils.py](src/nanomirrors/data/utils.py#L14-L38)

The format heuristic is deliberately simple: if the first `var_name` starts with `"ENS"`, the whole axis is treated as Ensembl IDs. The `var_names_make_unique()` call only happens in the neither-column case, protecting against duplicate row names before they are promoted into columns — duplicate columns would collapse under `.map()` semantics later. The function finishes with an assertion that both columns now exist, converting any upstream mapping failure into an immediate, loud failure rather than a downstream silent mismatch.

Sources: [utils.py](src/nanomirrors/data/utils.py#L15-L17), [utils.py](src/nanomirrors/data/utils.py#L38)

> [!TIP]
> The `"ENS"` prefix check reads only `adata.var_names[0]` — the entire gene axis is classified by the first row. If your dataset mixes identifier styles or its first gene happens to be an ordered non-Ensembl label, add the columns explicitly yourself rather than relying on inference.

## Remote Annotation Resolution via MyGene.info

Both conversion directions are implemented as thin wrappers over `mygene.querymany`, a batch annotation service. The two functions are symmetric in signature — a list of identifiers and an organism string, returning a `dict[str, str | None]` keyed by the *original* input strings:

| Function | Query scope | Requested field | Return value |
|---|---|---|---|
| `convert_ensembl_to_symbol` | `ensembl.gene` | `symbol` | raw Ensembl ID (incl. version) → gene symbol |
| `convert_symbol_to_ensembl` | `symbol` | `ensembl.gene` | gene symbol → Ensembl Gene ID |

Sources: [utils.py](src/nanomirrors/data/utils.py#L44-L63), [utils.py](src/nanomirrors/data/utils.py#L65-L88)

Three edge cases are handled explicitly. First, Ensembl inputs may carry version suffixes (e.g., `ENSG00000141510.16`); the query strips the suffix but the returned dict is keyed by the **original raw string**, so callers never need to pre-clean their data. Second, MyGene.info may return the Ensembl match as either a dict or a list of dicts (one gene can map to multiple Ensembl entries across assemblies); `_get_ensembl_id` normalizes both shapes and takes the first hit. Third, unmapped identifiers resolve to `None` rather than raising — a design choice that keeps normalization non-blocking but requires downstream consumers to tolerate missing entries (for instance, Geneformer's trainer calls `.dropna()` on the derived column before use).

Sources: [utils.py](src/nanomirrors/data/utils.py#L46-L48), [utils.py](src/nanomirrors/data/utils.py#L67-L73), [models/geneformer/training_geneformer.py](src/nanomirrors/models/geneformer/training_geneformer.py#L216-L218)

> [!TIP]
> Because queries run against a remote service, `None` values in `gene_symbol`/`gene_ensembl` are a normal outcome for obsolete or obscure identifiers, not an error signal. Treat a high `None` rate as an organism-mismatch symptom (`species=organism` is passed straight through to `querymany`) rather than a bug in the mapping code.

## Downstream Consumption: How Each Model Resolves Gene Identity

Normalization's output is consumed differently per model. Understanding the resolution strategy of each explains *why* the dual contract exists:

| Model | Column consumed | Resolution strategy | Unmapped behavior |
|---|---|---|---|
| Geneformer | `adata.var['gene_ensembl']` | Canonicalization chain (see below) via vocab dictionaries fetched from HF Hub | Collected into `unknowns` / `uncovered_retained_genes` sets |
| scGPT | `gene_names` list (dataset order) | Direct string membership test against `vocab.json` from `wanglab/scGPT-human` | Filtered out during vocab alignment; constructor records `unknowns` |
| State | Perturbation labels (gene symbols, `+`-joined) | Lookup in pretrained `perturbation_features` dict keyed by symbol | Zero-vector `unknown_perturbation_feature` |

Sources: [models/geneformer/training_geneformer.py](src/nanomirrors/models/geneformer/training_geneformer.py#L215-L219), [models/scgpt/input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L50-L57), [models/scgpt/input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L172-L178), [models/state/input_encoding_state.py](src/nanomirrors/models/state/input_encoding_state.py#L91-L100)

Geneformer is the most demanding consumer because its vocabulary is keyed by canonical Ensembl IDs, but perturbation labels arrive as symbols. Its tokenizer therefore carries three lookup dictionaries downloaded from `ctheodoris/Geneformer`: a token dictionary, a gene-median dictionary, an Ensembl mapping (old↔current ID versions), and a symbol→Ensembl map. The `_canonical_gene` resolution chain runs in fixed order:

```mermaid
flowchart LR
    A["Raw gene string<br/>(symbol or Ensembl, maybe versioned)"] --> B["strip whitespace"]
    B --> C{"starts with 'ENS'?"}
    C -- "no" --> D["symbol → Ensembl<br/>via gene_symbol_to_ensembl_dict"]
    C -- "yes" --> E["strip version suffix<br/>only if digits after dot"]
    D --> E
    E --> F["current → canonical ID<br/>via ensembl_mapping_dict"]
    F --> G["Canonical vocab key"]
```

Sources: [models/geneformer/input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L46-L59), [models/geneformer/input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L307-L354)

During `encode`, the tokenizer walks the gene axis once: each canonical ID that survives is mapped to its token, and **duplicate entries for the same canonical gene have their expression values summed** rather than dropped — so versioned or symbol-duplicated inputs collapse correctly into one aligned column. Genes absent from either the vocab or median dictionary are reported in the output's `unknown_genes` set.

Sources: [models/geneformer/input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L143-L170)

The same `_canonical_gene` machinery is reused when *editing* token sequences for perturbed cells: perturbation labels (symbols or IDs, `+`-separated) are canonicalized, translated to tokens, and asserted to be present in the retained baseline sequence — a hard failure if the perturbation gene was dropped earlier, which is exactly why the tokenizer's `retain_genes` path guarantees perturbation targets stay in the input.

Sources: [models/geneformer/input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L245-L273), [models/geneformer/input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L61-L106)

## Identity Resolution Chain: End-to-End View

The concept relationship diagram below shows how the pieces interact — from raw data through normalization, validation, and per-model resolution:

```mermaid
flowchart TD
    subgraph Ingestion
        RAW["Raw AnnData<br/>(X + partial var annotation)"]
        NORM["add_gene_symbol_and_ensembl<br/>(mygene.querymany)"]
        VAL["validate_adata<br/>(hard schema gate)"]
    end
    subgraph Contract["adata.var contract"]
        GS["gene_symbol"]
        GE["gene_ensembl"]
    end
    subgraph Consumers["Model input encoders"]
        GF["GeneformerTokenizer<br/>_canonical_gene chain"]
        SGPT["scGPTTokenizer<br/>vocab membership"]
        ST["StateInputEncoderForPerturbation<br/>symbol-keyed features"]
    end
    RAW --> NORM --> VAL --> GS & GE
    GS -- "State: perturbation label lookup" --> ST
    GE -- "Geneformer: gene_names axis" --> GF
    GS -- "optional: _canonical_gene symbol branch" --> GF
    GE -- "scGPT: axis order + vocab" --> SGPT
```

Sources: [utils.py](src/nanomirrors/data/utils.py#L4-L42), [schema.py](src/nanomirrors/data/schema.py#L22-L59)

## Edge Cases and Pitfalls

| Scenario | Behavior | Recommendation |
|---|---|---|
| Mixed identifier styles in one axis | Classified entirely by first `var_name`'s `"ENS"` prefix | Pre-populate `gene_symbol`/`gene_ensembl` explicitly |
| Duplicate `var_names` | Deduplicated via `var_names_make_unique()` — but only in the neither-column branch | Inspect `adata.n_vars` before/after; row drops are possible |
| Versioned Ensembl IDs (`ENSG…​.16`) | Version stripped for query; raw string kept as dict key | Safe to pass through unmodified |
| Identifier unmapped by MyGene.info | `None` in derived column; no exception | Check `species=organism`; use Hub datasets for known-good annotation |
| Perturbation gene missing from Geneformer vocab | Skipped silently in `edit`; retained-gene gaps tracked in `uncovered_retained_genes` | Review encoder warnings before interpreting results |
| Perturbation target dropped from baseline sequence | Hard `ValueError` in `edit` ("targets were not retained") | Ensure perturbation genes survive `retain_genes` truncation |

Sources: [utils.py](src/nanomirrors/data/utils.py#L14-L38), [models/geneformer/input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L156-L158), [models/geneformer/input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L266-L270)

## Practical Usage

A minimal normalization pass over externally sourced data looks like this — normalize first, validate second, then hand off to the trainer exactly as the bundled entry-point scripts do:

```python
from nanomirrors.data import add_gene_symbol_and_ensembl, validate_adata, load_dataset

adata = load_dataset("adamson2016")            # Hub datasets ship pre-annotated
adata = add_gene_symbol_and_ensembl(adata, organism="human")  # fills any missing column
adata = validate_adata(adata, type="perturbation")            # schema gate
```

Sources: [utils.py](src/nanomirrors/data/utils.py#L4-L6), [schema.py](src/nanomirrors/data/schema.py#L22-L24), [tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L108-L125)

Perturbation labels themselves follow the symbol-oriented conventions: individual targets are gene symbols (resolved downstream by each encoder), combinations are joined with the `+` separator, and the control condition uses the literal token `control`. These constants live alongside the gene column constants, underscoring that perturbation labels and gene identifiers are two faces of the same identity problem.

Sources: [schema.py](src/nanomirrors/data/schema.py#L14-L17), [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L6-L9)

## Summary and Next Steps

Gene identifier normalization in nanomirrors is a three-layer design: a **contract** (two reserved `var` columns), a **resolver** (MyGene.info-backed bidirectional mapping with explicit edge-case handling), and a **gate** (schema validation that fails fast on incomplete annotation). Model encoders then perform their own final-mile resolution — Geneformer via a canonicalization chain over HF Hub dictionaries, scGPT via direct vocabulary lookup, and State via symbol-keyed perturbation features.

To continue through the data layer, read how datasets are fetched and cached in [Hub Dataset Loading and Caching](15-hub-dataset-loading-and-caching), then study how control cells are paired for perturbation prediction in [Control-Cell Pairing Strategies](17-control-cell-pairing-strategies). For the canonicalization consumer described above, see [Geneformer Rank-Value Tokenization](11-geneformer-rank-value-tokenization), and for the full input contract that `validate_adata` enforces, see [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions).
