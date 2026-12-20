

Gene identifier mapping and validation is the subsystem that reconciles a fundamental mismatch in single-cell foundation models: the models Helical wraps key their gene vocabularies on two different identifier systems — gene symbols like `TP53` and Ensembl gene IDs like `ENSG00000141510` — while user data may arrive in either form. This page documents the dedicated mapping module in `helical/utils/mapping.py`, the validation gate that runs before it, the two normalization functions that every RNA model's `process_data` relies on, and the failure semantics that keep bad inputs from silently tokenizing to nothing. It is the gene-identity counterpart to the ingestion flow described in [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings).

Sources: [mapping.py](helical/utils/mapping.py#L234-L242), [model.py](helical/models/geneformer/model.py#L187-L200)

## Why Two Identifier Systems Exist

The reason this subsystem exists at all is stated explicitly in the module's own header comment: models key their vocabularies on one of two systems — gene symbols (scGPT, UCE, GenePT, C2S) or Ensembl gene IDs (Geneformer, Tahoe, Nicheformer, Transcriptformer) — and a dataset expressed in the *other* system overlaps by exactly zero genes. Each model's `process_data` must therefore reconcile identifiers before any vocabulary lookup, and the shared primitives live in one place precisely so the same subtle bug is not written five times.

Sources: [mapping.py](helical/utils/mapping.py#L234-L242)

The consequence for you as a developer: a perfectly well-formed AnnData object can be structurally valid and still be unusable for a given model. Mouse Ensembl IDs against a human vocabulary, or symbols against an Ensembl-keyed tokenizer, produce no lookup hits at all. The mapping layer's job is to convert between systems when possible, and to fail loudly — rather than silently — when conversion cannot help.

```mermaid
graph LR
    IDX["AnnData input<br/>var_names / var column<br/>'TP53' · 'ENSG00000141510.17' · 'AC000068.10'"]
    subgraph DET["Detection and normalisation (mapping.py)"]
        NULL["reject_null_identifiers"]
        MASK["ensembl_id_mask<br/>per-entry classification"]
        STRIP["strip_ensembl_version"]
    end
    EGS["ensure_gene_symbols"]
    EEI["ensure_ensembl_ids"]
    subgraph MODELS["Model vocabularies"]
        SYM["Symbol-keyed<br/>scGPT · UCE · GenePT · C2S"]
        ENS["Ensembl-keyed<br/>Geneformer · Tahoe · Nicheformer · Transcriptformer"]
    end
    IDX --> NULL --> MASK --> STRIP
    STRIP --> EGS --> SYM
    STRIP --> EEI --> ENS
```

Read the diagram top-to-bottom: input identifiers are first screened (nulls rejected, per-entry classification), then routed to the normalizer matching the target model's vocabulary system. The model families shown are catalogued in [Single-Cell RNA Foundation Models](14-single-cell-rna-foundation-models).

Sources: [mapping.py](helical/utils/mapping.py#L234-L242), [test_gene_identifiers.py](ci/tests/test_utils/test_gene_identifiers.py#L1-L17)

## Architecture of the Mapping Layer

The module is layered: public AnnData-level functions sit on top of sequence-level converters, which sit on top of two interchangeable backends (a bundled static table and a live Ensembl BioMart client). Before reading further, the prerequisite is understanding that *nothing* here talks to model weights — this layer only rewrites gene metadata in `adata.var` and, in one case, `adata.var_names` themselves.

```mermaid
graph TB
    subgraph PUBLIC["AnnData-level API"]
        MAPS["map_gene_symbols_to_ensembl_ids<br/>writes var['ensembl_id']"]
        MAPE["map_ensembl_ids_to_gene_symbols<br/>writes var['gene_names']"]
        EGS["ensure_gene_symbols<br/>rewrites var_names"]
        EEI["ensure_ensembl_ids<br/>writes var['ensembl_id']"]
    end
    subgraph CONVERT["Sequence-level converters"]
        CEI["convert_list_ensembl_ids_to_gene_symbols"]
        CEG["convert_list_gene_symbols_to_ensembl_ids"]
    end
    subgraph BACKENDS["Backends"]
        STATIC["_load_static_ensembl_df<br/>bundled hsapiens CSV, lru_cache(1)"]
        MART["_get_ensembl_mart_df<br/>live BioMart, lru_cache per species"]
        QUERY["_query_biomart<br/>5 attempts, exponential backoff"]
    end
    MAPS --> CEG
    MAPE --> CEI
    EGS --> CEI
    EEI --> CEG
    CEI --> STATIC
    CEI --> MART
    CEG --> STATIC
    CEG --> MART
    MART --> QUERY
    STATIC --> DL["Downloader → CACHE_DIR_HELICAL"]
```

Sources: [mapping.py](helical/utils/mapping.py#L106-L232), [paths.py](helical/constants/paths.py#L1-L9)

The public surface exported from `helical.utils` exposes the two AnnData-level `map_*` functions for end users, while the `ensure_*` normalizers are imported directly by model implementations. The full function inventory:

| Function | Operates on | Writes | Key behavior |
|---|---|---|---|
| `map_gene_symbols_to_ensembl_ids` | `adata.var[gene_names]` or `var_names` | `adata.var["ensembl_id"]` | User-facing symbol → Ensembl, logs mapping ratio |
| `map_ensembl_ids_to_gene_symbols` | `adata.var[ensembl_id_key]` | `adata.var["gene_names"]` | User-facing Ensembl → symbol, logs mapping ratio |
| `ensure_gene_symbols` | index + optional column | `var_names`, column kept in sync, `var["original_gene_id"]` | Drops unmapped genes and duplicates; no-op if no Ensembl IDs present |
| `ensure_ensembl_ids` | index + optional column | `var["ensembl_id"]` only | Never touches `var_names`; unmapped entries become `""` |
| `convert_list_*` | plain sequences | returns list (`None` for unmapped) | Deduplicates the table before lookup; order-preserving |

Sources: [__init__.py](helical/utils/__init__.py#L1-L4), [mapping.py](helical/utils/mapping.py#L106-L133), [mapping.py](helical/utils/mapping.py#L387-L547)

## Mapping Backends: Static Table vs Live BioMart

For the human species (`hsapiens`), all conversions run against a **static mapping table** — `hsapiens_pybiomart.csv`, downloaded once through Helical's `Downloader` into `CACHE_DIR_HELICAL` and cached in-process via `functools.lru_cache(maxsize=1)`. This deliberately avoids calling the live BioMart endpoint, which the docstring describes as unstable, for the overwhelmingly common case.

Sources: [mapping.py](helical/utils/mapping.py#L161-L180), [mapping.py](helical/utils/mapping.py#L201-L206), [paths.py](helical/constants/paths.py#L1-L9)

For any other species, the module falls back to a **live Ensembl BioMart query** that fetches the full `ensembl_gene_id`/`external_gene_name` TSV for `<species>_gene_ensembl`. Because Ensembl's outage page returns HTTP 200, a response only counts as valid when it starts with the expected TSV header *and* ends with BioMart's `[success]` completion stamp — otherwise it is retried with exponential backoff (2s, 4s, 8s… up to 5 attempts) before a `RuntimeError` is raised. Usage errors (unknown datasets) fail immediately without retry, and the `species` string is regex-validated before it is ever interpolated into the query XML, closing an injection path.

| Property | Static backend (`hsapiens`) | Live BioMart backend (other species) |
|---|---|---|
| Source | Bundled CSV via `Downloader` | `https://www.ensembl.org/biomart/martservice` |
| Caching | `lru_cache(maxsize=1)` per process | `lru_cache(maxsize=None)` keyed per species |
| Network required | First download only | Every new species per process |
| Failure mode | Download error | `RuntimeError` after 5 attempts with backoff |
| Species scope | Human only | Any valid Ensembl prefix (`mmusculus`, `mfascicularis`, …) |

Sources: [mapping.py](helical/utils/mapping.py#L28-L103), [test_mapping.py](ci/tests/test_utils/test_mapping.py#L74-L123)

Both backends feed the same converter functions, which deduplicate the reference table (first occurrence wins — necessary because duplication events give some symbols multiple Ensembl IDs) and return an order-preserving list with `None` marking unmapped entries. The conversion functions are also directly usable on plain lists, independent of AnnData.

Sources: [mapping.py](helical/utils/mapping.py#L183-L232)

## Detection Primitives: Classifying Identifiers Safely

Before converting anything, the layer must answer "which of these strings are Ensembl IDs?" — and the naive `startswith("ENS")` answer is wrong in three documented ways. The regex `^ENS[A-Z]{0,4}G\d{11}(\.\d+)?$` (exposed as `ENSEMBL_GENE_ID_PATTERN`) is deliberately narrower: it rejects real gene symbols that begin with ENS (`ENSA`), transcript/protein IDs (`ENST…`, `ENSP…`), and IDs with too few digits, while accepting version-suffixed gene IDs (`ENSG00000141510.17`).

Sources: [mapping.py](helical/utils/mapping.py#L244-L258), [test_gene_identifiers.py](ci/tests/test_utils/test_gene_identifiers.py#L2-L15)

> [!TIP]
> The classification is **per entry**, not per column: `ensembl_id_mask` returns a boolean Series over individual values because a var index that is only *mostly* Ensembl IDs must have its Ensembl entries converted while real symbols pass through untouched — neither `.all()` nor `.any()` over the column can express that mixed-index case.

Sources: [mapping.py](helical/utils/mapping.py#L261-L268)

Version stripping is equally selective: `strip_ensembl_version` truncates `ENSG00000141510.17` to its bare form only when the value *matches the gene-ID pattern*. Real gene symbols contain dots too (`AC000068.10`), and truncating those would silently corrupt them. Skipping this step entirely would make every versioned ID — the GENCODE/CellRanger default — fail a lookup keyed on bare IDs and be dropped as "unmapped".

Sources: [mapping.py](helical/utils/mapping.py#L271-L281), [test_gene_identifiers.py](ci/tests/test_utils/test_gene_identifiers.py#L66-L70)

A third primitive guards against poisoned inputs: `reject_null_identifiers` raises `ValueError` if any identifier is a literal `"None"`, `"nan"`, `"na"`, `"null"`, or empty string. These sentinels mean an earlier mapping step already failed and wrote its failure into the data; converting around them would silently drop those genes and hide the original problem. Matching is exact rather than by prefix, so genuine symbols like `NANOS1` and `NAT1` are unaffected.

Sources: [mapping.py](helical/utils/mapping.py#L250-L301), [test_gene_identifiers.py](ci/tests/test_utils/test_gene_identifiers.py#L195-L207)

## Validation Gates: From `ensure_rna_data_validity` to Vocabulary Overlap

Mapping is the second gate in a three-gate sequence that every RNA model runs at the start of `process_data`. The first gate lives on the shared base class: `HelicalRNAModel.ensure_rna_data_validity` verifies the identifier column exists (materializing `var["index"]` from `var_names` when `gene_names="index"`, and rejecting non-string indexes), and checks that the expression matrix contains integer counts by summing `X` into `adata.obs["total_counts"]`. This is the generic AnnData contract documented in [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy).

Sources: [base_models.py](helical/models/base_models.py#L59-L103)

The third gate is `require_vocabulary_overlap`, which raises `ValueError` when *no* identifier is a member of the model's vocabulary. Its docstring explains the shift in strategy: because Ensembl input is now accepted directly, shape alone no longer proves the data is usable — well-formed IDs from the wrong annotation (mouse IDs against a human vocabulary) would otherwise tokenize to nothing, silently. Checking membership rather than shape accepts genuinely usable input while still failing loudly on unusable input, and it tolerates partial overlap: as long as *any* identifier is in the vocabulary, processing proceeds.

Sources: [mapping.py](helical/utils/mapping.py#L304-L321), [test_gene_identifiers.py](ci/tests/test_utils/test_gene_identifiers.py#L209-L220)

```mermaid
flowchart LR
    A["adata"] --> B["ensure_rna_data_validity<br/>column exists · string index · integer counts"]
    B --> C["ensure_* normalizer<br/>convert identifier system"]
    C --> D["require_vocabulary_overlap<br/>membership check"]
    D --> E["model tokenizer /<br/>embedding lookup"]
```

Sources: [model.py](helical/models/geneformer/model.py#L187-L200), [base_models.py](helical/models/base_models.py#L59-L103)

## The Two Normalizers: A Deliberate Asymmetry

`ensure_gene_symbols` and `ensure_ensembl_ids` are asymmetric on purpose, and the asymmetry is the most important design decision in the module. Each normalizer performs the **minimum mutation its consumers require**, and the consumers differ in how they read identifiers.

| Aspect | `ensure_gene_symbols` | `ensure_ensembl_ids` |
|---|---|---|
| Target models | scGPT, UCE, GenePT, C2S | Geneformer, Tahoe, Nicheformer, Transcriptformer |
| Output surface | Rewrites **`var_names`** and syncs the caller's column | Writes **`var["ensembl_id"]`** only; `var_names` untouched |
| Existing Ensembl IDs | Converted per entry | Used **directly**, never round-tripped through symbols |
| Unmapped genes | Dropped, with `X` subset accordingly | Kept as `""` (fails lookup, no crash) |
| Duplicate handling | Collapses to one column per symbol | N/A (column may hold duplicates safely) |
| Caller's originals | Preserved in `var["original_gene_id"]` | Untouched (still in `var_names`) |
| Returns | New object (or the input, unchanged and uncopied, if nothing was Ensembl) | Input object (materialized if backed), mutated |

Sources: [mapping.py](helical/utils/mapping.py#L387-L429), [mapping.py](helical/utils/mapping.py#L475-L509)

Three decisions in `ensure_gene_symbols` deserve attention. First, `var_names` is rewritten *even when the caller passed a column* — because symbol-keyed models disagree about which surface they read: scGPT reads `var[gene_names]` while GenePT looks embeddings up on `var_names` regardless, so normalizing both is what makes one result usable by any of them. Second, the caller's column is updated in step with `var_names`, since `ensure_rna_data_validity` materialized `var["index"]` from the *pre-conversion* index and a stale column would match nothing. Third, duplicate symbol collisions (real and common — the bundled table carries 3,369 symbols on multiple IDs) are resolved by keeping the column with the **highest total counts**, not the first positionally, so an all-zero alt-scaffold copy cannot displace the expressed gene; if nothing maps at all, the function raises.

Sources: [mapping.py](helical/utils/mapping.py#L331-L370), [mapping.py](helical/utils/mapping.py#L400-L472), [test_gene_identifiers.py](ci/tests/test_utils/test_gene_identifiers.py#L72-L124)

> [!TIP]
> In `ensure_ensembl_ids`, unmapped symbols become the **empty string, never `None`**. A `None` reaching a dict key or an `in` check silently aliases every unmapped entry onto one arbitrary gene; an empty string simply fails the vocabulary lookup. Relatedly, existing Ensembl IDs are used *directly* rather than round-tripped through symbols — a round trip would drop every gene with no symbol (~44% of the mapping table's rows) and could land others on a different in-vocabulary ID entirely.

Sources: [mapping.py](helical/utils/mapping.py#L475-L489), [test_gene_identifiers.py](ci/tests/test_utils/test_gene_identifiers.py#L126-L156)

Leaving `var_names` untouched in `ensure_ensembl_ids` is not incidental either: reverse token-to-gene lookups and caller-supplied gene lists address the caller's own identifiers, and rewriting the index to Ensembl IDs would change the identifier system of everything a consumer reports — an in-silico perturbation run would come back keyed on Ensembl IDs even when the caller supplied symbols.

Sources: [mapping.py](helical/utils/mapping.py#L502-L509)

Every conversion is accounted for in logs: `ensure_gene_symbols` reports "N in → M out (X dropped with no match, Y dropped as duplicate names)" via `_log_accounting`, while `ensure_ensembl_ids` reports how many were already Ensembl IDs, how many were mapped from symbols, and how many were unresolved. These logs are your first diagnostic when embeddings look depleted.

Sources: [mapping.py](helical/utils/mapping.py#L373-L384), [mapping.py](helical/utils/mapping.py#L537-L543)

## Model Integration: `process_data` in Practice

Both integration patterns follow the same three-gate flow but choose opposite normalizers. The Ensembl-keyed pattern (Geneformer shown below; the same applies to Tahoe and Nicheformer) accepts either system as input and can skip conversion entirely when the caller pre-populates `var["ensembl_id"]` and passes `gene_names="ensembl_id"`:

```mermaid
flowchart TD
    A["Geneformer.process_data(adata, gene_names)"] --> B["ensure_rna_data_validity"]
    B --> C{"gene_names == 'ensembl_id'?"}
    C -- "yes" --> E["skip conversion"]
    C -- "no" --> D["ensure_ensembl_ids(adata, gene_names)"]
    D --> E
    E --> F["require_vocabulary_overlap<br/>against gene_token_dict"]
    F --> G["TranscriptomeTokenizer"]
```

Sources: [model.py](helical/models/geneformer/model.py#L187-L200)

The symbol-keyed pattern (UCE) runs the same gates with `ensure_gene_symbols`, because UCE looks genes up by symbol in its protein-embedding table — an Ensembl-indexed AnnData previously matched nothing and surfaced only as a downstream "no matching genes" error. The normalizer's rewrite of `var_names` is exactly what the protein-embedding lookup expects, and the duplicate-collapse guarantee (unique index) is what keeps downstream positional indexing safe:

```mermaid
flowchart TD
    A["UCE.process_data(adata, gene_names)"] --> B["ensure_rna_data_validity"]
    B --> C["ensure_gene_symbols(adata, gene_names)<br/>Ensembl → symbols, drop duplicates"]
    C --> D["optional: re-index var from column"]
    D --> E["protein-embedding lookup<br/>(symbol-keyed table)"]
    E --> F["UCEDataset"]
```

Sources: [model.py](helical/models/uce/model.py#L11-L146)

For data ingested from HuggingFace datasets rather than local files, the companion converter `get_anndata_from_hf_dataset` reconstructs AnnData and normalizes gene names to uppercase in `var_names` and `var["gene_name"]`, validating that the feature ID list length matches the matrix width — an upstream consistency check that keeps the mapping layer's assumptions intact. This interoperability surface is covered in detail in [AnnData and HuggingFace Interoperability](18-anndata-and-huggingface-interoperability).

Sources: [converter.py](helical/utils/converter.py#L36-L60)

## Error Semantics and Diagnostics

The layer's failure contract is uniform: wrong *shape* of input (missing columns, non-string index, non-integer counts) raises before any conversion; poisoned identifiers (null sentinels) raise immediately; a total conversion failure (nothing maps in either direction) raises with a message pointing at `.var` and the `species` parameter; and partial failure never raises — it drops or blanks entries and logs the accounting. For BioMart specifically, unknown species raise `ValueError` without retry, while availability faults retry five times before `RuntimeError`.

| Condition | Raised by | Exception | Recoverable by caller? |
|---|---|---|---|
| Missing `gene_names` column | `ensure_rna_data_validity` | `KeyError` | Pass an existing column name |
| Non-string index with `gene_names="index"` | `ensure_rna_data_validity` | `ValueError` | Populate index or use a column |
| Non-integer counts (raw-count mode) | `ensure_rna_data_validity` | `ValueError` | Provide raw counts |
| Null placeholders in identifiers | `reject_null_identifiers` | `ValueError` | Repair the failed upstream mapping |
| Zero vocabulary overlap | `require_vocabulary_overlap` | `ValueError` | Check species/annotation vs model |
| Zero symbol resolution | `ensure_gene_symbols` | `ValueError` | Verify `species` and identifiers |
| Zero Ensembl resolution | `ensure_ensembl_ids` | `ValueError` | Verify `species` and identifiers |
| BioMart down after 5 attempts | `_query_biomart` | `RuntimeError` | Retry later; use a static table species |
| Unknown BioMart species | `_get_ensembl_mart_df` | `ValueError` | Use a valid Ensembl prefix |

Sources: [base_models.py](helical/models/base_models.py#L59-L103), [mapping.py](helical/utils/mapping.py#L284-L321), [mapping.py](helical/utils/mapping.py#L450-L457), [mapping.py](helical/utils/mapping.py#L528-L535), [mapping.py](helical/utils/mapping.py#L96-L100)

## Test Coverage

The behavior above is pinned by two dedicated test modules. `test_gene_identifiers.py` exercises the detection and normalization primitives offline against the bundled static table — including the historically live bugs of `startswith("ENS")`, aggregate-vs-per-entry masking, version-suffix handling, duplicate collapse under both silent-copy arrangements, object immutability guarantees, and the guard functions. `test_mapping.py` covers the public mapping API with concrete expected pairs (`CD99` ↔ `ENSG00000002586`, `ENSG00000002330` ↔ `BAD`, `BRCA2` ↔ `ENSG00000139618`) and mocks the BioMart HTTP layer to verify single-fetch caching, exponential backoff timing (2s, 4s), the 5-attempt give-up, no-retry on usage errors, and species-string injection refusal.

| Test area | File | Network needed |
|---|---|---|
| Detection, normalizers, guards | [test_gene_identifiers.py](ci/tests/test_utils/test_gene_identifiers.py#L18-L30) | No (static table) |
| Public `map_*` + list converters | [test_mapping.py](ci/tests/test_utils/test_mapping.py#L10-L51) | First static-table download |
| BioMart client behavior | [test_mapping.py](ci/tests/test_utils/test_mapping.py#L62-L123) | No (mocked) |
| Macaque species mapping | [test_mapping.py](ci/tests/test_utils/test_mapping.py#L39-L50) | Skipped by default (large download) |

Sources: [test_mapping.py](ci/tests/test_utils/test_mapping.py#L10-L123), [test_gene_identifiers.py](ci/tests/test_utils/test_gene_identifiers.py#L31-L124)

These conventions are part of the repository's broader testing practice described in [Testing and CI Practices](22-testing-and-ci-practices).

## Where to Go Next

To see how the normalized identifiers flow into tokenization and embedding extraction, continue with [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings). For how each model family consumes the mapped output — and where vocabularies come from — see [Single-Cell RNA Foundation Models](14-single-cell-rna-foundation-models). If you are integrating a new model, the normalizer matching your vocabulary system plus the `require_vocabulary_overlap` gate are the minimum required wiring, per the recipe in [Adding a New Model](21-adding-a-new-model). For the GPU-side of the `process_data` stack, proceed to [Attention Backends and GPU Acceleration](20-attention-backends-and-gpu-acceleration).
