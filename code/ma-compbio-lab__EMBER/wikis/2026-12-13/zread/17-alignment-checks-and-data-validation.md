

In a pipeline where a transformer indexes genes by vocabulary position, the single most dangerous failure mode is a **scrambled gene axis**: an AnnData object whose `var_names` no longer line up with the columns of `.X`. Nothing crashes — the model happily contextualizes, embeddings get written, benchmarks get scored — but every downstream number is meaningless. EMBER addresses this with a layered validation strategy: a statistical alignment check that runs before embedding extraction, structural invariants enforced at pretraining time, vocabulary consistency guaranteed by the checkpoint contract, and graceful degradation at evaluation time. This page explains each layer, what it checks, and how it fails — loudly or silently.

## The Failure Mode: A Scrambled Gene Axis

The core scenario is documented in the module header of `ember/alignment.py`: if an h5ad's `var_names` fall out of step with the columns of `X` (for example after a malformed export), every gene's expression is attached to the wrong symbol, and "the resulting embeddings are not meaningful" [alignment.py](ember/alignment.py#L2-L8). This is a *quiet* corruption — tensor shapes remain valid, losses remain finite, and evaluation pipelines still produce AUROCs and Pearson correlations. The only observable symptom is degraded metrics, which is nearly indistinguishable from a bad model.

EMBER therefore defends the gene axis at four independent layers, each catching a different class of misalignment:

```mermaid
flowchart LR
    A["h5ad input"] --> B{"check_gene_alignment<br/>statistical tell"}
    B -- "fails" --> ERR["AssertionError / exit 1"]
    B -- "passes" --> C{"Out-of-vocabulary filter<br/>(data genes vs model vocab)"}
    C --> D["Model contextualization<br/>(col_to_model_idx mapping)"]
    D --> E["Embedding pickle<br/>group → gene → vector"]
    E --> F{"Eval-time row filtering<br/>(task genes vs pickle keys)"}
    F --> G["Scores"]
```

The pretraining path adds its own guards upstream (duplicate-gene rejection, train/val gene-order equality, graph coverage reporting), which we cover in a later section. Understanding *which layer catches which error* is the key mental model for debugging data problems in EMBER.

Sources: [alignment.py](ember/alignment.py#L1-L19)

## The Statistical Tell Inside `check_gene_alignment`

The check does not compare `var_names` to anything external — it exploits a **property of real single-cell data**. In essentially every human single-cell sample, the most highly expressed genes are mitochondrial (`MT-*`), ribosomal (`RPL`/`RPS`), and a handful of housekeeping genes (`ACTB`, `GAPDH`, `EEF1A1`, `TMSB4X`). If those genes are not near the top of the mean-expression ranking, the gene axis is probably misaligned [alignment.py](ember/alignment.py#L9-L13). The module hardcodes the two reference panels: a 14-gene `HOUSEKEEPING` list and a 7-gene `MITO` list [alignment.py](ember/alignment.py#L24-L27).

The implementation computes each gene's mean expression over a subsample of cells (dense-ifying sparse matrices only for the sampled rows), then derives a 0-based expression rank per gene [alignment.py](ember/alignment.py#L46-L53). Two *independent* conditions must both hold for the matrix to be declared aligned:

| # | Check | Default threshold | Rationale |
|---|-------|-------------------|-----------|
| 1 | Fraction of present housekeeping/mito genes ranking in the top `top_frac` by mean expression | `min_hk_in_top = 0.5` (≥ 50%) with `top_frac = 0.05` | Housekeeping genes should cluster in the top 5% of a correctly-labeled matrix |
| 2 | Count of the 20 highest-expressed genes that are `MT-*`, `RPL/RPS`/`RP`/`MRPL/MRPS`, or in `HOUSEKEEPING` | `min_top20_housekeeping = 5` | Real cells are dominated by these genes; scrambled matrices are not |

Both criteria are described as ones that "a correctly-aligned matrix passes easily and a scrambled one fails badly" [alignment.py](ember/alignment.py#L35-L39). The top-20 scan uses prefix matching (`startswith('MT-', 'RPL', 'RPS', 'RP', 'MRPL', 'MRPS')`) so it also captures mitochondrial ribosomal proteins without enumerating them [alignment.py](ember/alignment.py#L61-L63).

> [!TIP]
> The `--gene-col` relabeling in `extract_embeddings.py` runs *before* `check_gene_alignment`, along with `var_names_make_unique()`. This ordering is deliberate: if you point `--gene-col` at the wrong `var` column, the statistical tell still fires — the relabeled axis will no longer put housekeeping genes on top. The check is a safety net for your own label surgery, not just for bad exports.

Sources: [alignment.py](ember/alignment.py#L30-L63), [extract_embeddings.py](extract_embeddings.py#L153-L158)

## Diagnostics, Output, and Failure Behavior

On every call the function returns a diagnostics dictionary — and prints a one-line summary when `verbose=True` — regardless of whether the check passes. This makes it usable both as a hard gate and as a reporting tool:

| Diagnostic key | Meaning |
|----------------|---------|
| `n_genes` | Number of genes in the (subsampled) matrix |
| `n_present_housekeeping` | How many of the 21 reference genes exist in `var_names` |
| `frac_housekeeping_in_top` | Fraction of present reference genes in the top `top_frac` |
| `top20_housekeeping_like` | How many of the top-20 expressed genes are housekeeping-like |
| `top5_genes` | The five most-expressed gene symbols — a human-readable "smell test" |
| `worst_housekeeping` | Up to 6 reference genes ranked *outside* the top fraction, with their ranks |
| `aligned` | Final boolean verdict |

Sources: [alignment.py](ember/alignment.py#L64-L73)

When either threshold fails and `raise_on_fail=True`, the `AssertionError` message includes the computed fractions, the top-5 expressed genes, and the full diagnostics dict — followed by an explicit instruction: *"The gene axis is almost certainly scrambled. DO NOT contextualize on this matrix. Verify var_names are aligned to X before proceeding"* [alignment.py](ember/alignment.py#L75-L84). The final `aligned` key is only appended when the failure branch is not taken, so a returned dict from a raised-assertion call never carries a misleading verdict.

## Running the Check: API, CLI, and Pipeline Integration

There are two supported invocation paths. Programmatically, import and call it directly on an AnnData object:

```python
from ember.alignment import check_gene_alignment
check_gene_alignment(adata)            # raises AssertionError if misaligned
```

Or use the module's CLI, which reads the h5ad in backed mode (`backed='r'`, so only the sampled cells are materialized) and exits with status 1 on misalignment, status 2 when no file is supplied [alignment.py](ember/alignment.py#L88-L99):

```bash
python -m ember.alignment <cells.h5ad>   # exit 1 if misaligned
```

The primary integration point is `extract_embeddings.py`: for every input h5ad, the pipeline performs an optional obs filter, an optional `--gene-col` relabel, `var_names_make_unique()`, then `check_gene_alignment(adata)` — and only then proceeds to tokenize and contextualize [extract_embeddings.py](extract_embeddings.py#L146-L158). The full sequence for one file:

```mermaid
flowchart TD
    S["read_h5ad"] --> F{"--filter-col set?"}
    F -- yes --> FS["keep obs[filter-col] == filter-value"]
    F -- no --> G
    FS --> G{"--gene-col set?"}
    G -- yes --> GR["var_names ← var[gene_col]"]
    G -- no --> U
    GR --> U["var_names_make_unique()"]
    U --> C{"--skip-alignment-check?"}
    C -- "no (default)" --> CK["check_gene_alignment(adata)"]
    CK -- "AssertionError" --> STOP["abort, do not contextualize"]
    CK -- "passes" --> E["extract() with OOV filtering"]
    C -- "flag set" --> E
```

The `--skip-alignment-check` flag exists as an explicit escape hatch (e.g., for non-standard expression matrices), but the default is to fail closed [extract_embeddings.py](extract_embeddings.py#L128). Note the check expects **raw counts or any monotonic expression** in `.X` — the ranking argument only requires that higher expression in the source data maps to higher stored values [alignment.py](ember/alignment.py#L41-L44).

Sources: [alignment.py](ember/alignment.py#L14-L18), [extract_embeddings.py](extract_embeddings.py#L146-L167)

## Structural Validation During Pretraining

The pretraining entry point enforces a different set of invariants — structural rather than statistical — because during training the vocabulary *is* the data's own gene order (`gene_to_idx` is built directly from the training AnnData's `var_names`) [pretrain.py](pretrain.py#L60-L70). Three guards run before any dataloader is constructed:

1. **Graph existence**: if `model.use_graph_loss` is true, a missing `paths.graph_path` raises immediately rather than silently training without the InfoNCE branch [pretrain.py](pretrain.py#L51-L56).
2. **Duplicate gene names**: `len(gene_names) != len(set(gene_names))` raises a `ValueError` telling you to de-duplicate your AnnData — duplicates would otherwise collapse into one shared vocabulary slot and one shared embedding row [pretrain.py](pretrain.py#L63-L68).
3. **Train/validation gene-order equality**: if a separate validation AnnData is supplied, its gene names must match the training set's names *in the same order* [pretrain.py](pretrain.py#L72-L77). This is stricter than set equality: since both loaders index columns positionally with the same `gene_to_idx`, an order mismatch would silently feed validation expression values under the wrong token IDs.

A fourth check happens inside `SCDataset.__init__` and is a **coverage report rather than a gate**: it computes the intersection between the AnnData gene set and the PPI graph's endpoint set, prints the overlap percentage and the number of surviving edges, and drops every edge whose endpoints are not both present as AnnData columns [data.py](ember/data.py#L84-L101). Genes outside the graph simply carry no link-prediction supervision; the training loop never errors on them.

> [!TIP]
> The `pretrain.py` duplicate-gene guard is the *only* duplicate check in the pipeline. The extraction path handles duplicates differently — it calls `var_names_make_unique()`, which renames rather than rejects. If you see suffixed symbols like `ACTB-1` in an embedding pickle, they trace back to this renaming, not to a data error.

Sources: [pretrain.py](pretrain.py#L39-L77), [data.py](ember/data.py#L83-L101)

## Vocabulary and Checkpoint Consistency

A third alignment surface sits between the data and the model vocabulary. At extraction time, `extract()` builds an `in_vocab` mask over `adata.var_names`, reports how many genes fall outside the checkpoint's vocabulary, and subsets the AnnData to in-vocabulary genes only — out-of-vocabulary genes are "dropped before tokenisation and never embedded" [extract_embeddings.py](extract_embeddings.py#L72-L81). A `col_to_model_idx` array then remaps each surviving AnnData column to its model-vocabulary ID, which is what the embedding lookup and accumulation are keyed on [extract_embeddings.py](extract_embeddings.py#L44-L52). Because dropped genes never appear in the output pickle, a small model vocabulary manifests downstream as *missing keys*, not as wrong vectors.

The checkpoint loader closes the loop from the other side:

- **Architecture fidelity**: the state dict loads with `strict=True`, so any parameter-shape mismatch (e.g., a different `num_genes`) raises immediately instead of partially initializing [checkpoint.py](ember/checkpoint.py#L93).
- **Legacy rejection**: checkpoints from the original research codebase carry a `model_config` with flags EMBER does not implement; `model_kwargs_from_checkpoint` walks a required-flags table and refuses loudly on any deviation, including output projections [checkpoint.py](ember/checkpoint.py#L13-L28), [checkpoint.py](ember/checkpoint.py#L36-L47).
- **Tokenization-config requirement**: the returned `data_cfg` — the `context_length`, `zero_genes`, `log1p` settings the model was trained with — must be recoverable either from the checkpoint itself or from a `config.yaml` beside it; otherwise loading fails with a `FileNotFoundError`, because without those values "we cannot determine how to tokenise cells" [checkpoint.py](ember/checkpoint.py#L96-L110).

This last requirement is the *statistical-alignment analog for preprocessing*: the extraction dataset is deliberately constructed with `mask_ratio=0.0` and the checkpoint's own data config, so "a checkpoint sees exactly the context statistics it was trained on" [data.py](ember/data.py#L14-L15). A mismatch here would not scramble gene labels, but it would shift the input distribution away from training conditions.

Sources: [checkpoint.py](ember/checkpoint.py#L31-L110), [extract_embeddings.py](extract_embeddings.py#L69-L102)

## Downstream Alignment at Evaluation Time

The final layer accepts that perfect coverage is impossible and degrades explicitly. When scoring gene-pair tasks, every pair whose genes are absent from the embedding pickle is split out by `filter_missing_rows` — with nested (cell-line-specific) pickles, each row is checked against *its own* cell line's gene set [pairs.py](ember/eval/pairs.py#L58-L77). The driver prints a per-column coverage report (`Missing embeddings: N/M <col> genes`) before any fold runs, so vocabulary gaps are visible up front [run_pairs.py](ember/eval/run_pairs.py#L103-L105). Crucially, the strategy is configurable in name but fixed in implementation: only `missing_gene_strategy='filter'` is accepted, and test pairs with a missing gene are "scored at the training base rate so every embedding is evaluated on the same test set" [run_pairs.py](ember/eval/run_pairs.py#L59-L64), [run_pairs.py](ember/eval/run_pairs.py#L7-L8). This is deliberate graceful degradation — alignment failures surface as lower metrics, never as crashes or unequal test sets.

The trade-off between the layers is worth internalizing as a design pattern:

| Layer | Check | Failure behavior | Catches |
|-------|-------|-----------------|---------|
| Statistical | `check_gene_alignment` | Hard `AssertionError` / exit 1 | Scrambled `var_names` vs `X` columns |
| Structural (pretrain) | Duplicate genes, val gene order, graph existence | Hard `ValueError` | Corrupt vocabularies, positional index drift |
| Coverage (SCDataset) | AnnData ↔ PPI gene intersection | Print + silent edge drop | Missing graph supervision (non-fatal by design) |
| Vocabulary (extraction) | Data genes ↔ checkpoint vocab | Print + silent gene drop | Genes the model can never represent |
| Eval-time | Task genes ↔ pickle keys | Row filter + base-rate fill + coverage report | Partial coverage across benchmark tasks |

Sources: [pairs.py](ember/eval/pairs.py#L45-L77), [run_pairs.py](ember/eval/run_pairs.py#L43-L105)

For the details of how these filtered rows interact with MLP probe training, see [Gene-Pair MLP Probes](13-gene-pair-mlp-probes); for the pickle format this layer consumes, see [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models). If your interest is how vocabulary and context are constructed in the first place, start with [Gene Tokenization and Context Construction](6-gene-tokenization-and-context-construction), or see how the whole extraction workflow is wired up in [Extracting Contextual Gene Embeddings](4-extracting-contextual-gene-embeddings). To verify this behavior end-to-end yourself, the smoke tests in [Testing and Reproducibility](19-testing-and-reproducibility) exercise the training path against the tiny `data/cxg_overfit.h5ad` fixture.