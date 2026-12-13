

Ember does not tokenize text — it tokenizes *cells*. Every cell is converted into a fixed-length sequence of gene tokens, where each token carries two pieces of information: **which gene** it is (a learned identity embedding) and **how much** of that gene is expressed (a value embedding encoded by a small MLP). This page explains exactly how that transformation works: how the gene vocabulary is defined, how a cell's context of 1280 genes is sampled, how the per-gene token vector is assembled inside the transformer, and how the same pipeline is reused — unchanged — when extracting embeddings for evaluation. By the end you will understand why an Ember checkpoint can only be applied to data tokenized with the exact context statistics it was trained on, and how the codebase enforces that invariant.

Sources: [data.py](/ember/data.py#L1-L16), [model.py](/ember/model.py#L117-L129)

## The Gene Vocabulary: Where Token IDs Come From

Unlike language models with a fixed tokenizer, Ember's vocabulary is **derived directly from the training AnnData's gene columns, in column order**. During pretraining, `pretrain.py` reads the gene names from `cfg.data.gene_name_col` (e.g. `feature_name`) or from `var_names`, asserts there are no duplicates, and builds the mapping `gene_to_idx = {g: i for i, g in enumerate(gene_names)}`. The embedding row `i` of `nn.Embedding(num_genes, embed_dim)` therefore corresponds to the *i-th gene column of the training matrix* — vocabulary index and AnnData column index are the same number at pretraining time.

Sources: [pretrain.py](/pretrain.py#L60-L70), [model.py](/ember/model.py#L180-L182)

Two invariants protect this mapping. First, duplicate gene names abort pretraining with an explicit error, because a duplicated symbol would silently make two columns share one token identity. Second, if a separate validation AnnData is provided, its gene list must be **identical in both content and order** to the training one; the embedding table has a fixed row per column position, so a reordered validation matrix would misalign every token.

Sources: [pretrain.py](/pretrain.py#L63-L77)

The vocabulary does not live in a tokenizer file — it is **serialized inside every checkpoint**. `load_checkpoint` returns `(model, gene_to_idx, data_cfg, run_name)`, where `gene_to_idx` comes from the checkpoint dict itself and `data_cfg` (the `data:` section used at training time) comes either from the checkpoint or from a `config.yaml` sitting next to the checkpoint file. If neither exists, loading fails loudly rather than guessing: "cannot determine how to tokenise cells." This is the mechanism that lets evaluation code tokenize new data *identically* to pretraining without access to the original training matrix.

Sources: [checkpoint.py](/ember/checkpoint.py#L72-L110), [checkpoint.py](/ember/checkpoint.py#L104-L108)

| Vocabulary lifecycle stage | Where it is built | What is stored | Failure mode guarded |
|---|---|---|---|
| Pretraining | from training AnnData columns | `gene_to_idx` in checkpoint + `num_genes` in model | duplicate gene names rejected |
| Validation | must match training exactly | — (compared, not stored) | gene order/content mismatch rejected |
| Inference/extraction | loaded from checkpoint | `gene_to_idx` + `data_cfg` recovered | missing `data_config` and `config.yaml` → hard error |

Sources: [pretrain.py](/pretrain.py#L60-L77), [checkpoint.py](/ember/checkpoint.py#L72-L110)

## Context Construction: From a Cell to a Fixed-Length Gene Set

A cell expresses only a small fraction of its ~30K genes, so Ember does not feed the whole genome through the transformer. Instead, each cell is reduced to a **fixed-length context of `context_length` genes** (default 1280) via `SCDataset.tokenize()`. The algorithm is:

1. Split the cell's genes into nonzero-expression and zero-expression index sets.
2. Fill `context_length − zero_genes` slots (default 1280 − 256 = 1024) with nonzero genes — sampled **uniformly at random without replacement** by default, or as the **top-expressed genes** if `prioritize_high_expr=True`.
3. Fill all remaining slots (the 256 reserved zero-gene slots, plus any shortfall if the cell had fewer than 1024 nonzero genes) with randomly sampled zero-expression genes.
4. If even that cannot fill the context (a very sparse cell), pad with index 0 and expression 0.0 up to `context_length`.

Sources: [data.py](/ember/data.py#L115-L157), [data.py](/ember/data.py#L141-L155)

The expression values attached to the selected genes are normalized per cell: library-size normalization to counts-per-10K followed by `log1p`. If a cell has a total count of zero, the vector is passed through unchanged (the divisor is skipped). This normalization is controlled by the `log1p` flag and is applied identically at pretraining and extraction time — the same dataset class serves both.

Sources: [data.py](/ember/data.py#L106-L113), [data.py](/ember/data.py#L14-L15)

Before each diagram, a quick primer on how to read it: Mermaid `flowchart` diagrams below show data flow, with rounded rectangles for operations and parallelograms for data. The following chart traces one cell through `SCDataset.tokenize()`:

```mermaid
flowchart TD
    A([Raw counts for one cell]) --> B{log1p flag?}
    B -- yes --> C[CP10K normalize + log1p]
    B -- no --> D[Use values as-is]
    C --> E[Partition: nonzero vs zero-expression gene indices]
    D --> E
    E --> F["Sample context_length − zero_genes = 1024 nonzero genes<br/>(uniform random, or top-expressed if prioritize_high_expr)"]
    E --> G["Fill remaining slots (256 + shortfall) with zero-expression genes"]
    F --> H[Concatenate selected indices]
    G --> H
    H --> I{len < context_length?}
    I -- yes --> J[Pad index 0, expression 0.0]
    I -- no --> K[Output: gene_indices + expression, both length 1280]
    J --> K
```

Sources: [data.py](/ember/data.py#L115-L157)

The deliberate inclusion of **zero-expression genes** is a distinctive design choice: a quarter of every context consists of genes the cell does not express. This keeps context statistics stationary across cells (the model always sees 1280 tokens, regardless of how many genes the cell actually expresses) and gives the reconstruction objective a well-defined target of zero at those positions. The `zero_genes` and `prioritize_high_expr` knobs let you trade uniform sampling for a "most-informative genes" policy, but the released recipe uses uniform sampling.

Sources: [data.py](/ember/data.py#L1-L16), [configs/pretrain/ember_base.yaml](/configs/pretrain/ember_base.yaml#L20-L30)

Each `__getitem__` returns four tensors: `gene_ids` (the sampled AnnData column indices), `expression` (their normalized values), `mask_positions` (a random subset of context positions — **always at least one is drawn**, even when `mask_ratio=0`, so the RNG stream is identical across settings; callers simply discard it), and `edge_index` (the PPI subgraph, covered in the next section). Because each cell can select different genes, contexts are token *sets*, and batching must not mix them: `collate_fn` stacks the three fixed-shape tensors but keeps `edge_index` as a per-cell list, since edge counts differ per cell.

Sources: [data.py](/ember/data.py#L175-L207), [data.py](/ember/data.py#L196-L200), [data.py](/ember/data.py#L210-L217)

## Token Composition Inside the Model

The transformer never sees raw numbers — it sees a sum of two learned embeddings. In `EmberModel.forward`, each context position's token vector is:

```
token[i] = gene_embedding[gene_ids[i]] + expression_encoder(expression[i])
```

`gene_embedding` is an `nn.Embedding` lookup by vocabulary index (gene identity), and `expression_encoder` is a 2-layer MLP (`Linear(1, d/2) → GELU → Linear(d/2, d)`) that embeds the scalar log1p expression value. Note the tokens are added, not concatenated — both signals occupy the same `embed_dim=128` space.

Sources: [model.py](/ember/model.py#L201-L228), [model.py](/ember/model.py#L180-L188)

Masking is applied at the *expression embedding* level: `expr_emb_masked[i, mask_positions[i]] = self.mask_token` replaces only the value embedding with a single learned vector — **the gene identity embedding stays intact**. This is the inverse of BERT-style masking, where the token identity is hidden and the model must guess the word; here the model knows *which* gene sits at the position and must reconstruct *how much* of it is expressed. For the reconstruction objective itself, see [Masked Expression Reconstruction Objective](7-masked-expression-reconstruction-objective).

Sources: [model.py](/ember/model.py#L224-L228), [model.py](/ember/model.py#L117-L129)

> [!TIP]
> There is **no positional encoding anywhere in the model** — no sine embeddings, no learned position table. `forward` passes the summed tokens straight into pre-norm transformer blocks. Combined with per-cell random gene sampling, this makes the transformer a *set encoder* over the sampled context: the model learns relations between the genes present, invariant to the arbitrary order in which `tokenize()` concatenated nonzero and zero genes.

The figure below from the repository's documentation illustrates the pretraining architecture, including where tokenization sits relative to the encoder and the two training losses:

![Pretraining architecture overview](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/architecture_pretraining.png?raw=true)

Sources: [model.py](/ember/model.py#L201-L232)

The concept map below summarizes the token-assembly pipeline. Read it left to right: the dataset produces indices and values, the model lifts each into an embedding, masking substitutes one component, and the sum becomes the transformer input:

```mermaid
flowchart LR
    subgraph Dataset [SCDataset output]
        G[gene_ids: column indices] 
        E[expression: log1p values]
        M[mask_positions]
        X[edge_index: PPI subgraph]
    end
    subgraph Model [EmberModel.forward]
        GE["gene_embedding lookup<br/>(identity, learnable)"]
        EE["ExpressionEncoder MLP<br/>(scalar → embed_dim)"]
        MT["mask_token<br/>(learned vector)"]
        SUM["token = gene_emb + expr_emb"]
        TR["6× TransformerBlock<br/>(no positional encoding)"]
        NORM[Final LayerNorm<br/>→ contextual gene embeddings]
    end
    G --> GE --> SUM
    E --> EE --> SUM
    M -- "replaces expr_emb only" --> MT --> SUM
    SUM --> TR --> NORM
    X -.->|"InfoNCE loss input"| TR
```

Sources: [model.py](/ember/model.py#L219-L232), [model.py](/ember/model.py#L237-L245)

## Per-Cell Graph Subsetting: Building the Context's PPI View

Alongside the token sequence, each cell ships its own PPI subgraph. At dataset construction, the full edge list (`gene1,gene2` CSV, STRING-derived in the released recipe) is filtered to edges whose **both endpoints exist in the AnnData**, and edges are indexed by AnnData column — the code comments explicitly note that "tokenize returns column indices," so graph indexing follows that convention.

Sources: [data.py](/ember/data.py#L79-L101)

At `__getitem__` time, `subset_graph()` selects only the edges whose endpoints were both sampled into this cell's 1280-gene context, then **remaps global column indices to local positions `[0, N)`** so the graph loss can operate directly on context positions. If `graph_on_nonzero=True` (the default), edges touching any zero-expression gene are dropped, so the PPI loss only sees actively expressed genes. The InfoNCE loss that consumes this subgraph is documented in [InfoNCE Link Prediction on PPI Graph](8-infonce-link-prediction-on-ppi-graph); here we only note that the graph is *context-local by construction* — every cell carries a different view of the same global network.

Sources: [data.py](/ember/data.py#L159-L173), [data.py](/ember/data.py#L190-L194)

## Tokenization at Inference Time: Reproducing Training Conditions Exactly

Embedding extraction (`extract_embeddings.py`) reuses `SCDataset` verbatim — "a checkpoint sees exactly the context statistics it was trained on" — but with three differences: `mask_ratio=0.0` (no masking, so all positions produce valid embeddings), `graph_df=None` (no graph needed for pure embedding output), and `n_samples` independent context samplings per cell (different RNG seeds), whose per-gene outputs are averaged afterward.

Sources: [data.py](/ember/data.py#L14-L15), [extract_embeddings.py](/extract_embeddings.py#L86-L97)

Genes absent from the checkpoint vocabulary are handled by **dropping them before tokenization**: the input AnnData is subset to in-vocab columns, and a `col_to_model_idx` array maps each retained AnnData column to its checkpoint vocabulary index. Genes not in the vocabulary are never embedded and simply do not appear in the output pickle.

Sources: [extract_embeddings.py](/extract_embeddings.py#L72-L81), [extract_embeddings.py](/extract_embeddings.py#L7-L8)

> [!TIP]
> There are **two parallel index spaces** in this pipeline: AnnData column indices and model vocabulary indices. They coincide during pretraining (the vocab was built from the training matrix in column order) but diverge at inference, when `col_to_model_idx` bridges them. This is why the dataset emits *column* indices (`gene_ids`) while the extraction loop translates them with `col_to_model_idx[col_ids]` before the model call — and why per-gene embedding accumulation is keyed by column, then converted back to gene symbols at the end.

Sources: [extract_embeddings.py](/extract_embeddings.py#L49-L63)

Before any of this runs, `extract_embeddings.py` invokes `check_gene_alignment(adata)` (unless `--skip-alignment-check`). This guard exploits a property of real single-cell data — mitochondrial (MT-*), ribosomal (RPL/RPS), and housekeeping genes (ACTB, GAPDH, …) dominate the top of the expression ranking — and fails loudly if they don't, because misaligned `var_names` would silently attach every gene's expression to the wrong symbol and poison all downstream embeddings. The full validation methodology is covered in [Alignment Checks and Data Validation](17-alignment-checks-and-data-validation).

Sources: [extract_embeddings.py](/extract_embeddings.py#L153-L158), [alignment.py](/ember/alignment.py#L1-L19), [alignment.py](/ember/alignment.py#L24-L27)

| Setting | Pretraining | Embedding extraction | Rationale |
|---|---|---|---|
| `mask_ratio` | 0.5 | 0.0 | unmasked forward pass; every position yields an embedding |
| `graph_df` | STRING edge list | `None` | embeddings don't need the graph; loss machinery is skipped |
| Context samplings | 1 per cell per epoch (reshuffled) | `n_samples` (default 1), averaged | reduces variance of random gene sampling |
| Gene set | all training AnnData columns | OOV genes dropped first | vocabulary is fixed by the checkpoint |
| Normalization | CP10K + log1p (`log1p=true`) | identical, from checkpoint `data_cfg` | "same context statistics as training" |
| RNG seed | `cfg.seed` (42) | `42 + sample_idx` | deterministic, reproducible samplings |

Sources: [extract_embeddings.py](/extract_embeddings.py#L86-L110), [extract_embeddings.py](/extract_embeddings.py#L137-L143), [configs/pretrain/ember_base.yaml](/configs/pretrain/ember_base.yaml#L11)

## Configuration Reference

All tokenization behavior is governed by the `data:` section of the pretraining config, which is frozen into the checkpoint and re-applied at inference. The released `ember_base` recipe uses the values below; the `overfit_smoke` and `ember_nograph` variants inherit the same data semantics (see [Hydra Configuration Reference](10-hydra-configuration-reference) for the full config surface).

| Parameter | Default | Effect on tokenization / context |
|---|---|---|
| `context_length` | 1280 | total genes sampled per cell (fixed sequence length) |
| `zero_genes` | 256 | context slots reserved for zero-expression genes |
| `prioritize_high_expr` | `false` | `false`: uniform sample of nonzero genes; `true`: top-expressed genes fill nonzero slots |
| `mask_ratio` | 0.5 | fraction of context positions whose expression embedding is masked |
| `log1p` | `true` | CP10K library-size normalization + `log1p` on raw counts in `.X` |
| `gene_name_col` | `"feature_name"` | `adata.var` column holding gene symbols (`null` → use `var_names`) |
| `graph_on_nonzero` | `true` | restrict per-cell PPI edges to nonzero-expression genes |

Sources: [configs/pretrain/ember_base.yaml](/configs/pretrain/ember_base.yaml#L20-L30), [data.py](/ember/data.py#L30-L59)

## Where This Fits in the Pipeline

Tokenization and context construction are the single interface between raw single-cell data and everything Ember computes. Upstream of this page, [Architecture Overview](5-architecture-overview) situates the tokenizer within the full pretraining system, and [Extracting Contextual Gene Embeddings](4-extracting-contextual-gene-embeddings) shows the CLI usage of the same machinery. Downstream, the two objectives that consume the tokens — reconstruction of masked expression and PPI link prediction — are detailed in [Masked Expression Reconstruction Objective](7-masked-expression-reconstruction-objective) and [InfoNCE Link Prediction on PPI Graph](8-infonce-link-prediction-on-ppi-graph), while the pickle contract produced by extraction-time tokenization is specified in [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models).
