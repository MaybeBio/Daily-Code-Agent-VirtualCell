

Stage 1 does not learn gene semantics from scratch. Two curated artifacts in `prior_knowledge/` — a gene dictionary with **orthology connected components** (`gene_dict.h5ad`) and precomputed **ESM2 protein embeddings** (`esm2_embeddings_d5120.txt`) — inject evolutionary and protein-level priors into every tokenized cell. This page dissects the exact data contract these artifacts impose, how the tokenizer converts them into parallel token streams, and which Stage 1 configuration flags activate each prior. It assumes you have read [Tokenization Pipeline](6-tokenization-pipeline); downstream usage belongs to [Pretrained Weights and Data Setup](3-pretrained-weights-and-data-setup).

## The Two Prior Knowledge Artifacts

The `prior_knowledge/` directory ships exactly two files, each with a strictly validated schema:

| Artifact | Format | Content | Validated at |
|---|---|---|---|
| `gene_dict.h5ad` | AnnData (`.var` table) | Per-gene: `gene_id`, `homo_connect_id`, `gene_type_id`, per-assay mean columns (`mean_merfish`, `mean_xenium`, …) | tokenizer.py L202–216 |
| `esm2_embeddings_d5120.txt` | Delimited text matrix | 5120-dimensional ESM2 protein-language-model embeddings, matching `esm_emb_dim` in Stage 1 config | stage1_config.py L54–55 |

The gene dictionary is the alignment backbone: `load_gene_dict_and_mean` reads it once per tokenization run and resolves the assay-specific mean column used for expression normalization ([tokenizer.py](/brainbeacon/tokenizer.py#L231-L246)). If the required `.var` columns are absent, `normalize_gene_dict_var` fails fast with an explicit missing-column error — the contract is `{gene_id, homo_connect_id, gene_type_id}` ([tokenizer.py](/brainbeacon/tokenizer.py#L202-L216)). Any input AnnData must additionally carry Ensembl IDs in `var.index`, which are intersected and reordered against the dictionary before tokenization ([tokenizer.py](/brainbeacon/tokenizer.py#L956-L961), [tokenizer.py](/brainbeacon/tokenizer.py#L457-L466)).

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L202-L246), [tokenizer.py](/brainbeacon/tokenizer.py#L956-L961), [stage1_config.py](/brainbeacon/configs/stage1_config.py#L54-L55)

## Homology Connected Components: The Cross-Species Vocabulary

The `homo_connect_id` column assigns each gene to a **connected component of orthologous genes** across species. The cardinality of this space is fixed in Stage 1 config: `n_connect_comp: 46714` homology components span `n_tokens: 92076` gene tokens ([stage1_config.py](/brainbeacon/configs/stage1_config.py#L13-L15)). In other words, the homology prior compresses the gene vocabulary by roughly half, fusing orthologs from human, macaque, marmoset, and mouse — all species present in the pretraining corpus ([stage1_config.py](/brainbeacon/configs/stage1_config.py#L69-L90)).

At tokenization time, each gene contributes its component id to a dedicated token stream. Inside the numba-compiled `_sub_tokenize_data`, per-cell gene lists are sorted by descending expression, then three identifier streams are emitted in parallel: `gene_ids = gene_id[sorted_indices] + aux_tokens` shifts gene tokens above the auxiliary vocabulary, while `gene_connect = gene_connect_comp[sorted_indices] + 1` shifts homology ids by exactly one, reserving 0 as padding ([tokenizer.py](/brainbeacon/tokenizer.py#L702-L758)). `tokenize_data` wraps this after size-factor normalization and division by the assay mean vector ([tokenizer.py](/brainbeacon/tokenizer.py#L761-L786)).

**Critical implementation insight**: the homology stream is resolved through a global lookup table rather than per-batch dictionaries. `_build_global_feature_lookups` builds a flat `int32` array where `connect_comp_lookup[gene_ids] = connect_comp_ids` — indexed directly by the offset gene token id ([tokenizer.py](/brainbeacon/tokenizer.py#L1385-L1398)). This lookup is persisted into every training bundle via `_write_job_bundle`, alongside the `x_connect_comp` stream itself, so the batch assembler can recover homology membership from a gene token alone in O(1) ([tokenizer.py](/brainbeacon/tokenizer.py#L1056-L1067)).

Sources: [stage1_config.py](/brainbeacon/configs/stage1_config.py#L13-L15), [tokenizer.py](/brainbeacon/tokenizer.py#L702-L786), [tokenizer.py](/brainbeacon/tokenizer.py#L1385-L1398), [tokenizer.py](/brainbeacon/tokenizer.py#L1056-L1067)

## Token Stream Architecture and Prefix Alignment

Tokenization produces five positionally aligned streams of length `context_length = 1000`. The in-memory inference path (`tokenize_adata_in_memory`) returns them as a single dictionary, including the `connect_comp` stream verbatim ([tokenizer.py](/brainbeacon/tokenizer.py#L1287-L1295)). Prefix tokens for cell density, assay, and species are prepended to the gene stream by `_prepend_prefix_tokens`, and the corresponding positions in the homology, RNA-type, and deviation streams are filled with **zero** — the shared padding sentinel ([tokenizer.py](/brainbeacon/tokenizer.py#L1326-L1372)).

| Stream | Vocabulary size | Offset rule | Padding | Built from |
|---|---|---|---|---|
| `gene_id` | `n_tokens = 92,076` | `+ n_aux (AUX_TOKEN)` | 0 | gene_dict `.var["gene_id"]` |
| `connect_comp` (homology) | `n_connect_comp = 46,714` | `+ 1` | 0 | gene_dict `.var["homo_connect_id"]` |
| `rna_type` | `n_rna_type = 33` | `+ 1` | 0 | gene_dict `.var[gene_type_id]` |
| `deviation_bin` | bins 0–5 | raw bins | 0 | spatial deviation (see [Spatial Token Features](7-spatial-token-features-density-and-deviation)) |
| `exp` | continuous | — | 0.0 | normalized expression |

The full data flow from artifacts to model reads as follows:

```mermaid
flowchart TB
    subgraph PK["prior_knowledge/"]
        GD["gene_dict.h5ad<br/>gene_id · homo_connect_id · gene_type_id · mean_assay"]
        ESM["esm2_embeddings_d5120.txt<br/>(5120-d ESM2 vectors)"]
    end
    subgraph TOK["tokenizer.py"]
        A["align to gene_dict<br/>(Ensembl ID intersection)"]
        N["sf_normalize ÷ assay mean"]
        S["_sub_tokenize_data<br/>top-k genes by expression"]
        L["_build_global_feature_lookups<br/>lookup[gene_id+n_aux] = connect_id+1"]
    end
    subgraph ST["Parallel token streams"]
        G["gene_id stream"]
        H["connect_comp stream"]
        R["rna_type stream"]
    end
    subgraph M["Stage 1 embedding layer"]
        P["OmicsEmbeddingLayer<br/>gene_emb (arbitrary width) → extra_linear → enc_hid"]
    end
    GD --> A --> N --> S
    S --> G & H & R
    GD --> L --> H
    ESM -.->|esm_emb_dim = 5120| P
    G --> P
```

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L1287-L1295), [tokenizer.py](/brainbeacon/tokenizer.py#L1326-L1372), [stage1_config.py](/brainbeacon/configs/stage1_config.py#L23)

## ESM2 Protein Embeddings

The second prior is purely protein-level: `esm2_embeddings_d5120.txt` holds 5120-dimensional embeddings from ESM2, and Stage 1 config pins the dimension explicitly with `'esm_emb_dim': 5120` ([stage1_config.py](/brainbeacon/configs/stage1_config.py#L54)). The activation surface lives in the same config block as the homology flags: `'use_esm_emb': True` and `'use_homo_emb': True` are both on by default, alongside `'use_gene_id_emb'` and `'use_rna_type_emb'` ([stage1_config.py](/brainbeacon/configs/stage1_config.py#L38-L41)).

The injection point for any external gene embedding — ESM vectors or homology-derived vectors — is the Stage 1 embedder. `OmicsEmbeddingLayer` accepts a `gene_emb` matrix of **arbitrary width**, wraps it in `OmicsEmbedder` as an `nn.Parameter` (trainable unless `fix_embedding=True`), and projects it to the encoder hidden size through a dedicated `extra_linear` MLP reading `feat_enc.bb_gene_emb.shape[-1]` ([omics_bb.py](/brainbeacon/bbcellformer/embedder/omics_bb.py#L9-L16), [omics_bb.py](/brainbeacon/bbcellformer/embedder/omics_bb.py#L77-L82)). This is why `esm_emb_dim` can be 5120 while `dim_model` is 1024: the width mismatch is absorbed by the projection layer, not by resizing the prior ([stage1_config.py](/brainbeacon/configs/stage1_config.py#L5-L10)).

> [!TIP]
> The embedder resolves input genes through a name→row index map built from `pretrained_gene_list`; if your AnnData carries genes outside that list, they are silently dropped via the `if o in self.gene_index` filter in the input-path branch ([omics_bb.py](/brainbeacon/bbcellformer/embedder/omics_bb.py#L33-L35)). Always intersect against `gene_dict.var.index` before inference to know exactly which genes survive.

Sources: [stage1_config.py](/brainbeacon/configs/stage1_config.py#L38-L54), [omics_bb.py](/brainbeacon/bbcellformer/embedder/omics_bb.py#L9-L16), [omics_bb.py](/brainbeacon/bbcellformer/embedder/omics_bb.py#L77-L82)

## Configuration Surface for Prior Knowledge Blending

Beyond the on/off flags, `stage1_config` exposes a fine-grained geometry-controloption set that operates on both priors. The config file documents the accepted key vocabulary directly in inline comments ([stage1_config.py](/brainbeacon/configs/stage1_config.py#L42-L51)):

| Option | Default | Documented values | Semantics |
|---|---|---|---|
| `homo_mean_targets` | `[]` | `["gene_id", "esm"]` | Pool per-component means of these embeddings as homology representations |
| `comp_mean_bias` | `[]` | `gid`, `homo`, `rna` | Add component-level mean bias for selected branches |
| `comp_center` | `[]` | `gid`, `homo`, `rna`, `pos`, `dev`, `esm` | Center selected token features by homology component |
| `comp_scale` | `{}` | `gid`, `homo`, `rna`, `esm`, `dev`, `pos` → float | Per-component scale weights for each feature branch |

All are disabled by default in the released Stage 1 config, meaning the shipped checkpoint expects raw prior embeddings rather than component-normalized variants ([stage1_config.py](/brainbeacon/configs/stage1_config.py#L42-L51)). Note the canonical shorthand mapping: `gid` ↔ `gene_id`, `homo` ↔ homology component, `esm` ↔ ESM2.

> [!TIP]
> Because `connect_comp_lookup` is rebuilt from `config_train["n_aux"]` and `config_train["n_tokens"]` at tokenization time ([tokenizer.py](/brainbeacon/tokenizer.py#L1005-L1009)), changing vocabulary constants in Stage 1 config invalidates every pre-tokenized training bundle — lookups are sized as `max(max_gene_token + 1, n_tokens + n_aux + 1)` and are stored on disk, not recomputed at load time.

Sources: [stage1_config.py](/brainbeacon/configs/stage1_config.py#L42-L51), [tokenizer.py](/brainbeacon/tokenizer.py#L1005-L1009), [tokenizer.py](/brainbeacon/tokenizer.py#L1375-L1382)

## Why Two Priors, Not One

The two priors are complementary by construction. The homology component is a **discrete, species-invariant identity**: it lets a macaque ortholog and its human counterpart share embedding infrastructure across the multi-species pretraining corpus, and it provides the pooling key for `homo_mean_targets`. ESM2 embeddings are a **continuous, structure-aware signal**: they carry evolutionary and biophysical information about the protein product regardless of whether the gene is measured in any given panel. The token stream design reflects this — homology enters as a parallel integer stream resolvable via lookup, while ESM2 enters as a dense vector projected into the model width. Ablating either prior is a one-flag change (`use_homo_emb`, `use_esm_emb`), which is precisely what the ablation configuration directory is structured to explore.

Sources: [stage1_config.py](/brainbeacon/configs/stage1_config.py#L38-L51), [omics_bb.py](/brainbeacon/bbcellformer/embedder/omics_bb.py#L49-L82)

## Where to Go Next

- To see how these streams are consumed by masking during pretraining, continue to [Pretraining Dataset and Masking Strategy](9-pretraining-dataset-and-masking-strategy).
- For the spatial token streams referenced in the table above, see [Spatial Token Features: Density and Deviation](7-spatial-token-features-density-and-deviation).
- To obtain the actual `gene_dict.h5ad` and ESM2 files for your environment, follow [Pretrained Weights and Data Setup](3-pretrained-weights-and-data-setup).
- For the Stage 2 architecture these tokens ultimately feed, see [Dual-Stage Architecture Overview](5-dual-stage-architecture-overview).