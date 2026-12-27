

This page dissects the encoding scheme at the heart of Stage 2: how raw single-cell UMI counts from the Wu et al. (2021) breast cancer atlas are transformed into ordered, `<cls>`-framed token sequences that Geneformer-V2-104M consumes. It covers the median-rescaled rank-value formula, the dictionary-driven vocabulary construction, the deterministic sequence assembly algorithm, the batched forward pass that extracts penultimate-layer embeddings, and the per-gene rank statistics that the tokenization itself produces for downstream null calibration. Virtual perturbation operators and null-pool design are covered by their dedicated pages and referenced only at their boundaries.

## Design Rationale: From Raw Counts to Rank-Value Space

Geneformer does not embed raw expression magnitudes. For each cell, Stage 2 applies a two-step transformation: counts-per-10K (CP10K) library normalization, followed by division of each gene by its dataset-level median expression. Concretely, for gene *g* in cell *i*:

**rank-value(g, i) = ( UMI(g, i) / max(lib_total(i), 1.0) × 10⁴ ) / median(g)**

The code implements this in a single vectorized line — `norm_vals = (row[nz] / max(float(lib_all[i]), 1.0) * 1e4) / med_k[nz]` — where `row` is the cell's count vector restricted to detected genes, `lib_all[i]` is the cell's total UMI, and `med_k` holds per-gene medians from the Geneformer median dictionary. The resulting *ordering* of genes by rank-value, not their magnitudes, is the information carried into the model: rank position encodes relative expression context in a way that is invariant to library-size scaling and calibrated against each gene's typical dynamic range. This is why Stage 2's summary metadata records the tokenizer simply as `median_rescaled_CP10K` with `["<cls>", "<eos>"]` special tokens and a `rank1_insertion` overexpression operator.

```mermaid
flowchart LR
    A["Raw UMI counts<br/>(sparse CSR, genes x cells transposed)"] --> B["CP10K normalization<br/>UMI / total_cell_UMI * 1e4"]
    B --> C["Median rescaling<br/>divide by gene_median_dictionary_gc104M"]
    C --> D["Descending stable sort<br/>keep top 4094 genes"]
    D --> E["Sequence assembly<br/>[&lt;cls&gt;] + gene tokens + [&lt;eos&gt;]"]
    E --> F["Geneformer-V2-104M<br/>BertForMaskedLM.bert encoder"]
    F --> G["Penultimate hidden states<br/>hidden_states[-2], layer 11 of 12"]
```

The diagram reads left to right as the exact data path inside `encode_cells_v2` and `forward_batched_v2`; each arrow corresponds to a verified code operation, not a conceptual abstraction.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L60-L75), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L1-L21), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L591-L617)

## Dictionary-Driven Vocabulary Construction

Before any cell can be tokenized, the count-matrix gene symbols must be mapped onto Geneformer-V2-104M's token identifiers. Stage 2 loads three pickle dictionaries from the pretrained checkpoint cache and computes their intersection against the count-matrix gene list. Only genes present in all three dictionaries — and whose token IDs are not reserved special tokens `{0, 1, 2, 3}` — survive as parallel arrays: `col_j` (column indices into the count matrix), `sym_k` (HGNC symbols), `tok_k` (integer token IDs), and `med_k` (float32 median rescaling factors), plus a `sym2tok` lookup for perturbation targeting. The console reports coverage as `Mapped {len(sym_k)}/{len(genes)} genes to V2 token + median dictionaries`, making vocabulary attrition explicit at runtime.

| Dictionary file | Key → Value | Role in tokenization |
|---|---|---|
| `token_dictionary_gc104M.pkl` | Ensembl gene ID → integer token ID | Assigns each gene its model-vocabulary identifier; special IDs `{0,1,2,3}` excluded |
| `gene_name_id_dict_gc104M.pkl` | HGNC symbol → Ensembl gene ID | Bridges the count matrix's symbol-based gene axis to Ensembl keys |
| `gene_median_dictionary_gc104M.pkl` | Ensembl gene ID → median expression | Denominator of the rank-value rescaling; model-specific calibration |

This triple-intersection design guarantees that every token emitted into a sequence has both a rescaling factor and a valid vocabulary ID — there is no code path that could emit an unmapped gene.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L281-L298)

## Sequence Assembly: `encode_cells_v2`

The function `encode_cells_v2(C, lib_all, sym_k, tok_k, med_k, max_len=MAX_LEN)` is the tokenizer itself. Per cell it executes a fixed six-step pipeline:

| Step | Operation | Code detail |
|---|---|---|
| 1 | Detect expressed genes | `np.where(row > 0)[0]` — zero-count genes never enter the vocabulary ordering |
| 2 | Handle empty cells | Degenerate `[CLS_ID, EOS_ID]` sequence with empty symbol list |
| 3 | Compute rank-values | CP10K normalization with library clamp `max(lib, 1.0)`, then median division |
| 4 | Rank-order genes | `np.argsort(-norm_vals, kind="stable")`, truncated to top `max_len - 2 = 4094` genes |
| 5 | Frame the sequence | Prepend `CLS_ID = 2`, append `EOS_ID = 3` |
| 6 | Emit parallel symbol list | `syms_list` mirrors token order for downstream gene-targeted perturbation logic |

The truncation ceiling is not arbitrary: `MAX_LEN = 4096` matches Geneformer-V2-104M's `max_position_embeddings`, and reserving two positions for `<cls>` and `<eos>` yields the 4,094-gene budget. Per-cell complexity is O(nz log nz) for the sort, where nz is the number of detected genes — comfortably below the cap for typical droplet-data detection rates, meaning truncation rarely binds in practice for these epithelial cells.

> [!TIP]
> The stable descending sort (`kind="stable"`) resolves rank-value ties by column index, making tokenization fully deterministic for a fixed matrix — a prerequisite for the seeded reproducibility chain (`SEED = 20261119`) that the rank-matched nulls depend on downstream.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L60-L75), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L40-L46)

## Consuming Tokens: Batched Forward Pass & Embedding Extraction

Tokenization is only half the contract; `forward_batched_v2` defines how sequences are batched and what the model returns. Cells are first sorted by sequence length, then grouped into batches of `BATCH_SIZE = 8` — a length-sorted strategy that minimizes wasted padding within each batch. Padded positions are filled with `PAD_ID = 0` and masked via an explicit `attention_mask`, so the encoder attends only to genuine gene tokens and the two special tokens. The call requests `output_hidden_states=True` and indexes `hidden_states[EMB_LAYER_IDX]` with `EMB_LAYER_IDX = -2`, i.e., the penultimate layer (layer 11 of the 12-layer model, annotated in the code as `emb_layer=-1` per Geneformer convention). The function returns two artifacts per cell: the full per-token hidden-state sequence `h_seq` (used to score gene displacement under perturbation), and a mean-pooled cell embedding computed over expressed gene tokens only — `h_seq[1:L-1].mean(dim=0)` explicitly excludes the `<cls>` token at position 0 and `<eos>` at position L-1. These pooled embeddings are what build the Normal-epithelial and high-APP TNBC reference centroids used for cell-state directional scoring.

| Constant | Value | Purpose |
|---|---|---|
| `MAX_LEN` | 4096 | Model `max_position_embeddings`; bounds sequence length |
| `PAD_ID` | 0 | Padding token ID for dynamic right-padding |
| `CLS_ID` / `EOS_ID` | 2 / 3 | Sequence framing tokens, prepended/appended by the tokenizer |
| `EMB_LAYER_IDX` | −2 | Penultimate hidden layer (layer 11 of 12) — the embedding readout |
| `BATCH_SIZE` | 8 | Length-sorted batch width for the forward pass |
| Device | `mps` if available, else `cpu` | Selected via `torch.backends.mps.is_available()` |

> [!TIP]
> For the degenerate two-token empty-cell sequence, mean pooling falls back to `h_seq[0]` — the `<cls>` embedding — instead of averaging over an empty slice, an edge case that keeps the batched forward pass total without silently producing NaN embeddings.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L78-L105), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L40-L46), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L267-L271), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L300)

## How Perturbations Read the Tokenized State

The token sequences and per-token embeddings produced above are the exact substrate the perturbation operators act on. When a deletion or rank-1 overexpression is applied, perturbed sequences are re-encoded through the same `encode`→`forward` path, and gene displacement is scored by matching each surviving gene's *first occurrence position* in the perturbed sequence (`pt_pos` maps token ID → earliest position, skipping `<cls>`/`<eos>`) against its WT position, computing `1 − cosine_similarity(h_wt, h_pert)` per gene. Two tokenization-level semantics are load-bearing here: perturbation eligibility is defined by token membership — a deletion target must appear in the cell's `syms` list for that cell to be scored — and because `<cls>` anchors position 0, the overexpression operator inserts target tokens at index 1, guaranteeing rank-1 positioning. The full operator semantics, gene-shift aggregation, and APP-panel scoring are detailed in the dedicated perturbation page.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L108-L134), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L161-L232), [In-Silico Deletion & Overexpression](9-in-silico-deletion-and-overexpression)

## Tokenization-Derived Rank Statistics

A distinctive property of this architecture is that tokenization itself emits calibration statistics. After encoding the 450-cell patient-balanced ER+ Core Pool (50 HLA-A+B2M+ ER+ cells × 9 patients), Stage 2 walks every cell's symbol list to record each gene's 1-based rank position, then computes two per-gene quantities: `gene_v2_med_rank` (the median token rank across the pool) and `gene_v2_det` (detection rate, i.e., fraction of pool cells in which the gene's token appears). These are logged for a diagnostic gene panel — B2M, HLA-A, TAP1, PSMB8, ESR1, HDAC1/2/3, JAK1, STAT1, IRF1, NLRC5 — and, critically, define the rank-matched null band: candidate background genes for null perturbations must fall within ±350 rank positions of the reference targets (HDAC1/2/3, JAK1, STAT1) and inside detection-rate windows (0.22–0.72 for single-gene nulls, 0.35–0.78 for combinatorial nulls), with mitochondrial, ribosomal, and immune/HDAC-pathway genes excluded. Each perturbation's summary also stores `target_median_v2_ranks`, and the final JSON spec persists the full `key_gene_v2_median_ranks` map plus a Spearman correlation between null rank and null shift — evidence that rank matching actually neutralized the rank confound.

```mermaid
flowchart TB
    A["encode_cells_v2<br/>450 Core Pool sequences"] --> B["Rank census<br/>enumerate(syms, 1) per cell"]
    B --> C["gene_v2_med_rank<br/>median token rank per gene"]
    B --> D["gene_v2_det<br/>detection rate per gene"]
    C --> E["Rank-matched null band<br/>ref rank ± 350"]
    D --> F["Detection windows<br/>single: 0.22-0.72 / combo: 0.35-0.78"]
    E --> G["115 empirical nulls<br/>40 single + 25 combo2 + 25 combo3 + 25 OE"]
    F --> G
    G --> H["Empirical p-values<br/>(1 + #{null >= observed}) / (1 + N_null)"]
```

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L325-L367), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L446-L471), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L568-L589), [Rank-Matched Null Design](12-rank-matched-null-design), [Empirical P-Value Calibration](13-empirical-p-value-calibration)

## Environment & Artifact Contract

The tokenizer depends on the Geneformer-V2-104M checkpoint and its three dictionaries, expected under `~/.cache/geneformer/` (`gf_dicts/geneformer/` for the pickles, `Geneformer-V2-104M/` for the weights), loaded via `transformers.BertForMaskedLM` with the classification head stripped to expose the raw `.bert` encoder in `eval()` mode. Execution is guarded by a data-presence check for the Wu et al. count matrix, and all tokenization-derived outputs land under `results/stage2_geneformer/`: the Core Pool manifest (`er_core_pool_cells.csv`, including per-cell `seq_len`), per-perturbation gene-shift tables, the null summary CSV, and the JSON spec block recording the tokenizer configuration verbatim.

| Output artifact | Content |
|---|---|
| `er_core_pool_cells.csv` | Barcode, matrix index, patient, UMI/gene counts, and tokenized `seq_len` per Core Pool cell |
| `gf_<pert_name>_gene_shifts.csv` | Per-gene mean displacement, cell count, and percentile for each virtual perturbation |
| `gf_null_summary.csv` | Per-null target, median V2 rank, and all shift metrics across 115 rank-matched nulls |
| `gf_perturbation_summary.json` | Perturbation summaries + `_meta` spec: model, tokenization, special tokens, `max_len`, `emb_layer`, OE operator, null counts, rank band, key-gene ranks |

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L33-L38), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L300), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L16-L20), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L628-L638), [README.md](README.md#L55-L55), [requirements.txt](requirements.txt#L11-L14)

## Position in the Pipeline

Tokenization is the pivot between cohort construction and virtual perturbation. Upstream, the ER+ Core Pool and reference centroids derive from the Stage 1 epithelial gating of the Wu et al. atlas, with patient-balanced subsampling bounding patient dominance — details in [Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis) and the overall stage layout in [Six-Stage Pipeline Architecture](4-six-stage-pipeline-architecture). Downstream, the perturbation operators that mutate these sequences are specified in [In-Silico Deletion & Overexpression](9-in-silico-deletion-and-overexpression), while the rank statistics harvested here are consumed by [Rank-Matched Null Design](12-rank-matched-null-design) and converted into calibrated inference in [Empirical P-Value Calibration](13-empirical-p-value-calibration). For the eventual bias comparison against the GRN-based engine, the counterpart entry point is [pcNet Construction & Tensor Denoising](10-pcnet-construction-and-tensor-denoising).