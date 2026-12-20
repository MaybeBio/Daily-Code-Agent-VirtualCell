

This page explains how nanomirrors converts a raw expression matrix into the input format Geneformer expects — a **rank-value tokenized** gene sequence. Unlike models that attach a continuous value channel to each gene token, Geneformer encodes expression magnitude entirely through the *order* of gene tokens in the sequence. We walk through the five-stage encoding pipeline, the vocabulary dictionaries loaded from the Hugging Face Hub, the sequence assembly rules (special tokens, truncation, padding), version-specific configurations, and the in-silico perturbation editing that manipulates sequence order to simulate CRISPR outcomes.

## Why Rank-Value Encoding

Geneformer's central design decision is that expression *values* are not fed to the transformer at all. Each cell becomes a sequence of gene token IDs sorted by descending expression; the token ID carries gene identity, and the sequence position carries expression rank. The backbone then reads rank signal through its absolute positional embeddings — the configuration uses `position_embedding_type: "absolute"`, so position 1 of the sequence (the highest-expressed gene) and position 4094 (the lowest, if present) are embedded differently.

This contrasts with the continuous-value pattern used elsewhere in nanomirrors, where a parallel value tensor is binned and embedded alongside gene identity tokens. The trade-off is a comparison worth internalizing:

| Dimension | Rank-value (Geneformer) | Continuous-value (gene + value bin) |
|---|---|---|
| Expression signal carrier | Token order in sequence | Explicit value-bin token / embedding |
| Sequence length per cell | Up to 4,094 genes (V2) | 1 token pair per expressed gene |
| Need for binning/discretization | None | Required |
| Perturbation simulation | Permutation of token order | Replacement of value bins |
| Robustness to batch scale effects | High (ranks invariant to monotone transforms) | Sensitive to normalization choices |

The pipeline that produces this encoding is strictly ordered — each stage's output is the next stage's precondition:

```mermaid
flowchart TD
    A["Raw expression matrix<br/>exprs [B, G]"] --> B["Gene canonicalization<br/>symbols / versioned IDs → Ensembl"]
    B --> C["Vocabulary alignment<br/>collapse duplicate rows, drop unknowns"]
    C --> D["Target-sum normalization<br/>scale each cell to Σ = 10,000"]
    D --> E["Median normalization<br/>divide by gene_median_dict"]
    E --> F["Zero-expression filter"]
    F --> G["Descending rank + truncation<br/>argsort(-expr)[: max_genes]"]
    G --> H["Sequence assembly<br/>[CLS] + ranked gene IDs + [EOS]"]
    H --> I["Batch padding<br/><pad> fill + attention_mask"]
    I --> J["BertForMaskedLM forward"]
```

Sources: [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L19-L21), [configuration_geneformer.py](src/nanomirrors/models/geneformer/configuration_geneformer.py#L6-L24)

## Gene Canonicalization and Vocabulary Alignment

Before any ranking can happen, arbitrary input gene labels must be reduced to the canonical vocabulary keys. The `_canonical_gene` method performs a three-step reduction: it strips whitespace, resolves gene symbols to Ensembl IDs via `gene_name_id_dict` when the label does not start with `ENS`, removes version suffixes (e.g., `ENSG00000123456.12` → `ENSG00000123456`, only when the suffix after the final dot is numeric), and finally maps through `ensembl_mapping_dict` to handle aliasing. This keeps tokenization robust whether callers pass symbols, versioned IDs, or bare Ensembl IDs — a concern shared with the broader normalization layer described in [Gene Identifier Normalization](16-gene-identifier-normalization).

All four dictionaries are **not shipped in the repository**; they are downloaded at `from_pretrained` time from the upstream `ctheodoris/Geneformer` Hub repo via `hf_hub_download`, following the pattern detailed in [Checkpoint Loading from Hugging Face Hub](9-checkpoint-loading-from-hugging-face-hub):

| Asset (V2 / gc104M) | Role in tokenization |
|---|---|
| `token_dictionary_gc104M.pkl` | Gene Ensembl ID → integer token ID, plus special tokens (`<pad>`, `<cls>`, `<eos>`) |
| `gene_median_dictionary_gc104M.pkl` | Per-gene median expression used as the value-normalization denominator |
| `ensembl_mapping_dict_gc104M.pkl` | Ensembl alias → canonical Ensembl ID |
| `gene_name_id_dict_gc104M.pkl` | Gene symbol → Ensembl ID |

The V1 model variant uses the parallel `gene_dictionaries_30m/` file set instead. During the alignment loop, the tokenizer iterates over the input gene axis, dropping genes absent from either the token dictionary or the median dictionary into an `unknowns` report, and — importantly — **summing expression values whenever multiple input columns resolve to the same canonical ID**. This duplicate collapse guarantees the aligned matrix has exactly one column per vocabulary gene before normalization.

Sources: [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L45-L56), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L126-L159), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L303-L360)

## The Encoding Pipeline: Normalize, Rank, Assemble

The `encode` method accepts an `[B, G]` expression matrix and executes the pipeline verbatim. Input state is validated first: log1p-transformed inputs are inverted with `np.expm1`, and the matrix must be finite and nonnegative, otherwise a `ValueError` aborts encoding. If the caller has not already performed library-size normalization, each cell's aligned values are scaled to `target_sum = 10,000`. Median normalization then divides every gene's value by its cohort median from the dictionary — this rescaling is what makes cross-gene comparisons meaningful in the ranking step, since a raw count of 50 means very different things in a housekeeping gene versus a transcription factor.

The rank step itself is one decisive line: per cell, the tokenizer masks non-zero entries, computes `np.argsort(-row[non_zero_mask])[:self.max_genes]`, and selects the corresponding gene token IDs. Genes with exactly zero expression are excluded from the sequence entirely — silence is represented by *absence*, not by a zero-value token. Sequence assembly prepends `<cls>` and appends `<eos>` (V2 only), then the ragged cell sequences are packed into a rectangular `[B, T]` tensor padded with `<pad>`, from which the attention mask is derived as `input_ids != pad_token_id`.

> [!TIP]
> Token IDs do not encode expression values — the descending sort does. The integer ID only identifies *which* gene; its position after sorting encodes *how highly* it is expressed, and the BERT backbone's absolute position embeddings (positions 0..T−1) are the mechanism through which the transformer perceives that rank signal.

The output contract is fully typed and auditable:

| Key | Shape / Type | Meaning |
|---|---|---|
| `input_ids` | `[B, T]` int64 | `[CLS]` + ranked gene tokens + `[EOS]`, padded |
| `attention_mask` | `[B, T]` int64 | 1 for real tokens, 0 for padding |
| `unknown_genes` | `set` | Input genes absent from vocabulary (dropped) |
| `uncovered_retained_genes` | `set` | Requested retain-genes absent from vocabulary |

Sources: [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L104-L135), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L160-L215)

## Sequence Budget and Gene Retention

Each cell competes for a fixed sequence budget: `max_genes = model_input_size − 2` when special tokens are enabled, giving 4,094 rankable genes for V2 (4,096 positions minus `<cls>` and `<eos>`) and 2,048 for V1, which has no special tokens. Cells exceeding the budget are silently truncated at the tail of the ranking — the lowest-expressed genes are the ones dropped, which is a defensible policy since they carry the least rank information.

Truncation becomes a problem for perturbation analysis: if a CRISPR target gene ranks low in a control cell, naive truncation would remove it, making the subsequent perturbation edit impossible. `_retain_genes` solves this with an explicit space-recycling strategy — it deduplicates the requested retain list, canonicalizes each entry, drops out-of-vocabulary genes into the `uncovered` report, and then **pops non-retained tokens from the end of the ranked sequence** (never a retained one) to make room before appending the retained tokens. If the retain list itself exceeds the sequence length, encoding fails loudly with a `ValueError`.

Sources: [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L33-L35), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L58-L102), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L190-L196)

## Version Configurations: V1 vs V2

Two dictionary generations and three model scales coexist behind one tokenizer class. The `GeneformerTokenizerConfig` diverges structurally — V2 uses special tokens and a 4,096-token window, V1 uses neither — while `GeneformerConfig.from_pretrained` maps model names to backbone geometry:

| Model | Positions | Vocab | Hidden | FFN | Heads / Layers | Dropout | Special tokens |
|---|---|---|---|---|---|---|---|
| `geneformer-v1-10m` | 2,048 | 25,426 | 256 | 512 | 4 / 6 | 0.02 | No |
| `geneformer-v2-104m` | 4,096 | 20,275 | 768 | 3,072 | 12 / 12 | 0.1 | `<cls>`, `<eos>` |
| `geneformer-v2-316m` | 4,096 | 20,275 | 1,152 | 4,608 | 18 / 18 | 0.1 | `<cls>`, `<eos>` |

All three configurations share BERT-family constants: ReLU activation, `type_vocab_size = 2`, `layer_norm_eps = 1e-12`, and absolute position embeddings. The `to_hf_config` method translates this dataclass into a native `transformers.BertConfig`, which is the exact contract the backbone consumes — a deliberate reuse decision covered next.

Sources: [configuration_geneformer.py](src/nanomirrors/models/geneformer/configuration_geneformer.py#L6-L24), [configuration_geneformer.py](src/nanomirrors/models/geneformer/configuration_geneformer.py#L26-L75), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L316-L324)

## In-Silico Perturbation as Sequence Editing

Because expression magnitude *is* sequence position, simulating a genetic perturbation requires no forward pass and no value arithmetic — it is a **permutation of the token sequence**. The `edit` method takes baseline-encoded `input_ids`, locates the perturbation target tokens (raising an error if any target was not retained in the baseline, which is exactly why `_retain_genes` exists), and applies one of three rewrites:

| `pert_method` | Sequence operation | Biological analogue |
|---|---|---|
| `activation` | Move perturbation tokens to the **front** of the ranked sequence | Overexpression: target becomes top-ranked |
| `interference` | Move perturbation tokens to the **back** of the ranked sequence | Knockdown: target sinks to lowest rank |
| `deletion` | Remove perturbation tokens entirely | Knockout: gene absent from sequence |

The task layer maps experimental protocols onto these operations — `CRISPRi` → interference, `CRISPRa` → activation, anything else → deletion. Cells labeled `control` are skipped, since editing does not apply to them. Each edited row is rewritten from position zero, with the tail re-padded to `<pad>` and its attention mask zeroed; deletion therefore also shortens the effective sequence length rather than leaving a hole.

> [!TIP]
> CRISPRa/CRISPRi map directly onto sequence geometry: "front" tokens are the highest-rank positions the model interprets as strong expression, so `activation = pert_tokens + remaining` and `interference = remaining + pert_tokens` are not arbitrary conventions — they are the rank-value analogue of up- and down-regulation.

The `GeneformerInputEncoderForPerturbation` wrapper composes these steps into one batched call: it tokenizes the single control cell per pair (with perturbation targets retained), derives the edited variant via `edit`, and returns the four-tensor contract (`ctrl_input_ids`, `ctrl_attention_mask`, `edited_input_ids`, `edited_attention_mask`) alongside the raw target expression that the prediction head will regress against. How those tensors flow into the prediction network is the subject of [Perturbation Prediction Heads and Decoders](13-perturbation-prediction-heads-and-decoders), and how control cells are selected and paired upstream is covered in [Control-Cell Pairing Strategies](17-control-cell-pairing-strategies).

Sources: [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L218-L301), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L362-L437)

## Model Consumption: The BERT Backbone

Whereas the scGPT implementation in this repository is written from scratch (see [scGPT Transformer From Scratch](10-scgpt-transformer-from-scratch)), the Geneformer backbone is **composed, not reimplemented**: `GeneformerModel` instantiates a Hugging Face `BertForMaskedLM` from the translated config and loads upstream safetensors weights from the `ctheodoris/Geneformer` Hub repo with `strict=False`. The MLM head is carried along but unused for embeddings — the model exposes two read-out paths, both defaulting to the **penultimate hidden state** (`embedding_layer=-2`) to avoid head-layer specialization:

- `encode_cell` pools token states into one `[B, H]` vector (mean by default, max optional),
- `encode_gene` returns the full `[B, L, H]` token-state tensor for per-gene embeddings.

The full interaction topology across the subpackage:

```mermaid
flowchart LR
    subgraph AutoLayer["Unified API layer"]
        AIE["AutoInputEncoder"]
        AIEP["AutoInputEncoderForPerturbationResponsePrediction"]
    end
    subgraph Package["nanomirrors.models.geneformer"]
        GIE["GeneformerInputEncoder"]
        GIEP["GeneformerInputEncoderForPerturbation"]
        GT["GeneformerTokenizer"]
        GM["GeneformerModel<br/>(wraps BertForMaskedLM)"]
        GPR["GeneformerForPerturbationResponsePrediction"]
    end
    HUB[("ctheodoris/Geneformer<br/>4 pickle dictionaries + model.safetensors")]
    AIE -->|"registry resolve"| GIE
    AIEP -->|"registry resolve"| GIEP
    GIE --> GT
    GIEP --> GT
    GT -->|"input_ids, attention_mask"| GM
    GIEP -->|"ctrl + edited sequences"| GPR
    GPR --> GM
    HUB -->|"pickles"| GT
    HUB -->|"safetensors"| GM
```

The registry-based dispatch from the `Auto*` classes is documented in [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution) and [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer); from a tokenization standpoint, the only relevant fact is that encoder selection is name-driven and lands here.

Sources: [modeling_geneformer.py](src/nanomirrors/models/geneformer/modeling_geneformer.py#L9-L59), [input_encoding_auto.py](src/nanomirrors/auto/input_encoding_auto.py#L1-L18)

## End-to-End Usage

Through the unified API, tokenization is invisible — you hand raw expressions and gene names to `AutoInputEncoder` and receive model-ready tensors:

```python
model = AutoModel.from_pretrained("Geneformer-V2-104M")
input_encoder = AutoInputEncoder.from_pretrained("Geneformer-V2-104M", gene_names=genes)
inputs = input_encoder.encode({"exprs": exprs})          # rank-value tokenization happens here
cell_embeddings = model.encode_cell(**inputs)             # [B, 768]
```

Note that `encode` defaults to `input_log1ped=True` and `target_sum_normalized=True`, matching the preprocessed schema the data layer produces — pass `False` for either flag if you are feeding raw counts. Because tokenization is deterministic given the dictionaries, the entire path is covered by the reproducibility methodology in [Numerical Equivalence Verification Methodology](20-numerical-equivalence-verification-methodology).

Sources: [example.py](example.py#L1-L20), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L439-L475)

## Where to Go Next

- **Upstream in this Deep Dive**: [Architecture Overview](6-architecture-overview) situates the geneformer subpackage within the codebase, and [scGPT Transformer From Scratch](10-scgpt-transformer-from-scratch) contrasts this composed-BERT approach with a hand-built transformer.
- **Downstream consumers**: [Perturbation Prediction Heads and Decoders](13-perturbation-prediction-heads-and-decoders) continues exactly where `GeneformerInputEncoderForPerturbation` leaves off, and [Cell Embedding Workflow](3-cell-embedding-workflow) / [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow) show the tokenization in action end-to-end.
- **Adjacent layers**: [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions) defines the expression matrices this tokenizer consumes, and [Extending with New Models](21-extending-with-new-models) explains how a third tokenizer family would slot into the same registry.