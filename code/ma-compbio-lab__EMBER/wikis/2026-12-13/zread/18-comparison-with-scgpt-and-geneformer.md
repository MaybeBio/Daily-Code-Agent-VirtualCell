

This page explains where EMBER's comparison against scGPT and Geneformer actually lives in this repository, and which architectural axes separate it from those models. The critical structural fact: EMBER never imports scGPT or Geneformer as code. The comparison is operationalized entirely through a **frozen-embedding pickle contract** — every model, including a randomly initialized control, is reduced to a `{group: {gene_symbol: float32[D]}}` pickle and pushed through the identical benchmark protocol. Understanding that mechanism is what makes the numbers in the paper reproducible from this codebase.

## Where the Comparison Actually Lives: One Interface, Many Models

The dependency list contains no foundation-model packages — only PyTorch, anndata, Hydra, and evaluation machinery. Baseline models never run inside this repository; they arrive as pre-computed embedding pickles from the data release. The repo ships "every Ember and baseline embedding from the paper under these names (e.g. `ember_base_lincs`, `scgpt_pan_cancer_lincs`)" via `./scripts/download_data.sh embeddings`, stored under `embeddings/{ember,baselines}/*.pkl` and linked into `embeddings/` for evaluation without extraction.

Sources: [pyproject.toml](pyproject.toml#L14-L26), [README.md](README.md#L96-L99)

This decoupling produces a clean evaluation pipeline where the *only* thing that varies between models is the pickle itself. EMBER's extraction is provided (`extract_embeddings.py`), baseline models are extracted by their own toolchains into the same format, and `evaluate.py` consumes both indistinguishably — one entry point, identical splits tracked in git, per-fold hyperparameter sweeps selected on validation, and the same test set for every embedding.

```mermaid
flowchart LR
    subgraph producers["Embedding producers (any model)"]
        E["EMBER<br/>extract_embeddings.py"]
        S["scGPT<br/>external extractor"]
        G["Geneformer<br/>external extractor"]
        R["--random-init<br/>negative control"]
    end
    subgraph contract["Frozen-embedding contract"]
        P[("embeddings/*.pkl<br/>group → gene → float32[D]")]
    end
    subgraph protocol["Identical protocol"]
        EV["evaluate.py<br/>(pairs | drug)"]
        SP["Same splits<br/>tasks/*/*_split.json"]
        SW["Per-fold HP sweep<br/>on validation"]
    end
    E --> P
    S --> P
    G --> P
    R --> P
    P --> EV
    SP --> EV
    SW --> EV
    EV --> OUT["results/&lt;cell_line&gt;/&lt;embed_name&gt;_*.csv"]
```

Sources: [README.md](README.md#L139-L154), [evaluate.py](evaluate.py#L1-L12), [extract_embeddings.py](extract_embeddings.py#L131-L135)

> [!TIP]
> The `--random-init` flag in `extract_embeddings.py` is the paper's negative control: it loads a randomly initialized model through the *same* extraction path (`load_checkpoint(..., random_init=args.random_init)`), so the "untrained EMBER" baseline shares the vocabulary, context statistics, and pickle shape of the trained model — isolating pretraining signal from architectural capacity.

## Architectural Axes: How EMBER Differs at the Token Level

EMBER's recipe is a deliberately compact transformer: 6 layers, 128-dim, 4 heads over 1280-gene contexts (1024 randomly sampled nonzero genes + 256 zero-expression genes per cell), trained on 250K CELLxGENE cells with 50% masked-expression MSE plus an InfoNCE PPI link-prediction loss (weight 3) over STRING edges. The token composition is `gene_embedding[gene] + expression_encoder(expr)` — where the expression encoder is a 2-layer MLP over a *continuous scalar*, and masked positions substitute a learned mask token.

Sources: [configs/pretrain/ember_base.yaml](configs/pretrain/ember_base.yaml#L8-L24), [ember/model.py](ember/model.py#L161-L176)

The competitors make different choices on each axis. scGPT (Cui et al., Nature Methods 2024) also encodes continuous expression magnitudes but via a value-embedding pathway and trains generatively (masked gene identification plus expression generation) at ~33M parameters with 512-dim outputs. Geneformer (Theodoris et al., Nature 2023) discards magnitudes entirely — its rank-value encoding represents each cell as genes ordered by expression *rank*, trained with BERT-style masked learning. Neither uses external protein-interaction knowledge as a pretraining objective, which is exactly the dimension EMBER adds. The table below separates what is verifiable in this repo from characteristics reported in the respective papers†:

| Axis | EMBER (this repo) | scGPT† | Geneformer† |
|---|---|---|---|
| Expression input | Continuous scalar → 2-layer MLP encoder (`ExpressionEncoder`) | Continuous value embedding | Rank-value encoding (no magnitude) |
| Token composition | Gene ID embedding + expression MLP | Gene ID + value embedding | Gene rank token |
| Pretraining objective | 50% masked-expression **MSE** (CP10K+log1p targets) | Generative: masked gene ID + expression generation | BERT masked modeling over ranks |
| External knowledge supervision | **InfoNCE on STRING PPI edges**, weight 3.0 | None | None |
| Context construction | 1280 slots: 1024 nonzero (uniform sample, `prioritize_high_expr` optional) + 256 **zero genes** | Top-expressed gene selection | Top-N ranked genes per cell |
| Output dimension | 128 (`embeds[group][gene] -> float32[128]`) | 512 | 512 |
| Scale | 6 layers / 4 heads / 250K cells | ~33M params / ~33M cells | ~30M params / ~30M cells |
| Zero-expression modeling | Explicit 256 zero-gene slots per context | Implicit (dropped genes) | Implicit (absent from ranks) |

Sources: [ember/model.py](ember/model.py#L29-L157), [ember/data.py](ember/data.py#L1-L13), [README.md](README.md#L82-L88)

![EMBER pretraining architecture](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/architecture_pretraining.png?raw=true)

Two design consequences deserve emphasis. First, the **zero-gene slots** mean EMBER's contexts are the same length regardless of sparsity and the model explicitly sees zero-expression states — competitors implicitly handle zeros by exclusion, so a gene's *absence* is never an attended token. Second, the extraction-time contract "every cell is tokenised exactly as in pretraining (no masking)" with averaging over `--n-samples` independent context re-samplings means EMBER embeddings marginalize over context sampling noise, rather than committing to one deterministic top-k context.

Sources: [extract_embeddings.py](extract_embeddings.py#L1-L8), [README.md](README.md#L82-L88), [ember/data.py](ember/data.py#L3-L13)

## The Graph Axis EMBER Adds — and How the Repo Ablates It

EMBER's InfoNCE link-prediction loss operates on STRING edges subset to genes present in each cell's context, scored in a 2-layer-projected, L2-normalized space with 5 sampled negatives per positive and temperature 1/5.0. The repo ships `ember_nograph.yaml`, a controlled ablation: "identical model, data and optimisation, but the PPI graph loss is disabled (no graph projection head, no edge list needed)". Because scGPT and Geneformer lack this loss entirely, the ablation is the correct within-repo instrument for asking "does graph supervision explain EMBER's advantage?" — a question that cross-model comparisons alone cannot answer cleanly.

Sources: [ember/model.py](ember/model.py#L273-L338), [configs/pretrain/ember_nograph.yaml](configs/pretrain/ember_nograph.yaml#L1-L9)

> [!TIP]
> Note the experimental hygiene in the ablation config: `use_graph_loss: false` is paired with `epochs: 250` and `early_stopping_patience: 99999` — the nograph variant runs the *full* schedule rather than stopping early, so the comparison isolates the loss term without confounding by different training durations.

Since the graph pathway lives in a separate projection head (`graph_proj`), disabling it leaves the transformer untouched — the 128-dim contextual embeddings are read off the final LayerNorm either way. This is why a comparison "EMBER-base vs. EMBER-nograph vs. scGPT vs. Geneformer vs. random-init" all flows through the same pickle and the same six benchmarks with one `embed_name` switch:

| Comparison question | Instrument in this repo |
|---|---|
| Does EMBER beat foundation baselines? | `embed_name=ember_base_*` vs. `embed_name=scgpt_pan_cancer_*` / Geneformer pickles |
| Does the PPI loss matter? | `ember_nograph` checkpoint, extracted with the same script |
| Is signal just architecture? | `--random-init` extraction under the same vocabulary and contexts |
| Is the protocol fair across vocabularies? | Imputation flags `source=imputed` (see below) |

Sources: [configs/pretrain/ember_nograph.yaml](configs/pretrain/ember_nograph.yaml#L12-L17), [extract_embeddings.py](extract_embeddings.py#L131-L135), [ember/model.py](ember/model.py#L200-L259)

## Contextual vs. Context-Free: How the Three Models Map onto the Pickle Contract

EMBER embeddings are inherently **contextual**: each benchmark's reference pickle is "built by running the model over that line's *own control cells*", producing a nested `embeds[cell_line][gene_symbol]` structure. The eval code detects the shape automatically — `is_nested_embeds` returns true when the first value is a dict, and then every row is indexed by its own cell line's sub-dict. A **flat** `{gene_symbol: vector}` pickle is equally accepted, which is precisely the shape of a context-free embedding (e.g., Geneformer vectors averaged over cells with no conditioning, or any static gene2vec-style model) — every cell line then shares the same vector per gene.

Sources: [ember/eval/pairs.py](ember/eval/pairs.py#L6-L10), [ember/eval/pairs.py](ember/eval/pairs.py#L41-L45), [tasks/lincs-unseen-drugs/README.md](tasks/lincs-unseen-drugs/README.md#L55-L60)

This matters for the comparison because scGPT and Geneformer *can* be run either way: extracting on pooled cells yields a flat pickle, while extracting per cell line (as the released baselines do) yields a nested one. The protocol handles vocabulary mismatches — inevitable when 22,172 protein-coding genes in EMBER's pretraining vocabulary differ from competitors' gene sets — through an explicit fairness policy rather than silent failure. In gene-pair tasks, test pairs with a gene missing from an embedding are *kept* and scored at the training base rate, flagged `source=imputed` in the predictions; in drug tasks, missing test cells get the per-gene train-mean log2FC, and "a drug is dropped when more than half of its targets have no embedding."

Sources: [data/README.md](data/README.md#L11), [README.md](README.md#L151-L154), [ember/eval/drug_lfc.py](ember/eval/drug_lfc.py#L20-L29), [ember/eval/pairs.py](ember/eval/pairs.py#L57-L71)

One behavioral distinction documented in the README affects how EMBER embeddings *feel* compared to competitors': because a single 128-dim vector must encode gene identity, function and everything else, the cosine similarity of the same gene's embedding across different cell types is typically high (0.92–0.98). When comparing against scGPT/Geneformer embeddings, context effects live in the residual differences around that high identity floor rather than in large cross-condition displacements — a known property of the contextual design, not an artifact of extraction.

Sources: [README.md](README.md#L162-L164)

## Reproducing the Paper's Baselines

Everything needed to rebuild the comparison table is three commands deep: download the released embeddings (Ember and baselines), run any of the six benchmarks against any of them by name, or synthesize your own pickle — from a randomly initialized EMBER, your own model, or a context-free flat dict. The out-of-vocabulary drop happens before tokenization ("Genes absent from the model vocabulary are dropped before tokenisation and never embedded"), and a housekeeping-gene alignment check refuses matrices with scrambled gene labels, so a botched scGPT-to-symbol mapping fails loudly instead of producing silently misaligned numbers.

Sources: [README.md](README.md#L96-L99), [extract_embeddings.py](extract_embeddings.py#L101-L107)

| Goal | Command | What it produces |
|---|---|---|
| Fetch paper baselines | `./scripts/download_data.sh embeddings` | `embeddings/{ember,baselines}/*.pkl`, incl. `scgpt_pan_cancer_lincs` |
| Evaluate a baseline | `python evaluate.py --config-name lincs_unseen_drugs cell_line=a549 embed_name=scgpt_pan_cancer_lincs` | `tasks/.../results/a549/scgpt_pan_cancer_lincs_*.csv` |
| Negative control | `python extract_embeddings.py --checkpoint ... --random-init --h5ad ... --out embeddings/random_init.pkl` | Random-init pickle in identical format |
| Your own model | Write `embeds[group][gene] -> float32[D]` (or flat `{gene: vector}`) | Evaluated under the identical protocol |
| Full sweep | `scripts/run_lincs_unseen_drugs.sh <embed_name>` | All 4 cell lines, resumable |

Sources: [README.md](README.md#L96-L110), [README.md](README.md#L118-L126), [extract_embeddings.py](extract_embeddings.py#L131-L135)

Because splits live in git (`tasks/*/*_split.json`, `genes_eval.txt`, `drug_lookup.csv`) and the headline metrics are explicitly delta-based (e.g., `per_drug_pearson_delta` measures drug-specific signal above the per-gene train-mean floor), every row of the paper's comparison is recomputable without any access to the original training runs.

Sources: [README.md](README.md#L110-L117), [tasks/lincs-unseen-drugs/README.md](tasks/lincs-unseen-drugs/README.md#L60-L67)

## Where to Go Next

The pickle contract that makes this comparison possible is specified in detail in [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models); the split semantics being held constant across models are dissected in [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits); the architectural summary of EMBER itself is in [Architecture Overview](5-architecture-overview), and the graph loss that defines EMBER's distinctive axis is derived step by step in [InfoNCE Link Prediction on PPI Graph](8-infonce-link-prediction-on-ppi-graph). For the correctness guarantees on the input side of extraction — the alignment check that keeps cross-model comparisons honest — see [Alignment Checks and Data Validation](17-alignment-checks-and-data-validation).

† scGPT and Geneformer characteristics are summarized from their respective papers (Cui et al., *Nature Methods* 2024; Theodoris et al., *Nature* 2023); those models are not implemented in this repository — all EMBER-side claims above are anchored to code references.