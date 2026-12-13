

This page walks you through turning a trained EMBER checkpoint into a file of **contextual gene embeddings** — the central artifact that all six benchmark evaluations consume. You give the extraction script two things: a model checkpoint and an h5ad file of *control cells* (cells without perturbations). You get back a pickle in which every gene of interest is represented by one vector per cell line or cell type. No training happens here — it is a single forward pass over your data, repeated a few times for robustness.

Sources: [extract_embeddings.py](/extract_embeddings.py#L1-L25), [README.md](/README.md#L82-L89)

![EMBER overview](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/overview.png?raw=true)

## Why "Contextual"? What This Step Produces

EMBER is a *gene-centric* foundation model: instead of embedding cells, it embeds genes, and each gene's representation depends on the other genes expressed in the surrounding cell. Technically, the embedding of a gene is the output of the transformer's final LayerNorm at that gene's position — so the same gene gets a different vector in a K562 cell than in a Jurkat cell. That is what "contextual" means, and it is why the extraction script needs real cells as input rather than just a gene list.

Because a single cell only expresses a few thousand genes and the model sees a fixed-size context per cell, the script does not embed genes cell-by-cell. Instead it runs **all** control cells of a group (e.g., every K562 control cell), collects each gene's output vector every time it appears in a context, and averages. The result is one vector per (group, gene) pair:

```
embeds[group][gene_symbol] -> np.float32[embed_dim]     # embed_dim is typically 128
```

Sources: [ember/model.py](/ember/model.py#L117-L129), [README.md](/README.md#L5), [extract_embeddings.py](/extract_embeddings.py#L10-L11)

## Prerequisites: Checkpoint and Control Cells

Before extracting, you need two artifacts from the EMBER data release on the Hugging Face Hub. The download script fetches them by component:

```bash
./scripts/download_data.sh checkpoint controls
```

Extraction runs fine on CPU — a GPU is only required for pretraining. The released checkpoint `checkpoints/ember_base/ember_base.pt` ships with a `config.yaml` beside it, which the loader uses to recover the exact preprocessing settings the model was trained with.

| Component | Downloaded contents | Needed for |
|---|---|---|
| `checkpoint` | `checkpoints/ember_base/ember_base.pt` + `config.yaml` | extraction |
| `controls` | `data/controls/*.h5ad` — control cells for each benchmark's cell lines | extraction |
| `embeddings` | precomputed paper embeddings (`gene_embeddings/{ember,baselines}/*.pkl`) | skip extraction entirely |

Note the last row: if you only want to reproduce the paper's evaluations, you can download the ready-made embeddings and skip this page's workflow altogether.

Sources: [README.md](/README.md#L42-L63), [ember/checkpoint.py](/ember/checkpoint.py#L96-L109)

## The Extraction Pipeline at a Glance

The whole workflow is orchestrated by one script, `extract_embeddings.py`, which lives at the repository root. The diagram below shows the complete journey from command line to output pickle — each box corresponds to a function you can find in the source.

```mermaid
flowchart TD
    A["CLI: python extract_embeddings.py ..."] --> B["Load checkpoint<br/>model + gene vocabulary + training data config"]
    B --> C["Read h5ad control cells<br/>filter cells, resolve gene symbols"]
    C --> D{"Gene alignment<br/>check passes?"}
    D -- "fail" --> E["Abort:<br/>gene axis looks scrambled"]
    D -- "pass / skipped" --> F["Assign each cell to a group<br/>--group-col or --group-const"]
    F --> G["Drop out-of-vocabulary genes"]
    G --> H["Tokenize each cell into a context<br/>CP10K + log1p, no masking"]
    H --> I["Forward pass<br/>eval mode, no gradients"]
    I --> J["Accumulate per-(group, gene) sums"]
    J --> K{"More samples?<br/>--n-samples loop"}
    K -- "yes (re-tokenize with new seed)" --> H
    K -- "no" --> L["Average sums / counts<br/>cast to float32"]
    L --> M["Save pickle<br/>embeds[group][gene] -> vector"]
```

Two details worth noticing before you run anything: the model is loaded together with the *data configuration it was trained under*, and the PPI graph plays no role during extraction. Both are explained in the sections below.

Sources: [extract_embeddings.py](/extract_embeddings.py#L113-L183), [README.md](/README.md#L7-L17)

## Running Your First Extraction

The minimal command from the repository README extracts embeddings for the Tahoe benchmark's cell lines. Each value in the `cell_line` column of `obs` becomes a group, and `--n-samples 2` averages each gene over two independent context samplings:

```bash
python extract_embeddings.py \
    --checkpoint checkpoints/ember_base/ember_base.pt \
    --h5ad data/controls/tahoe_controls.h5ad --group-col cell_line \
    --n-samples 2 --out embeddings/ember_base_tahoe.pkl
```

When you run it, the script prints its progress at each stage: the vocabulary size and the training-time tokenization settings it recovered from the checkpoint, the cell × gene dimensions of each input file, how many cells fall into each group, and finally how many genes ended up in each group of the output pickle. The last line tells you the embedding dimension and reminds you of the access pattern — `embeds[group][gene]`.

To verify the output, load it in Python:

```python
import pickle
with open("embeddings/ember_base_tahoe.pkl", "rb") as f:
    embeds = pickle.load(f)

vec = embeds["A549"]["GAPDH"]          # np.float32 array, shape (128,)
```

The script's own docstring contains a second example worth knowing: passing several `--h5ad` files with a matching list of `--group-const` labels merges multiple cell lines into a *single* pickle in one run.

Sources: [README.md](/README.md#L84-L103), [extract_embeddings.py](/extract_embeddings.py#L13-L25), [extract_embeddings.py](/extract_embeddings.py#L179-L183)

## Complete CLI Reference

Every flag is defined in the script's `argparse` block. The full set:

| Flag | Default | Purpose |
|---|---|---|
| `--checkpoint` | *(required)* | Path to a `checkpoint_epoch_N.pt` file |
| `--h5ad` | *(required, 1+)* | Control-cell h5ad file(s); `.X` must hold **raw counts** |
| `--group-col` | — | `obs` column whose values become the embedding groups |
| `--group-const` | — | One constant group label per `--h5ad` file (mutually exclusive with `--group-col`) |
| `--gene-col` | `var_names` | `var` column holding gene symbols |
| `--filter-col` / `--filter-value` | none | Keep only cells where `obs[filter_col] == filter_value` |
| `--n-samples` | 1 | Independent context samplings per cell, averaged together |
| `--batch-size` | 64 | Cells per forward-pass batch |
| `--device` | `cuda` if available | Falls back to CPU automatically |
| `--random-init` | off | Use a randomly initialised model — a baseline for comparisons |
| `--skip-alignment-check` | off | Bypass the housekeeping-gene sanity check |
| `--out` | *(required)* | Output pickle path (parent directories are created) |

Two flags deserve a second look from beginners. `--random-init` loads the correct architecture but skips loading trained weights, which is how the paper computes "untrained model" baselines. And the run is **deterministic**: global seeds are fixed at 42, and each context sampling uses seed `42 + sample_idx`, so re-running the same command reproduces the same pickle.

Sources: [extract_embeddings.py](/extract_embeddings.py#L114-L138), [ember/checkpoint.py](/ember/checkpoint.py#L92-L94), [ember/data.py](/ember/data.py#L96)

## Grouping Strategies: `--group-col` vs `--group-const`

The group label is the *outer key* of the output pickle, and the evaluation tasks expect specific keys (covered in the output-format section below). The two options cover the two ways control-cell files are organized in practice:

| | `--group-col` | `--group-const` |
|---|---|---|
| Group source | Values of an `obs` column | A literal label you type |
| Cells per file | Many groups in one file | All cells of a file share one group |
| Files per run | One file is typical | One label **per file**, lists must match in length |
| Typical input | A pooled h5ad with many cell lines (`obs['cell_line']`, `obs['ach']`) | Separate per-cell-line h5ad files |
| Example | `--group-col ach` on `lincs_cellline_controls.h5ad` | `--group-const K562 Jurkat HepG2 RPE1` across four files |

The `--gene-col` flag interacts with both: some released control files index genes by Ensembl ID with symbols in `var['gene_name']`, in which case you must pass `--gene-col gene_name` or the vocabulary lookup will fail. If your file also mixes cell types and you only want one, `--filter-col/--filter-value` subsets cells before anything runs — the intended use is isolating, say, non-targeting control guides.

Sources: [extract_embeddings.py](/extract_embeddings.py#L117-L135), [extract_embeddings.py](/extract_embeddings.py#L146-L165), [scripts/run_extract_all.sh](/scripts/run_extract_all.sh#L14-L20)

## Inside the Forward Pass: Tokenization Without Masking

This is the heart of the script, and it reuses the very same `SCDataset` that pretraining uses — with three deliberate differences. The diagram shows the per-cell data flow:

```mermaid
flowchart LR
    subgraph Cell["one control cell (raw counts)"]
        X[".X row"]
    end
    X --> N["Normalise<br/>CP10K + log1p"]
    N --> T["Context sampling<br/>context_length - zero_genes slots:<br/>random nonzero genes<br/>zero_genes slots:<br/>random zero genes"]
    T --> M["Forward pass<br/>gene embedding + expression encoder<br/>through transformer blocks"]
    M --> E["Per-gene outputs<br/>(context_length, embed_dim)"]
    E --> A["Accumulate into<br/>sums[group][gene], counts[group][gene]"]
```

The three differences from pretraining are: **no masking** (`mask_ratio=0.0`, and the script passes an empty `mask_positions` tensor to the model, so every token keeps its true expression), **no PPI graph** (`graph_df=None` — the graph is only needed to compute the training loss, not to produce embeddings), and **no labels** — outputs are read straight from the `embeddings` key of the model's return dict. Everything else matches training exactly: the number of nonzero/zero-gene slots, the sampling strategy, and the CP10K + log1p normalization.

The `--n-samples` loop re-tokenizes every cell `n_samples` times with different random seeds. Because nonzero-gene selection is random by default, a gene may land in a context in sample 1 but not sample 2; averaging over samples gives each gene more chances to be seen in varied neighborhoods. At the end, sums are divided by counts and cast to `float32`.

> [!TIP]
> Notice that `extract()` passes the checkpoint's recovered `data_cfg` — not the CLI — to `SCDataset`. This is intentional and load-bearing: `load_checkpoint` pulls `data_config` from the checkpoint itself (or `config.yaml` beside it), guaranteeing that extraction tokenizes cells with *exactly* the `context_length`, `zero_genes`, and normalization the model saw during pretraining. There is deliberately no CLI flag to override these.

Sources: [ember/data.py](/ember/data.py#L1-L16), [ember/data.py](/ember/data.py#L115-L157), [extract_embeddings.py](/extract_embeddings.py#L43-L65), [extract_embeddings.py](/ember/../extract_embeddings.py#L86-L102), [ember/model.py](/ember/model.py#L215-L218)

## Safety Net: The Gene Alignment Check

The most dangerous silent failure in single-cell pipelines is a **misaligned gene axis**: if an h5ad's `var_names` drifted out of step with the columns of `.X` (e.g., after a malformed export), every expression value gets attached to the wrong gene symbol, and the resulting embeddings look plausible but are meaningless. `extract_embeddings.py` defends against this by running `check_gene_alignment` on every input file before contextualizing.

The check exploits a biological regularity: in essentially every human single cell, the highest-expressed genes are mitochondrial (`MT-*`), ribosomal (`RPL/RPS`) and housekeeping genes (`ACTB`, `GAPDH`, and friends). It runs two independent tests on a subsample of cells — whether at least half of the present housekeeping/mito genes rank in the top 5% by mean expression, and whether at least 5 of the top-20 expressed genes are housekeeping-like — and raises a loud `AssertionError` if either fails.

```bash
# The check also runs standalone on any h5ad:
python -m ember.alignment data/controls/tahoe_controls.h5ad
```

Pass `--skip-alignment-check` if you are certain your matrix is aligned (for example, on synthetic data without human housekeeping expression), but treat a real failure as a data bug to fix, not a warning to suppress.

Sources: [ember/alignment.py](/ember/alignment.py#L1-L19), [ember/alignment.py](/ember/alignment.py#L25-L85), [extract_embeddings.py](/extract_embeddings.py#L157-L158)

## The Output: Pickle Contract for Downstream Evaluation

The output file is a pickled nested dictionary: `{group: {gene_symbol: np.float32 vector}}`. It is the *input contract* for `evaluate.py` — every benchmark config loads a pickle of this shape and indexes it by a group key it expects. Matching the expected keys is your responsibility at extraction time:

| Output pickle | Consumed by | Expected group keys |
|---|---|---|
| `*_pert_response.pkl` | pert-response tasks (`evaluator: pairs`) | `K562`, `Jurkat`, `HepG2`, `RPE1` |
| `*_genetic_interaction.pkl` | genetic-interaction (`pairs`) | `HAP1` |
| `*_lincs.pkl` | lincs-unseen-drugs (`drug`) | DepMap IDs (`ACH-…`) |
| `*_tahoe.pkl` | tahoe-unseen-drugs (`drug`) | Cellosaurus IDs (`CVCL_…`) |

Two more contract details matter for beginners. First, genes absent from the model vocabulary are dropped *before* tokenization and never embedded — the script prints exactly how many were dropped, so a large number usually means a gene-symbol identifier mismatch (check `--gene-col`). Second, evaluation tolerates missing genes: gene-pair tasks score test pairs with unknown genes at the training base rate, and drug tasks fall back to per-gene mean log2FC — but more coverage always means better evaluation.

> [!TIP]
> One interpretive quirk to expect: because a gene embedding must encode identity, function, and context in one vector, the same gene's embeddings across different cell types have high cosine similarity (typically 0.92–0.98). This is expected EMBER behavior, not a bug — the contextual differences live in the remaining variance.

Sources: [extract_embeddings.py](/extract_embeddings.py#L10-L11), [extract_embeddings.py](/extract_embeddings.py#L170-L183), [README.md](/README.md#L118-L126), [README.md](/README.md#L146-L154), [README.md](/README.md#L162-L165)

## Extracting All Benchmark Embeddings in One Go

`scripts/run_extract_all.sh` wraps the four extractions the benchmarks need into one driver. It takes an optional checkpoint path (defaulting to the released model) and derives output names from the checkpoint stem, so `ember_base.pt` produces `embeddings/ember_base_<task>.pkl`:

```bash
./scripts/run_extract_all.sh                                    # released checkpoint
./scripts/run_extract_all.sh checkpoints/my_run/checkpoint_epoch_9.pt
```

| Produced pickle | Task family | Input h5ad(s) | Grouping | `--n-samples` |
|---|---|---|---|---|
| `*_pert_response.pkl` | pert-response-× | `K562/Jurkat/HepG2/RPE1_controls.h5ad` (4 files) | `--group-const`, `--gene-col gene_name` | 1 |
| `*_genetic_interaction.pkl` | genetic-interaction | `hap1_controls.h5ad` | `--group-const HAP1` | 1 |
| `*_lincs.pkl` | lincs-unseen-drugs | `lincs_cellline_controls.h5ad` | `--group-col ach` | 4 |
| `*_tahoe.pkl` | tahoe-unseen-drugs | `tahoe_controls.h5ad` | `--group-col cell_line` | 2 |

Reading this script is also the best way to learn correct flag combinations by example — note how the pert-response files need `--gene-col gene_name` (Ensembl-ID `var_names`) while the HAP1 and Tahoe files use symbols directly.

Sources: [scripts/run_extract_all.sh](/scripts/run_extract_all.sh#L1-L37)

## Troubleshooting

| Symptom | Likely cause | Fix |
|---|---|---|
| `AssertionError: GENE MISALIGNMENT DETECTED` | `var_names` out of sync with `.X` columns | Re-export the h5ad with aligned `var_names`; do not blindly `--skip-alignment-check` |
| Large "dropping N out-of-vocabulary genes" count | Gene identifiers don't match the model vocabulary (e.g., Ensembl IDs) | Pass `--gene-col` with the symbol column |
| `--group-const needs exactly one label per --h5ad file` | Label/file count mismatch | Make the lists equal length and in the same order |
| `FileNotFoundError: no 'data_config' and no config.yaml` | Checkpoint moved away from its `config.yaml` | Keep `config.yaml` in the same directory as the `.pt` file |
| Evaluation can't find groups in your pickle | Group keys don't match the task's expected keys | Re-extract with the keys from the output-contract table above |
| Same gene looks similar across all cell lines | Expected EMBER behavior (cosine 0.92–0.98 across cell types) | Not a bug — contextual signal is in the residual variance |

Sources: [extract_embeddings.py](/extract_embeddings.py#L132-L135), [ember/checkpoint.py](/ember/checkpoint.py#L104-L108), [ember/alignment.py](/ember/alignment.py#L76-L83), [README.md](/README.md#L162-L165)

## What to Read Next

You now have embeddings on disk. The natural progression through this documentation:

- Curious what happens *inside* the model you just ran? Start with [Architecture Overview](5-architecture-overview), then the detailed mechanics in [Gene Tokenization and Context Construction](6-gene-tokenization-and-context-construction).
- Ready to use the pickles? The evaluation pipeline and expected group keys are detailed in [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits).
- Want to plug in embeddings from *your own* model? The serialization rules are formalized in [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models).
- Wondering why extraction demands raw counts and housekeeping-gene sanity? See [Alignment Checks and Data Validation](17-alignment-checks-and-data-validation).
- If you arrived here from setup, you can trace one step back to [Downloading Data and Checkpoints](3-downloading-data-and-checkpoints).