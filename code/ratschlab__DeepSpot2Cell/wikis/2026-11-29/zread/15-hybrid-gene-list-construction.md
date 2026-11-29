

This page explains how DeepSpot2Cell builds its **hybrid gene list** — a single, fixed vocabulary of genes (5,000 by default) that unifies the whole-transcriptome Visium training corpus with the small, targeted Xenium panels used for cell-level evaluation. The mechanism lives in a standalone script, `deepspot2cell/generate_hybrid_gene_list.py`, whose two output files (an ordered gene JSON and a statistics CSV) become load-bearing artifacts for preprocessing, training, and evaluation. We walk through the selection algorithm step by step, the gene-name harmonization it depends on, the exact file contracts it produces, and how each downstream consumer consumes them.

Sources: [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L23-L31), [training.example.yaml](configs/training.example.yaml#L34-L37)

## Why a "Hybrid" Gene List Is Needed

DeepSpot2Cell trains on Visium samples, which profile the whole transcriptome at spot resolution but carry no per-cell ground truth; it evaluates on Xenium samples, which provide cell-level ground truth but only measure a small targeted panel (hundreds of genes). A model cannot be trained and evaluated over two different gene universes, so the pipeline needs one shared vocabulary that (a) contains every gene needed to score Xenium predictions, and (b) still provides enough informative Visium genes to give the model rich training signal. The hybrid list solves this by *prioritizing Xenium panel genes that survive a Visium-presence gate*, then *backfilling the remainder with consensus Visium highly-variable genes (HVGs)* until the target size is reached.

```mermaid
flowchart LR
    V["Visium training corpus<br/>(whole transcriptome, spot-level)"] -- "HVG voting across samples" --> H["Hybrid gene list<br/>(default 5,000 genes)"]
    X["Xenium test panels<br/>(targeted, cell-level GT)"] -- "union + sparsity gates" --> H
    H --> P["Preprocessing:<br/>master gene order for H5 files"]
    H --> T["Training:<br/>model output vocabulary"]
    H --> E["Xenium evaluation:<br/>cell_gene_indices slicing"]
```

The training configuration makes this contract explicit: `ordered_genes_file` is documented as "the hybrid gene list JSON produced by generate_hybrid_gene_list.py," required by `evaluation_xenium.py` and recorded in the config purely for reproducibility. The scale of this vocabulary is visible in the evaluation code, whose comments refer to the trained model's output space as the "full 18422-gene space" — that is, the hybrid list of the published run.

Sources: [training.example.yaml](configs/training.example.yaml#L42-L71), [evaluation_xenium.py](scripts/evaluation_xenium.py#L401-L402), [evaluation_xenium.py](scripts/evaluation_xenium.py#L464-L465)

## Pipeline Architecture: Five Selection Steps

The script reads a training-style config to locate the data folder, the Visium `train` split IDs, the Xenium `test` split IDs, and the transcript quality threshold. It then executes a five-step funnel: harvest Xenium panel genes per test sample, scan Visium training samples for presence and HVG votes, gate Xenium genes on Visium presence, backfill with Visium-only HVGs, and serialize the result.

```mermaid
flowchart TD
    CFG["Training config YAML<br/>(split.train.ids, split.test.ids, qv_thr)"] --> S1
    subgraph S1["Step 1: Xenium panel harvest"]
        X1["HEST transcripts<br/>(load_transcripts=True)"] --> X2["QV filter +<br/>cell-assigned only +<br/>artifact probe removal"] --> X3["Per-sample gate:<br/>gene in >= 100 cells"] --> X4["Union across samples<br/>(optional cross-sample gate)"]
    end
    subgraph S2["Step 2: Visium HVG voting"]
        V1["HEST spot adata<br/>(load_transcripts=False)"] --> V2["filter_genes(min_cells=10)"] --> V3["seurat_v3 HVG,<br/>n_top_genes=3000"] --> V4["Accumulate hvg_votes<br/>and presence_count"]
    end
    S1 --> M["gene_df:<br/>hvg_votes, presence_count,<br/>visium_fraction, in_xenium"]
    S2 --> M
    M --> S3["Step 3: keep Xenium genes with<br/>visium_fraction >= 0.50"]
    M --> S4["Step 4: backfill top-voted Visium HVGs<br/>present in >= 40% of samples"]
    S3 --> OUT["hybrid_genes_{organ}_{N}.json<br/>+ hybrid_genes_{organ}_{N}_stats.csv"]
    S4 --> OUT
```

Sources: [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L33-L44), [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L209-L218)

## Step-by-Step Selection Logic

### Step 1 — Harvest Xenium panel genes from test samples

For each ID in the `test` split (used only when its `type` is `"xenium"`), the script streams HEST objects with `load_transcripts=True` and applies three filters to the transcript table: transcripts must exceed the QV threshold (`processing.qv_thr`, default 20), must be cell-assigned (`cell_id` is neither `UNASSIGNED`, `-1`, nor null), and their cleaned gene names must not match an artifact probe pattern. Then it computes, per gene, the number of *distinct cells* expressing at least one transcript, and keeps only genes expressed in at least `min_xenium_cells_per_gene` cells (default 100) — a per-sample sparsity gate. Passing sets are unioned across samples, so a gene passing in any single sample enters the pool; an optional cross-sample filter (`min_xenium_samples_per_gene > 1`) narrows the union to genes passing in at least that many samples, and pairwise panel overlaps are logged for transparency. If no Xenium test samples are configured, the script warns and proceeds with Visium-only HVG selection; if there are no training samples at all, it raises a `ValueError`.

Sources: [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L39-L51), [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L55-L93), [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L103-L117), [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L128-L129)

### Step 2 — Vote on HVGs across Visium training samples

Each Visium training sample is scanned with `load_transcripts=False`, its gene names standardized, and genes seen in fewer than 10 cells dropped via `sc.pp.filter_genes`. Two counters accumulate across samples: `gene_presence_count` (in how many samples the gene survived the min-cells filter) and `gene_hvg_votes` (in how many samples scanpy's `highly_variable_genes` with `n_top_genes=3000`, `flavor='seurat_v3'`, `span=0.3` flagged it). Samples are processed and released one at a time (`del` + `gc.collect()`), keeping memory bounded. The counters are assembled into a single `gene_df` indexed by gene, with derived columns `visium_fraction` (presence ratio) and `in_xenium` (membership in the Step 1 union). Because this frame is built via `pd.concat` of series, its index is the lexicographically sorted union of all gene names — a detail that matters for the output ordering later.

Sources: [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L122-L152), [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L154-L161)

### Step 3 — Gate Xenium genes on Visium presence

A Xenium panel gene only earns a slot in the final list if it is also observable in the Visium training data: it must appear in at least `vis_presence_thresh` (default 50%) of training samples (`visium_fraction >= 0.50`). The script logs how many Xenium genes were dropped because they are absent from all Visium samples versus merely below the threshold, and it records `gene_sample_membership` — which Xenium samples contain each selected gene — for later reporting.

Sources: [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L163-L187)

### Step 4 — Backfill with Visium-only HVGs

The remaining `target_count - n_xen_selected` slots are filled with genes *not* already selected, filtered by a non-sparsity floor (`visium_fraction >= 1.0 - vis_sparsity_thresh`, i.e. present in ≥ 40% of samples with defaults), ranked by descending `hvg_votes` and then `presence_count`. This ensures the filler tail is a consensus of robust, repeatedly-voted HVGs rather than sample-specific idiosyncrasies. If the gated Xenium genes already meet the target, no fillers are added.

Sources: [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L189-L207)

### Step 5 — Serialize the list and its audit trail

The final list is `selected_xenium_genes + selected_visium_genes` — meaning **all Xenium-sourced genes occupy the prefix** of the file, in the (alphabetical) index order of `gene_df`, followed by fillers in vote rank. Two files are written into `data_folder`: the JSON gene list `hybrid_genes_{organ}_{final_count}.json`, and a stats CSV `hybrid_genes_{organ}_{final_count}_stats.csv` with one row per selected gene (`hvg_votes`, `presence_count`, `visium_fraction`, `in_xenium`, `source` ∈ {`xenium`, `visium_filler`}, `n_xenium_samples`, `xenium_samples`). The script closes by printing per-sample Xenium coverage — how many of each sample's panel genes made the cut.

Sources: [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L209-L241), [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L243-L249)

### Tunable parameters at a glance

| Parameter | CLI flag | Default | Effect |
|---|---|---|---|
| `target_count` | `--n_genes` | 5000 | Total genes in the output list |
| `organ` | `--organ` | required | Filename namespace, e.g. `bowel` |
| `vis_presence_thresh` | — | 0.50 | Min fraction of Visium train samples for a Xenium gene to be kept |
| `vis_sparsity_thresh` | — | 0.60 | Filler HVGs must appear in ≥ `1 − thresh` of samples |
| `min_xenium_cells_per_gene` | `--min_xenium_cells_per_gene` | 100 | Per-sample Xenium sparsity gate (distinct cells) |
| `min_xenium_samples_per_gene` | `--min_xenium_samples_per_gene` | 1 | Cross-sample gate; 1 disables it |
| `qv_thr` | via `processing.qv_thr` in config | 20 | Xenium transcript quality-value cutoff |

A typical invocation writes both artifacts directly into the configured `data_folder`:

```bash
python deepspot2cell/generate_hybrid_gene_list.py \
    --config configs/training.example.yaml \
    --organ bowel \
    --n_genes 5000
```

Sources: [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L252-L267), [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L216-L218)

> [!TIP]
> The QV threshold is read from `cfg["processing"]["qv_thr"]` and silently falls back to 20 when the key is absent — note that `training.example.yaml` documents `qv_thr` under the `data:` block instead, so an explicit `processing.qv_thr` entry is the reliable way to change this behavior.

## Gene-Name Harmonization: The Prerequisite for Correct Set Intersections

The entire construction hinges on Xenium `feature_name` strings and Visium gene symbols resolving to *identical* identifiers, otherwise the presence gate and the `in_xenium` column silently under-count. Three helpers from `deepspot2cell/utils/utils.py` enforce this. `clean_gene_string` strips bytes-literal artifacts (`b'...'`), uppercases, and removes `GRCH38-` style prefixes. `is_artifact` rejects probes that are technical calibrations or biological noise rather than real readouts. `standardize_gene_names` is applied to every Visium AnnData, preferring `SYMBOL`/`gene_name` columns and de-duplicating varnames, so both platforms flow through the same cleaning pipeline before any set comparison.

| Filter category | Prefixes rejected |
|---|---|
| Technical probes | `BLANK`, `NEGCONTROL`, `UNASSIGNED`, `DEPRECATED`, `ANTISENSE` |
| Biological noise | `MT-`, `MTRNR` |
| Ribosomal | `RPS`, `RPL` |

Sources: [utils.py](deepspot2cell/utils/utils.py#L22-L41), [utils.py](deepspot2cell/utils/utils.py#L43-L56), [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L66-L68), [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L136-L137)

## Output Contracts and Their Downstream Consumers

The JSON and stats CSV form an inseparable pair: the JSON defines the ordered gene axis, while the CSV carries the per-gene provenance needed to slice it back apart.

| File | Content | Key fields / properties |
|---|---|---|
| `hybrid_genes_{organ}_{N}.json` | Ordered gene names; Xenium genes first (alphabetical), then Visium fillers (by vote rank) | Fixed size N; determines gene axis order downstream |
| `hybrid_genes_{organ}_{N}_stats.csv` | One row per selected gene | `hvg_votes`, `presence_count`, `visium_fraction`, `in_xenium`, `source`, `n_xenium_samples`, `xenium_samples` |

The pairing is enforced by `load_xenium_gene_indices(data_cfg)`, which reads `data.ordered_genes_file` from the config, derives the stats path by replacing `.json` with `_stats.csv`, and hard-fails with `FileNotFoundError` if either file is missing. It returns a `LongTensor` of positional indices (into the JSON list) plus names, restricted to rows where `in_xenium == True` — i.e., the Xenium-panel subset of the hybrid vocabulary.

Sources: [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L220-L236), [utils.py](deepspot2cell/utils/utils.py#L128-L149)

> [!TIP]
> The JSON's ordering is load-bearing: downstream index computations assume the list is never re-sorted. Because Xenium genes are written as the prefix, the Xenium panel is always a contiguous leading block that `load_xenium_gene_indices` can recover from the stats CSV's `in_xenium` column.

## Integration Map: One File, Three Consumers

The hybrid gene list is the pivot around which the data pipeline, the model's output space, and the evaluation protocol align. During **Visium preprocessing**, `load_master_gene_list` in `dataset_creation_visium.py` reads `data.ordered_genes_file` and returns the canonical gene order plus a gene→index map, warning when a sample's overlap with the master list drops below 50% — this is how H5 expression files get written on the hybrid gene axis, which in turn fixes the trained model's output dimension. During **Xenium evaluation**, `evaluation_xenium.py` calls `load_xenium_gene_indices` first, passes the indices to `DS2CDataset` as `cell_gene_indices` so ground-truth cell expressions load only panel-sized vectors instead of the full gene space, and finally slices model predictions — which span the full hybrid vocabulary — down to `preds[:, xenium_gene_indices]` before scoring.

```mermaid
flowchart TD
    G["generate_hybrid_gene_list.py"] -- "JSON + stats CSV" --> FS["data_folder/"]
    FS -- "data.ordered_genes_file" --> CV["load_master_gene_list()<br/>dataset_creation_visium.py"]
    CV -- "canonical gene order" --> H5["expressions{variant}/*.h5<br/>(fixed gene axis)"]
    H5 -- "training targets" --> TR["train.py /<br/>model output vocabulary"]
    FS -- "load_xenium_gene_indices()" --> EV["evaluation_xenium.py"]
    H5 -- "DS2CDataset(cell_gene_indices=...)" --> EV
    EV -- "preds[:, xenium_gene_indices]" --> MT["Xenium panel metrics"]
```

Note the deliberate asymmetry: `train.py` never reads the JSON directly — it inherits the gene axis through the preprocessed H5 files — which is exactly why the config comment instructs you to record `ordered_genes_file` in the training config for reproducibility even though it is "not read by train.py."

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L102-L133), [evaluation_xenium.py](scripts/evaluation_xenium.py#L396-L418), [evaluation_xenium.py](scripts/evaluation_xenium.py#L462-L467), [training.example.yaml](configs/training.example.yaml#L34-L37), [train.py](scripts/train.py#L74-L99)

## Design Rationale and Trade-offs

The construction embeds several deliberate decisions that shape both model quality and evaluation fairness:

| Decision | Benefit | Trade-off |
|---|---|---|
| Union (not intersection) of Xenium panels | No evaluation-relevant gene is lost just because one test sample's panel omits it | Genes present in only one sample enter the pool on weaker evidence |
| Visium presence gate (≥ 50% of train samples) | Guarantees every kept Xenium gene is trainable from spot-level supervision | Drops genuinely rare Xenium genes that never clear Visium sparsity |
| Xenium-first ordering in the JSON | Deterministic layout; panel subset trivially recoverable via stats CSV | Filler tail depends on Visium scan variability across runs of the source data |
| Consensus HVG voting for fillers | Robust across samples; avoids sample-specific HVG artifacts | Per-sample HVG budget (3000, `seurat_v3`) is hardcoded rather than configurable |
| Pairing list JSON with stats CSV | Full provenance (`source`, per-sample membership) for audits and subsetting | Consumers must keep both files in sync — indices are only valid against the paired JSON |

Sources: [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L44-L117), [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L95-L101), [generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L142-L146)

## Where to Go Next

To see where the gene list sits relative to the rest of the data pipeline, continue with [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) (how the master gene order is applied while writing H5 files) and [Tile Quality Control Filters](14-tile-quality-control-filters) (the image-side counterpart of the transcript-side filters used here). For how `DS2CDataset` consumes `cell_gene_indices` during loading, read [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context); for how the sliced predictions are scored, see [Benchmark Evaluation Protocols](19-benchmark-evaluation-protocols); and for the full config schema including `ordered_genes_file`, consult [Configuration Reference](20-configuration-reference).