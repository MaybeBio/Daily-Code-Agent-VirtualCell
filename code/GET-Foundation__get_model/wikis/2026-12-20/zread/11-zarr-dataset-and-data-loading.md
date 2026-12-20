

The data loading layer of GET is the bridge between raw genomic archives on disk and the tensor batches consumed by the transformer. It is built around two design principles: **chunk-oriented genomic sampling** — each training sample is a fixed-length window of consecutive regulatory regions — and **celltype-aware partitioning** — the same Zarr store holds multi-celltype data, and train/val splits are produced by filtering celltypes and chromosomes rather than splitting files. This page walks through the Zarr storage schema, the `RegionMotif` accessor class, the two generations of PyTorch `Dataset` implementations, and the sliding-window sampling logic that ties them together.

## Zarr Storage Schema

The current-generation dataset classes read from Zarr groups created during the [Motif Scanner and PWM Encoding](4-motif-scanner-and-pwm-encoding) preprocessing stage. A single Zarr archive — identified by a path like `data/zarr/hg38.zarr` — contains motif scan results and per-celltype ATAC/expression annotations under a well-defined hierarchy. The `RegionMotif` class opens this store and lazily materialises arrays into memory on construction.

The diagram below shows the conceptual layout of one Zarr group:

```mermaid
graph TD
    Z["zarr_root"] --> D["data<br/>(N_peaks × N_motifs)"]
    Z --> PN["peak_names<br/>(N_peaks,)"]
    Z --> MN["motif_names<br/>(N_motifs,)"]
    Z --> GI3["gene_idx_info_index<br/>(N_genes,)"]
    Z --> GI2["gene_idx_info_name<br/>(N_genes,)"]
    Z --> GI1["gene_idx_info_strand<br/>(N_genes,)"]
    Z --> A["atpm/"]
    A --> A1["celltype_A<br/>(N_peaks,)"]
    A --> A2["celltype_B<br/>(N_peaks,)"]
    Z --> EP["expression_positive/"]
    EP --> EP1["celltype_A<br/>(N_peaks,)"]
    EP --> EP2["celltype_B<br/>(N_peaks,)"]
    Z --> EN["expression_negative/"]
    EN --> EN1["celltype_A<br/>(N_peaks,)"]
    EN --> EN2["celltype_B<br/>(N_peaks,)"]
    Z --> T["tss/"]
    T --> T1["celltype_A<br/>(N_peaks,)"]
    T --> T2["celltype_B<br/>(N_peaks,)"]
```

The top-level arrays — `data`, `peak_names`, `motif_names`, and the `gene_idx_info_*` fields — are shared across all celltypes. Per-celltype data lives in sub-groups keyed by celltype name under `atpm/`, `expression_positive/`, `expression_negative/`, and `tss/`. This design allows a single Zarr file to serve as the complete data source for multi-celltype training without duplicating the motif matrix.

| Array | Shape | Dtype | Description |
|---|---|---|---|
| `data` | (N_peaks, N_motifs) | float | Motif scan hit matrix (binary or count) |
| `peak_names` | (N_peaks,) | str | Peak identifiers in `chr:start-end` format |
| `motif_names` | (N_motifs,) | str | Motif/PWM identifiers |
| `gene_idx_info_index` | (N_genes,) | int | Peak index of each gene's TSS |
| `gene_idx_info_name` | (N_genes,) | str | Gene symbol |
| `gene_idx_info_strand` | (N_genes,) | str | `+` or `-` |
| `atpm/{ct}` | (N_peaks,) | float | ATAC TPM for celltype `ct` |
| `expression_positive/{ct}` | (N_peaks,) | float | Positive-strand expression signal |
| `expression_negative/{ct}` | (N_peaks,) | float | Negative-strand expression signal |
| `tss/{ct}` | (N_peaks,) | float | TSS marker (binary) |

Sources: [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L881-L998), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L1026-L1031)

## RegionMotif: The Zarr Accessor Layer

`RegionMotif` is not itself a `Dataset`; it is a data accessor that wraps a single Zarr group and exposes convenience properties for one celltype. Each `RegionMotif` instance is parameterised by a `RegionMotifConfig` dataclass that specifies the Zarr root, the sub-path, the target celltype, and normalisation options.

```python
@dataclass
class RegionMotifConfig:
    root: str
    data: str               # Zarr sub-path (e.g. "hg38.zarr")
    celltype: str           # Target celltype name
    normalize: bool = True
    motif_scaler: float = 1.0
    leave_out_motifs: Optional[str] = None
    drop_zero_atpm: bool = True
```

On construction, `RegionMotif` performs three operations: (1) opens the Zarr group and loads `data`, `peak_names`, and `motif_names` into NumPy arrays; (2) parses `peak_names` into a coordinate `DataFrame` with columns `Chromosome`, `Start`, `End`; (3) loads the celltype-specific arrays (`atpm`, `expression_positive`, `expression_negative`, `tss`) and builds a `gene_idx_info` DataFrame by joining the global gene index arrays with the non-zero-ATPM peak set. When `drop_zero_atpm=True`, all peaks with zero ATAC TPM are removed from every array and from the peak coordinate DataFrame — this is a critical filtering step that dramatically reduces the effective peak count per celltype.

> [!TIP]
> When `normalize=True`, `RegionMotif.normalized_data` divides each motif column by its maximum value (scaled by `motif_scaler`), then clips to [0, 1]. This is computed lazily and cached in `_normalized_data`. The `normalizing_factor` property exposes the per-motif maximum × scaler, which the model uses at inference time to de-normalise predictions.

The `gene_idx_info` construction handles an important edge case: **multiple genes can share the same TSS peak**. The code builds a `defaultdict(list)` mapping from peak index to all gene ilocs, then iterates over the `atpm_nonzero_idx` to preserve every gene–peak association rather than silently dropping all but the last gene for shared TSS peaks.

Sources: [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L870-L998), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L936-L957)

## Dataset Class Hierarchy

GET provides two generations of PyTorch `Dataset` implementations. The V1 classes (`RegionDataset`, `InferenceRegionDataset`) read from NPZ/NPY file collections and are retained for backward compatibility. The V2 classes (`RegionMotifDataset`, `InferenceRegionMotifDataset`) read from Zarr stores and are the recommended entry points for new work.

```mermaid
classDiagram
    class Dataset {
        <<PyTorch>>
    }
    class RegionDataset {
        +peaks: List~coo_matrix~
        +targets: List~coo_matrix~
        +tssidxs: ndarray
        +__getitem__(index) dict
        +_make_dataset(...) Tuple
        +_cell_splitter(...) Tuple
        +_generate_paths(...) dict
    }
    class InferenceRegionDataset {
        +gene_names: list
        +strands: list
        +tss_peaks: list
        +chromosome: list
        +peak_coord: list
        +_make_dataset(...) Tuple
        +__getitem__(index) dict
    }
    class MPRADataset {
        +mpra: DataFrame
        +load_mpra_data()
        +__getitem__(idx) dict
    }
    class RegionMotifDataset {
        +zarr_path: str
        +celltypes: list
        +region_motifs: Dict~str RegionMotif~
        +sample_indices: list
        +setup()
        +_load_region_motifs() Dict
        +__getitem__(index) dict
        +get_item_from_coord(...) dict
    }
    class InferenceRegionMotifDataset {
        +gencode_obj: Gencode
        +gene_list: list
        +setup()
        +__getitem__(index) dict
    }
    Dataset <|-- RegionDataset
    RegionDataset <|-- InferenceRegionDataset
    RegionDataset <|-- MPRADataset
    Dataset <|-- RegionMotifDataset
    RegionMotifDataset <|-- InferenceRegionMotifDataset
```

| Class | Generation | Source Format | Sampling Strategy | Primary Use |
|---|---|---|---|---|
| `RegionDataset` | V1 | NPZ/NPY files | Sliding window over chromosomes | Training with legacy data |
| `InferenceRegionDataset` | V1 | NPZ/NPY + Feather | Gene-centric (TSS-centred window) | Gene-level inference (legacy) |
| `MPRADataset` | V1 | NPZ/NPY + Feather | Random sampling + MPRA insertion | MPRA variant prediction |
| `RegionMotifDataset` | V2 | Zarr | Sliding window over chromosomes | Pretraining / fine-tuning |
| `InferenceRegionMotifDataset` | V2 | Zarr + Gencode | Gene-centric (TSS-centred window) | Gene-level inference |

Sources: [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L140-L504), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L573-L867), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L1005-L1194), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L1196-L1338)

## Chromosome and Celltype Splitting

Both V1 and V2 datasets share a common splitting philosophy, implemented through `_chromosome_splitter` (module-level) and `_cell_splitter` (static method on V1 datasets). Understanding these is essential because they determine what data the model sees during training versus validation.

**Chromosome splitting** follows a leave-out protocol: when `leave_out_chromosomes` is specified (comma-separated, e.g. `"chr1,chr2"`), those chromosomes are *excluded* from training but *exclusively used* for validation. If `leave_out_chromosomes` is empty or `None`, all chromosomes are used. The helper normalises string inputs (splitting on commas) and handles the train/val branching:

| `is_train` | `leave_out_chromosomes` | Result |
|---|---|---|
| `True` | `["chr1"]` | All chromosomes *except* chr1 |
| `True` | `[]` or `None` | All chromosomes |
| `False` | `["chr1"]` | Only chr1 |
| `False` | `[]` or `None` | All chromosomes |

**Celltype splitting** in V2 (`RegionMotifDataset`) is even simpler: during `_load_region_motifs`, if `leave_out_celltypes` is non-empty, celltypes in that list are skipped during training but are the *only* celltypes loaded during validation. Celltype discovery is dynamic — the constructor opens each Zarr path and reads the keys under the `atpm/` group to enumerate available celltypes, then intersects with the user's requested list and warns about any missing entries.

Sources: [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L30-L55), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L1026-L1094), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L263-L339)

## Sliding Window Sampling and Window Construction

The `setup()` method of `RegionMotifDataset` builds the complete list of `(celltype, start_index, end_index)` tuples that define the dataset length and indexing. For each celltype and each chromosome within that celltype's peak set, it slides a window of size `num_region_per_sample` across the peak coordinate DataFrame with stride `sampling_step`:

```mermaid
flowchart LR
    A["Peaks on chr1<br/>(sorted by position)"] --> B["Slide window of<br/>num_region_per_sample"]
    B --> C{"Window valid?"}
    C -->|"span > 5 Mb"| D["Skip"]
    C -->|"span < 0"| D
    C -->|"end ≥ total peaks"| D
    C -->|"Valid"| E["Append<br/>(celltype, start, end)"]
    E --> F["sample_indices list"]
```

Two validity checks guard against pathological windows: (1) the genomic span from the first peak's `Start` to the last peak's `End` must not exceed 5 Mb, and (2) the span must be positive (filtering across-chromosome boundaries). A random shift of up to ±`sampling_step/2` is applied to each window's starting position during `setup()` to decorrelate window boundaries from peak positions — this is a form of stochastic windowing that improves training robustness.

`InferenceRegionMotifDataset` overrides `setup()` to use a **gene-centric** strategy instead. For each gene in `gene_list`, it locates the TSS peak index and centres a window around it: `start_idx = tss_idx - num_region_per_sample // 2`, `end_idx = tss_idx + num_region_per_sample // 2`. The sample index entries are dictionaries (not tuples) carrying gene name, strand, relative TSS positions, and peak coordinates — all the metadata needed for gene-level interpretation downstream.

Sources: [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L1096-L1123), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L1211-L1272)

## __getitem__ Output Dictionaries

Every `Dataset.__getitem__` returns a plain Python dictionary rather than a raw tuple. This design makes the downstream collation and model forward-pass explicit about field names and decouples the dataset from the model's internal tensor ordering. The two V2 dataset classes produce slightly different dictionaries:

**`RegionMotifDataset.__getitem__`** returns:

| Key | Type | Shape | Description |
|---|---|---|---|
| `region_motif` | float32 | (R, M+1) | Normalised motif matrix + ATAC column |
| `mask` | float | (R,) | TSS markers or random mask for pretraining |
| `atpm` | float | (R, 1) | Raw ATAC TPM values |
| `chromosome` | str | scalar | Chromosome of the first peak |
| `peak_coord` | int | (R, 2) | Start/End coordinates of each peak |
| `exp_label` | float32 | (R, 2) | Expression positive/negative targets |
| `celltype` | str | scalar | Celltype name |

**`InferenceRegionMotifDataset.__getitem__`** adds gene-level fields:

| Key | Type | Shape | Description |
|---|---|---|---|
| `region_motif` | float32 | (R, M+1) | Normalised motif matrix + ATAC column |
| `mask` | float | (R,) | TSS markers or random mask |
| `gene_name` | str | scalar | Gene symbol |
| `tss_peak` | int | scalar | Relative position of current TSS in window |
| `chromosome` | str | scalar | Chromosome |
| `peak_coord` | int | (R, 2) | Peak coordinates |
| `all_tss_peak` | int | (R,) | All TSS positions for this gene (padded with -1) |
| `strand` | int | scalar | 0 for `+`, 1 for `-` |
| `exp_label` | float32 | (R, 2) | Expression targets |
| `celltype` | str | scalar | Celltype name |

The ATAC column appended to `region_motif` deserves special attention. When `quantitative_atac=False`, a column of ones is concatenated (binary accessibility). When `quantitative_atac=True`, the ATAC TPM is normalised by its max value and appended. This column occupies the last position in the motif feature vector and corresponds to the ATAC attention mechanism described in [Region Embedding and ATAC Attention](5-region-embedding-and-atac-attention).

> [!TIP]
> The `EXPRESSION_ATAC_CUTOFF = 0.05` constant gates expression labels: any peak with ATAC TPM below this threshold has its expression positive/negative values zeroed out. This ensures the model does not learn spurious expression patterns from peaks with negligible chromatin accessibility. Note: this cutoff is also applied during collation in V1, but in V2 it is applied at `RegionMotif` construction time via `self.expression_positive[self.atpm < EXPRESSION_ATAC_CUTOFF] = 0`.

Sources: [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L1128-L1180), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L1274-L1338), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L22-L24), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L966-L967)

## Masking for Pretraining

Masking behaviour differs between training and inference datasets, and is controlled by the `mask_ratio` parameter. When `mask_ratio > 0`, a random subset of positions is selected for masked prediction — the mechanism at the heart of [Pretraining with Masked Prediction](8-pretraining-with-masked-prediction). When `mask_ratio = 0` (the default for inference), the mask field is populated with the TSS marker vector, which indicates which peaks contain transcription start sites.

In `RegionMotifDataset`, masking uses `np.random.choice` with probabilities `(1 - mask_ratio, mask_ratio)` to independently mask each position. In `RegionDataset` (V1), a fixed-length mask array is constructed by stacking zeros and ones then shuffling — this guarantees that exactly `mask_ratio × num_region_per_sample` positions are masked, providing a deterministic mask count per sample.

The downstream collation layer (covered in [Collate Functions and Batching](12-collate-functions-and-batching)) distinguishes between three mask-related tensors derived from this field: `mask` (boolean, which positions are masked for prediction), `loss_mask` (positions where prediction loss should be computed), and `padding_mask` (positions that are padding rather than real data). The helper functions `get_mask_pos` and `get_padding_pos` extract these from the raw mask tensor by checking for the sentinel value `-10000`.

Sources: [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L58-L68), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L1158-L1163), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L229-L242)

## Utility Functions and Gencode Integration

The module provides several standalone helpers that support both dataset generations:

- **`_chromosome_splitter`** — Normalises chromosome leave-out specifications and implements the train/val branching logic described above. Accepts `None`, a single chromosome string, or a comma-separated string.
- **`get_padding_pos` / `get_mask_pos`** — Extract padding and mask positions from a combined mask tensor where `-10000` denotes padding and `1` denotes masked positions.
- **`get_gencode_obj`** — Factory function that creates `Gencode` objects keyed by genome assembly (`hg38` → v44, `mm10` → M36). Used by `InferenceRegionMotifDataset` to resolve gene lists and TSS coordinates.
- **`get_hic_from_idx`** — Extracts a Hi-C contact sub-matrix for a given peak window, supporting both `straw` (`.hic` files) and `cooler` (`.mcool` files) backends. Returns `None` if the region spans multiple chromosomes or exceeds 4 Mb.

The `dataset/utils.py` module provides `generate_paths` (V1 path resolution) and CTCF-related helpers (`get_ctcf_pos`, `get_hierachical_ctcf_pos`) that segment regions by CTCF binding sites at multiple celltype-count thresholds.

Sources: [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L30-L68), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L121-L137), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L71-L118), [utils.py](get_model/dataset/utils.py#L9-L87)

## Putting It Together: Data Loading Flow

The end-to-end data loading pipeline, from Zarr store to model-ready batch, proceeds through four stages:

```mermaid
flowchart TD
    A["Zarr Store on Disk"] -->|"zarr.open()"| B["RegionMotif<br/>(per celltype)"]
    B -->|"setup(): slide window /<br/>centre on TSS"| C["sample_indices<br/>(celltype, start, end)"]
    C -->|"__getitem__(idx)"| D["Dict of NumPy arrays<br/>(region_motif, mask, exp_label, ...)"]
    D -->|"DataLoader"| E["Collate Function<br/>(padding, tensor conversion,<br/>mask construction)"]
    E --> F["Batch Dict of Tensors<br/>(model input)"]
```

1. **Zarr → RegionMotif**: Each Zarr path is opened, and `RegionMotif` instances are constructed for every celltype that passes the leave-out filter. This loads motif data, peak coordinates, and expression annotations into memory.

2. **RegionMotif → sample_indices**: `setup()` iterates over chromosomes (for training) or genes (for inference) and records every valid window as a tuple/dict in `sample_indices`. The dataset length is simply `len(sample_indices)`.

3. **sample_indices → dict**: `__getitem__` slices the `RegionMotif` arrays using the stored indices, appends the ATAC column, constructs the mask, and returns a plain dictionary.

4. **dict → batch**: The PyTorch `DataLoader` calls the collate function (detailed in [Collate Functions and Batching](12-collate-functions-and-batching)), which pads variable-length peaks, converts to tensors, and constructs the `mask`, `loss_mask`, and `padding_mask` tensors that the transformer consumes.

This architecture keeps the Zarr I/O confined to the `RegionMotif` construction phase (which happens once in the dataset `__init__`), making per-sample `__getitem__` calls pure NumPy slicing operations with no disk or Zarr overhead — a design choice critical for training throughput on large genomic datasets.
