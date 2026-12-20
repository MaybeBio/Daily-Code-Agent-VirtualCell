

Collate functions are the critical bridge between individual dataset samples and the batched tensors consumed by the model. In GET, the collate layer is far more than a simple stacking operation—it performs **variable-length padding, sparse-to-dense conversion, random masking for pretraining, signal smoothing, reverse-complement augmentation, and multi-task batch assembly**. Understanding these transformations is essential for anyone customizing the data pipeline or debugging shape mismatches during training.

Sources: [collate.py](get_model/dataset/collate.py#L1-L204), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L1-L68)

## The Collate Function Landscape

GET provides four collate functions, each tailored to a specific training or inference mode. The following table summarizes their roles and when they are used:

| Collate Function | Purpose | Input Format | Key Operations |
|---|---|---|---|
| `sparse_batch_collate` | Legacy v1 dataset batching | `List[Tuple[coo, coo, cells, ctcf_pos]]` | Sparse COO → dense tensor conversion |
| `get_rev_collate_fn` | **Primary** collate for pretraining & fine-tuning | `List[Dict]` from zarr datasets | Padding, masking, signal smoothing, reverse-complement augmentation |
| `get_perturb_collate_fn` | Perturbation/mutation analysis | `List[Dict{'WT': List, 'MUT': List}]` | Delegates to `get_rev_collate_fn` for both WT and MUT |
| `everything_collate` | Multi-modal joint training | `List[Dict{'zarr': List, 'rrd': List}]` | Merges zarr-batch with region-resolution default-collated batch |

The architectural flow through these collate functions can be visualized as follows:

```mermaid
flowchart TD
    A["Dataset.__getitem__()"] -->|"List[Dict]"| B{"Which collate?"}
    
    B -->|"Pretraining / Fine-tuning"| C["get_rev_collate_fn"]
    B -->|"Perturbation / Mutation"| D["get_perturb_collate_fn"]
    B -->|"Multi-modal (zarr + rrd)"| E["everything_collate"]
    B -->|"Legacy RegionDataset"| F["sparse_batch_collate"]
    
    C --> C1["batch_dict_list_to_dict"]
    C1 --> C2["Variable-length padding"]
    C2 --> C3["Signal smoothing (convolution)"]
    C3 --> C4["Reverse complement (optional)"]
    C4 --> C5["Random mask generation"]
    C5 --> C6["Output batch Dict"]
    
    D --> D1["Split WT / MUT"]
    D1 --> D2["get_rev_collate_fn (WT)"]
    D1 --> D3["get_rev_collate_fn (MUT)"]
    D2 --> D4["{'WT': batch, 'MUT': batch}"]
    D3 --> D4
    
    E --> E1["batch_dict_list_to_dict"]
    E1 --> E2["get_rev_collate_fn (zarr)"]
    E1 --> E3["default_collate (rrd)"]
    E2 --> E4["zarr_batch.update(rrd_batch)"]
    E3 --> E4
```

Sources: [collate.py](get_model/dataset/collate.py#L37-L204)

## Utility Functions: The Building Blocks

Before examining the primary collate function, it is important to understand the two small utilities it depends on.

### `batch_dict_list_to_dict`

When a PyTorch DataLoader produces a batch, it is a **list of dictionaries**—one dict per sample. The `batch_dict_list_to_dict` function transposes this structure into a **dictionary of lists**, grouping all values for each key across the batch. This pattern is fundamental because it enables per-key batch processing (e.g., padding all `celltype_peaks` together, stacking all `motif_mean_std` arrays).

```python
# Input:  [{'a': 1, 'b': 2}, {'a': 3, 'b': 4}]
# Output: {'a': [1, 3], 'b': [2, 4]}
```

Sources: [collate.py](get_model/dataset/collate.py#L52-L58)

### `rev_comp`

The **reverse complement** augmentation flips both the one-hot DNA sequence (reversing both axes) and the ATAC signal track (reversing the length axis). This is a standard genomics data augmentation that exploits the strand-symmetry of biological sequences. The `prob=0.5` parameter means that on average, half the samples in a batch will be augmented—controlled by a random coin flip per sample. Note the code comment flags this as **probably not good for inference**, since stochastic augmentation introduces non-determinism at prediction time.

Sources: [collate.py](get_model/dataset/collate.py#L9-L19)

### `sparse_coo_to_tensor`

For the legacy `RegionDataset`, peak and target data are stored as SciPy COO sparse matrices. This helper converts them into PyTorch sparse tensors via `torch.sparse_coo_tensor`, which are then densified in `sparse_batch_collate`. The conversion path is: `scipy.coo_matrix → torch.sparse_coo_tensor → .to_dense()`.

Sources: [collate.py](get_model/dataset/collate.py#L22-L34)

## `get_rev_collate_fn`: The Primary Collate Function

This is the most complex and frequently used collate function in GET. It receives a list of sample dictionaries from zarr-based datasets and produces a fully padded, masked, and tensorized batch dictionary ready for model consumption.

### Step-by-Step Transformation Pipeline

**Step 1 — Dict transposition.** The incoming `List[Dict]` is transposed to `Dict[List]` via `batch_dict_list_to_dict`. This groups all per-sample tensors by key.

**Step 2 — Variable-length padding.** Different samples may contain different numbers of peaks and different total sequence lengths. The collate function computes `n_peak_max` as the maximum number of peaks across the batch and `sample_len_max` as the maximum total sequence length. Each sample's `celltype_peaks` is zero-padded to `n_peak_max`, and each sample's `sample_track` (ATAC signal) and `sample_peak_sequence` (one-hot DNA) are resized (for sparse CSR matrices) to `sample_len_max`.

**Step 3 — Sparse-to-dense conversion.** The `sample_track` and `sample_peak_sequence` are stored as CSR sparse matrices in the dataset. After resizing, they are converted to dense NumPy arrays via `.todense()`.

**Step 4 — Signal smoothing.** The raw ATAC signal track is convolved with a uniform kernel of width 50 (`np.ones(conv)/conv`), effectively computing a moving average. This smoothing reduces noise in the per-base ATAC signal and provides a more stable target for the model.

**Step 5 — Reverse complement augmentation.** When `reverse_complement=True`, each sample independently has a 50% chance of being reverse-complemented via `rev_comp()`. This is only applied during training.

**Step 6 — Tensor stacking and reshaping.** Padded arrays are stacked into batch tensors. A notable reshaping occurs for `sample_peak_sequence`: it is horizontally stacked (`np.hstack`), then reshaped to `(-1, batch_size, 4)` and transposed to `(batch_size, seq_len, 4)`. This ensures the one-hot encoding dimension is the last axis.

Sources: [collate.py](get_model/dataset/collate.py#L61-L116)

### Mask Generation for Pretraining

The masking mechanism is central to GET's pretraining objective (see [Pretraining with Masked Prediction](8-pretraining-with-masked-prediction)). The collate function generates three complementary mask tensors:

| Mask Tensor | Encoding | Purpose |
|---|---|---|
| `mask` | `1` = masked position, `0` = visible, `-10000` = padding | Selects which peaks to predict |
| `loss_mask` | Derived from `mask` via `get_mask_pos` | Filters loss computation to masked positions only |
| `padding_mask` | Derived from `mask` via `get_padding_pos` | Identifies padding positions to exclude from attention |

The mask generation logic works as follows: first, a mask tensor of shape `(batch_size, max_n_peaks)` is initialized with `0` for real peaks and `-10000` for padding positions (where `n_peaks < max_n_peaks`). Then, for each sample, a random subset of the real peak positions is selected (controlled by `mask_ratio` from metadata) and set to `1`. The helper functions `get_mask_pos` and `get_padding_pos` in `zarr_dataset.py` decompose this unified mask:

- **`get_mask_pos`**: Clones the mask, sets `-10000` entries to `0`, yielding a binary mask where `1` indicates a masked (predictable) position. [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L65-L68)
- **`get_padding_pos`**: Clones the mask, sets all non-`-10000` entries to `0` and `-10000` entries to `1`, yielding a binary mask where `1` indicates padding. [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L58-L62)

> [!TIP]
> The unified mask encoding (`0`/`1`/`-10000`) is a deliberate design that allows a single tensor to encode three distinct states. When working with custom collate functions, preserve this convention—`-10000` is chosen as a large negative value that effectively zeroes out padded positions in softmax attention without requiring a separate boolean mask.

Sources: [collate.py](get_model/dataset/collate.py#L127-L135), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L58-L68)

### Additional Peak Features and Expression Labels

When `additional_peak_features` are available (e.g., from gene-level expression data), the collate function applies an **aTPM thresholding** rule: if the third column (aTPM, or ATAC Transcripts Per Million) is below 0.1, both expression columns (positive and negative strand) are zeroed out. This reflects the biological assumption that low-ATAC regions are unlikely to have reliable expression signals. The output splits features into `exp_label` (expression prediction target) and `atpm` (auxiliary features).

Sources: [collate.py](get_model/dataset/collate.py#L137-L165)

### Output Batch Dictionary

The final output of `get_rev_collate_fn` is a dictionary with the following keys and shapes:

| Key | Shape | Description |
|---|---|---|
| `sample_track` | `(B, L)` | Smoothed ATAC signal track |
| `sample_peak_sequence` | `(B, L, 4)` | One-hot DNA sequence |
| `metadata` | `List[Dict]` | Per-sample metadata (mask_ratio, etc.) |
| `celltype_peaks` | `(B, R, 2)` | Peak coordinates (start, end) |
| `chunk_size` | `List[Int]` | Per-peak sequence lengths + tail length |
| `mask` | `(B, R)` bool | Unified mask (masked=1, visible=0, padding excluded) |
| `loss_mask` | `(B, R, 1)` bool | Positions where loss should be computed |
| `padding_mask` | `(B, R)` bool | Positions that are padding |
| `n_peaks` | `(B,)` | Number of real peaks per sample |
| `max_n_peaks` | scalar | Maximum peaks in this batch |
| `total_peak_len` | `(B,)` | Total base-pair length of peaks per sample |
| `motif_mean_std` | `(B, ...)` | Motif statistics |
| `exp_label` | `(B, R, 2)` | Expression label (positive/negative strand) |
| `atpm` | `(B, R)` | aTPM values |
| `hic_matrix` | `(B, ...)` | Hi-C contact matrix (if available) |

Where `B` = batch size, `R` = max number of peaks, `L` = max total sequence length.

Sources: [collate.py](get_model/dataset/collate.py#L168-L185)

## `get_perturb_collate_fn`: Wild-Type / Mutant Batching

The perturbation collate function handles the special case where each sample contains both a **wild-type (WT)** and **mutant (MUT)** version of the same genomic region. The input is a list of dictionaries, each with `'WT'` and `'MUT'` keys containing lists of sample dicts. The function splits these, independently applies `get_rev_collate_fn` to each (with `reverse_complement=False` to ensure deterministic comparison), and returns a nested dictionary `{'WT': batch_wt, 'MUT': batch_mut}`.

This structure is consumed by `LitModel.perturb_step()`, which runs forward passes on both batches and compares predictions—essential for mutation impact analysis as described in [Perturbation and Mutation Analysis](17-perturbation-and-mutation-analysis).

Sources: [collate.py](get_model/dataset/collate.py#L188-L194), [run.py](get_model/run.py#L305-L321)

## `everything_collate`: Multi-Modal Batch Merging

The `everything_collate` function supports scenarios where training jointly uses both zarr-based data (with variable-length peaks, ATAC tracks, and sequences) and region-resolution data (fixed-size motif matrices). It transposes the input, processes the `'zarr'` subset through `get_rev_collate_fn`, processes the `'rrd'` subset through PyTorch's `default_collate`, and merges the results by updating the zarr batch with the rrd batch keys. This design allows the model to consume heterogeneous data sources in a single forward pass.

Sources: [collate.py](get_model/dataset/collate.py#L197-L204)

## Integration with the Training Pipeline

Collate functions are injected into the PyTorch DataLoader via the `GETDataModule` in `run.py`. The `LitModel` class imports `get_perturb_collate_fn` and `get_rev_collate_fn`, and these are passed as the `collate_fn` argument when constructing DataLoaders. For mutation tasks, `MutationTask` explicitly creates DataLoaders with `collate_fn=get_rev_collate_fn` at batch_size=1 for both wild-type and mutant inference.

The following diagram shows how collate functions are wired into the broader training pipeline:

```mermaid
sequenceDiagram
    participant DM as GETDataModule
    participant DS as PretrainDataset
    participant CF as get_rev_collate_fn
    participant DL as DataLoader
    participant LM as LitModel

    DM->>DS: build_training_dataset()
    DM->>DL: DataLoader(dataset, collate_fn=CF)
    DS->>DL: "__getitem__() -> List[Dict]"
    DL->>CF: "collate(batch)"
    CF->>CF: "batch_dict_list_to_dict()"
    CF->>CF: "Pad peaks & sequences"
    CF->>CF: "Smooth ATAC signal"
    CF->>CF: "Generate masks"
    CF-->>DL: "batch Dict[Tensor]"
    DL-->>LM: "training_step(batch)"
```

Sources: [run.py](get_model/run.py#L21-L22), [task.py](get_model/task.py#L55-L69)

## Key Design Patterns and Considerations

**Variable-length handling is batch-local.** The `n_peak_max` and `sample_len_max` are computed per batch, meaning that the actual tensor shapes vary across batches. This is efficient (no global over-padding) but requires that the model dynamically handle variable dimensions via the `chunk_size`, `n_peaks`, and `padding_mask` fields.

**Mask generation is stochastic per batch.** The random masking is performed inside the collate function, not in the dataset's `__getitem__`. This means that re-fetching the same samples across epochs will produce different masks, providing implicit data augmentation for the masked prediction objective.

**Signal smoothing is hard-coded.** The convolution kernel width is fixed at 50 with a uniform window. For custom use cases requiring different smoothing resolutions, this value must be modified directly in the collate function.

> [!TIP]
> When building custom collate functions, always include `chunk_size`, `n_peaks`, `padding_mask`, and `loss_mask` in the output—these are required by the model's forward pass to correctly handle variable-length inputs. Omitting `padding_mask` will cause attention to attend to zero-padded positions, degrading performance significantly.

Sources: [collate.py](get_model/dataset/collate.py#L96-L98), [collate.py](get_model/dataset/collate.py#L127-L176)

## Next Steps

Now that you understand how individual samples are assembled into batches, the logical next step is to explore how the Hydra configuration system controls all of the parameters discussed here (mask ratios, batch sizes, dataset paths, and more). See [Hydra Configuration System](13-hydra-configuration-system) for the full configuration reference, or revisit [Zarr Dataset and Data Loading](11-zarr-dataset-and-data-loading) to understand what the dataset produces before the collate function receives it.