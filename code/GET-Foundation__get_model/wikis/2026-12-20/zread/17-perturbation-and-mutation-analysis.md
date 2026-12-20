

The GET model provides a rigorous computational framework for interrogating how genetic perturbations—point mutations, peak inactivations, and MPRA sequence variants—alter predicted gene expression. This system transforms the trained GET model from a passive predictor into an active hypothesis generator, enabling in-silico variant effect estimation without wet-lab experimentation. Three complementary analysis modes are exposed: **sequence-level mutation comparison**, **peak-level perturbation with paired wild-type/mutant inference**, and **perturbation-aware Jacobian interpretation** that jointly quantifies both the prediction shift and the gradient-level mechanistic explanation for that shift.

## Conceptual Architecture

The perturbation and mutation analysis pipeline is built on a consistent architectural principle: the model processes a **wild-type (WT) input** and a **mutant (MUT) input** through the same forward pass, then compares the output predictions to quantify the effect of the perturbation. This comparison can be purely predictive (what changes?) or interpretive (why does it change?), depending on the analysis mode selected.

```mermaid
flowchart TB
    subgraph Input Layer
        A[Mutation CSV / Peak File] --> B[PerturbationInferenceDataset]
        A --> C[InferenceRegionMotifDataset]
    end

    subgraph Data Collation
        B --> D[get_perturb_collate_fn]
        C --> E[get_rev_collate_fn]
        D --> F["{WT: batch, MUT: batch}"]
        E --> G[Standard Batch]
    end

    subgraph Analysis Modes
        F --> H[perturb_step]
        F --> I[perturb_interpret_step]
        G --> J[interpret_step]
        G --> K[MutationTask.predict]
    end

    subgraph Model Forward
        H --> L[model.get_input perturb=True]
        I --> L
        J --> M[model.get_input]
        K --> M
        L --> N[WT Forward → pred_wt]
        L --> O[MUT Forward → pred_mut]
        M --> P[Single Forward → pred]
    end

    subgraph Output
        N --> Q["Δ = pred_mut - pred_wt"]
        O --> Q
        I --> R[Jacobian Comparison WT vs MUT]
        J --> S[Jacobian Attribution Maps]
        K --> T[WT vs MUT Prediction Correlation]
    end
```

> [!TIP]
> The `perturb_step` and `perturb_interpret_step` modes both rely on the collate function producing a paired `{WT: ..., MUT: ...}` dictionary. Ensure your dataset's `__getitem__` returns this structure, or use `PerturbationInferenceDataset` which handles it natively.

Sources: [task.py](get_model/task.py#L1-L89), [run.py](get_model/run.py#L296-L370), [run_region.py](get_model/run_region.py#L200-L265), [collate.py](get_model/dataset/collate.py#L187-L193)

## Task Configuration and Data Classes

The perturbation and mutation system is configured through a hierarchy of dataclass-based task configurations. `BaseTaskConfig` provides the shared foundation—model identifier and metadata path—while `MutationTaskConfig` and `PeakInactivationTaskConfig` extend it with perturbation-specific fields. Each task class inherits from `BaseTask`, which handles metadata loading and defines the `predict()` and `plot()` contract.

| Configuration Class | Key Fields | Purpose |
|---|---|---|
| `BaseTaskConfig` | `model`, `metadata` | Shared base for all task types |
| `MutationTaskConfig` | `mutation_file` (CSV) | Point-mutation variant effect analysis |
| `PeakInactivationTaskConfig` | `peak_file` | Regulatory peak inactivation analysis |

The `MutationTask` class implements a dual-dataloader strategy: `wt_dataloader()` constructs a standard inference dataloader from wild-type sequences, while `mut_dataloader()` passes the loaded mutations DataFrame into `InferenceDataset` via its `mut` parameter. During `predict()`, the model runs inference in `torch.no_grad()` mode on both dataloaders sequentially, storing the prediction lists for downstream comparison.

Sources: [task.py](get_model/task.py#L1-L89)

## Peak Perturbation Workflow

The **perturb** mode is the primary mechanism for analyzing the effect of regulatory element perturbations on gene expression. Activated when `cfg.task.test_mode == "perturb"`, this mode is implemented in both `LitModel.perturb_step()` (in `run.py`) and `RegionLitModel.predict_step()` (in `run_region.py`), with the region-based variant providing richer output including gene-level attribution.

### Paired WT/MUT Inference

The `perturb_step` method extracts the paired batch structure—`batch["WT"]` and `batch["MUT"]`—and runs the model's `get_input()` with `perturb=True` on each, followed by independent forward passes. The `perturb=True` flag is significant: in `GETRegionFinetune.get_input()`, it ensures only the `region_motif` tensor is extracted from the batch, stripping away auxiliary fields that are irrelevant for the perturbation comparison but would otherwise be included in the standard inference path.

The output is a four-element dictionary containing the predicted and observed expression for both conditions:

```python
# Simplified from perturb_step
input_wt = self.model.get_input(batch_wt, perturb=True)
output_wt = self(input_wt)
input_mut = self.model.get_input(batch_mut, perturb=True)
output_mut = self(input_mut)
pred_wt, obs_wt = self.model.before_loss(output_wt, batch_wt)
pred_mut, obs_mut = self.model.before_loss(output_mut, batch_mut)
```

### Gene-Level Perturbation Results

The `RegionLitModel.predict_step()` for the `"perturb"` mode provides a richer output format. For each sample in the batch, it extracts gene-specific information including the gene name, strand orientation, TSS peak index, and perturbation coordinates. The expression effect is computed by indexing into the prediction tensor at the TSS peak positions for the correct strand, then taking the mean across all TSS peaks for that gene:

| Output Field | Description |
|---|---|
| `gene_name` | Target gene identifier |
| `strand` | Strand orientation (0=+, 1=−) |
| `tss_peak` | TSS peak index positions |
| `perturb_chrom` | Chromosome of perturbation |
| `perturb_start` / `perturb_end` | Genomic coordinates of perturbation |
| `pred_wt` | Mean predicted expression at TSS (WT) |
| `pred_mut` | Mean predicted expression at TSS (MUT) |
| `obs` | Mean observed expression at TSS (WT) |

Results are incrementally appended to a CSV file, enabling scalable output for large perturbation screens.

Sources: [run.py](get_model/run.py#L296-L320), [run_region.py](get_model/run_region.py#L200-L265), [model.py](get_model/model.py#L530-L548)

## Perturbation-Interpretation Joint Analysis

The **perturb_interpret** mode (`cfg.task.test_mode == "perturb_interpret"`) combines the perturbation comparison with the Jacobian interpretation machinery. This mode calls `interpret_step` independently on both the WT and MUT batches, yielding not just the prediction difference but also the full gradient attribution maps for each condition. The output is a comprehensive dictionary:

```python
{
    "pred_wt": ..., "obs_wt": ...,       # WT predictions/observations
    "pred_mut": ..., "obs_mut": ...,     # MUT predictions/observations
    "jacobians_wt": ..., "embeddings_wt": ...,  # WT gradient attributions
    "jacobians_mut": ..., "embeddings_mut": ..., # MUT gradient attributions
}
```

By comparing the Jacobian matrices between WT and MUT, you can identify *which input motifs and intermediate representations drove the expression change*, not just the magnitude of the change. This is particularly powerful for distinguishing whether a mutation acts by directly altering a transcription factor binding site (visible as a local gradient change at the mutation position) versus indirectly through chromatin reorganization (visible as distributed gradient changes across the regulatory region).

> [!TIP]
> When using `perturb_interpret` mode, `inference_mode` is explicitly set to `False` in the Trainer (via `setup_trainer`) because gradient computation requires `torch.enable_grad()`. The `interpret_step` method activates gradients locally with `torch.enable_grad()` even during the predict stage.

Sources: [run.py](get_model/run.py#L332-L370), [utils.py](get_model/utils.py#L93-L94)

## Jacobian-Based Interpretation

The `interpret_step` method is the computational backbone of gradient-based interpretation in GET. It computes the **Jacobian** of the model's output with respect to intermediate layer activations and input embeddings, providing layer-wise attribution maps that reveal how information flows through the model.

### Hook Registration and Gradient Capture

The method registers forward hooks on user-specified layers (via `cfg.task.layer_names`). Each hook captures the layer's output tensor and calls `retain_grad()` on it, enabling gradient backpropagation through intermediate activations. The hook logic handles two cases: for the `region_embed` layer, the full output is captured; for `encoder` layers, a **focus position** is used to extract the representation at a specific genomic position (offset by +1 to account for the prepended CLS token).

```python
def capture_target_tensor(name):
    def hook(module, input, output):
        if isinstance(output, tuple):
            output = output[0]
        output.retain_grad()
        if name == "region_embed":
            target_tensors[name] = output
        elif 'encoder' in name:
            target_tensors[name] = output[:, 1+focus, :]
        else:
            target_tensors[name] = output[:, focus, :]
    return hook
```

### Per-Strand Jacobian Computation

For each output target (e.g., `exp`) and each strand (0 for +, 1 for −), the method performs a fresh forward pass, constructs a mask that selects only the focus position on the current strand, and backpropagates to compute gradients. This produces strand-specific attribution maps:

```python
for target_name, target in obs_original.items():
    for strand_idx in range(target.shape[-1]):
        self.zero_grad(set_to_none=True)
        output = self(input)
        pred, obs = self.model.before_loss(output, batch)
        mask = torch.zeros_like(pred[target_name]).to(self.device)
        mask[:, focus, strand_idx] = 1
        pred[target_name].backward(mask)
        # Store gradients for each captured layer
```

The resulting Jacobian dictionary has the structure: `jacobians[target_name][strand_index][layer_name] → gradient_array`, stored in float16 to manage memory for large-scale interpretation runs. Results are accumulated in batches of 100 and flushed to Zarr storage to handle genome-scale analyses.

Sources: [run.py](get_model/run.py#L372-L448), [run_region.py](get_model/run_region.py#L267-L320)

## Collation for Perturbation Batches

The `get_perturb_collate_fn` function is the data-side counterpart to the perturbation analysis modes. It unpacks a list of perturbation samples—each a dictionary with `"WT"` and `"MUT"` keys—into separate lists, applies the standard `get_rev_collate_fn` to each (with `reverse_complement=False` to ensure deterministic inference), and reassembles them into a paired dictionary:

```python
def get_perturb_collate_fn(perturbation_batch):
    WT_batch = [p['WT'] for p in perturbation_batch]
    MUT_batch = [p['MUT'] for p in perturbation_batch]
    WT_batch = get_rev_collate_fn(WT_batch, reverse_complement=False)
    MUT_batch = get_rev_collate_fn(MUT_batch, reverse_complement=False)
    return {'WT': WT_batch, 'MUT': MUT_batch}
```

This design ensures that both WT and MUT batches receive identical padding, masking, and convolution smoothing treatment, eliminating collation-induced artifacts from the comparison.

Sources: [collate.py](get_model/dataset/collate.py#L187-L193)

## MPRA Variant Analysis

The `run_mpra.py` module provides a dedicated workflow for **Massively Parallel Reporter Assay (MPRA)** variant analysis. The `MPRADataset` extends `RegionDataset` to insert MPRA sequence variants at a designated focus position within a sampled genomic context. The key mechanism is the `__getitem__` method, which adds the MPRA variant's motif signal to the existing peak data at the focus index, clips values to the binary range, and forces the ATAC signal at position 282 (the CTCF/ATAC indicator column) to 1, ensuring the model treats the inserted element as an active regulatory region.

```python
# From MPRADataset.__getitem__
c_data[self.focus] = mpra_row.values[1:] + c_data[self.focus]
c_data[c_data > 1] = 1
c_data[self.focus, 282] = 1  # Force ATAC indicator active
```

The `save_mpra_data` function processes prediction outputs by reshaping them to match the original `num_region_per_sample × 2` structure (two strands), chunking them, and saving both Zarr arrays and annotated Feather files. The companion `load_get_data` function aggregates predictions across chunks, computing per-variant mean and standard deviation from the repeated sampling strategy.

Sources: [run_mpra.py](get_model/run_mpra.py#L1-L150), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L500-L570)

## Analysis Mode Comparison

| Mode | Config Value | Input Structure | Output | Gradient Computation | Use Case |
|---|---|---|---|---|---|
| Mutation | `MutationTask` | CSV mutation file | WT/MUT prediction lists | `torch.no_grad()` | Point mutation effect sizing |
| Perturb | `test_mode="perturb"` | `{WT: batch, MUT: batch}` | Δ expression at TSS | `torch.no_grad()` | Peak inactivation / enhancer deletion |
| Perturb + Interpret | `test_mode="perturb_interpret"` | `{WT: batch, MUT: batch}` | Δ expression + Δ Jacobians | `torch.enable_grad()` | Mechanistic variant explanation |
| Interpret | `test_mode="interpret"` | Standard batch | Predictions + Jacobians | `torch.enable_grad()` | Feature attribution / regulatory grammar |
| MPRA | `run_mpra.py` | MPRA Feather file | Per-variant predictions | `torch.no_grad()` | MPRA variant effect screen |

## Configuration and Execution

To run a perturbation analysis, set the appropriate `test_mode` in your task configuration and ensure the dataset produces the expected batch structure. For the region-based perturbation pipeline:

```yaml
# Key configuration fields for perturbation analysis
task:
  test_mode: perturb          # or "perturb_interpret", "interpret"
  gene_list: "GENE1,GENE2"   # Target genes
  layer_names:                # Layers for Jacobian hooks (interpret modes)
    - region_embed
    - encoder
dataset:
  n_peaks_upper_bound: 200    # Determines default focus position
finetune:
  checkpoint: /path/to/checkpoint.ckpt
```

The `inference_mode` flag in the Trainer is automatically set based on the test mode: when `"interpret"` is detected in the test mode string, `inference_mode=False` is passed to the Lightning Trainer, ensuring gradients can flow during the predict step. This is critical—without it, `torch.enable_grad()` context managers inside `interpret_step` would be silently ignored.

Sources: [utils.py](get_model/utils.py#L89-L94), [run.py](get_model/run.py#L276-L294), [run_region.py](get_model/run_region.py#L267-L320)

## Next Steps

- For the mathematical foundations of the Jacobian computation used in interpretation, see [Interpretation via Jacobian Analysis](10-interpretation-via-jacobian-analysis).
- For how perturbation results feed into chromatin contact prediction, see [Hi-C and Contact Map Prediction](18-hi-c-and-contact-map-prediction).
- For the dataset classes that produce the WT/MUT batch pairs, see [Zarr Dataset and Data Loading](11-zarr-dataset-and-data-loading).
- For the collation pipeline that assembles perturbation batches, see [Collate Functions and Batching](12-collate-functions-and-batching).