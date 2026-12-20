

The GET model's interpretability rests on **Jacobian analysis** — a gradient-based method that computes the partial derivatives of model outputs with respect to intermediate layer activations, revealing precisely which input features and internal representations drive predictions for any given genomic region. Unlike post-hoc attribution methods that operate on raw input pixels or tokens, the GET framework computes Jacobians at architecturally meaningful checkpoints — the region embedding, transformer encoder layers, and the motif scanner output — enabling a mechanistic decomposition of the prediction pipeline. This page covers the full lifecycle of Jacobian-based interpretation: from configuration and hook registration through per-strand gradient computation to persistent storage of attribution maps.

## Conceptual Foundation: Why Jacobians?

The Jacobian matrix **J** of a model's output **y** with respect to an intermediate representation **z** captures how every dimension of **z** influences every dimension of **y**. For the GET model, where the output is a per-region expression prediction (with separate strands) and the intermediate representations carry distinct biological signals, the Jacobian provides a direct answer to the question: *"Which motif activations, region embeddings, or transformer features are responsible for the expression prediction at this specific peak?"*

The implementation exploits a critical architectural property: the `ExpressionHead` produces per-region predictions of shape `(B, N_regions, 2)`, where the last dimension encodes forward and reverse strand predictions. By constructing a one-hot mask over a single `(region, strand)` pair and calling `.backward()`, the gradient of that scalar output with respect to every intermediate tensor is exactly one row of the Jacobian. Repeating this for each strand index yields the complete attribution profile for the focused region.

```mermaid
flowchart TD
    A[Input: DNA sequence + ATAC signal] --> B[MotifScanner]
    B --> C[ATAC Attention / SplitPool]
    C --> D[RegionEmbed]
    D --> E[Transformer Encoder]
    E --> F[ExpressionHead]
    F --> G["Output: (B, N_regions, 2)"]

    subgraph "Jacobian Capture via Hooks"
        H1["🪝 Hook on MotifScanner\n→ motif activations grad"]
        H2["🪝 Hook on RegionEmbed\n→ region embedding grad"]
        H3["🪝 Hook on Encoder layers\n→ transformer feature grad"]
    end

    G -->|".backward(mask)"| H1
    G -->|".backward(mask)"| H2
    G -->|".backward(mask)"| H3

    style H1 fill:#e8f5e9
    style H2 fill:#e3f2fd
    style H3 fill:#fff3e0
```

The diagram above illustrates the forward computation path (top flow) and the backward gradient capture (bottom hooks). Each registered forward hook stores a reference to the intermediate tensor with `retain_grad()`, enabling PyTorch's autograd to populate `.grad` attributes during the subsequent backward pass.

Sources: [run.py](get_model/run.py#L351-L434), [model.py](get_model/model/model.py#L340-L352)

## The `interpret_step` Method: Hook Registration and Gradient Capture

The core implementation resides in `LitModel.interpret_step`, which orchestrates the entire Jacobian computation in four phases: **hook registration**, **forward pass**, **per-strand backward passes**, and **gradient extraction**.

### Phase 1: Hook Registration

Forward hooks are registered on each layer specified in `cfg.task.layer_names`. The `capture_target_tensor` closure captures the layer's output tensor, calls `retain_grad()` to enable gradient tracking on non-leaf tensors, and stores the reference in the `target_tensors` dictionary. A critical detail is the **indexing convention**: for the `region_embed` layer, the full output tensor is stored (since region embeddings are directly indexed by peak position), but for encoder layers, the output is sliced at `output[:, 1+focus, :]` because the transformer prepends a CLS token at position 0, shifting all region indices by one.

```python
def capture_target_tensor(name):
    def hook(module, input, output):
        if isinstance(output, tuple):
            output = output[0]  # extract x, discard attention weights
        output.retain_grad()
        if name == "region_embed":
            target_tensors[name] = output
        elif 'encoder' in name:  # CLS token at position 0
            target_tensors[name] = output[:, 1+focus, :]
        else:
            target_tensors[name] = output[:, focus, :]
    return hook
```

> [!TIP]
> The CLS-token offset (`1+focus`) is a frequent source of off-by-one errors when extending the hook system. When adding new layer targets, verify whether that layer's output includes a prepended token before indexing.

### Phase 2: Input Gradient Enablement

All input tensors have their `requires_grad` flag set to `True`, allowing gradients to propagate all the way back to the raw input features. This means the Jacobian can capture sensitivity with respect to `sample_peak_sequence` (one-hot DNA), `sample_track` (ATAC signal), and `motif_mean_std` (normalization parameters).

### Phase 3: Per-Strand Backward Passes

For each prediction target (e.g., `"exp"`) and each strand index `i ∈ {0, 1}`, a fresh forward-backward cycle is executed. The strand-specific mask zeroes out all outputs except the focused region on the current strand, ensuring that `.backward()` computes gradients exclusively for that output element:

```python
mask = torch.zeros_like(pred[target_name]).to(self.device)
if isinstance(focus, int):
    mask[:, focus, i] = 1
else:
    assert len(focus) == mask.shape[0]
    for j in range(mask.shape[0]):
        mask[j, focus[j], i] = 1
pred[target_name].backward(mask)
```

The `focus` parameter supports both a uniform integer (same peak for all samples in the batch) and a per-sample array (different peaks per sample), enabling flexible attribution across heterogeneous batches.

### Phase 4: Gradient Extraction and Cleanup

After each backward pass, the `.grad` attribute of every stored target tensor is extracted, detached, moved to CPU, and converted to NumPy. The resulting `jacobians` dictionary has the structure `{target_name: {strand_index: {layer_name: ndarray}}}`. Hooks are removed after computation to prevent memory leaks and interference with subsequent forward passes.

Sources: [run.py](get_model/run.py#L351-L434), [model.py](get_model/model/model.py#L316-L352)

## Entry Points and Execution Modes

Jacobian interpretation is triggered through the `predict_step` method, which dispatches based on `cfg.task.test_mode`. Two interpretation modes exist:

| Mode | Config Value | Method | Description |
|------|-------------|--------|-------------|
| **Interpret** | `"interpret"` | `interpret_step` | Standard Jacobian analysis on wild-type input |
| **Perturb + Interpret** | `"perturb_interpret"` | `perturb_interpret_step` | Jacobian analysis on both WT and MUT inputs for differential attribution |

### Standard Interpretation Mode

When `test_mode == "interpret"`, `predict_step` calls `interpret_step` with `focus` set to the center peak of the input window (`n_peaks_upper_bound // 2`). Results accumulate in `self.accumulated_results` and are flushed to Zarr storage either every 100 batches or at epoch end:

```python
elif self.cfg.task.test_mode == "interpret":
    with torch.enable_grad():
        result = self.interpret_step(
            batch, batch_idx,
            layer_names=self.cfg.task.layer_names,
            focus=self.cfg.dataset.n_peaks_upper_bound // 2,
        )
        self.accumulated_results.append(result)
```

> [!TIP]
> The `with torch.enable_grad()` context manager is essential because Lightning's `predict_step` defaults to `torch.no_grad()`. The `setup_trainer` function explicitly sets `inference_mode=False` when `"interpret"` is in the test mode string — without this, gradient computation would silently fail.

### Perturbation-Interpretation Mode

The `perturb_interpret_step` runs `interpret_step` on both wild-type and mutated inputs, returning a combined dictionary with Jacobians and embeddings for each condition. This enables **differential Jacobian analysis** — comparing how the same mutation alters the model's sensitivity landscape:

```python
def perturb_interpret_step(self, batch, batch_idx):
    batch_wt, batch_mut = batch["WT"], batch["MUT"]
    pred_wt, obs_wt, jacobians_wt, embeddings_wt = self.interpret_step(
        batch_wt, batch_idx, layer_names=..., focus=...)
    pred_mut, obs_mut, jacobians_mut, embeddings_mut = self.interpret_step(
        batch_mut, batch_idx, layer_names=..., focus=...)
    return { "jacobians_wt": ..., "jacobians_mut": ..., ... }
```

Sources: [run.py](get_model/run.py#L284-L349), [utils.py](get_model/utils.py#L106-L108)

## Configuration Reference

Jacobian interpretation requires specific configuration values in the Hydra YAML. The following table documents each parameter:

| Parameter | Location | Type | Description | Example |
|-----------|----------|------|-------------|---------|
| `task.test_mode` | Task config | `str` | Must be `"interpret"` or `"perturb_interpret"` | `"interpret"` |
| `task.layer_names` | Task config | `List[str]` | Dotted module paths to register hooks on | `["region_embed"]` |
| `task.gene_list` | Task config | `str` | Comma-separated gene symbols to analyze | `"MYC,SOX10,SOX2,RET"` |
| `dataset.n_peaks_upper_bound` | Dataset config | `int` | Determines default `focus` position (center = this ÷ 2) | `10` |
| `finetune.checkpoint` | Finetune config | `str` | Path to pretrained or fine-tuned model checkpoint | `"/path/to/checkpoint-best.pth"` |

A minimal interpretation config (from the tutorial) looks like:

```yaml
task:
  layer_names: ['region_embed']
  test_mode: "interpret"
  gene_list: 'MYC,SOX10,SOX2,RET'
```

The `layer_names` list accepts any valid dotted path resolvable by `model.get_submodule()`. Common choices include:

| Layer Name | Module | Captures Sensitivity Of |
|------------|--------|------------------------|
| `"region_embed"` | `RegionEmbed` | How motif-level features influence predictions |
| `"motif_scanner"` | `MotifScanner` | Which PWM kernels activate for the focused region |
| `"encoder"` | `GETTransformer` | How transformer self-attention features propagate |
| `"encoder.blocks.0"` | First transformer block | Early-layer feature sensitivity |
| `"encoder.blocks.11"` | Last transformer block | Late-layer abstract feature sensitivity |

Sources: [config.py](get_model/config/config.py#L42-L200), [finetune_tutorial.yaml](get_model/config/finetune_tutorial.yaml#L42-L44), [GETRegionFinetune.yaml](get_model/config/model/GETRegionFinetune.yaml#L1-L45)

## The WrapperModel for External Attribution Tools

The `WrapperModel` class adapts the GET model for compatibility with Captum and other external attribution libraries that require a standard `forward(input, *args)` signature with a single output tensor:

```python
class WrapperModel(torch.nn.Module):
    def __init__(self, model, focus, output_key=None):
        super().__init__()
        self.model = model
        self.focus = focus
        self.output_key = output_key

    def forward(self, input, strand, *args, **kwargs):
        output = self.model.forward(input)
        if isinstance(output, dict):
            return output[self.output_key][:, self.focus, strand]
        return output[:, self.focus, strand]
```

The `focus` parameter selects the peak region, `strand` selects forward (0) or reverse (1), and `output_key` selects the prediction head when the model returns a dictionary of outputs. This wrapper enables Captum's `IntegratedGradients`, `DeepLift`, or `GradientShap` to operate on GET models by providing a scalar-output differentiable function.

Sources: [run.py](get_model/run.py#L52-L65)

## Result Storage and Accumulation Strategy

Jacobian computation produces large tensors — for each batch, the output includes the original predictions, observations, the full Jacobian dictionary, and the captured target tensors. To manage memory, the implementation uses a **batch-accumulation strategy** with periodic Zarr serialization:

```mermaid
flowchart LR
    A["interpret_step()\n→ pred, obs, jacobians, target_tensors"] --> B["accumulated_results\n(list, max 100 items)"]
    B -->|"len >= 100"| C["_save_accumulated_results()"]
    B -->|"epoch end"| C
    C --> D["Zarr storage\n(compressed, append-only)"]
    D --> E["{celltype}.zarr\nin output_dir"]
```

The `_save_accumulated_results` method concatenates all accumulated results via `recursive_concat_numpy`, handles special string array types (gene names, chromosomes), and writes to a Zarr archive with Zstandard compression (`cname='zstd', clevel=3`). The Jacobian arrays are stored in `float16` precision to reduce disk footprint, while predictions and observations retain `float32`. The `on_predict_batch_end` hook triggers a flush every 100 batches, and `on_predict_epoch_end` ensures no data is lost at the end of the predict loop.

Sources: [run.py](get_model/run.py#L436-L475), [utils.py](get_model/utils.py#L253-L320)

## Data Flow Through the Interpretation Pipeline

The following diagram traces the complete data flow from raw batch input through Jacobian computation to persistent storage, annotating tensor shapes at each stage:

```mermaid
flowchart TD
    subgraph "Input Preparation"
        I1["batch from DataLoader"] --> I2["model.get_input(batch)"]
        I2 --> I3["input dict:\n  sample_peak_sequence: (B, R*L, 4)\n  sample_track: (B, R*L)\n  motif_mean_std: (B, 2, 639)\n  + masks & metadata"]
    end

    subgraph "Forward Pass with Hooks"
        I3 --> F1["model(**input)"]
        F1 --> F2["output → model.before_loss()"]
        F2 --> F3["pred: {exp: (B, N, 2)}\nobs: {exp: (B, N, 2)}"]
        F3 -.->|hooks capture| H["target_tensors:\n  region_embed: (B, N, 768)\n  encoder: (B, 1+focus, 768)"]
    end

    subgraph "Per-Strand Backward"
        F3 --> B1["strand i=0:\nmask[:, focus, 0] = 1\nbackward(mask)"]
        F3 --> B2["strand i=1:\nmask[:, focus, 1] = 1\nbackward(mask)"]
        H -->|".grad populated"| G1["jacobians['exp']['0']\n  = {layer: ndarray}"]
        H -->|".grad populated"| G2["jacobians['exp']['1']\n  = {layer: ndarray}"]
    end

    subgraph "Storage"
        G1 --> S["recursive_numpy(float16)\n→ Zarr"]
        G2 --> S
    end
```

Sources: [run.py](get_model/run.py#L351-L434), [model.py](get_model/model/model.py#L340-L358)

## Practical Usage: Running Jacobian Analysis

To run interpretation on a fine-tuned GET model, configure the YAML with `test_mode: "interpret"` and specify the layers to probe. The following example shows a complete invocation pattern:

1. **Configure** the interpretation task in your Hydra YAML (as shown in the Configuration Reference above)
2. **Ensure** `inference_mode=False` is set — the `setup_trainer` utility handles this automatically when `"interpret"` is in the test mode
3. **Run** prediction via Lightning's `trainer.predict()` interface
4. **Read** results from the output Zarr archive, where Jacobians are stored under keys like `jacobians/exp/0/region_embed`

The default `focus` position is the center peak (`n_peaks_upper_bound // 2`), which typically corresponds to the TSS-proximal peak in the input window. To target a different region, modify the focus computation or pass a per-sample array of indices.

Sources: [run.py](get_model/run.py#L284-L299), [utils.py](get_model/utils.py#L106-L108), [finetune_tutorial.yaml](get_model/config/finetune_tutorial.yaml#L1-L62)

## Relationship to Adjacent Interpretation Methods

Jacobian analysis complements but differs from two other interpretability mechanisms in the GET framework:

| Method | Mechanism | Granularity | Use Case |
|--------|-----------|-------------|----------|
| **Jacobian Analysis** (this page) | Gradient of output w.r.t. intermediate activations | Per-region, per-strand, per-layer | Which features drive a specific prediction |
| [Perturbation and Mutation Analysis](17-perturbation-and-mutation-analysis) | Compare predictions on WT vs. MUT sequences | Per-variant, whole-model output | Effect of a specific genetic variant |
| [LoRA Fine-Tuning](9-lora-fine-tuning-workflow) | Low-rank weight deltas as interpretable adaptations | Per-layer, per-cell-type | How the model adapts to new cell types |

The `perturb_interpret_step` method bridges Jacobian analysis and perturbation analysis by computing Jacobians on both WT and MUT inputs, enabling differential attribution that reveals not just *what* features matter, but *how their importance changes* under a mutation.

Sources: [run.py](get_model/run.py#L323-L349), [task.py](get_model/task.py#L46-L89)

## Next Steps

- To understand how mutations are constructed and fed into the perturbation-interpretation pipeline, see [Perturbation and Mutation Analysis](17-perturbation-and-mutation-analysis).
- For the model architecture that defines the layers probed by Jacobian hooks, see [Region Embedding and ATAC Attention](5-region-embedding-and-atac-attention) and [Transformer Encoder with Flash Attention](6-transformer-encoder-with-flash-attention).
- For the data loading infrastructure that produces the input batches consumed by `interpret_step`, see [Zarr Dataset and Data Loading](11-zarr-dataset-and-data-loading).