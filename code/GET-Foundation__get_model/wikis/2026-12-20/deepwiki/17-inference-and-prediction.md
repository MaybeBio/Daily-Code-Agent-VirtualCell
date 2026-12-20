# Inference and Prediction

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/config.py](get_model/config/config.py)
- [get_model/run.py](get_model/run.py)
- [get_model/run_mpra.py](get_model/run_mpra.py)
- [get_model/run_region.py](get_model/run_region.py)
- [get_model/task.py](get_model/task.py)
- [get_model/utils.py](get_model/utils.py)

</details>



This document explains how to perform inference and prediction with trained GET (Genomic Expression Transformer) models. It covers the different inference modes, data pipeline setup, and how to interpret results. For information about training models, see [Training Pipeline](#5.1), and for adapting pretrained models, see [Finetuning](#5.2).

## Overview

The GET Model inference system supports multiple prediction modes for analyzing genomic data, including:

1. Standard prediction
2. Perturbation analysis
3. Model interpretation
4. Combined perturbation and interpretation

```mermaid
flowchart TB
    subgraph InferenceSystem["GET Inference System"]
        Direction TB
        config["Configuration Setup"]
        model["Model Loading"]
        dataset["Dataset Preparation"]
        inference["Inference Execution"]
        results["Results Processing"]
        
        config --> model
        config --> dataset
        model --> inference
        dataset --> inference
        inference --> results
    end
    
    subgraph Modes["Inference Modes"]
        predict["Standard Prediction"]
        perturb["Perturbation Analysis"]
        interpret["Model Interpretation"]
        perturb_interpret["Perturbation + Interpretation"]
    end
    
    InferenceSystem -- "configures" --> Modes
    Modes -- "produces" --> Outputs
    
    subgraph Outputs
        expression["Expression Predictions"]
        atac["ATAC-seq Predictions"]
        hic["Hi-C Predictions"]
        jacobians["Model Jacobians"]
    end
```

Sources: [get_model/run.py:284-305](). [get_model/config/config.py:336-350]()

## Core Components

The inference system consists of several key components that work together to generate predictions from trained models.

### Lightning Module Classes

The inference system is built on PyTorch Lightning modules that orchestrate model execution and data handling.

```mermaid
classDiagram
    class LitModel {
        +cfg: DictConfig
        +model: BaseGETModel
        +dm: DataModule
        +accumulated_results: list
        +loss: torch.nn.Module
        +metrics: torch.nn.Module
        
        +get_model() BaseGETModel
        +forward(batch) dict
        +predict_step(batch, batch_idx) dict
        +perturb_step(batch, batch_idx) dict
        +interpret_step(batch, batch_idx, layer_names, focus) tuple
        +perturb_interpret_step(batch, batch_idx) dict
        +_save_accumulated_results()
        +on_predict_epoch_end()
    }

    class RegionLitModel {
        +validation_step(batch, batch_idx)
        +predict_step(batch, batch_idx) DataFrame
        +get_model() BaseGETModel
        +on_validation_epoch_end()
    }
    
    class MPRALitModel {
        +predict_step(batch, batch_idx) dict
    }
    
    LitModel <|-- RegionLitModel
    LitModel <|-- MPRALitModel
```

Sources: [get_model/run.py:103-537](), [get_model/run_region.py:117-400](), [get_model/run_mpra.py:46-52]()

### Data Module Classes

Data modules manage dataset instantiation and data loading for different inference scenarios.

```mermaid
classDiagram
    class GETDataModule {
        +cfg: DictConfig
        +dataset_config: DictConfig
        +mutations: pd.DataFrame
        
        +build_training_dataset(sequence_obj, is_train) PretrainDataset
        +build_inference_dataset(sequence_obj, gene_list) InferenceDataset
        +build_perturb_dataset(perturbations, perturb_mode, sequence_obj) PerturbationInferenceDataset
        +setup(stage)
        +predict_dataloader() DataLoader
    }
    
    class RegionDataModule {
        +accumulated_results: list
        +build_training_dataset(is_train) RegionDataset
        +build_inference_dataset(is_train, gene_list, gencode_obj) InferenceRegionDataset
        +setup(stage)
        +predict_dataloader() DataLoader
    }
    
    class RegionZarrDataModule {
        +build_training_dataset(is_train) RegionMotifDataset
        +build_inference_dataset(is_train, gene_list, gencode_obj) InferenceRegionMotifDataset
    }
    
    class MPRADataModule {
        +dataset_predict: MPRADataset
        +setup(stage)
        +predict_dataloader() DataLoader
    }
    
    RegionZarrDataModule --|> RegionDataModule
```

Sources: [get_model/run.py:566-733](), [get_model/run_region.py:39-114](), [get_model/run_region.py:403-420](), [get_model/run_mpra.py:21-44]()

### Task Classes for Specialized Analysis

The task module provides specialized classes for different types of genomic analysis workflows.

```mermaid
classDiagram
    class BaseTask {
        +cfg: BaseTaskConfig
        +gencode: Gencode
        +metadata: pd.DataFrame
        
        +load_metadata()
        +predict()
        +plot()
    }
    
    class MutationTask {
        +mutations: pd.DataFrame
        +wt_predictions: list
        +mut_predictions: list
        
        +load_mutation_file()
        +wt_dataloader(lm) DataLoader
        +mut_dataloader(lm) DataLoader
        +predict(lm)
        +plot()
    }
    
    BaseTask <|-- MutationTask
```

Sources: [get_model/task.py:29-89]()

## Inference Modes

### Standard Prediction

Standard prediction mode generates predictions for expression, ATAC-seq, or Hi-C data from input sequences.

```python
# Example configuration for standard prediction
task:
  test_mode: "predict"
  gene_list: "path/to/gene_list.txt"  # Optional: specific genes to predict
```

The `predict_step` method in `LitModel` handles this mode, calling `_shared_step` to generate predictions.

Sources: [get_model/run.py:284-289]()

### Perturbation Analysis

Perturbation analysis compares predictions between wild-type and mutated sequences to analyze the effect of genetic variations.

```mermaid
sequenceDiagram
    participant User
    participant TaskConfig
    participant LitModel
    participant PerturbationInferenceDataset
    participant BaseGETModel

    User->>TaskConfig: "Set test_mode='perturb'"
    User->>TaskConfig: "Configure mutations CSV path"
    User->>LitModel: "Call predict_step()"
    LitModel->>PerturbationInferenceDataset: "Load batch['WT'] and batch['MUT']"
    PerturbationInferenceDataset->>LitModel: "Return batched data"
    LitModel->>BaseGETModel: "Forward pass on input_wt"
    LitModel->>BaseGETModel: "Forward pass on input_mut"
    BaseGETModel->>LitModel: "Return output_wt, output_mut"
    LitModel->>User: "Return {'pred_wt', 'obs_wt', 'pred_mut', 'obs_mut'}"
```

The `perturb_step` method implements perturbation analysis:

| Step | Code Location | Action |
|------|---------------|--------|
| 1 | [get_model/run.py:307-308]() | Extract `batch_wt = batch["WT"]` and `batch_mut = batch["MUT"]` |
| 2 | [get_model/run.py:310-313]() | Get model inputs and run forward passes |
| 3 | [get_model/run.py:314-315]() | Process outputs with `model.before_loss()` |
| 4 | [get_model/run.py:316-321]() | Return dictionary with wild-type and mutant predictions |

```python
# Example configuration for perturbation analysis
task:
  test_mode: "perturb"
  mutations: "path/to/mutations.tsv"
```

Sources: [get_model/run.py:305-321](), [get_model/run_region.py:224-268]()

### Model Interpretation

Model interpretation calculates gradients/Jacobians to analyze model sensitivity and feature attribution using PyTorch's automatic differentiation.

```mermaid
flowchart TD
    subgraph interpret_step["interpret_step Method Flow"]
        setup_hooks["Register forward hooks with capture_target_tensor()"]
        enable_grad["Set input tensors requires_grad=True"]
        forward_pass["Forward pass through model"]
        jacobian_loop["Loop over target strands and output dimensions"]
        backward_pass["Call pred[target_name].backward(mask)"]
        capture_grads["Store layer.grad.detach().cpu().numpy()"]
        cleanup_hooks["Remove hooks with hook.remove()"]
        format_results["Convert to numpy with recursive_numpy()"]
    end
    
    setup_hooks --> enable_grad --> forward_pass --> jacobian_loop
    jacobian_loop --> backward_pass --> capture_grads
    capture_grads --> jacobian_loop
    jacobian_loop --> cleanup_hooks --> format_results
    
    subgraph inputs["Input Parameters"]
        batch_data["batch: dict"]
        layer_names_param["layer_names: List[str]"]
        focus_param["focus: int | np.ndarray"]
    end
    
    subgraph outputs["Return Values"]
        pred_numpy["pred: dict (numpy)"]
        obs_numpy["obs: dict (numpy)"]
        jacobians_dict["jacobians: dict[target][strand][layer]"]
        target_tensors["target_tensors: dict (embeddings)"]
    end
    
    inputs --> interpret_step --> outputs
```

The `interpret_step` method tracks gradients through specific model layers:

| Layer Type | Hook Behavior | Gradient Capture |
|------------|---------------|------------------|
| `region_embed` | [get_model/run.py:364-365]() | Full output tensor |
| `encoder.*` | [get_model/run.py:366-368]() | Position `1+focus` (account for CLS token) |
| Other layers | [get_model/run.py:369]() | Position `focus` |

```python
# Example configuration for model interpretation
task:
  test_mode: "interpret"
  layer_names: ["region_embed", "encoder.blocks.0", "encoder.blocks.11"]
```

Sources: [get_model/run.py:351-434](), [get_model/run_region.py:272-305]()

### Combined Perturbation and Interpretation

This mode combines perturbation analysis with interpretation, allowing comparison of feature importance between wild-type and mutated sequences.

```python
# Example configuration for combined perturbation and interpretation
task:
  test_mode: "perturb_interpret"
  layer_names: ["region_embed", "encoder.blocks.0"]
  mutations: "path/to/mutations.tsv"
```

Sources: [get_model/run.py:323-349]()

## Setting Up Inference

### Configuration

Inference is configured through a hierarchical configuration system based on Hydra. The main parameters related to inference are defined in the `TaskConfig` class:

```python
@dataclass
class TaskConfig:
    test_mode: str = "predict"  # Inference mode
    gene_list: str | None = None  # Optional: specific genes to predict
    layer_names: list = field(default_factory=lambda: ["atac_attention"])  # Layers for interpretation
    mutations: str | None = None  # Path to mutations file for perturbation
```

Sources: [get_model/config/config.py:336-350]()

### Loading Models for Inference

The `get_model()` method in `LitModel` handles checkpoint loading with support for various scenarios:

```mermaid
flowchart TD
    start["instantiate(self.cfg.model)"]
    check_main["cfg.finetune.checkpoint is not None?"]
    load_main["load_checkpoint() + extract_state_dict()"]
    check_lora["Checkpoint contains LoRA params?"]
    check_use_lora["cfg.finetune.use_lora?"]
    add_lora["add_lora_by_name()"]
    load_state["load_state_dict()"]
    additional["Load additional_checkpoints"]
    freeze["model.freeze_layers()"]
    
    start --> check_main
    check_main -->|Yes| load_main
    check_main -->|No| additional
    load_main --> check_lora
    check_lora -->|Yes| check_use_lora
    check_lora -->|No| check_use_lora
    check_use_lora -->|Yes| add_lora
    check_use_lora -->|No| load_state
    add_lora --> load_state
    load_state --> additional
    additional --> freeze
```

Checkpoint loading supports multiple scenarios:

| Scenario | Checkpoint State | Configuration | Action |
|----------|------------------|---------------|--------|
| LoRA + LoRA | Has `lora` keys | `use_lora=True` | [get_model/run.py:136-142]() - Load with LoRA |
| LoRA + Standard | Has `lora` keys | `use_lora=False` | [get_model/run.py:144-149]() - Raise error |
| Standard + LoRA | No `lora` keys | `use_lora=True` | [get_model/run.py:151-160]() - Add LoRA to base |
| Standard + Standard | No `lora` keys | `use_lora=False` | [get_model/run.py:162-164]() - Standard load |

The system also supports loading additional checkpoints and LoRA-specific checkpoints based on the training stage.

Sources: [get_model/run.py:115-165](), [get_model/run_region.py:307-357](), [get_model/utils.py:147-168]()

## Running Inference

The main execution flow for inference is defined in the `run_shared` function and orchestrated through PyTorch Lightning:

```mermaid
flowchart TD
    run_config["run_zarr/run"]
    create_model["Create LitModel"]
    create_dm["Create DataModule"]
    setup_trainer["Setup Lightning Trainer"]
    run_inference["Run predict()"]
    process_results["Process Results"]
    
    run_config --> create_model
    run_config --> create_dm
    create_model --> setup_trainer
    create_dm --> setup_trainer
    setup_trainer --> run_inference
    run_inference --> process_results
```

To run inference:

1. Configure your inference task with appropriate parameters
2. Instantiate model and data module
3. Call `run_shared` or Lightning's predict method
4. Process the returned results

```python
# Simplified inference execution
model = LitModel(cfg)
dm = GETDataModule(cfg)
model.dm = dm
trainer = setup_trainer(cfg)
predictions = trainer.predict(model, datamodule=dm)
```

Sources: [get_model/run.py:736-748](), [get_model/run.py:751-757](), [get_model/run_region.py:423-438]()

## Processing and Saving Results

### Result Format

The structure of inference results depends on the inference mode and is handled by specific methods in the Lightning modules:

| Inference Mode | Method | Result Structure | Data Types |
|---------------|--------|------------------|------------|
| `predict` | `predict_step()` | `(pred, obs)` tuple | `dict[str, torch.Tensor]` |
| `perturb` | `perturb_step()` | Single dict | `{'pred_wt', 'obs_wt', 'pred_mut', 'obs_mut'}` |
| `interpret` | `interpret_step()` | 4-tuple | `(pred, obs, jacobians, target_tensors)` |
| `perturb_interpret` | `perturb_interpret_step()` | Single dict | Combined WT/MUT with jacobians and embeddings |

### Batch Accumulation and Zarr Storage

For memory-efficient processing of large inference jobs, the system accumulates results and saves them in batches:

```mermaid
flowchart TD
    predict_step["predict_step() returns result"]
    accumulate["self.accumulated_results.append(result)"]
    check_batch["len(accumulated_results) >= 100?"]
    save_batch["_save_accumulated_results()"]
    continue["Continue processing"]
    epoch_end["on_predict_epoch_end()"]
    final_save["Save remaining results"]
    
    predict_step --> accumulate
    accumulate --> check_batch
    check_batch -->|Yes| save_batch
    check_batch -->|No| continue
    save_batch --> continue
    continue --> predict_step
    epoch_end --> final_save
```

The `_save_accumulated_results()` method implements efficient Zarr storage:

| Step | Code Location | Action |
|------|---------------|--------|
| 1 | [get_model/run.py:441-442]() | Generate zarr path with celltype and run info |
| 2 | [get_model/run.py:450]() | Concatenate accumulated results with `recursive_concat_numpy()` |
| 3 | [get_model/run.py:454-457]() | Format string arrays for gene names and chromosomes |
| 4 | [get_model/run.py:459-461]() | Save to Zarr with compression using `recursive_save_to_zarr()` |
| 5 | [get_model/run.py:464-465]() | Clear memory and force garbage collection |

### Region-Specific Result Processing

`RegionLitModel` provides specialized result processing for genomic region analysis:

- **Inference mode**: Saves results as CSV with gene-level predictions [get_model/run_region.py:184-223]()
- **Perturbation mode**: Tracks mutation effects on gene expression [get_model/run_region.py:224-268]()
- **Interpretation mode**: Accumulates gradients and embeddings for batch processing [get_model/run_region.py:272-305]()

Sources: [get_model/run.py:436-475](), [get_model/run_region.py:183-305](), [get_model/utils.py:258-312]()

## Special Inference Modes

### Region-Specific Inference

For region-based genomic analysis, the system provides specialized classes:
- `RegionLitModel` extends `LitModel` with region-specific functionality
- `RegionDataModule` and `RegionZarrDataModule` handle region-specific data

Region-specific inference focuses on specific genomic regions and can track metrics for transcription start sites (TSS).

Sources: [get_model/run_region.py:117-400](), [get_model/run_region.py:39-114]()

### MPRA Inference

For Massively Parallel Reporter Assay (MPRA) experiments, the system provides specialized classes and functions:

```mermaid
classDiagram
    class MPRALitModel {
        +predict_step(batch, batch_idx) dict
    }
    
    class MPRADataModule {
        +dataset_predict: MPRADataset
        +setup(stage)
        +predict_dataloader() DataLoader
    }
    
    class MPRAFunctions {
        <<utility>>
        +save_mpra_data(predictions, cfg, dm)
        +load_get_data(path, data_type, promoter_only, repeats) DataFrame
    }
    
    MPRALitModel --> MPRADataModule : uses
    MPRAFunctions --> MPRADataModule : processes
```

**MPRA Workflow**:

| Step | Function | Purpose |
|------|----------|---------|
| 1 | `MPRADataModule.setup()` | [get_model/run_mpra.py:26-36]() - Load MPRA dataset |
| 2 | `MPRALitModel.predict_step()` | [get_model/run_mpra.py:50-52]() - Generate predictions |
| 3 | `save_mpra_data()` | [get_model/run_mpra.py:54-96]() - Save chunked results to Zarr |
| 4 | `load_get_data()` | [get_model/run_mpra.py:98-135]() - Load and process saved results |

The `save_mpra_data()` function handles large MPRA datasets by:
- Reshaping predictions to match original structure
- Saving in chunks to manage memory usage
- Creating Zarr archives with compression
- Associating predictions with MPRA metadata

Sources: [get_model/run_mpra.py:21-148]()

## Using Results for Further Analysis

Inference results can be used for various downstream analyses:

1. **Expression Profile Analysis**: Compare predicted vs. observed gene expression
2. **Mutation Impact Assessment**: Evaluate the effect of genetic variants on expression
3. **Feature Attribution**: Use Jacobians to understand model decisions
4. **Regulatory Element Discovery**: Identify DNA regions important for gene regulation

The Zarr-formatted results can be loaded for further analysis in Python or exported to other formats.

Sources: [get_model/utils.py:255-343]()

## Example Usage

Here's a typical workflow for running inference:

1. Configure your inference task:
```python
# Example configuration
config = {
    "stage": "predict",
    "task": {
        "test_mode": "interpret",
        "gene_list": "genes_of_interest.txt",
        "layer_names": ["region_embed", "encoder.blocks.0", "encoder.blocks.11"]
    },
    "model": { ... },
    "finetune": {
        "checkpoint": "path/to/model_checkpoint.ckpt"
    },
    # Other configuration parameters
}
```

2. Run the inference:
```python
from get_model.run import run_zarr
from get_model.config.config import load_config_from_yaml

cfg = load_config_from_yaml("config.yaml")
run_zarr(cfg)
```

3. Analyze the results:
```python
import zarr
from get_model.utils import recursive_print_shape

# Load and explore results
result_path = f"{cfg.machine.output_dir}/{cfg.run.project_name}/{cfg.run.run_name}/{cfg.dataset.leave_out_celltypes}.zarr"
results = zarr.open(result_path, mode="r")
recursive_print_shape(result_path)
```

Sources: [get_model/run.py:751-757](), [get_model/run_region.py:423-438](), [get_model/utils.py:345-351]()

---