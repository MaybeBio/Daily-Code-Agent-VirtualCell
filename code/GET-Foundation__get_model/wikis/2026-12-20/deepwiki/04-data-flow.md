# Data Flow

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/config.py](get_model/config/config.py)
- [get_model/dataset/collate.py](get_model/dataset/collate.py)
- [get_model/dataset/zarr_dataset.py](get_model/dataset/zarr_dataset.py)
- [get_model/run.py](get_model/run.py)
- [get_model/run_mpra.py](get_model/run_mpra.py)
- [get_model/run_region.py](get_model/run_region.py)
- [get_model/utils.py](get_model/utils.py)

</details>



This document details the flow of data through the GET (Genomic Expression Transformer) Model system, from input data sources through processing to final predictions. It explains how genomic data is loaded, transformed, and processed through the model's components to generate predictions of gene expression and chromatin accessibility.

For information about the overall system architecture, see [System Components](#2.1).

## Overview of Data Flow

The GET Model follows a structured data processing pipeline that transforms raw genomic data into meaningful predictions. The system processes various types of genomic data, including DNA sequences, ATAC-seq measurements, RNA-seq expression data, and transcription factor motifs.

```mermaid
flowchart TD
    subgraph "Raw Data Sources"
        zarr_store["Zarr Archives"]
        genome_seq["genome_seq_zarr"]
        genome_motif["genome_motif_zarr"]
        insulation["Insulation Data"]
    end

    subgraph "Dataset Loading"
        zarr_store --> regionmotif["RegionMotifDataset"]
        genome_seq --> regionmotif
        genome_motif --> regionmotif
        zarr_store --> pretrain["PretrainDataset"]
        zarr_store --> inference["InferenceDataset"]
        inference --> perturb["PerturbationInferenceDataset"]
    end

    subgraph "Data Processing"
        regionmotif --> collate["get_rev_collate_fn"]
        pretrain --> collate
        inference --> collate
        perturb --> perturb_collate["get_perturb_collate_fn"]
    end

    subgraph "Model Pipeline"
        collate --> litmodel["LitModel"]
        perturb_collate --> litmodel
        litmodel --> baseget["BaseGETModel"]
        baseget --> output["Predictions"]
    end

    subgraph "Execution Modes"
        litmodel --> fit["fit stage"]
        litmodel --> validate["validate stage"]
        litmodel --> predict["predict stage"]
        predict --> interpret["interpret mode"]
        predict --> perturb_mode["perturb mode"]
    end
```

Sources: [get_model/dataset/zarr_dataset.py:1130-1400](), [get_model/dataset/collate.py:61-194](), [get_model/run.py:103-537](), [get_model/run.py:566-733]()

## Data Sources and Formats

The GET Model uses multiple data sources stored in Zarr format, a chunked, compressed array storage format well-suited for large genomic datasets.

### Primary Data Types

The system processes genomic data stored in Zarr format through several key data structures:

| Data Type | Storage Format | Key Classes | Role in Model |
|-----------|----------------|-------------|---------------|
| Peak Sequences | Zarr arrays (`sample_peak_sequence`) | `RegionMotifDataset` | Primary DNA sequence input |
| ATAC Tracks | Zarr arrays (`sample_track`) | `RegionMotifDataset` | Chromatin accessibility signal |
| Expression Labels | Zarr arrays (`exp_label`) | `PretrainDataset`, `InferenceDataset` | Prediction targets |
| Motif Features | Zarr arrays (`data` in RegionMotif) | `RegionMotif` class | Transcription factor motif scores |
| Peak Coordinates | Zarr arrays (`celltype_peaks`) | All dataset classes | Genomic region definitions |
| Gene Information | Zarr arrays (`gene_idx_info_*`) | `InferenceDataset` | Gene-centric analysis |

Sources: [get_model/dataset/zarr_dataset.py:880-954](), [get_model/dataset/zarr_dataset.py:1130-1200](), [get_model/dataset/zarr_dataset.py:1484-1550]()

## Dataset System

The dataset system is responsible for loading, processing, and preparing genomic data for the model.

### Zarr-Based Dataset Architecture

```mermaid
classDiagram
    class Dataset {
        <<PyTorch>>
        +__getitem__(index)
        +__len__()
    }
    
    class RegionMotif {
        +cfg: RegionMotifConfig
        +data: ndarray
        +peak_names: ndarray
        +motif_names: ndarray
        +atpm: ndarray
        +expression_positive: ndarray
        +tss: ndarray
        +_process_peaks()
        +_load_celltype_data()
    }
    
    class RegionMotifDataset {
        +region_motif: RegionMotif
        +sequence_obj: dict
        +n_peaks_upper_bound: int
        +mask_ratio: float
        +__getitem__(index)
        +__len__()
        +sample_regions()
    }
    
    class InferenceDataset {
        +gene_list: List[str]
        +gencode_obj: dict
        +mutations: DataFrame
        +available_genes: List[str]
        +gene_to_region_mapping: dict
        +__getitem__(index)
        +build_gene_to_region_mapping()
    }
    
    class PretrainDataset {
        +zarr_dirs: List[str]
        +mask_ratio: float
        +random_shift_peak: int
        +__getitem__(index)
        +sample_celltype_regions()
    }
    
    class PerturbationInferenceDataset {
        +base_dataset: InferenceDataset
        +perturbations: DataFrame
        +perturb_mode: str
        +__getitem__(index)
        +create_mutation()
    }
    
    Dataset <|-- RegionMotifDataset
    Dataset <|-- InferenceDataset  
    Dataset <|-- PretrainDataset
    InferenceDataset <|-- PerturbationInferenceDataset
    RegionMotifDataset --> RegionMotif
```

Sources: [get_model/dataset/zarr_dataset.py:880-954](), [get_model/dataset/zarr_dataset.py:1130-1400](), [get_model/dataset/zarr_dataset.py:1484-1750](), [get_model/dataset/zarr_dataset.py:1750-1850](), [get_model/dataset/zarr_dataset.py:1850-1900]()

The dataset classes provide the following functions:

1. **Data Loading**: Read data from Zarr stores
2. **Filtering**: Filter data by chromosomes, cell types
3. **Preprocessing**: Format data for model input
4. **Batching**: Prepare data in batches

Sources: [get_model/dataset/zarr_dataset.py:139-293](), [get_model/dataset/zarr_dataset.py:572-866](), [get_model/run_region.py:39-114]()

## Data Collation Process

Before being fed to the model, data from the dataset is collated into batches using specialized collation functions.

```mermaid
flowchart TD
    subgraph "Collation Process"
        direction LR
        input["Dataset Items"] --> batch_dict["batch_dict_list_to_dict()"]
        batch_dict --> process_sequences["Process Sequences"]
        batch_dict --> process_tracks["Process ATAC Tracks"]
        batch_dict --> process_peaks["Process Peaks"]
        batch_dict --> process_motifs["Process Motifs"]
        
        process_sequences --> |"Optional Reverse\nComplement"| processed["Processed Batch"]
        process_tracks --> processed
        process_peaks --> processed
        process_motifs --> processed
        
        processed --> |"Create Masks"| final["Final Batch"]
    end
    
    final --> model["Model Forward Pass"]
```

### Collation Functions

The collation process transforms individual dataset samples into model-ready batches:

```mermaid
flowchart TD
    batch_list["List[Dict]"] --> batch_dict["batch_dict_list_to_dict"]
    batch_dict --> process_track["Process sample_track"]
    batch_dict --> process_seq["Process sample_peak_sequence"]
    batch_dict --> process_peaks["Process celltype_peaks"]
    batch_dict --> process_meta["Process metadata"]
    
    process_track --> pad_resize["Resize & Pad to max length"]
    process_seq --> pad_resize
    pad_resize --> rev_comp["Optional Reverse Complement"]
    
    rev_comp --> create_masks["Create Masks"]
    process_peaks --> create_masks
    process_meta --> create_masks
    
    create_masks --> mask["mask (attention)"]
    create_masks --> loss_mask["loss_mask"]
    create_masks --> padding_mask["padding_mask"]
    
    mask --> final_batch["Final Batch Dict"]
    loss_mask --> final_batch
    padding_mask --> final_batch
```

Key functions in the collation process:

- **`get_rev_collate_fn`** [get_model/dataset/collate.py:61-185](): Main collation function that:
  - Converts list of dicts to dict of batched tensors using `batch_dict_list_to_dict`
  - Resizes sparse matrices (`sample_track`, `sample_peak_sequence`) to maximum length
  - Applies optional reverse complement augmentation via `rev_comp()`
  - Creates three types of masks using `get_mask_pos()` and `get_padding_pos()`

- **`get_perturb_collate_fn`** [get_model/dataset/collate.py:188-194](): Special collation for mutation analysis:
  - Separates WT and MUT samples from perturbation batch
  - Applies `get_rev_collate_fn` to each separately
  - Returns `{'WT': WT_batch, 'MUT': MUT_batch}` structure

Sources: [get_model/dataset/collate.py:52-58](), [get_model/dataset/collate.py:61-185](), [get_model/dataset/collate.py:188-194](), [get_model/dataset/zarr_dataset.py:57-68]()

## Model Data Flow

Within the model, data flows through several components in sequence:

### Model Forward Pass Data Flow

```mermaid
flowchart TD
    batch["Collated Batch"] --> get_input["model.get_input()"]
    get_input --> input_dict["Input Dictionary"]
    
    subgraph "BaseGETModel Forward Pass"
        input_dict --> |"sample_peak_sequence"| motif_scanner["MotifScanner"]
        input_dict --> |"sample_track"| motif_scanner
        
        motif_scanner --> |"motif_features"| pooling["Pooling Layer"]
        pooling --> |"pooled_regions"| region_embed["RegionEmbed"]
        region_embed --> |"embedded_regions"| encoder["GETTransformer"]
        encoder --> |"encoded_features"| task_heads["Task-Specific Heads"]
    end
    
    subgraph "Task Heads"
        task_heads --> exp_head["ExpressionHead"]
        task_heads --> atac_head["ATACHead"] 
        task_heads --> hic_head["HiCHead"]
        task_heads --> mask_head["MaskHead"]
    end
    
    exp_head --> output["Output Dictionary"]
    atac_head --> output
    hic_head --> output
    mask_head --> output
    
    output --> before_loss["model.before_loss()"]
    before_loss --> pred["Predictions"]
    before_loss --> obs["Observations"]
```

Data transformations at each stage:

1. **`get_input()`**: Extracts relevant keys from batch for model forward pass
2. **`MotifScanner`**: Convolves motif PWMs over `sample_peak_sequence` 
3. **Pooling**: `SplitPool`, `ATACSplitPool`, or `ConvPool` reduces sequence length
4. **`RegionEmbed`**: Projects pooled features to model dimension
5. **`GETTransformer`**: Self-attention across genomic regions with positional encoding
6. **Task Heads**: Generate task-specific predictions from encoded features
7. **`before_loss()`**: Formats model outputs into prediction/observation pairs

Sources: [get_model/run.py:207-208](), [get_model/run.py:211-213]()

### Key Model Components and Data Transformations

1. **MotifScanner**:
   - Input: DNA sequence (one-hot encoded)
   - Process: Convolves position weight matrices (PWMs) over the sequence
   - Output: Motif features for each position

2. **ATACSplitPool**:
   - Input: Motif features and ATAC-seq signal
   - Process: Pools features across genomic regions
   - Output: Region-level features incorporating ATAC signal

3. **RegionEmbed**:
   - Input: Pooled region features
   - Process: Embeds regions into a continuous representation
   - Output: Embedded region vectors

4. **GETTransformer**:
   - Input: Embedded regions
   - Process: Self-attention across regions
   - Output: Contextually encoded region representations

5. **Task-Specific Heads**:
   - Input: Encoded region representations
   - Process: Task-specific transformations
   - Output: Predictions (expression, ATAC, Hi-C)

Sources: [get_model/model/model.py:316-371](), [get_model/model/model.py:400-447](), [get_model/model/pooling.py:23-61](), [get_model/model/pooling.py:274-390]()

## Training and Inference Flow

The training and inference process is managed by the `LitModel` class using PyTorch Lightning.

### LitModel Training and Inference Pipeline

```mermaid
flowchart TD
    subgraph "GETDataModule"
        pretrain_ds["PretrainDataset"]
        inference_ds["InferenceDataset"] 
        perturb_ds["PerturbationInferenceDataset"]
        
        pretrain_ds --> train_dl["train_dataloader"]
        pretrain_ds --> val_dl["val_dataloader"] 
        inference_ds --> predict_dl["predict_dataloader"]
        perturb_ds --> predict_dl
        
        train_dl --> |"get_rev_collate_fn"| batches
        val_dl --> |"get_rev_collate_fn"| batches
        predict_dl --> |"get_rev_collate_fn or get_perturb_collate_fn"| batches
    end
    
    batches --> litmodel["LitModel"]
    
    subgraph "LitModel Execution"
        litmodel --> shared_step["_shared_step()"]
        shared_step --> get_input["model.get_input()"]
        get_input --> forward["forward()"]
        forward --> before_loss["model.before_loss()"]
        before_loss --> loss_calc["loss calculation"]
        before_loss --> metrics_calc["metrics calculation"]
    end
    
    subgraph "Stage-Specific Methods"
        shared_step --> training_step["training_step()"]
        shared_step --> validation_step["validation_step()"]
        shared_step --> predict_step["predict_step()"]
        
        predict_step --> predict_mode["predict mode"]
        predict_step --> interpret_mode["interpret mode"]
        predict_step --> perturb_mode["perturb mode"]
        predict_step --> perturb_interpret["perturb_interpret mode"]
    end
    
    subgraph "Specialized Prediction Flows"
        interpret_mode --> interpret_step["interpret_step()"]
        perturb_mode --> perturb_step["perturb_step()"]  
        perturb_interpret --> perturb_interpret_step["perturb_interpret_step()"]
    end
```

**Key Methods in `LitModel`**:

- **`_shared_step()`** [get_model/run.py:210-224](): Common logic for all training stages
- **`predict_step()`** [get_model/run.py:284-304](): Routes to different prediction modes based on `cfg.task.test_mode`
- **`interpret_step()`** [get_model/run.py:351-434](): Captures gradients and embeddings for interpretation
- **`perturb_step()`** [get_model/run.py:305-321](): Processes WT/MUT pairs for mutation effect analysis

Sources: [get_model/run.py:566-733](), [get_model/run.py:103-537](), [get_model/run.py:284-434]()

### Data Flow in Different Modes

1. **Training (Fit) Mode**:
   - Data flows through the model
   - Loss is calculated and backpropagated
   - Optimizer updates model parameters

2. **Validation Mode**:
   - Data flows through the model
   - Metrics are calculated without backpropagation

3. **Prediction Mode**:
   - Data flows through the model
   - Predictions are saved or returned

4. **Interpretation Mode**:
   - Data flows through the model
   - Gradients are computed with respect to inputs
   - Jacobians and embeddings are saved for analysis

5. **Perturbation Mode**:
   - Both wild-type and mutant data flow through the model
   - Predictions are compared

Sources: [get_model/run.py:103-345](), [get_model/run.py:384-471](), [get_model/run_region.py:117-182]()

## Special Data Processing

### Perturbation Analysis

For perturbation analysis, the system processes paired wild-type and mutant genomic sequences. This flow is handled by special collation functions and prediction steps:

```mermaid
flowchart LR
    dataset["PerturbationInferenceDataset"] --> |"load"| collate["get_perturb_collate_fn"]
    collate --> |"WT batch"| model_wt["Model Forward (WT)"]
    collate --> |"MUT batch"| model_mut["Model Forward (MUT)"]
    model_wt --> compare["Comparison"]
    model_mut --> compare
    compare --> results["Perturbation Effect"]
```

The system:
1. Loads wild-type (WT) and mutant (MUT) versions of the same genomic regions
2. Processes both through the model
3. Compares predictions to quantify the effect of the mutation

Sources: [get_model/run.py:285-321](), [get_model/dataset/collate.py:188-194]()

### Model Interpretation Pipeline

The interpretation system computes gradients with respect to intermediate layer activations to understand model behavior:

```mermaid
flowchart TD
    batch["Input Batch"] --> register_hooks["Register Forward Hooks"]
    register_hooks --> hook_layers["Hook Target Layers"]
    
    subgraph "Target Layers"
        hook_layers --> region_embed_hook["region_embed hook"]
        hook_layers --> encoder_hook["encoder.* hooks"]
        hook_layers --> other_hooks["Other layer hooks"]
    end
    
    region_embed_hook --> forward_pass["Forward Pass"]
    encoder_hook --> forward_pass
    other_hooks --> forward_pass
    
    forward_pass --> capture_tensors["Capture target_tensors"]
    capture_tensors --> select_focus["Select Focus Position"]
    
    subgraph "Gradient Computation"
        select_focus --> strand_loop["Loop over strands"]
        strand_loop --> create_mask["Create gradient mask"]
        create_mask --> backward["Backward pass"]
        backward --> collect_grads["Collect gradients"]
    end
    
    collect_grads --> cleanup["Remove hooks"]
    cleanup --> save_results["Save Jacobians & Embeddings"]
    
    subgraph "Output Structures"
        save_results --> jacobians["jacobians[target][strand][layer]"]
        save_results --> embeddings["target_tensors dict"]
    end
```

**Key Components**:

- **Hook Registration**: `capture_target_tensor()` closures capture activations at specified layers
- **Focus Selection**: Gradients computed w.r.t. specific genomic positions (TSS, center peak)
- **Strand-wise Analysis**: Separate gradient computation for forward/reverse strand predictions
- **Layer Targeting**: Configurable via `cfg.task.layer_names` (e.g., `["region_embed", "encoder.0"]`)

The `interpret_step()` method [get_model/run.py:351-434]() manages this pipeline and handles batch accumulation for memory efficiency.

Sources: [get_model/run.py:351-434](), [get_model/run_region.py:272-305](), [get_model/run.py:436-471]()

## Summary

The data flow in the GET Model system follows a structured pipeline from raw genomic data to predictions:

1. **Data Loading**: Zarr-stored genomic data is loaded by dataset classes
2. **Data Collation**: Individual samples are batched and preprocessed
3. **Feature Extraction**: MotifScanner extracts motif features from sequences
4. **Region Processing**: ATACSplitPool and RegionEmbed process region-level features
5. **Contextual Encoding**: GETTransformer encodes contextual relationships
6. **Prediction Generation**: Task-specific heads generate predictions
7. **Training/Inference Processing**: LitModel manages different execution modes

This data flow enables the GET Model to learn complex relationships between genomic features and gene expression, providing a powerful tool for genomic analysis.

Sources: [get_model/run_zarr.py:423-438](), [get_model/run.py:736-757]()

---