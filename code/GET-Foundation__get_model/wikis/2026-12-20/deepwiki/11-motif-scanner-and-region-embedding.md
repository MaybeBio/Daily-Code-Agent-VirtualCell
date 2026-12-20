# Motif Scanner and Region Embedding

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/model/GETRegionFinetune.yaml](get_model/config/model/GETRegionFinetune.yaml)
- [get_model/config/model/GETRegionFinetuneHiC.yaml](get_model/config/model/GETRegionFinetuneHiC.yaml)
- [get_model/config/model/GETRegionPretrain.yaml](get_model/config/model/GETRegionPretrain.yaml)
- [get_model/model/modules.py](get_model/model/modules.py)
- [get_model/model/motif.py](get_model/model/motif.py)
- [get_model/model/transformer.py](get_model/model/transformer.py)

</details>



## Purpose and Scope

This page documents the Motif Scanner and Region Embedding components of the GET (Genomic Expression Transformer) Model. These components form the initial processing pipeline that transforms raw genomic sequences into feature-rich embeddings for the transformer model.

The Motif Scanner identifies potential transcription factor binding sites in DNA sequences using convolutional neural networks (CNNs) initialized with position weight matrices (PWMs). The Region Embedding then transforms these motif features into embeddings suitable for transformer-based processing.

For information about the transformer architecture that processes these embeddings, see [GET Transformer Architecture](#4.1). For details about the downstream components that use these embeddings, see [Task-Specific Heads](#4.3).

## Component Architecture

The motif scanner and region embedding pipeline consists of three main stages: motif scanning, pooling, and embedding projection.

```mermaid
flowchart TD
    subgraph Input["Input Data"]
        dna_seq["DNA Sequences<br/>(B, L, 4)"]
        atac_signal["ATAC Signal<br/>(B, L, 1)"]
        peak_info["Peak Boundaries<br/>(peak_split, n_peaks)"]
    end

    subgraph MotifStage["Motif Scanning Stage"]
        motif_scanner["MotifScanner<br/>(Conv1D + PWM)"]
        motif_features["Motif Features<br/>(B, L, num_motifs)"]
    end

    subgraph PoolingStage["Pooling Stage"]
        split_pool["SplitPool<br/>(Basic pooling)"]
        atac_pool["ATACSplitPool<br/>(ATAC integration)"]
        conv_pool["ConvPool<br/>(Dilated conv)"]
        pooled_features["Pooled Features<br/>(B, n_peaks, features)"]
    end

    subgraph EmbedStage["Embedding Stage"]
        region_embed["RegionEmbed<br/>(Linear projection)"]
        final_embed["Region Embeddings<br/>(B, n_peaks, embed_dim)"]
    end

    dna_seq --> motif_scanner
    motif_scanner --> motif_features
    
    motif_features --> split_pool
    motif_features --> atac_pool
    motif_features --> conv_pool
    atac_signal --> atac_pool
    peak_info --> split_pool
    peak_info --> atac_pool
    peak_info --> conv_pool
    
    split_pool --> pooled_features
    atac_pool --> pooled_features
    conv_pool --> pooled_features
    
    pooled_features --> region_embed
    region_embed --> final_embed
```

Sources: [get_model/model/modules.py:93-224](), [get_model/model/modules.py:494-571](), [get_model/model/modules.py:839-974](), [get_model/model/modules.py:722-811]()

## Motif Scanner

The MotifScanner is a CNN-based module that processes genomic sequences to identify motif occurrences using kernels derived from known DNA binding motifs.

### Implementation

The `MotifScanner` class is implemented in [get_model/model/modules.py:129-224]() with the following key components:

1. A `load_pwm_as_kernel` method [get_model/model/modules.py:177-195]() that:
   - Loads PWMs from a MEME format file using `parse_meme_file` from [get_model/model/motif.py:4-42]()
   - Constructs convolutional kernels from these PWMs
   - Optionally generates reverse complement kernels

2. A 1D convolutional network [get_model/model/modules.py:161-166]() with:
   - Input channels: 4 (representing A, C, G, T in one-hot encoding)
   - Output channels: number of motifs (default 637, or twice that with reverse complements)
   - Kernel size: 29 (standard motif length)
   - Padding: "same" to maintain sequence length

3. A `forward` method [get_model/model/modules.py:200-216]() that:
   - Applies the convolutional operation to scan input sequences
   - Combines forward and reverse complement scans if specified
   - Optionally normalizes the output features
   - Applies ReLU activation to identify positive matches

### Detailed Data Flow

```mermaid
flowchart TD
    subgraph Inputs
        dna["DNA Sequence<br/>(B, L, 4)"]
        meme["MEME File<br/>(PWM Database)"]
        stats["Motif Mean/Std<br/>(Optional)"]
    end

    subgraph Processing
        parser["parse_meme_file()"]
        kernels["PWM Kernels<br/>(N_motif, 4, 29)"]
        rev["Reverse Complements<br/>(Optional)"]
        conv["1D Convolution"]
        combine["Combine Forward/Reverse<br/>(Optional)"]
        normalize["Normalize Features<br/>(Optional)"]
        activate["ReLU Activation"]
    end

    dna --> |"Permute to<br/>(B, 4, L)"| conv
    meme --> parser
    parser --> kernels
    kernels --> rev
    kernels --> conv
    rev --> conv
    conv --> combine
    combine --> normalize
    stats --> normalize
    normalize --> activate
    activate --> output["Motif Features<br/>(B, L, N_motif)"]

    classDef inputNode fill:#f9f9f9,stroke:#333,stroke-width:1px
    class Inputs inputNode
```

Sources: [get_model/model/modules.py:129-224](), [get_model/model/motif.py:4-42]()

### Configuration

The `MotifScanner` is configured using the `MotifScannerConfig` class [get_model/model/modules.py:109-127]():

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `num_motif` | int | 637 | Number of motifs to scan |
| `include_reverse_complement` | bool | True | Whether to include reverse complement motifs |
| `bidirectional_except_ctcf` | bool | False | Whether to treat CTCF motifs specially |
| `motif_prior` | bool | True | Whether to initialize with PWM priors |
| `learnable` | bool | False | Whether motif kernels can be updated during training |
| `has_bias` | bool | True | Whether to include bias in the convolution |

Sources: [get_model/model/modules.py:109-127]()

## Pooling Mechanisms

The pooling stage aggregates sequence-level motif features into region-level representations. Different pooling strategies are available depending on the task and available data modalities.

### SplitPool

The `SplitPool` class [get_model/model/modules.py:494-571]() provides basic region-level pooling by splitting motif features according to genomic peak boundaries.

#### Implementation
- Splits input sequences based on `peak_split` boundaries that define genomic regions
- Applies pooling (mean, max, or sum) within each region
- Handles variable numbers of peaks per sample with padding

```mermaid
flowchart TD
    subgraph SplitPoolProcess["SplitPool Process"]
        input_seq["Motif Features<br/>(B, total_length, motif_dim)"]
        split_op["torch.split()<br/>by peak_split sizes"]
        chunks["Individual Peak Chunks"]
        pool_op["Pool within each chunk<br/>(mean/max/sum)"]
        stack_op["Stack and pad to max_n_peaks"]
        output_regions["Region Features<br/>(B, max_n_peaks, motif_dim)"]
    end
    
    input_seq --> split_op
    split_op --> chunks
    chunks --> pool_op
    pool_op --> stack_op
    stack_op --> output_regions
```

Sources: [get_model/model/modules.py:494-571]()

### ATACSplitPool

The `ATACSplitPool` class [get_model/model/modules.py:839-974]() integrates ATAC-seq chromatin accessibility data with motif features during pooling.

#### Architecture
1. **ATAC Processing**: Applies 1D convolution to ATAC signal with batch normalization
2. **Joint Processing**: Combines motif and ATAC features through joint convolution
3. **Multi-scale Pooling**: Uses `patch_pool` with stride 25 for downsampling
4. **Feature Combination**: Concatenates original motif features with joint features

```mermaid
flowchart TD
    subgraph ATACSplitPoolFlow["ATACSplitPool Processing Flow"]
        motif_in["Motif Features<br/>(B, L, motif_dim)"]
        atac_in["ATAC Signal<br/>(B, L, 1)"]
        
        atac_conv["ATAC Conv1D<br/>atac_kernel_num filters"]
        atac_bn["ATAC BatchNorm1d"]
        
        joint_cat["Concatenate<br/>motif + atac features"]
        joint_conv["Joint Conv1D<br/>joint_kernel_num filters"]
        joint_bn["Joint BatchNorm1d"]
        
        patch_pool["MaxPool1d<br/>kernel=25, stride=25"]
        
        motif_pool["Pool motif features<br/>by peak_split"]
        joint_pool["Pool joint features<br/>by peak_split"]
        
        final_cat["Concatenate<br/>motif + joint regions"]
        output_atac["Enhanced Region Features<br/>(B, n_peaks, motif_dim + joint_dim)"]
    end
    
    atac_in --> atac_conv
    atac_conv --> atac_bn
    
    motif_in --> joint_cat
    atac_bn --> joint_cat
    joint_cat --> joint_conv
    joint_conv --> joint_bn
    joint_bn --> patch_pool
    
    motif_in --> motif_pool
    patch_pool --> joint_pool
    
    motif_pool --> final_cat
    joint_pool --> final_cat
    final_cat --> output_atac
```

Sources: [get_model/model/modules.py:839-974]()

### ConvPool

The `ConvPool` class [get_model/model/modules.py:722-811]() applies dilated convolutions before pooling for enhanced feature processing.

#### Architecture
1. **Motif Projection**: Linear projection from motif dimension to hidden dimension
2. **Dilated Convolution Tower**: Series of dilated 1D convolutions with expanding receptive field
3. **Dual Output Heads**: 
   - Profile head: `aprofile_header` for generating accessibility profiles
   - Quantification head: `atpm_header` for aTPM (average Transcripts Per Million) values

```mermaid
flowchart LR
    subgraph ConvPoolArch["ConvPool Architecture"]
        motif_proj["motif_proj<br/>Linear(motif_dim, hidden_dim)"]
        dila_tower["dila_conv_tower<br/>DilatedConv1dBlock"]
        profile_head["aprofile_header<br/>Conv1d(hidden_dim, 1, 75)"]
        atpm_head["atpm_header<br/>Linear(hidden_dim, 1)"]
        
        input_motifs["Motif Features"] --> motif_proj
        motif_proj --> dila_tower
        dila_tower --> profile_head
        dila_tower --> atpm_head
        
        profile_head --> profiles["Peak Profiles"]
        atpm_head --> atpms["Peak aTPMs"]
    end
```

Sources: [get_model/model/modules.py:722-811](), [get_model/model/modules.py:674-700]()

### Pooling Configuration

Each pooling mechanism is configured through its respective config class:

| Pooling Type | Config Class | Key Parameters |
|--------------|--------------|----------------|
| `SplitPool` | `SplitPoolConfig` | `pool_method` ("mean", "max", "sum") |
| `ATACSplitPool` | `ATACSplitPoolConfig` | `atac_kernel_num` (161), `joint_kernel_num` (161), `binary_atac` |
| `ConvPool` | `ConvPoolConfig` | `hidden_dim` (256), `n_dil_layers` (7), `profile_kernel_size` (75) |

Sources: [get_model/model/modules.py:483-491](), [get_model/model/modules.py:814-836](), [get_model/model/modules.py:703-720]()

## Region Embedding

The `RegionEmbed` class [get_model/model/modules.py:93-106]() provides the final linear projection from pooled features to transformer-ready embeddings.

### Implementation

The implementation is a simple linear transformation:
- Takes pooled region features of shape `(batch_size, n_regions, num_features)`
- Projects to embeddings of shape `(batch_size, n_regions, embed_dim)`
- Serves as the interface between feature extraction and transformer processing

```mermaid
flowchart LR
    subgraph RegionEmbedImpl["RegionEmbed Implementation"]
        pooled_input["Pooled Features<br/>(B, n_regions, num_features)"]
        linear_layer["nn.Linear<br/>(num_features → embed_dim)"]
        embed_output["Region Embeddings<br/>(B, n_regions, embed_dim)"]
        
        pooled_input --> linear_layer
        linear_layer --> embed_output
    end
```

### Configuration

The `RegionEmbedConfig` class [get_model/model/modules.py:81-91]():

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `num_features` | int | 800 | Input feature dimension (post-pooling) |
| `embed_dim` | int | 768 | Output embedding dimension for transformer |

Sources: [get_model/model/modules.py:93-106](), [get_model/model/modules.py:81-91]()

## Integration in GET Model Architecture

The motif scanner, pooling mechanisms, and region embedding form a complete feature extraction pipeline that processes raw genomic data into transformer-ready representations.

### Complete Processing Pipeline

```mermaid
flowchart TD
    subgraph DataInput["Data Input Layer"]
        zarr_data["Zarr Data Storage"]
        dna_sequences["DNA Sequences<br/>(one-hot encoded)"]
        atac_data["ATAC-seq Data<br/>(accessibility signals)"]
        peak_boundaries["Peak Boundaries<br/>(genomic coordinates)"]
    end
    
    subgraph FeatureExtraction["Feature Extraction Pipeline"]
        motif_scanner["MotifScanner<br/>Conv1D with PWM kernels"]
        
        pooling_layer["Pooling Layer"]
        split_pool_mod["SplitPool"]
        atac_split_pool_mod["ATACSplitPool"] 
        conv_pool_mod["ConvPool"]
        
        region_embed_mod["RegionEmbed<br/>Linear projection"]
    end
    
    subgraph TransformerProcessing["Transformer Processing"]
        get_transformer["GETTransformer<br/>Multi-head attention"]
        task_heads["Task-Specific Heads"]
    end
    
    subgraph ModelOutputs["Model Outputs"]
        expression_pred["Expression Head<br/>Gene expression levels"]
        atac_pred["ATAC Head<br/>Chromatin accessibility"]
        hic_pred["HiC Head<br/>Chromatin interactions"]
        mask_pred["Mask Head<br/>Self-supervised tasks"]
    end
    
    dna_sequences --> motif_scanner
    motif_scanner --> pooling_layer
    
    pooling_layer --> split_pool_mod
    pooling_layer --> atac_split_pool_mod
    pooling_layer --> conv_pool_mod
    
    atac_data --> atac_split_pool_mod
    peak_boundaries --> split_pool_mod
    peak_boundaries --> atac_split_pool_mod
    peak_boundaries --> conv_pool_mod
    
    split_pool_mod --> region_embed_mod
    atac_split_pool_mod --> region_embed_mod
    conv_pool_mod --> region_embed_mod
    
    region_embed_mod --> get_transformer
    get_transformer --> task_heads
    
    task_heads --> expression_pred
    task_heads --> atac_pred
    task_heads --> hic_pred
    task_heads --> mask_pred
```

### Model Variant Integration

Different GET model variants utilize different combinations of these components:

| Model Variant | MotifScanner | Pooling Strategy | RegionEmbed | Primary Use Case |
|---------------|--------------|------------------|-------------|------------------|
| `GETRegionPretrain` | ✓ | `SplitPool` | ✓ | Self-supervised pretraining |
| `GETRegionFinetune` | ✓ | `SplitPool` | ✓ | Gene expression prediction |
| `GETRegionFinetuneHiC` | ✓ | `SplitPool` | ✓ | Chromatin interaction prediction |
| `GETChrombpNet` | ✓ | `ConvPool` | - | ATAC-seq profile prediction |
| ATAC-enhanced variants | ✓ | `ATACSplitPool` | ✓ | Multi-modal predictions |

Sources: [get_model/config/model/GETRegionPretrain.yaml](), [get_model/config/model/GETRegionFinetune.yaml](), [get_model/config/model/GETRegionFinetuneHiC.yaml]()

## Usage in Model Variants

The Motif Scanner and Region Embedding components are used in different model variants with slight configuration variations:

### Pretraining

In `GETRegionPretrain` [get_model/config/model/GETRegionPretrain.yaml](), the components are configured for masked motif prediction:

```yaml
region_embed:
  num_features: ${model.cfg.num_motif}  # Typically 283
  embed_dim: ${model.cfg.embed_dim}     # Typically 768
```

### Finetuning for Expression

In `GETRegionFinetune` [get_model/config/model/GETRegionFinetune.yaml](), the components are adapted for gene expression prediction:

```yaml
region_embed:
  num_regions: ${model.cfg.num_regions} # Typically 900
  num_features: ${model.cfg.num_motif}  # Typically 283
  embed_dim: ${model.cfg.embed_dim}     # Typically 768
```

### Finetuning for Hi-C

In `GETRegionFinetuneHiC` [get_model/config/model/GETRegionFinetuneHiC.yaml](), the components are used with a specialized head for Hi-C prediction:

```yaml
region_embed:
  num_regions: ${model.cfg.num_regions} # Typically 900
  num_features: ${model.cfg.num_motif}  # Typically 283
  embed_dim: ${model.cfg.embed_dim}     # Typically 768
```

The embedding outputs feed into a transformer encoder followed by task-specific heads like `HiCHead` [get_model/model/modules.py:364-373]() which uses an `OuterProductMean` [get_model/model/modules.py:297-340]() to predict chromatin interactions.

Sources: [get_model/config/model/GETRegionPretrain.yaml](), [get_model/config/model/GETRegionFinetune.yaml](), [get_model/config/model/GETRegionFinetuneHiC.yaml]()

## Technical Details

### Motif Scanner Input Processing

1. DNA sequences come in as one-hot encoded tensors of shape `(batch_size, seq_length, 4)`
2. The data is permuted to `(batch_size, 4, seq_length)` for convolution [get_model/model/modules.py:201]()
3. After convolution, the shape becomes `(batch_size, num_motifs, seq_length)`
4. Finally, it's permuted back to `(batch_size, seq_length, num_motifs)` [get_model/model/modules.py:216]()

### Handling Reverse Complements

When `include_reverse_complement=True`:
1. The number of kernels doubles (original motifs + reverse complements)
2. If `bidirectional_except_ctcf=True`, CTCF motifs get special handling [get_model/model/modules.py:154-159]()
3. Forward and reverse complement scores are combined by addition [get_model/model/modules.py:212]()

### Normalization

The `normalize_motif` method [get_model/model/modules.py:197-198]() standardizes motif features using pre-computed means and standard deviations:

```python
def normalize_motif(self, x, motif_mean_std):
    return (x - motif_mean_std[:, 0, :].unsqueeze(1)) / motif_mean_std[:, 1, :].unsqueeze(1)
```

Sources: [get_model/model/modules.py:129-224]()

---