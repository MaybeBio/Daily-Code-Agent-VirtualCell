# Task-Specific Heads

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/model/GETRegionFinetune.yaml](get_model/config/model/GETRegionFinetune.yaml)
- [get_model/config/model/GETRegionFinetuneHiC.yaml](get_model/config/model/GETRegionFinetuneHiC.yaml)
- [get_model/config/model/GETRegionPretrain.yaml](get_model/config/model/GETRegionPretrain.yaml)
- [get_model/model/model.py](get_model/model/model.py)
- [get_model/model/motif.py](get_model/model/motif.py)
- [get_model/model/pooling.py](get_model/model/pooling.py)

</details>



Task-specific heads are the output layers that transform the learned representations from the GET transformer backbone into predictions for different genomic tasks. These heads enable the same foundation model to be adapted for various downstream applications including gene expression prediction, chromatin accessibility analysis, and chromosome contact mapping.

For information about the transformer backbone that feeds into these heads, see [GET Transformer Architecture](#4.1). For training and optimization of multi-task models, see [Model Optimization](#4.4).

## Architecture Overview

Task-specific heads in the GET model follow a consistent architectural pattern where transformer outputs are processed through specialized neural network modules to produce task-appropriate predictions.

```mermaid
graph TD
    subgraph "Transformer Backbone"
        TE["GETTransformer"] --> TO["Transformer Output<br/>(B, N, embed_dim)"]
    end
    
    subgraph "Task-Specific Heads"
        TO --> EH["ExpressionHead<br/>Gene Expression"]
        TO --> AH["ATACHead<br/>Chromatin Accessibility"] 
        TO --> HH["HiCHead<br/>Hi-C Contacts"]
        TO --> CMH["ContactMapHead<br/>Contact Maps"]
        TO --> MH["MaskHead<br/>Self-supervised"]
    end
    
    subgraph "Output Predictions"
        EH --> EP["Expression Predictions<br/>Softplus Activation"]
        AH --> AP["ATAC Predictions<br/>Softplus Activation"]
        HH --> HP["Hi-C Matrix<br/>Contact Probabilities"]
        CMH --> CMP["Contact Map<br/>Pairwise Interactions"]
        MH --> MP["Masked Token Reconstruction"]
    end
```

Sources: [get_model/model/model.py:13-20](), [get_model/model/model.py:407-430](), [get_model/model/model.py:456-470]()

## Head Implementation Patterns

All task-specific heads inherit from neural network modules and follow consistent initialization and activation patterns. The heads typically apply softplus activation for positive-valued predictions like expression levels and ATAC signals.

| Head Type | Input Shape | Output Shape | Activation | Primary Use Case |
|-----------|-------------|--------------|------------|------------------|
| `ExpressionHead` | (B, N, embed_dim) | (B, N, output_dim) | Softplus | Gene expression levels |
| `ATACHead` | (B, N, embed_dim) | (B, N, 1) | Softplus | Chromatin accessibility |
| `HiCHead` | (B, N, embed_dim) | (B, N, N) | Identity/Softplus | Contact frequencies |
| `ContactMapHead` | (B, N, N, embed_dim) | (B, 1, N, N) | Softplus | Pairwise contacts |
| `MaskHead` | (B, N, embed_dim) | (B, N, feature_dim) | Linear | Token reconstruction |

Sources: [get_model/model/model.py:407-430](), [get_model/model/model.py:456-470](), [get_model/model/model.py:709-730]()

## Expression Prediction Heads

The `ExpressionHead` is the most commonly used head for predicting gene expression levels from genomic regions. It processes transformer outputs through linear layers with softplus activation to ensure positive expression values.

```mermaid
graph LR
    subgraph "Expression Pipeline"
        TF["Transformer Features<br/>(B, N, 768)"] --> EH["ExpressionHead"]
        EH --> LN["Linear Layer<br/>768 → output_dim"]
        LN --> SP["F.softplus()"]
        SP --> EO["Expression Output<br/>(B, N, output_dim)"]
    end
    
    subgraph "Model Implementations"
        GF["GETFinetune"] --> EH
        GRF["GETRegionFinetune"] --> EH  
        GEFA["GETRegionFinetuneExpHiCABC"] --> EH
    end
```

The expression head is instantiated in multiple model variants:

- **GETFinetune**: Basic expression prediction model [get_model/model/model.py:400-430]()
- **GETRegionFinetune**: Region-based expression prediction [get_model/model/model.py:554-577]()
- **GETRegionFinetuneExpHiCABC**: Multi-task model with expression and contact prediction [get_model/model/model.py:822-872]()

Sources: [get_model/model/model.py:407](), [get_model/model/model.py:429](), [get_model/model/model.py:559](), [get_model/model/model.py:827]()

## ATAC-seq Accessibility Heads

The `ATACHead` predicts chromatin accessibility signals from transformer representations. It's primarily used in models that jointly predict expression and accessibility.

```mermaid
graph TD
    subgraph "ATAC Processing"
        AF["ATAC Features<br/>From ATACSplitPool"] --> AH["ATACHead"]
        AH --> ASP["F.softplus()"]
        ASP --> AO["ATAC Output<br/>Accessibility Score"]
    end
    
    subgraph "Integration"
        TF["Transformer Features"] --> EH["ExpressionHead"] 
        AF --> AH
        EH --> EXP["Expression Predictions"]
        AH --> ATAC["ATAC Predictions"]
    end
```

The `GETFinetuneGBM` model demonstrates multi-task learning by using both expression and ATAC heads:

```python
# Multi-task forward pass in GETFinetuneGBM
exp = F.softplus(self.head_exp(x))
atac = F.softplus(self.head_atac(x_original))
return exp, atac
```

Sources: [get_model/model/model.py:456-470](), [get_model/model/model.py:459](), [get_model/model/model.py:468-469]()

## Hi-C Contact Map Heads

Hi-C heads predict chromosome contact frequencies and spatial organization. The system includes multiple specialized heads for different contact map representations.

### HiCHead Architecture

```mermaid
graph TD
    subgraph "Hi-C Processing"
        RE["Region Embeddings<br/>(B, N, embed_dim)"] --> HH["HiCHead"]
        HH --> HD["Hidden Layers<br/>embed_dim → hidden_dim"]
        HD --> OL["Output Layer<br/>hidden_dim → 1"]
        OL --> CM["Contact Matrix<br/>(B, N, N)"]
    end
    
    subgraph "Contact Map Variants"
        CMH["ContactMapHead<br/>2D Convolutions"]
        DCH["DistanceContactHead<br/>Distance-based"]
        HH["HiCHead<br/>Standard"]
    end
```

### Specialized Contact Implementations

The system provides several contact map head implementations:

- **HiCHead**: Standard Hi-C contact prediction [get_model/model/model.py:709-735]()
- **ContactMapHead**: 2D convolutional approach for pairwise contacts [get_model/model/model.py:822-830]()
- **DistanceContactHead**: Distance-based contact modeling [get_model/model/model.py:749-806]()

The `DistanceContactMap` model uses simple 2D convolutions to predict contacts from distance matrices:

```python
# Distance-based contact prediction
def forward(self, distance_map):
    x = F.gelu(self.conv1(distance_map))
    x = F.gelu(self.conv2(x))
    x = self.conv3(x)
    hic = F.softplus(x)
    return hic
```

Sources: [get_model/model/model.py:714-729](), [get_model/model/model.py:749-772](), [get_model/model/model.py:767-772]()

## Self-Supervised Mask Heads

Mask heads enable self-supervised pretraining through masked token reconstruction. The `GETPretrain` model uses mask heads to learn representations by predicting masked genomic regions.

```mermaid
graph LR
    subgraph "Masked Pretraining"
        OR["Original Regions"] --> MT["Mask Token<br/>Learned Embedding"]
        MT --> TE["Transformer Encoder"]
        TE --> MH["head_mask<br/>Linear Layer"]
        MH --> PR["Predicted Regions"]
        OR --> MSE["MSE Loss"]
        PR --> MSE
    end
    
    subgraph "Masking Strategy"
        LM["loss_mask<br/>Boolean Tensor"] --> MW["Mask Weighting"]
        MW --> PR
    end
```

The masking mechanism in `GETPretrain`:

```python
# Mask token application
mask_token = self.mask_token.expand(B, N, -1)
w = loss_mask.type_as(mask_token)
x = x * (1 - w) + mask_token * w
```

Sources: [get_model/model/model.py:316-352](), [get_model/model/model.py:324-326](), [get_model/model/model.py:347-349]()

## Multi-Task Head Configurations

The GET system supports complex multi-task models that combine multiple heads for joint prediction of different genomic properties.

### GETRegionFinetuneExpHiCABC

This model demonstrates advanced multi-task architecture combining expression, Hi-C, and ABC (Activity-by-Contact) predictions:

```mermaid
graph TD
    subgraph "Multi-Task Architecture"
        RE["RegionEmbed"] --> TR["GETTransformerWithContactMap"]
        TR --> EH["ExpressionHead"]
        TR --> FDM["Fused Distance Map"]
        
        FDM --> PD["proj_distance<br/>Linear Layer"]
        PD --> HH["ContactMapHead<br/>hic_header"]
        PD --> AH["ContactMapHead<br/>abc_header"]
        
        EH --> EXP["Expression Predictions"]
        HH --> HIC["Hi-C Contact Map"]
        AH --> ABC["ABC Score Map"]
    end
    
    subgraph "Loss Components"
        EXP --> EL["Expression Loss"]
        HIC --> HL["Hi-C Loss"]
        ABC --> AL["ABC Loss"]
    end
```

The forward pass coordinates multiple predictions:

```python
# Multi-task forward in GETRegionFinetuneExpHiCABC
exp = nn.Softplus()(self.head_exp(x))
hic = self.hic_header(fused_distance_map).squeeze(1)
abc = self.abc_header(fused_distance_map).squeeze(1)
return exp, hic, abc
```

Sources: [get_model/model/model.py:822-872](), [get_model/model/model.py:867-872](), [get_model/model/model.py:874-904]()

## Head Configuration and Loss Integration

Task-specific heads integrate with the loss system through the `before_loss` method, which prepares predictions and targets for loss computation.

```mermaid
graph LR
    subgraph "Loss Preparation Pipeline"
        MO["Model Output"] --> BL["before_loss()"]
        BL --> PRED["pred: Dict[str, Tensor]"]
        BL --> OBS["obs: Dict[str, Tensor]"]
        
        PRED --> GL["GETLoss"]
        OBS --> GL
        GL --> WL["Weighted Loss Components"]
    end
    
    subgraph "Configuration"
        LC["LossConfig<br/>components & weights"] --> GL
        MC["MetricsConfig<br/>evaluation metrics"] --> RM["RegressionMetrics"]
    end
```

Example loss preparation for multi-task models:

```python
def before_loss(self, output, batch):
    pred = {'exp': output[0], 'atac': output[1]}
    obs = {'exp': batch['exp_label'], 'atac': batch['atpm'].unsqueeze(-1)}
    return pred, obs
```

Sources: [get_model/model/model.py:230-236](), [get_model/model/model.py:472-475](), [get_model/model/model.py:125-158]()

---