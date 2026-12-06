# Utilities and Model Management

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [utils.py](utils.py)

</details>



The utilities and model management module provides essential helper functions for loading, configuring, and managing UniCure models throughout their lifecycle. This system handles model instantiation, state loading, data preprocessing, parameter management, and reproducibility controls. For information about the core model architectures themselves, see [Model Architectures](#4.1). For details about the training workflows that use these utilities, see [Training Workflows](#5.2).

## Model Loading Infrastructure

The UniCure system implements a comprehensive model loading framework that supports multiple model variants and fine-tuning stages. The system provides specialized loaders for each model type and training stage.

### Core Model Loaders

```mermaid
graph TB
    subgraph "Foundation Models"
        A["load_uce_pretrained_model()"] --> B["UCE_MHAttenLoRA"]
        C["TransformerModel"] --> A
    end
    
    subgraph "Base UniCure Models"
        D["load_UniCure_pretrained_model()"] --> E["UniCure"]
        E --> F["load_stage1_model()"]
        B --> E
    end
    
    subgraph "Fine-tuned Variants"
        G["load_UniCureFTsc()"] --> H["UniCureFTsc"]
        I["load_UniCureFTtahoe()"] --> J["UniCureFTtahoe"]
        K["load_UniCureFT()"] --> L["UniCureFT"]
        M["load_UniCureFT2()"] --> N["UniCureFT2"]
        E --> G
        E --> I
        E --> K
        E --> M
    end
    
    subgraph "Pretrained Loaders"
        O["load_UniCurePretrainsc()"] --> H
        P["load_UniCurePretrainsc4()"] --> J
        Q["load_UniCureFTsc4()"] --> J
    end
```

**Sources:** [utils.py:142-189](), [utils.py:191-303]()

The model loading system follows a hierarchical pattern where foundation models are loaded first, then wrapped in UniCure variants, and finally extended with fine-tuning layers. Each loader function handles specific model configurations and state loading requirements.

### Model State Management

```mermaid
flowchart LR
    subgraph "State Loading Process"
        A["torch.load(path)"] --> B["pretrained_state_dict"]
        B --> C["model.load_state_dict()"]
        C --> D["strict=False"]
        D --> E["Missing/Unexpected Keys"]
    end
    
    subgraph "Parameter Control"
        F["param.requires_grad = False"] --> G["Frozen Parameters"]
        H["get_trainable_parameters()"] --> I["Active Parameters"]
    end
    
    subgraph "LoRA Integration"
        J["UCE_MHAttenLoRA.target_layer_indices"] --> K["Target Layers [23-33]"]
        K --> L["UCE_MHAttenLoRA.from_module()"]
        L --> M["rank=32"]
    end
```

**Sources:** [utils.py:134-139](), [utils.py:306-307](), [utils.py:163-164]()

The system uses PyTorch's state dictionary loading with `strict=False` to handle model variations and missing keys. Parameter freezing and LoRA integration are managed through specific utility functions that control which parameters remain trainable during fine-tuning.

## Data Splitting and Management

The data management utilities handle the complex task of splitting biological datasets while maintaining proper experimental design principles.

### Data Pair Generation

| Function | Purpose | Data Structure |
|----------|---------|----------------|
| `data_pairs_split` | Single drug perturbations | `(cell_type, drug_name, drug_dose)` |
| `tahoe_data_pairs_split` | Tahoe dataset specific | `(cell_type, drug_name, drug_dose)` |
| `multi_data_pairs_split` | Multi-drug combinations | `(cell_type, drug1_name, drug1_dose, drug2_name, drug2_dose)` |

**Sources:** [utils.py:322-363](), [utils.py:366-397](), [utils.py:400-441]()

### Split Caching System

```mermaid
flowchart TD
    subgraph "Split Generation Flow"
        A["Cell Types + Drugs + Doses"] --> B["itertools.product()"]
        B --> C["Filter by data_grouped.groups"]
        C --> D["train_test_split()"]
        D --> E["80% Train / 20% Val+Test"]
        E --> F["10% Val / 10% Test"]
    end
    
    subgraph "Caching System"
        G["./result/{seed}/{dataset}/"] --> H["data_pairs_train.pkl"]
        G --> I["data_pairs_val.pkl"] 
        G --> J["data_pairs_test.pkl"]
        K["os.path.exists()"] --> L["Load Cached"]
        K --> M["Generate New"]
    end
    
    F --> G
    L --> N["Return Splits"]
    M --> G
```

**Sources:** [utils.py:325-339](), [utils.py:352-361]()

The splitting system implements intelligent caching to ensure reproducible train/validation/test splits across experiments. Splits are cached based on random seed and dataset name, preventing accidental data leakage between experiments.

## Preprocessing Utilities

The preprocessing module provides data transformation and normalization functions essential for preparing biological data for model training.

### Data Standardization

The system implements row-wise standardization for gene expression data:

```python
# Z-score standardization formula: z = (x - μ) / σ
standardized_data = (data - row_means) / row_stds_safe
```

**Sources:** [utils.py:469-521](), [utils.py:523-575]()

| Function | Input Type | Purpose |
|----------|------------|---------|
| `standardize_rows` | `np.ndarray` | Row-wise Z-score normalization |
| `standardize_rows_df` | `pd.DataFrame` | DataFrame row normalization with index preservation |
| `fill_zeros_with_row_mean` | `np.ndarray` | Replace zeros with row mean of non-zero values |

### Data Transformation Pipeline

```mermaid
graph LR
    subgraph "Raw Data"
        A["Gene Expression Matrix"] --> B["Zero Handling"]
        C["Drug Embeddings"] --> D["Control Replacement"]
    end
    
    subgraph "Transformation"
        B --> E["fill_zeros_with_row_mean()"]
        E --> F["standardize_rows()"]
        D --> G["replace_ctrl_in_index()"]
    end
    
    subgraph "Output"
        F --> H["Normalized Expression"]
        G --> I["Standardized Drug Names"]
    end
```

**Sources:** [utils.py:444-465](), [utils.py:577-598]()

The preprocessing pipeline handles common biological data issues including zero values in expression data and control condition naming inconsistencies.

## UCE Embedding Generation

The system provides utilities for generating Universal Cell Embedding (UCE) representations from ESM2 embeddings.

### Embedding Generation Pipeline

```mermaid
flowchart TD
    subgraph "Input Data"
        A["esm2_emb.parquet"] --> B["ESM2 Embeddings"]
        C["control.parquet"] --> D["Control Metadata"]
    end
    
    subgraph "Model Loading"
        E["best_original_state_model.pth"] --> F["load_UniCure_pretrained_model()"]
        F --> G["UniCure Model"]
    end
    
    subgraph "Batch Processing"
        B --> H["batch_predict()"]
        G --> H
        H --> I["Batch Size: 128"]
        I --> J["model('generate_emb', src, mask)"]
    end
    
    subgraph "Output"
        J --> K["UCE Embeddings"]
        K --> L["uce_lora_emb.parquet"]
    end
```

**Sources:** [utils.py:21-82]()

The `uce_emb` function implements efficient batch processing with progress tracking to generate UCE embeddings from ESM2 representations. The function supports both pretrained and custom model paths for flexibility in different experimental scenarios.

## Parameter Management

The utility system provides functions for managing model parameters and ensuring proper gradient flow during training.

### Parameter Control Functions

```mermaid
graph TB
    subgraph "Parameter Filtering"
        A["model.parameters()"] --> B["get_trainable_parameters()"]
        B --> C["filter(lambda p: p.requires_grad)"]
        C --> D["Trainable Parameters Only"]
    end
    
    subgraph "Parameter Freezing"
        E["for param in model.parameters()"] --> F["param.requires_grad = False"]
        F --> G["Frozen Model"]
    end
    
    subgraph "Selective Training"
        H["Named Parameters"] --> I["if 'key_map' in name"]
        I --> J["param.requires_grad = True"]
        H --> K["if 'fusion_decoder' in name"]
        K --> L["param.requires_grad = True"]
    end
```

**Sources:** [utils.py:306-307](), [utils.py:115-129]()

The parameter management system enables fine-grained control over which model components remain trainable during different training stages, supporting the UniCure system's progressive training approach.

## Reproducibility and Configuration

The utility module includes functions for ensuring reproducible experiments across different hardware configurations.

### Seed Management

The `set_seed` function provides comprehensive random state control:

```python
def set_seed(seed):
    random.seed(seed)              # Python random
    np.random.seed(seed)           # NumPy random
    torch.manual_seed(seed)        # PyTorch CPU
    torch.cuda.manual_seed_all(seed)  # PyTorch GPU
    torch.backends.cudnn.deterministic = True  # CuDNN determinism
    torch.backends.cudnn.benchmark = False     # CuDNN optimization
```

**Sources:** [utils.py:311-318]()

This function ensures reproducible results across CPU and GPU computations by controlling all major sources of randomness in the deep learning stack. The deterministic CuDNN settings trade some performance for reproducibility, which is essential for scientific experiments.

---