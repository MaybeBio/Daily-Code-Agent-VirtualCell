# Data and Results

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [data/.gitignore](data/.gitignore)
- [requirement/.gitignore](requirement/.gitignore)
- [result/3/lincs2020/data_pairs_test.pkl](result/3/lincs2020/data_pairs_test.pkl)
- [result/3/lincs2020/data_pairs_train.pkl](result/3/lincs2020/data_pairs_train.pkl)
- [result/3/lincs2020/data_pairs_val.pkl](result/3/lincs2020/data_pairs_val.pkl)

</details>



This page documents the data sources, formats, result structures, and data management practices used in the UniCure system. It covers the experimental datasets, data preprocessing outputs, model results organization, and storage conventions.

For information about data loading and preprocessing workflows, see [Data Processing Pipeline](#4.2). For training procedures and evaluation metrics, see [Training Infrastructure](#4.3).

## Dataset Overview

The UniCure system operates on multiple large-scale biological datasets for training and evaluation. The primary datasets include LINCS 2020, SciPlex, and Tahoe, each providing different experimental scenarios and cell line coverage.

### LINCS 2020 Dataset Structure

The LINCS 2020 dataset forms the foundation of the training data, containing over 1.8 million perturbation profiles across 22,000 compounds, 166 cell types, and 24 tissues. The dataset is organized into training, validation, and test splits stored as pickled data pairs.

```mermaid
graph TD
    subgraph "LINCS2020 Dataset"
        A["data_pairs_train.pkl"] --> D["Training Pairs<br/>~1.6M samples"]
        B["data_pairs_val.pkl"] --> E["Validation Pairs<br/>~150K samples"] 
        C["data_pairs_test.pkl"] --> F["Test Pairs<br/>~120K samples"]
    end
    
    subgraph "Data Pair Structure"
        D --> G["Cell Line ID<br/>(e.g. 'REP.B005_A375')"]
        D --> H["Compound ID<br/>(e.g. 'BRD-K95814669')"]
        D --> I["Dosage Value<br/>(float64)"]
    end
    
    subgraph "Compound Types"
        H --> J["BRD Identifiers<br/>(Broad Institute)"]
        H --> K["Drug Names<br/>(e.g. 'moxonidine')"]
        H --> L["Chemical Codes<br/>(e.g. 'DOS008')"]
    end
```

Sources: [result/3/lincs2020/data_pairs_train.pkl](), [result/3/lincs2020/data_pairs_val.pkl](), [result/3/lincs2020/data_pairs_test.pkl]()

### Cell Line Nomenclature

The cell line identifiers follow specific naming conventions that encode experimental conditions and cell type information:

| Prefix Pattern | Description | Examples |
|---------------|-------------|----------|
| `REP.A###_` | Replicate A series experiments | `REP.A005_A549`, `REP.A028_MCF7` |
| `REP.B###_` | Replicate B series experiments | `REP.B010_HUVEC`, `REP.B025_THP1` |
| `DOS###_` | Dose-response series | `DOS008_VCAP`, `DOS047_PC3` |
| `CPC###_` | Chemical perturbation collection | `CPC016_ASC`, `CPC012_SKB` |
| `MOAR###_` | MOAR dataset series | `MOAR012_GI1`, `MOAR008_BEN` |

Sources: [result/3/lincs2020/data_pairs_train.pkl:1-50](), [result/3/lincs2020/data_pairs_test.pkl:1-50]()

## Data Format and Structure

### Pickle File Organization

The experimental data is stored in Python pickle format containing lists of tuples, where each tuple represents a cell-drug-dose combination:

```python
# Data structure: List[Tuple[str, str, float]]
data_pairs = [
    ("REP.B005_A375", "galeterone", 0.08333333333),
    ("DOS008_VCAP", "BRD-K95814669", 8.0),
    ("CPC016_ASC", "moxonidine", 10.0)
]
```

### Dosage Encoding

Dosages are encoded as floating-point values representing concentration levels. The dosage values span multiple orders of magnitude, typically ranging from 0.001 to 100.0, representing micromolar concentrations.

```mermaid
graph LR
    subgraph "Dosage Distribution"
        A["Low Dose<br/>0.001-1.0 μM"] --> D["Concentration Value"]
        B["Medium Dose<br/>1.0-10.0 μM"] --> D
        C["High Dose<br/>10.0-100.0 μM"] --> D
    end
    
    subgraph "Encoding"
        D --> E["Float64 Format"]
        E --> F["Scientific Notation<br/>(e.g. 3.333333e-02)"]
        E --> G["Decimal Format<br/>(e.g. 24.0)"]
    end
```

Sources: [result/3/lincs2020/data_pairs_train.pkl:1-100](), [result/3/lincs2020/data_pairs_val.pkl:1-100]()

## Results Organization

### Directory Structure

The results are organized hierarchically under the `result/` directory, with subdirectories for different experimental configurations and datasets:

```mermaid
graph TD
    subgraph "Result Directory Structure"
        A["result/"] --> B["3/"]
        B --> C["lincs2020/"]
        C --> D["data_pairs_train.pkl"]
        C --> E["data_pairs_val.pkl"] 
        C --> F["data_pairs_test.pkl"]
        
        B --> G["sciplex3/"]
        B --> H["sciplex4/"]
        B --> I["tahoe/"]
    end
    
    subgraph "Configuration Levels"
        J["Experiment ID<br/>(e.g. '3')"] --> B
        K["Dataset Name<br/>(e.g. 'lincs2020')"] --> C
        L["Data Split Files<br/>(train/val/test)"] --> C
    end
```

### Model Checkpoint Organization

Model weights and training checkpoints are stored separately in the `requirement/model_weights/` directory, organized by model variant and training stage.

Sources: [result/3/lincs2020/](), [requirement/.gitignore]()

## Data Management Practices

### Version Control and Storage

Large data files are excluded from version control using `.gitignore` files in both the `data/` and `requirement/` directories. This prevents repository bloat while maintaining code versioning.

### Data Splitting Strategy

The dataset splits maintain stratification across:
- Cell line diversity (ensuring representation across different cell types)
- Compound coverage (balanced representation of drug classes)
- Dosage distribution (maintaining dose-response curve completeness)

| Split | Purpose | Size (approx.) | Usage |
|-------|---------|---------------|-------|
| Train | Model training | ~85% | Primary learning data |
| Validation | Hyperparameter tuning | ~10% | Model selection |
| Test | Final evaluation | ~5% | Performance assessment |

### Memory and Performance Considerations

The pickle format provides efficient serialization for the tuple-based data structure, enabling:
- Fast loading during training iterations
- Minimal memory overhead for sparse representations
- Compatibility with distributed training frameworks

```mermaid
graph LR
    subgraph "Data Loading Pipeline"
        A["Pickle Files"] --> B["Memory Mapping"]
        B --> C["Batch Generation"]
        C --> D["GPU Transfer"]
    end
    
    subgraph "Optimization Strategies"
        E["Lazy Loading"] --> B
        F["Pre-computed Embeddings"] --> C
        G["Distributed Caching"] --> D
    end
```

Sources: [data/.gitignore](), [requirement/.gitignore]()

## Integration with Processing Pipeline

The data files documented here serve as inputs to the broader data processing system. The cell line identifiers and compound names are used for:
- ESM2 protein embedding lookup
- Chemical structure retrieval from Uni-mol
- Cell type annotation and tissue mapping
- Dose-response curve construction

For detailed information on how this data flows through the preprocessing pipeline, see [Data Preprocessing](#4.2.2). For training workflows that consume this processed data, see [Training Framework](#4.3.1).

Sources: [result/3/lincs2020/data_pairs_train.pkl](), [result/3/lincs2020/data_pairs_val.pkl](), [result/3/lincs2020/data_pairs_test.pkl]()

---