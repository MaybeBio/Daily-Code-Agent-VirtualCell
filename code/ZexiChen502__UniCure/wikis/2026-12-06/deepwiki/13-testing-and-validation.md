# Testing and Validation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [start_test.py](start_test.py)

</details>



## Purpose and Scope

This document provides a comprehensive guide for testing and validating the UniCure system. It covers quick verification procedures, model validation workflows, and systematic testing approaches to ensure system reliability and model performance. For information about training workflows, see [Training Workflows](#5.2). For details about model architectures being tested, see [Model Architectures](#4.1).

The testing framework supports validation of perturbation models, multi-perturbation scenarios, and dataset-specific evaluations across LINCS, SciPlex, and Tahoe datasets.

## Quick Verification Testing

The UniCure system provides a streamlined entry point for rapid system verification through the `start_test.py` script. This script implements a minimal testing workflow designed to quickly validate that the core system components are functioning correctly.

### Quick Test Workflow

```mermaid
flowchart TD
    StartTest["start_test.py"] --> TestLincs["test_lincs(seed=3)"]
    TestLincs --> Preprocessing["lincs_test_preprocessing(seed)"]
    TestLincs --> ModelLoad["load_UniCure_pretrained_model()"]
    TestLincs --> TestModel["test_perturbation_model()"]
    
    Preprocessing --> TestLoader["test_loader"]
    Preprocessing --> LincsGene["lincs_gene"]
    ModelLoad --> UniCureModel["unicure_model"]
    
    TestLoader --> TestModel
    LincsGene --> TestModel
    UniCureModel --> TestModel
    
    TestModel --> Results["Validation Results<br/>max_size=10"]
    
    ModelLoad --> ModelPath["./requirement/model_weights/<br/>best_model.pth"]
```

The quick verification process loads a pre-trained UniCure model and runs perturbation testing on a small subset of the LINCS dataset with a maximum size of 10 samples for rapid feedback.

**Sources:** [start_test.py:1-15]()

## Model Validation Framework

The UniCure system implements a comprehensive model validation framework that supports different types of perturbation testing and multi-modal evaluation scenarios.

### Core Validation Components

```mermaid
graph TB
    subgraph "Validation Entry Points"
        StartTest["start_test.py<br/>Quick verification"]
        MainTest["main.py<br/>Full validation"]
    end
    
    subgraph "Core Test Functions"
        TestPert["test_perturbation_model()<br/>Single perturbation testing"]
        TestMulti["test_Multiperturbation_model()<br/>Multi-perturbation testing"]
    end
    
    subgraph "Data Preprocessing"
        LincsPrep["lincs_test_preprocessing()<br/>LINCS dataset preparation"]
        GeneralPrep["preprocessing.py<br/>General data preparation"]
    end
    
    subgraph "Model Loading"
        LoadPretrained["load_UniCure_pretrained_model()<br/>Load pre-trained weights"]
        ModelWeights["./requirement/model_weights/<br/>Model checkpoint storage"]
    end
    
    subgraph "Validation Datasets"
        LincsTest["LINCS Test Set<br/>Perturbation profiles"]
        SciPlexTest["SciPlex Test Set<br/>Single-cell data"]
        TahoeTest["Tahoe Test Set<br/>Multi-drug scenarios"]
    end
    
    StartTest --> TestPert
    MainTest --> TestPert
    MainTest --> TestMulti
    
    TestPert --> LincsPrep
    TestMulti --> GeneralPrep
    
    LoadPretrained --> ModelWeights
    LoadPretrained --> TestPert
    LoadPretrained --> TestMulti
    
    LincsPrep --> LincsTest
    GeneralPrep --> SciPlexTest
    GeneralPrep --> TahoeTest
```

**Sources:** [start_test.py:2-3](), [start_test.py:7-9]()

## Test Execution Procedures

### Standard Test Parameters

The testing framework uses consistent parameters across different validation scenarios:

| Parameter | Value | Purpose |
|-----------|--------|---------|
| `seed` | 3 | Reproducibility control |
| `max_size` | 10 | Quick test sample limit |
| `dataset_name` | 'lincs2020' | Dataset identifier for logging |

### Model Loading Procedure

The validation system loads pre-trained models using a standardized approach:

1. **Model Path Resolution**: Models are loaded from `./requirement/model_weights/best_model.pth`
2. **Model Initialization**: The `load_UniCure_pretrained_model()` function handles model instantiation and weight loading
3. **Validation Setup**: Loaded models are passed to test functions with appropriate data loaders

### Test Data Preparation

The testing framework implements dataset-specific preprocessing:

- **LINCS Testing**: Uses `lincs_test_preprocessing(seed)` to generate test data loaders and gene mappings
- **Gene Mapping**: Returns `lincs_gene` objects for gene expression validation
- **Data Loader**: Provides `test_loader` for batch processing during validation

**Sources:** [start_test.py:7-9]()

## Validation Metrics and Outputs

The testing framework evaluates model performance across multiple dimensions:

### Perturbation Model Testing

The `test_perturbation_model()` function validates:
- **Transcriptomic Response Prediction**: Accuracy of gene expression predictions
- **Cell-Drug Interaction Modeling**: Quality of multimodal embeddings
- **Distribution Matching**: MMD loss evaluation for unpaired data

### Multi-Perturbation Validation

The `test_Multiperturbation_model()` function extends validation to:
- **Multi-Drug Scenarios**: Combination therapy predictions
- **Complex Perturbation Patterns**: Multiple simultaneous interventions
- **Cross-Dataset Generalization**: Transfer learning validation

## Integration with Training Framework

The validation system is tightly integrated with the training infrastructure:

```mermaid
flowchart LR
    subgraph "Training Module"
        TrainPy["train.py"]
        TestPertFunc["test_perturbation_model()"]
        TestMultiFunc["test_Multiperturbation_model()"]
    end
    
    subgraph "Utilities Module"
        UtilsPy["utils.py"]
        LoadModel["load_UniCure_pretrained_model()"]
    end
    
    subgraph "Preprocessing Module"
        PrepPy["preprocessing.py"]
        LincsPrep["lincs_test_preprocessing()"]
    end
    
    subgraph "Test Execution"
        StartTestPy["start_test.py"]
        TestLincs["test_lincs()"]
    end
    
    TrainPy --> TestPertFunc
    TrainPy --> TestMultiFunc
    UtilsPy --> LoadModel
    PrepPy --> LincsPrep
    
    TestPertFunc --> TestLincs
    LoadModel --> TestLincs
    LincsPrep --> TestLincs
    
    TestLincs --> StartTestPy
```

This integration ensures that validation procedures use the same underlying functions as the training pipeline, maintaining consistency between training and testing phases.

**Sources:** [start_test.py:1-3]()

---