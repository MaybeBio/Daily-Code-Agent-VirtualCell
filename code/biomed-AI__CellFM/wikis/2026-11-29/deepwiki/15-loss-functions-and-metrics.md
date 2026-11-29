# Loss Functions and Metrics

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [__pycache__/loss_function.cpython-39.pyc](__pycache__/loss_function.cpython-39.pyc)
- [__pycache__/metrics.cpython-39.pyc](__pycache__/metrics.cpython-39.pyc)
- [config.py](config.py)
- [metrics.py](metrics.py)
- [tutorials/Perturbation/GenePerturbation.ipynb](tutorials/Perturbation/GenePerturbation.ipynb)

</details>



This page documents both the loss functions and evaluation metrics used in the CellFM model training and evaluation process. Loss functions quantify the difference between model predictions and ground truth to guide optimization during training, while evaluation metrics provide interpretable performance measurements across different tasks. CellFM implements specialized loss functions and comprehensive metrics to handle various aspects of single-cell analysis.

## Overview

CellFM implements three specialized loss functions for training and six evaluation metric classes for comprehensive performance assessment:

```mermaid
flowchart TD
    subgraph "Loss Functions and Metrics in CellFM"
        ModelOutput["Model Prediction Output"] --> LossFunctions["Loss Functions"]
        ModelOutput --> EvalMetrics["Evaluation Metrics"]
        
        subgraph "Loss Functions"
            MaskedMSE["MaskedMSE<br/>loss_function.py"]
            BCE["BCE<br/>loss_function.py"]
            NLL["NLL_loss<br/>loss_function.py"]
        end
        
        subgraph "Evaluation Metrics"
            BinaryACC["BinaryACC<br/>metrics.py:14-29"]
            F1Score["F1<br/>metrics.py:63-91"]
            AnnoteMetric["annote_metric<br/>metrics.py:30-62"]
            PerturbMetric["perturb_metric<br/>metrics.py:93-160"]
            MSEMetric["mse_metric<br/>metrics.py:175-194"]
            EvalBatch["eval_batch<br/>metrics.py:162-173"]
        end
        
        LossFunctions --> Training["Training Optimization"]
        EvalMetrics --> Evaluation["Performance Assessment"]
    end
```

Each component addresses specific requirements in CellFM's training and evaluation pipeline:

| Component | Type | Primary Purpose | Application in CellFM |
|-----------|------|----------------|------------------------|
| `MaskedMSE` | Loss | Regression with sparse data | Gene expression prediction, perturbation analysis |
| `BCE` | Loss | Binary classification | Binary gene function prediction |
| `NLL_loss` | Loss | Multi-class classification | Cell type annotation |
| `BinaryACC` | Metric | Binary accuracy | Binary classification evaluation |
| `F1` | Metric | F1-score calculation | Classification performance |
| `annote_metric` | Metric | Multi-class metrics | Cell annotation evaluation |
| `perturb_metric` | Metric | Perturbation analysis | Gene perturbation assessment |

Sources: [loss_function.py](), [metrics.py:1-194]()

## Loss Function Implementations

### MaskedMSE (Masked Mean Squared Error)

The `MaskedMSE` class extends traditional MSE by applying a mask to the computation, allowing it to ignore specific elements (like zeros or padded values) during loss calculation. This is particularly useful for sparse single-cell data where many gene expression values are zero.

```mermaid
flowchart LR
    title["MaskedMSE Computation Flow"]
    
    Pred["Prediction Tensor"] --> Sub["pred - target"]
    Target["Target Tensor"] --> Sub
    Sub --> Square["(difference)²"]
    
    Square --> ApplyMask["Apply Mask"]
    Mask["Optional Mask Tensor"] -.-> ApplyMask
    
    ApplyMask --> MeanCalc["Calculate Mean<br>of masked elements"]
    MeanCalc --> FinalLoss["MaskedMSE Loss"]
```

The implementation handles masked elements efficiently, ensuring that only relevant data points contribute to the loss computation.

Sources: [__pycache__/loss_function.cpython-39.pyc:12-30]()

### BCE (Binary Cross Entropy)

The `BCE` class implements binary cross entropy loss for binary classification tasks. It measures the difference between predicted probabilities and binary targets (0 or 1).

```mermaid
flowchart LR
    title["BCE Computation Flow"]
    
    Pred["Prediction Logits"] --> Sigmoid["Apply Sigmoid"]
    Sigmoid --> LogProbs["Calculate Log Probabilities"]
    Target["Binary Target (0/1)"] --> BCECalc["-(target×log(p) + (1-target)×log(1-p))"]
    LogProbs --> BCECalc
    BCECalc --> Reduction["Apply Reduction"]
    Reduction --> BCELoss["BCE Loss"]
```

The implementation includes numerical stability improvements with a small epsilon value to prevent log(0) errors.

Sources: [__pycache__/loss_function.cpython-39.pyc:32-50]()

### NLL (Negative Log Likelihood)

The `NLL_loss` class implements negative log likelihood loss, commonly used for multi-class classification problems. It calculates the loss based on the log probability assigned to the correct class.

```mermaid
flowchart LR
    title["NLL Loss Computation Flow"]
    
    Pred["Prediction Logits"] --> SelectProb["Select Log Probability<br>for Target Class"]
    Target["Class Index Tensor"] --> SelectProb
    SelectProb --> Negate["Negate Values"]
    Negate --> Reduction["Apply Reduction<br>(mean/sum)"]
    Reduction --> NLLLoss["NLL Loss"]
```

The implementation supports different reduction modes (mean or sum) and can handle class weighting and index ignoring.

Sources: [__pycache__/loss_function.cpython-39.pyc:52-64]()

## Integration with CellFM Architecture

The loss functions integrate with the overall CellFM architecture as shown below:

```mermaid
flowchart TD
    subgraph "CellFM Model Components"
        Input["Input Data<br>Gene Expression"] --> GeneEmb["Gene Embedding Layer"]
        GeneEmb --> ValueEnc["Value Encoder"]
        ValueEnc --> RetLayer["Retention Layers"]
        RetLayer --> Query["Cross-Retention Query Layer"]
        Query --> Classifier["Classification Head"]
        
        Classifier --> LossFunctions["Loss Functions Layer"]
        
        subgraph "Loss Functions"
            LossFunctions --> MaskedMSE["MaskedMSE"]
            LossFunctions --> BCE["BCE"]
            LossFunctions --> NLL["NLL_loss"]
        end
        
        MaskedMSE & BCE & NLL --> TotalLoss["Weighted Total Loss"]
        TotalLoss --> Optimization["Model Optimization"]
    end
```

The choice of loss function depends on the specific task:

1. For gene expression prediction tasks, `MaskedMSE` handles the continuous values while accommodating data sparsity
2. For binary classification tasks (like gene function prediction), `BCE` is used
3. For multi-class classification tasks (like cell type annotation), `NLL_loss` is employed

Sources: [metrics.py:14-94]()

## Loss Functions and Training Configuration

The loss functions interact with other components of the training process:

```mermaid
flowchart TD
    subgraph "Training Pipeline"
        Config["Configuration Parameters"] --> LossChoice["Loss Function Selection"]
        
        DataLoader["Data Loader"] --> TrainLoop["Training Loop"]
        
        TrainLoop --> Forward["Forward Pass"]
        Forward --> LossCalculation["Loss Calculation"]
        
        LossChoice --> LossCalculation
        Target["Ground Truth"] --> LossCalculation
        Mask["Mask (for MaskedMSE)"] -.-> LossCalculation
        
        LossCalculation --> BackProp["Backpropagation"]
        BackProp --> OptimizerStep["Optimizer Step"]
        OptimizerStep --> ModelUpdate["Model Parameter Update"]
    end
```

The training configuration in `config.py` contains parameters that influence the loss functions:

- `eps`: Small value (1e-2) for numerical stability in loss calculations
- `temp`: Temperature parameter (0.2) that may affect loss scaling
- `ecs_threshold`: Threshold value (0.8) possibly used in loss masking

Sources: [config.py:17-23](), [tutorials/Perturbation/GenePerturbation.ipynb:245-246]()

## Relationship with Evaluation Metrics

While loss functions guide training, a separate set of metrics evaluates model performance:

| Loss Function | Related Metrics | Implementation |
|---------------|----------------|----------------|
| MaskedMSE     | `perturb_metric`, `mse_metric` | Measures MSE, PCC, R² between predictions and targets |
| BCE           | `BinaryACC`, `F1` | Measures accuracy and F1-score for binary predictions |
| NLL           | `annote_metric` | Measures accuracy, recall, precision for multi-class classification |

The `metrics.py` file contains implementations of these evaluation metrics that correspond to the loss functions used during training.

Sources: [metrics.py:14-29](), [metrics.py:63-91](), [metrics.py:93-160](), [metrics.py:175-194]()

## Applications in CellFM

The loss functions are used in various applications of CellFM:

1. **Gene Perturbation**: `MaskedMSE` measures how accurately the model predicts gene expression changes after perturbation
   - Example: In `GenePerturbation.ipynb`, MSE is a key evaluation metric
   
2. **Cell Type Annotation**: `NLL_loss` classifies cells into different types based on gene expression profiles

3. **Gene Function Prediction**: `BCE` predicts whether genes belong to specific functional categories

Each application may use a different combination of loss functions depending on its specific requirements.

Sources: [tutorials/Perturbation/GenePerturbation.ipynb:245-246]()

## Summary

CellFM's loss function implementation provides a flexible framework for training the model on diverse tasks in computational biology. The combination of `MaskedMSE`, `BCE`, and `NLL_loss` allows the model to handle both regression and classification problems, making it versatile for various single-cell analysis applications.

The loss functions work in conjunction with the model architecture and evaluation metrics to enable effective training and assessment of the CellFM model.

---