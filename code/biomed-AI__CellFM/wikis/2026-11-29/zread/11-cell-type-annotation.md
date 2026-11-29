

Cell Type Annotation is a fundamental task in single-cell analysis that involves automatically identifying and classifying cell types based on gene expression patterns. CellFM provides two complementary approaches for cell type annotation: fine-tuning for supervised learning and zero-shot inference for scenarios without labeled training data.

## Architecture Overview

The cell annotation system builds upon CellFM's foundation architecture with specialized components for classification tasks. The system consists of two main approaches that share a common backbone but differ in their training strategies.

```mermaid
graph TD
    A[Gene Expression Data] --> B[Backbone Encoder]
    B --> C{Annotation Strategy}
    C -->|Fine-tuning| D[Supervised Training]
    C -->|Zero-shot| E[Direct Inference]
    D --> F[Classification Head]
    E --> F
    F --> G[Cell Type Predictions]
    
    B --> H[Gene Embeddings]
    B --> I[Value Encoder]
    H & I --> J[Retention Layers]
    J --> K[CLS Token + Expression Embeddings]
```

## Model Components

### Backbone Architecture

The annotation model extends CellFM's core architecture with a classification-specific backbone [annotation_model.py#L5-L54]:

- **Gene Embeddings**: Learnable parameters for gene representation [annotation_model.py#L9-L12]
- **Value Encoder**: Processes gene expression values [annotation_model.py#L16]
- **Retention Layers**: Multi-layer attention mechanism for capturing gene-gene relationships [annotation_model.py#L18-L25]
- **CLS Token**: Special token for cell-level classification [annotation_model.py#L13]

### Classification Head

The classification module implements a dual-path approach for robust prediction [annotation_model.py#L55-L113]:

- **Cluster Embeddings**: Learnable representations for each cell type [annotation_model.py#L66-L68]
- **Cross-Retention Layers**: Attention mechanisms for cell-type matching [annotation_model.py#L70-L73]
- **Dual Classifiers**: Two complementary prediction strategies [annotation_model.py#L75-L76]

> [!TIP]
> The dual-classifier design combines learnable cluster embeddings with direct CLS token matching, providing both parameterized and similarity-based predictions for enhanced robustness.

## Implementation Approaches

### Fine-tuning Approach

The fine-tuning method adapts the pre-trained CellFM model to specific cell annotation tasks through supervised learning:

1. **Data Preparation**: Load and preprocess single-cell datasets with known cell type labels
2. **Model Initialization**: Load pre-trained CellFM weights and initialize classification head
3. **Training Strategy**: Use LoRA (Low-Rank Adaptation) for parameter-efficient fine-tuning
4. **Loss Computation**: Combine losses from both classification paths [annotation_model.py#L103-L108]

```python
# Loss calculation combines both prediction strategies
loss1=self.nll_loss(logits1,label,self.weight.astype(ms.float32))[0]
loss2=self.nll_loss(logits2,label,self.weight.astype(ms.float32))[0]
loss=loss1+loss2
```

### Zero-shot Approach

The zero-shot method enables cell type annotation without task-specific training:

1. **Pre-trained Knowledge**: Leverages CellFM's general understanding of gene expression patterns
2. **Similarity Matching**: Uses learned gene and cell embeddings for direct inference
3. **No Additional Training**: Directly applies the pre-trained model to new datasets

## Performance Metrics

The annotation system uses comprehensive metrics for evaluation [metrics.py#L30-L62]:

| Metric | Description | Use Case |
|--------|-------------|----------|
| Accuracy | Overall classification accuracy | General performance |
| Macro F1 | Unweighted average F1 score | Balanced class evaluation |
| Weighted F1 | Class-weighted F1 score | Imbalanced datasets |
| Macro Precision | Average precision across classes | False positive analysis |
| Macro Recall | Average recall across classes | False negative analysis |

## Usage Workflow

```mermaid
flowchart TD
    A[Load Single-Cell Data] --> B{Choose Approach}
    B -->|Fine-tuning| C[Prepare Labeled Dataset]
    B -->|Zero-shot| D[Load Pre-trained Model]
    C --> E[Configure Training Parameters]
    D --> F[Direct Inference]
    E --> G[Fine-tune Model]
    G --> H[Evaluate Performance]
    F --> H
    H --> I[Generate Cell Type Predictions]
```

## Key Features

- **Parameter Efficiency**: LoRA support for memory-efficient fine-tuning [CellAnnotation_finetune.ipynb#L54-L60]
- **Multi-task Capability**: Single model handles various annotation scenarios
- **Robust Evaluation**: Comprehensive metric suite for performance assessment
- **Scalable Design**: Handles datasets of varying sizes and complexities

> [!TIP]
> The system supports both research and production deployments through its flexible architecture and comprehensive evaluation framework.

## Next Steps

For comprehensive understanding of the annotation system, explore:
- [CellFM Core Model Design](5-cellfm-core-model-design) for foundation architecture details
- [LoRA Parameter Efficiency](7-lora-parameter-efficiency) for fine-tuning optimization
- [Training Configuration and Hyperparameters](8-training-configuration-and-hyperparameters) for setup guidance