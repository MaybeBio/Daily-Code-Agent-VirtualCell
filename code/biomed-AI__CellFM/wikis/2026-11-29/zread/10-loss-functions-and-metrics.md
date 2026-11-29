

The loss functions and metrics in CellFM are specifically designed to handle the unique challenges of single-cell data analysis, including sparse expression profiles, batch effects, and perturbation response modeling. This comprehensive suite provides both training optimization and evaluation capabilities across different biological tasks.

## Loss Functions Architecture

CellFM implements three primary loss functions that cater to different learning objectives, each with support for distributed training and masked operations for handling missing data.

### Masked Mean Squared Error (MaskedMSE)

The `MaskedMSE` class implements a flexible mean squared error loss that can handle partial masking of data points, essential for single-cell data where certain genes or cells may have missing measurements [loss_function.py#L8-L44].

```python
class MaskedMSE(nn.Cell):
    def __init__(self, tag=None, shard=None):
        # Supports distributed training through shard configuration
        # Includes loss logging with ScalarSummary
```

The key features include:
- **Mask Support**: Handles missing or unreliable measurements by computing loss only on valid data points
- **Distributed Training**: Implements parallel sharding for data and model parallelism through `set_shard()` method [loss_function.py#L24-L30]
- **Loss Logging**: Automatic scalar summary logging for monitoring during training

### Binary Cross-Entropy (BCE)

The BCE implementation is optimized for binary classification tasks common in cell annotation and gene function prediction [loss_function.py#L46-L85]. It employs numerical stability techniques and supports masked operations.

Key implementation details:
- **Numerical Stability**: Uses clamping with `ops.clamp(pred, 1e-12, 1)` to prevent log(0) errors [loss_function.py#L76]
- **Efficient Computation**: Concatenates positive and negative logits for vectorized operations
- **Mask Integration**: Supports per-sample masking for handling ambiguous or incomplete annotations

### Negative Log-Likelihood Loss (NLL_loss)

The NLL loss is designed for multi-class classification scenarios with configurable reduction strategies and ignore index support [loss_function.py#L87-L114].

## Comprehensive Metrics Suite

CellFM provides specialized metrics for different biological applications, from basic accuracy measurements to sophisticated perturbation response evaluation.

### Classification Metrics

#### Binary Accuracy
The `BinaryACC` metric implements threshold-based binary classification accuracy with configurable decision thresholds [metrics.py#L14-L29].

#### Multi-class Annotation Metrics
The `annote_metric` class provides comprehensive evaluation for cell type annotation tasks, including accuracy, macro F1, weighted F1, macro precision, and macro recall [metrics.py#L30-L62].

| Metric | Purpose | Implementation |
|--------|---------|----------------|
| Accuracy | Overall classification rate | `tp.sum()/self.ttl` |
| Macro F1 | Unweighted average across classes | `np.nanmean(f1)` |
| Weighted F1 | Class-frequency weighted average | `np.nansum(f1*(num/self.ttl))` |
| Macro Precision | Unweighted precision average | `np.nanmean(tp/np.maximum(tp+fp,0.1))` |
| Macro Recall | Unweighted recall average | `np.nanmean(tp/np.maximum(tp+fn,0.1))` |

#### F1 Score Implementation
The dedicated `F1` class offers both macro and weighted F1 score calculations with efficient confusion matrix tracking [metrics.py#L63-L91].

### Perturbation Response Metrics

The `perturb_metric` class implements the most sophisticated evaluation framework, designed specifically for assessing perturbation response accuracy [metrics.py#L93-L160].

> [!TIP]
> The perturbation metrics implement three different correlation strategies: PCC1 (direct correlation), PCC2 (differential correlation relative to source), and PCC3 (differential correlation relative to control), providing comprehensive evaluation from multiple biological perspectives.

#### Perturbation Evaluation Pipeline

```mermaid
flowchart TD
    A[Perturbation Input] --> B[Group by Perturbation ID]
    B --> C[Aggregate Predictions & Targets]
    C --> D[Extract DE Gene Indices]
    D --> E[Compute Multiple Metrics]
    E --> F[PCC1: Direct Correlation]
    E --> G[PCC2: Differential vs Source]
    E --> H[PCC3: Differential vs Control]
    E --> I[MSE: Mean Squared Error]
    E --> J[R2: Coefficient of Determination]
    F --> K[Aggregate Results]
    G --> K
    H --> K
    I --> K
    J --> K
```

### Specialized Evaluation Metrics

#### Batch Evaluation
The `eval_batch` class provides simple loss accumulation for validation batch monitoring [metrics.py#L162-L173].

#### Sequence-based MSE
The `mse_metric` implements L2 norm calculation for sequence-level predictions, useful for time-series or trajectory modeling [metrics.py#L175-L194].

## Integration with Training Pipeline

All loss functions and metrics are designed to integrate seamlessly with CellFM's training infrastructure:

1. **Loss Logging**: Each loss function includes `ScalarSummary` logging for real-time monitoring
2. **Distributed Support**: Sharding configurations enable efficient multi-GPU training
3. **Flexible Masking**: Support for handling missing data common in single-cell experiments
4. **Metric Aggregation**: Metrics implement the standard MindSpore `Metric` interface with `clear()`, `update()`, and `eval()` methods

> [!TIP]
> The unified design pattern across all metrics (clear → update → eval) enables consistent evaluation workflows and easy integration with automated hyperparameter tuning frameworks.

## Application-Specific Usage

Different CellFM applications leverage specific combinations of these loss functions and metrics:

- **Cell Type Annotation**: BCE loss with `annote_metric` for comprehensive classification evaluation
- **Gene Function Prediction**: NLL loss for multi-class problems with F1 score metrics
- **Perturbation Response**: MaskedMSE loss with sophisticated `perturb_metric` for differential expression analysis
- **Batch Integration**: MaskedMSE with custom evaluation metrics for batch effect assessment

For practical implementation details, refer to the specific application tutorials such as [Cell Type Annotation](11-cell-type-annotation) and [Perturbation Response Analysis](14-perturbation-response-analysis).