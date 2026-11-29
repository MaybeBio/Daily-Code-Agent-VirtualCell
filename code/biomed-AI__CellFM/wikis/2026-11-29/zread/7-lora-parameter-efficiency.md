

CellFM implements Low-Rank Adaptation (LoRA) as a parameter-efficient fine-tuning strategy that enables rapid adaptation to specific biological tasks without modifying the core pretrained weights. This approach dramatically reduces memory requirements while maintaining model performance across diverse single-cell analysis scenarios.

## LoRA Architecture Overview

The LoRA implementation in CellFM follows a rank decomposition strategy where weight updates are represented as the product of two low-rank matrices. For each linear transformation in the retention mechanism, LoRA injects trainable low-rank matrices alongside the frozen pretrained weights.

```mermaid
graph TD
    A[Input Features] --> B[Original Linear Layer]
    A --> C[LoRA Block A: down-projection]
    C --> D[LoRA Block B: up-projection]
    D --> E[Scaling Factor α/r]
    B --> F[Addition]
    E --> F
    F --> G[Output Features]
    
    style C fill:#e1f5fe
    style D fill:#e1f5fe
    style E fill:#e1f5fe
```

## Core LoRA Implementation

### LoRA Block Structure

The fundamental LoRA block ([`lora.py`](lora.py#L8-L29)) implements a two-layer bottleneck architecture:

- **Matrix A**: Down-projects from input dimension to rank `r` (default 16)
- **Matrix B**: Up-projects from rank `r` back to output dimension
- **Scaling factor**: α controls the magnitude of LoRA contributions

```python
class lora_block(nn.Cell):
    def __init__(self, in_dims, out_dims, hid_dims=16, shard=None):
        super().__init__()
        self.dim = in_dims
        self.alpha = 1
        self.A = nn.Dense(in_dims, hid_dims, has_bias=False, weight_init='normal')
        self.B = nn.Dense(hid_dims, out_dims, has_bias=False, weight_init='zeros')
```

The initialization strategy is critical: Matrix A uses normal initialization while Matrix B starts with zeros, ensuring the LoRA contribution begins at zero and gradually adapts during training.

### Integration with Retention Mechanism

LoRA is seamlessly integrated into the multi-head retention layers ([`retention.py`](retention.py#L63-L64), [`retention.py`](retention.py#L170-L171)). When `lora > 0`, the system creates LoRA blocks for all projection layers:

- **Query, Key, Value projections** in MHRetention
- **Update and Output projections** in both MHRetention and GatedLinearUnit

> [!TIP]
> The conditional LoRA activation allows the same model architecture to support both full fine-tuning (lora=0) and parameter-efficient fine-tuning (lora>0) modes without code changes.

## Parameter Efficiency Analysis

### Memory Savings Calculation

The parameter reduction follows the formula: `Original: d×d → LoRA: d×r + r×d = 2×d×r`

For CellFM's configuration ([`config.py`](config.py#L11)):
- **Embedding dimension**: 1536
- **Default LoRA rank**: 16
- **Reduction ratio**: 2×16/1536 ≈ 2.1% of original parameters

### Computational Flow

During forward pass ([`retention.py`](retention.py#L117-L123)), LoRA contributions are computed and added to the original projections:

```python
if self.lora > 0:
    q_, k_, v_, u_ = self.lora_compute(x, y)
    q = self.add(q, q_)
    k = self.add(k, k_)
    v = self.add(v, v_)
    u = self.add(u, u_)
```

This design maintains the original computational graph while adding minimal overhead.

## Weight Merging Strategy

CellFM implements an efficient weight merging mechanism ([`retention.py`](retention.py#L99-L105), [`retention.py`](retention.py#L177-L181)) that combines LoRA weights with the original weights:

```python
def combine_weight(self):
    self.q_proj.weight = self.q_proj.weight + self.lora_q.update_weight()
    # ... similar for other projections
    self.lora = 0  # Disable LoRA after merging
```

The [`update_weight()`](lora.py#L22-L25) method computes the effective LoRA weight matrix as `B^T × A × α`, which can be directly added to the original weights.

> [!TIP]
> Weight merging enables deployment without LoRA overhead, converting the adapted model back to standard architecture while preserving learned adaptations.

## Configuration and Usage

### LoRA Configuration Options

The system provides flexible LoRA configuration through the Config class ([`config.py`](config.py#L5), [`config.py`](config.py#L32)):

| Parameter | Default | Description |
|-----------|---------|-------------|
| `lora` | 0 | LoRA rank (0 disables LoRA) |
| `alpha` | 0 | Scaling factor (defaults to 1) |

### Distributed Training Support

LoRA blocks support distributed training through the `set_shard()` method ([`lora.py`](lora.py#L19-L21)), enabling data and model parallelism:

```python
def set_shard(self, dp, mp):
    self.A.matmul.shard(((dp,1),(1,1)))
    self.B.matmul.shard(((dp,1),(1,1)))
```

## Biological Applications

The parameter-efficient design makes CellFM particularly suitable for:

- **Rapid task adaptation**: Fine-tune for specific cell types or conditions
- **Multi-task learning**: Maintain separate LoRA weights for different biological questions
- **Resource-constrained environments**: Deploy on limited hardware while maintaining performance

For practical implementation examples, see the fine-tuning tutorials in [Cell Type Annotation](11-cell-type-annotation) and [Gene Function Prediction](12-gene-function-prediction), which demonstrate LoRA adaptation strategies for specific biological applications.