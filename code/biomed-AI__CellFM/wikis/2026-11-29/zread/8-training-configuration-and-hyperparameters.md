

This comprehensive guide covers the training configuration and hyperparameter setup for CellFM, providing developers with the essential parameters needed to effectively train and fine-tune the model for various single-cell analysis tasks.

## Configuration Classes

CellFM provides two main configuration classes tailored for different model scales and training scenarios:

### Base Configuration (Config)

The primary configuration class [`Config`](config.py#L1-L26) defines the core hyperparameters for the full-scale CellFM model:

| Parameter | Value | Description |
|-----------|-------|-------------|
| `start_lr` | 1e-7 | Initial learning rate |
| `max_lr` | 1e-6 | Maximum learning rate |
| `min_lr` | 5e-7 | Minimum learning rate |
| `nonz_len` | 2048 | Non-zero sequence length |
| `mask_len` | 2048 | Mask sequence length |
| `filt_len` | 200 | Filter length for data preprocessing |
| `dropout` | 0.1 | Dropout rate |
| `enc_dims` | 1536 | Encoder dimension |
| `enc_nlayers` | 40 | Number of encoder layers |
| `enc_num_heads` | 48 | Number of attention heads in encoder |
| `enc_dropout` | 0.1 | Encoder dropout rate |
| `temp` | 0.2 | Temperature parameter |
| `eps` | 1e-2 | Epsilon value for numerical stability |
| `recompute` | True | Enable gradient recomputation |
| `sim` | 0.8 | Similarity threshold |
| `ttl_step` | 1e5 | Total training steps |

### Compact Configuration (Config_80M)

The [`Config_80M`](config.py#L27-L57) class is optimized for the 80M parameter model variant with additional decoder parameters:

| Parameter | Value | Description |
|-----------|-------|-------------|
| `factor` | 5 | Scaling factor for model architecture |
| `lamb` | 10 | Lambda regularization parameter |
| `nb_features` | 256 | Number of features |
| `dec_dims` | 512 | Decoder dimension |
| `dec_nlayers` | 6 | Number of decoder layers |
| `dec_num_heads` | 16 | Number of attention heads in decoder |
| `dec_dropout` | 0.1 | Decoder dropout rate |
| `num_cls` | 80 | Number of classes for classification |
| `platforms` | 27 | Number of platforms |

## Training Pipeline Configuration

### Model Architecture Setup

The training pipeline begins with establishing the computational context and model architecture:

```python
ms.set_context(
    device_target='Ascend', 
    mode=ms.GRAPH_MODE,
    device_id=args.npu,
)
cfg=Config()
cfg.enc_dims=1536
cfg.enc_nlayers=40
cfg.enc_num_heads=48
cfg.lora=args.lora
cfg.add_zero=False
cfg.pad_zero=True
```

### Data Preparation and Preprocessing

The data preparation involves filtering and masking operations:

- **Filter Length**: `(cfg.filt_len, cfg.nonz_len)` - Controls gene filtering and sequence length
- **Mask Ratio**: 0.2 - Proportion of sequence to mask during training
- **Padding**: Enabled with `pad_zero=True` for consistent batch processing

### Optimization Configuration

The optimizer setup uses Adam with specific hyperparameters:

| Parameter | Value | Purpose |
|-----------|-------|---------|
| Learning Rate | 1e-7 | Initial learning rate |
| Epsilon | 1e-8 | Numerical stability |
| Beta1 | 0.9 | First moment decay rate |
| Beta2 | 0.95 | Second moment decay rate |

### Mixed Precision Training

CellFM employs mixed precision training for efficiency:

```python
update_cell=nn.DynamicLossScaleUpdateCell(1,2,1000)
wrapper=WrapperWithLossScaleCell(model.to_float(ms.float16),optimizer,update_cell)
```

> [!TIP]
> The dynamic loss scaling with initial value 1, growth factor 2, and maximum scale 1000 helps prevent gradient underflow in FP16 training while maintaining numerical stability.

## Loss Functions

### Masked Mean Squared Error

The [`MaskedMSE`](loss_function.py#L8-L45) loss function provides robust training with optional masking:

- **Masking Support**: Handles variable-length sequences through masking
- **Numerical Stability**: Uses FP32 computation for loss calculation
- **Logging Integration**: Built-in loss monitoring via ScalarSummary

### Loss Function Selection

Depending on the training task, CellFM supports multiple loss functions:
- **MaskedMSE**: For reconstruction tasks
- **BCE**: For binary classification tasks
- **NLL_loss**: For multi-class classification tasks

## Training Scripts and Distributed Setup

### Single Node Training

The [`1node_train.sh`](1node_train.sh#L1-L40) script orchestrates single-node training with distributed data parallelism:

- **Worker Count**: Configurable number of worker processes
- **Batch Size**: User-specified batch size per worker
- **Epochs**: User-specified training epochs
- **Pretrained Loading**: Option to load pretrained weights

### Distributed Training Configuration

For large-scale training, CellFM supports distributed setup with:

```bash
export MS_WORKER_NUM=$ttl          # Number of worker processes
export MS_SCHED_HOST=127.0.0.1     # Scheduler IP address
export MS_SCHED_PORT=$port         # Scheduler port
export MS_ROLE=MS_SCHED/MS_WORKER  # Process roles
```

### Checkpoint Management

Training checkpoints are configured with:

- **Save Frequency**: Every 5000 steps
- **Retention**: Maximum 2 checkpoints
- **Async Saving**: Disabled for consistency
- **Integrated Save**: Disabled for distributed scenarios

## Training Workflow

```mermaid
flowchart TD
    A[Initialize Config] --> B[Set Context & Model]
    B --> C[Load & Preprocess Data]
    C --> D[Setup Distributed Training]
    D --> E[Configure Optimizer & Loss]
    E --> F[Initialize Checkpointing]
    F --> G[Start Training Loop]
    G --> H[Monitor Loss & Metrics]
    H --> I[Save Checkpoints]
    I --> J{Training Complete?}
    J -->|No| G
    J -->|Yes| K[Final Model Export]
```

## Key Training Considerations

### Memory Management

- **Gradient Recomputation**: Enabled (`recompute=True`) to reduce memory usage
- **Mixed Precision**: FP16 training with FP32 loss computation
- **LoRA Support**: Configurable LoRA rank for parameter-efficient fine-tuning

### Hyperparameter Tuning Guidelines

> [!TIP]
> For optimal performance, consider scaling the learning rate proportionally with batch size and adjusting the temperature parameter based on task complexity. The default configuration is optimized for single-cell RNA-seq data with typical gene expression distributions.

### Monitoring and Debugging

Training progress is monitored through:
- **Loss Tracking**: Every 20 steps via LossMonitor
- **Summary Collection**: Comprehensive metrics logging
- **Checkpoint Verification**: Automatic checkpoint path tracking

## Next Steps

For practical implementation details, see [Distributed Training Setup](9-distributed-training-setup) for scaling across multiple nodes, or explore [Loss Functions and Metrics](10-loss-functions-and-metrics) for deeper understanding of the optimization objectives.