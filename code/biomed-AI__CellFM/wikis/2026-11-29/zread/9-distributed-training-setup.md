

CellFM implements a sophisticated distributed training framework built on MindSpore's parallel computing capabilities, designed specifically for large-scale single-cell RNA sequencing (scRNA-seq) model training across multiple nodes and devices. The setup supports both data parallelism and gradient synchronization, enabling efficient training of models with billions of parameters.

## Architecture Overview

The distributed training architecture follows a scheduler-worker pattern with the following key components:

```mermaid
graph TB
    A[Scheduler Process] --> B[Worker Process 0]
    A --> C[Worker Process 1]
    A --> D[Worker Process N]
    B --> E[Data Parallel Training]
    C --> F[Data Parallel Training]
    D --> G[Data Parallel Training]
    E --> H[Gradient AllReduce]
    F --> H
    G --> H
    H --> I[Parameter Update]
    I --> E
    I --> F
    I --> G
```

The system utilizes MindSpore's communication primitives for efficient gradient aggregation and parameter synchronization across multiple Ascend NPU devices.

## Core Training Components

### Main Training Script

The primary training logic is implemented in [`train.py`](train.py#L33-L143), which handles both single-node and distributed training modes. Key aspects include:

**Argument parsing and initialization**:
- `--dist` flag enables distributed training mode [train.py#L36]
- Device configuration for Ascend NPU targets [train.py#L45-L49]
- Rank and size detection for distributed setup [train.py#L51-L52]

**Distributed context configuration**:
```python
if args.dist:
    ms.set_auto_parallel_context(
        parallel_mode=ms.ParallelMode.DATA_PARALLEL, 
        parameter_broadcast=True,
        gradients_mean=True,
        comm_fusion={"allreduce": {"mode": "auto", "config": None}},
    )
    init()
    rank_id = get_rank()
    rank_size = get_group_size()
```
[train.py#L66-L76]

### Distributed Training Scripts

#### Single Node Training

The [`1node_train.sh`](1node_train.sh#L1-L40) script orchestrates local distributed training:

**Environment setup**:
- Sets `MS_WORKER_NUM` to control worker processes [1node_train.sh#L18]
- Configures scheduler host and port [1node_train.sh#L19-L20]
- Implements process synchronization through file-based signaling [1node_train.sh#L61-L65]

**Process management**:
- Launches one scheduler process [1node_train.sh#L23]
- Spawns multiple worker processes in parallel [1node_train.sh#L25-L33]
- Each worker receives unique `MS_NODE_ID` for identification [1node_train.sh#L28]

#### Multi-Node Training

For large-scale deployments, CellFM provides specialized scripts:

**Scheduler script** ([`scheduler_sc100m.sh`](scheduler_sc100m.sh#L1-L47)):
- Configures 32 total workers across multiple nodes [scheduler_sc100m.sh#L25]
- Sets up network communication parameters [scheduler_sc100m.sh#L28-L29]
- Handles scheduler initialization and coordination

**Worker script** ([`worker_sc100m.sh`](worker_sc100m.sh#L1-L42)):
- Manages worker process allocation across nodes [worker_sc100m.sh#L25-L33]
- Implements distributed job execution with proper node identification
- Supports scaling to hundreds of NPU devices

## Advanced Training Features

### Loss Scale Management

CellFM implements dynamic loss scaling for numerical stability in mixed-precision training:

**Loss scale wrapper** ([`utils.py`](utils.py#L116-L158)):
- Custom `WrapperWithLossScaleCell` extends MindSpore's training cell
- Handles overflow detection across distributed devices [utils.py#L97-L106]
- Implements gradient clipping and scaling [utils.py#L133-L150]

**Overflow detection**:
- Distributed status checking via all-reduce operations [utils.py#L99]
- Automatic loss scale adjustment based on overflow conditions [utils.py#L153-L157]

### Checkpoint Management

The training system includes robust checkpoint handling:

**Checkpoint configuration** [train.py#L122-L127]:
- Configurable save intervals (every 5000 steps)
- Limited checkpoint retention (maximum 2 files)
- Integrated save disabled for distributed consistency

**Rank-specific storage** [train.py#L130]:
- Each rank saves to separate directories
- Only rank 0 handles summary collection and checkpoint saving

### Dataset Distribution

Data parallelism is implemented through careful dataset sharding:

**Dataset building** [train.py#L88-L96]:
- Rank-aware data distribution
- Proper padding and zero handling
- Batch size configuration per device

## Configuration Management

Training parameters are centralized in [`config.py`](config.py#L1-L57):

**Model architecture parameters**:
- Encoder dimensions: 1536 [config.py#L11]
- Number of layers: 40 [config.py#L12]
- Attention heads: 48 [config.py#L13]

**Training hyperparameters**:
- Learning rate range: 1e-7 to 1e-6 [config.py#L2-L4]
- Sequence length: 2048 [config.py#L7-L8]
- Dropout rate: 0.1 [config.py#L10]

## Performance Optimization

### Memory Management

The system implements several memory optimization strategies:

**Gradient checkpointing** [config.py#L17]:
- Recomputation enabled for memory efficiency
- Trade-off between computation and memory usage

**Mixed precision training**:
- FP16 computation for reduced memory footprint [train.py#L105]
- Dynamic loss scaling for numerical stability

### Communication Optimization

**Gradient fusion** [train.py#L71]:
- Automatic all-reduce fusion for improved bandwidth utilization
- Configurable communication patterns

**Parameter broadcasting** [train.py#L69]:
- Efficient parameter synchronization across ranks
- Reduced communication overhead

## Usage Guidelines

### Local Development

For single-node distributed training:
```bash
bash 1node_train.sh train.py 4 100 dataset_name
```

### Production Deployment

For multi-node training:
1. Deploy scheduler script on head node
2. Launch worker scripts on compute nodes
3. Monitor training through rank-specific logs

### Monitoring and Debugging

**Log management**:
- Separate log files per worker process
- Scheduler coordination logs for synchronization tracking
- Performance metrics collection via MindSpore SummaryCollector

**Checkpoint recovery**:
- Automatic checkpoint path tracking [train.py#L140-L143]
- Rank-aware checkpoint loading
- Pretrained model integration support

This distributed training setup enables CellFM to scale efficiently across multiple nodes while maintaining training stability and performance, making it suitable for large-scale single-cell analysis tasks.

For comprehensive training configuration details, see [Training Configuration and Hyperparameters](8-training-configuration-and-hyperparameters). To understand the underlying model architecture, refer to [CellFM Core Model Design](5-cellfm-core-model-design).