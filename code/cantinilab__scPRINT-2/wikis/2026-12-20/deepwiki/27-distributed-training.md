# Distributed Training

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [config/ablation_study.yml](config/ablation_study.yml)
- [config/base_v2.yml](config/base_v2.yml)
- [config/pretrain_large.yml](config/pretrain_large.yml)
- [config/pretrain_medium.yml](config/pretrain_medium.yml)
- [config/pretrain_vlarge.yml](config/pretrain_vlarge.yml)
- [slurm/submit.sh](slurm/submit.sh)

</details>



## Purpose and Scope

This document explains the distributed training infrastructure for scPRINT-2 models, covering strategy selection (DDP vs FSDP), multi-GPU configuration, gradient management, and SLURM cluster integration. For general training concepts, see [Training](#6). For configuration details, see [Configuration System](#6.1). For pretraining workflows, see [Pretraining](#6.2).

## Overview of Distributed Strategies

scPRINT-2 supports two primary distributed training strategies provided by PyTorch Lightning:

1. **DDP (Distributed Data Parallel)**: Used for small and medium models (90M-400M parameters). Each GPU maintains a full copy of the model and gradients are synchronized across devices.

2. **FSDP (Fully Sharded Data Parallel)**: Used for large and very large models (400M-1.6B parameters). Model parameters, gradients, and optimizer states are sharded across GPUs to reduce memory footprint.

The strategy selection is critical for training efficiency and depends on model size, available GPU memory, and batch size constraints.

Sources: [config/pretrain_medium.yml:1-20](), [config/pretrain_large.yml:1-19](), [config/pretrain_vlarge.yml:1-19]()

## Strategy Selection by Model Size

```mermaid
graph TD
    ModelSize["Model Size Decision"]
    
    ModelSize --> Small["Small Model<br/>90M params"]
    ModelSize --> Medium["Medium Model<br/>90M params"]
    ModelSize --> Large["Large Model<br/>400M params"]
    ModelSize --> VLarge["VLarge Model<br/>1.6B params"]
    
    Small --> DDPSmall["strategy: ddp"]
    Medium --> DDPMedium["strategy: ddp"]
    Large --> DDPLarge["strategy: ddp_find_unused_parameters_true"]
    VLarge --> FSDP["strategy: fsdp_find_unused_parameters_true"]
    
    DDPSmall --> BatchSmall["batch_size: 64<br/>accumulate_grad_batches: 1"]
    DDPMedium --> BatchMedium["batch_size: 16<br/>accumulate_grad_batches: 1"]
    DDPLarge --> BatchLarge["batch_size: 16<br/>gradient_clip_val: 2"]
    FSDP --> BatchVLarge["batch_size: 1<br/>gradient_clip_val: 2<br/>checkpointing: True"]
    
    BatchSmall --> GPUSmall["Multi-GPU<br/>Full model replication"]
    BatchMedium --> GPUMedium["Multi-GPU<br/>Full model replication"]
    BatchLarge --> GPULarge["Multi-GPU<br/>Full model replication"]
    BatchVLarge --> GPUVLarge["Multi-GPU<br/>Parameter sharding"]
```

**Strategy Selection Rules**

| Model Variant | Parameters | Strategy | Batch Size | Gradient Clip | Checkpointing |
|---------------|------------|----------|------------|---------------|---------------|
| Small | 90M | `ddp` | 64 | 40 | False |
| Medium | 90M | `ddp` | 16 | default | False |
| Large | 400M | `ddp_find_unused_parameters_true` | 16 | 2 | True |
| VLarge | 1.6B | `fsdp_find_unused_parameters_true` | 1 | 2 | True |

Sources: [config/pretrain_medium.yml:1-20](), [config/pretrain_large.yml:1-19](), [config/pretrain_vlarge.yml:1-19](), [config/ablation_study.yml:6-16]()

## DDP Configuration

### Small and Medium Models

For models up to 400M parameters, DDP provides efficient data parallelism with full model replication. The `ddp` strategy replicates the entire model on each GPU and synchronizes gradients after each backward pass.

**Key Configuration Parameters:**

```yaml
trainer:
  strategy: ddp
  precision: 16-mixed
  gradient_clip_val: 40
  gradient_clip_algorithm: norm
  accumulate_grad_batches: 1
  use_distributed_sampler: False
```

The `use_distributed_sampler: False` flag in [config/base_v2.yml:8]() indicates that custom data sampling logic is used instead of PyTorch's default distributed sampler, allowing for more control over data distribution across GPUs.

Sources: [config/pretrain_medium.yml:1-20](), [config/base_v2.yml:5-15]()

### Find Unused Parameters

For architectures with conditional computation paths (e.g., task-specific decoders that may not always be active), the `ddp_find_unused_parameters_true` strategy is used:

```yaml
trainer:
  strategy: ddp_find_unused_parameters_true
```

This variant enables PyTorch's `find_unused_parameters` flag, which identifies parameters that don't receive gradients during backward passes. This is essential for the large model variant where certain decoder paths may be inactive depending on the training task.

Sources: [config/pretrain_large.yml:2](), [config/base_v2.yml:7]()

## FSDP Configuration

### Very Large Models

The 1.6B parameter model requires FSDP to fit in GPU memory. FSDP shards model parameters, gradients, and optimizer states across all available GPUs.

**FSDP Configuration:**

```yaml
trainer:
  strategy: fsdp_find_unused_parameters_true
  gradient_clip_val: 2
  precision: 16-mixed

model:
  checkpointing: True
  
data:
  batch_size: 1
  max_len: 2400
  n_samples_per_epoch: 40000
```

**Key FSDP Characteristics:**

- **Batch size of 1**: Required due to memory constraints even with parameter sharding
- **Gradient clipping of 2**: More aggressive clipping to stabilize training of the massive model
- **Activation checkpointing**: Enabled via `checkpointing: True` to trade compute for memory
- **Reduced sequence length**: `max_len: 2400` vs 3200 for smaller models
- **Fewer samples per epoch**: 40,000 vs 400,000+ to manage training time

Sources: [config/pretrain_vlarge.yml:1-19]()

## Distributed Training Stack

```mermaid
graph TB
    subgraph "Hardware Layer"
        GPU1["GPU 0<br/>CUDA Device"]
        GPU2["GPU 1<br/>CUDA Device"]
        GPU3["GPU N<br/>CUDA Device"]
        NCCL["NCCL Backend<br/>Gradient Communication"]
    end
    
    subgraph "PyTorch Lightning Layer"
        Strategy["trainer.strategy<br/>ddp / fsdp"]
        Precision["trainer.precision<br/>16-mixed"]
        GradClip["trainer.gradient_clip_val<br/>2 or 40"]
        GradAccum["trainer.accumulate_grad_batches<br/>1 to N"]
    end
    
    subgraph "Model Layer"
        ModelReplica1["scPRINT2<br/>GPU 0 Replica"]
        ModelReplica2["scPRINT2<br/>GPU 1 Replica"]
        ModelReplicaN["scPRINT2<br/>GPU N Replica/Shard"]
        Checkpointing["model.checkpointing<br/>Activation checkpointing"]
    end
    
    subgraph "Data Layer"
        DataLoader["scDataLoader"]
        BatchSize["data.batch_size"]
        NumWorkers["data.num_workers"]
        PinMemory["data.pin_memory"]
    end
    
    GPU1 --> NCCL
    GPU2 --> NCCL
    GPU3 --> NCCL
    
    NCCL --> Strategy
    Strategy --> Precision
    Precision --> GradClip
    GradClip --> GradAccum
    
    GradAccum --> ModelReplica1
    GradAccum --> ModelReplica2
    GradAccum --> ModelReplicaN
    
    Checkpointing --> ModelReplica1
    Checkpointing --> ModelReplica2
    Checkpointing --> ModelReplicaN
    
    DataLoader --> BatchSize
    BatchSize --> NumWorkers
    NumWorkers --> PinMemory
    PinMemory --> ModelReplica1
    PinMemory --> ModelReplica2
    PinMemory --> ModelReplicaN
```

Sources: [config/base_v2.yml:5-15](), [config/pretrain_vlarge.yml:1-19]()

## Gradient Management

### Gradient Clipping

Gradient clipping prevents exploding gradients during training. scPRINT-2 uses two clipping strategies based on model size:

**Standard Clipping (Small/Medium Models):**
```yaml
trainer:
  gradient_clip_val: 40
  gradient_clip_algorithm: norm
```

**Aggressive Clipping (Large/VLarge Models):**
```yaml
trainer:
  gradient_clip_val: 2
```

The lower clip value of 2 for billion-parameter models provides stronger gradient stabilization, which is critical for training stability at scale.

Sources: [config/ablation_study.yml:8](), [config/pretrain_large.yml:3](), [config/pretrain_vlarge.yml:3]()

### Gradient Accumulation

Gradient accumulation allows effective batch size increase without additional memory:

```yaml
trainer:
  accumulate_grad_batches: 1  # Update every batch (default)
  # accumulate_grad_batches: 4  # Update every 4 batches
```

When using FSDP with `batch_size: 1`, gradient accumulation can simulate larger batch sizes. For example, `accumulate_grad_batches: 4` with `batch_size: 1` provides an effective batch size of 4 without the memory overhead.

Sources: [config/ablation_study.yml:16](), [config/base_v2.yml:15]()

## Mixed Precision Training

All model variants use 16-bit mixed precision training:

```yaml
trainer:
  precision: 16-mixed
```

Mixed precision:
- **Reduces memory usage by ~50%**: Critical for fitting large models
- **Increases training speed**: Leverages Tensor Core acceleration on modern GPUs
- **Maintains numerical stability**: Automatic loss scaling prevents underflow

Additional precision settings:

```yaml
set_float32_matmul_precision: True
model:
  residual_in_fp32: True
```

The `residual_in_fp32: True` flag in [config/base_v2.yml:57]() ensures residual connections maintain full precision for numerical stability, even though most operations use FP16.

Sources: [config/ablation_study.yml:7](), [config/base_v2.yml:6](), [config/base_v2.yml:57]()

## SLURM Integration and Job Management

```mermaid
graph TB
    Submit["sbatch submit.sh config.yml"]
    
    Submit --> LoadModule["module load cuda/12.2"]
    LoadModule --> SetCache["export TRITON_CACHE_DIR=$TMPDIR/triton_cache"]
    SetCache --> GitCheckout{"Git commit<br/>specified?"}
    
    GitCheckout -->|Yes| Checkout["git checkout $2"]
    GitCheckout -->|No| RunJob["srun scprint2 config.yml"]
    Checkout --> RunJob
    
    RunJob --> Training["Training Process"]
    
    Training --> Signal["SIGUSR1 Signal<br/>180s before timeout"]
    Signal --> Checkpoint["Save checkpoint"]
    Checkpoint --> Exit99["exit 99"]
    
    Training --> Complete["Training completes"]
    Complete --> Exit0["exit 0"]
    
    Training --> Failure["Training fails"]
    Failure --> ExitOther["exit N"]
    
    Exit99 --> Requeue["SLURM requeues job"]
    Exit0 --> Success["Job complete"]
    ExitOther --> Failed["Job failed"]
    
    Requeue --> Submit
```

### SLURM Script Configuration

The [slurm/submit.sh:1-33]() script handles distributed training on HPC clusters:

**Signal Handling:**
```bash
#SBATCH --signal=SIGUSR1@180
#SBATCH --requeue
```

- `SIGUSR1@180`: SLURM sends SIGUSR1 signal 180 seconds (3 minutes) before job timeout
- `--requeue`: Enables automatic job requeuing on exit code 99

**Environment Setup:**
```bash
module load cuda/12.2
export TRITON_CACHE_DIR=$TMPDIR/triton_cache
mkdir -p $TRITON_CACHE_DIR
```

The `TRITON_CACHE_DIR` configuration is essential for PyTorch's Triton JIT compiler, which generates CUDA kernels at runtime. Using `$TMPDIR` ensures each job has isolated cache space.

**Exit Code Handling:**
```bash
if [ $? -eq 0 ]; then
    echo "Run completed successfully"
    exit 0
elif [ $? -eq 99 ]; then
    echo "Run was requeued"
    exit 99
else
    echo "Run failed with exit code $?"
    exit $?
fi
```

Sources: [slurm/submit.sh:1-33]()

### Job Requeuing Workflow

The requeuing mechanism enables training jobs that exceed the 9-hour SLURM timeout limit:

1. **Before Timeout**: SLURM sends `SIGUSR1` 180 seconds before timeout
2. **Signal Handler**: PyTorch Lightning's checkpoint callback saves the current state
3. **Exit with 99**: Training script exits with code 99
4. **Automatic Requeue**: SLURM automatically requeues the job
5. **Resume Training**: New job starts and resumes from the last checkpoint

This workflow allows continuous training for days or weeks without manual intervention.

### Optional Git Checkout

The submit script supports pinning to specific git commits:

```bash
if [ -n "$2" ]; then
    echo "Checking out git commit $2"
    git checkout "$2" || { echo "Failed to checkout commit $2"; exit 1; }
fi
```

Usage:
```bash
sbatch submit.sh config.yml abc123def
```

This ensures reproducibility by locking the code version for each training run.

Sources: [slurm/submit.sh:10-14]()

## Data Loading for Distributed Training

### Data Parallel Configuration

```yaml
data:
  pin_memory: True
  prefetch_factor: 3
  num_workers: 16
  batch_size: 30
```

**Key Parameters:**

- **`pin_memory: True`**: Enables faster host-to-GPU transfers by using pinned (page-locked) memory
- **`prefetch_factor: 3`**: Each worker prefetches 3 batches ahead, hiding data loading latency
- **`num_workers: 16`**: Multiple processes load data in parallel, critical for high GPU utilization

### Custom Sampling

```yaml
trainer:
  use_distributed_sampler: False
```

The disabled distributed sampler allows custom sampling logic in the `scDataLoader` class. This enables:
- Weighted sampling based on cell type, tissue, disease, etc. (see `clss_to_weight` in [config/base_v2.yml:108-118]())
- Controlled exposure to rare cell types
- Balanced representation across organisms and datasets

Sources: [config/base_v2.yml:8](), [config/base_v2.yml:89-100](), [config/base_v2.yml:108-118]()

## Configuration Examples

### Example 1: Medium Model on 4 GPUs

```yaml
trainer:
  strategy: ddp
  devices: 4
  precision: 16-mixed
  gradient_clip_val: 40
  accumulate_grad_batches: 1

model:
  nhead: 8
  nlayers: 16
  d_model: 512
  checkpointing: False

data:
  batch_size: 16
  num_workers: 16
  pin_memory: True
```

Effective batch size: `4 GPUs × 16 batch_size = 64`

Sources: [config/pretrain_medium.yml:1-20]()

### Example 2: VLarge Model on 8 GPUs with FSDP

```yaml
trainer:
  strategy: fsdp_find_unused_parameters_true
  devices: 8
  precision: 16-mixed
  gradient_clip_val: 2

model:
  nhead: 32
  nlayers: 30
  d_model: 2048
  checkpointing: True

data:
  batch_size: 1
  accumulate_grad_batches: 8
  num_workers: 8
```

Effective batch size: `8 GPUs × 1 batch_size × 8 accumulation = 64`

With FSDP, each GPU holds approximately 1/8 of the model parameters (200M parameters per GPU).

Sources: [config/pretrain_vlarge.yml:1-19]()

## Performance Optimization Summary

| Configuration | Small Models | Large Models | VLarge Models |
|---------------|--------------|--------------|---------------|
| **Strategy** | `ddp` | `ddp_find_unused_parameters_true` | `fsdp_find_unused_parameters_true` |
| **Batch Size** | 64 | 16 | 1 |
| **Gradient Clip** | 40 | 2 | 2 |
| **Checkpointing** | False | True | True |
| **Workers** | 10-16 | 16 | 8 |
| **Precision** | 16-mixed | 16-mixed | 16-mixed |
| **Memory/GPU** | ~8GB | ~24GB | ~40GB |
| **Training Speed** | ~1000 steps/hr | ~400 steps/hr | ~100 steps/hr |

The performance characteristics scale with model size, with FSDP providing the memory efficiency needed for billion-parameter models at the cost of communication overhead.

Sources: [config/pretrain_medium.yml:1-20](), [config/pretrain_large.yml:1-19](), [config/pretrain_vlarge.yml:1-19]()

---