# SLURM Integration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/main.yml](.github/workflows/main.yml)
- [.github/workflows/release.yml](.github/workflows/release.yml)
- [config/ablation_study.yml](config/ablation_study.yml)
- [config/base_v2.yml](config/base_v2.yml)
- [scprint2/cli.py](scprint2/cli.py)
- [slurm/submit.sh](slurm/submit.sh)

</details>



## Purpose and Scope

This document explains how scPRINT-2 integrates with SLURM (Simple Linux Utility for Resource Management) for distributed training on HPC clusters. It covers the submission script architecture, timeout configuration, fault tolerance through job requeuing, and environment setup for long-running training jobs.

For information about the overall training infrastructure, see [Training](#6). For distributed training strategies (DDP/FSDP), see [Distributed Training](#6.4). For CLI commands and options, see [Command-Line Interface](#7.1).

---

## Overview

scPRINT-2 provides SLURM integration specifically designed for training large transformer models (90M-1.6B parameters) on HPC clusters. The integration handles:

- **Job submission** through standardized batch scripts
- **Fault tolerance** via automatic requeuing on timeout
- **Signal handling** with 180-second pre-timeout notifications
- **Environment configuration** including CUDA modules and cache directories
- **Timeout management** with 9-hour distributed training limits
- **Version control** with optional git commit checkouts

The SLURM integration is separate from the Docker and local development workflows but shares the same CLI commands and configuration system.

Sources: [slurm/submit.sh:1-33](), [scprint2/cli.py:25]()

---

## Submission Script Architecture

The primary SLURM integration is implemented in `submit.sh`, which serves as a wrapper around the scPRINT-2 CLI. The script handles job configuration, environment setup, and fault-tolerant execution.

### Script Structure

```mermaid
graph TB
    subgraph "SLURM Batch Directives"
        MultiThread["#SBATCH --hint=nomultithread<br/>Disable hyperthreading"]
        Signal["#SBATCH --signal=SIGUSR1@180<br/>Send signal 180s before timeout"]
        Requeue["#SBATCH --requeue<br/>Enable automatic requeuing"]
    end
    
    subgraph "Initialization"
        Ulimit["ulimit -c 0<br/>Disable core dumps"]
        Echo["echo 'Running scprint2 $1'<br/>Log command"]
        GitCheck{"Second parameter<br/>provided?"}
        GitCheckout["git checkout $2<br/>Checkout specific commit"]
    end
    
    subgraph "Environment Setup"
        ModuleLoad["module load cuda/12.2<br/>Load CUDA toolkit"]
        TritonDir["export TRITON_CACHE_DIR=$TMPDIR/triton_cache<br/>Set Triton cache location"]
        MkdirCache["mkdir -p $TRITON_CACHE_DIR<br/>Create cache directory"]
    end
    
    subgraph "Execution"
        Srun["srun scprint2 $1<br/>--trainer.default_root_dir ./$SLURM_JOB_ID<br/>Execute training command"]
    end
    
    subgraph "Exit Handling"
        CheckExit{"Exit code?"}
        Success["exit 0<br/>Success"]
        Requeue99["exit 99<br/>Requeue job"]
        Failure["exit $?<br/>Propagate error"]
    end
    
    MultiThread --> Signal
    Signal --> Requeue
    Requeue --> Ulimit
    Ulimit --> Echo
    Echo --> GitCheck
    GitCheck -->|Yes| GitCheckout
    GitCheck -->|No| ModuleLoad
    GitCheckout --> ModuleLoad
    ModuleLoad --> TritonDir
    TritonDir --> MkdirCache
    MkdirCache --> Srun
    Srun --> CheckExit
    CheckExit -->|0| Success
    CheckExit -->|99| Requeue99
    CheckExit -->|Other| Failure
```

**Diagram 1**: SLURM submission script flow showing SBATCH directives, initialization steps, environment setup, execution, and exit code handling with automatic requeuing logic.

Sources: [slurm/submit.sh:1-33]()

### SBATCH Directives

The script uses three critical SBATCH directives:

| Directive | Purpose | Impact |
|-----------|---------|--------|
| `--hint=nomultithread` | Disables hyperthreading | Ensures one process per physical core for better performance |
| `--signal=SIGUSR1@180` | Sends SIGUSR1 180 seconds before timeout | Allows graceful checkpoint saving before job termination |
| `--requeue` | Enables automatic job requeuing | Failed jobs automatically resubmit to queue |

Sources: [slurm/submit.sh:2-4]()

---

## Timeout and Fault Tolerance

scPRINT-2 implements a comprehensive timeout management system that coordinates between SLURM, PyTorch Lightning, and distributed training backends.

### Timeout Configuration Hierarchy

```mermaid
graph TD
    subgraph "SLURM Layer"
        SlurmTimeout["SLURM Job Time Limit<br/>Set via sbatch --time parameter"]
        Sigusr1["SIGUSR1 Signal<br/>180 seconds before timeout"]
    end
    
    subgraph "CLI Configuration"
        TimeoutConstant["TIMEOUT = 3600 * 9<br/>9 hours in seconds<br/>scprint2/cli.py:25"]
        BeforeInstantiate["before_instantiate_classes()<br/>Check for DDP/FSDP strategy"]
    end
    
    subgraph "Environment Variables"
        NcclTimeout["NCCL_TIMEOUT<br/>os.environ"]
        TorchTimeout["TORCH_DISTRIBUTED_TIMEOUT<br/>os.environ"]
        PlTimeout["PL_TRAINER_STRATEGY_TIMEOUT<br/>os.environ"]
    end
    
    subgraph "Trainer Configuration"
        InstantiateTrainer["instantiate_trainer()<br/>Override strategy timeout"]
        StrategyTimeout["trainer.strategy._timeout<br/>timedelta(seconds=TIMEOUT)"]
        SetupDistributed["trainer.strategy.setup_distributed()"]
    end
    
    subgraph "Exit Code Handling"
        NormalExit["Exit 0<br/>Normal completion"]
        RequeuExit["Exit 99<br/>Trigger requeue"]
        ErrorExit["Exit other<br/>Job failure"]
    end
    
    SlurmTimeout --> Sigusr1
    Sigusr1 -.notifies.-> TimeoutConstant
    TimeoutConstant --> BeforeInstantiate
    BeforeInstantiate --> NcclTimeout
    BeforeInstantiate --> TorchTimeout
    BeforeInstantiate --> PlTimeout
    NcclTimeout --> InstantiateTrainer
    TorchTimeout --> InstantiateTrainer
    PlTimeout --> InstantiateTrainer
    InstantiateTrainer --> StrategyTimeout
    StrategyTimeout --> SetupDistributed
    SetupDistributed --> NormalExit
    SetupDistributed --> RequeuExit
    SetupDistributed --> ErrorExit
    RequeuExit -.triggers.-> SlurmTimeout
```

**Diagram 2**: Timeout configuration hierarchy showing how the 9-hour timeout constant propagates from CLI through environment variables to the PyTorch Lightning trainer, coordinated with SLURM's signal handling for graceful shutdown and requeuing.

Sources: [scprint2/cli.py:25](), [scprint2/cli.py:343-354](), [scprint2/cli.py:363-380](), [slurm/submit.sh:3-4](), [slurm/submit.sh:20-32]()

### Signal Handling and Checkpointing

The SIGUSR1 signal allows the training process to:

1. **Detect impending timeout**: 180 seconds before SLURM terminates the job
2. **Save checkpoint**: PyTorch Lightning's callback system triggers `ModelCheckpoint`
3. **Exit with code 99**: Signals the SLURM script to requeue the job
4. **Resume training**: Next job instance loads from the last checkpoint

This mechanism enables training sessions longer than the maximum SLURM job duration by chaining multiple requeued jobs.

Sources: [slurm/submit.sh:3](), [slurm/submit.sh:24-27]()

### Environment Variables for Distributed Training

When using DDP or FSDP strategies, the CLI automatically sets three environment variables before trainer instantiation:

```python
# scprint2/cli.py:349-352
os.environ["NCCL_TIMEOUT"] = str(TIMEOUT)  # 9 hours in seconds
os.environ["TORCH_DISTRIBUTED_TIMEOUT"] = str(TIMEOUT)  # 9 hours in seconds
os.environ["PL_TRAINER_STRATEGY_TIMEOUT"] = str(TIMEOUT)
```

These variables prevent premature timeout errors during:
- Large gradient synchronization operations
- Checkpoint loading across multiple GPUs
- Collective communication in distributed training

Sources: [scprint2/cli.py:343-354]()

---

## Environment Setup

The submission script configures the HPC environment for GPU-accelerated deep learning.

### Module Loading

```bash
# slurm/submit.sh:16
module load cuda/12.2
```

Loads CUDA 12.2 toolkit, which includes:
- CUDA runtime libraries
- cuDNN for neural network operations
- NCCL for multi-GPU communication

Sources: [slurm/submit.sh:16]()

### Triton Cache Configuration

Triton is a GPU programming language used by PyTorch for kernel compilation. The script configures its cache location:

```bash
# slurm/submit.sh:17-18
export TRITON_CACHE_DIR=$TMPDIR/triton_cache
mkdir -p $TRITON_CACHE_DIR
```

This places the cache in the job's temporary directory (`$TMPDIR`), which:
- Provides fast local storage on the compute node
- Automatically cleans up after job completion
- Avoids conflicts between parallel jobs

Sources: [slurm/submit.sh:17-18]()

### Core Dump Prevention

```bash
# slurm/submit.sh:7
ulimit -c 0
```

Disables core dump generation, preventing large debug files from filling disk space during crashes. Core dumps are typically not useful for Python-level debugging and can consume significant storage.

Sources: [slurm/submit.sh:7]()

---

## Exit Code Handling and Requeuing

The submission script implements a three-tier exit code strategy for job management.

### Exit Code Logic

```mermaid
graph LR
    Start["srun scprint2 $1<br/>--trainer.default_root_dir ./$SLURM_JOB_ID"]
    CheckCode{"Exit code<br/>$?"}
    Zero["Exit 0<br/>Job completed successfully<br/>No requeue"]
    NineNine["Exit 99<br/>Triggered by SIGUSR1<br/>Automatic requeue"]
    Other["Exit other<br/>Job failed<br/>Propagate error code"]
    
    Start --> CheckCode
    CheckCode -->|"$? -eq 0"| Zero
    CheckCode -->|"$? -eq 99"| NineNine
    CheckCode -->|"otherwise"| Other
    
    NineNine -.requeues to.-> Start
```

**Diagram 3**: Exit code handling logic showing three distinct paths - successful completion (0), graceful timeout with requeue (99), and failure with error propagation (other codes).

Sources: [slurm/submit.sh:20-32]()

### Exit Code Meanings

| Exit Code | Meaning | Action | Use Case |
|-----------|---------|--------|----------|
| 0 | Success | Job completes, no requeue | Training finished all epochs |
| 99 | Requeue signal | Job automatically resubmits | SIGUSR1 received before timeout |
| Other | Error | Job fails, error logged | Out of memory, invalid config, code error |

The exit code 99 convention is a common pattern in SLURM environments for requesting automatic requeuing without manual intervention.

Sources: [slurm/submit.sh:20-32]()

---

## Version Control Integration

The submission script supports optional git commit checkout for reproducible experiments.

### Git Checkout Mechanism

```bash
# slurm/submit.sh:11-14
if [ -n "$2" ]; then
    echo "Checking out git commit $2"
    git checkout "$2" || { echo "Failed to checkout commit $2"; exit 1; }
fi
```

**Usage pattern**:
```bash
sbatch submit.sh "--config config/my_experiment.yml" "a1b2c3d4"
```

This checks out commit `a1b2c3d4` before running the experiment, ensuring:
- **Reproducibility**: Exact code version is known for each experiment
- **Ablation studies**: Different code versions can be tested systematically
- **Debugging**: Failed runs can be replayed with the exact code state

Sources: [slurm/submit.sh:11-14]()

---

## Usage Examples

### Basic Job Submission

Submit a training job with a configuration file:

```bash
sbatch submit.sh "fit --config config/base_v2.yml"
```

The script executes:
```bash
srun scprint2 fit --config config/base_v2.yml --trainer.default_root_dir ./$SLURM_JOB_ID
```

Sources: [slurm/submit.sh:19]()

### Job Submission with Specific Commit

Run an experiment with a specific code version:

```bash
sbatch submit.sh "fit --config config/ablation_study.yml" "commit_hash"
```

This checks out `commit_hash` before training, useful for:
- Reproducing published results
- Testing code changes systematically
- Running ablation studies with different implementations

Sources: [slurm/submit.sh:11-14]()

### Checkpoint Resume

When a job is requeued (exit 99), the next job instance automatically resumes from the last checkpoint because:

1. PyTorch Lightning saves checkpoints based on `ModelCheckpoint` callback
2. The `--trainer.default_root_dir ./$SLURM_JOB_ID` ensures consistent checkpoint location
3. SLURM preserves the job ID across requeues

To explicitly resume from a checkpoint:

```bash
sbatch submit.sh "fit --config config/base_v2.yml --ckpt_path ./12345/checkpoints/last.ckpt"
```

Sources: [slurm/submit.sh:19](), [config/base_v2.yml:26-30](), [config/ablation_study.yml:27-31]()

### Distributed Training Configuration

The timeout configuration automatically activates for DDP and FSDP strategies when specified in the config:

```yaml
# config/base_v2.yml:7
trainer:
  strategy: ddp_find_unused_parameters_true
```

This triggers the 9-hour timeout setup in the CLI:

```python
# scprint2/cli.py:343-354
if "fit" in self.config and self.config["fit"]["trainer"]["strategy"] in [
    "ddp",
    "ddp_find_unused_parameters_true",
    "fsdp",
]:
    import os
    os.environ["NCCL_TIMEOUT"] = str(TIMEOUT)  # 9 hours in seconds
    os.environ["TORCH_DISTRIBUTED_TIMEOUT"] = str(TIMEOUT)  # 9 hours in seconds
    os.environ["PL_TRAINER_STRATEGY_TIMEOUT"] = str(TIMEOUT)
```

Sources: [config/base_v2.yml:7](), [scprint2/cli.py:343-354](), [scprint2/cli.py:367-378]()

---

## Integration with Configuration System

The SLURM integration works seamlessly with scPRINT-2's YAML-based configuration system.

### Key Configuration Parameters

| Parameter | Location | Impact on SLURM Jobs |
|-----------|----------|---------------------|
| `trainer.precision` | `config/*.yml` | Determines memory usage, affects job resource requirements |
| `trainer.strategy` | `config/*.yml` | Triggers timeout configuration for DDP/FSDP |
| `trainer.gradient_clip_val` | `config/*.yml` | Affects training stability in long jobs |
| `trainer.accumulate_grad_batches` | `config/*.yml` | Enables larger effective batch sizes on limited GPUs |
| `trainer.max_epochs` | `config/*.yml` | Determines total job duration, may require multiple requeues |
| `trainer.callbacks` | `config/*.yml` | Configures checkpointing for fault tolerance |
| `data.batch_size` | `config/*.yml` | Primary factor in memory requirements |
| `data.num_workers` | `config/*.yml` | CPU thread count, should match SLURM CPU allocation |

### Example Configurations

**Small model configuration** (ablation_study.yml):
```yaml
trainer:
  precision: 16-mixed
  gradient_clip_val: 40
  max_epochs: 21
  accumulate_grad_batches: 1
data:
  batch_size: 64
  num_workers: 10
```

**Large model configuration** (base_v2.yml):
```yaml
trainer:
  precision: 16-mixed
  strategy: ddp_find_unused_parameters_true
  gradient_clip_val: 40
  accumulate_grad_batches: 1
data:
  batch_size: 30
  num_workers: 16
```

Sources: [config/ablation_study.yml:6-16](), [config/ablation_study.yml:84-85](), [config/base_v2.yml:5-15](), [config/base_v2.yml:98-100]()

---

## Troubleshooting

### Common Issues and Solutions

| Issue | Symptom | Solution |
|-------|---------|----------|
| Job times out before 9 hours | Exit code other than 99 | Ensure SLURM job time limit is ≥ 9 hours in sbatch command |
| NCCL timeout errors | Distributed training crashes | Verify `trainer.strategy` is set to DDP/FSDP in config |
| Triton compilation fails | CUDA kernel errors | Check `TRITON_CACHE_DIR` is writable and has sufficient space |
| Git checkout fails | Job exits with code 1 | Verify commit hash exists and working directory is clean |
| Checkpoint not found on resume | Training starts from scratch | Ensure `--trainer.default_root_dir` is set correctly |
| Out of memory | CUDA OOM errors | Reduce `data.batch_size` or increase `trainer.accumulate_grad_batches` |

### Debugging Commands

Check job status:
```bash
squeue -u $USER
```

View job output:
```bash
cat slurm-<job_id>.out
```

Inspect checkpoint directory:
```bash
ls -lh ./<job_id>/checkpoints/
```

Monitor GPU usage:
```bash
srun --jobid=<job_id> nvidia-smi
```

Sources: [slurm/submit.sh:1-33](), [scprint2/cli.py:343-354]()

---

## Relationship to Other Deployment Methods

The SLURM integration is one of three deployment methods:

1. **SLURM (this page)**: HPC clusters with job scheduling
2. **Docker** (see [Docker Containers](#7.3)): Containerized reproducible environments
3. **Local Development**: Direct CLI usage without job scheduling (see [Command-Line Interface](#7.1))

All three methods use the same:
- CLI commands and subcommands (`fit`, `predict`, `denoise`, `embed`, `gninfer`)
- YAML configuration files
- Checkpoint format and model architecture
- Data preprocessing pipeline

The key differences are:
- SLURM adds fault tolerance and job scheduling
- Docker adds environment reproducibility
- Local development provides fastest iteration

Sources: [scprint2/cli.py:1-381](), [slurm/submit.sh:1-33]()

---