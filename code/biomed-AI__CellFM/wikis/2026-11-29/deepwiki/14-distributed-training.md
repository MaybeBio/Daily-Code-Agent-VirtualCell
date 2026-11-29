# Distributed Training

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/model.png](figures/model.png)
- [readme.md](readme.md)
- [scheduler_sc100m.sh](scheduler_sc100m.sh)
- [worker_sc100m.sh](worker_sc100m.sh)

</details>



## Purpose and Scope

This document explains how to set up and run distributed training for CellFM across multiple computing devices or machines. Distributed training allows for faster training of CellFM models by parallelizing the computation across multiple processors. This is particularly useful when working with large datasets like the 100 million cell dataset used for training the full CellFM foundation model.

For details about single-device training, see [Single-Device Training](#4.1).

## Distributed Training Architecture

CellFM's distributed training architecture follows a scheduler-worker pattern implemented using MindSpore's distributed capabilities.

### Architecture Overview

![Distributed Training Architecture in CellFM](diagram-1)

```mermaid
graph TD
    subgraph "CellFM Distributed Training Architecture"
        subgraph "Master Node"
            Scheduler["Scheduler Process<br>MS_ROLE=MS_SCHED<br>1B_train.py --dist"]
            MasterWorker1["Worker Process 0<br>MS_ROLE=MS_WORKER<br>MS_NODE_ID=0"]
            MasterWorker2["Worker Process 1<br>MS_ROLE=MS_WORKER<br>MS_NODE_ID=1"]
            MasterWorkerN["Worker Process 7<br>MS_ROLE=MS_WORKER<br>MS_NODE_ID=7"]
        end
        
        subgraph "Worker Node 1"
            Worker1_1["Worker Process 8<br>MS_ROLE=MS_WORKER<br>MS_NODE_ID=8"]
            Worker1_2["Worker Process 9<br>MS_ROLE=MS_WORKER<br>MS_NODE_ID=9"]
            Worker1_M["Worker Process 15<br>MS_ROLE=MS_WORKER<br>MS_NODE_ID=15"]
        end
        
        subgraph "Worker Node 2"
            Worker2_1["Worker Process 16<br>MS_ROLE=MS_WORKER<br>MS_NODE_ID=16"]
            Worker2_2["Worker Process 17<br>MS_ROLE=MS_WORKER<br>MS_NODE_ID=17"]
            Worker2_P["Worker Process 23<br>MS_ROLE=MS_WORKER<br>MS_NODE_ID=23"]
        end
        
        Scheduler -- "Coordinates" --> MasterWorker1
        Scheduler -- "Coordinates" --> MasterWorker2
        Scheduler -- "Coordinates" --> MasterWorkerN
        Scheduler -- "Coordinates" --> Worker1_1
        Scheduler -- "Coordinates" --> Worker1_2
        Scheduler -- "Coordinates" --> Worker1_M
        Scheduler -- "Coordinates" --> Worker2_1
        Scheduler -- "Coordinates" --> Worker2_2
        Scheduler -- "Coordinates" --> Worker2_P
    end
```

Sources: [scheduler_sc100m.sh](), [worker_sc100m.sh]()

In this architecture:
- One process acts as a scheduler (designated by `MS_ROLE=MS_SCHED`)
- Multiple processes act as workers (designated by `MS_ROLE=MS_WORKER`)
- Each worker is assigned a unique node ID (`MS_NODE_ID`)
- The scheduler coordinates all workers during the training process
- Workers are distributed across multiple nodes, with each node running multiple worker processes

## Distributed Training Scripts

CellFM provides several shell scripts to facilitate distributed training:

### 1. Single-Node Parallel Training

For training on multiple devices within a single node, CellFM provides the `1node_train.sh` script. This is mentioned in the README:

```
bash 1node_train.sh train 4 5 HumanPBMC
```

This command trains the model on 8 devices within a single node, with each device processing a batch size of 4, for 5 epochs, using the HumanPBMC dataset.

Sources: [readme.md:64-69]()

### 2. Multi-Node Distributed Training

For training across multiple nodes, CellFM provides two scripts:

1. `scheduler_sc100m.sh`: Used on the master node to launch both the scheduler process and worker processes
2. `worker_sc100m.sh`: Used on worker nodes to launch additional worker processes

![Distributed Training Script Workflow](diagram-2)

```mermaid
flowchart LR
    subgraph "Master Node"
        SchedulerScript["scheduler_sc100m.sh"]
        SchedProcess["Scheduler Process:<br>MS_ROLE=MS_SCHED"]
        MasterWorkers["Worker Processes:<br>MS_ROLE=MS_WORKER<br>MS_NODE_ID=0,1,2..."]
    end
    
    subgraph "Worker Nodes"
        WorkerScript["worker_sc100m.sh"]
        WorkerProcesses["Worker Processes:<br>MS_ROLE=MS_WORKER<br>MS_NODE_ID=N,N+1,N+2..."]
    end
    
    SchedulerScript -- "Launches" --> SchedProcess
    SchedulerScript -- "Launches" --> MasterWorkers
    WorkerScript -- "Launches" --> WorkerProcesses
    
    SchedProcess -- "Coordinates" --> MasterWorkers
    SchedProcess -- "Coordinates" --> WorkerProcesses
```

Sources: [scheduler_sc100m.sh](), [worker_sc100m.sh]()

## Setting Up Distributed Training

### Environment Configuration

Both scripts set similar environment variables to configure the distributed training environment:

```
export MS_ENABLE_FORMAT_MODE=1
export MS_HCCL_CM_INIT=1
export HCCL_DETERMINISTIC=1
```

Key environment variables used in distributed training:

| Variable | Description |
|----------|-------------|
| `MS_WORKER_NUM` | Total number of worker processes (default: 32) |
| `MS_SCHED_HOST` | IP address of the scheduler host |
| `MS_SCHED_PORT` | Port used for scheduler communication (default: 8448) |
| `MS_ROLE` | Role of the process (`MS_SCHED` or `MS_WORKER`) |
| `MS_NODE_ID` | Unique ID assigned to each worker node (0-based) |
| `MS_ENABLE_FORMAT_MODE` | Enables MindSpore format mode |
| `MS_HCCL_CM_INIT` | Enables Huawei Collective Communication Library initialization |
| `HCCL_DETERMINISTIC` | Ensures deterministic behavior in HCCL operations |

Sources: [scheduler_sc100m.sh:9-14](), [worker_sc100m.sh:9-14]()

### Step-by-Step Workflow

![Distributed Training Setup Process](diagram-3)

```mermaid
flowchart TD
    Start["Start Distributed Training"] --> SetupEnv["Set Common Environment Variables:<br>MS_ENABLE_FORMAT_MODE=1<br>MS_HCCL_CM_INIT=1<br>HCCL_DETERMINISTIC=1"]
    
    SetupEnv --> SetupMaster["Setup Master Node:<br>- Run scheduler_sc100m.sh<br>- Set MS_WORKER_NUM=32<br>- Set MS_SCHED_HOST, MS_SCHED_PORT"]
    
    SetupMaster --> LaunchScheduler["Launch Scheduler Process:<br>- Set MS_ROLE=MS_SCHED<br>- Run 1B_train.py with --dist"]
    
    SetupMaster --> LaunchMasterWorkers["Launch Worker Processes on Master:<br>- Set MS_ROLE=MS_WORKER<br>- Set MS_NODE_ID=0,1,2...<br>- Run 1B_train.py with --dist"]
    
    SetupEnv --> SetupWorkers["Setup Worker Nodes:<br>- Run worker_sc100m.sh<br>- Set MS_WORKER_NUM=32<br>- Set MS_SCHED_HOST, MS_SCHED_PORT"]
    
    SetupWorkers --> LaunchWorkers["Launch Worker Processes on Workers:<br>- Set MS_ROLE=MS_WORKER<br>- Set MS_NODE_ID=N,N+1,N+2...<br>- Run 1B_train.py with --dist"]
    
    LaunchScheduler & LaunchMasterWorkers & LaunchWorkers --> TrainDistrib["Train CellFM in Distributed Mode:<br>--data DATASET --batch BATCH_SIZE"]
    
    TrainDistrib --> SaveModel["Save Trained Model"]
```

Sources: [scheduler_sc100m.sh](), [worker_sc100m.sh]()

## Running Distributed Training

### On the Master Node

To start distributed training on the master node, run:

```bash
bash scheduler_sc100m.sh DATA_PATH PARAM2 IP_SUFFIX START_NODE_ID [SCRIPT_PREFIX]
```

Where:
- `DATA_PATH`: Path to the dataset
- `PARAM2`: Second parameter (purpose unclear from script)
- `IP_SUFFIX`: Last octet of the scheduler IP address (full IP will be `61.47.2.IP_SUFFIX`)
- `START_NODE_ID`: Starting node ID (usually 0 for the master node)
- `SCRIPT_PREFIX`: Optional prefix for the training script (e.g., empty string or "1B_")

Example:
```bash
bash scheduler_sc100m.sh /path/to/datasets unused 192 0 ""
```

Sources: [scheduler_sc100m.sh:16](), [scheduler_sc100m.sh:29](), [scheduler_sc100m.sh:34](), [scheduler_sc100m.sh:38]()

### On Worker Nodes

To start worker processes on additional nodes, run:

```bash
bash worker_sc100m.sh DATA_PATH IP_SUFFIX START_NODE_ID
```

Where:
- `DATA_PATH`: Path to the dataset
- `IP_SUFFIX`: Last octet of the scheduler IP address (full IP will be `61.47.2.IP_SUFFIX`)
- `START_NODE_ID`: Starting node ID for this worker node (should be a multiple of 8, e.g., 8, 16, 24, etc.)

Example:
```bash
bash worker_sc100m.sh /path/to/datasets 192 8
```

Sources: [worker_sc100m.sh:16](), [worker_sc100m.sh:28](), [worker_sc100m.sh:33]()

## Script Details

### scheduler_sc100m.sh

The scheduler script performs the following operations:

1. Sets up environment variables for distributed training
2. Creates a directory for the training job (`device$((start/8+1))`)
3. Copies necessary Python files to the training directory
4. Launches one scheduler process:
   ```bash
   export MS_ROLE=MS_SCHED
   python ./1B_$5train.py --dist --data $1 --batch $batch --data $data > scheduler.log 2>&1 &
   ```
5. Launches multiple worker processes (usually 7 in background):
   ```bash
   export MS_ROLE=MS_WORKER
   export MS_NODE_ID=$i
   python ./1B_train.py --dist --data $1 --batch $batch --data $data > worker_$i.log 2>&1 &
   ```
6. Launches one worker process in the foreground (to keep the script running):
   ```bash
   export MS_ROLE=MS_WORKER
   export MS_NODE_ID=0
   python ./1B_train.py --dist --data $1 --batch $batch --data $data
   ```

**Note**: The script hardcodes `batch=4` and `data='cancer'`, resulting in duplicate `--data` arguments being passed to the training script. The scheduler process runs `1B_${5}train.py` while worker processes run `1B_train.py`.

Sources: [scheduler_sc100m.sh:18-47](), [scheduler_sc100m.sh:30](), [scheduler_sc100m.sh:15]()

### worker_sc100m.sh

The worker script performs similar operations:

1. Sets up environment variables for distributed training
2. Creates a directory for the training job (`device$((start/8+1))`)
3. Copies necessary Python files to the training directory
4. Launches multiple worker processes (usually 7 in background):
   ```bash
   export MS_NODE_ID=$i
   python ./1B_train.py --dist --data $1 --batch $batch --data $data > worker_$i.log 2>&1 &
   ```
5. Launches one worker process in the foreground (to keep the script running):
   ```bash
   export MS_NODE_ID=$start
   python ./1B_train.py --dist --data $1 --batch $batch --data $data
   ```

**Note**: Like the scheduler script, this also hardcodes `batch=4` and `data='cancer'`, resulting in duplicate `--data` arguments being passed to the training script.

Sources: [worker_sc100m.sh:18-42](), [worker_sc100m.sh:29](), [worker_sc100m.sh:15]()

## Data Flow During Distributed Training

During distributed training, data flows through the system as follows:

```mermaid
sequenceDiagram
    participant S as "Scheduler (MS_SCHED)"
    participant W1 as "Worker 1 (NODE_ID=0)"
    participant W2 as "Worker 2 (NODE_ID=1)"
    participant Wn as "Worker n (NODE_ID=n)"
    
    Note over S,Wn: Initialization Phase
    S->>W1: Initialize distributed environment
    S->>W2: Initialize distributed environment
    S->>Wn: Initialize distributed environment
    
    Note over S,Wn: Data Loading Phase
    W1->>W1: Load data batch 1
    W2->>W2: Load data batch 2
    Wn->>Wn: Load data batch n
    
    Note over S,Wn: Forward Pass
    W1->>W1: Process batch 1
    W2->>W2: Process batch 2
    Wn->>Wn: Process batch n
    
    Note over S,Wn: Backward Pass
    W1->>S: Send gradients
    W2->>S: Send gradients
    Wn->>S: Send gradients
    S->>S: Aggregate gradients
    S->>W1: Send updated parameters
    S->>W2: Send updated parameters
    S->>Wn: Send updated parameters
    
    Note over S,Wn: Repeat until training complete
```

Sources: [scheduler_sc100m.sh](), [worker_sc100m.sh]()

## Integration with CellFM Architecture

Distributed training integrates with the overall CellFM architecture as shown below:

```mermaid
graph TD
    subgraph "CellFM Training Infrastructure"
        SingleDev["Single-Device Training<br>(train.py)"]
        DistTrain["Distributed Training"]
        
        subgraph "Distributed Training Components"
            Scheduler["Scheduler Script<br>(scheduler_sc100m.sh)"]
            Worker["Worker Script<br>(worker_sc100m.sh)"]
            OneNode["Single-Node Multi-Device<br>(1node_train.sh)"]
        end
        
        DistTrain --> Scheduler
        DistTrain --> Worker
        DistTrain --> OneNode
    end
    
    subgraph "CellFM Core"
        Model["CellFM Model"]
        DataProc["Data Processing"]
        Config["Configuration"]
    end
    
    SingleDev --> Model
    DistTrain --> Model
    DataProc --> SingleDev
    DataProc --> DistTrain
    Config --> SingleDev
    Config --> DistTrain
```

Sources: [readme.md:46-69]()

## Performance Considerations

When using distributed training with CellFM, consider the following:

1. **Effective Batch Size**: The total batch size is the per-device batch size multiplied by the number of workers. Note that the distributed training scripts hardcode `batch=4`, so the effective batch size will be `4 × number_of_workers`.

2. **Memory Requirements**: Each worker requires enough memory to hold the model and its batch of data.

3. **Network Bandwidth**: For multi-node training, ensure sufficient network bandwidth between nodes, as parameter synchronization occurs frequently.

4. **Node Organization**: Workers are typically organized in groups of 8 per node, as indicated by the `start` parameter in the scripts.

5. **Scaling Efficiency**: While adding more nodes increases throughput, there may be diminishing returns due to communication overhead.

## Troubleshooting

Common issues when running distributed training:

1. **Connection Failures**: Ensure all nodes can communicate with the scheduler node on the specified port.
   - Check that `MS_SCHED_HOST` is correctly set to the IP address of the scheduler node
   - Verify that port `MS_SCHED_PORT` (default 8448) is open in your network

2. **Out of Memory Errors**: Reduce the per-device batch size if workers run out of memory.

3. **Training Divergence**: In distributed settings, you may need to adjust learning rates due to the larger effective batch size.

4. **Log Files**: Check the log files generated in the training directory:
   - `scheduler.log`: Log of the scheduler process
   - `worker_N.log`: Log of worker process with ID N

Sources: [scheduler_sc100m.sh:38](), [worker_sc100m.sh:39]()

---