# CellFM Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/model.png](figures/model.png)
- [readme.md](readme.md)

</details>



This page provides a technical overview of CellFM, a transformer-based foundation model for single-cell transcriptomics analysis. It details the system architecture, core implementation components, and integration patterns. For installation instructions, see [Installation and Setup](#1.1). For licensing terms, see [License and Usage Terms](#1.2).

## What is CellFM?

CellFM is a transformer-based foundation model pre-trained on 100 million human single-cell transcriptomes. The system implements a retention-based architecture using the MindSpore framework, supporting both full fine-tuning and LoRA-based parameter-efficient adaptation. The model handles sparse gene expression matrices and supports distributed training across multiple devices.

Sources: [readme.md:3-7](), [readme.md:102-107]()

## System Architecture

### CellFM Core Components and Data Flow

```mermaid
graph TD
    subgraph "Data Processing Layer"
        SCrnaClass["SCrna class<br>(data_process.py)"]
        PrepareClass["Prepare class<br>(data_process.py)"]
        MapGeneFunc["map_gene function<br>(data_process.py)"]
        ProcessNotebook["process.ipynb"]
    end

    subgraph "Model Implementation"
        SCModelClass["SCModel class<br>(model definition)"]
        ConfigClass["Config class<br>(config.py)"]
        Config80MClass["Config_80M class<br>(config.py)"]
        MetricsModule["metrics.py"]
    end

    subgraph "Training Infrastructure"
        TrainPy["train.py"]
        OneNodeTrainSh["1node_train.sh"]
        SchedulerScript["scheduler_sc100m.sh"]
        WorkerScript["worker_sc100m.sh"]
        OneB_TrainPy["1B_train.py"]
    end

    subgraph "Application Layer"
        CellAnnotationDir["tutorials/CellAnnotation/"]
        BinaryClassNb["BinaryclassGeneFunction.ipynb"]
        MultiClassNb["MulticlassGeneFunction.ipynb"]
        BatchIntegrationNb["BatchIntegration.ipynb"]
        GenePerturbationNb["GenePerturbation.ipynb"]
        LncRNANb["IdentifyingCelltypelncRNAs.ipynb"]
    end

    ProcessNotebook --> SCrnaClass
    MapGeneFunc --> PrepareClass
    SCrnaClass --> PrepareClass
    PrepareClass --> TrainPy
    ConfigClass --> SCModelClass
    Config80MClass --> SCModelClass
    SCModelClass --> TrainPy
    MetricsModule --> TrainPy
    TrainPy --> OneNodeTrainSh
    OneNodeTrainSh --> SchedulerScript
    OneNodeTrainSh --> WorkerScript
    SCModelClass --> CellAnnotationDir
    SCModelClass --> BinaryClassNb
    SCModelClass --> MultiClassNb
    SCModelClass --> BatchIntegrationNb
    SCModelClass --> GenePerturbationNb
    SCModelClass --> LncRNANb
```

Sources: [readme.md:45-63]()

### Training Script Architecture

```mermaid
graph TD
    subgraph "Entry Points"
        TrainPy["train.py<br>Single device training"]
        OneB_TrainPy["1B_train.py<br>Large model training"]
        OneNodeSh["1node_train.sh<br>Multi-device orchestration"]
    end

    subgraph "Distributed Training Components"
        SchedulerSh["scheduler_sc100m.sh<br>MS_SCHED process"]
        WorkerSh["worker_sc100m.sh<br>MS_WORKER processes"]
        DistEnvVars["Environment Variables<br>MS_WORKER_NUM, MS_SCHED_HOST"]
    end

    subgraph "Configuration Management"
        ConfigPy["config.py<br>Config and Config_80M classes"]
        ArgParse["argparse parameters<br>--data, --batch, --epoch, --lora"]
    end

    OneNodeSh --> SchedulerSh
    OneNodeSh --> WorkerSh
    DistEnvVars --> SchedulerSh
    DistEnvVars --> WorkerSh
    ConfigPy --> TrainPy
    ConfigPy --> OneB_TrainPy
    ArgParse --> TrainPy
    ArgParse --> OneB_TrainPy
```

Sources: [readme.md:47-69]()

## Model Architecture

### CellFM Core Implementation Components

```mermaid
graph TD
    subgraph "Input Processing Components"
        GeneEmbedding["gene_embedding<br>Embedding layer"]
        ValueEncoder["ValueEncoder<br>Expression value encoding"]
        PerturbToken["perturbation tokens<br>Gene perturbation handling"]
    end

    subgraph "SCModel Architecture"
        SCModelClass["SCModel class<br>Main model implementation"]
        RetentionLayer["RetentionLayer<br>Multi-head retention mechanism"]
        CrossRetentionQuery["CrossRetentionQuery<br>Cross-attention layers"]
        FeedForward["FeedForward<br>Position-wise FFN"]
    end

    subgraph "Task-Specific Heads"
        ClassificationHead["classification heads<br>Cell type prediction"]
        RegressionHead["regression heads<br>Expression prediction"]
        PerturbationHead["perturbation heads<br>Gene effect prediction"]
    end

    subgraph "Optimization Components"
        LoRALinear["LoRALinear<br>Low-rank adaptation layers"]
        GradientClipping["gradient clipping<br>Training stability"]
        MixedPrecision["--fp16 flag<br>Half-precision training"]
    end

    GeneEmbedding --> SCModelClass
    ValueEncoder --> SCModelClass
    PerturbToken --> SCModelClass
    SCModelClass --> RetentionLayer
    RetentionLayer --> CrossRetentionQuery
    CrossRetentionQuery --> FeedForward
    FeedForward --> ClassificationHead
    FeedForward --> RegressionHead
    FeedForward --> PerturbationHead
    LoRALinear -.-> RetentionLayer
    GradientClipping --> SCModelClass
    MixedPrecision --> SCModelClass
```

Sources: [readme.md:61-62]()

## Data Processing Pipeline

### Data Preprocessing Implementation Flow

```mermaid
flowchart TD
    subgraph "Input Data Sources"
        RawH5["Raw .h5 files<br>AnnData sparse matrices"]
        RawH5AD["Raw .h5ad files<br>Scanpy format"]
        GeneInfoCSV["gene_info.csv<br>HGNC gene reference"]
    end

    subgraph "Processing Classes and Functions"
        ProcessNb["process.ipynb<br>Data preprocessing tutorial"]
        DataProcessPy["data_process.py<br>Core processing logic"]
        MapGeneFunc["map_gene() function<br>Gene standardization"]
        SCrnaClass["SCrna class<br>Dataset wrapper"]
        PrepareClass["Prepare class<br>Batch preparation"]
    end

    subgraph "MindSpore Integration"
        GeneratorDataset["GeneratorDataset<br>MindSpore data loader"]
        DatasetMap["dataset.map()<br>Transform operations"]
        DatasetBatch["dataset.batch()<br>Batch creation"]
    end

    RawH5 --> ProcessNb
    RawH5AD --> ProcessNb
    GeneInfoCSV --> MapGeneFunc
    ProcessNb --> DataProcessPy
    DataProcessPy --> MapGeneFunc
    MapGeneFunc --> SCrnaClass
    SCrnaClass --> PrepareClass
    PrepareClass --> GeneratorDataset
    GeneratorDataset --> DatasetMap
    DatasetMap --> DatasetBatch
    DatasetBatch --> TrainPy["train.py input"]
```

Sources: [readme.md:44-45]()

## Training Configuration and Execution

### Training Script Parameters

| Parameter | Description | Implementation |
|-----------|-------------|----------------|
| `--data` | Dataset name (located in datasets/) | `argparse` argument in `train.py` |
| `--batch` | Batch size per device | Passed to `GeneratorDataset` |
| `--epoch` | Number of training epochs | Training loop control |
| `--load_pretrain` | Load pre-trained weights | Model checkpoint loading |
| `--fp16` | Half-precision training | MindSpore mixed precision |
| `--lora` | LoRA rank for efficient fine-tuning | `LoRALinear` layer injection |
| `--workpath` | Absolute workspace directory | File path configuration |

### Training Execution Modes

```mermaid
graph TD
    subgraph "Single Device Training"
        TrainPy["python train.py<br>Direct script execution"]
        SingleArgs["--data HumanPBMC --batch 4<br>--epoch 5 --load_pretrain"]
        SingleExec["Single NPU/GPU device<br>Sequential processing"]
    end

    subgraph "Distributed Training"
        OneNodeSh["bash 1node_train.sh<br>Multi-device orchestration"]
        DistArgs["train 4 5 HumanPBMC<br>Positional arguments"]
        ParallelExec["8 devices × batch_size=4<br>Parallel processing"]
    end

    subgraph "Large Model Training"
        OneB_TrainPy["1B_train.py<br>Billion-parameter training"]
        SchedulerWorker["scheduler + worker architecture<br>MS_SCHED + MS_WORKER"]
    end

    SingleArgs --> TrainPy
    TrainPy --> SingleExec
    DistArgs --> OneNodeSh
    OneNodeSh --> ParallelExec
    OneB_TrainPy --> SchedulerWorker
```

Sources: [readme.md:47-69]()

## Applications and Tutorial Implementation

### Tutorial Notebook Architecture

```mermaid
graph TD
    subgraph "Pre-trained Model Access"
        HuggingFaceHub["Hugging Face Model Hub<br>ShangguanNingyuan/CellFM"]
        PretrainedWeights["Pre-trained weights<br>checkpoint files"]
        ModelCard["Model Card<br>Documentation and usage"]
    end

    subgraph "Cell Annotation Pipeline"
        CellAnnotationDir["tutorials/CellAnnotation/<br>Directory structure"]
        ZeroShotInference["Zero-shot inference<br>Frozen backbone"]
        LoRAFineTuning["LoRA fine-tuning<br>--lora parameter"]
    end

    subgraph "Gene Function Analysis"
        BinaryClassNb["BinaryclassGeneFunction.ipynb<br>Binary GO term prediction"]
        MultiClassNb["MulticlassGeneFunction.ipynb<br>Multi-class GO prediction"]
        FunctionHeads["Gene function heads<br>Classification layers"]
    end

    subgraph "Advanced Applications"
        BatchIntegNb["BatchIntegration.ipynb<br>SCIB benchmark integration"]
        GenePerturbNb["GenePerturbation.ipynb<br>Perturbation effect analysis"]
        LncRNANb["IdentifyingCelltypelncRNAs.ipynb<br>Attention-based identification"]
    end

    HuggingFaceHub --> CellAnnotationDir
    PretrainedWeights --> ZeroShotInference
    PretrainedWeights --> LoRAFineTuning
    ModelCard --> CellAnnotationDir
    
    PretrainedWeights --> BinaryClassNb
    PretrainedWeights --> MultiClassNb
    FunctionHeads --> BinaryClassNb
    FunctionHeads --> MultiClassNb
    
    PretrainedWeights --> BatchIntegNb
    PretrainedWeights --> GenePerturbNb
    PretrainedWeights --> LncRNANb
```

Sources: [readme.md:75-95]()

## Getting Started

### Environment Setup and Dependencies

1. **Conda Environment Creation**
   ```bash
   conda create -n CellFM python=3.9
   conda activate CellFM
   ```

2. **Core Dependencies**
   - `mindspore=2.2.10` - Deep learning framework
   - `scanpy=1.10` - Single-cell analysis toolkit  
   - `scib=1.1.5` - Batch integration benchmarking

3. **Optional Dependencies** 
   - `gears` - Gene perturbation analysis
   - `torch` - PyTorch for certain utilities

### Data and Model Access

| Resource | Location | Purpose |
|----------|----------|---------|
| Training datasets | [Zenodo repository](https://zenodo.org/records/15138665) | 100M+ human cells |
| Pre-trained weights | [Hugging Face Hub](https://huggingface.co/ShangguanNingyuan/CellFM) | Foundation model checkpoints |
| Tutorial notebooks | `tutorials/` directory | Application examples |
| Data preprocessing | `process.ipynb` | Pipeline implementation |

### Quick Start Workflow

```mermaid
flowchart TD
    Setup["conda create -n CellFM python=3.9<br>Install dependencies"]
    DataPrep["Follow process.ipynb<br>Preprocess scRNA-seq data"]
    ModelLoad["Load from Hugging Face<br>ShangguanNingyuan/CellFM"]
    Application["Choose tutorial:<br>CellAnnotation, GeneFunction, etc."]
    
    Setup --> DataPrep
    DataPrep --> ModelLoad
    ModelLoad --> Application
```

For comprehensive installation instructions, see [Installation and Setup](#1.1).

Sources: [readme.md:23-40](), [readme.md:71-74]()

## Technical Requirements

CellFM requires:
- Python 3.9
- MindSpore 2.2.10 (deep learning framework)
- Scanpy 1.10 (single-cell analysis package)
- SCIB 1.1.5 (batch integration benchmarking)
- Optional: GEARS, PyTorch (for certain applications)

For hardware requirements, a CUDA-capable GPU is recommended, especially for training. For distributed training, multiple GPUs or NPUs are required.

Sources: [readme.md:34-39]()

---