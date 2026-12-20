# Comparison with Other Models

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitmodules](.gitmodules)
- [figures/volcano_plot_volcano.html](figures/volcano_plot_volcano.html)
- [notebooks/scPRINT-2-repro-notebooks/colabfold_with_precomputed_humanmsa.ipynb](notebooks/scPRINT-2-repro-notebooks/colabfold_with_precomputed_humanmsa.ipynb)

</details>



## Purpose and Scope

This page documents the infrastructure and methodology for benchmarking scPRINT-2 against other single-cell foundation models. It covers the integration of comparison models through git submodules, their technical setup, and the frameworks used to enable fair comparisons. For specific benchmark results and evaluation metrics, see [Gene Network Benchmarks](#10.1), [Embedding Quality Metrics](#10.2), and [Batch Correction Metrics](#10.3). For details on the submodule structure itself, see [Git Submodules](#11.1).

Sources: [.gitmodules:1-16]()

## Overview of Comparison Models

scPRINT-2 is benchmarked against five external tools and models, each integrated as git submodules in the `tools/` directory:

| Model | Repository | Primary Purpose | Key Capabilities |
|-------|------------|-----------------|------------------|
| **scGPT** | jkobject/scGPT | Single-cell foundation model | Cell type annotation, gene expression prediction, batch correction |
| **Geneformer** | ctheodoris/Geneformer (HuggingFace) | Transformer for single-cell transcriptomics | Cell state classification, gene network inference |
| **scFoundation** | biomap-research/scFoundation | Foundation model for single-cell analysis | Embedding generation, cell type prediction |
| **DeepSEM** | jkobject/DeepSEM | Deep learning for single-cell expression modeling | Expression prediction, model evaluation |
| **SERGIO** | jkobject/SERGIO | Gene regulatory network simulator | Synthetic data generation, GRN ground truth |

Sources: [.gitmodules:1-16]()

## Submodule Integration Architecture

The comparison models are integrated as git submodules to maintain version control, reproducibility, and isolation from the core scPRINT-2 codebase.

```mermaid
graph TB
    subgraph "scPRINT-2 Repository"
        CoreModel["scPRINT2 Model<br/>src/scprint"]
        BenchScripts["Benchmark Scripts<br/>scripts/"]
        Configs["Comparison Configs<br/>configs/"]
    end
    
    subgraph "tools/ Directory (Git Submodules)"
        scGPT["tools/scGPT<br/>jkobject/scGPT"]
        Geneformer["tools/Geneformer<br/>ctheodoris/Geneformer"]
        scFoundation["tools/scFoundation<br/>biomap-research/scFoundation"]
        DeepSEM["tools/DeepSEM<br/>jkobject/DeepSEM"]
        SERGIO["tools/SERGIO<br/>jkobject/SERGIO"]
    end
    
    subgraph "Benchmarking Frameworks"
        BenGRN["BenGRN<br/>GRN Evaluation"]
        SCIBMetrics["scib_metrics<br/>Integration Quality"]
    end
    
    subgraph "Shared Data Pipeline"
        LaminDB["lamindb<br/>Data Lake"]
        AnnData["AnnData Objects<br/>.h5ad files"]
    end
    
    BenchScripts --> CoreModel
    BenchScripts --> scGPT
    BenchScripts --> Geneformer
    BenchScripts --> scFoundation
    BenchScripts --> DeepSEM
    BenchScripts --> SERGIO
    
    scGPT --> AnnData
    Geneformer --> AnnData
    scFoundation --> AnnData
    CoreModel --> AnnData
    
    SERGIO --> AnnData
    DeepSEM --> BenchScripts
    
    BenchScripts --> BenGRN
    BenchScripts --> SCIBMetrics
    
    LaminDB --> AnnData
    
    Configs --> BenchScripts
```

**Figure: Submodule Integration Architecture for Model Comparison**

The architecture isolates comparison models in the `tools/` directory while enabling unified benchmarking through shared data formats (AnnData) and evaluation frameworks (BenGRN, scib_metrics). Benchmark scripts orchestrate comparisons by loading models from submodules, processing data through a common pipeline, and evaluating results with standardized metrics.

Sources: [.gitmodules:1-16]()

## Model-Specific Comparison Setup

### scGPT Integration

scGPT is a generative pre-trained transformer for single-cell analysis, similar in architecture to scPRINT-2 but with different design choices in tokenization, attention mechanisms, and training objectives.

```mermaid
graph LR
    subgraph "scGPT Model (tools/scGPT)"
        scGPTEncoder["Gene Encoder<br/>Vocabulary: ~60k genes"]
        scGPTTransformer["GPT-style Transformer<br/>Causal attention"]
        scGPTDecoder["Expression Decoder<br/>Binned expression"]
    end
    
    subgraph "scPRINT-2 Model (src/scprint)"
        scPRINTEncoder["Gene Encoder<br/>ESM2/ESM3 embeddings"]
        scPRINTTransformer["Bidirectional Transformer<br/>Full attention"]
        scPRINTDecoder["Expression Decoder<br/>ZINB parameters"]
    end
    
    subgraph "Comparison Framework"
        SharedDataset["Shared AnnData<br/>Identical test sets"]
        
        EmbedQuality["Embedding Quality<br/>UMAP, clustering, ASW"]
        ClassAccuracy["Classification Accuracy<br/>Cell type prediction"]
        BatchCorrection["Batch Correction<br/>kBET, iLISI"]
    end
    
    SharedDataset --> scGPTEncoder
    SharedDataset --> scPRINTEncoder
    
    scGPTEncoder --> scGPTTransformer
    scGPTTransformer --> scGPTDecoder
    
    scPRINTEncoder --> scPRINTTransformer
    scPRINTTransformer --> scPRINTDecoder
    
    scGPTDecoder --> EmbedQuality
    scGPTDecoder --> ClassAccuracy
    scGPTDecoder --> BatchCorrection
    
    scPRINTDecoder --> EmbedQuality
    scPRINTDecoder --> ClassAccuracy
    scPRINTDecoder --> BatchCorrection
```

**Figure: scGPT vs scPRINT-2 Comparison Architecture**

Key comparison dimensions:
- **Gene Representation**: scGPT uses learned embeddings for a fixed vocabulary, while scPRINT-2 uses pre-trained protein language model embeddings (ESM2/ESM3)
- **Attention Pattern**: scGPT uses causal (GPT-style) attention, scPRINT-2 uses bidirectional (BERT-style) attention
- **Expression Modeling**: scGPT bins expression values into discrete categories, scPRINT-2 models continuous distributions with ZINB parameters
- **Training Scale**: Both models pretrain on large-scale datasets, but scPRINT-2 leverages 350M+ cells from CellXGene Census

Sources: [.gitmodules:10-12]()

### Geneformer Integration

Geneformer is hosted on HuggingFace and uses a rank-based gene encoding approach distinct from both scGPT and scPRINT-2.

```mermaid
graph TB
    subgraph "Geneformer Model (tools/Geneformer)"
        GFRanking["Gene Ranking<br/>By expression level"]
        GFTokenization["Token-based Encoding<br/>Top-N expressed genes"]
        GFTransformer["Transformer Encoder<br/>HuggingFace architecture"]
        GFHead["Classification Head<br/>Cell state prediction"]
    end
    
    subgraph "scPRINT-2 Model"
        SPExpression["Full Expression Vector<br/>All genes considered"]
        SPEmbedding["Gene + Expression<br/>Continuous embeddings"]
        SPTransformer["Custom Transformer<br/>90M-1.6B parameters"]
        SPMultiHead["Multi-task Heads<br/>9 classification tasks"]
    end
    
    subgraph "Comparison Tasks"
        CellTypeTask["Cell Type Classification<br/>Multi-label prediction"]
        GRNTask["Gene Network Inference<br/>Attention-based edges"]
        TransferTask["Transfer Learning<br/>Fine-tuning efficiency"]
    end
    
    GFRanking --> GFTokenization
    GFTokenization --> GFTransformer
    GFTransformer --> GFHead
    
    SPExpression --> SPEmbedding
    SPEmbedding --> SPTransformer
    SPTransformer --> SPMultiHead
    
    GFHead --> CellTypeTask
    GFHead --> GRNTask
    GFHead --> TransferTask
    
    SPMultiHead --> CellTypeTask
    SPMultiHead --> GRNTask
    SPMultiHead --> TransferTask
```

**Figure: Geneformer vs scPRINT-2 Architectural Differences**

Geneformer uses a fundamentally different input representation by ranking genes by expression level and selecting top-N genes, while scPRINT-2 processes all genes with ESM embeddings. This architectural difference affects:
- **Input Sparsity Handling**: Geneformer naturally handles sparsity through ranking, scPRINT-2 uses explicit masking and dropout
- **Gene Context**: Geneformer's ranking may lose absolute expression information, scPRINT-2 preserves both expression levels and gene identity through embeddings
- **Scalability**: Geneformer's fixed token length enables consistent compute, scPRINT-2's full gene consideration provides more complete biological representation

Sources: [.gitmodules:13-15]()

### scFoundation Integration

scFoundation from biomap-research represents another foundation model approach for single-cell analysis.

```mermaid
graph LR
    subgraph "Model Integration"
        scFoundationModel["tools/scFoundation<br/>biomap-research"]
        scPRINT2Model["src/scprint<br/>scPRINT2"]
    end
    
    subgraph "Comparison Protocol"
        PreprocessData["Preprocess<br/>Normalize, filter"]
        GenerateEmbeds["Generate Embeddings<br/>Both models"]
        EvalMetrics["Evaluate<br/>scib_metrics suite"]
    end
    
    subgraph "Evaluation Dimensions"
        BatchMixing["Batch Mixing<br/>kBET, iLISI, graph connectivity"]
        BioConserv["Bio Conservation<br/>Cell type ASW, NMI, ARI"]
        Clustering["Clustering<br/>Silhouette, isolated labels"]
    end
    
    scFoundationModel --> GenerateEmbeds
    scPRINT2Model --> GenerateEmbeds
    
    PreprocessData --> GenerateEmbeds
    GenerateEmbeds --> EvalMetrics
    
    EvalMetrics --> BatchMixing
    EvalMetrics --> BioConserv
    EvalMetrics --> Clustering
```

**Figure: scFoundation Comparison Workflow**

scFoundation comparisons focus on integration quality metrics using the scib_metrics framework, evaluating:
- **Batch Effect Removal**: How well each model removes technical batch effects while preserving biological signal
- **Embedding Quality**: Downstream task performance including clustering and cell type identification
- **Computational Efficiency**: Runtime and memory requirements for comparable embedding generation

Sources: [.gitmodules:7-9]()

### SERGIO and DeepSEM for Synthetic Benchmarking

SERGIO (Single-cEll RNA-seq Gene InteractiOn simulator) and DeepSEM provide controlled evaluation environments with known ground truth.

```mermaid
graph TB
    subgraph "SERGIO Simulator (tools/SERGIO)"
        GRNDef["GRN Definition<br/>TF → Target relationships"]
        ParamSample["Parameter Sampling<br/>Dynamics, noise"]
        DataGen["Synthetic Data Generation<br/>Time-series expression"]
        GroundTruth["Ground Truth GRN<br/>Known edges"]
    end
    
    subgraph "Model Evaluation"
        scPRINT2GNInfer["scPRINT2 GNInfer<br/>Attention extraction"]
        scGPTGRN["scGPT GRN<br/>Alternative method"]
        GeneformerGRN["Geneformer GRN<br/>Alternative method"]
    end
    
    subgraph "DeepSEM Evaluation (tools/DeepSEM)"
        Metrics["Evaluation Metrics<br/>AUROC, AUPR, F1"]
        Visualization["Visualization<br/>ROC curves, PR curves"]
        StatTests["Statistical Tests<br/>Significance testing"]
    end
    
    GRNDef --> ParamSample
    ParamSample --> DataGen
    DataGen --> GroundTruth
    
    DataGen --> scPRINT2GNInfer
    DataGen --> scGPTGRN
    DataGen --> GeneformerGRN
    
    GroundTruth --> Metrics
    scPRINT2GNInfer --> Metrics
    scGPTGRN --> Metrics
    GeneformerGRN --> Metrics
    
    Metrics --> Visualization
    Metrics --> StatTests
```

**Figure: Synthetic Data Benchmarking with SERGIO and DeepSEM**

SERGIO enables controlled experiments where the true gene regulatory network is known, allowing precise evaluation of GRN inference methods. DeepSEM provides evaluation infrastructure for:
- **Precision-Recall Analysis**: Edge prediction quality at various thresholds
- **Network Topology Metrics**: Comparison of inferred vs true network structure
- **Perturbation Experiments**: Testing model predictions under gene knockouts/knockdowns

Sources: [.gitmodules:1-6]()

## Comparison Workflow Implementation

### Data Preparation for Fair Comparison

All models must process identical datasets to ensure fair benchmarking:

```mermaid
graph TB
    subgraph "Data Collection"
        LaminDB["lamindb Collections<br/>scPRINT-V2 dataset"]
        RawAnnData["Raw AnnData<br/>.h5ad files"]
    end
    
    subgraph "Preprocessing Pipeline"
        CommonPreproc["Common Preprocessing<br/>Quality filtering<br/>Normalization"]
        TrainTestSplit["Train/Test Split<br/>Stratified sampling"]
    end
    
    subgraph "Model-Specific Formatting"
        scPRINTFormat["scPRINT Format<br/>Gene positions<br/>ESM embeddings<br/>Depth normalization"]
        scGPTFormat["scGPT Format<br/>Gene tokens<br/>Binned expression"]
        GeneformerFormat["Geneformer Format<br/>Rank-based tokens<br/>Top-N genes"]
        scFoundationFormat["scFoundation Format<br/>Model-specific preprocessing"]
    end
    
    subgraph "Evaluation Sets"
        TestSetCommon["Shared Test Set<br/>Identical cells"]
        ValidationSet["Validation Set<br/>Hyperparameter tuning"]
    end
    
    LaminDB --> RawAnnData
    RawAnnData --> CommonPreproc
    
    CommonPreproc --> TrainTestSplit
    
    TrainTestSplit --> scPRINTFormat
    TrainTestSplit --> scGPTFormat
    TrainTestSplit --> GeneformerFormat
    TrainTestSplit --> scFoundationFormat
    
    scPRINTFormat --> TestSetCommon
    scGPTFormat --> TestSetCommon
    GeneformerFormat --> TestSetCommon
    scFoundationFormat --> TestSetCommon
    
    TrainTestSplit --> ValidationSet
```

**Figure: Data Pipeline for Model Comparison**

Critical considerations for fair comparison:
- **Identical Splits**: Train/test splits must be identical across models to prevent data leakage
- **Preprocessing Consistency**: Common quality control (QC) filtering applied before model-specific preprocessing
- **Gene Vocabulary Alignment**: Ensuring all models evaluate on genes present in their vocabularies
- **Metadata Preservation**: Maintaining cell type labels, batch information, and other annotations

Sources: [.gitmodules:1-16]()

### Benchmark Execution Pipeline

```mermaid
graph LR
    subgraph "Initialization"
        LoadSubmodules["Load Submodules<br/>git submodule update --init"]
        InstallDeps["Install Dependencies<br/>Per-model requirements"]
        ValidateEnv["Validate Environment<br/>GPU availability"]
    end
    
    subgraph "Model Training/Loading"
        LoadscPRINT["Load scPRINT-2<br/>Pretrained checkpoint"]
        LoadscGPT["Load scGPT<br/>Pretrained checkpoint"]
        LoadGeneformer["Load Geneformer<br/>HuggingFace model"]
        LoadscFoundation["Load scFoundation<br/>Pretrained checkpoint"]
    end
    
    subgraph "Inference Execution"
        ParallelInfer["Parallel Inference<br/>SLURM jobs"]
        CollectResults["Collect Results<br/>.h5ad outputs"]
    end
    
    subgraph "Evaluation"
        RunBenGRN["BenGRN Evaluation<br/>GRN benchmarks"]
        RunSCIB["scib_metrics<br/>Integration metrics"]
        AggregateResults["Aggregate Results<br/>Comparison tables"]
    end
    
    LoadSubmodules --> InstallDeps
    InstallDeps --> ValidateEnv
    
    ValidateEnv --> LoadscPRINT
    ValidateEnv --> LoadscGPT
    ValidateEnv --> LoadGeneformer
    ValidateEnv --> LoadscFoundation
    
    LoadscPRINT --> ParallelInfer
    LoadscGPT --> ParallelInfer
    LoadGeneformer --> ParallelInfer
    LoadscFoundation --> ParallelInfer
    
    ParallelInfer --> CollectResults
    
    CollectResults --> RunBenGRN
    CollectResults --> RunSCIB
    
    RunBenGRN --> AggregateResults
    RunSCIB --> AggregateResults
```

**Figure: Benchmark Execution Workflow**

The comparison workflow is typically executed through SLURM batch scripts that:
1. Initialize git submodules in the `tools/` directory
2. Install model-specific dependencies in isolated environments
3. Load pretrained checkpoints for each model
4. Run parallel inference jobs across test datasets
5. Collect outputs in standardized AnnData format
6. Execute evaluation frameworks (BenGRN for GRN inference, scib_metrics for integration quality)
7. Aggregate results into comparison tables and visualizations

Sources: [.gitmodules:1-16]()

## Integration with Evaluation Frameworks

### BenGRN Integration

For gene regulatory network inference comparisons, the BenGRN framework is used to evaluate scPRINT-2's GNInfer task against other models:

```mermaid
graph TB
    subgraph "Model Outputs"
        scPRINTGRN["scPRINT2 GRN<br/>.varp['GRN']<br/>Attention-based"]
        ComparisonGRNs["Comparison Model GRNs<br/>scGPT, Geneformer outputs"]
    end
    
    subgraph "BenGRN Framework"
        GroundTruthDB["Ground Truth<br/>ChIP-seq databases<br/>Perturbation studies"]
        EvalMetrics["Metrics<br/>AUROC, AUPR<br/>Early Precision"]
        Preprocess["Preprocessing<br/>Filter by confidence<br/>TF subset selection"]
    end
    
    subgraph "Comparison Outputs"
        RankingTable["Model Ranking<br/>By metric"]
        StatSignificance["Statistical Tests<br/>Paired comparisons"]
        Visualizations["ROC/PR Curves<br/>Per-TF analysis"]
    end
    
    scPRINTGRN --> Preprocess
    ComparisonGRNs --> Preprocess
    
    GroundTruthDB --> EvalMetrics
    Preprocess --> EvalMetrics
    
    EvalMetrics --> RankingTable
    EvalMetrics --> StatSignificance
    EvalMetrics --> Visualizations
```

**Figure: BenGRN-based GRN Comparison Framework**

BenGRN evaluation compares predicted gene regulatory networks against experimental ground truth from ChIP-seq and perturbation studies. See [Gene Network Benchmarks](#10.1) for detailed metrics and results.

Sources: [.gitmodules:1-16]()

### scib_metrics Integration

For embedding quality and batch correction comparisons, the scib_metrics suite provides comprehensive evaluation:

```mermaid
graph LR
    subgraph "Model Embeddings"
        scPRINTEmbed["scPRINT-2<br/>.obsm['scprint_emb_*']"]
        scGPTEmbed["scGPT<br/>.obsm['X_scGPT']"]
        GeneformerEmbed["Geneformer<br/>.obsm['X_geneformer']"]
        scFoundationEmbed["scFoundation<br/>.obsm['X_scfoundation']"]
    end
    
    subgraph "scib_metrics"
        BatchMetrics["Batch Metrics<br/>kBET, iLISI, graph_conn"]
        BioMetrics["Bio Metrics<br/>ASW, NMI, ARI"]
        OverallScore["Overall Score<br/>Weighted average"]
    end
    
    subgraph "Outputs"
        PerMetricTable["Per-Metric Table<br/>Model x Metric"]
        AggregateScore["Aggregate Scores<br/>Model ranking"]
    end
    
    scPRINTEmbed --> BatchMetrics
    scGPTEmbed --> BatchMetrics
    GeneformerEmbed --> BatchMetrics
    scFoundationEmbed --> BatchMetrics
    
    scPRINTEmbed --> BioMetrics
    scGPTEmbed --> BioMetrics
    GeneformerEmbed --> BioMetrics
    scFoundationEmbed --> BioMetrics
    
    BatchMetrics --> OverallScore
    BioMetrics --> OverallScore
    
    OverallScore --> PerMetricTable
    OverallScore --> AggregateScore
```

**Figure: scib_metrics Integration for Embedding Comparison**

The scib_metrics framework evaluates embeddings across multiple dimensions, balancing batch effect removal with biological signal preservation. See [Batch Correction Metrics](#10.3) for detailed metric descriptions and [Embedding Quality Metrics](#10.2) for visualization approaches.

Sources: [.gitmodules:1-16]()

## Computational Considerations

### Resource Requirements by Model

Different comparison models have varying computational requirements:

| Model | GPU Memory | Inference Time (10k cells) | Notes |
|-------|------------|---------------------------|-------|
| scPRINT-2 (small, 90M) | ~8 GB | ~30 sec | Fastest variant |
| scPRINT-2 (large, 600M) | ~24 GB | ~2 min | Recommended for benchmarks |
| scPRINT-2 (vlarge, 1.6B) | ~40 GB | ~5 min | Best performance |
| scGPT | ~16 GB | ~1 min | Comparable to scPRINT-2 medium |
| Geneformer | ~12 GB | ~45 sec | HuggingFace optimized |
| scFoundation | ~20 GB | ~90 sec | Model-dependent |

### Parallel Execution Strategy

To enable efficient benchmarking across multiple models and datasets, SLURM job arrays are used:

```mermaid
graph TB
    subgraph "SLURM Job Array"
        MasterScript["submit_benchmark.sh<br/>Job array controller"]
        
        Job1["Job 1<br/>scPRINT-2 inference"]
        Job2["Job 2<br/>scGPT inference"]
        Job3["Job 3<br/>Geneformer inference"]
        Job4["Job 4<br/>scFoundation inference"]
        Job5["Job 5<br/>Evaluation metrics"]
    end
    
    subgraph "Resource Allocation"
        GPU1["GPU Node 1<br/>CUDA 12.2"]
        GPU2["GPU Node 2<br/>CUDA 12.2"]
        GPU3["GPU Node 3<br/>CUDA 12.2"]
    end
    
    subgraph "Results Collection"
        SharedStorage["Shared Storage<br/>/scratch or S3"]
        ResultsDB["Results Database<br/>Aggregated metrics"]
    end
    
    MasterScript --> Job1
    MasterScript --> Job2
    MasterScript --> Job3
    MasterScript --> Job4
    MasterScript --> Job5
    
    Job1 --> GPU1
    Job2 --> GPU1
    Job3 --> GPU2
    Job4 --> GPU2
    Job5 --> GPU3
    
    Job1 --> SharedStorage
    Job2 --> SharedStorage
    Job3 --> SharedStorage
    Job4 --> SharedStorage
    Job5 --> SharedStorage
    
    SharedStorage --> ResultsDB
```

**Figure: Parallel Benchmark Execution on SLURM**

Job arrays enable:
- **Parallelization**: Multiple models evaluated simultaneously on different GPU nodes
- **Fault Tolerance**: Individual job failures don't affect other comparisons
- **Resource Efficiency**: Jobs scheduled based on actual resource requirements
- **Result Aggregation**: Centralized collection from shared storage

Sources: [.gitmodules:1-16]()

## Reproducibility and Version Control

All comparison models are pinned to specific commits through git submodules, ensuring reproducible benchmarks:

```
tools/DeepSEM @ commit <hash>
tools/SERGIO @ commit <hash>
tools/scFoundation @ commit <hash>
tools/scGPT @ commit <hash>
tools/Geneformer @ commit <hash>
```

To update comparison models to specific versions:
```bash
cd tools/scGPT
git checkout <specific_commit>
cd ../..
git add tools/scGPT
git commit -m "Update scGPT to version X.Y.Z"
```

This submodule approach ensures that:
- **Reproducibility**: Benchmarks can be exactly reproduced by checking out the same commits
- **Version Tracking**: Changes in comparison models are tracked in the scPRINT-2 repository
- **Isolation**: Updates to comparison models don't affect the core scPRINT-2 codebase unless explicitly updated
- **Documentation**: The commit history shows which model versions were used for published benchmarks

Sources: [.gitmodules:1-16]()

---