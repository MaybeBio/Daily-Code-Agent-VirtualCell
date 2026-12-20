# Benchmarking and Evaluation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/plot_results.ipynb](figures/plot_results.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb](notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb)

</details>



This document describes the evaluation frameworks and benchmarking methodologies used to assess scPRINT-2's performance across different single-cell analysis tasks. For specific task implementations, see [Task System](#5). For comparison with external models, see [Comparison with Other Models](#11.2).

## Overview

scPRINT-2's performance is systematically evaluated using standardized benchmarking frameworks across multiple biological tasks. The evaluation strategy encompasses three primary domains:

1. **Gene Regulatory Network (GRN) Inference**: Validated against experimental ground truth data using the BenGRN framework
2. **Batch Correction and Integration**: Assessed using scib_metrics to measure both batch mixing and biological signal preservation
3. **Cell Type Classification**: Evaluated using standard classification metrics (accuracy, F1 scores) and embedding quality assessments

The benchmarking approach compares scPRINT-2 against baseline methods and state-of-the-art foundation models including scGPT, Geneformer, scVI, and traditional integration methods.

## Benchmarking Architecture

```mermaid
graph TB
    subgraph "scPRINT-2 Model"
        Model[scPRINT2 Model]
        GNInferTask[GNInfer Task]
        EmbedderTask[Embedder Task]
        FinetuneTask[FinetuneBatchClass Task]
    end
    
    subgraph "Ground Truth Data"
        ChIPSeq["ChIP-seq Data<br/>TF-target interactions"]
        Perturb["Perturbation Data<br/>GWPS dataset"]
        Omnipath["Omnipath Database<br/>273k edges"]
        Collectri["Collectri Database<br/>41k edges"]
        HumanPPI["Human PPI Network<br/>RF2-PPI (765k edges)"]
    end
    
    subgraph "BenGRN Framework"
        LoadGT["get_GT_db()<br/>get_perturb_gt()"]
        BenGRNClass["BenGRN class<br/>Benchmark execution"]
        Metrics["GRN Metrics<br/>AUROC, AUPRC<br/>EPR, EPRR"]
    end
    
    subgraph "scib_metrics Framework"
        Benchmarker["Benchmarker class"]
        BatchCorrection["BatchCorrection<br/>ASW batch, kBET<br/>iLISI, graph_connectivity"]
        BioConservation["BioConservation<br/>ASW label, ARI<br/>NMI, cell_cycle"]
    end
    
    subgraph "Open Problems Benchmarks"
        OPData["Open Problems Data<br/>6 datasets"]
        BatchInteg["Batch Integration Task<br/>26 methods"]
        LabelProj["Label Projection Task<br/>19 methods"]
    end
    
    Model --> GNInferTask
    Model --> EmbedderTask
    Model --> FinetuneTask
    
    GNInferTask --> BenGRNClass
    ChIPSeq --> LoadGT
    Perturb --> LoadGT
    Omnipath --> LoadGT
    Collectri --> LoadGT
    HumanPPI --> LoadGT
    LoadGT --> BenGRNClass
    BenGRNClass --> Metrics
    
    EmbedderTask --> Benchmarker
    FinetuneTask --> Benchmarker
    Benchmarker --> BatchCorrection
    Benchmarker --> BioConservation
    
    OPData --> BatchInteg
    OPData --> LabelProj
    EmbedderTask --> LabelProj
    FinetuneTask --> BatchInteg
```

**Benchmarking Architecture**: This diagram shows how scPRINT-2 tasks connect to evaluation frameworks. The `GNInfer` task is benchmarked using BenGRN with multiple ground truth databases. The `Embedder` and `FinetuneBatchClass` tasks are evaluated using scib_metrics for batch correction and biological conservation metrics. Results are compared against Open Problems benchmarks.

Sources: [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:19-56](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:60-74]()

## Gene Network Benchmarking

### BenGRN Framework

scPRINT-2 uses the BenGRN framework to evaluate gene regulatory network inference. The workflow involves extracting attention patterns from the transformer, processing them into regulatory networks, and comparing against experimental ground truth.

```mermaid
graph LR
    subgraph "Ground Truth Sources"
        GWPS["get_perturb_gt()<br/>Genome-wide perturbation"]
        Omni["get_GT_db('omnipath')<br/>273,556 edges"]
        Collect["get_GT_db('collectri')<br/>41,595 edges"]
    end
    
    subgraph "GNInfer Pipeline"
        Attention["Attention Extraction<br/>layer=[0,1]"]
        Preprocess["Preprocessing<br/>softmax/sinkhorn"]
        Aggregate["Aggregation<br/>mean_full head_agg"]
        Filter["Filtration<br/>thresh/top-k/tmfg<br/>known GRN masking"]
    end
    
    subgraph "BenGRN Evaluation"
        ExtractLinks["extract_links()"]
        RunBench["BenGRN.run()"]
        CalcMetrics["Compute Metrics<br/>AUROC, AUPRC<br/>EPR, EPRR"]
    end
    
    GWPS --> ExtractLinks
    Omni --> ExtractLinks
    Collect --> ExtractLinks
    
    Attention --> Preprocess
    Preprocess --> Aggregate
    Aggregate --> Filter
    Filter --> RunBench
    
    ExtractLinks --> RunBench
    RunBench --> CalcMetrics
```

**Gene Network Evaluation Pipeline**: The pipeline extracts attention patterns from transformer layers, applies preprocessing and aggregation, filters edges, and evaluates against ground truth databases using BenGRN metrics.

### Ground Truth Databases

| Database | Type | Edge Count | Description |
|----------|------|------------|-------------|
| GWPS | Perturbation | 1,115,036 | Genome-wide perturbation screens |
| Omnipath | Literature | 273,556 | Curated regulatory interactions |
| Collectri | Literature | 41,595 | Transcription factor targets |
| RF2-PPI | Protein-Protein | 765,411 | Human protein interactome (threshold > 0.4) |
| CellMap | Experimental | 36,842 | U2OS AP-MS network |

Sources: [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1029-1073](), [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1089-1108]()

### Attention Extraction and Processing

The `GNInfer` task extracts attention patterns from specified transformer layers and processes them into gene regulatory networks:

**Key Parameters:**
- `layer`: Which transformer layers to extract from (e.g., `[0, 1]`)
- `preprocess`: Attention normalization method (`softmax` or `sinkhorn`)
- `head_agg`: How to aggregate across attention heads (`mean_full`)
- Filtration methods: `thresh` (threshold), `top-k`, `tmfg` (triangulated maximally filtered graph), or known GRN masking

The extracted attention is stored in `adata.varp['GRN']` as a gene-by-gene sparse matrix representing regulatory edges.

Sources: [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:19-56]()

### Evaluation Metrics

BenGRN computes standard evaluation metrics for binary classification:

- **AUROC**: Area Under Receiver Operating Characteristic curve
- **AUPRC**: Area Under Precision-Recall Curve
- **EPR**: Early Precision Rate
- **EPRR**: Early Precision-Recall Ratio

These metrics assess how well the predicted gene networks match experimental ground truth at different prediction confidence thresholds.

Sources: [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:21]()

## Embedding Quality Metrics

### Classification Performance

scPRINT-2's cell embeddings are evaluated using standard classification metrics across multiple ontology classes. The `Embedder` task with `doclass=True` predicts 9 ontology classes simultaneously:

| Ontology Class | Description | Top-K Predictions |
|----------------|-------------|-------------------|
| `cell_type_ontology_term_id` | Cell type classification | Top 3 |
| `tissue_ontology_term_id` | Tissue of origin | Top 3 |
| `disease_ontology_term_id` | Disease state | Top 3 |
| `age_group` | Age category | Top 3 |
| `assay_ontology_term_id` | Experimental assay | Top 3 |
| `ethnicity_ontology_term_id` | Donor ethnicity | Top 3 |
| `sex_ontology_term_id` | Biological sex | Single |
| `organism_ontology_term_id` | Species | Single |
| `cell_culture` | Culture status | Single |

**Evaluation Metrics:**
- **Accuracy**: Overall correct predictions
- **F1 Macro**: Macro-averaged F1 score across classes
- **F1 Micro**: Micro-averaged F1 score
- **F1 Weighted**: Weighted F1 score by class frequency

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:448]()

### Multi-Scale Embeddings

The `Embedder` task generates embeddings at multiple dimensionalities stored in `adata.obsm`:

```mermaid
graph LR
    CellEmb["scprint_emb_other<br/>256 dimensions"]
    CT["scprint_emb_cell_type<br/>64 dimensions"]
    Tissue["scprint_emb_tissue<br/>32 dimensions"]
    Disease["scprint_emb_disease<br/>32 dimensions"]
    Age["scprint_emb_age_group<br/>8 dimensions"]
    Assay["scprint_emb_assay<br/>12 dimensions"]
    Ethnicity["scprint_emb_ethnicity<br/>8 dimensions"]
    Sex["scprint_emb_sex<br/>2 dimensions"]
    Organism["scprint_emb_organism<br/>8 dimensions"]
    Culture["scprint_emb_cell_culture<br/>2 dimensions"]
    
    CellEmb --> CT
    CT --> Tissue
    Tissue --> Disease
    Disease --> Age
    Age --> Assay
    Assay --> Ethnicity
    Ethnicity --> Sex
    Sex --> Organism
    Organism --> Culture
```

**Multi-Scale Embedding Hierarchy**: Each ontology class has a dedicated embedding space with dimensionality tailored to its complexity. The total embedding dimension is 424 (256+64+32+32+8+12+8+2+8+2).

Sources: [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb:127-148]()

### Embedding Access Pattern

Embeddings are accessed from the concatenated representation:

```python
# Total dimensions: 256 + 64 + 32 + 32 + 8 + 12 + 8 + 2 + 8 + 2 = 424
cell_type_emb = embs[:, 256:256+64]
tissue_emb = embs[:, 256+64:256+64+32]
disease_emb = embs[:, 256+64+32:256+64+32+32]
# ... and so on
```

Sources: [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb:127-148]()

## Batch Correction Metrics

### scib_metrics Framework

Batch correction performance is evaluated using the `scib_metrics` package with the `Benchmarker` class. The framework assesses two complementary aspects:

1. **Batch Correction**: How well batch effects are removed
2. **Bio-Conservation**: How well biological signal is preserved

```mermaid
graph TB
    subgraph "Batch Correction Metrics"
        ASWBatch["ASW Batch<br/>Batch mixing quality"]
        kBET["kBET<br/>k-nearest neighbors<br/>batch entropy"]
        iLISI["iLISI<br/>Integration Local<br/>Inverse Simpson Index"]
        GraphConn["graph_connectivity<br/>Cluster connectivity"]
    end
    
    subgraph "Bio-Conservation Metrics"
        ASWLabel["ASW Label<br/>Cell type separation"]
        ARI["ARI<br/>Adjusted Rand Index<br/>clustering agreement"]
        NMI["NMI<br/>Normalized Mutual<br/>Information"]
        CellCycle["cell_cycle_conservation<br/>Biological variance<br/>preservation"]
        GraphConnBio["graph_connectivity<br/>Biological structure"]
        cLISI["cLISI<br/>Cell-type Local<br/>Inverse Simpson Index"]
    end
    
    subgraph "Additional Metrics"
        HVG["hvg_overlap<br/>Highly variable<br/>genes overlap"]
        IsolatedASW["isolated_label_asw<br/>Rare cell type<br/>preservation"]
        IsolatedF1["isolated_label_f1<br/>Rare cell type<br/>clustering"]
    end
    
    BatchCorrection[BatchCorrection Score]
    BioConservation[BioConservation Score]
    
    ASWBatch --> BatchCorrection
    kBET --> BatchCorrection
    iLISI --> BatchCorrection
    GraphConn --> BatchCorrection
    
    ASWLabel --> BioConservation
    ARI --> BioConservation
    NMI --> BioConservation
    CellCycle --> BioConservation
    GraphConnBio --> BioConservation
    cLISI --> BioConservation
```

**scib_metrics Evaluation Framework**: Metrics are organized into batch correction (top) and bio-conservation (bottom) categories, with additional specialized metrics for edge cases.

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:63]()

### Batch Correction Metrics Details

| Metric | Range | Optimal | Description |
|--------|-------|---------|-------------|
| **ASW Batch** | [-1, 1] | Higher | Average Silhouette Width for batch labels (batch mixing) |
| **kBET** | [0, 1] | Higher | k-nearest neighbor Batch Effect Test acceptance rate |
| **iLISI** | [1, #batches] | Higher | Integration LISI - diversity of batches in local neighborhoods |
| **Graph Connectivity** | [0, 1] | Higher | Fraction of cells with connected same-label neighbors |

### Bio-Conservation Metrics Details

| Metric | Range | Optimal | Description |
|--------|-------|---------|-------------|
| **ASW Label** | [-1, 1] | Higher | Average Silhouette Width for cell type labels (separation) |
| **ARI** | [0, 1] | Higher | Adjusted Rand Index between true and predicted clusters |
| **NMI** | [0, 1] | Higher | Normalized Mutual Information between true and predicted clusters |
| **cLISI** | [1, #celltypes] | Lower | Cell-type LISI - homogeneity of cell types in neighborhoods |
| **Cell Cycle** | [0, 1] | Higher | Preservation of cell cycle variance |

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:472-848]()

### Evaluation Workflow

```mermaid
graph LR
    subgraph "Input Data"
        AnnData["AnnData with<br/>embeddings"]
        Labels["Batch labels<br/>Cell type labels"]
    end
    
    subgraph "Benchmarker Setup"
        CreateBench["Benchmarker(<br/>adata,<br/>batch_key='batch',<br/>label_key='cell_type',<br/>embedding_obsm_keys=['X_emb']<br/>)"]
        PrepareMetrics["Prepare metric set<br/>BatchCorrection<br/>BioConservation"]
    end
    
    subgraph "Execution"
        RunBench["bm.benchmark()"]
        ComputeBatch["Compute batch metrics"]
        ComputeBio["Compute bio metrics"]
    end
    
    subgraph "Results"
        BatchScores["Batch correction scores"]
        BioScores["Bio-conservation scores"]
        AggregateDf["pd.DataFrame with<br/>all metrics"]
    end
    
    AnnData --> CreateBench
    Labels --> CreateBench
    CreateBench --> PrepareMetrics
    PrepareMetrics --> RunBench
    RunBench --> ComputeBatch
    RunBench --> ComputeBio
    ComputeBatch --> BatchScores
    ComputeBio --> BioScores
    BatchScores --> AggregateDf
    BioScores --> AggregateDf
```

**scib_metrics Evaluation Workflow**: The workflow creates a `Benchmarker` instance with the data and labels, runs the benchmark, and collects batch correction and bio-conservation scores into a results dataframe.

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:63]()

## Open Problems Benchmarks

scPRINT-2 participates in Open Problems in Single-Cell Analysis benchmarks for standardized comparison with other methods.

### Datasets

| Dataset | Description | Cells | Batches |
|---------|-------------|-------|---------|
| `cellxgene_census/dkd` | Diabetic kidney disease | ~50K | Multiple |
| `cellxgene_census/gtex_v9` | GTEx v9 tissues | Variable | Donor |
| `cellxgene_census/hypomap` | Hypothalamus map | Variable | Study |
| `cellxgene_census/immune_cell_atlas` | Immune cell atlas | Variable | Study |
| `cellxgene_census/mouse_pancreas_atlas` | Mouse pancreas | Variable | Study |
| `cellxgene_census/tabula_sapiens` | Tabula Sapiens | Variable | Donor |

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:236-257]()

### Label Projection Task

The label projection task evaluates zero-shot and fine-tuned cell type prediction. Results are compared against 19 methods:

**Baseline Methods:**
- `knn`, `logistic_regression`, `naive_bayes`, `mlp`, `xgboost`
- `majority_vote`, `random_labels`, `true_labels`

**Foundation Models:**
- `scgpt_zeroshot`, `scgpt_finetuned`, `geneformer`, `uce`, `scimilarity`, `scimilarity_knn`

**Integration Methods:**
- `scanvi`, `scanvi_scarches`, `seurat_transferdata`, `singler`

**scPRINT-2**: Evaluated using the `Embedder` task with `doclass=True` for zero-shot prediction.

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:448]()

### Batch Integration Task

The batch integration task evaluates how well methods remove batch effects while preserving biological signal. Results are compared against 26 methods:

**Integration Methods:**
- `harmony`, `harmonypy`, `bbknn`, `combat`, `scanorama`, `scanvi`, `scvi`
- `liger`, `pyliger`, `mnnpy`, `batchelor_fastmnn`, `batchelor_mnn_correct`
- `scalex`

**Foundation Models:**
- `geneformer`, `scgpt_zeroshot`, `scgpt_finetuned`, `uce`, `scimilarity`

**Baselines:**
- `no_integration`, `no_integration_batch`, `embed_cell_types`, `embed_cell_types_jittered`
- `shuffle_integration`, `shuffle_integration_by_batch`, `shuffle_integration_by_cell_type`

**scPRINT-2**: Evaluated in two modes:
1. Zero-shot embeddings using `Embedder`
2. Fine-tuned batch correction using `FinetuneBatchClass`

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:472-848]()

### Results Collection

Open Problems results are downloaded and parsed from JSON format:

```python
# Download results
url_batch = "https://raw.githubusercontent.com/openproblems-bio/website/main/results/batch_integration/data/results.json"
url_label = "https://raw.githubusercontent.com/openproblems-bio/website/main/results/label_projection/data/results.json"

# Parse into dataframes by dataset
res = {}
for dataset in data_batch:
    dataset_id = dataset["dataset_id"]
    if dataset_id not in res:
        res[dataset_id] = {}
    res[dataset_id].update({dataset["method_id"]: dataset["metric_values"]})
```

Results are organized by dataset and method, allowing direct comparison of scPRINT-2 against all baseline methods.

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:166-213]()

## Results Visualization

### Plotting Tools

Benchmarking notebooks provide visualization utilities for analyzing results:

**Confusion Matrices:**
- Cross-tabulation of predicted vs. true labels by organism or cell type
- Used to assess prediction accuracy and error patterns

**Metric Comparison Tables:**
- Side-by-side comparison of all methods on all metrics
- DataFrames with methods as columns, metrics as rows

**UMAP Visualizations:**
- Embedding quality assessment through dimensionality reduction
- Colored by batch labels (assess mixing) and cell type labels (assess separation)

Sources: [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb:259-617]()

### Organism Prediction Analysis

For large-scale analyses, organism prediction accuracy can be visualized as a confusion matrix:

```python
# Create confusion matrix of predicted vs true organisms
pd.crosstab(
    row_0=predicted_organism, 
    col_0=true_organism
)
```

This reveals cross-species prediction patterns, particularly for human (NCBITaxon:9606) vs. mouse (NCBITaxon:10090) embeddings.

Sources: [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb:259-617]()

### Cross-Species Evaluation

For cross-species transfer learning evaluation (e.g., human ← mouse):

```mermaid
graph LR
    subgraph "Data Preparation"
        HumanData["Human Dataset<br/>tissue/cell_type labels"]
        MouseData["Mouse Dataset<br/>uppercase gene names"]
        Intersect["Gene Intersection<br/>13,090 shared genes"]
    end
    
    subgraph "Model Application"
        Preprocess["Preprocessor<br/>normalize, filter"]
        Embedder["Embedder task<br/>generate embeddings"]
    end
    
    subgraph "Evaluation"
        OT["Optimal Transport<br/>ot.emd()"]
        CosSimil["Cosine Similarity<br/>cross-species"]
        BenchOT["Benchmark OT<br/>distance"]
    end
    
    HumanData --> Intersect
    MouseData --> Intersect
    Intersect --> Preprocess
    Preprocess --> Embedder
    Embedder --> OT
    Embedder --> CosSimil
    OT --> BenchOT
```

**Cross-Species Evaluation Pipeline**: Datasets are aligned by shared genes, preprocessed, embedded using the model, and evaluated using optimal transport distance and cosine similarity between species.

Sources: [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:90-231]()

### Generative Modeling Evaluation

The `Generate` task is evaluated by comparing generated expression profiles with ground truth:

**Evaluation Approach:**
1. Extract cell embeddings from source species (e.g., mouse)
2. Generate expression profiles for target species (e.g., human) using `Generate` task
3. Compute optimal transport distance between generated and true distributions
4. Assess gene-level correlation and expression pattern preservation

Sources: [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:450-646]()

## Comparative Benchmarking

### Model Comparison Matrix

scPRINT-2 is compared against several foundation models and traditional methods:

| Model | Type | Parameters | Pretraining Data | Embedding Dim |
|-------|------|------------|------------------|---------------|
| **scPRINT-2** | Transformer | 90M-1.6B | 350M cells, 16 species | 256-424 |
| scGPT | Transformer | ~100M | ~33M cells, human | Variable |
| Geneformer | Transformer | ~100M | ~30M cells, human | Variable |
| UCE | Transformer | Unknown | CellXGene Census | Variable |
| scVI | VAE | ~10M | Task-specific | 10-50 |
| scimilarity | Contrastive | Unknown | Task-specific | Variable |

### Task-Specific Comparisons

**Gene Network Inference:**
- Compared against GENIE3 (random forest baseline)
- Evaluated on BenGRN benchmark suite
- Metrics: AUROC, AUPRC against ChIP-seq and perturbation data

**Batch Correction:**
- Compared against Harmony, Scanorama, MNN, Combat, LIGER, scVI, scANVI
- Full scib_metrics evaluation
- 13+ metrics across batch correction and bio-conservation

**Cell Type Classification:**
- Compared against scGPT (zero-shot and fine-tuned), Geneformer, UCE, scimilarity
- Zero-shot performance on held-out datasets
- Multi-class F1 scores and accuracy

Sources: [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:41](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:448]()

## Benchmark Execution

### Command-Line Interface

Benchmarks can be executed using the CLI:

```bash
# Run embedding and classification
scprint2 embed --adata data.h5ad --model path/to/checkpoint.ckpt --doclass True

# Run GRN inference
scprint2 gninfer --adata data.h5ad --model path/to/checkpoint.ckpt --layer 0 1

# Run batch correction fine-tuning
scprint2 fit --config configs/finetune_batch.yml --adata data.h5ad
```

### Notebook-Based Evaluation

Primary benchmarking is conducted through Jupyter notebooks:

- **`gene_networks.ipynb`**: Complete GRN inference benchmark with BenGRN
- **`batch_corr_op.ipynb`**: Open Problems batch integration and label projection
- **`large_dataset_analysis.ipynb`**: Large-scale embedding quality assessment
- **`generative_modelling.ipynb`**: Cross-species transfer and generation

Each notebook includes:
- Data loading and preprocessing
- Model loading and task execution
- Metric computation
- Results visualization and comparison tables

Sources: [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1-58](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:1-75]()

---