# Use Cases

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Dockerfile](Dockerfile)
- [figures/nice_umap_explain.ipynb](figures/nice_umap_explain.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb](notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb)

</details>



This page documents real-world applications of scPRINT-2 in biological research, including disease modeling, large-scale data integration, and cross-species analysis. These examples demonstrate how scPRINT-2's pretrained foundation model can be applied to address complex biological questions.

For step-by-step implementation guides, see the tutorial pages: [Denoising](#9.1), [Embedding and Classification](#9.2), [Gene Network Inference](#9.3), [Cross-Species Analysis](#9.4), and [Spatial Transcriptomics](#9.5). For information about training your own models, see [Training](#6).

---

## Gene Regulatory Network Inference for Disease Understanding

scPRINT-2 can infer gene regulatory networks (GRNs) from single-cell data by extracting and processing attention patterns from its transformer layers. This capability enables researchers to understand transcriptional regulation in healthy and diseased tissues.

### Workflow

```mermaid
graph TB
    subgraph "Input Data"
        AnnData["AnnData Object<br/>Single-cell expression"]
        GTNetworks["Ground Truth Networks<br/>ChIP-seq, Perturbations"]
    end
    
    subgraph "Model Inference"
        Model["scPRINT2<br/>loaded from checkpoint"]
        GNInfer["GNInfer Task<br/>scprint2.tasks.GNInfer"]
        AttentionExtract["Attention Extraction<br/>layer=[0,1]"]
    end
    
    subgraph "Processing"
        Preprocess["preprocess<br/>softmax/sinkhorn"]
        HeadAgg["head_agg<br/>mean_full"]
        Filter["Filtration<br/>thresh/top-k/tmfg"]
    end
    
    subgraph "Validation"
        BenGRN["BenGRN Framework<br/>bengrn.BenGRN"]
        GTComparison["GT Databases<br/>omnipath, collectri<br/>gwps, humaninter"]
        Metrics["AUPRC, AUROC<br/>Early Precision"]
    end
    
    subgraph "Output"
        GRNMatrix["GRN Matrix<br/>adata.varp['GRN']"]
        TFTargets["TF → Target Edges<br/>Weighted interactions"]
    end
    
    AnnData --> Model
    Model --> GNInfer
    GNInfer --> AttentionExtract
    AttentionExtract --> Preprocess
    Preprocess --> HeadAgg
    HeadAgg --> Filter
    Filter --> GRNMatrix
    
    GRNMatrix --> BenGRN
    GTNetworks --> GTComparison
    GTComparison --> BenGRN
    BenGRN --> Metrics
    
    GRNMatrix --> TFTargets
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:32-48]()

### Implementation Details

The `GNInfer` task extracts attention weights from specified transformer layers and processes them through multiple stages:

| Stage | Method | Purpose |
|-------|--------|---------|
| **Extraction** | `layer=[0,1]` | Select which transformer layers to use |
| **Preprocessing** | `softmax`/`sinkhorn` | Normalize attention weights |
| **Aggregation** | `mean_full` | Combine attention heads |
| **Filtration** | `thresh`/`top-k`/`tmfg` | Select significant edges |

The resulting network is stored in `adata.varp['GRN']` as a sparse matrix where rows represent transcription factors and columns represent target genes.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:32-48]()

### Validation Against Multiple Ground Truth Sources

```mermaid
graph LR
    subgraph "Predicted Network"
        scPRINT["scPRINT2 GRN<br/>Attention-derived"]
    end
    
    subgraph "Ground Truth Sources"
        GWPS["GWPS<br/>1,115,036 edges<br/>Perturbation data"]
        Omnipath["Omnipath<br/>273,556 edges<br/>Literature-curated"]
        Collectri["Collectri<br/>41,595 edges<br/>TF-target DB"]
        HumanInter["Human Interactome<br/>765,411 edges<br/>RF2-PPI > 0.4"]
        CellMap["CellMap<br/>36,842 edges<br/>AP-MS data"]
    end
    
    subgraph "Benchmarking"
        BenGRNMetrics["BenGRN Metrics<br/>AUPRC, AUROC<br/>Early Precision"]
    end
    
    scPRINT --> BenGRNMetrics
    GWPS --> BenGRNMetrics
    Omnipath --> BenGRNMetrics
    Collectri --> BenGRNMetrics
    HumanInter --> BenGRNMetrics
    CellMap --> BenGRNMetrics
```

The notebook demonstrates comparison against five different ground truth sources, each capturing different aspects of gene regulation. GWPS provides perturbation-based validation, while Omnipath and Collectri offer literature-curated interactions. The Human Interactome (RF2-PPI) provides protein-protein interaction predictions, and CellMap offers experimental AP-MS data.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1029-1108]()

---

## Large-Scale Cell Atlas Analysis

scPRINT-2 enables analysis of millions of cells by generating multi-scale embeddings and multi-label classifications in a single forward pass.

### Embedding Structure

The model generates hierarchical embeddings for different biological attributes:

```mermaid
graph TB
    subgraph "Input"
        Cells["Single Cells<br/>~millions"]
    end
    
    subgraph "Model Output Dimensions"
        Other["other: 256-dim"]
        CellType["cell_type: 64-dim"]
        Tissue["tissue: 32-dim"]
        Disease["disease: 32-dim"]
        Age["age_group: 8-dim"]
        Assay["assay: 12-dim"]
        Ethnicity["ethnicity: 8-dim"]
        Sex["sex: 2-dim"]
        Organism["organism: 8-dim"]
        Culture["cell_culture: 2-dim"]
    end
    
    subgraph "Total Embedding"
        Combined["424-dim concatenated<br/>256+64+32+32+8+12+8+2+8+2"]
    end
    
    subgraph "Classifications"
        Top3["Top-3 Predictions<br/>3+3+3+3+3+3+1+3+1 = 23 values"]
        Scores["Confidence Scores<br/>per prediction"]
    end
    
    Cells --> Other
    Cells --> CellType
    Cells --> Tissue
    Cells --> Disease
    Cells --> Age
    Cells --> Assay
    Cells --> Ethnicity
    Cells --> Sex
    Cells --> Organism
    Cells --> Culture
    
    Other --> Combined
    CellType --> Combined
    Tissue --> Combined
    Disease --> Combined
    Age --> Combined
    Assay --> Combined
    Ethnicity --> Combined
    Sex --> Combined
    Organism --> Combined
    Culture --> Combined
    
    Combined --> Top3
    Combined --> Scores
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb:127-149]()

### Accessing Embeddings and Classifications

```python
# Embedding dimensions
embs[:, 0:256]          # other embedding
embs[:, 256:320]        # cell_type embedding (64-dim)
embs[:, 320:352]        # tissue embedding (32-dim)
# ... and so on

# Classification predictions
cl[:, 0:3]              # top-3 cell type predictions
scores[:, 0:3]          # confidence scores for cell types
cl[:, 3:6]              # top-3 tissue predictions
scores[:, 3:6]          # confidence scores for tissues
# ... and so on
```

The label decoders convert numeric predictions to ontology terms:

**Sources:** [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb:158-160]()

### Multi-Organism Analysis

```mermaid
graph TB
    subgraph "Organism Distribution"
        Human["NCBITaxon:9606<br/>Homo sapiens<br/>13.7M cells"]
        Mouse["NCBITaxon:10090<br/>Mus musculus<br/>6.1M cells"]
        Cattle["NCBITaxon:9913<br/>Bos taurus<br/>158k cells"]
        Pig["NCBITaxon:9823<br/>Sus scrofa<br/>97k cells"]
        Others["13 other species<br/>Various counts"]
    end
    
    subgraph "Analysis"
        CrossTable["Crosstab Matrix<br/>16 organisms × 16 organisms"]
        Distribution["Cell Count Distribution<br/>per organism pair"]
    end
    
    Human --> CrossTable
    Mouse --> CrossTable
    Cattle --> CrossTable
    Pig --> CrossTable
    Others --> CrossTable
    
    CrossTable --> Distribution
```

The crosstab analysis reveals the distribution of cells across different organisms in the dataset, enabling cross-species comparison and validation.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb:259-617]()

---

## Batch Correction and Multi-Study Integration

scPRINT-2 addresses batch effects in multi-study datasets through the `FinetuneBatchClass` task, which fine-tunes embeddings to minimize technical variation while preserving biological signal.

### Open Problems Benchmarking

```mermaid
graph TB
    subgraph "Datasets"
        DKD["cellxgene_census/dkd"]
        GTEX["cellxgene_census/gtex_v9"]
        Hypomap["cellxgene_census/hypomap"]
        ICA["cellxgene_census/immune_cell_atlas"]
        MPA["cellxgene_census/mouse_pancreas_atlas"]
        TS["cellxgene_census/tabula_sapiens"]
    end
    
    subgraph "Tasks"
        BatchInt["Batch Integration<br/>results_batch.json"]
        LabelProj["Label Projection<br/>results_label.json"]
    end
    
    subgraph "scPRINT2 Pipeline"
        Embedder["Embedder Task<br/>doclass=True"]
        FinetuneBatch["FinetuneBatchClass<br/>xpressor vs full mode"]
        MMDLoss["MMD Loss<br/>batch effect removal"]
    end
    
    subgraph "Evaluation"
        SCIB["scib_metrics.Benchmarker"]
        BatchMetrics["Batch Metrics<br/>ASW, kBET, iLISI"]
        BioMetrics["Bio Metrics<br/>ARI, NMI, cLISI"]
    end
    
    DKD --> BatchInt
    GTEX --> BatchInt
    Hypomap --> BatchInt
    ICA --> BatchInt
    MPA --> BatchInt
    TS --> BatchInt
    
    DKD --> LabelProj
    GTEX --> LabelProj
    Hypomap --> LabelProj
    ICA --> LabelProj
    MPA --> LabelProj
    TS --> LabelProj
    
    BatchInt --> Embedder
    BatchInt --> FinetuneBatch
    LabelProj --> Embedder
    
    Embedder --> MMDLoss
    FinetuneBatch --> MMDLoss
    
    MMDLoss --> SCIB
    SCIB --> BatchMetrics
    SCIB --> BioMetrics
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:60-74](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:166-180]()

### Batch Correction Metrics Comparison

The Open Problems benchmark provides comprehensive evaluation across multiple methods. Example metrics for DKD dataset:

| Method | ASW Batch | ASW Label | iLISI | kBET | ARI | NMI |
|--------|-----------|-----------|-------|------|-----|-----|
| scVI | 0.9166 | 0.5754 | 0.303 | 0.2538 | 0.8284 | 0.8711 |
| scANVI | 0.9099 | 0.6334 | 0.3153 | 0.2521 | 0.7806 | 0.8628 |
| Harmony | 0.9066 | 0.6466 | 0.333 | 0.4251 | 0.7867 | 0.8672 |
| scPRINT2 | TBD | TBD | TBD | TBD | TBD | TBD |

Higher ASW (Average Silhouette Width) batch scores and kBET scores indicate better batch mixing. Higher ASW label scores, ARI (Adjusted Rand Index), and NMI (Normalized Mutual Information) indicate better preservation of biological structure.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:452-848]()

### Label Projection Performance

```mermaid
graph LR
    subgraph "Zero-Shot Methods"
        scPRINTZS["scPRINT2<br/>zero-shot<br/>0.85-0.95 accuracy"]
        scGPTZS["scGPT<br/>zero-shot<br/>0.85 accuracy"]
        Scimilarity["scimilarity<br/>0.89 accuracy"]
    end
    
    subgraph "Fine-Tuned Methods"
        LogReg["Logistic Regression<br/>0.96 accuracy"]
        XGBoost["XGBoost<br/>0.96 accuracy"]
        MLP["MLP<br/>0.95 accuracy"]
        ScanVI["ScanVI<br/>0.96 accuracy"]
    end
    
    subgraph "Baselines"
        Random["Random Labels<br/>0.18 accuracy"]
        Majority["Majority Vote<br/>0.30 accuracy"]
    end
```

On the DKD dataset, zero-shot annotation methods achieve 85-95% accuracy, while fine-tuned methods reach 95-96%. scPRINT-2's zero-shot performance is competitive with fine-tuned approaches on some datasets.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:447-449]()

---

## Cross-Species Disease Modeling

scPRINT-2 enables transfer of biological insights between species through cross-species embedding and generative modeling.

### Mouse-to-Human Transfer Workflow

```mermaid
graph TB
    subgraph "Data Preparation"
        MouseData["Mouse Dataset<br/>task4_mouse.h5ad<br/>NCBITaxon:10090"]
        HumanData["Human Dataset<br/>task4_human.h5ad<br/>NCBITaxon:9606"]
        Preprocessing["Preprocessor<br/>is_symbol=True<br/>force_preprocess=True"]
        GeneAlign["Gene Alignment<br/>13,090 common genes<br/>uppercase conversion"]
    end
    
    subgraph "Model Loading"
        Checkpoint["Model Checkpoint<br/>ji9krimq.ckpt"]
        scPRINT2Model["scPRINT2.load_from_checkpoint<br/>precpt_gene_emb=None"]
    end
    
    subgraph "Embedding Generation"
        EmbedderTask["Embedder Task<br/>doclass=True"]
        MouseEmb["Mouse Embeddings<br/>31,474 cells"]
        HumanEmb["Human Embeddings<br/>52,811 cells"]
    end
    
    subgraph "Cross-Species Transfer"
        OT["Optimal Transport<br/>ot.emd<br/>Wasserstein distance"]
        TransferMatrix["Transport Matrix<br/>mouse → human"]
    end
    
    subgraph "Generation"
        GenerateTask["Generate Task<br/>from cell embeddings"]
        SyntheticExpr["Synthetic Expression<br/>human genes<br/>mouse cell states"]
    end
    
    subgraph "Validation"
        DGE["Differential Expression<br/>volcano plots"]
        GSEA["Gene Set Enrichment<br/>gseapy"]
        CellTypeAnnot["Cell Type Annotation<br/>bionty.CellType"]
    end
    
    MouseData --> Preprocessing
    HumanData --> Preprocessing
    Preprocessing --> GeneAlign
    
    Checkpoint --> scPRINT2Model
    
    GeneAlign --> EmbedderTask
    scPRINT2Model --> EmbedderTask
    EmbedderTask --> MouseEmb
    EmbedderTask --> HumanEmb
    
    MouseEmb --> OT
    HumanEmb --> OT
    OT --> TransferMatrix
    
    TransferMatrix --> GenerateTask
    scPRINT2Model --> GenerateTask
    GenerateTask --> SyntheticExpr
    
    SyntheticExpr --> DGE
    SyntheticExpr --> GSEA
    SyntheticExpr --> CellTypeAnnot
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:1-47](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:90-232]()

### Gene Mapping and Preprocessing

The cross-species analysis requires careful gene mapping:

```python
# Convert mouse genes to uppercase for alignment
mouse.var.index = mouse.var.index.str.upper()

# Filter to common genes
human = human[:, human.var.index.isin(mouse.var.index)]
mouse = mouse[:, mouse.var.index.isin(human.var.index)]

# 13,090 common genes between species
```

The `Preprocessor` adds missing genes from the model's vocabulary and standardizes cell type annotations using `bionty.CellType`:

**Sources:** [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:164-171]()

### Cell Type Standardization

```mermaid
graph LR
    subgraph "Original Labels"
        MouseLabels["Mouse Cell Types<br/>Loop of Henle<br/>Sinusoidal endothelial<br/>Epithelial intermediated<br/>etc."]
        HumanLabels["Human Cell Types<br/>Smooth muscle<br/>Epithelial<br/>Macrophage<br/>etc."]
    end
    
    subgraph "Standardization"
        Bionty["bionty.CellType.standardize<br/>return_mapper=True<br/>return_field='ontology_id'"]
        Additional["Additional Mappings<br/>manual curation"]
    end
    
    subgraph "Ontology Terms"
        CLTerms["Cell Ontology IDs<br/>CL:1000909 (Loop of Henle)<br/>CL:0002262 (Sinusoidal)<br/>CL:0000066 (Epithelial)<br/>etc."]
    end
    
    MouseLabels --> Bionty
    HumanLabels --> Bionty
    Bionty --> Additional
    Additional --> CLTerms
```

The standardization enables cross-species comparison by mapping species-specific labels to common Cell Ontology terms.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:289-312](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:366-383]()

### Optimal Transport for Distribution Alignment

Optimal transport (`ot.emd`) computes a transport matrix that maps mouse cell embeddings to the human embedding space while minimizing the Wasserstein distance. This enables the `Generate` task to synthesize human gene expression profiles that correspond to mouse cell states.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:1-47]()

---

## Annotation Refinement

scPRINT-2 provides utilities for improving cell type annotations through iterative refinement.

### Zero-Shot Annotation Pipeline

```mermaid
graph TB
    subgraph "Input"
        Adata["AnnData<br/>with predicted labels"]
        TopK["top-k predictions<br/>confidence scores"]
    end
    
    subgraph "Refinement Process"
        ZeroShotRefine["zero_shot_annotation_with_refinement<br/>scprint2.utils"]
        OntologyTree["Ontology Hierarchy<br/>parent-child relationships"]
        ConsensusVoting["Consensus Voting<br/>across predictions"]
    end
    
    subgraph "Quality Control"
        ConfidenceFilter["Confidence Threshold<br/>filter low-quality"]
        ConsistencyCheck["Consistency Check<br/>ontology constraints"]
    end
    
    subgraph "Output"
        RefinedLabels["Refined Annotations<br/>adata.obs['cell_type_refined']"]
        QualityScores["Quality Metrics<br/>per cell"]
    end
    
    Adata --> ZeroShotRefine
    TopK --> ZeroShotRefine
    
    ZeroShotRefine --> OntologyTree
    ZeroShotRefine --> ConsensusVoting
    
    OntologyTree --> ConfidenceFilter
    ConsensusVoting --> ConfidenceFilter
    
    ConfidenceFilter --> ConsistencyCheck
    ConsistencyCheck --> RefinedLabels
    ConsistencyCheck --> QualityScores
```

The refinement process leverages the hierarchical structure of biological ontologies to improve annotation quality by considering parent-child relationships and enforcing biological consistency.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:69]()

---

## Summary of Code Entities

| Component | Class/Function | Purpose |
|-----------|---------------|---------|
| **GRN Inference** | `scprint2.tasks.GNInfer` | Extract attention patterns for regulatory networks |
| | `bengrn.BenGRN` | Benchmark predicted networks against ground truth |
| | `bengrn.get_GT_db` | Load reference networks (omnipath, collectri) |
| | `bengrn.get_perturb_gt` | Load perturbation-based ground truth |
| **Batch Correction** | `scprint2.tasks.FinetuneBatchClass` | Fine-tune for batch effect removal |
| | `scib_metrics.benchmark.Benchmarker` | Evaluate integration quality |
| | `scib_metrics.benchmark.BatchCorrection` | Batch-specific metrics |
| | `scib_metrics.benchmark.BioConservation` | Biological signal preservation |
| **Embeddings** | `scprint2.tasks.Embedder` | Generate multi-scale embeddings |
| | `scprint2.tasks.cell_emb.compute_classification` | Compute top-k predictions |
| **Generation** | `scprint2.tasks.Generate` | Synthesize expression from embeddings |
| | `ot.emd` | Optimal transport for alignment |
| **Annotation** | `scprint2.utils.zero_shot_annotation_with_refinement` | Refine predicted labels |
| | `bionty.CellType.standardize` | Map labels to ontology terms |
| **Preprocessing** | `scdataloader.Preprocessor` | Normalize and align data |
| **Visualization** | `scprint2.utils.utils.volcano` | Differential expression plots |

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](), [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb]()

---