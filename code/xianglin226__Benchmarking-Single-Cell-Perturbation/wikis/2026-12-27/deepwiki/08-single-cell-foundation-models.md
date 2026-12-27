# Single-Cell Foundation Models

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [scFM/README.md](scFM/README.md)

</details>



## Purpose and Scope

This document provides a comprehensive catalog of 23 single-cell foundation models developed between 2021-2024, serving as a reference resource for researchers and developers working with single-cell data analysis. The catalog includes transformer-based models, generative models, and specialized architectures designed for various single-cell analysis tasks including cell type annotation, multi-omics integration, and biological network inference.

For interactive analysis tools using perturbation data, see [FastPert Interactive Platform](#2). For datasets and experimental results, see [Data Resources](#3).

## Foundation Model Catalog Overview

The single-cell foundation model landscape encompasses 23 distinct architectures spanning transformer-based language models, generative frameworks, and specialized neural networks. These models address core challenges in single-cell genomics including cell type identification, multi-modal data integration, and biological pathway analysis.

### Foundation Model Distribution by Year
```mermaid
graph LR
    subgraph "2021"
        DeepMAPS["DeepMAPS"]
    end
    
    subgraph "2022"
        scBERT["scBERT"]
        TransCluster["TransCluster"] 
        scMVP["scMVP"]
    end
    
    subgraph "2023"
        scGPT["scGPT"]
        Geneformer["Geneformer"]
        CellLM["CellLM"]
        Tgpt["Tgpt"]
        Scimilarity["Scimilarity"]
        scFoundation["scFoundation"]
        TOSICA["TOSICA"]
        CIForm["CIForm"]
        scTransSort["scTransSort"]
        scMoFormer["scMoFormer"]
        scTranslator["scTranslator"]
        Cell2Sentence["Cell2Sentence"]
        genePT["genePT"]
    end
    
    subgraph "2024"
        scMulan["scMulan"]
        Nicheformer["Nicheformer"]
        CellPLM["CellPLM"]
        UCE["UCE"]
        PaSCient["PaSCient"]
        mcBERT["mcBERT"]
    end
```

**Sources:** [scFM/README.md:1-27]()

## Model Categories and Technical Architectures

### Model Classification by Primary Function
```mermaid
graph TB
    subgraph "Cell_Type_Annotation"
        scBERT_ann["scBERT"]
        TransCluster_ann["TransCluster"]
        TOSICA_ann["TOSICA"]
        CIForm_ann["CIForm"]
        scTransSort_ann["scTransSort"]
    end
    
    subgraph "Foundation_Models"
        scGPT_found["scGPT"]
        Geneformer_found["Geneformer"]
        scFoundation_found["scFoundation"]
        UCE_found["UCE"]
        CellPLM_found["CellPLM"]
    end
    
    subgraph "Multi_Modal_Integration"
        scMVP_multi["scMVP"]
        scMoFormer_multi["scMoFormer"]
        Nicheformer_multi["Nicheformer"]
    end
    
    subgraph "Specialized_Applications"
        DeepMAPS_spec["DeepMAPS<br/>Network Inference"]
        scTranslator_spec["scTranslator<br/>Transcriptome to Proteome"]
        Cell2Sentence_spec["Cell2Sentence<br/>LLM Integration"]
        PaSCient_spec["PaSCient<br/>Patient-Level Analysis"]
    end
```

**Sources:** [scFM/README.md:4-26]()

## Comprehensive Model Reference Table

| Model Name | Year | Journal | Primary Architecture | Key Application |
|------------|------|---------|---------------------|-----------------|
| `DeepMAPS` | 2021 | Nature Communications | Heterogeneous Graph Transformer | Biological network inference |
| `scBERT` | 2022 | Nature Machine Intelligence | BERT-based Language Model | Cell type annotation |
| `TransCluster` | 2022 | Frontiers in Genetics | Transformer-based Deep Learning | Cell type identification |
| `scMVP` | 2022 | Genome Biology | Deep Generative Model | Multi-view profiling (RNA-seq + ATAC-seq) |
| `scGPT` | 2023 | Nature Methods | Generative Pre-trained Transformer | Foundation model for multi-omics |
| `Geneformer` | 2023 | Nature | Transfer Learning Framework | Network biology predictions |
| `CellLM` | 2023 | Preprint | Contrastive Learning Model | Large-scale cell representation |
| `Tgpt` | 2023 | iScience | Generative Pre-training | Single-cell transcriptome analysis |
| `Scimilarity` | 2023 | Preprint | Foundational Model | Cell atlas querying |
| `scFoundation` | 2023 | Preprint | Large Scale Foundation Model | Single-cell transcriptomics |
| `TOSICA` | 2023 | Nature Communications | Transformer Architecture | Cell type annotation |
| `CIForm` | 2023 | Briefings in Bioinformatics | Transformer-based Model | Large-scale cell annotation |
| `scTransSort` | 2023 | Biomolecules | Transformer with Gene Embeddings | Cell type annotation |
| `scMoFormer` | 2023 | CIKM | Multimodal Transformer | Single-cell multimodal prediction |
| `scTranslator` | 2023 | Preprint | Generative Model | Transcriptome to proteome translation |
| `Cell2Sentence` | 2023 | Preprint | LLM Integration | Biology language modeling |
| `genePT` | 2023 | Preprint | ChatGPT-derived Foundation | Gene and cell modeling |
| `scMulan` | 2024 | ICRCMB | Multitask Generative PLM | Single-cell analysis |
| `Nicheformer` | 2024 | Preprint | Foundation Model | Single-cell and spatial omics |
| `CellPLM` | 2024 | ICLR | Pre-trained Language Model | Beyond single cells |
| `UCE` | 2024 | Preprint | Universal Embeddings | Cell biology foundation |
| `PaSCient` | 2024 | Preprint | Multi-cellular Representations | Patient-level disease states |
| `mcBERT` | 2024 | Preprint | BERT-based Architecture | Patient-level transcriptomics |

**Sources:** [scFM/README.md:2-26]()

## Technical Implementation Patterns

### Architecture Evolution Timeline
```mermaid
timeline
    title "Single-Cell Foundation Model Evolution"
    
    section "2021-2022: Early Foundations"
        2021 : DeepMAPS
             : Graph Transformer
        2022 : scBERT, TransCluster, scMVP
             : BERT adaptation
             : Transformer clustering
             : Multi-view generative
    
    section "2023: Foundation Model Boom"
        Early 2023 : scGPT, Geneformer
                   : GPT for single-cell
                   : Transfer learning
        Mid 2023   : CellLM, Tgpt, scFoundation
                   : Contrastive learning
                   : Large-scale pre-training
        Late 2023  : TOSICA, CIForm, scTranslator
                   : Interpretable transformers
                   : Cross-modal translation
    
    section "2024: Specialized Applications"
        2024 : scMulan, Nicheformer, CellPLM
             : Multitask generative
             : Spatial omics integration
             : Beyond single cells
```

**Sources:** [scFM/README.md:4-26]()

### Model Access and Implementation

The foundation models catalog is maintained in a structured format within the repository's `scFM` directory. Each model entry includes standardized metadata:

- **Model identifier**: Linked name for reference
- **Publication year**: Temporal classification 
- **Journal venue**: Publication credibility indicator
- **Full title**: Complete technical description

This catalog serves as a central reference point for researchers implementing single-cell perturbation benchmarks, providing quick access to relevant foundation models that can be integrated with the repository's analysis tools.

### Integration with Repository Ecosystem

The foundation models catalog connects with other repository components:

- **FastPert Platform**: Foundation models can serve as feature extractors for the DEG and pathway analysis tools
- **Data Resources**: Pre-computed embeddings from foundation models could enhance perturbation analysis
- **Benchmarking Framework**: Foundation models represent state-of-the-art baselines for comparison

**Sources:** [scFM/README.md:1-27]()

## Publication Venues and Impact

The models span high-impact venues including:

- **Nature family**: Nature, Nature Methods, Nature Communications, Nature Machine Intelligence (7 models)
- **Specialized journals**: Genome Biology, Briefings in Bioinformatics, iScience (3 models)  
- **Conference proceedings**: ICLR, CIKM, ICRCMB (3 models)
- **Preprints**: bioRxiv and arXiv submissions (10 models)

This distribution reflects the rapidly evolving landscape of single-cell foundation models, with significant contributions emerging from both established venues and cutting-edge preprint research.

**Sources:** [scFM/README.md:2-26]()

---