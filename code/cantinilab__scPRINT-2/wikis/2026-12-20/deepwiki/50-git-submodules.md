# Git Submodules

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitmodules](.gitmodules)
- [CONTRIBUTING.md](CONTRIBUTING.md)
- [MANIFEST.in](MANIFEST.in)

</details>



## Purpose and Scope

This document describes the five external repositories integrated into scPRINT-2 as git submodules. These submodules provide comparison baselines, benchmarking tools, and data simulation capabilities for evaluating scPRINT-2's performance against other single-cell foundation models. For information about how scPRINT-2 compares to these models, see [Comparison with Other Models](#11.2). For benchmarking frameworks and metrics, see [Benchmarking and Evaluation](#10).

**Sources:** [.gitmodules:1-16]()

---

## Submodule Overview

scPRINT-2 includes five git submodules located in the `tools/` directory. Each serves a specific purpose in the development and evaluation pipeline:

```mermaid
graph TB
    subgraph "scPRINT-2 Repository"
        Root["scPRINT-2<br/>Main Repository"]
        ToolsDir["tools/<br/>Submodules Directory"]
    end
    
    subgraph "Comparison Models"
        DeepSEM["tools/DeepSEM<br/>jkobject/DeepSEM"]
        scGPT["tools/scGPT<br/>jkobject/scGPT"]
        Geneformer["tools/Geneformer<br/>ctheodoris/Geneformer"]
        scFoundation["tools/scFoundation<br/>biomap-research/scFoundation"]
    end
    
    subgraph "Simulation & Benchmarking"
        SERGIO["tools/SERGIO<br/>jkobject/SERGIO<br/>Gene expression simulation"]
    end
    
    Root --> ToolsDir
    ToolsDir --> DeepSEM
    ToolsDir --> scGPT
    ToolsDir --> Geneformer
    ToolsDir --> scFoundation
    ToolsDir --> SERGIO
    
    DeepSEM -.baseline comparison.-> Root
    scGPT -.baseline comparison.-> Root
    Geneformer -.baseline comparison.-> Root
    scFoundation -.baseline comparison.-> Root
    SERGIO -.synthetic data generation.-> Root
```

**Diagram: Git Submodule Structure and Integration**

**Sources:** [.gitmodules:1-16]()

---

## Submodule Directory

The following table summarizes all submodules defined in the repository:

| Submodule Path | Repository URL | Purpose |
|----------------|---------------|---------|
| `tools/DeepSEM` | https://github.com/jkobject/DeepSEM | Comparison baseline for single-cell embeddings |
| `tools/SERGIO` | https://github.com/jkobject/SERGIO | Synthetic gene expression simulation with ground-truth GRNs |
| `tools/scFoundation` | https://github.com/biomap-research/scFoundation | Comparison with biomap-research foundation model |
| `tools/scGPT` | https://github.com/jkobject/scGPT | Comparison with scGPT transformer model |
| `tools/Geneformer` | https://huggingface.co/ctheodoris/Geneformer/ | Comparison with Geneformer rank-value encoding model |

**Sources:** [.gitmodules:1-16]()

---

## Detailed Submodule Descriptions

### tools/DeepSEM

**Repository:** https://github.com/jkobject/DeepSEM  
**Path:** [tools/DeepSEM]()  
**Maintainer:** jkobject (same maintainer as scPRINT-2)

DeepSEM provides a baseline single-cell embedding model for comparison. It is used in benchmarking studies to evaluate scPRINT-2's embedding quality against alternative approaches.

**Integration Points:**
- Embedding quality comparisons
- Benchmark experiments for cell representation learning
- Cross-model evaluation in embedding space

### tools/SERGIO

**Repository:** https://github.com/jkobject/SERGIO  
**Path:** [tools/SERGIO]()  
**Maintainer:** jkobject (forked version)

SERGIO (Single-cEll RegulatorY Gene interaction simulatOr) generates synthetic single-cell gene expression data with known ground-truth gene regulatory networks. This is critical for validating GRN inference methods where ground truth is available.

**Integration Points:**
- Synthetic data generation for GRN benchmarking
- Ground-truth network evaluation (see [Gene Network Benchmarks](#10.1))
- Testing GNInfer task performance with known regulatory relationships

### tools/scFoundation

**Repository:** https://github.com/biomap-research/scFoundation  
**Path:** [tools/scFoundation]()  
**Maintainer:** biomap-research

scFoundation is a foundation model for single-cell analysis developed by BioMap Research. It provides an alternative transformer-based architecture for comparison studies.

**Integration Points:**
- Performance benchmarking against alternative foundation models
- Architecture comparison studies
- Cross-model validation of biological predictions

### tools/scGPT

**Repository:** https://github.com/jkobject/scGPT  
**Path:** [tools/scGPT]()  
**Maintainer:** jkobject (forked version)

scGPT is a prominent single-cell transformer model that preceded scPRINT-2. It uses a generative pre-training approach and serves as a primary baseline for comparison.

**Integration Points:**
- Denoising performance comparisons
- Cell type annotation accuracy benchmarks
- Embedding space quality evaluation
- Gene regulatory network inference comparisons

### tools/Geneformer

**Repository:** https://huggingface.co/ctheodoris/Geneformer/  
**Path:** [tools/Geneformer]()  
**Maintainer:** ctheodoris (HuggingFace hosted)

Geneformer uses a rank-value encoding approach for gene expression, treating cells as sentences and genes as tokens ordered by expression rank. It represents a different architectural paradigm from scPRINT-2's continuous expression encoding.

**Integration Points:**
- Comparison of continuous vs. rank-based expression encoding
- Transfer learning capability comparisons
- Cell state prediction benchmarks

**Sources:** [.gitmodules:1-16]()

---

## Working with Submodules

### Initializing Submodules

When cloning the scPRINT-2 repository, submodules are not automatically initialized. To fetch all submodules:

```bash
# Clone with submodules
git clone --recurse-submodules https://github.com/cantinilab/scPRINT-2.git

# Or initialize after cloning
cd scPRINT-2
git submodule init
git submodule update
```

### Updating Submodules

To update all submodules to their latest commits:

```bash
git submodule update --remote --merge
```

### Development Workflow

When contributing to scPRINT-2, submodules typically do not need modification. They serve as reference implementations and comparison baselines. For contribution guidelines, see [Contributing Guidelines](#8.1).

**Sources:** [CONTRIBUTING.md:31-38]()

---

## Integration in CI/CD Pipeline

```mermaid
graph LR
    subgraph "CI Workflow"
        Checkout["Checkout Code<br/>actions/checkout"]
        SubmoduleInit["Initialize Submodules<br/>git submodule update"]
    end
    
    subgraph "Testing Phase"
        UnitTests["Unit Tests<br/>pytest"]
        BenchmarkTests["Benchmark Tests<br/>Comparison vs submodules"]
    end
    
    subgraph "Submodule Usage"
        DeepSEMTest["DeepSEM Baseline<br/>Embedding comparison"]
        scGPTTest["scGPT Baseline<br/>Denoising comparison"]
        SERGIOTest["SERGIO Data<br/>GRN ground truth"]
        GeneformerTest["Geneformer Baseline<br/>Architecture comparison"]
        scFoundationTest["scFoundation Baseline<br/>Performance comparison"]
    end
    
    Checkout --> SubmoduleInit
    SubmoduleInit --> UnitTests
    SubmoduleInit --> BenchmarkTests
    
    BenchmarkTests --> DeepSEMTest
    BenchmarkTests --> scGPTTest
    BenchmarkTests --> SERGIOTest
    BenchmarkTests --> GeneformerTest
    BenchmarkTests --> scFoundationTest
```

**Diagram: Submodule Integration in Testing Pipeline**

The CI/CD pipeline initializes submodules when needed for benchmark comparisons. These are typically invoked during comprehensive testing phases rather than standard unit tests to avoid overhead. For details on the CI/CD system, see [CI/CD Pipeline](#8.2).

**Sources:** [.gitmodules:1-16]()

---

## Submodule Usage in Benchmarking

The submodules are primarily used in comparative studies to validate scPRINT-2's performance:

| Task | scPRINT-2 Component | Comparison Submodules |
|------|---------------------|----------------------|
| Cell Embedding | Embedder Task | DeepSEM, scGPT, Geneformer, scFoundation |
| Expression Denoising | Denoiser Task | scGPT, scFoundation |
| GRN Inference | GNInfer Task | scGPT, SERGIO (ground truth) |
| Cell Classification | Classification Heads | Geneformer, scGPT |
| Cross-species Transfer | add_organism | Geneformer, scFoundation |

**Sources:** [.gitmodules:1-16]()

---

## Repository Management

### Submodule Commit Tracking

Each submodule is pinned to a specific commit in the parent repository. This ensures reproducibility across different installations. The `.gitmodules` file defines the submodule paths and URLs, while the git index tracks the specific commit SHA for each submodule.

### Maintenance Responsibilities

**jkobject-maintained submodules** (DeepSEM, SERGIO, scGPT):
- These are forks maintained by the same developer as scPRINT-2
- May include custom modifications for integration
- Updated periodically to track upstream changes

**External submodules** (scFoundation, Geneformer):
- Track upstream repositories maintained by other research groups
- Updated less frequently to maintain benchmark stability
- Used primarily as reference implementations

**Sources:** [.gitmodules:1-16](), [CONTRIBUTING.md:31-38]()

---

## Disk Space Considerations

The submodules contain large model checkpoints and datasets. When working in resource-constrained environments (e.g., CI runners), the initialization step may be selectively skipped:

```bash
# Initialize only specific submodules
git submodule update --init tools/SERGIO
git submodule update --init tools/scGPT
```

For local development focused on scPRINT-2 itself, submodules are typically not required unless running comparative benchmarks. For information on development setup without submodules, see [Contributing Guidelines](#8.1).

**Sources:** [.gitmodules:1-16]()

---

## Related Documentation

- For benchmark metrics and evaluation frameworks, see [Benchmarking and Evaluation](#10)
- For direct performance comparisons, see [Comparison with Other Models](#11.2)
- For GRN validation using SERGIO-generated data, see [Gene Network Benchmarks](#10.1)
- For development workflow, see [Contributing Guidelines](#8.1)

**Sources:** [.gitmodules:1-16]()

---