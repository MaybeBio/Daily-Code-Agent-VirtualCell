# Cross-Species Analysis

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb](notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb](notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb](notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb](notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb](notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb](notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb](notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb)

</details>



## Purpose and Scope

This document describes scPRINT-2's capabilities for analyzing single-cell data across different species. Cross-species analysis enables comparative studies between organisms by leveraging shared gene functions and evolutionary conservation. This page covers the `add_organism` method for extending the model to new species, gene vocabulary management, cross-species embedding generation, and alignment techniques using optimal transport.

For information about fine-tuning models on specific species or tasks, see [Fine-tuning Strategies](#6.3). For batch correction techniques that may be used in conjunction with cross-species analysis, see [Fine-tuning and Batch Correction](#5.5).

---

## Overview

scPRINT-2 supports cross-species analysis through several mechanisms:

1. **Dynamic organism addition**: Extend the model to analyze species not included in the original training set
2. **Gene vocabulary expansion**: Automatically handle species-specific gene sets while maintaining compatibility
3. **Protein-based embeddings**: Leverage ESM2/ESM3 protein embeddings for cross-species gene representation
4. **Optimal transport alignment**: Align cell embeddings between species to enable direct comparison
5. **Translation utilities**: Map orthologous genes between species for comparative analysis

The system can handle multiple species simultaneously in a single dataset or analyze them separately and align the results post-hoc.

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb]()

---

## System Architecture for Cross-Species Analysis

```mermaid
graph TB
    subgraph "Input Data"
        SpeciesA["Species A<br/>AnnData"]
        SpeciesB["Species B<br/>AnnData"]
    end
    
    subgraph "Gene Resources"
        ESM["ESM2/ESM3<br/>Protein Embeddings"]
        Ensembl["Ensembl<br/>Gene Locations"]
        Orthologs["Ortholog Mappings"]
    end
    
    subgraph "Model Extension"
        AddOrg["add_organism()<br/>Register new species"]
        GeneVocab["Gene Vocabulary<br/>Expansion"]
        ProtEmb["Species-specific<br/>Protein Embeddings"]
    end
    
    subgraph "Preprocessing"
        Preproc["Preprocessor<br/>Normalize & Filter"]
        Translate["translate()<br/>Map orthologs"]
    end
    
    subgraph "Model Inference"
        scPRINT["scPRINT2 Model<br/>Multi-species support"]
        Embedder["Embedder Task<br/>Generate embeddings"]
    end
    
    subgraph "Alignment"
        OptimalTransport["Optimal Transport<br/>POT library"]
        Alignment["Cross-species<br/>Embedding Alignment"]
    end
    
    subgraph "Evaluation"
        SCIB["scib_metrics<br/>BatchCorrection<br/>BioConservation"]
        Metrics["ASW, kBET<br/>iLISI, cLISI"]
    end
    
    SpeciesA --> Preproc
    SpeciesB --> Preproc
    
    ESM --> AddOrg
    Ensembl --> AddOrg
    Orthologs --> Translate
    
    AddOrg --> GeneVocab
    AddOrg --> ProtEmb
    
    GeneVocab --> scPRINT
    ProtEmb --> scPRINT
    
    Preproc --> Translate
    Translate --> scPRINT
    
    scPRINT --> Embedder
    
    Embedder --> OptimalTransport
    OptimalTransport --> Alignment
    
    Alignment --> SCIB
    SCIB --> Metrics
```

**Cross-Species Analysis Pipeline**: The workflow begins with species-specific data and gene resources. New organisms are registered using `add_organism()`, which expands the gene vocabulary and loads species-specific protein embeddings. After preprocessing and optional ortholog translation, the model generates embeddings for both species. Optimal transport algorithms align these embeddings for comparative analysis, and scib_metrics evaluate the quality of integration.

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](), [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb]()

---

## Adding New Organisms

### The `add_organism` Method

The `add_organism` method extends scPRINT-2 to support species not included in the original training data. This method requires three key inputs: gene embeddings, gene information, and gene locations.

**Method Signature:**
```python
model.add_organism(
    organism_id: str,          # NCBI Taxon ID (e.g., "NCBITaxon:9685")
    emb: pd.DataFrame,         # Protein embeddings from ESM2/ESM3
    genes: pd.DataFrame,       # Gene metadata
    locs: pd.DataFrame         # Gene positional information
)
```

**Required Data Formats:**

| Input | Description | Source |
|-------|-------------|--------|
| `organism_id` | NCBI Taxon ontology ID | Bionty ontologies |
| `emb` | Protein embeddings indexed by gene ID | ESM2/ESM3 models |
| `genes` | Gene metadata (symbol, organism, etc.) | Ensembl annotations |
| `locs` | Chromosomal locations for positional encoding | Parsed from FASTA files |

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:295-308]()

### Example: Adding Cat and Tiger

The following example demonstrates adding two feline species to the model:

```python
# Load pre-computed gene embeddings and locations
cat_emb = pd.read_parquet("gene_embs/catus_emb.parquet")
tiger_emb = pd.read_parquet("gene_embs/tigris_emb.parquet")

cat_locs = pd.read_parquet("gene_locs/felis_catus.parquet")
tiger_locs = pd.read_parquet("gene_locs/panthera_tigris_altaica.parquet")

# Add organisms to model
model.add_organism(
    "NCBITaxon:9685",  # Cat
    emb=cat_emb,
    genes=cat_locs,
    locs=cat_locs
)

model.add_organism(
    "NCBITaxon:74533",  # Tiger
    emb=tiger_emb,
    genes=tiger_locs,
    locs=tiger_locs
)
```

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:295-308]()

### Gene Vocabulary Expansion

When a new organism is added, scPRINT-2 automatically:

1. **Expands the gene vocabulary**: Adds species-specific genes to the model's gene token dictionary
2. **Updates embeddings**: Integrates protein embeddings for the new genes
3. **Updates positional encodings**: Incorporates chromosomal location information
4. **Maintains compatibility**: Preserves existing organism support without retraining

The gene vocabulary expansion ensures that genes unique to the new species can be properly encoded, while shared genes across species benefit from the model's learned representations.

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:266-287]()

---

## Preprocessing for Cross-Species Data

### Single Combined Dataset Approach

When combining multiple species into a single AnnData object, the organism must be specified in the `.obs` metadata:

```python
# Concatenate species data
adata = sc.concat([cat_data, tiger_data])

# Set organism IDs
adata.obs.loc[cat_indices, "organism_ontology_term_id"] = "NCBITaxon:9685"
adata.obs.loc[tiger_indices, "organism_ontology_term_id"] = "NCBITaxon:74533"

# Preprocess with multi-species support
preprocessor = Preprocessor(
    is_symbol=True,
    force_preprocess=True,
    skip_validate=True,
    do_postp=False
)

adata = preprocessor(adata)
```

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:448-467]()

### Ortholog Translation Strategy

For some analyses, it may be beneficial to translate genes from one species to another using ortholog mappings. This allows direct comparison by treating the data "as if" it came from a single species:

```python
from scdataloader.utils import revert_to_raw

# Revert to raw counts
adata = revert_to_raw(adata)
adata.X = scipy.sparse.csr_matrix(adata.X)

# Translate to a common species (e.g., mouse)
adata.obs["organism_ontology_term_id"] = "NCBITaxon:10090"

# Preprocess as single organism
preprocessor = Preprocessor(
    is_symbol=True,
    force_preprocess=True,
    skip_validate=True
)
adata = preprocessor(adata)
```

This approach is useful when:
- Conducting differential expression analysis between species
- Comparing cell type compositions
- Training species-agnostic models

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:448-467](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:127-139]()

---

## Generating Cross-Species Embeddings

### Workflow Diagram

```mermaid
graph LR
    subgraph "Species A"
        DataA["AnnData<br/>Species A"]
        PrepA["Preprocess"]
        EmbedA["Embedder Task"]
        EmbsA["Cell Embeddings<br/>scprint_emb_*"]
    end
    
    subgraph "Species B"
        DataB["AnnData<br/>Species B"]
        PrepB["Preprocess"]
        EmbedB["Embedder Task"]
        EmbsB["Cell Embeddings<br/>scprint_emb_*"]
    end
    
    subgraph "Model"
        Model["scPRINT2<br/>with both organisms"]
    end
    
    subgraph "Alignment"
        Concat["Concatenate<br/>Embeddings"]
        OT["Optimal Transport<br/>ot.emd"]
        Aligned["Aligned Embeddings"]
    end
    
    subgraph "Analysis"
        UMAP["UMAP Visualization"]
        Cluster["Joint Clustering"]
        Compare["Comparative Analysis"]
    end
    
    DataA --> PrepA --> Model
    DataB --> PrepB --> Model
    
    Model --> EmbedA --> EmbsA
    Model --> EmbedB --> EmbsB
    
    EmbsA --> Concat
    EmbsB --> Concat
    
    Concat --> OT --> Aligned
    
    Aligned --> UMAP
    Aligned --> Cluster
    Aligned --> Compare
```

**Cross-Species Embedding Generation and Analysis**: Each species is preprocessed and embedded independently using the same model. The resulting embeddings can be concatenated and aligned using optimal transport before downstream analysis.

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb]()

### Embedding Generation

Generate embeddings for cross-species data using the `Embedder` task:

```python
from scprint2.tasks import Embedder

# Configure embedder
embedder = Embedder(
    batch_size=64,
    max_len=1000,
    num_workers=8,
    doclass=True,  # Enable classification
    pred_embedding=["scprint_emb_256"]  # Specify embedding layers
)

# Generate embeddings
embeddings, pred_df, nadata = embedder(model, adata)
```

The embeddings are stored in `nadata.obsm` with keys like `scprint_emb_256`, `scprint_emb_64`, etc., representing different dimensional representations from various layers of the model.

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:514-541]()

### Classification Across Species

scPRINT-2 can predict cell type ontology terms even for unseen species by leveraging evolutionary conservation:

```python
from scprint2.tasks.cell_emb import compute_classification

# Compute classifications
classifications = compute_classification(
    pred_df,
    cell_type_col="pred_cell_type_ontology_term_id",
    threshold=0.5,
    num_labels=3  # Top 3 predictions
)
```

The model predicts standardized ontology terms (e.g., CL:0000001 for "cell") that are species-agnostic, enabling cross-species comparison of cell types.

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:543-573]()

---

## Optimal Transport Alignment

### Theory and Purpose

Optimal transport (OT) provides a principled mathematical framework for aligning embeddings from different species. OT computes a transport map that minimizes the cost of moving mass from one distribution (species A) to another (species B), effectively creating a correspondence between cells across species.

**Key benefits:**
- Preserves local structure within each species
- Accounts for differences in cell type proportions
- Provides soft assignments rather than hard clusters
- Quantifies similarity via transport cost

### Implementation

scPRINT-2 uses the POT (Python Optimal Transport) library for alignment:

```python
import ot
import numpy as np

# Extract embeddings for both species
emb_species_a = adata[adata.obs.species == "A"].obsm["scprint_emb_256"]
emb_species_b = adata[adata.obs.species == "B"].obsm["scprint_emb_256"]

# Compute pairwise cost matrix (Euclidean distance)
M = ot.dist(emb_species_a, emb_species_b, metric='euclidean')

# Uniform distributions (equal weight to all cells)
a = np.ones(len(emb_species_a)) / len(emb_species_a)
b = np.ones(len(emb_species_b)) / len(emb_species_b)

# Solve optimal transport problem
transport_matrix = ot.emd(a, b, M)

# Transport species A to species B space
emb_a_aligned = transport_matrix.shape[0] * np.dot(transport_matrix, emb_species_b)
```

### Alignment Strategies

The following table summarizes common alignment strategies:

| Strategy | Description | Use Case |
|----------|-------------|----------|
| **Exact EMD** | Exact earth mover's distance | Small datasets (<10k cells) |
| **Sinkhorn** | Entropic regularization for speed | Large datasets (>10k cells) |
| **Unbalanced OT** | Allows mass creation/destruction | Unequal cell type distributions |
| **Gromov-Wasserstein** | Aligns based on internal distances | When feature spaces differ |

Sources: [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:184-254]()

### Alignment Evaluation

After alignment, evaluate the quality using scib_metrics:

```python
from scib_metrics.benchmark import Benchmarker, BioConservation, BatchCorrection

# Combine aligned embeddings
adata_aligned.obsm["X_emb"] = aligned_embeddings

# Initialize benchmarker
bm = Benchmarker(
    adata_aligned,
    batch_key="organism_ontology_term_id",
    label_key="cell_type_ontology_term_id",
    embedding_obsm_keys=["X_emb"],
    bio_conservation_metrics=BioConservation(),
    batch_correction_metrics=BatchCorrection()
)

# Run benchmark
results = bm.prepare().benchmark()
```

**Key metrics:**
- **ASW_batch**: Average silhouette width by batch (lower is better, indicates batch mixing)
- **iLISI**: Integration LISI (higher is better, indicates species mixing)
- **cLISI**: Cell type LISI (lower is better, indicates preserved cell type separation)
- **kBET**: k-nearest neighbor batch effect test (higher is better)

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:585-627]()

---

## Common Workflows

### Workflow 1: Cross-Species Cell Type Identification

```mermaid
graph TD
    Load["Load species data<br/>cat.h5ad, tiger.h5ad"]
    AddOrg["Add organisms to model<br/>add_organism()"]
    Preproc["Preprocess separately<br/>Preprocessor()"]
    Concat["Concatenate datasets<br/>sc.concat()"]
    Embed["Generate embeddings<br/>Embedder task"]
    Classify["Predict cell types<br/>compute_classification()"]
    Compare["Compare cell type<br/>distributions"]
    
    Load --> AddOrg
    AddOrg --> Preproc
    Preproc --> Concat
    Concat --> Embed
    Embed --> Classify
    Classify --> Compare
```

**Purpose**: Identify and compare cell types across species without requiring matched labels.

**Steps:**
1. Register both organisms with the model using `add_organism()`
2. Preprocess each species dataset independently
3. Concatenate into a single AnnData object with organism IDs in `.obs`
4. Generate embeddings using the `Embedder` task
5. Extract top-K predicted cell type ontology terms
6. Compare distributions and find conserved vs. species-specific cell types

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb]()

### Workflow 2: Aligned Cross-Species Analysis

```mermaid
graph TD
    Load["Load species data"]
    Preproc["Preprocess with<br/>organism IDs"]
    Embed1["Embed species A"]
    Embed2["Embed species B"]
    OT["Optimal transport<br/>alignment<br/>ot.emd()"]
    Combined["Create aligned<br/>AnnData"]
    UMAP["Joint UMAP<br/>visualization"]
    Metrics["Evaluate with<br/>scib_metrics"]
    
    Load --> Preproc
    Preproc --> Embed1
    Preproc --> Embed2
    Embed1 --> OT
    Embed2 --> OT
    OT --> Combined
    Combined --> UMAP
    Combined --> Metrics
```

**Purpose**: Enable direct comparison of cells across species by aligning embeddings.

**Steps:**
1. Load and preprocess data for both species
2. Generate embeddings independently
3. Apply optimal transport to align embeddings
4. Create unified visualization (e.g., UMAP)
5. Evaluate alignment quality with scib_metrics
6. Perform comparative analyses (differential expression, cell type mapping)

Sources: [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:184-254](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:585-627]()

### Workflow 3: Ortholog-Based Translation

```mermaid
graph TD
    LoadA["Load species A data"]
    LoadB["Load species B data"]
    Translate["Translate to common<br/>species using orthologs<br/>translate()"]
    Concat["Concatenate"]
    SetOrg["Set common<br/>organism ID"]
    Preproc["Preprocess as<br/>single organism"]
    Embed["Generate embeddings"]
    DE["Differential expression<br/>between original species"]
    
    LoadA --> Translate
    LoadB --> Translate
    Translate --> Concat
    Concat --> SetOrg
    SetOrg --> Preproc
    Preproc --> Embed
    Embed --> DE
```

**Purpose**: Perform differential expression or comparative analysis by treating multiple species as a single organism through ortholog mapping.

**Steps:**
1. Load data for each species
2. Use `translate()` utility to map genes to common species
3. Concatenate datasets
4. Set a single organism ID for all cells
5. Preprocess as a unified dataset
6. Generate embeddings and perform comparative analysis

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:448-467](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:127-139]()

---

## Code References and Implementation

### Key Classes and Functions

| Component | Location | Purpose |
|-----------|----------|---------|
| `add_organism()` | Model method | Register new species with embeddings and locations |
| `translate()` | scdataloader.utils | Map orthologous genes between species |
| `Preprocessor` | scdataloader | Normalize and prepare multi-species data |
| `Embedder` | scprint2.tasks | Generate embeddings for cross-species data |
| `compute_classification()` | scprint2.tasks.cell_emb | Predict cell type ontology terms |
| `ot.emd()` | POT library | Compute optimal transport alignment |
| `Benchmarker` | scib_metrics | Evaluate integration quality |

### Data Format Requirements

**Input AnnData Structure:**
```
AnnData object with n_obs × n_vars
    obs: 
        - 'organism_ontology_term_id': str (required for multi-species)
        - 'cell_type': str (optional, for evaluation)
    var:
        - Gene symbols or Ensembl IDs
    X: 
        - Raw counts or normalized expression
```

**Output AnnData Structure:**
```
AnnData object with n_obs × n_vars
    obs:
        - 'pred_cell_type_ontology_term_id': str
        - 'conv_pred_cell_type_ontology_term_id': str (converted predictions)
        - Classification confidence scores
    obsm:
        - 'scprint_emb_256': float[n_obs, 256]
        - 'scprint_emb_64': float[n_obs, 64]
        - 'scprint_emb_32': float[n_obs, 32]
        - Other embedding layers
    layers:
        - Various predictions and intermediate results
```

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb]()

---

## Performance Considerations

### Computational Requirements

Cross-species analysis with scPRINT-2 has the following resource requirements:

| Operation | Memory | Time | GPU |
|-----------|--------|------|-----|
| Add organism | ~1GB per organism | Seconds | No |
| Preprocessing | ~2× data size | Minutes | No |
| Embedding (10k cells) | ~8GB | Minutes | Recommended |
| Optimal transport (10k×10k) | ~800MB | Minutes | No |
| scib_metrics | ~4× data size | Minutes | No |

### Optimization Strategies

1. **Batch processing**: For large datasets (>100k cells), process in batches
2. **Subset analysis**: Downsample for initial exploration, then run full analysis
3. **Sinkhorn OT**: Use entropic regularization for large-scale alignment (>10k cells per species)
4. **Pre-compute embeddings**: Generate and cache embeddings separately for each species
5. **GPU acceleration**: Use CUDA for embedding generation to achieve 5-10× speedup

### Best Practices

**For optimal results:**
- Ensure gene embeddings are from the same ESM2/ESM3 model version
- Use matched preprocessing parameters across species
- Filter to high-quality cells before alignment
- Validate predictions against known marker genes
- Consider batch effects within each species before cross-species comparison

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](), [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb]()

---

## Limitations and Considerations

### Known Limitations

1. **Evolutionary distance**: Performance decreases with phylogenetic distance between species
2. **Gene coverage**: Requires sufficient ortholog overlap (typically >70% for good results)
3. **Cell type conservation**: Assumes comparable cell types exist across species
4. **Batch effects**: Within-species batch effects can confound cross-species comparison
5. **Protein embeddings**: Requires pre-computed ESM2/ESM3 embeddings for new organisms

### When to Use Cross-Species Analysis

**Appropriate use cases:**
- Comparing mammalian species (e.g., human-mouse)
- Identifying conserved cell types and gene programs
- Transferring annotations from well-studied to less-studied organisms
- Evolutionary studies of cell type emergence

**Avoid when:**
- Species are phylogenetically distant (e.g., vertebrate-invertebrate)
- Gene sets have minimal overlap (<50%)
- Cell types are known to be species-specific
- Technical noise dominates biological signal

### Alternative Approaches

For cases where direct cross-species embedding fails:
- Use ortholog translation and treat as single species (Workflow 3)
- Focus on conserved gene modules rather than individual genes
- Perform separate analyses and compare results at the interpretation level
- Consider specialized tools designed for your specific species pair

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb]()

---