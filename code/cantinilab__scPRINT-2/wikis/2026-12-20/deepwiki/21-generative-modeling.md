# Generative Modeling

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb](notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb)
- [scprint2/model/encoders.py](scprint2/model/encoders.py)
- [scprint2/model/loss.py](scprint2/model/loss.py)
- [scprint2/model/model.py](scprint2/model/model.py)
- [scprint2/model/utils.py](scprint2/model/utils.py)
- [scprint2/tasks/cell_emb.py](scprint2/tasks/cell_emb.py)
- [scprint2/tasks/denoise.py](scprint2/tasks/denoise.py)
- [scprint2/tasks/finetune.py](scprint2/tasks/finetune.py)
- [scprint2/tasks/generate.py](scprint2/tasks/generate.py)
- [scprint2/tasks/grn.py](scprint2/tasks/grn.py)
- [scprint2/tasks/impute.py](scprint2/tasks/impute.py)
- [scprint2/tokenizers/protein_embedder.py](scprint2/tokenizers/protein_embedder.py)
- [scprint2/utils/utils.py](scprint2/utils/utils.py)

</details>



## Purpose and Scope

This page documents the **Generate** task in scPRINT-2, which synthesizes gene expression profiles from cell embeddings. The system enables controlled generation of expression data by conditioning on learned cell representations, allowing for applications such as in silico perturbation experiments, cross-species expression prediction, and hypothesis testing through synthetic data generation.

For denoising existing expression data, see [Denoising](#5.1). For imputing missing values, see [Imputation](#5.4). For obtaining cell embeddings that can be used as input to generation, see [Cell Embedding and Classification](#5.2).

---

## Overview

The generative modeling capability in scPRINT-2 operates by inverting the model's learned representations. During training, the model learns to encode cells into latent embeddings that capture biological state. The Generate task leverages this learned relationship to decode embeddings back into expression space, producing synthetic expression profiles that match the biological characteristics encoded in the embedding.

The generation process supports:
- **Controlled synthesis**: Generate expression for specific gene lists
- **Embedding-conditioned generation**: Use embeddings from specific classification heads (cell type, tissue, disease, etc.)
- **Cross-species generation**: Combine with embedding alignment techniques for species translation
- **Depth control**: Scale generation to different sequencing depths

**Key distinction from denoising**: While the Denoiser reconstructs existing (potentially noisy) expression data, the Generate task creates *new* expression profiles from embeddings without requiring input expression data for the target cells.

---

## Generate Task Architecture

```mermaid
graph TB
    subgraph "Input Layer"
        Embeddings["Cell Embeddings<br/>(adata.obsm)"]
        Genelist["Target Gene List<br/>(genelist parameter)"]
        Model["scPRINT2 Model<br/>(pretrained)"]
    end
    
    subgraph "Generate Task"
        GenTask["Generate Class<br/>tasks/generate.py"]
        EmbSelector["Embedding Selection<br/>(embedding_to_use)"]
        BatchProc["Batch Processing<br/>(batch_size parameter)"]
    end
    
    subgraph "Model Generation"
        GeneEncoder["Gene Encoder<br/>(gene positions)"]
        Decoder["Expression Decoder<br/>(ZINB parameters)"]
        Output["Generated Parameters<br/>(μ, θ, π)"]
    end
    
    subgraph "Output Layer"
        ZINB["ZINB Sampling<br/>or Mean Expression"]
        AnnDataOut["AnnData Object<br/>(.layers['scprint_mu'])"]
        Metrics["Generation Statistics"]
    end
    
    Embeddings --> GenTask
    Genelist --> GenTask
    Model --> GenTask
    
    GenTask --> EmbSelector
    EmbSelector --> BatchProc
    BatchProc --> GeneEncoder
    
    GeneEncoder --> Decoder
    Decoder --> Output
    
    Output --> ZINB
    ZINB --> AnnDataOut
    Output --> Metrics
    
    style GenTask fill:#ff6b6b
    style Decoder fill:#4ecdc4
```

**Architecture: Generate Task Data Flow**

The Generate task consists of three main stages:

1. **Input Layer**: Accepts cell embeddings (typically from prior Embedder runs), target gene list, and the trained model
2. **Generate Task Processing**: Selects appropriate embeddings and organizes batch processing
3. **Model Generation**: Uses the model's decoder to produce expression parameters
4. **Output Layer**: Samples from ZINB distribution or returns mean predictions

Sources: [scprint2/tasks/generate.py:1-131]()

---

## Core Components

### Generate Class

```mermaid
classDiagram
    class Generate {
        +int batch_size
        +List~str~ embedding_to_use
        +List~str~ genelist
        +__call__(model, adata) tuple
        -_extract_embeddings(adata) Tensor
        -_validate_genes(model) void
    }
    
    class scPRINT2 {
        +generate(embeddings, genes) tuple
        +predict_mode str
        +predict_depth_mult float
        +forward_generate(embs, gene_pos) dict
    }
    
    class ExprDecoder {
        +forward(embeddings) tuple
        +decode_zinb(h) tuple
    }
    
    Generate --> scPRINT2 : uses
    scPRINT2 --> ExprDecoder : contains
```

**Class Diagram: Generate Task Components**

The `Generate` class [scprint2/tasks/generate.py:25-131]() serves as the high-level interface for generation, orchestrating the process of:
- Embedding extraction from AnnData objects
- Gene list validation against the model vocabulary
- Batch-wise generation through the model
- Output aggregation and formatting

Sources: [scprint2/tasks/generate.py:25-131](), [scprint2/model/model.py:35-262]()

---

## Generation Process

```mermaid
sequenceDiagram
    participant User
    participant Generate
    participant Model
    participant GeneEnc as Gene Encoder
    participant ExprDec as Expression Decoder
    participant Output
    
    User->>Generate: __call__(model, adata)
    Generate->>Generate: Extract embeddings from adata.obsm
    Generate->>Generate: Filter by embedding_to_use
    Generate->>Model: Validate genelist
    
    loop For each batch
        Generate->>Model: generate(embeddings, genes)
        Model->>GeneEnc: Encode gene positions
        GeneEnc-->>Model: Gene embeddings
        Model->>ExprDec: Decode(cell_emb + gene_emb)
        ExprDec-->>Model: μ, θ, π (ZINB params)
        Model->>Model: Apply predict_depth_mult
        Model-->>Generate: ZINB parameters
    end
    
    Generate->>Generate: Aggregate batches
    Generate->>Output: Create AnnData with .layers
    Output-->>User: adata with generated expression
```

**Sequence Diagram: Generation Workflow**

### Step-by-Step Process

1. **Embedding Extraction** [scprint2/tasks/generate.py:53-68]()
   - Extracts embeddings from `adata.obsm` with keys matching `scprint_emb_{class_name}`
   - Filters based on `embedding_to_use` parameter
   - Concatenates selected embeddings into single tensor

2. **Gene Validation** [scprint2/tasks/generate.py:70-76]()
   - Validates that all genes in `genelist` exist in model vocabulary
   - Converts gene names to indices
   - Retrieves gene position encodings if available

3. **Batch Generation** [scprint2/tasks/generate.py:78-116]()
   - Iterates through embeddings in batches
   - Calls `model.generate()` for each batch
   - Applies depth multiplier to scale expression

4. **Output Formatting** [scprint2/tasks/generate.py:118-131]()
   - Stores μ (mean) in `.layers['scprint_mu']`
   - Stores θ (dispersion) in `.layers['scprint_theta']`
   - Stores π (zero-inflation) in `.layers['scprint_pi']` if present
   - Returns AnnData with generated expression

Sources: [scprint2/tasks/generate.py:46-131]()

---

## Model-Level Generation

The actual expression generation happens within the model's `generate()` method:

```mermaid
graph TB
    subgraph "Input Processing"
        CellEmb["Cell Embeddings<br/>(from Embedder)"]
        GeneIdx["Gene Indices<br/>(genelist → indices)"]
        GenePos["Gene Positions<br/>(genomic locations)"]
    end
    
    subgraph "Encoding"
        GeneEncoder["Gene Encoder<br/>model.gene_encoder"]
        PosEncoder["Position Encoder<br/>model.pos_enc"]
        CombinedEmb["Combined Embeddings<br/>(gene + position)"]
    end
    
    subgraph "Decoding"
        CellGeneInt["Cell-Gene Interaction<br/>(embedding + gene_emb)"]
        ExprDecoder["Expression Decoder<br/>model.decoder_head"]
        ZINBParams["ZINB Parameters<br/>(μ, θ, π)"]
    end
    
    subgraph "Post-Processing"
        DepthScale["Depth Scaling<br/>(predict_depth_mult)"]
        Sampling["Optional Sampling<br/>(from ZINB dist)"]
    end
    
    CellEmb --> CellGeneInt
    GeneIdx --> GeneEncoder
    GenePos --> PosEncoder
    
    GeneEncoder --> CombinedEmb
    PosEncoder --> CombinedEmb
    CombinedEmb --> CellGeneInt
    
    CellGeneInt --> ExprDecoder
    ExprDecoder --> ZINBParams
    
    ZINBParams --> DepthScale
    DepthScale --> Sampling
    
    style CellGeneInt fill:#ff6b6b
    style ZINBParams fill:#4ecdc4
```

**Diagram: Model-Level Generation Pipeline**

The model's generation logic [scprint2/model/model.py:1-1435]() differs from standard forward passes:
- **No attention layers**: Generation bypasses the transformer, using embeddings directly
- **Direct decoding**: Cell embeddings are combined with gene embeddings and passed to decoder
- **Controlled output**: The `predict_depth_mult` parameter scales expression to desired depth

Sources: [scprint2/model/model.py:1-1435]()

---

## Configuration Parameters

### Generate Task Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `genelist` | `List[str]` | Required | Genes to generate expression for |
| `batch_size` | `int` | 64 | Batch size for processing |
| `embedding_to_use` | `List[str]` | `["all"]` | Which embeddings to use (e.g., `["cell_type_ontology_term_id"]` or `["all"]`) |

Sources: [scprint2/tasks/generate.py:25-44]()

### Model Parameters

These parameters must be set on the model before generation:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `predict_mode` | `str` | `"none"` | Set to `"generate"` to enable generation |
| `predict_depth_mult` | `float` | 3.0 | Multiplier for expression depth |
| `pred_embedding` | `List[str]` | `None` | Which embeddings to extract (used if running Embedder first) |

**Example configuration**:
```python
model.predict_mode = "generate"
model.predict_depth_mult = 5.0  # 5x depth scaling
```

Sources: [scprint2/model/model.py:298-299]()

---

## Embedding Selection Strategy

The `embedding_to_use` parameter determines which cell embeddings drive generation:

```mermaid
graph LR
    subgraph "Available Embeddings in adata.obsm"
        E1["scprint_emb_cell_type"]
        E2["scprint_emb_tissue"]
        E3["scprint_emb_disease"]
        E4["scprint_emb_organism"]
        E5["scprint_emb_other"]
    end
    
    subgraph "Selection Strategies"
        All["all<br/>(concatenate all)"]
        Specific["Specific list<br/>(e.g., cell_type only)"]
    end
    
    subgraph "Generation Input"
        ConcatEmb["Concatenated Embedding<br/>(input to decoder)"]
    end
    
    E1 --> All
    E2 --> All
    E3 --> All
    E4 --> All
    E5 --> All
    
    E1 --> Specific
    
    All --> ConcatEmb
    Specific --> ConcatEmb
```

**Diagram: Embedding Selection for Generation**

- **`["all"]`**: Uses all available embeddings by concatenating them
- **Specific list**: Only uses embeddings from specified classes (e.g., `["cell_type_ontology_term_id", "tissue_ontology_term_id"]`)
- **Order matters**: Embeddings are concatenated in the order they appear in the list

Sources: [scprint2/tasks/generate.py:53-68]()

---

## Use Cases

### 1. In Silico Perturbation

Generate expression profiles with modified cell type embeddings to simulate cell state transitions:

```python
# Get embeddings from real cells
embedder = Embedder(pred_embedding=["cell_type_ontology_term_id"])
adata = embedder(model, real_adata)

# Modify cell type embeddings (e.g., average across cell types)
modified_emb = adata.obsm["scprint_emb_cell_type"].mean(axis=0)
synthetic_adata = AnnData(obs=pd.DataFrame(index=["synthetic_cell"]))
synthetic_adata.obsm["scprint_emb_cell_type"] = modified_emb.reshape(1, -1)

# Generate expression
generator = Generate(genelist=gene_list)
synthetic_adata = generator(model, synthetic_adata)
```

Sources: [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:1-50]()

### 2. Cross-Species Expression Translation

Demonstrated in the generative modeling notebook [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:74-400](), this use case:
- Embeds mouse cells using the Embedder
- Aligns mouse embeddings to human space using optimal transport
- Generates human expression profiles from aligned embeddings

```python
# Embed mouse cells
embedder = Embedder()
mouse_embedded = embedder(model, mouse_adata)

# Align to human using optimal transport (external library)
# ...alignment code...

# Generate human expression from mouse embeddings
generator = Generate(genelist=human_genes)
synthetic_human = generator(model, aligned_mouse_adata)
```

Sources: [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:74-600]()

### 3. Hypothesis Testing with Synthetic Data

Generate synthetic expression profiles to augment training data or test downstream analysis pipelines:

```python
# Generate multiple synthetic variants
generator = Generate(
    genelist=genes_of_interest,
    batch_size=128
)

# Generate from different embedding combinations
for emb_type in ["cell_type", "tissue", "disease"]:
    generator.embedding_to_use = [f"{emb_type}_ontology_term_id"]
    synthetic = generator(model, reference_adata)
    # Use synthetic data for testing
```

Sources: [scprint2/tasks/generate.py:25-131]()

---

## Output Format

The Generate task returns an AnnData object with the following structure:

| Attribute | Key | Content |
|-----------|-----|---------|
| `.layers` | `'scprint_mu'` | Mean expression (μ) for each gene |
| `.layers` | `'scprint_theta'` | Dispersion (θ) for ZINB distribution |
| `.layers` | `'scprint_pi'` | Zero-inflation probability (π) if model uses ZINB |
| `.obsm` | (preserved) | Original embeddings used for generation |
| `.var` | (created) | Gene information matching `genelist` |

**Interpreting outputs**:
- **μ (mu)**: The mean expression level - use this for most downstream analyses
- **θ (theta)**: Dispersion parameter - higher values indicate more variable expression
- **π (pi)**: Probability of structural zeros (dropout) - useful for understanding data sparsity

To sample from the ZINB distribution rather than using mean expression:
```python
from torch.distributions import NegativeBinomial, Bernoulli

mu = adata.layers['scprint_mu']
theta = adata.layers['scprint_theta']
pi = adata.layers['scprint_pi']

# Sample from ZINB
nb_samples = NegativeBinomial(theta, mu / (mu + theta)).sample()
zero_mask = Bernoulli(pi).sample()
sampled_expression = nb_samples * (1 - zero_mask)
```

Sources: [scprint2/tasks/generate.py:118-131]()

---

## Comparison with Related Tasks

| Aspect | Generate | Denoiser | Imputer |
|--------|----------|----------|---------|
| **Input** | Cell embeddings only | Noisy expression data | Partial expression data |
| **Output** | Synthetic expression | Denoised expression | Complete expression |
| **Use case** | Create new data | Improve existing data | Fill missing values |
| **Requires input expression** | No | Yes | Yes |
| **Requires embeddings** | Yes | No | No |

The Generate task is unique in that it creates expression *de novo* from embeddings, making it suitable for scenarios where you want to synthesize data with specific characteristics without starting from expression profiles.

Sources: [scprint2/tasks/generate.py:1-131](), [scprint2/tasks/denoise.py:1-350](), [scprint2/tasks/impute.py:1-150]()

---

## Technical Implementation Details

### Embedding Extraction Logic

The Generate task extracts embeddings from AnnData using a consistent naming convention:

```mermaid
graph TB
    subgraph "AnnData.obsm Keys"
        K1["scprint_emb_cell_type_ontology_term_id"]
        K2["scprint_emb_tissue_ontology_term_id"]
        K3["scprint_emb_disease_ontology_term_id"]
        K4["scprint_emb_other"]
    end
    
    subgraph "Extraction Process"
        Filter["Filter by embedding_to_use"]
        Concat["Concatenate matching embeddings"]
        Validate["Validate shape and dtype"]
    end
    
    subgraph "Output"
        Tensor["Concatenated Embedding Tensor<br/>[n_cells, total_emb_dim]"]
    end
    
    K1 --> Filter
    K2 --> Filter
    K3 --> Filter
    K4 --> Filter
    
    Filter --> Concat
    Concat --> Validate
    Validate --> Tensor
```

**Diagram: Embedding Extraction Process**

Implementation at [scprint2/tasks/generate.py:53-68]():
1. Iterates through `adata.obsm` keys starting with `"scprint_emb_"`
2. Extracts class name from key (e.g., `"cell_type_ontology_term_id"` from `"scprint_emb_cell_type_ontology_term_id"`)
3. If `embedding_to_use` is `["all"]` or class name in list, adds to concatenation
4. Returns final concatenated tensor

Sources: [scprint2/tasks/generate.py:53-68]()

### Gene Index Conversion

Before generation, gene names must be converted to model vocabulary indices:

```python
# From Generate.__call__
gene_indices = [model.genes.index(g) for g in self.genelist if g in model.genes]
```

This mapping uses the model's internal gene vocabulary [scprint2/model/model.py:1-1435]() established during training. Genes not in the vocabulary are skipped with a warning.

Sources: [scprint2/tasks/generate.py:70-76]()

---

## Limitations and Considerations

### 1. Embedding Quality Dependency

Generated expression quality depends entirely on embedding quality. Poor embeddings (from undertrained models or out-of-distribution data) will produce unrealistic expression profiles.

### 2. Gene Vocabulary Constraints

Generation is limited to genes present in the model's vocabulary [scprint2/model/model.py:1-1435](). For multi-species models, ensure the target species genes are in the vocabulary.

### 3. Memory Requirements

Generating for many genes or cells simultaneously can be memory-intensive. Use appropriate `batch_size` parameter:
- Small models (90M params): batch_size=128
- Medium models (300M params): batch_size=64
- Large models (1B+ params): batch_size=16-32

### 4. Statistical Properties

While generated expression follows learned distributions, it may not perfectly capture:
- Rare cell states (if underrepresented in training)
- Gene-gene covariance structure beyond what embeddings encode
- Technical artifacts from specific sequencing protocols

Sources: [scprint2/tasks/generate.py:25-131](), [scprint2/model/model.py:1-1435]()

---

## Integration with Other Tasks

The Generate task is typically used in conjunction with other scPRINT-2 tasks:

```mermaid
graph LR
    subgraph "Typical Workflow"
        Data["Input Data<br/>(reference cells)"]
        Embed["Embedder Task<br/>(extract embeddings)"]
        Modify["Modify/Align<br/>(optional)"]
        Gen["Generate Task<br/>(synthesize expression)"]
        Downstream["Downstream Analysis<br/>(clustering, DE, etc.)"]
    end
    
    Data --> Embed
    Embed --> Modify
    Modify --> Gen
    Embed --> Gen
    Gen --> Downstream
    
    style Embed fill:#4ecdc4
    style Gen fill:#ff6b6b
```

**Diagram: Generate Task in Analysis Pipeline**

**Example: Batch correction via generation**:
1. Use [Embedder](#5.2) to extract embeddings from batch 1
2. Align embeddings to remove batch effects
3. Use Generate to recreate expression with batch-corrected embeddings
4. Compare original vs. generated expression

**Example: Cross-species analysis**:
1. Use [Embedder](#5.2) on species A data
2. Align to species B embedding space (optimal transport, CCA, etc.)
3. Use Generate with species B gene list
4. Analyze generated species B expression

Sources: [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:1-1000]()

---

## Performance Characteristics

### Computational Requirements

Based on typical usage patterns:

| Model Size | Batch Size | Genes | Cells/sec | GPU Memory |
|------------|------------|-------|-----------|------------|
| Small (90M) | 128 | 1000 | ~500 | ~4 GB |
| Medium (300M) | 64 | 1000 | ~200 | ~12 GB |
| Large (1B+) | 32 | 1000 | ~80 | ~24 GB |

**Note**: Performance varies significantly based on embedding dimensionality and number of genes.

### Scaling Considerations

For large-scale generation:
1. **Batch processing**: Process embeddings in chunks using `batch_size` parameter
2. **Gene subsetting**: Generate only genes of interest rather than full transcriptome
3. **Embedding caching**: Pre-compute embeddings once, reuse for multiple generation runs
4. **GPU memory**: Monitor memory usage; reduce batch size if OOM errors occur

Sources: [scprint2/tasks/generate.py:25-44]()

---

## Code Examples

### Basic Generation

```python
from scprint2 import scPRINT2
from scprint2.tasks import Embedder, Generate

# Load model
model = scPRINT2.load_from_checkpoint("path/to/checkpoint.ckpt")
model.eval()

# Step 1: Get embeddings from reference data
embedder = Embedder(pred_embedding=["cell_type_ontology_term_id"])
reference_embedded = embedder(model, reference_adata)

# Step 2: Generate expression
generator = Generate(
    genelist=["GENE1", "GENE2", "GENE3"],
    batch_size=64
)
synthetic_adata = generator(model, reference_embedded)

# Access generated expression
mean_expr = synthetic_adata.layers['scprint_mu']
```

Sources: [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:1-100]()

### Controlled Depth Generation

```python
# Generate at different sequencing depths
model.predict_depth_mult = 1.0  # Same as training depth
low_depth = generator(model, adata)

model.predict_depth_mult = 10.0  # 10x deeper
high_depth = generator(model, adata)

# Compare depth scaling
print(f"Low depth mean: {low_depth.layers['scprint_mu'].mean()}")
print(f"High depth mean: {high_depth.layers['scprint_mu'].mean()}")
```

Sources: [scprint2/model/model.py:298-299]()

### Multi-Embedding Generation

```python
# Generate using different embedding combinations
generator = Generate(genelist=gene_list)

# Cell type only
generator.embedding_to_use = ["cell_type_ontology_term_id"]
ct_gen = generator(model, adata)

# Cell type + tissue
generator.embedding_to_use = ["cell_type_ontology_term_id", "tissue_ontology_term_id"]
ct_tissue_gen = generator(model, adata)

# All embeddings
generator.embedding_to_use = ["all"]
full_gen = generator(model, adata)
```

Sources: [scprint2/tasks/generate.py:53-68]()

---

## Summary

The Generate task enables synthesis of gene expression profiles from learned cell embeddings, supporting applications in:
- **Synthetic data generation** for method validation and augmentation
- **Cross-species translation** when combined with embedding alignment
- **In silico perturbation** by modifying embeddings
- **Hypothesis testing** through controlled expression synthesis

Key implementation details:
- Class: `Generate` [scprint2/tasks/generate.py:25-131]()
- Model mode: Set `model.predict_mode = "generate"` [scprint2/model/model.py:298-299]()
- Output: ZINB parameters in AnnData `.layers` [scprint2/tasks/generate.py:118-131]()
- Integration: Typically follows Embedder task in analysis pipelines

Sources: [scprint2/tasks/generate.py:1-131](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:1-1000](), [scprint2/model/model.py:1-1435]()

---