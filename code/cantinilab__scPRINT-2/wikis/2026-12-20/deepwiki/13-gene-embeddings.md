# Gene Embeddings

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [notebooks/genelocs.ipynb](notebooks/genelocs.ipynb)
- [notebooks/generate_gene_embeddings.ipynb](notebooks/generate_gene_embeddings.ipynb)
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

This document explains the gene embedding system in scPRINT-2, which provides fixed-dimensional vector representations of genes based on their protein sequences. Gene embeddings serve as the foundation for the model's gene encoder, enabling it to capture biological similarities between genes and generalize across species. This page covers the generation, storage, loading, and integration of gene embeddings into the scPRINT-2 architecture.

For information about how gene embeddings are encoded within the model architecture, see [Encoders](#3.2). For gene location information, see [Gene Locations](#4.4).

## Overview

Gene embeddings in scPRINT-2 are derived from protein language models (ESM2 or ESM3) that encode amino acid sequences into fixed-dimensional vectors. These embeddings capture functional and structural properties of proteins, allowing the model to:

- Transfer knowledge across genes with similar functions
- Support multi-species analysis through shared protein space
- Provide better initialization than random embeddings
- Enable zero-shot prediction for genes not seen during training

The system supports two embedding models with different dimensions:
- **ESM2**: 1280-dimensional embeddings (from `esm2_t33_650M_UR50D`)
- **ESM3**: 1152-dimensional embeddings

Sources: [notebooks/generate_gene_embeddings.ipynb:7-12](), [scprint2/model/model.py:368-395]()

## Generation Pipeline

### Workflow from FASTA to Embeddings

```mermaid
graph TB
    subgraph "Data Sources"
        Ensembl["Ensembl Database<br/>FASTA files per organism"]
        GeneList["Gene Vocabulary<br/>from load_genes()"]
    end
    
    subgraph "Preprocessing"
        LoadGenes["load_genes(organism)<br/>Returns DataFrame with:<br/>- ensembl_gene_id<br/>- symbol<br/>- organism"]
        FetchFASTA["Fetch FASTA sequences<br/>gunzip if needed<br/>Filter by gene list"]
        DropDuplicates["Drop duplicates<br/>Remove weird sequences<br/>Create subset.fa"]
    end
    
    subgraph "Embedding Generation"
        ESMModel["ESM2/ESM3 Model<br/>esm-extract command<br/>--include mean"]
        ExtractMean["Extract mean_representations[33]<br/>1280-dim or 1152-dim vectors"]
    end
    
    subgraph "Output"
        ParquetFile["Parquet File<br/>Index: gene IDs<br/>Columns: embedding dims<br/>e.g. homo_emb.parquet"]
    end
    
    Ensembl --> FetchFASTA
    GeneList --> LoadGenes
    LoadGenes --> FetchFASTA
    FetchFASTA --> DropDuplicates
    DropDuplicates --> ESMModel
    ESMModel --> ExtractMean
    ExtractMean --> ParquetFile
```

Sources: [notebooks/generate_gene_embeddings.ipynb:40-48,336-394](), [scprint2/tokenizers/protein_embedder.py:1-83]()

### Generation Code Structure

The embedding generation is orchestrated by the `protein_embeddings_generator` function, which handles:

1. **FASTA File Processing**: Downloads and extracts protein sequences from Ensembl
2. **Duplicate Handling**: Identifies genes with multiple isoforms (reports count)
3. **Sequence Validation**: Drops sequences with unusual characters
4. **ESM Model Execution**: Runs the ESM model via command-line interface
5. **Result Aggregation**: Collects embeddings from individual `.pt` files

```mermaid
graph LR
    PEG["protein_embeddings_generator()"]
    ESM2Class["ESM2 class"]
    RunCommand["run_command()<br/>shell execution"]
    ReadResults["read_results()<br/>load .pt files"]
    
    PEG --> ESM2Class
    ESM2Class --> RunCommand
    RunCommand --> ReadResults
    ReadResults --> PEG
```

Sources: [notebooks/generate_gene_embeddings.ipynb:386-394,403-411](), [scprint2/tokenizers/protein_embedder.py:13-82]()

### Example Usage

The notebook demonstrates generation for human genes:

| Step | Code Reference | Output |
|------|----------------|--------|
| Load gene list | `load_genes(organisms="NCBITaxon:9606")` | 70,704 genes |
| Filter duplicates | Automatic in generator | ~18,017 duplicates found |
| Drop invalid sequences | Automatic in generator | ~112 weird sequences |
| Generate embeddings | `protein_embeddings_generator(..., embedder="esm3")` | 23,122 genes processed |
| Save to disk | `homo_emb.to_parquet("homo_emb.parquet")` | Parquet file created |

Sources: [notebooks/generate_gene_embeddings.ipynb:337-394]()

## Storage and Loading

### Parquet File Format

Gene embeddings are stored as Parquet files with the following structure:

- **Index**: Ensembl gene IDs (e.g., `ENSG00000000003`)
- **Columns**: Numbered embedding dimensions (0 to embedding_dim-1)
- **Data Type**: Float32 values
- **Size**: Typically ~23k genes × 1152-1280 dimensions per species

### Memory-Mapped Loading

For large embedding files, scPRINT-2 supports memory-mapped loading to avoid loading all embeddings into RAM:

```mermaid
graph TB
    subgraph "First Load"
        ParquetPath["Parquet file path<br/>precpt_gene_emb"]
        CheckMmap{".mmap file<br/>exists?"}
        CreateMmap["Create .mmap file<br/>Read parquet<br/>AdaptiveAvgPool1d to d_model<br/>Write to memmap array"]
        MmapFile[".mmap file<br/>Binary format<br/>shape: (n_genes, d_model)"]
        
        ParquetPath --> CheckMmap
        CheckMmap -->|No| CreateMmap
        CreateMmap --> MmapFile
    end
    
    subgraph "Subsequent Loads"
        LoadMmap["Load existing .mmap<br/>mode='r' (read-only)<br/>No parquet read needed"]
        CheckMmap -->|Yes| LoadMmap
    end
    
    subgraph "Forward Pass"
        IndexAccess["Index with gene positions<br/>Copy slice to device<br/>Cache for batch"]
        LoadMmap --> IndexAccess
        MmapFile --> IndexAccess
    end
```

Sources: [scprint2/model/encoders.py:38-123]()

### GeneEncoder Architecture

```mermaid
graph TB
    subgraph "GeneEncoder Initialization"
        Params["Parameters:<br/>num_embeddings<br/>embedding_dim<br/>weights_file (optional)<br/>weights (optional)<br/>freeze"]
        
        HasWeightsFile{weights_file<br/>provided?}
        
        MemmapPath["Create memmap:<br/>weights_file + '.mmap'"]
        LoadParquet["Load parquet<br/>AdaptiveAvgPool1d(d_model)<br/>Create/load .mmap"]
        
        DirectWeights["Use weights tensor<br/>nn.Embedding with<br/>preloaded weights"]
        
        RandomInit["Random initialization<br/>nn.Embedding<br/>no pretrained weights"]
        
        Params --> HasWeightsFile
        HasWeightsFile -->|Yes| MemmapPath
        MemmapPath --> LoadParquet
        HasWeightsFile -->|No, but weights given| DirectWeights
        HasWeightsFile -->|No weights at all| RandomInit
    end
    
    subgraph "Forward Pass"
        Input["Input: gene_pos tensor<br/>[batch_size, seq_len]"]
        
        UseMemmap{memmap<br/>enabled?}
        
        CacheCheck{Cache valid?<br/>loc matches?"}
        
        IndexMemmap["Index memmap array<br/>self.embeddings[indices]<br/>Copy to device"]
        
        UseCache["Return cached<br/>self.enc.clone()"]
        
        NNEmbedding["Standard embedding<br/>self.embeddings(x)"]
        
        Output["Output: embeddings<br/>[batch_size, seq_len, d_model]"]
        
        Input --> UseMemmap
        UseMemmap -->|Yes| CacheCheck
        CacheCheck -->|Yes| UseCache
        CacheCheck -->|No| IndexMemmap
        IndexMemmap --> Output
        UseMemmap -->|No| NNEmbedding
        NNEmbedding --> Output
        UseCache --> Output
    end
```

Sources: [scprint2/model/encoders.py:13-126]()

## Model Integration

### Initialization in scPRINT2

The model accepts several parameters for configuring gene embeddings:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `precpt_gene_emb` | `Optional[str]` | `None` | Path to parquet file with pretrained embeddings |
| `memmap_gene_emb` | `bool` | `False` | Enable memory-mapped loading for large files |
| `finetune_gene_emb` | `bool` | `False` | Add trainable adapter layers on frozen embeddings |
| `freeze_embeddings` | `bool` | `True` | Freeze gene embeddings during training |

```mermaid
graph TB
    subgraph "Model Initialization Flow"
        ModelInit["scPRINT2.__init__()"]
        
        CheckEmb{precpt_gene_emb<br/>provided?}
        
        LoadEmbFile["Load parquet file<br/>Check gene coverage<br/>Filter _genes dict"]
        
        AdaptPool{memmap_gene_emb?}
        
        PoolToD["AdaptiveAvgPool1d(d_model)<br/>Resize embeddings"]
        
        CreateEncoder["GeneEncoder(<br/>  num_embeddings=len(genes),<br/>  embedding_dim=d_model,<br/>  weights_file or weights,<br/>  freeze=freeze_embeddings<br/>)"]
        
        CheckFinetune{finetune_gene_emb?}
        
        AddAdapter["Sequential(<br/>  gene_encoder,<br/>  Linear(d_model, d_model),<br/>  ReLU(),<br/>  Linear(d_model, d_model)<br/>)"]
        
        DirectEncoder["self.gene_encoder =<br/>gene_encoder"]
        
        ModelInit --> CheckEmb
        CheckEmb -->|Yes| LoadEmbFile
        LoadEmbFile --> AdaptPool
        AdaptPool -->|No| PoolToD
        AdaptPool -->|Yes| CreateEncoder
        PoolToD --> CreateEncoder
        CheckEmb -->|No| CreateEncoder
        
        CreateEncoder --> CheckFinetune
        CheckFinetune -->|Yes| AddAdapter
        CheckFinetune -->|No| DirectEncoder
    end
```

Sources: [scprint2/model/model.py:368-413]()

### Gene Vocabulary Filtering

When loading pretrained embeddings, scPRINT-2 filters the gene vocabulary to ensure all genes have embeddings:

```mermaid
graph LR
    OriginalGenes["Original _genes dict<br/>per organism"]
    EmbeddingIndex["Embedding file index<br/>available genes"]
    Intersection["Intersection operation<br/>tokeep = set(embeddings.index)"]
    FilteredGenes["Filtered _genes[organism]<br/>only genes with embeddings"]
    ValidCheck{"len(filtered) >= 100?"}
    Success["Continue initialization"]
    Error["ValueError:<br/>embeddings don't match genes"]
    
    OriginalGenes --> Intersection
    EmbeddingIndex --> Intersection
    Intersection --> FilteredGenes
    FilteredGenes --> ValidCheck
    ValidCheck -->|Yes| Success
    ValidCheck -->|No| Error
```

Sources: [scprint2/model/model.py:368-382]()

### Fine-tuning with Adapter Layers

When `finetune_gene_emb=True`, scPRINT-2 adds trainable adapter layers while keeping base embeddings frozen:

```mermaid
graph LR
    FrozenEmb["Frozen GeneEncoder<br/>pretrained weights<br/>requires_grad=False"]
    Linear1["Linear(d_model, d_model)<br/>trainable"]
    ReLU["ReLU activation"]
    Linear2["Linear(d_model, d_model)<br/>trainable"]
    Output["Adapted embeddings<br/>d_model dimensions"]
    
    FrozenEmb --> Linear1
    Linear1 --> ReLU
    ReLU --> Linear2
    Linear2 --> Output
```

This allows the model to adapt pretrained embeddings to task-specific needs without losing the biological knowledge encoded in the base embeddings.

Sources: [scprint2/model/model.py:400-411]()

## Adding New Organisms

### Cross-Species Extension

The `add_organism` method enables extending a pretrained model to new species:

```mermaid
graph TB
    subgraph "Input Requirements"
        OrgID["organism: str<br/>e.g., 'NCBITaxon:10090'"]
        NewGenes["genes: pd.Index<br/>gene IDs for new species"]
        NewEmb["emb: pd.DataFrame<br/>embeddings for new genes"]
        NewLocs["locs: pd.DataFrame (optional)<br/>gene positions"]
    end
    
    subgraph "Validation"
        CheckLocs{model uses<br/>pos_encoder?}
        ValidateLocs["Ensure locs provided<br/>Check max position < model max"]
        
        CheckLocs -->|Yes| ValidateLocs
    end
    
    subgraph "Gene Processing"
        FindOverlap["Overlap = genes ∩ emb.index<br/>Include locs if provided"]
        FilterGenes["Keep only overlapping genes<br/>Sort genes"]
    end
    
    subgraph "Embedding Integration"
        ResizeEmb["AdaptiveAvgPool1d(d_model)<br/>Match model dimensions"]
        
        ExpandEncoder["Expand gene_encoder:<br/>Create new embedding layer<br/>Copy old weights<br/>Add new gene embeddings"]
        
        UpdatePosEnc["Expand pos_encoder:<br/>Create new position buffer<br/>Copy old positions<br/>Add new gene positions"]
    end
    
    subgraph "Update Model State"
        AppendOrg["organisms.append(organism)"]
        UpdateGenes["_genes[organism] = new_genes"]
        UpdateIndices["Rebuild gene indices<br/>Update collator mappings"]
    end
    
    OrgID --> CheckLocs
    NewGenes --> FindOverlap
    NewEmb --> FindOverlap
    NewLocs --> CheckLocs
    
    ValidateLocs --> FindOverlap
    FindOverlap --> FilterGenes
    FilterGenes --> ResizeEmb
    
    ResizeEmb --> ExpandEncoder
    ExpandEncoder --> UpdatePosEnc
    
    UpdatePosEnc --> AppendOrg
    AppendOrg --> UpdateGenes
    UpdateGenes --> UpdateIndices
```

Sources: [scprint2/model/model.py:643-729]()

### Implementation Details

The `add_organism` method performs the following operations:

1. **Validation**: Ensures gene positions are provided if the model uses positional encoding
2. **Gene Filtering**: Computes the intersection of provided genes with available embeddings and locations
3. **Dimension Matching**: Resizes embeddings to match the model's `d_model` using `AdaptiveAvgPool1d`
4. **Encoder Expansion**: Creates a new embedding layer with increased capacity, copies old weights, and adds new embeddings
5. **Position Expansion**: If applicable, expands the positional encoding buffer with new gene positions
6. **State Updates**: Updates the organism list, gene vocabulary dictionary, and internal indices

| Component | Old Size | New Size | Operation |
|-----------|----------|----------|-----------|
| Gene embeddings | `len(old_genes)` | `len(old_genes) + len(new_genes)` | Create new layer, copy + append |
| Position encodings | `len(old_genes)` | `len(old_genes) + len(new_genes)` | Extend buffer |
| Organism list | `n` | `n + 1` | Append organism ID |
| Gene vocabulary | `_genes` dict | `_genes[new_organism]` added | Add entry |

Sources: [scprint2/model/model.py:643-729]()

## Configuration and Best Practices

### Choosing Embedding Parameters

**When to use memory-mapped embeddings:**
- Embedding file size > 1GB
- Limited RAM availability
- Multiple model instances loaded simultaneously
- Training on CPU with large gene vocabularies

**When to use fine-tuning with adapters:**
- Task requires gene-specific adaptations
- Pretrained embeddings are from different domain
- Want to preserve base biological knowledge
- Have sufficient training data (>10k cells)

**When to freeze embeddings:**
- Limited training data (<1k cells)
- Want to preserve pretrained knowledge
- Avoiding overfitting is priority
- Cross-species transfer learning

### Memory Consumption

| Configuration | Memory Usage (23k genes) |
|---------------|--------------------------|
| No pretrained embeddings | ~6MB (d_model=256) |
| Direct loading (d_model=256) | ~23MB |
| Memory-mapped (any d_model) | ~0.5MB + disk access |
| With adapter layers (d_model=256) | ~29MB |

Sources: [scprint2/model/encoders.py:38-87]()

### File Organization

Recommended directory structure for gene embeddings:

```
data/
  gene_embeddings/
    homo_sapiens_esm3.parquet
    homo_sapiens_esm3.parquet.mmap
    mus_musculus_esm3.parquet
    mus_musculus_esm3.parquet.mmap
  gene_locations/
    homo_sapiens_locs.parquet
    mus_musculus_locs.parquet
```

The `.mmap` files are automatically created on first load and should be committed alongside the parquet files for faster subsequent loads.

Sources: [scprint2/model/encoders.py:49-87](), [notebooks/generate_gene_embeddings.ipynb:386-411]()

## Performance Considerations

### Caching Strategy

The `GeneEncoder` implements a simple caching mechanism for memory-mapped embeddings:

1. **Cache Key**: Sum of gene position indices (`x.sum(1)`)
2. **Cache Hit**: Returns cloned cached embeddings if key matches
3. **Cache Miss**: Loads from memmap, updates cache, returns embeddings

This is effective when processing batches with the same gene ordering (common in inference).

```mermaid
graph LR
    Forward["forward(x)"]
    CheckCache{"self.loc ==<br/>x.sum(1)?"}
    LoadMemmap["Load from memmap<br/>self.embeddings[x.flatten()]"]
    UpdateCache["Update cache:<br/>self.enc = embeddings<br/>self.loc = x.sum(1)"]
    CloneCache["Return self.enc.clone()"]
    
    Forward --> CheckCache
    CheckCache -->|Yes| CloneCache
    CheckCache -->|No| LoadMemmap
    LoadMemmap --> UpdateCache
    UpdateCache --> CloneCache
```

Sources: [scprint2/model/encoders.py:92-114]()

### Embedding Dimension Adaptation

Gene embeddings from ESM models are resized to match the model's `d_model` using `AdaptiveAvgPool1d`:

- **ESM2 output**: 1280 dimensions
- **ESM3 output**: 1152 dimensions  
- **Model d_model**: Configurable (typically 256-512)
- **Adaptation method**: Average pooling preserves information while reducing dimensionality

This allows using different model sizes without regenerating embeddings.

Sources: [scprint2/model/model.py:384-386](), [scprint2/model/model.py:683-685]()

---