# Data Pipeline

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Makefile](Makefile)
- [README.md](README.md)
- [docs/index.md](docs/index.md)
- [docs/tokenizers.md](docs/tokenizers.md)
- [mkdocs.yml](mkdocs.yml)
- [notebooks/genelocs.ipynb](notebooks/genelocs.ipynb)
- [notebooks/generate_gene_embeddings.ipynb](notebooks/generate_gene_embeddings.ipynb)
- [scprint2/__init__.py](scprint2/__init__.py)
- [tests/test_base.py](tests/test_base.py)

</details>



## Purpose and Scope

This document provides an overview of scPRINT-2's data pipeline, which transforms raw single-cell RNA-seq data from external sources into model-ready batches. The pipeline handles data from 350+ million cells across 22,000+ datasets and 16 species, managing gene vocabularies, expression matrices, ontology mappings, and metadata through a multi-stage processing architecture.

For detailed information on specific components:
- Data sources and lamindb integration: see [Data Sources and Management](#4.1)
- Preprocessing and normalization: see [Preprocessing](#4.2)
- Protein embeddings generation: see [Gene Embeddings](#4.3)
- Positional encoding: see [Gene Locations](#4.4)

## Pipeline Architecture

The data pipeline consists of five sequential stages that transform raw biological data into tensors ready for the scPRINT2 model.

```mermaid
graph TB
    subgraph "Stage 1: External Data Sources"
        Census["CellXGene Census<br/>350M+ cells, 22k+ datasets"]
        Ensembl["Ensembl FASTA<br/>cdna.all.fa.gz files"]
        Bionty["Bionty Ontologies<br/>Cell types, diseases, organisms"]
    end
    
    subgraph "Stage 2: Data Preparation"
        LoadGenes["load_genes()<br/>Gene vocabulary construction"]
        ProtEmb["protein_embeddings_generator()<br/>ESM2/ESM3 embeddings"]
        GeneLocs["get_locs()<br/>Chromosome positions"]
        PopulateOnt["populate_my_ontology()<br/>Ontology standardization"]
    end
    
    subgraph "Stage 3: Data Management"
        Artifacts["lamindb.Artifact<br/>.h5ad storage"]
        Collections["lamindb.Collection<br/>Dataset organization"]
    end
    
    subgraph "Stage 4: Runtime Processing"
        Preprocessor["Preprocessor<br/>Normalize, filter, align genes"]
        Dataset["SimpleAnnDataset<br/>Index cells, compute KNN"]
        Collator["DataCollator<br/>Batch, pad, encode"]
    end
    
    subgraph "Stage 5: Model Input"
        Batches["Batched Tensors<br/>gene_pos, expr, depth, metadata"]
    end
    
    Census --> LoadGenes
    Ensembl --> ProtEmb
    Ensembl --> GeneLocs
    Bionty --> PopulateOnt
    
    LoadGenes --> Artifacts
    ProtEmb --> Artifacts
    GeneLocs --> Artifacts
    PopulateOnt --> Artifacts
    
    Artifacts --> Collections
    Collections --> Preprocessor
    Preprocessor --> Dataset
    Dataset --> Collator
    Collator --> Batches
```

**Sources:** [README.md:114-171](), [tests/test_base.py:42-46](), [notebooks/generate_gene_embeddings.ipynb:40-48](), [notebooks/genelocs.ipynb:38-47]()

## Data Sources

scPRINT-2 integrates data from three primary external sources:

| Source | Content | Format | Purpose |
|--------|---------|--------|---------|
| CellXGene Census | 350M+ cells, 22k+ datasets | `.h5ad` (AnnData) | Training corpus |
| Ensembl | FASTA sequences for 16+ species | `.fa.gz` | Gene embeddings and locations |
| Bionty | Biological ontologies | OLS/OBO format | Metadata standardization |

### Gene Vocabulary Construction

The `load_genes()` function from scdataloader constructs the gene vocabulary for each organism:

```mermaid
graph LR
    Ensembl["Ensembl Database"] --> LoadGenes["load_genes(organisms)"]
    LoadGenes --> GeneDF["Gene DataFrame<br/>70,704 genes (human)<br/>35,937 genes (mouse)"]
    GeneDF --> Columns["Columns:<br/>ensembl_gene_id (index)<br/>symbol, ncbi_gene_ids<br/>biotype, organism"]
```

The resulting DataFrame contains gene metadata with ENSEMBL IDs as the index, which serves as the canonical gene identifier throughout the pipeline.

**Sources:** [README.md:155-170](), [notebooks/generate_gene_embeddings.ipynb:336-339](), [notebooks/genelocs.ipynb:38-47]()

## Data Preparation

### Protein Embeddings

Protein embeddings are generated once per species using protein language models (pLLMs). The `protein_embeddings_generator()` function processes FASTA sequences through ESM2 or ESM3 models:

```mermaid
graph TB
    FASTA["load_fasta_species(species)<br/>Download cdna.all.fa.gz"] --> Parse["Parse FASTA<br/>Extract sequences"]
    Parse --> Duplicates["Handle duplicates<br/>18,017 duplicates (human)"]
    Duplicates --> Filter["Filter weird sequences<br/>112 dropped (human)"]
    Filter --> Embed["ESM2/ESM3 Model<br/>1152-dim embeddings"]
    Embed --> Parquet["Save to .parquet<br/>23,122 genes (human)"]
```

The function supports two embedder models:
- `esm2`: ESM-2 model (default for scPRINT-2)
- `esm3`: ESM-3 model (newer version)

Embedding dimensions are typically 1152, and the output parquet file uses gene ENSEMBL IDs as the index.

**Sources:** [notebooks/generate_gene_embeddings.ipynb:385-395](), [docs/tokenizers.md:3-7]()

### Gene Locations

Gene positional information is extracted from FASTA headers using the `get_locs()` function. This creates a mapping from genes to their chromosome coordinates:

```mermaid
graph TB
    FASTA["FASTA file<br/>Homo_sapiens.GRCh38.cdna.all.fa"] --> ParseHeader["Parse record.description"]
    ParseHeader --> ExtractInfo["Extract:<br/>gene ID, chromosome<br/>start position, end position"]
    ExtractInfo --> Sort["Sort by:<br/>1. Chromosome<br/>2. Start position"]
    Sort --> Cluster["Compute positional clusters<br/>tolerance: 10kb (vertebrates)<br/>tolerance: 2kb (plants/invertebrates)"]
    Cluster --> Output["gene_locs/*.parquet<br/>Columns: chrom, start, end, pos"]
```

The positional clustering reduces the dimensionality of location encodings. For example, human genes compress from 70,704 genes to ~56,000 unique positions (79.7% reduction).

**Sources:** [notebooks/genelocs.ipynb:83-110](), [notebooks/genelocs.ipynb:836-862]()

### Ontology Population

The `populate_my_ontology()` function standardizes biological metadata using bionty ontologies:

```mermaid
graph LR
    Bionty["Bionty Database<br/>OLS/OBO ontologies"] --> Populate["populate_my_ontology()"]
    Populate --> Ontologies["Standardized terms:<br/>Cell types (CL)<br/>Diseases (MONDO)<br/>Tissues (UBERON)<br/>Assays (EFO)<br/>Organisms (NCBITaxon)<br/>Sex (PATO)<br/>Ethnicities (HANCESTRO)"]
    Ontologies --> LaminDB["Store in lamindb"]
```

This ensures consistent metadata labels across all datasets in the training corpus. For example, `"NCBITaxon:9606"` represents human, and `"CL:0000057"` represents fibroblast.

**Sources:** [README.md:144-170](), [tests/test_base.py:21-32]()

## Runtime Processing

### Data Module and Preprocessor

The `DataModule` from scdataloader orchestrates data loading during training and inference. It wraps the `Preprocessor` class for data transformation:

```mermaid
graph TB
    Collection["lamindb.Collection<br/>Dataset references"] --> DataModule["DataModule(collection_name,<br/>gene_subset, max_len,<br/>batch_size, ...)"]
    DataModule --> Setup["setup() method"]
    Setup --> Preprocessor["Preprocessor(do_postp,<br/>force_preprocess)"]
    Preprocessor --> Steps["Processing steps:<br/>1. Filter by organism<br/>2. Normalize expression<br/>3. Align to gene vocabulary<br/>4. Add missing genes (zeros)<br/>5. Compute depth"]
    Steps --> SimpleAnnDataset["SimpleAnnDataset<br/>Index cells<br/>Compute KNN neighbors"]
    SimpleAnnDataset --> DataLoader["PyTorch DataLoader<br/>Batching with DataCollator"]
```

**Key processing steps in Preprocessor:**

1. **Gene alignment:** Maps dataset genes to the model's gene vocabulary using ENSEMBL IDs or gene symbols
2. **Normalization:** Applies standard scRNA-seq normalization (typically log1p transform)
3. **Missing gene handling:** Adds zero counts for genes in the vocabulary but not measured in the dataset
4. **Quality filtering:** Removes low-quality cells based on configurable thresholds

**Sources:** [tests/test_base.py:42-46](), [tests/test_base.py:115-135]()

### Data Collation

The `DataCollator` transforms individual cells into padded, batched tensors:

```mermaid
graph LR
    Cells["Individual cells<br/>Variable gene counts"] --> Sample["Sample/truncate<br/>to max_len genes"]
    Sample --> Encode["Encode:<br/>gene positions<br/>expression values<br/>depth<br/>metadata"]
    Encode --> Pad["Pad sequences<br/>to batch max_len"]
    Pad --> Tensors["Output tensors:<br/>gene_pos [B, L]<br/>expression [B, L]<br/>depth [B]<br/>metadata [B, M]"]
```

Where `B` is batch size, `L` is sequence length (padded to max in batch), and `M` is metadata dimensions.

**Sources:** [tests/test_base.py:115-135](), [README.md:228-246]()

## Data Formats

### AnnData Structure

scPRINT-2 requires AnnData objects with specific structure:

| Component | Required Fields | Description |
|-----------|----------------|-------------|
| `.obs` | `organism_ontology_term_id` | Species identifier (e.g., "NCBITaxon:9606") |
| `.var` or `.var_names` | ENSEMBL IDs or gene symbols | Gene identifiers |
| `.X` | Raw counts | Sparse or dense matrix of integer counts |
| `.obs` (optional) | Ontology columns | For classification: cell_type, tissue, disease, etc. |

The pipeline automatically handles multiple gene identifier formats by mapping them to ENSEMBL IDs using the gene vocabulary.

**Sources:** [README.md:361-370](), [tests/test_base.py:39-46]()

### Batch Tensor Format

After collation, data is represented as dictionaries of PyTorch tensors:

```python
{
    "gene_pos": torch.LongTensor,    # [batch_size, seq_len] - Gene position indices
    "expression": torch.FloatTensor,  # [batch_size, seq_len] - Expression values
    "depth": torch.FloatTensor,       # [batch_size] - Total counts per cell
    "organisms": torch.LongTensor,    # [batch_size] - Organism indices
    # Optional metadata:
    "cell_type": torch.LongTensor,    # [batch_size] - Cell type indices
    "disease": torch.LongTensor,      # [batch_size] - Disease indices
    # ... other ontology fields
}
```

**Sources:** [tests/test_base.py:115-135]()

## Configuration and Parameters

### Key DataModule Parameters

| Parameter | Type | Default | Purpose |
|-----------|------|---------|---------|
| `collection_name` | str | - | lamindb collection to load |
| `gene_subset` | List[str] | - | Gene vocabulary (ENSEMBL IDs) |
| `max_len` | int | 1000 | Maximum genes per cell |
| `batch_size` | int | 32 | Batch size for training |
| `num_workers` | int | 4 | DataLoader workers |
| `validation_split` | float | 0.1 | Validation set fraction |
| `how` | str | "most expr" | Gene sampling strategy |
| `weight_scaler` | float | 1.0 | Class balancing weight |

### Key Preprocessor Parameters

| Parameter | Type | Default | Purpose |
|-----------|------|---------|---------|
| `do_postp` | bool | True | Apply postprocessing |
| `force_preprocess` | bool | False | Force reprocessing |
| `skip_validate` | bool | False | Skip validation checks |

**Sources:** [tests/test_base.py:115-135]()

## Pipeline Integration

The complete pipeline integrates with the model through a standard PyTorch Lightning workflow:

```mermaid
graph TB
    Init["Initialize DataModule<br/>with collection and config"] --> Setup["Call datamodule.setup()<br/>Creates train/val/test splits"]
    Setup --> Trainer["Lightning Trainer.fit()"]
    Trainer --> TrainLoop["Training loop:<br/>1. DataLoader yields batch<br/>2. Forward pass<br/>3. Compute loss<br/>4. Backward pass"]
    TrainLoop --> Val["Validation:<br/>Same pipeline on val set"]
    
    Inference["Inference mode"] --> LoadAdata["Load custom AnnData"]
    LoadAdata --> PreprocessInf["Preprocessor(adata)"]
    PreprocessInf --> TaskSpec["Task-specific wrapper<br/>Denoiser/Embedder/GNInfer"]
    TaskSpec --> Predict["model.predict()"]
```

**Sources:** [tests/test_base.py:136-189](), [README.md:228-246]()

## Performance Considerations

The data pipeline implements several optimizations:

1. **Lazy loading:** AnnData objects are loaded on-demand from lamindb artifacts
2. **Sparse matrices:** Expression data stored as sparse matrices when appropriate
3. **Multiprocessing:** DataLoader uses multiple workers for parallel preprocessing
4. **Caching:** Preprocessed data can be cached to avoid repeated computation
5. **KNN precomputation:** Neighbor graphs computed once and stored

These optimizations enable training on datasets with hundreds of millions of cells while maintaining manageable memory footprints.

**Sources:** [tests/test_base.py:56-63](), [tests/test_base.py:115-135]()

---