# Data Sources and Management

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Dockerfile](Dockerfile)
- [figures/nice_umap_explain.ipynb](figures/nice_umap_explain.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb](notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb](notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb](notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb](notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb](notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb](notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb)

</details>



## Purpose and Scope

This document describes the data sources, storage systems, and management infrastructure used by scPRINT-2. It covers how external biological datasets are ingested, how metadata is standardized through ontologies, and how the lamindb data lake manages versioned artifacts. For information about data preprocessing and transformation, see [Preprocessing](#4.2). For details on gene embeddings and positional encodings, see [Gene Embeddings](#4.3) and [Gene Locations](#4.4).

## Data Management Architecture Overview

scPRINT-2 uses a multi-layered data management system that separates data sources, storage, and runtime processing:

```mermaid
graph TB
    subgraph "External Sources"
        Census["CellXGene Census<br/>350M+ cells<br/>22k+ datasets"]
        Ensembl["Ensembl Database<br/>FASTA sequences<br/>Gene annotations"]
        Bionty["Bionty Ontologies<br/>Standardized labels"]
    end
    
    subgraph "LaminDB Layer"
        Init["lamin init<br/>Database setup"]
        Artifacts["Artifacts<br/>.h5ad files<br/>Gene embeddings<br/>Gene locations"]
        Collections["Collections<br/>scPRINT-V2<br/>Organized datasets"]
        Ontologies["Populated Ontologies<br/>16 species<br/>Cell types, diseases"]
    end
    
    subgraph "Data Products"
        GeneEmb["Gene Embeddings<br/>ESM2/ESM3<br/>~23k genes/species"]
        GeneLoc["Gene Locations<br/>Positional clustering<br/>396k genes"]
        AnnData["AnnData Objects<br/>Preprocessed data"]
    end
    
    Census --> Artifacts
    Ensembl --> GeneEmb
    Ensembl --> GeneLoc
    Bionty --> Ontologies
    
    Init --> Artifacts
    Init --> Ontologies
    Artifacts --> Collections
    
    GeneEmb --> AnnData
    GeneLoc --> AnnData
    Collections --> AnnData
    
    style Init fill:#f9f9f9
    style Artifacts fill:#f9f9f9
    style Collections fill:#f9f9f9
```

**Sources:** [Diagram 2 from high-level architecture](#), [Dockerfile:4-16]()

## External Data Sources

### CellXGene Census

The CellXGene Census serves as the primary source for training data, providing access to a massive corpus of single-cell RNA-seq datasets.

| Property | Value |
|----------|-------|
| Total Cells | 350M+ |
| Datasets | 22,000+ |
| Species | 16 |
| Access Method | `datasets.cellxgene.cziscience.com` |

The Census data is accessed through direct HTTP URLs in notebook examples and can be loaded using `scanpy.read()` with backup URLs:

```python
adata = sc.read(
    LOC + "retina" + ".h5ad",
    backup_url="https://datasets.cellxgene.cziscience.com/53bd4177-79c6-40c8-b84d-ff300dcf1b5b.h5ad"
)
```

**Key characteristics:**
- Pre-normalized or raw count data
- Rich metadata with standardized ontology terms
- Multiple assay types (10x, Smart-seq2, Visium, Xenium)
- Cross-species coverage including human, mouse, and other model organisms

**Sources:** [Diagram 2 from high-level architecture](#), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:243-258]()

### Ensembl Genomic Database

Ensembl provides gene sequences and annotations used to generate protein embeddings and positional encodings.

```mermaid
graph LR
    Ensembl["Ensembl API<br/>REST/FTP access"]
    FASTA["FASTA Sequences<br/>Protein coding genes"]
    GTF["GTF Annotations<br/>Gene coordinates<br/>Chromosome positions"]
    
    Ensembl --> FASTA
    Ensembl --> GTF
    
    FASTA --> ESM["ESM2/ESM3<br/>Protein embedding models"]
    GTF --> GeneLocs["Gene Location<br/>Extraction"]
    
    ESM --> GeneEmbFile["gene_embs/*.parquet"]
    GeneLocs --> GeneLocFile["gene_locs/*.parquet"]
```

The gene location data is stored in parquet format with organism-specific files:

- `gene_locs/felis_catus.parquet`
- `gene_locs/panthera_tigris_altaica.parquet`
- `gene_locs/homo_sapiens.parquet`

Each file contains positional information for positional clustering used in the transformer model.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:267-271](), [Diagram 2 from high-level architecture](#)

### Bionty Ontologies

Bionty provides standardized ontology terms for biological metadata, ensuring consistency across datasets.

| Ontology Category | Example Terms | Purpose |
|------------------|---------------|---------|
| Cell Type | `CL:0000001`, `CL:0000003` | Standardized cell type labels |
| Disease | `MONDO:0000001` | Disease classification |
| Organism | `NCBITaxon:9606` (human), `NCBITaxon:10090` (mouse) | Species identification |
| Sex | `PATO:0000384` (male), `PATO:0000383` (female) | Sex ontology |
| Tissue | `UBERON:0000001` | Anatomical structure terms |
| Assay | `EFO:0000001` | Experimental assay types |

The ontology population is performed during Docker initialization:

```python
bt.base.reset_sources(confirm=True)
bt.core.sync_all_sources_to_latest()
populate_my_ontology(
    organisms_clade=["vertebrates"],
    sex=["PATO:0000384", "PATO:0000383"],
    organisms=["NCBITaxon:10090", "NCBITaxon:9606"]
)
```

**Sources:** [Dockerfile:10-15](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:42-44]()

## LaminDB Integration

### Initialization and Setup

LaminDB serves as the data lake for artifact versioning and organization. The initialization process establishes the database schema and connects to external ontology sources.

```mermaid
graph TB
    Start["lamin init"]
    Storage["Storage Backend<br/>Local: ./main<br/>Cloud: S3"]
    Schema["Schema: bionty<br/>Biological metadata"]
    
    Start --> Storage
    Start --> Schema
    
    Schema --> Tables["Core Tables<br/>Artifact<br/>Collection<br/>Gene<br/>Organism"]
    
    Load["lamin load<br/>anonymous/main"]
    PopulateOnt["populate_my_ontology<br/>16 species<br/>Sex ontology"]
    AddMeta["add_scbasecamp_metadata<br/>Extended metadata"]
    
    Tables --> Load
    Load --> PopulateOnt
    PopulateOnt --> AddMeta
    
    AddMeta --> Ready["Ready for Use"]
```

**Initialization commands:**
```bash
lamin init --storage ./main --name main --schema bionty
lamin load anonymous/main
```

The database structure includes:
- **Artifacts**: Individual data files with versioning
- **Collections**: Curated groups of artifacts
- **Genes**: Gene ontology with organism-specific IDs
- **Organisms**: Species taxonomy linked to NCBI
- **ULabels**: Standardized categorical labels

**Sources:** [Dockerfile:7-8](), [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb:86-90]()

### Artifacts and Collections

Artifacts represent individual data files (primarily `.h5ad` AnnData objects) with full metadata and version tracking.

```mermaid
graph LR
    subgraph "Artifact Properties"
        UID["uid: unique identifier"]
        Key["key: file path"]
        Hash["hash: content hash"]
        Size["size: file size"]
        Schema["schema_id: bionty"]
    end
    
    Artifact["ln.Artifact"]
    
    Artifact --> UID
    Artifact --> Key
    Artifact --> Hash
    Artifact --> Size
    Artifact --> Schema
    
    Artifact --> Load["load() -> AnnData"]
    Artifact --> Cache["cache() -> local path"]
    
    Collection["ln.Collection<br/>scPRINT-V2"]
    Collection --> ArtifactList["artifacts.filter()"]
    ArtifactList --> Artifact
```

**Example artifact access:**
```python
# Query artifacts by collection
col = ln.Collection.using("laminlabs/arc-virtual-cell-atlas")
    .filter(key="scBaseCount/Velocyto/Solanum_lycopersicum")
    .one()

# Load first artifact
adata = col.artifacts.filter().first().load()

# Or cache locally
local_path = col.artifacts.filter().first().cache()
```

**Collection organization:**
- `scPRINT-V2`: Main training collection with filtered, quality-controlled cells
- `scBaseCount/Velocyto/{organism}`: Organism-specific raw data
- Species-specific subcollections for cross-species experiments

**Sources:** [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb:86-117](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:17-19]()

### Data Versioning and Lineage

LaminDB provides automatic versioning through content hashing and branch management:

| Feature | Implementation | Purpose |
|---------|----------------|---------|
| Content Hashing | SHA-256 hash on upload | Detect duplicates |
| Version Tracking | `is_latest` flag | Identify current version |
| Branch Management | `branch_id` field | Separate dev/prod data |
| Run Tracking | `run_id` linkage | Trace data provenance |
| Storage Location | `storage_id` | Multi-backend support |

**Version query example:**
```python
# Get latest version of artifact
artifact = ln.Artifact.filter(
    key="2025-02-25/h5ad/Velocyto/Solanum_lycopersicum/SRX15090984.h5ad",
    is_latest=True
).one()
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb:128-138]()

## Gene Embeddings Storage

Gene embeddings from protein language models (ESM2/ESM3) are stored as organism-specific parquet files for efficient loading.

```mermaid
graph TB
    subgraph "Protein Sequences"
        Ensembl["Ensembl FASTA<br/>~23k protein-coding genes"]
    end
    
    subgraph "Embedding Generation"
        ESM2["ESM2 Model<br/>650M parameters"]
        ESM3["ESM3 Model<br/>Latest version"]
    end
    
    subgraph "Storage Format"
        Parquet["Parquet Files<br/>gene_embs/{organism}_emb.parquet"]
        Index["Index: ensembl_gene_id"]
        Cols["Columns: embedding dimensions"]
    end
    
    Ensembl --> ESM2
    Ensembl --> ESM3
    ESM2 --> Parquet
    ESM3 --> Parquet
    
    Parquet --> Index
    Parquet --> Cols
    
    Parquet --> Model["Model Loading<br/>precpt_gene_emb parameter"]
```

**File structure example:**
```python
# Load pre-computed embeddings
emb_df = pd.read_parquet("gene_embs/catus_emb.parquet")
# Index: ENSG gene IDs
# Columns: 1280-dimensional embeddings (ESM2) or 1536-dimensional (ESM3)

# Add to model for new organism
model.add_organism(
    "NCBITaxon:9685",
    emb=emb_df,
    genes=gene_df,
    locs=loc_df
)
```

The embeddings are organized by:
- **One file per organism** (e.g., `catus_emb.parquet`, `tigris_emb.parquet`)
- **Ensembl gene ID as index** for cross-referencing
- **Normalized vectors** for efficient similarity computation

**Sources:** [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:296-307](), [Diagram 2 from high-level architecture](#)

## Gene Location Data

Gene positional information extracted from Ensembl is used for positional encoding in the transformer model.

### Location Storage Schema

| Field | Type | Description |
|-------|------|-------------|
| `ensembl_gene_id` | Index | Primary gene identifier |
| `chromosome` | String | Chromosome name |
| `start` | Integer | Start position (bp) |
| `end` | Integer | End position (bp) |
| `strand` | Integer | +1 or -1 |
| `organism` | String | NCBI taxon ID |

**Location file organization:**
```python
# Load location data
a = pd.read_parquet("gene_locs/felis_catus.parquet")
b = pd.read_parquet("gene_locs/panthera_tigris_altaica.parquet")
a["organism"] = "NCBITaxon:9685"
b["organism"] = "NCBITaxon:74533"

# Combine for multi-species analysis
genedf = pd.concat([a, b])
```

The location data enables:
- **Positional clustering**: Genes are grouped by chromosomal proximity (396k genes total)
- **Relative position encoding**: Used in transformer attention mechanisms
- **Cross-species alignment**: Orthologous genes mapped by position when available

**Sources:** [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:267-287](), [Diagram 2 from high-level architecture](#)

## Data Flow: Source to Model

The complete data pipeline from external sources to model-ready format:

```mermaid
graph TB
    subgraph "Ingestion"
        Census["CellXGene<br/>Census API"]
        Ensembl["Ensembl<br/>REST/FTP"]
        Bionty["Bionty<br/>Ontologies"]
    end
    
    subgraph "Processing"
        DownloadH5AD["Download .h5ad<br/>sc.read()"]
        ExtractSeq["Extract FASTA<br/>protein sequences"]
        SyncOnt["Sync ontologies<br/>bt.core.sync()"]
    end
    
    subgraph "Storage"
        LaminArtifact["ln.Artifact<br/>versioned .h5ad"]
        GeneEmbFile["gene_embs/<br/>organism.parquet"]
        GeneLocFile["gene_locs/<br/>organism.parquet"]
        OntologyDB["Ontology DB<br/>populated labels"]
    end
    
    subgraph "Usage"
        Preprocessor["Preprocessor<br/>normalize, filter"]
        AddOrganism["model.add_organism()<br/>extend vocabulary"]
        SimpleDataset["SimpleAnnDataset<br/>runtime loading"]
    end
    
    Census --> DownloadH5AD
    Ensembl --> ExtractSeq
    Bionty --> SyncOnt
    
    DownloadH5AD --> LaminArtifact
    ExtractSeq --> GeneEmbFile
    ExtractSeq --> GeneLocFile
    SyncOnt --> OntologyDB
    
    LaminArtifact --> Preprocessor
    GeneEmbFile --> AddOrganism
    GeneLocFile --> AddOrganism
    OntologyDB --> Preprocessor
    
    Preprocessor --> SimpleDataset
    AddOrganism --> SimpleDataset
```

**Key integration points:**
1. **Census → Artifacts**: Raw `.h5ad` files saved to lamindb with metadata
2. **Ensembl → Embeddings**: Protein sequences processed through ESM models
3. **Ensembl → Locations**: Gene coordinates extracted and clustered
4. **Bionty → Preprocessing**: Ontology terms validated during data loading
5. **All → Runtime**: Combined in `SimpleAnnDataset` for training/inference

**Sources:** [Diagram 2 from high-level architecture](#), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:60-84](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:296-307]()

## Organism Management

scPRINT-2 supports dynamic organism addition through the `add_organism` method, which integrates new species into the model vocabulary.

### Adding New Organisms

```mermaid
graph LR
    Input["New Organism Data"]
    
    GeneEmb["Gene Embeddings<br/>ESM2/ESM3 parquet"]
    GeneLoc["Gene Locations<br/>Position parquet"]
    GeneList["Gene DataFrame<br/>ensembl_gene_id index"]
    
    Input --> GeneEmb
    Input --> GeneLoc
    Input --> GeneList
    
    AddOrg["model.add_organism()<br/>organism_id, emb, genes, locs"]
    
    GeneEmb --> AddOrg
    GeneLoc --> AddOrg
    GeneList --> AddOrg
    
    AddOrg --> Vocab["Extended Gene Vocabulary"]
    AddOrg --> PosEnc["Updated Positional Encoding"]
    AddOrg --> GeneEmbed["Gene Embedding Matrix"]
```

**Example workflow:**
```python
# Prepare organism-specific data
cat_emb = pd.read_parquet("gene_embs/catus_emb.parquet")
cat_locs = pd.read_parquet("gene_locs/felis_catus.parquet")
cat_genes = load_genes("NCBITaxon:9685")

# Add to model
model.add_organism(
    "NCBITaxon:9685",  # Cat
    emb=cat_emb,
    genes=cat_genes,
    locs=cat_locs
)

# Now can process cat data
adata_cat.obs["organism_ontology_term_id"] = "NCBITaxon:9685"
result = denoiser(model, adata_cat)
```

**Supported organisms (default):**
- `NCBITaxon:9606` - Homo sapiens (human)
- `NCBITaxon:10090` - Mus musculus (mouse)
- Plus 14 additional vertebrate species in training data

**Sources:** [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:296-307](), [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb:167]()

## Data Quality and Filtering

The scPRINT-V2 collection applies quality control filters to ensure high-quality training data:

| Filter Criterion | Threshold | Purpose |
|-----------------|-----------|---------|
| Minimum genes detected | Varies by assay | Remove low-quality cells |
| Maximum mitochondrial % | < 20% (typical) | Exclude damaged cells |
| Maximum ribosomal % | < 50% (typical) | Avoid technical artifacts |
| Outlier detection | MAD-based | Remove statistical outliers |
| Primary data only | `is_primary_data=True` | Exclude derived datasets |

**Preprocessor QC output example:**
```
starting QC
Seeing 24011 outliers (46.59% of total dataset):
  - mt_outlier: cells with excessive mitochondrial content
  - total_counts outlier: extreme library sizes
  - n_genes outlier: unusual gene detection rates
done
```

The preprocessing pipeline automatically:
- Filters non-primary cells
- Removes genes not in the ontology
- Eliminates duplicate genes
- Adds missing genes from the ontology (zero-filled)
- Normalizes expression values
- Computes PCA for downstream tasks

**Sources:** [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:354-369](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:186-222]()

---