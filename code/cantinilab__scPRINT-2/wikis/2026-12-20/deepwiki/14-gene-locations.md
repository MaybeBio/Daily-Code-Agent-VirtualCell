# Gene Locations

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [config/ablation_study.yml](config/ablation_study.yml)
- [config/base_v2.yml](config/base_v2.yml)
- [notebooks/genelocs.ipynb](notebooks/genelocs.ipynb)
- [notebooks/generate_gene_embeddings.ipynb](notebooks/generate_gene_embeddings.ipynb)
- [slurm/submit.sh](slurm/submit.sh)

</details>



Gene Locations provides positional encoding information for genes by extracting and clustering their chromosomal coordinates from genomic reference sequences. This system enables the scPRINT-2 transformer to incorporate spatial relationships between genes during training and inference, complementing the protein sequence-based gene embeddings described in [4.3](#4.3).

**Related Pages**: For information about gene identity encoding via protein sequences, see [Gene Embeddings](#4.3). For data preprocessing that uses gene locations, see [Preprocessing](#4.2).

---

## Overview and Purpose

Gene locations encode the physical positions of genes on chromosomes. Rather than storing exact base-pair coordinates (which would create an extremely high-dimensional space), the system uses a tolerance-based clustering strategy to group nearby genes into shared positional bins. This reduces the vocabulary size from hundreds of thousands of unique positions to tens of thousands of position clusters per species, while preserving local genomic context.

The positional information helps the model learn:
- Co-located genes that may be co-regulated
- Chromosomal neighborhoods and regulatory domains
- Gene density patterns across chromosomes
- Species-specific genomic architecture

**Sources**: [notebooks/genelocs.ipynb:1-48](), [config/base_v2.yml:50]()

---

## Data Format and Structure

Gene location data is stored in species-specific parquet files with the following schema:

| Column | Type | Description |
|--------|------|-------------|
| `name` | string (index) | Ensembl gene ID (e.g., ENSG00000000003) |
| `chrom` | string | Chromosome identifier (1-22, X, Y, MT, or scaffold) |
| `start` | int32 | Gene start position in base pairs |
| `end` | int32 | Gene end position in base pairs |
| `pos` | int | Clustered position ID for positional encoding |
| `filename` | string | Species identifier (e.g., "homo", "mus") |

The key field is `pos`, which represents a clustered positional encoding. Genes within a configurable tolerance window (typically 10kb for mammals, 2kb for smaller organisms) on the same chromosome share the same `pos` value.

```mermaid
graph TB
    subgraph "Gene Location Record Structure"
        GeneID["Gene ID<br/>(Index)"]
        Chrom["Chromosome<br/>String"]
        Start["Start Position<br/>int32"]
        End["End Position<br/>int32"]
        Pos["Clustered Position<br/>int (used by model)"]
        Species["Species Filename<br/>String"]
    end
    
    GeneID --> Pos
    Chrom --> Pos
    Start --> Pos
    
    Pos --> ModelEmbed["Model Position<br/>Embedding Layer"]
    
    Note1["Exact coordinates<br/>preserved for reference"]
    Note2["Clustered ID used<br/>for transformer input"]
    
    Start -.-> Note1
    End -.-> Note1
    Pos -.-> Note2
```

**Diagram: Gene Location Data Schema and Model Integration**

**Sources**: [notebooks/genelocs.ipynb:83-110](), [notebooks/genelocs.ipynb:592-593]()

---

## Extraction Pipeline

Gene location data is extracted from Ensembl cDNA FASTA files. The FASTA description lines contain structured metadata about chromosomal positions.

### Extraction Process

```mermaid
graph LR
    Ensembl["Ensembl FTP<br/>FASTA Files"] --> Download["load_fasta_species()<br/>Download & Cache"]
    Download --> Gunzip["gunzip<br/>Decompress"]
    Gunzip --> Parse["get_locs()<br/>Parse FASTA Headers"]
    
    Parse --> Extract["Extract:<br/>- gene ID<br/>- chromosome<br/>- start position<br/>- end position"]
    Extract --> Dedup["Remove Duplicates<br/>(transcript variants)"]
    Dedup --> Sort["Sort by<br/>chromosome, start"]
    Sort --> ParquetOut["Species-specific<br/>Parquet File"]
    
    ParquetOut --> Combine["Combine All Species<br/>all_locs.parquet"]
    Combine --> Cluster["Apply Clustering<br/>Generate pos field"]
```

**Diagram: Gene Location Extraction Pipeline from Ensembl to Clustered Positions**

The `get_locs()` function processes FASTA records by:

1. Parsing the description line to extract gene ID from `gene:ENSG...` pattern
2. Extracting location from `chromosome:`, `primary_assembly:`, or `scaffold:` fields
3. Splitting location string format: `reference:chromosome:start:end:strand`
4. Tracking duplicates (multiple transcripts per gene) and keeping only first occurrence
5. Sorting by chromosome and start position for efficient clustering

**Sources**: [notebooks/genelocs.ipynb:83-110](), [notebooks/genelocs.ipynb:86-110]()

---

## Positional Clustering Strategy

The clustering algorithm assigns position IDs to genes based on their proximity on chromosomes. This reduces the position vocabulary from ~400k unique coordinates to ~300k clustered positions across all species (65-88% compression per species).

### Clustering Algorithm

```mermaid
graph TB
    Start["Start: pos = 0"] --> Iterate["Iterate genes<br/>sorted by chrom, start"]
    
    Iterate --> CheckSpecies{"New species?"}
    CheckSpecies -->|Yes| Reset["Reset:<br/>prev_position = -100000<br/>prev_chromosome = None<br/>pos = 0"]
    CheckSpecies -->|No| CheckChrom
    
    Reset --> CheckChrom{"Chromosome<br/>changed?"}
    CheckChrom -->|Yes| AddChrom["pos += 100"]
    CheckChrom -->|No| CheckDist
    
    AddChrom --> CheckDist{"Distance ><br/>tolerance?"}
    CheckDist -->|Yes| Increment["pos += 1"]
    CheckDist -->|No| Keep["Keep same pos"]
    
    Increment --> Assign["Assign pos to gene<br/>Update prev_position<br/>Update prev_chromosome"]
    Keep --> Assign
    
    Assign --> Iterate
    
    Tolerance1["Tolerance = 10,000 bp<br/>for most species"]
    Tolerance2["Tolerance = 2,000 bp<br/>for: drosophila,<br/>caenorhabditis,<br/>arabidopsis, solanum"]
```

**Diagram: Position Clustering Algorithm Logic**

### Clustering Parameters by Species Type

| Species Type | Tolerance (bp) | Rationale | Example Species |
|--------------|----------------|-----------|-----------------|
| Mammals | 10,000 | Larger genomes, longer intergenic regions | Human, mouse, cow, pig |
| Small invertebrates | 2,000 | Compact genomes, shorter intergenic regions | *Drosophila*, *C. elegans* |
| Plants | 2,000 | Compact gene arrangement in some species | *Arabidopsis*, tomato |

### Compression Ratios Achieved

The clustering achieves the following compression ratios (unique positions / total genes):

| Species | Compression Ratio | Unique Positions |
|---------|-------------------|------------------|
| Mouse (mus) | 81.5% | ~29,300 / 35,937 |
| Human (homo) | 79.7% | ~56,300 / 70,704 |
| Cow (bos) | 86.2% | ~19,300 / 22,372 |
| Chimpanzee (pan) | 87.7% | ~19,700 / 22,505 |
| Fruit fly (drosophila) | 69.9% | ~10,000 / 14,310 |
| *C. elegans* (caenorhabditis) | 70.1% | ~15,500 / 22,113 |
| Corn (zea) | 65.2% | ~25,400 / 39,035 |

**Sources**: [notebooks/genelocs.ipynb:836-862](), [notebooks/genelocs.ipynb:842-845]()

---

## Species Coverage

The system supports 19 species with pre-generated location files:

```mermaid
graph TB
    subgraph "Mammalian Models"
        Human["homo_sapiens<br/>NCBITaxon:9606<br/>70,704 genes"]
        Mouse["mus_musculus<br/>NCBITaxon:10090<br/>35,937 genes"]
        Cow["bos_taurus<br/>NCBITaxon:9913<br/>22,372 genes"]
        Pig["sus_scrofa<br/>NCBITaxon:9823<br/>22,516 genes"]
        Horse["equus_caballus<br/>21,893 genes"]
        Cat["felis_catus<br/>19,866 genes"]
        Primates["Primates:<br/>macaca_mulatta (22,528)<br/>callithrix_jacchus (23,373)<br/>pan_troglodytes (22,505)"]
    end
    
    subgraph "Model Organisms"
        Fly["drosophila_melanogaster<br/>NCBITaxon:7227<br/>14,310 genes"]
        Worm["caenorhabditis_elegans<br/>NCBITaxon:6239<br/>22,113 genes"]
        Zebrafish["danio_rerio<br/>NCBITaxon:7955<br/>30,302 genes"]
        Chicken["gallus_gallus<br/>NCBITaxon:9031<br/>17,068 genes"]
    end
    
    subgraph "Plant Models"
        Arabidopsis["arabidopsis_thaliana<br/>NCBITaxon:3702<br/>27,655 genes"]
        Corn["zea_mays<br/>NCBITaxon:4577<br/>39,035 genes"]
        Tomato["solanum_lycopersicum<br/>33,925 genes"]
    end
    
    subgraph "Other Species"
        Others["oryctolagus_cuniculus<br/>ovis_aries<br/>heterocephalus_glaber_male<br/>panthera_tigris_altaica"]
    end
```

**Diagram: Species Coverage by Taxonomic Group**

**Sources**: [notebooks/genelocs.ipynb:56-75](), [notebooks/genelocs.ipynb:419-428]()

---

## File Organization

Gene location files are organized in a hierarchical structure:

```
data/main/gene_locs/
├── all_locs.parquet          # Combined file for all species (396,054 genes)
├── homo.parquet               # Human genes
├── mus.parquet                # Mouse genes
├── arabidopsis.parquet        # Arabidopsis genes
├── bos.parquet                # Cow genes
├── caenorhabditis.parquet     # C. elegans genes
├── callithrix.parquet         # Marmoset genes
├── danio.parquet              # Zebrafish genes
├── drosophila.parquet         # Fruit fly genes
├── equus.parquet              # Horse genes
├── felis_catus.parquet        # Cat genes
├── gallus.parquet             # Chicken genes
├── heterocephalus.parquet     # Naked mole-rat genes
├── macaca.parquet             # Rhesus macaque genes
├── oryctolagus.parquet        # Rabbit genes
├── ovis.parquet               # Sheep genes
├── pan.parquet                # Chimpanzee genes
├── panthera_tigris_altaica.parquet  # Tiger genes
├── solanum.parquet            # Tomato genes
├── sus.parquet                # Pig genes
└── zea.parquet                # Corn genes
```

### Combined Dataset Structure

The `all_locs.parquet` file concatenates all species-specific files with the `filename` column indicating species origin. This enables:
- Single file loading for multi-species training
- Efficient filtering by species during data loading
- Consistent positional encoding across species (position IDs are species-relative)

**Sources**: [notebooks/genelocs.ipynb:618-640](), [notebooks/genelocs.ipynb:870]()

---

## Model Configuration Integration

Gene location files are specified in model configuration YAML files via the `gene_pos_file` parameter:

```yaml
model:
  gene_pos_file: ./data/main/gene_locs/all_locs.parquet
  # ... other model parameters
```

The model loads gene locations during initialization and uses them to:

1. Create a position embedding layer that maps `pos` IDs to learned vectors
2. Add positional encodings to gene embeddings before transformer processing
3. Enable position-aware attention between genes

### Configuration Examples

**Base V2 Configuration** (multi-species training):
```yaml
model:
  gene_pos_file: ./data/main/gene_locs/all_locs.parquet
  d_model: 256
  nlayers: 8
  # Position embeddings added to gene embeddings
```

**Ablation Study Configuration** (experimental):
```yaml
model:
  gene_pos_file: ./data/main/biomart_pos.parquet
  # Alternative position encoding format for comparison
```

The position embeddings are trainable parameters that allow the model to learn meaningful representations of genomic proximity. Unlike fixed sinusoidal position encodings used in NLP transformers, gene positions represent physical chromosomal coordinates with biological significance for co-regulation and chromatin organization.

**Sources**: [config/base_v2.yml:50](), [config/ablation_study.yml:57]()

---

## Generation Workflow

To generate gene location files for a new species:

```mermaid
graph TB
    Import["Import Functions:<br/>- load_fasta_species()<br/>- get_locs()<br/>- run_command()"] --> LoadFASTA
    
    LoadFASTA["Load FASTA:<br/>file = load_fasta_species(<br/>  species='homo_sapiens',<br/>  load=['cdna']<br/>)"] --> Gunzip["Decompress:<br/>run_command(['gunzip', file])"]
    
    Gunzip --> Extract["Extract Locations:<br/>df = get_locs(file)"]
    
    Extract --> Parse["Parse FASTA headers:<br/>- chromosome:X:Y:Z:strand<br/>- primary_assembly:X:Y:Z:strand<br/>- scaffold:X:Y:Z:strand"]
    
    Parse --> Dedup["Handle duplicates:<br/>- Track gene IDs in set<br/>- Skip transcript variants<br/>- Keep first occurrence only"]
    
    Dedup --> Sort["Sort:<br/>df.sort_values(<br/>  by=['chrom', 'start']<br/>)"]
    
    Sort --> SetIndex["Set Index:<br/>df.set_index('name')"]
    
    SetIndex --> SaveSpecies["Save Species File:<br/>df.to_parquet(<br/>  'data/main/gene_locs/<species>.parquet'<br/>)"]
    
    SaveSpecies --> AddFilename["Add filename column:<br/>df['filename'] = species"]
    
    AddFilename --> Cluster["Apply Clustering:<br/>- Iterate sorted genes<br/>- Track prev_position, prev_chromosome<br/>- pos += 100 for new chrom<br/>- pos += 1 if distance > tolerance"]
    
    Cluster --> SaveFinal["Save with pos:<br/>df.to_parquet(<species>.parquet)"]
    
    SaveFinal --> Combine["Combine Species:<br/>locs = pd.concat(all_dfs)<br/>locs.to_parquet('all_locs.parquet')"]
```

**Diagram: Complete Gene Location Generation Workflow**

### Code Implementation

The generation process uses these key functions from [notebooks/genelocs.ipynb]():

- **`load_fasta_species(species, load=['cdna'])`**: Downloads FASTA files from Ensembl [notebooks/genelocs.ipynb:40]()
- **`get_locs(file)`**: Parses FASTA and extracts positions [notebooks/genelocs.ipynb:83-110]()
- **Clustering loop**: Generates `pos` field [notebooks/genelocs.ipynb:836-856]()

### Species-Specific Processing

Example workflow for adding a new species:

```python
# 1. Download and decompress
file = load_fasta_species(species="equus_caballus", load=["cdna"])
run_command(["gunzip", file[0]])

# 2. Extract locations
df = get_locs(file[0])

# 3. Add species identifier
df["filename"] = "equus"

# 4. Apply clustering algorithm
# (see clustering code in notebook)

# 5. Save species-specific file
df.to_parquet("../data/main/gene_locs/equus.parquet")
```

**Sources**: [notebooks/genelocs.ipynb:1046-1051](), [notebooks/genelocs.ipynb:419-428]()

---

## Position Encoding Characteristics

The clustered position IDs have several important properties:

### 1. Chromosome Boundaries
Each chromosome starts at `prev_pos + 100`, creating clear separation between chromosomes. This prevents the model from learning spurious relationships between the end of one chromosome and the start of another.

### 2. Local Proximity Preservation
Genes within the tolerance window (10kb or 2kb) share the same position ID, encoding the hypothesis that nearby genes may be co-regulated or share regulatory elements.

### 3. Genome Structure Encoding
The distribution of position IDs reflects:
- Gene density (fewer unique positions in gene-dense regions)
- Chromosome size (longer chromosomes have more position IDs)
- Genomic deserts (large position jumps for empty regions)

### 4. Cross-Species Consistency
Each species has independent position ID assignments starting from 0. This prevents position ID collision between species while allowing the model to learn species-specific genomic architectures.

**Sources**: [notebooks/genelocs.ipynb:842-856]()

---

## Integration with Data Pipeline

Gene locations integrate with other data pipeline components:

```mermaid
graph LR
    GeneVocab["Gene Vocabulary<br/>load_genes()"] --> Preprocessor
    GeneEmbs["Gene Embeddings<br/>ESM2/ESM3<br/>Protein sequences"] --> Preprocessor
    GeneLocs["Gene Locations<br/>all_locs.parquet<br/>Position clusters"] --> Preprocessor
    
    Preprocessor["Preprocessor<br/>Align gene vocab<br/>Filter & normalize"] --> Collator
    
    Collator["Collator<br/>Batch genes<br/>Encode positions"] --> ModelInput
    
    ModelInput["Model Input:<br/>- gene_pos (position IDs)<br/>- gene_emb (protein embeddings)<br/>- expression (counts)<br/>- metadata"] --> Transformer
    
    Transformer["scPRINT2 Transformer<br/>Position-aware attention"] --> Output
```

**Diagram: Gene Locations in the Complete Data Pipeline**

The Preprocessor component (see [4.2](#4.2)) aligns gene location data with the gene vocabulary and expression matrices. During collation, position IDs from the `pos` field are extracted and passed to the model as `gene_pos` tensors alongside gene embeddings and expression values.

**Sources**: [config/base_v2.yml:46-72]()

---

## Storage and Performance

### File Sizes
- Individual species files: 200 KB - 2 MB each
- Combined `all_locs.parquet`: ~12 MB for 396,054 genes across 19 species
- Parquet format provides efficient columnar compression

### Loading Performance
- Pandas `read_parquet()` loads full dataset in <1 second
- Species filtering via `df[df.filename == 'homo']` is instant with proper indexing
- Position lookup by gene ID is O(1) with index on gene name

### Memory Footprint
- Full dataset: ~50 MB in memory (uncompressed DataFrame)
- Position ID array: ~1.5 MB for 400k genes (int32)
- Minimal impact on training pipeline memory usage

**Sources**: [notebooks/genelocs.ipynb:870-871]()

---