

The Data Lake and Environment Catalog is the resource backbone of Biomni: a curated registry of biomedical datasets, software libraries, and CLI tools that the A1 agent can leverage at task time. This page explains how the catalog is **defined** (`biomni/env_desc.py`, `biomni/env_desc_cm.py`), how it is **materialized** onto disk (S3-backed data lake download), how the **conda software environment** is provisioned (`biomni_env/`), and how the catalog is **extended** over time. The agent itself, its reasoning loop, and its tool retrieval mechanics are covered in sibling pages — here we focus purely on the resources the agent draws from.

Sources: [env_desc.py](biomni/env_desc.py#L1-L2), [biomni_env/README.md](biomni_env/README.md#L1-L3)

## The Two-Part Resource Model

Biomni's resources are split along two orthogonal axes. The **data lake** holds curated datasets (interaction networks, gene expression matrices, drug-binding affinities, knowledge graphs), while the **software catalog** describes the Python packages, R packages, and CLI tools available in the execution environment. Both live as flat dictionaries — filename/description pairs — in a single module, which keeps the catalog human-readable and directly consumable by both the download pipeline and the LLM prompt builder. When the agent initializes, it loads these dictionaries, downloads any missing data lake files from a release bucket, and weaves the descriptions into its system prompt so the LLM knows exactly what resources exist.

```mermaid
flowchart LR
    subgraph Catalog["Catalog Definition (code)"]
        ED[env_desc.py<br/>Academic catalog]
        EC[env_desc_cm.py<br/>Commercial catalog]
    end
    subgraph Materialization["Materialization (runtime)"]
        S3[(biomni-release.s3<br/>.amazonaws.com)]
        DL[(path/biomni_data/data_lake)]
        CN[(biomni_env/ conda env<br/>biomni_e1)]
    end
    subgraph Consumption["Consumption"]
        SP[System Prompt<br/>resource descriptions]
        EX[Execution Sandbox<br/>Python / R / Bash]
    end
    ED -->|commercial_mode=False| SP
    EC -->|commercial_mode=True| SP
    ED -->|expected file list| S3
    S3 -->|check_and_download| DL
    DL --> EX
    CN --> EX
    SP --> EX
```

Sources: [env_desc.py](biomni/env_desc.py#L1-L79), [a1.py](biomni/agent/a1.py#L100-L113), [a1.py](biomni/agent/a1.py#L155-L173)

## The Data Lake Catalog

The data lake is defined as `data_lake_dict` in `biomni/env_desc.py` — a dictionary mapping **file names to natural-language descriptions**. The catalog contains roughly 77 datasets spanning the major biomedical data domains: protein–protein interaction networks (`affinity_capture-ms.parquet`, `two-hybrid.parquet`, `synthetic_lethality.parquet`), drug discovery resources (`BindingDB_All_202409.tsv`, Broad Repurposing Hub molecules), cancer dependency screens (five DepMap files), drug–drug interaction panels (eight DDInter splits), gene set collections (MSigDB C1–C8 plus Hallmark, MouseMine M1–MH), variant and GWAS resources (`gwas_catalog.pkl`, `variant_table.parquet`), and a large precision-medicine knowledge graph (`kg.csv` with 17,080 diseases and 4M+ relationships). Each description is written so that both a developer and an LLM can decide, at a glance, whether a dataset is relevant to a task.

Sources: [env_desc.py](biomni/env_desc.py#L2-L79)

The catalog deliberately covers heterogeneous storage formats — `.parquet` for tabular data, `.csv`/`.tsv` for exports, `.pkl` for preprocessed pickles, `.json`/`.obo` for ontologies (Gene Ontology Plus, Human Phenotype Ontology), and `.txt` for raw sequences and abstracts. This means tools and agent code must treat the data lake as format-diverse rather than assuming a single schema:

| Domain | Representative files | Format(s) |
|---|---|---|
| Protein interactions | `affinity_capture-ms.parquet`, `proximity_label-ms.parquet`, `two-hybrid.parquet` | parquet |
| Drug discovery | `BindingDB_All_202409.tsv`, `broad_repurposing_hub_*.parquet`, `enamine_cloud_library_smiles.pkl` | tsv / parquet / pkl |
| Cancer dependency | `DepMap_CRISPRGeneEffect.csv`, `DepMap_OmicsExpressionProteinCodingGenesTPMLogp1.csv` | csv |
| Gene sets / ontologies | `msigdb_human_*_geneset.parquet`, `go-plus.json`, `hp.obo` | parquet / json / obo |
| Knowledge graphs | `kg.csv`, `DisGeNET.parquet`, `omim.parquet` | csv / parquet |
| Genetic variants | `gwas_catalog.pkl`, `genebass_*_filtered.pkl`, `variant_table.parquet` | pkl / parquet |
| Single-cell & expression | `czi_census_datasets_v4.parquet`, `gtex_tissue_gene_tpm.parquet`, `marker_celltype.parquet` | parquet |
| Immune & miRNA | `McPAS-TCR.parquet`, `miRTarBase_*.parquet`, `miRDB_v6.0_results.parquet` | parquet / txt |

Sources: [env_desc.py](biomni/env_desc.py#L3-L78)

## The Software Library Catalog

Alongside the data lake, `library_content_dict` in the same file catalogs **every piece of software the environment provides**. The dictionary is organized into three tiers with explicit prefix markers: `[Python Package]` entries (biopython, scanpy, rdkit, openmm, cobra, cellpose, and dozens more, grouped by domain comments such as "Genomics & Variant Analysis" or "Structural Biology & Drug Discovery"), `[R Package]` entries (DESeq2, edgeR, limma, clusterProfiler, WGCNA, Seurat-adjacent Matrix), and `[CLI Tool]` entries (samtools, bwa, bowtie2, bedtools, macs2, plink/plink2, gcta64, iqtree2, vina). Crucially, the R and CLI descriptions embed **usage recipes** — e.g. R packages note `Use with subprocess.run(['Rscript', '-e', 'library(ggplot2); ...'])` and CLI tools note `Use with subprocess.run(['samtools', ...])` — because the agent's code executor invokes these through shell subprocesses rather than native Python APIs.

Sources: [env_desc.py](biomni/env_desc.py#L82-L100), [env_desc.py](biomni/env_desc.py#L173-L221)

## Licensing: Academic vs. Commercial Catalogs

Biomni ships **two parallel catalog files** with identical structure: `env_desc.py` (academic mode, all datasets) and `env_desc_cm.py` (commercial mode, licensed-safe subset). In the commercial variant, every restricted dataset is commented out and annotated with its license constraint — for example, the eight DDInter files and DisGeNET are marked `CC BY-NC-SA 4.0 - Non-commercial only`, MSigDB and OMIM are marked `Requires commercial license`, and the EveBio tables are marked `Proprietary - Requires permission`. The A1 agent selects between them at construction time: passing `commercial_mode=True` triggers `from biomni.env_desc_cm import ...` and prints `🏢 Commercial mode: Using commercial-licensed datasets only`, while the default prints `🎓 Academic mode: Using all datasets (including non-commercial)`. The mode also filters know-how documents, making licensing a first-class runtime concern rather than a documentation afterthought.

```mermaid
flowchart TD
    A["A1(path=..., commercial_mode=...)"] -->|"commercial_mode=True"| B["import env_desc_cm<br/>(licensed-safe subset)"]
    A -->|"commercial_mode=False (default)"| C["import env_desc<br/>(full catalog)"]
    B --> D["🏢 data_lake_dict + library_content_dict<br/>filtered know-how"]
    C --> E["🎓 data_lake_dict + library_content_dict<br/>full know-how"]
    D --> F["System prompt + S3 download list"]
    E --> F
```

Sources: [env_desc_cm.py](biomni/env_desc_cm.py#L1-L5), [env_desc_cm.py](biomni/env_desc_cm.py#L14-L22), [a1.py](biomni/agent/a1.py#L100-L113), [config.py](biomni/config.py#L43-L44)

The mode is configurable at three levels, following Biomni's standard precedence (explicit argument → environment variable → default):

| Layer | Mechanism | Default |
|---|---|---|
| Constructor | `A1(commercial_mode=True)` | `None` → falls through |
| Environment variable | `BIOMNI_COMMERCIAL_MODE=true` | unset |
| Global config | `BiomniConfig.commercial_mode` | `False` (academic) |
| Data location | `A1(path=...)` / `BIOMNI_PATH` / `BIOMNI_DATA_PATH` | `./data` |

Sources: [config.py](biomni/config.py#L31-L44), [config.py](biomni/config.py#L55-L70), [a1.py](biomni/agent/a1.py#L97-L98)

## Materialization: From Catalog to On-Disk Data Lake

The catalog is declarative; the actual files live in a public release bucket. During `A1.__init__`, the agent builds the directory layout `<path>/biomni_data/data_lake` and `<path>/biomni_data/benchmark`, then derives `expected_data_lake_files` directly from `list(self.data_lake_dict.keys())` — meaning **the catalog dictionary is the download manifest**. It calls `check_and_download_s3_files` against `https://biomni-release.s3.amazonaws.com` with `folder="data_lake"`, which checks for each expected file locally and fetches only the missing ones. A companion check verifies the benchmark folder contains its `hle` subdirectory; if not, the whole `benchmark` folder is pulled with an empty expected-files list. Passing an explicit `expected_data_lake_files` list skips downloading entirely — useful for offline deployments, though the agent warns that "Some tools may require datalake files to function properly."

```mermaid
sequenceDiagram
    participant U as Developer
    participant A as A1 Agent
    participant C as Catalog (env_desc)
    participant S3 as S3 Release Bucket
    participant D as Local Disk
    U->>A: A1(path="./data")
    A->>C: data_lake_dict.keys()
    C-->>A: 77 expected filenames
    A->>D: mkdir biomni_data/data_lake
    A->>S3: check_and_download_s3_files(...)
    S3-->>D: only missing files
    A->>D: verify benchmark/hle exists
    A->>A: inject catalog into system prompt
```

Sources: [a1.py](biomni/agent/a1.py#L149-L194), [utils.py](biomni/utils.py#L23-L44)

## The Conda Environment Catalog (`biomni_env/`)

The software half of the catalog is provisioned by the `biomni_env/` directory, which offers **four installation tiers** documented in its README. The full "E1" environment — created by `setup.sh` — takes over 10 hours and at least 30 GB of disk, installs QIIME2-style core bioinformatics tooling plus R packages plus standalone CLI binaries. The reduced `fixed_env.yml` (~13 GB) covers most Python-side packages without R or CLI tools, `environment.yml` gives the minimal agent-only base, and `bio_env_py310.yml` provides a dedicated Python 3.10 environment (`biomni_py310`) specifically for the copy-number analysis function. An incremental `new_software_v008.sh` upgrades an existing base install with the latest release's additions instead of rebuilding.

| Option | Command | Contents | Disk / Time | Env name |
|---|---|---|---|---|
| Minimal base | `conda env create -f environment.yml` | Agent runtime only | small | — |
| **Full E1** | `bash setup.sh` | Python + R + QIIME2-core + CLI tools | ≥30 GB, >10 hrs | `biomni_e1` |
| Reduced | `conda env create -f fixed_env.yml` | Most of environment.yml + bio_env.yml, no R/CLI | ≥13 GB | — |
| Py3.10 special | `conda env create -f bio_env_py310.yml` | Copy number purity/ploidy/focal-event stack | targeted | `biomni_py310` |
| Incremental upgrade | `bash new_software_v008.sh` | Adds new-release packages to existing env | delta | reuses existing |

Sources: [biomni_env/README.md](biomni_env/README.md#L11-L46), [biomni_env/README.md](biomni_env/README.md#L24-L28)

## Anatomy of `setup.sh`: The Six-Step Provisioning Pipeline

The `setup.sh` orchestrator is a straightforward but defensive pipeline. It verifies conda or micromamba is available (transparently aliasing `conda()` to `micromamba` if needed), then runs six sequential steps: (1) create the `biomni_e1` environment from `environment.yml`; (2) activate it; (3) layer in `bio_env.yml` (core bioinformatics tools including QIIME2) via `conda env update`; (4) layer in `r_packages.yml`; (5) run `install_r_packages.R` for CRAN packages not available as conda packages; (6) run `install_cli_tools.sh`, which installs standalone binaries into a user-chosen `BIOMNI_TOOLS_DIR` (default `./biomni_tools`). After step 6 it generates a `setup_path.sh` file that prepends `$TOOLS_DIR/bin` to `PATH` (with de-duplication of prior `biomni_tools/bin` entries), and finally smoke-tests that `plink2`, `gcta64`, and `iqtree2` resolve on `PATH`. Every step routes failures through `handle_error`, which either prompts interactively, honors `NON_INTERACTIVE` mode, or skips components flagged `optional`.

```mermaid
flowchart TD
    S0["Check conda / micromamba"] --> S1["1. conda env create -n biomni_e1<br/>-f environment.yml"]
    S1 --> S2["2. Activate biomni_e1"]
    S2 --> S3["3. conda env update -f bio_env.yml<br/>(core bioinformatics + QIIME2)"]
    S3 --> S4["4. conda env update -f r_packages.yml"]
    S4 --> S5["5. Rscript install_r_packages.R"]
    S5 --> S6["6. bash install_cli_tools.sh<br/>→ BIOMNI_TOOLS_DIR (default ./biomni_tools)"]
    S6 --> P["Generate setup_path.sh<br/>export PATH=TOOLS_DIR/bin:PATH"]
    P --> T["Smoke-test plink2 / gcta64 / iqtree2"]
```

Sources: [setup.sh](biomni_env/setup.sh#L151-L190), [setup.sh](biomni_env/setup.sh#L120-L149), [setup.sh](biomni_env/setup.sh#L200-L225)

The tiered YAML design is worth noting architecturally: each `install_env_file` call performs a `conda env update` into the *same* environment rather than creating isolated envs, so the catalog composes additively — `environment.yml` (base) + `bio_env.yml` (domain tools) + `r_packages.yml` (R) form one merged dependency graph, while CLI binaries deliberately stay outside conda for user-controlled placement. The environment also ships only minimal langchain provider packages (`langchain-openai`, `langchain-anthropic`, `langchain-ollama`); other providers such as AWS Bedrock or Google Gemini require manual `pip install` of the corresponding langchain integration package.

Sources: [setup.sh](biomni_env/setup.sh#L63-L91), [biomni_env/README.md](biomni_env/README.md#L58-L74)

## How the Catalog Reaches the Agent

The final connection is prompt-level. During system-prompt construction, the A1 agent formats every data lake entry and library entry through `self.data_lake_dict` / `self.library_content_dict` lookups — for each item it either uses an attached description or falls back to the catalog's description (`format_item_with_description(item, description)`), producing annotated resource lists (e.g. `📊` for data, `⚙️` for software, `🔧` for custom tools, `📚` for know-how docs) inside the base prompt that instructs the LLM it is "using an interactive coding environment equipped with a variety of tool functions, data, and softwares." This is why catalog descriptions matter beyond documentation: they are the agent's only perceptual interface to what its sandbox can touch. Users can also inject `custom_data` and `custom_software` items, which are enriched with catalog descriptions when they match known keys.

Sources: [a1.py](biomni/agent/a1.py#L997-L1085), [a1.py](biomni/agent/a1.py#L1098-L1143)

## Catalog Growth: The `PaperTaskExtractor` Curation Pipeline

The catalog is not static — `biomni/agent/env_collection.py` implements a `PaperTaskExtractor` agent that mines academic papers to identify candidates for catalog expansion. It chunks paper text (default 4,000 characters with 400 overlap) via a recursive text splitter, then applies an extremely selective two-stage LLM prompt: a chunk-analysis stage extracts only computational tasks that "appear in hundreds of papers" and are implementable with Python or Linux code (explicitly rejecting wet-lab procedures and vague names like "Statistical Analysis" in favor of specific protocols like "Two-way ANOVA with Tukey's Post-hoc Test using SciPy"), followed by a consolidation stage that merges chunk-level extractions into a JSON object with three lists — `tasks`, `databases`, and `software` — each with names, descriptions, usage notes, and paper-specific examples. This is the pipeline through which new data sources and software entries graduate from literature into `env_desc.py` and the `biomni_env/` installers.

```mermaid
flowchart LR
    P["Academic paper text"] --> S["RecursiveCharacterTextSplitter<br/>chunk_size=4000, overlap=400"]
    S --> E["Chunk-analysis prompt<br/>(extremely selective extraction)"]
    E --> CO["Consolidation prompt"]
    CO --> J["JSON: tasks / databases / software"]
    J --> K["Curated additions to<br/>env_desc.py + biomni_env/"]
```

Sources: [env_collection.py](biomni/agent/env_collection.py#L12-L39), [env_collection.py](biomni/agent/env_collection.py#L44-L78), [env_collection.py](biomni/agent/env_collection.py#L82-L134)

## Quick Reference: Catalog Surface Area

| Component | File | Role | Governing knob |
|---|---|---|---|
| Data lake descriptions | `biomni/env_desc.py` | Dataset manifest + prompt text | `commercial_mode` selects variant |
| Software descriptions | `biomni/env_desc.py` | Python/R/CLI manifest + usage recipes | same |
| Commercial variant | `biomni/env_desc_cm.py` | License-annotated subset | `A1(commercial_mode=True)` / `BIOMNI_COMMERCIAL_MODE` |
| Download executor | `biomni/utils.py` | S3 sync of missing files | `A1(path=...)`, `expected_data_lake_files` |
| Conda environment | `biomni_env/*.yml` + `setup.sh` | Software provisioning tiers | README options (a)–(d) |
| Catalog growth | `biomni/agent/env_collection.py` | Literature-mining curator | offline pipeline |

Sources: [env_desc.py](biomni/env_desc.py#L1-L2), [env_desc_cm.py](biomni/env_desc_cm.py#L1-L2), [a1.py](biomni/agent/a1.py#L100-L113), [setup.sh](biomni_env/setup.sh#L1-L4)

## Where to Go Next

The catalog feeds directly into several systems documented elsewhere: the know-how documents filtered alongside the catalog live in [Know-How Library Retrieval](19-know-how-library-retrieval); the environment variables and config knobs referenced here are fully enumerated in [Configuration System Reference](20-configuration-system-reference); how the retriever selects which of these tools reach a given task is covered in [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection); contributing a new dataset or software package follows the workflow in [Adding Data and Software](25-adding-data-and-software); and the benchmark data downloaded alongside the data lake is exercised in [Biomni-Eval1 Benchmark](22-biomni-eval1-benchmark).
