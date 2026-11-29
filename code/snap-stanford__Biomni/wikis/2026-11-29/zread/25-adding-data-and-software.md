

Extending Biomni with new data sources and software packages follows two parallel registries: the **data lake** (`data_lake_dict`) controls which datasets the agent can download and reference, while the **software environment** (`library_content_dict` plus installation scripts) controls which Python, R, and CLI capabilities the agent can execute. This page covers the contribution workflow for both surfaces — from verifying uniqueness and licensing, through registry edits and installation scripts, to the pull request requirements. For contributing Python tool *functions* themselves, see [Contributing New Tools](24-contributing-new-tools).

Sources: [CONTRIBUTION.md](/CONTRIBUTION.md#L36-L64)

## Extension Surfaces at a Glance

Biomni distinguishes three contribution pathways based on the nature of your addition. The critical routing decision for data is whether the source exposes a **web API** (becoming a query tool) or **not** (becoming a data lake file distributed via the release bucket); software always flows through the incremental installation scripts and the library description registry.

| Pathway | Primary edit | Secondary edit | PR artifact |
|---|---|---|---|
| Data **with** API | `query_XX` function in `biomni/tool/database.py` | Description in `biomni/tool/tool_description/database.py` | Function + test prompt |
| Data **without** API | Entry in `data_lake_dict` (`biomni/env_desc.py`) | Verified download link | Download link with redistribution rights |
| New software | Append to `biomni_env/new_software_{VERSION}.sh` | Entry in `library_content_dict` (`biomni/env_desc.py`) | Install script + no-conflict screenshot |

Sources: [CONTRIBUTION.md](/CONTRIBUTION.md#L36-L64)

The diagram below shows how each contribution propagates to a running agent: registry dictionaries are imported at agent initialization, data lake keys drive automatic S3 downloads, and library entries inform the agent about available execution capabilities.

```mermaid
flowchart TB
    subgraph Contribution["Your Contribution"]
        API["Data source<br/>with web API"]
        FILE["Data source<br/>without API"]
        SW["New software<br/>package"]
    end

    subgraph Registries["Registry Files"]
        DB["biomni/tool/database.py<br/>query_XX function"]
        DL["biomni/env_desc.py<br/>data_lake_dict"]
        LC["biomni/env_desc.py<br/>library_content_dict"]
        SH["biomni_env/new_software_VERSION.sh<br/>installation commands"]
    end

    subgraph Runtime["Agent Runtime (a1.py)"]
        INIT["A1.__init__ imports dicts"]
        S3["check_and_download_s3_files<br/>biomni-release.s3.amazonaws.com"]
        ENV["bioinformatics environment E1"]
    end

    API --> DB
    FILE --> DL
    SW --> SH
    SW --> LC

    DL --> INIT
    LC --> INIT
    DB --> INIT
    INIT --> S3 --> LAKE[("path/biomni_data/data_lake")]
    INIT --> ENV
```

Sources: [CONTRIBUTION.md](/CONTRIBUTION.md#L36-L64), [biomni/agent/a1.py](/biomni/agent/a1.py#L100-L113), [biomni/agent/a1.py](/biomni/agent/a1.py#L163-L193)

## Adding a Data Source with a Web API

When the data source exposes a web API, the contribution takes the form of an executable query function rather than a downloaded file. The workflow is: verify no overlap with existing data, implement a `query_XX` function in `biomni/tool/database.py` following the format of neighboring functions, and create the corresponding LLM-readable description in `biomni/tool/tool_description/database.py`. API-based tools benefit from a shared helper, `_query_llm_for_api`, which formats a system prompt with your API schema, invokes the configured LLM, and robustly extracts the JSON response.

```mermaid
flowchart LR
    A["Verify uniqueness<br/>vs. existing sources"] --> B["Implement query_XX()<br/>in tool/database.py"]
    B --> C["Add description entry<br/>in tool_description/database.py"]
    C --> D["Create a test prompt<br/>and verify agent behavior"]
    D --> E["Submit PR<br/>including test prompt"]
```

Sources: [CONTRIBUTION.md](/CONTRIBUTION.md#L36-L45), [CONTRIBUTION.md](/CONTRIBUTION.md#L33-L34), [biomni/tool/database.py](/biomni/tool/database.py#L36-L100)

## Adding a Data Source to the Data Lake

For sources without API access, you contribute a **download link** plus a registry entry. The entry format is deliberately minimal: a filename key mapped to a one-line natural-language description, as in `"DisGeNET.parquet": "Gene-disease associations from multiple sources."` These descriptions matter beyond documentation — at agent startup, the dictionary keys become the expected file list used to auto-download data into `<path>/biomni_data/data_lake` from the release bucket `https://biomni-release.s3.amazonaws.com`, so your key must exactly match the published filename.

```mermaid
flowchart TB
    A["1. Verify uniqueness"] --> B["2. Prepare download link<br/>with verified redistribution rights"]
    B --> C["3. Add entry to data_lake_dict<br/>in biomni/env_desc.py"]
    C --> D["4. Submit PR with link"]
    D --> E["After merge: file published<br/>to biomni-release S3 bucket"]
    E --> F["Users: A1 auto-downloads on init<br/>into path/biomni_data/data_lake"]
```

Sources: [CONTRIBUTION.md](/CONTRIBUTION.md#L45-L53), [biomni/env_desc.py](/biomni/env_desc.py#L1-L79), [biomni/agent/a1.py](/biomni/agent/a1.py#L163-L173)

The existing registry spans genomics (DepMap matrices, GTEx expression), interactomics (BioGRID-style PPI parquet files), drug data (BindingDB, Broad Repurposing Hub), variant resources (GeneBass, GWAS Catalog), and knowledge resources (GO-plus, HPO obographs, the precision-medicine knowledge graph `kg.csv`) — always check this list first to avoid duplicate contributions.

Sources: [biomni/env_desc.py](/biomni/env_desc.py#L2-L79)

## Licensing and Commercial Mode

Data contributions carry a licensing obligation: every non-API source requires **verified redistribution rights** before submission. Biomni enforces this distinction at runtime through a dual-registry design — the academic registry `env_desc.py` lists all datasets, while `env_desc_cm.py` (loaded when `commercial_mode=True`) comments out restricted entries with an explicit license annotation. Your data lake PR should therefore include a license statement sufficient for maintainers to classify it into the correct tier.

| Annotation pattern in `env_desc_cm.py` | Example datasets | Meaning |
|---|---|---|
| `# CC BY-NC-SA 4.0 - Non-commercial only` | DDInter family, DisGeNET, McPAS-TCR, miRTarBase | Excluded in commercial mode |
| `# Requires commercial license` | BindingDB, MSigDB gene sets, OMIM | Excluded in commercial mode |
| `# Proprietary - Requires license / permission` | Enamine REAL library, EveBio tables | Excluded in commercial mode |
| *(no annotation — unrestricted)* | DepMap, GTEx, GWAS Catalog, GeneBass | Included in both modes |

Sources: [CONTRIBUTION.md](/CONTRIBUTION.md#L48-L49), [biomni/env_desc_cm.py](/biomni/env_desc_cm.py#L1-L79), [biomni/config.py](/biomni/config.py#L43-L68)

The mode selection happens in `A1.__init__`: when `commercial_mode` is set (via constructor or the `BIOMNI_COMMERCIAL_MODE` environment variable), the agent imports dictionaries from `env_desc_cm` and prints `🏢 Commercial mode: Using commercial-licensed datasets only`; otherwise it uses the full academic registry.

Sources: [biomni/agent/a1.py](/biomni/agent/a1.py#L100-L113), [biomni/config.py](/biomni/config.py#L43-L68)

> [!TIP]
> When adding a non-commercial dataset, update **both** registries in the same PR: the active entry in `env_desc.py` and the commented-out, license-annotated entry in `env_desc_cm.py`. Keeping the files synchronized is what guarantees a commercial deployment never silently downloads restricted data.

## Adding New Software

Software contributions extend the agent's execution capabilities inside environment E1. The four-step workflow is: (1) test the package locally to confirm no conflicts with the existing environment, (2) append an installation script snippet to `biomni_env/new_software_{VERSION}.sh`, (3) register the package in `library_content_dict`, and (4) submit a PR that includes the installation script and a **screenshot demonstrating no environment conflicts**.

```mermaid
flowchart LR
    A["1. Test locally<br/>against existing E1"] --> B["2. Append install commands<br/>to new_software_VERSION.sh"]
    B --> C["3. Register in library_content_dict<br/>with type prefix + description"]
    C --> D["4. PR: script + conflict screenshot"]
    D --> E["Existing users upgrade via<br/>bash new_software_VERSION.sh"]
```

Sources: [CONTRIBUTION.md](/CONTRIBUTION.md#L55-L64)

Installation scripts accept any package manager the environment supports. The current release script (`v008`) illustrates all recognized patterns — plain `pip install`, pinned versions, Git-based installs, `uv pip install`, `uv tool install`, `conda install`, and system packages via `apt-get`/`brew`:

| Install pattern | Example from `new_software_v008.sh` |
|---|---|
| PyPI package | `pip install lazyslide` |
| Version-pinned dependency | `pip install "zarr>=2.0,<3.0"` |
| GitHub repository | `pip install "git+https://github.com/pylabrobot/pylabrobot.git"` |
| Specific PR ref | `pip install "git+https://github.com/YosefLab/popV.git@refs/pull/100/head"` |
| uv-managed install | `uv pip install transcriptformer` |
| uv tool | `uv tool install arc-state` |
| conda package | `conda install weasyprint` |
| System binary | `sudo apt-get install git-lfs` |

Sources: [biomni_env/new_software_v008.sh](/biomni_env/new_software_v008.sh#L1-L19), [CONTRIBUTION.md](/CONTRIBUTION.md#L57-L64)

The `library_content_dict` entry must use one of three **type prefixes** that tell the agent how the capability is invoked: `[Python Package]` for imports, `[R Package]` for subprocess-invoked R libraries, and `[CLI Tool]` for command-line executables. R and CLI entries embed an invocation hint directly in the description — for example, `ggplot2` documents `Use with subprocess.run(['Rscript', '-e', 'library(ggplot2); ...'])` and `samtools` documents `subprocess.run(['samtools', ...])` — because the agent uses these descriptions when composing execution plans.

| Prefix | Invocation model | Registry example |
|---|---|---|
| `[Python Package]` | Direct `import` in generated Python | `"scanpy": "[Python Package] A scalable toolkit for analyzing single-cell gene expression data..."` |
| `[R Package]` | `subprocess` + `Rscript` | `"DESeq2": "[R Package] Differential gene expression analysis... Use with subprocess.run(['Rscript', '-e', 'library(DESeq2); ...'])."` |
| `[CLI Tool]` | `subprocess.run([...])` binary call | `"bowtie2": "[CLI Tool] An ultrafast and memory-efficient tool for aligning sequencing reads..."` |

Sources: [biomni/env_desc.py](/biomni/env_desc.py#L82-L114), [biomni/env_desc.py](/biomni/env_desc.py#L173-L220)

## Choosing the Right Environment Path for Testing

Your local validation choice determines what you can test against. The full E1 environment via `setup.sh` (>10 hours, ≥30 GB disk, tested on Ubuntu 22.04 64-bit) contains everything, but existing users on the base install add only your new packages incrementally with the version script — which is precisely why the incremental script pattern exists.

| Setup option | Command | Scope | Footprint |
|---|---|---|---|
| Minimal base | `conda env create -f environment.yml` | Basic agent; you install your own software | Small |
| Full environment | `bash setup.sh` | Complete E1 with prompts for optional components | >10 h, ≥30 GB |
| Reduced (no R/CLI) | `conda env create -f fixed_env.yml` | Most Python packages only | ≥13 GB |
| Python 3.10 variant | `conda env create -f bio_env_py310.yml` | Copy-number analysis dependencies | Specialized |
| Incremental upgrade | `bash new_software_{VERSION}.sh` | Only the newest release's additions | Minutes |

Sources: [biomni_env/README.md](/biomni_env/README.md#L11-L38), [biomni_env/README.md](/biomni_env/README.md#L24-L28), [biomni_env/setup.sh](/biomni_env/setup.sh#L21-L34)

The `setup.sh` orchestrator provides the infrastructure your version scripts plug into: it validates conda/micromamba availability (falling back to a micromamba shim), exposes an interactive `install_env_file` function with optional-component prompting, supports a `NON_INTERACTIVE` mode for CI, and installs CLI tools into a configurable `biomni_tools` directory.

Sources: [biomni_env/setup.sh](/biomni_env/setup.sh#L21-L61), [biomni_env/setup.sh](/biomni_env/setup.sh#L63-L100)

## Validation Checklist and Troubleshooting

Before opening your PR, run through this checklist derived from the contribution requirements:

| Check | Applies to | How to verify |
|---|---|---|
| No overlap with existing data | All data | Search `data_lake_dict` keys and `database.py` functions |
| Redistribution rights verified | Non-API data | Include license statement in PR |
| License annotation added | Non-commercial data | Commented entry in `env_desc_cm.py` |
| Filename matches registry key | Non-API data | `check_and_download_s3_files` matches by exact key |
| No environment conflicts | Software | Local test + screenshot in PR |
| Type prefix present | Software | `[Python Package]` / `[R Package]` / `[CLI Tool]` |
| Invocation hint included | R / CLI software | `subprocess.run([...])` snippet in description |
| Test prompt provided | API data tools | Agent end-to-end behavior verified |

Sources: [CONTRIBUTION.md](/CONTRIBUTION.md#L36-L64), [biomni/env_desc_cm.py](/biomni/env_desc_cm.py#L4-L33)

Common failure modes and their root causes:

| Symptom | Likely cause | Fix |
|---|---|---|
| Data lake file never downloads locally | Key in `data_lake_dict` doesn't match published filename | Exact string match required against S3 object |
| Agent ignores your R/CLI package | Missing `[R Package]`/`[CLI Tool]` prefix or invocation hint | Rewrite description following `DESeq2`/`samtools` patterns |
| Commercial deployment sees restricted data | Entry missing from `env_desc_cm.py` exclusion list | Add annotated commented-out line |
| User upgrade fails after your script | Package conflicts with pinned deps (e.g., `zarr`) | Pin versions in your script as `v008` does for `zarr>=2.0,<3.0` |

Sources: [biomni/agent/a1.py](/biomni/agent/a1.py#L163-L173), [biomni/env_desc.py](/biomni/env_desc.py#L173-L220), [biomni_env/new_software_v008.sh](/biomni_env/new_software_v008.sh#L1-L19)

> [!TIP]
> The data lake download is **key-driven, not manifest-driven**: `expected_data_lake_files` defaults to `list(self.data_lake_dict.keys())` at agent init, so a typo in your filename key produces a silent 404 on download rather than an error at PR time — always diff your key against the exact published S3 filename.

## Submission Process

All pathways converge on the same Git workflow: fork the repository, create a feature branch from `main`, make changes following the guidelines above, test thoroughly, and submit a pull request with a clear description. The maintainers may request changes to ensure quality and consistency across the registry entries.

Sources: [CONTRIBUTION.md](/CONTRIBUTION.md#L111-L121)

## Related Pages

To place this workflow in the broader extension model: registering the *functions* that operate on your data or software is covered in [Contributing New Tools](24-contributing-new-tools); how the registries you edited surface to the agent at runtime is detailed in [Data Lake and Environment Catalog](18-data-lake-and-environment-catalog) and [Tool Registry and Descriptions](13-tool-registry-and-descriptions); the commercial-mode flag itself is part of [Configuration System Reference](20-configuration-system-reference). To continue extending Biomni, the natural next step is [Building Custom Benchmarks](26-building-custom-benchmarks).