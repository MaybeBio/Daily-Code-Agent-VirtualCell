

CASSIA (Collaborative Agent System for Single-cell Interpretable Annotation) is a sophisticated computational tool that enhances cell type annotation using multi-agent Large Language Models (LLMs). Published in Nature Communications [CITATION.cff](CITATION.cff#L1-L28), CASSIA leverages the reasoning capabilities of modern LLMs to automate and interpret the complex task of annotating single-cell RNA sequencing data with unprecedented accuracy and explainability. The project provides both Python and R interfaces, offering flexibility for researchers with different programming preferences while maintaining a unified underlying architecture that orchestrates multiple specialized agents to deliver comprehensive, validated cell type annotations.

![CASSIA Logo](https://github.com/ElliotXie/CASSIA/blob/main/docs/finallogo.png?raw=true)

Sources: [docs/README.md](docs/README.md#L1-L10), [CITATION.cff](CITATION.cff#L1-L28)

## What is CASSIA?

CASSIA represents a paradigm shift in single-cell annotation by employing a **multi-agent architecture** where different LLM agents work collaboratively to perform annotation, validation, quality scoring, and reporting. Unlike traditional methods that rely on reference databases or simple marker matching, CASSIA uses the extensive biological knowledge embedded in LLMs to reason about gene expression patterns, validate annotations through cross-checking mechanisms, and provide interpretable explanations for each annotation decision. The system supports both reference-free annotation (using only marker genes) and reference-based workflows (incorporating external cell atlases), making it versatile for various research scenarios across human, mouse, and non-model organisms [CASSIA_python/README.md](CASSIA_python/README.md#L1-L15).

The tool is designed with a strong emphasis on **interpretability and quality control**. Every annotation is accompanied by confidence scores (0-100), detailed reasoning explanations, and marker validation information. This transparency allows researchers to understand not just what cell type was assigned, but also the biological rationale behind the decision. Furthermore, CASSIA includes advanced features like AnnotationBoost for iterative deep analysis of difficult clusters, uncertainty quantification through multiple runs, and automatic merging of hierarchical annotations to handle subclustering scenarios [docs/README.md](docs/README.md#L70-L85).

> [!TIP]
> Multi-agent orchestration enables CASSIA to decompose the complex annotation task into specialized subtasks: one agent focuses on biological reasoning, another validates consistency, a third formats outputs, and additional agents handle quality scoring and reporting. This separation of concerns improves both accuracy and interpretability.

## Key Features

CASSIA offers a comprehensive suite of features designed to address the challenges of modern single-cell analysis:

| Feature Category | Key Capabilities | Benefit |
|---|---|---|
| **Core Annotation** | Reference-free annotation using marker genes, parallel batch processing, tissue and species context awareness | Fast, scalable annotation without requiring reference datasets |
| **Multi-Agent System** | Specialized agents for annotation, validation, formatting, quality scoring, and reporting | Improved accuracy through cross-validation and specialized expertise |
| **Quality Control** | Confidence scores (0-100), optional consensus scoring, coupling validators (v0/v1/v2) | Quantitative reliability assessment for each annotation |
| **Advanced Agents** | AnnotationBoost (iterative refinement), subclustering support, RAG integration, uncertainty quantification | Handles complex scenarios and ambiguous cell types |
| **LLM Provider Support** | OpenAI, Anthropic, OpenRouter, custom OpenAI-compatible APIs, local models (Ollama, LM Studio) | Flexibility in model selection and deployment options |
| **Report Generation** | HTML reports with reasoning and marker validation, batch reports, score index pages | Comprehensive documentation of annotation decisions |
| **Integration** | Seurat compatibility (`add_cassia_to_seurat`), Scanpy support, cross-platform (R and Python) | Seamless workflow integration into existing pipelines |
| **Customization** | Model aliases, custom system prompts, reasoning token configuration, provider defaults | Tailored behavior for specific research needs |

Sources: [CASSIA_python/README.md](CASSIA_python/README.md#L16-L30), [CASSIA_R/README.md](CASSIA_R/README.md#L28-L38), [Test/README.md](Test/README.md#L36-L70)

## Architecture Overview

CASSIA's architecture is built around a **modular multi-agent framework** that orchestrates the entire annotation workflow through specialized components working in concert. The system leverages a unified Agent class that maintains conversation history and supports reasoning tokens for compatible models, providing a consistent interface across different LLM providers [CASSIA_python/CASSIA/engine/main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L18-L24). At the core of the architecture is the pipeline module, which coordinates the execution of various agents and manages the flow of data from marker input to final report generation [CASSIA_python/CASSIA/pipeline/pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L1-L7).

The system architecture can be visualized as follows:

```mermaid
flowchart TB
    subgraph InputLayer["Input Layer"]
        M1[Marker Data<br/>Seurat/Scanpy output]
        M2[Context<br/>Tissue/Species]
        M3[Configuration<br/>Model/Provider/Settings]
    end
    
    subgraph AgentLayer["Agent Layer"]
        A1[Annotation Agent<br/>Biological reasoning]
        A2[Coupling Validator<br/>Consistency checks]
        A3[Formatting Agent<br/>Output standardization]
        A4[Quality Scoring Agent<br/>Confidence assessment]
        A5[AnnotationBoost<br/>Iterative refinement]
        A6[Reference Agent<br/>RAG integration]
    end
    
    subgraph CoreLayer["Core Layer"]
        C1[Agent Class<br/>Unified LLM interface]
        C2[LLM Utils<br/>Provider abstraction]
        C3[Validation<br/>Input/output checking]
        C4[Marker Utils<br/>Gene processing]
    end
    
    subgraph OutputLayer["Output Layer"]
        O1[Annotation Results<br/>CSV/JSON]
        O2[Quality Scores<br/>0-100 scale]
        O3[HTML Reports<br/>Detailed reasoning]
        O4[Merged Annotations<br/>Hierarchical structure]
    end
    
    subgraph ProviderLayer["Provider Layer"]
        P1[OpenAI]
        P2[Anthropic]
        P3[OpenRouter]
        P4[Custom APIs]
        P5[Local LLMs]
    end
    
    InputLayer --> AgentLayer
    AgentLayer --> CoreLayer
    CoreLayer --> ProviderLayer
    ProviderLayer --> CoreLayer
    CoreLayer --> OutputLayer
    
    style InputLayer fill:#e1f5ff
    style AgentLayer fill:#fff4e1
    style CoreLayer fill:#e8f5e9
    style OutputLayer fill:#fce4ec
    style ProviderLayer fill:#f3e5f5
```

The architecture demonstrates CASSIA's **layered design**, where each layer has distinct responsibilities. The input layer accepts marker data from popular single-cell analysis tools (Seurat's `FindAllMarkers` or Scanpy's `tl.rank_genes_groups`), along with tissue and species context information. The agent layer contains specialized agents that perform specific tasks: the annotation agent performs biological reasoning using gene marker information, the coupling validator ensures consistency across annotations, and the formatting agent standardizes outputs. Additional optional agents like AnnotationBoost and the reference agent provide advanced capabilities for difficult cases and reference-based workflows [CASSIA_python/CASSIA/engine/main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L148-L190).

At the core layer, the Agent class provides a unified interface to all LLM providers through the `call_llm` function, abstracting away provider-specific differences and supporting advanced features like reasoning tokens for models that support them [CASSIA_python/CASSIA/core/llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py). The provider layer supports multiple LLM services including OpenAI, Anthropic, OpenRouter, custom OpenAI-compatible APIs, and local models, giving researchers flexibility in choosing models based on accuracy, cost, or privacy requirements. Finally, the output layer produces comprehensive results including annotations with confidence scores, detailed HTML reports explaining the reasoning, and merged annotations for hierarchical cell type structures [CASSIA_python/CASSIA/__init__.py](CASSIA_python/CASSIA/__init__.py#L78-L120).

> [!TIP]
> The coupling validator pattern is a key architectural innovation that uses a separate LLM agent to validate annotations produced by the primary annotation agent, catching inconsistencies and hallucinations before they reach the final output. This cross-validation mechanism significantly improves annotation reliability.

## Project Structure

The CASSIA repository is organized into distinct components supporting both Python and R workflows:

```
CASSIA/
├── CASSIA_R/                    # R package implementation
│   ├── R/                       # R wrapper functions using reticulate
│   │   ├── annotator.R         # Main annotation functions
│   │   ├── data.R              # Data loading utilities
│   │   ├── merge_annotations.R # Annotation merging
│   │   ├── model_settings.R   # Model configuration
│   │   └── utils.R             # Helper functions
│   ├── man/                    # R documentation
│   └── tests/                  # R test suite
│
├── CASSIA_python/              # Python package (core implementation)
│   ├── CASSIA/                 # Main package
│   │   ├── agents/             # Specialized agent modules
│   │   │   ├── annotation_boost/
│   │   │   ├── merging/
│   │   │   ├── reference_agent/
│   │   │   ├── subclustering/
│   │   │   └── uncertainty/
│   │   ├── core/               # Core utilities
│   │   │   ├── llm_utils.py   # Unified LLM interface
│   │   │   ├── model_settings.py
│   │   │   ├── validation.py
│   │   │   └── marker_utils.py
│   │   ├── engine/             # Main execution engine
│   │   │   ├── main_function_code.py
│   │   │   └── tools_function.py
│   │   ├── pipeline/           # Workflow orchestration
│   │   │   └── pipeline.py
│   │   ├── evaluation/         # Quality scoring
│   │   ├── reports/            # Report generation
│   │   └── comparison/         # Multi-model comparison
│   └── setup.py               # Package configuration
│
├── CASSIA_example/             # Tutorial examples
│   ├── Benchmark/              # Benchmarking results
│   └── CASSIA_tutorial_final.Rmd
│
├── Test/                       # Comprehensive test suite
│   ├── 01_single_annotation/
│   ├── 02_batch_annotation/
│   ├── 03_validator_comparison/
│   ├── ... (more test categories)
│   └── shared/                 # Shared test utilities
│
├── code4paper/                 # Code for publication figures
├── docs/                       # Documentation
└── CITATION.cff                # Publication citation
```

Sources: [get_repo_structure output](#), [CASSIA_python/setup.py](CASSIA_python/setup.py#L1-L43), [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L1-L20)

## Supported Languages and Platforms

CASSIA provides dual-language support with a **Python core implementation** and an **R wrapper interface**, ensuring compatibility with different computational biology workflows:

| Language | Implementation | Key Functions | Integration |
|---|---|---|---|
| **Python** | Native implementation with full feature access | `runCASSIA_batch()`, `runCASSIA_pipeline()`, `runCASSIA_annotationboost()` | Direct API access, maximum customization |
| **R** | Wrapper using reticulate to call Python backend | `runCASSIA_batch()`, `runCASSIA_pipeline()`, `loadExampleMarkers()` | Seamless Seurat integration, familiar R syntax |

The R package uses `reticulate` to interface with the Python implementation, automatically setting up the Python environment when loaded [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L1-L10). This dual-language approach allows researchers to use CASSIA within their preferred ecosystem—Python users can leverage the full power of the native implementation with direct access to all modules, while R users can integrate CASSIA into existing Seurat workflows with minimal code changes. The package also includes automatic Python environment detection and setup utilities to simplify installation [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L20-L65).

For data format compatibility, CASSIA supports markers from both **Seurat** (`FindAllMarkers` output) and **Scanpy** (`tl.rank_genes_groups` output), with automatic processing of different input formats [CASSIA_python/CASSIA/core/marker_utils.py](CASSIA_python/CASSIA/core/marker_utils.py). This flexibility ensures that researchers using either analysis platform can seamlessly integrate CASSIA into their pipelines without extensive data transformation.

## Quick Introduction to Core Functions

CASSIA provides several high-level functions designed to simplify common annotation workflows:

### Batch Annotation
The `runCASSIA_batch()` function performs parallel annotation of multiple clusters, making it ideal for processing entire single-cell datasets efficiently:

```r
# R example
runCASSIA_batch(
    marker = markers_unprocessed,
    output_name = "cassia_results",
    tissue = "Large Intestine",
    species = "Human",
    model = "anthropic/claude-sonnet-4.5",
    provider = "openrouter",
    max_workers = 4
)
```

```python
# Python example
CASSIA.runCASSIA_batch(
    marker=unprocessed_markers,
    output_name="cassia_results",
    tissue="large intestine",
    species="human",
    model="anthropic/claude-sonnet-4.5",
    provider="openrouter",
    max_workers=4
)
```

### Pipeline Workflow
For comprehensive analysis including quality scoring and iterative refinement, `runCASSIA_pipeline()` orchestrates the entire workflow from annotation to report generation:

```r
runCASSIA_pipeline(
    output_file_name = "FastAnalysisResults",
    tissue = "large intestine",
    species = "human",
    marker = markers_unprocessed,
    max_workers = 6,
    annotation_model = "openai/gpt-4o-2024-11-20",
    annotation_provider = "openrouter",
    score_model = "anthropic/claude-3.5-sonnet",
    score_provider = "openrouter",
    score_threshold = 75,
    annotationboost_model = "anthropic/claude-3.5-sonnet",
    annotationboost_provider = "openrouter"
)
```

Sources: [docs/README.md](docs/README.md#L60-L70), [CASSIA_example/CASSIA_tutorial_final.Rmd](CASSIA_example/CASSIA_tutorial_final.Rmd#L50-L65), [CASSIA_python/CASSIA/pipeline/pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L16-L49)

## Model Selection and Performance

CASSIA supports a wide range of LLM models through multiple providers, with **fuzzy model aliases** enabling easy selection without remembering exact names [CASSIA_python/CASSIA/data/model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L1-L50). The system is tested and benchmarked against leading models, providing recommendations based on accuracy, cost, and speed:

| Use Case | Recommended Model | Provider | Characteristics |
|---|---|---|---|
| **Best Performance** | `anthropic/claude-sonnet-4.5` or `openai/gpt-5.1` | OpenRouter | Highest annotation accuracy, strong reasoning |
| **Balanced Option** | `openai/gpt-4o` or `claude-sonnet-4.5` | Direct/OpenRouter | Good accuracy at reasonable cost |
| **Cost-Effective** | `google/gemini-2.5-flash` | OpenRouter | Low cost with competitive accuracy |
| **Local/Privacy** | `gpt-oss:20b` | Ollama | Zero API cost, data stays local |
| **Advanced Reasoning** | `claude-opus-4-5` | Anthropic | Best for complex, ambiguous cases |

The benchmark results show that **LLaMA4 Maverick, Gemini 2.5 Flash, and DeepSeekV3** are among the top performers offering an excellent balance of accuracy and cost—nearly free for high-throughput analysis [docs/README.md](docs/README.md#L75-L85). For local deployment scenarios requiring data privacy or zero API costs, CASSIA supports open-source models through Ollama or LM Studio, requiring only a local endpoint URL instead of an API key [docs/README.md](docs/README.md#L40-L48).

## Getting Started Path

For beginners, we recommend a structured progression through the documentation to build understanding gradually:

1. **Quick Start**: Begin with [Quick Start](2-quick-start) for a hands-on introduction with example data and minimal configuration
2. **Installation**: Follow [Installing CASSIA (R and Python)](3-installing-cassia-r-and-python) to set up the development environment for your preferred language
3. **API Keys**: Configure providers with [Setting Up API Keys and Providers](4-setting-up-api-keys-and-providers)—only one key needed, with OpenRouter recommended for maximum model access
4. **Core Architecture**: Understand the system design with [Multi-Agent System Architecture](6-multi-agent-system-architecture) to learn how different agents collaborate
5. **Batch Processing**: Learn parallel annotation with [runCASSIA_batch: Parallel Cluster Annotation](10-runcassia_batch-parallel-cluster-annotation)
6. **Quality Control**: Implement reliability assessment with [Quality Scoring with Confidence Metrics](15-quality-scoring-with-confidence-metrics)
7. **Advanced Features**: Explore optional agents through [AnnotationBoost: Iterative Deep Analysis](19-annotationboost-iterative-deep-analysis) and [Subclustering and Multi-Level Annotation](21-subclustering-and-multi-level-annotation)

For users who prefer a graphical interface, CASSIA offers a **Web UI** at [cassia.bio](https://cassia.bio/) providing core features online. However, for the full range of advanced capabilities including batch processing, AnnotationBoost, and uncertainty quantification, we recommend using the Python or R package [docs/README.md](docs/README.md#L1-L5).

## Additional Resources

CASSIA is supported by comprehensive documentation and community resources:

- **Complete Documentation**: [docs.cassia.bio](https://docs.cassia.bio/en) for detailed vignettes and API reference
- **LLM Benchmark**: [sc-llm-benchmark.com](https://sc-llm-benchmark.com/methods/cassia) comparing LLM performance on single-cell annotation tasks
- **Publication**: Nature Communications paper describing the methodology and validation results [CITATION.cff](CITATION.cff#L15-L19)
- **Test Suite**: Extensive test collection in [Test/](Test/) with examples covering all major features
- **Examples**: Tutorial notebooks and examples in [CASSIA_example/](CASSIA_example/)
- **Source Code**: Full implementation on GitHub with modular architecture for exploration and contribution

For questions or assistance, contact the development team at xie227@wisc.edu or open an issue on GitHub [docs/README.md](docs/README.md#L165-L170).