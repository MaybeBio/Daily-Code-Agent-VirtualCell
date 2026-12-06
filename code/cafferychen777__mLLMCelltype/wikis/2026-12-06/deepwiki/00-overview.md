# Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [R/inst/extdata/Cat_Heart_markers.csv](R/inst/extdata/Cat_Heart_markers.csv)
- [README.md](README.md)
- [README_CN.md](README_CN.md)
- [README_DE.md](README_DE.md)
- [README_ES.md](README_ES.md)
- [README_FR.md](README_FR.md)
- [README_JP.md](README_JP.md)
- [README_KR.md](README_KR.md)
- [assets/mLLMCelltype_logo.png](assets/mLLMCelltype_logo.png)
- [images/mLLMCelltype_visualization.pdf](images/mLLMCelltype_visualization.pdf)
- [images/mLLMCelltype_visualization.png](images/mLLMCelltype_visualization.png)

</details>



mLLMCelltype is an iterative multi-LLM consensus framework for cell type annotation in single-cell RNA sequencing data. This document provides a technical overview of the system architecture, core components, and integration capabilities of the mLLMCelltype repository.

## Purpose and Scope

mLLMCelltype improves cell type annotation accuracy by leveraging the complementary strengths of multiple large language models (LLMs). Instead of relying on a single model's prediction, which may be prone to hallucinations or errors, mLLMCelltype orchestrates a structured deliberation process between multiple LLMs to reach consensus annotations. The framework provides transparent uncertainty quantification through metrics like consensus proportion and Shannon entropy.

For details on the consensus mechanism, see [Consensus Mechanism](#2.1).
For information about supported LLM providers, see [Provider Integration](#2.2).

Sources: [README.md:9-31](). [README.md:21-32]().

## System Architecture

mLLMCelltype implements a multi-LLM consensus approach in both R and Python, providing seamless integration with popular single-cell analysis frameworks (Seurat and Scanpy).

### High-Level Architecture

```mermaid
graph TD
    User(["User/Researcher"]) --> |Uses| Languages
    
    subgraph Languages["Language Interfaces"]
        R["R Implementation"]
        Python["Python Implementation"]
    end
    
    subgraph Core["mLLMCelltype Core"]
        ConsensusAnnotation["interactive_consensus_annotation"]
        PromptTemplates["Prompt Templates"]
        ProviderIntegration["get_provider/process_*"]
        UncertaintyMetrics["Consensus Proportion & Shannon Entropy"]
    end
    
    R --> Core
    Python --> Core
    
    Core --> |Queries| LLMs
    
    subgraph LLMs["LLM Services"]
        OpenAI["OpenAI"]
        Anthropic["Anthropic Claude"]
        Google["Google Gemini"]
        DeepSeek["DeepSeek"]
        Qwen["Alibaba Qwen"]
        Zhipu["Zhipu GLM"]
        MiniMax["MiniMax"]
        Stepfun["Stepfun"]
        XAI["X.AI Grok"]
        OpenRouter["OpenRouter"]
    end
    
    subgraph Integration["Analysis Ecosystem"]
        Seurat["Seurat"]
        Scanpy["Scanpy/AnnData"]
    end
    
    User --> Integration
    Integration --> |"FindAllMarkers()/rank_genes_groups()"| Languages
    Languages --> |"Returns annotations"| Integration
```

The architecture consists of:
1. **Language Interfaces**: Implementations in both R and Python
2. **Core Components**: Key functions like `interactive_consensus_annotation`, prompt templates, provider integration, and uncertainty metrics
3. **LLM Services**: Connections to multiple LLM providers
4. **Analysis Ecosystem Integration**: Seamless integration with Seurat (R) and Scanpy (Python)

Sources: [README.md:55-92](). [README.md:94-214]().

### Multi-LLM Consensus Approach

```mermaid
flowchart TD
    MarkerGenes["Marker Genes"] --> |"Input"| InteractiveConsensus["interactive_consensus_annotation()"]
    
    subgraph ConsensusProcess["Multi-LLM Consensus Process"]
        InteractiveConsensus --> InitialPredictions["annotate_cell_types() for each LLM"]
        InitialPredictions --> ConsensusCheck["Check Consensus"]
        ConsensusCheck --> IdentifyControversial["Identify Controversial Clusters"]
        IdentifyControversial --> |"No Controversy"| FinalAnnotations["Final Annotations"]
        IdentifyControversial --> |"Controversy Detected"| StructuredDeliberation["Structured Deliberation"]
        
        subgraph DeliberationProcess["Deliberation Process"]
            StructuredDeliberation --> Round1["Round 1: Share Initial Reasoning"]
            Round1 --> Round2["Round 2: Evaluate Evidence"]
            Round2 --> RoundN["Additional Rounds if Needed"]
            RoundN --> CheckConsensusAgain["Check Consensus Again"]
            CheckConsensusAgain --> |"Consensus Reached"| ResolvedAnnotations["Resolved Annotations"]
            CheckConsensusAgain --> |"Max Rounds Reached"| BestEffortAnnotations["Best Effort Annotations"]
        end
        
        ResolvedAnnotations --> FinalAnnotations
        BestEffortAnnotations --> FinalAnnotations
    end
    
    FinalAnnotations --> |"Calculate"| UncertaintyMetrics["Consensus Proportion and Shannon Entropy"]
    FinalAnnotations --> Results["Final Cell Type Annotations"]
```

The consensus process works as follows:
1. Multiple LLMs independently annotate cell clusters based on marker genes
2. The system checks for agreement between models
3. For controversial clusters, a structured deliberation process occurs where models share reasoning and evaluate evidence
4. Final annotations are produced with associated uncertainty metrics

Sources: [README.md:21-26](). [README.md:157-176](). [README.md:264-310]().

## Core Components

### Provider Integration System

mLLMCelltype connects to various LLM providers through a modular provider system, allowing seamless access to different models.

```mermaid
graph TD
    subgraph UserInterface["User Interface"]
        R_Interface["interactive_consensus_annotation (R)"]
        Python_Interface["interactive_consensus_annotation (Python)"]
    end
    
    subgraph ProviderSystem["Provider System"]
        GetProvider["get_provider()"]
        GetAPIKey["get_api_key()/load_api_key()"]
        
        subgraph ProviderFunctions["Provider-Specific Functions"]
            ProcessOpenAI["process_openai()"]
            ProcessAnthropic["process_anthropic()"]
            ProcessGoogle["process_gemini()"]
            ProcessDeepSeek["process_deepseek()"]
            ProcessQwen["process_qwen()"]
            ProcessStepfun["process_stepfun()"]
            ProcessZhipu["process_zhipu()"]
            ProcessMinimax["process_minimax()"]
            ProcessGrok["process_grok()"]
            ProcessOpenRouter["process_openrouter()"]
        end
    end
    
    R_Interface --> GetProvider
    Python_Interface --> GetProvider
    GetProvider --> ProviderFunctions
    R_Interface --> GetAPIKey
    Python_Interface --> GetAPIKey
    GetAPIKey --> ProviderFunctions
    
    subgraph ExternalServices["External LLM Services"]
        OpenAI["OpenAI API"]
        Anthropic["Anthropic API"]
        Google["Google API"]
        DeepSeek["DeepSeek API"]
        Qwen["Qwen API"]
        Stepfun["Stepfun API"]
        Zhipu["Zhipu API"]
        Minimax["Minimax API"]
        Grok["X.AI Grok API"]
        OpenRouter["OpenRouter API"]
    end
    
    ProcessOpenAI --> OpenAI
    ProcessAnthropic --> Anthropic
    ProcessGoogle --> Google
    ProcessDeepSeek --> DeepSeek
    ProcessQwen --> Qwen
    ProcessStepfun --> Stepfun
    ProcessZhipu --> Zhipu
    ProcessMinimax --> Minimax
    ProcessGrok --> Grok
    ProcessOpenRouter --> OpenRouter
    OpenRouter --> OpenAI
    OpenRouter --> Anthropic
    OpenRouter --> Google
```

Key features of the provider system:
1. **Model Selection**: The `get_provider()` function determines the appropriate provider for a given model name
2. **API Key Management**: Functions to retrieve and validate API keys for different providers
3. **Provider-Specific Processing**: Each provider has its own processing function (e.g., `process_openai()`, `process_anthropic()`)
4. **OpenRouter Integration**: Special provider that can access multiple LLM services through a single API

Sources: [README.md:80-92](). [README.md:147-156](). [README.md:258-263]().

### Language Implementation Comparison

mLLMCelltype maintains parallel implementations in both R and Python to accommodate different analysis workflows.

| Feature | R Implementation | Python Implementation |
|---------|------------------|----------------------|
| **Main Function** | `interactive_consensus_annotation()` | `interactive_consensus_annotation()` |
| **Single Model Function** | `annotate_cell_types()` | `annotate_clusters()` |
| **Analysis Integration** | Seurat Objects | AnnData Objects |
| **Input Types** | Seurat markers, CSV files | Dictionary, Scanpy results |
| **Caching** | Cache directory support | Cache utilities |
| **Logging** | Discussion logging | Logging module |

Both implementations share the same core consensus-building logic while providing language-specific interfaces appropriate for their ecosystems.

Sources: [README.md:94-214](). [README.md:216-414]().

## Supported LLM Providers

mLLMCelltype supports a wide range of LLM providers:

| Provider | Supported Models | API Key Environment Variable |
|----------|------------------|------------------------------|
| OpenAI | GPT-4o, GPT-4.1, GPT-4-turbo, etc. | `OPENAI_API_KEY` |
| Anthropic | Claude-3.7-Sonnet, Claude-3.5-Haiku, etc. | `ANTHROPIC_API_KEY` |
| Google | Gemini-2.0-Pro, Gemini-2.0-Flash, etc. | `GEMINI_API_KEY` |
| Alibaba | Qwen2.5-Max | `QWEN_API_KEY` |
| DeepSeek | DeepSeek-V3, DeepSeek-R1 | `DEEPSEEK_API_KEY` |
| Minimax | MiniMax-Text-01 | `MINIMAX_API_KEY` |
| Stepfun | Step-2-16K | `STEPFUN_API_KEY` |
| Zhipu | GLM-4 | `ZHIPU_API_KEY` |
| X.AI | Grok-3, Grok-3-mini | `GROK_API_KEY` |
| OpenRouter | Access to multiple models | `OPENROUTER_API_KEY` |

The system determines which provider to use based on the model name provided. OpenRouter offers a special capability to access models from multiple providers through a single API key.

Sources: [README.md:80-92](). [README.md:456-466]().

## Uncertainty Quantification

A key feature of mLLMCelltype is its transparent uncertainty quantification, which helps identify ambiguous cell populations that may require expert review.

The system provides two primary metrics:

1. **Consensus Proportion**: The proportion of LLMs that agree on the final cell type annotation for each cluster

2. **Shannon Entropy**: A measure of uncertainty in the distribution of predictions across different LLMs

These metrics are calculated during the consensus process and returned as part of the results, allowing researchers to visualize and assess the confidence in different annotations.

```mermaid
graph LR
    subgraph InputData["Input Data"]
        MarkerGenes["Marker Genes"]
    end
    
    subgraph mLLMProcess["mLLMCelltype Process"]
        LLMPredictions["Multiple LLM Predictions"]
        ConsensusBuilding["Consensus Building"]
        DeliberationProcess["Deliberation Process"]
    end
    
    subgraph Results["Results"]
        FinalAnnotations["Final Annotations"]
        UncertaintyMetrics["Uncertainty Metrics"]
    end
    
    subgraph Metrics["Uncertainty Metrics"]
        ConsensusProportion["Consensus Proportion"]
        ShannonEntropy["Shannon Entropy"]
    end
    
    MarkerGenes --> LLMPredictions
    LLMPredictions --> ConsensusBuilding
    ConsensusBuilding --> |"If controversial"| DeliberationProcess
    DeliberationProcess --> FinalAnnotations
    ConsensusBuilding --> |"If consensus"| FinalAnnotations
    FinalAnnotations --> UncertaintyMetrics
    UncertaintyMetrics --> ConsensusProportion
    UncertaintyMetrics --> ShannonEntropy
```

Sources: [README.md:23-25](). [README.md:176-186](). [README.md:300-309]().

## How to Get Started

For detailed usage examples, see the following sections in the README:

1. **Python Usage**: [README.md:94-214]()
2. **R Usage**: [README.md:216-414]()
3. **Using a Single LLM**: [README.md:536-594]()
4. **Comparing Different Models**: [README.md:596-641]()

Sources: [README.md:94-641]().

---