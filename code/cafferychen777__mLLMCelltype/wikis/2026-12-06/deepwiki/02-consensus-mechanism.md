# Consensus Mechanism

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [R/DESCRIPTION](R/DESCRIPTION)
- [R/NEWS.md](R/NEWS.md)
- [R/R/check_consensus.R](R/R/check_consensus.R)
- [R/R/consensus_annotation.R](R/R/consensus_annotation.R)
- [R/R/facilitate_cluster_discussion.R](R/R/facilitate_cluster_discussion.R)
- [R/R/print_consensus_summary.R](R/R/print_consensus_summary.R)
- [R/R/prompt_templates.R](R/R/prompt_templates.R)
- [R/man/check_consensus.Rd](R/man/check_consensus.Rd)
- [R/man/identify_controversial_clusters.Rd](R/man/identify_controversial_clusters.Rd)
- [R/man/interactive_consensus_annotation.Rd](R/man/interactive_consensus_annotation.Rd)
- [python/mllmcelltype/consensus.py](python/mllmcelltype/consensus.py)
- [python/mllmcelltype/functions.py](python/mllmcelltype/functions.py)
- [python/mllmcelltype/providers/openrouter.py](python/mllmcelltype/providers/openrouter.py)

</details>



This page documents the multi-LLM consensus mechanism that forms the core of mLLMCelltype's cell type annotation system. The consensus mechanism enables collaboration between multiple large language models (LLMs) to reach more accurate and reliable cell type annotations, particularly for challenging clusters.

## Overview

The mLLMCelltype consensus mechanism is designed to overcome the limitations of individual LLMs by implementing a structured deliberation process across multiple models. It uses a voting system followed by targeted discussions for controversial cases, mimicking how expert panels collaborate in scientific contexts.

```mermaid
flowchart TD
    subgraph "Consensus Annotation Workflow"
        A["Initial Voting"] --> B["Controversy Detection"]
        B -->|"Low Agreement"| C["Structured Deliberation"]
        B -->|"High Agreement"| E["Final Annotations"]
        C --> D["Consensus Check"]
        D -->|"Consensus Reached"| E
        D -->|"Max Rounds"| E
    end
```

Sources: [R/R/consensus_annotation.R:63-783](), [python/mllmcelltype/consensus.py:19-251]()

## Key Components and Metrics

The consensus mechanism relies on two key metrics to quantify agreement levels between models:

1. **Consensus Proportion**: The ratio of models supporting the majority prediction to the total number of models. Higher values indicate stronger agreement.

2. **Shannon Entropy**: A measure of uncertainty in the distribution of predictions. Lower values indicate more certainty and agreement.

These metrics work together to identify clusters requiring further discussion:

```mermaid
flowchart TD
    subgraph "Controversy Detection Logic"
        CP["Consensus Proportion"] -->|"< threshold"| Mark["Mark as Controversial"]
        E["Shannon Entropy"] -->|"> threshold"| Mark
        CP -->|"≥ threshold"| Accept["Accept Majority Prediction"]
        E -->|"≤ threshold"| Accept
    end
```

Sources: [R/R/consensus_annotation.R:130-298](), [R/R/check_consensus.R:10-326]()

### Default Thresholds

| Metric | Default Threshold | Description |
|--------|-------------------|-------------|
| Consensus Proportion | 0.7 | Clusters with consensus proportion below this value are controversial |
| Shannon Entropy | 1.0 | Clusters with entropy above this value are controversial |

Sources: [R/R/consensus_annotation.R:56-57](), [python/mllmcelltype/consensus.py:218-251]()

## Consensus Workflow Implementation

The consensus mechanism follows a defined workflow implemented in both R and Python:

```mermaid
sequenceDiagram
    participant User
    participant ICA as "interactive_consensus_annotation()"
    participant IP as "get_initial_predictions()"
    participant ICC as "identify_controversial_clusters()"
    participant PCC as "process_controversial_clusters()"
    participant FCD as "facilitate_cluster_discussion()"
    participant CC as "check_consensus()"
    
    User->>ICA: marker genes, models, parameters
    ICA->>IP: Request initial predictions
    IP-->>ICA: Individual model predictions
    ICA->>ICC: Analyze predictions
    ICC->>CC: Check agreement for each cluster
    CC-->>ICC: Consensus metrics
    ICC-->>ICA: Controversial clusters list
    ICA->>PCC: Process controversial clusters
    PCC->>FCD: Initiate structured discussion
    FCD->>CC: Check consensus after rounds
    CC-->>FCD: Updated consensus status
    FCD-->>PCC: Discussion logs & final annotations
    PCC-->>ICA: Resolved annotations
    ICA-->>User: Final annotations & discussion logs
```

Sources: [R/R/consensus_annotation.R:67-129](), [R/R/consensus_annotation.R:130-298](), [R/R/consensus_annotation.R:299-464](), [python/mllmcelltype/consensus.py:217-251]()

## Structured Deliberation Process

When consensus cannot be reached through initial voting, the system initiates a structured deliberation process that follows a formal argumentation structure:

```mermaid
flowchart TD
    subgraph "Deliberation Rounds"
        direction TB
        R1["Round 1: Initial Reasoning"] --> C1["Check Consensus"]
        C1 -->|"Consensus Not Reached"| R2["Round 2: Evidence Evaluation"]
        R2 --> C2["Check Consensus"]
        C2 -->|"Consensus Not Reached"| R3["Round 3: Final Deliberation"]
        R3 --> C3["Check Consensus"]
        
        C1 -->|"Consensus Reached"| F["Final Annotation"]
        C2 -->|"Consensus Reached"| F
        C3 --> F
    end
```

Sources: [R/R/facilitate_cluster_discussion.R:1-245](), [R/R/consensus_annotation.R:346-464]()

### Discussion Structure

Each model's response during deliberation follows the Toulmin argumentation model:

| Component | Description | Function in Discussion |
|-----------|-------------|------------------------|
| Claim | Explicit cell type prediction | Primary annotation response |
| Grounds | Specific marker genes supporting the claim | Evidence from input data |
| Warrant | Logical reasoning connecting grounds to claim | Interpretation of marker genes |
| Backing | Additional support for the warrant | Scientific knowledge |
| Qualifier | Conditions affecting claim certainty | Confidence level |
| Rebuttal | Acknowledgment of counter-arguments | Addressing other models' views |

Sources: [R/R/prompt_templates.R:194-245](), [R/R/prompt_templates.R:255-335]()

## Implementation Details

### Core Functions

The consensus mechanism is implemented through several key functions:

```mermaid
classDiagram
    class interactive_consensus_annotation {
        +Orchestrates consensus process
        +Handles controversial clusters
        +Returns final annotations
    }
    
    class check_consensus {
        +Evaluates model agreement
        +Calculates consensus metrics
        +Determines if consensus reached
    }
    
    class facilitate_cluster_discussion {
        +Manages deliberation process
        +Uses structured prompts
        +Collects model responses
    }
    
    class identify_controversial_clusters {
        +Analyzes initial predictions
        +Applies threshold criteria
        +Returns controversial cluster list
    }
    
    interactive_consensus_annotation --> identify_controversial_clusters
    interactive_consensus_annotation --> process_controversial_clusters
    process_controversial_clusters --> facilitate_cluster_discussion
    facilitate_cluster_discussion --> check_consensus
    identify_controversial_clusters --> check_consensus
```

Sources: [R/R/consensus_annotation.R:3-13](), [R/R/check_consensus.R:1-9](), [R/R/facilitate_cluster_discussion.R:1-7](), [R/R/consensus_annotation.R:130-136]()

### Prompt Templates

The mechanism relies on specialized prompt templates for different stages of the consensus process:

| Template Function | Purpose | Used By |
|-------------------|---------|---------|
| `create_consensus_check_prompt` | Generates prompts for analyzing prediction agreement | `check_consensus` |
| `create_initial_discussion_prompt` | Creates prompts for the first round of discussion | `facilitate_cluster_discussion` |
| `create_discussion_prompt` | Builds prompts for subsequent discussion rounds | `facilitate_cluster_discussion` |

Sources: [R/R/prompt_templates.R:147-185](), [R/R/prompt_templates.R:255-335](), [R/R/prompt_templates.R:194-245]()

## Algorithm Details

The consensus building algorithm performs these key steps:

1. **Phase 1: Initial Predictions**
   - Collect predictions from all specified LLMs
   - Process predictions through provider-specific functions

2. **Phase 2: Identify Controversial Clusters**
   - Calculate consensus proportion and entropy for each cluster
   - Mark clusters below threshold as controversial

3. **Phase 3: Structured Deliberation**
   - For each controversial cluster:
     - Round 1: Models share initial reasoning
     - Additional rounds: Models evaluate evidence and revise positions
     - Check consensus after each round
     - Terminate if consensus reached or max rounds completed

4. **Results Combination**
   - Combine final annotations from non-controversial and resolved controversial clusters
   - Include uncertainty metrics and discussion logs

Sources: [R/R/consensus_annotation.R:671-782](), [R/R/consensus_annotation.R:84-129](), [R/R/consensus_annotation.R:130-298](), [R/R/consensus_annotation.R:299-464](), [R/R/consensus_annotation.R:494-604]()

## Technical Implementation Comparison

The consensus mechanism is implemented in both R and Python with similar functionality:

| Feature | R Implementation | Python Implementation |
|---------|------------------|------------------------|
| Main function | `interactive_consensus_annotation` | `check_consensus` & `process_controversial_clusters` |
| Controversy detection | `identify_controversial_clusters` | `check_consensus` |
| Deliberation process | `facilitate_cluster_discussion` | `process_controversial_clusters` |
| Consensus checking | `check_consensus` | `check_consensus_with_llm` |
| Default consensus threshold | 0.7 | 0.6 |
| Default entropy threshold | 1.0 | 1.0 |
| Default max discussion rounds | 3 | 3 |

Sources: [R/R/consensus_annotation.R:63-783](), [python/mllmcelltype/consensus.py:19-251](), [python/mllmcelltype/consensus.py:254-492]()

## Consensus Checking Details

The consensus checking mechanism uses an LLM to evaluate semantic similarity between annotations:

```mermaid
flowchart TD
    P["Predictions from multiple models"] --> F["Format predictions for LLM"]
    F --> Q["Query 'consensus check' LLM"]
    Q --> E["Extract metrics from response"]
    E --> D["Determine consensus status"]
    
    subgraph "Extracted Metrics"
        M1["Consensus Reached (boolean)"]
        M2["Consensus Proportion (0-1)"]
        M3["Shannon Entropy (≥0)"]
        M4["Majority Prediction (text)"]
    end
    
    E --> M1
    E --> M2
    E --> M3
    E --> M4
```

Sources: [R/R/check_consensus.R:10-326](), [python/mllmcelltype/consensus.py:20-216]()

The consensus checking process includes fallback mechanisms to ensure robustness:

1. Tries multiple models in order of preference
2. Uses retry logic with exponential backoff
3. Handles parsing errors with fallback parsing strategies

Sources: [R/R/check_consensus.R:25-109](), [python/mllmcelltype/consensus.py:83-123]()

## Cache Management

The consensus mechanism implements caching to avoid redundant API calls:

1. Generates unique cache keys based on input data and models
2. Checks cache before initiating new discussions
3. Saves discussion results for future use

This improves performance and reduces API costs when running similar analyses.

Sources: [R/R/consensus_annotation.R:375-401](), [R/R/consensus_annotation.R:436-447]()

## Summary

The consensus mechanism in mLLMCelltype enables more reliable cell type annotation by leveraging multiple LLMs in a structured deliberation process. It employs:

1. Quantitative metrics (consensus proportion and entropy) to identify controversial clusters
2. A formal argumentation model for structured discussion
3. Multiple rounds of deliberation to resolve disagreements
4. Robust implementation with fallback strategies
5. Effective caching for performance optimization

This approach mimics human expert panels and produces more reliable annotations than any single model could achieve alone.

---