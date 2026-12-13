# Reference and RAG Agent

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/NAMESPACE](CASSIA_R/NAMESPACE)
- [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py](CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_R/inst/python/CASSIA/engine/tools_function.py](CASSIA_R/inst/python/CASSIA/engine/tools_function.py)
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)
- [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py)
- [CASSIA_python/README.md](CASSIA_python/README.md)
- [CASSIA_python/logo.png](CASSIA_python/logo.png)
- [CASSIA_python/logo2.png](CASSIA_python/logo2.png)

</details>



## Purpose and Scope

This document describes CASSIA's optional **Reference Agent** and **RAG (Retrieval-Augmented Generation)** system, which enhances cell type annotation with literature-based context for complex or ambiguous marker sets. The Reference Agent analyzes marker complexity, retrieves relevant scientific literature, and injects it into the annotation prompt when needed.

For the core annotation workflow without reference retrieval, see [Annotation Agent](#8.1). For iterative refinement of low-quality annotations, see [Annotation Boost Agent](#8.4). For assessing annotation reliability, see [Uncertainty Quantification](#8.5).

---

## Overview

The Reference Agent is an **optional** enhancement to CASSIA's annotation pipeline that addresses complex marker sets by retrieving and incorporating relevant scientific literature. Unlike the always-on multi-agent framework, the Reference Agent activates conditionally based on marker complexity assessment.

### Key Characteristics

| Feature | Description |
|---------|-------------|
| **Activation** | Optional, disabled by default (`use_reference=False`) |
| **Installation** | Requires separate package: `pip install CASSIA_rag` |
| **Trigger Mechanism** | Complexity score threshold (default: 40/100) |
| **Integration Point** | Injected into annotation prompt as additional context |
| **Complexity Assessment** | LLM-based or rule-based heuristics |
| **Output Enhancement** | Augments `additional_info` parameter with formatted references |

Sources: [CASSIA_python/README.md:1-66](), [CASSIA_python/CASSIA/engine/tools_function.py:258-416]()

---

## Architecture and Workflow

### Component Structure

```mermaid
graph TB
    subgraph "Entry Point"
        runCASSIA["runCASSIA()<br/>(tools_function.py:258)"]
    end
    
    subgraph "Reference Agent System"
        ReferenceAgent["ReferenceAgent<br/>(reference_agent.py)"]
        ComplexityAssessor["Complexity Assessment<br/>LLM or Rule-Based"]
        ReferenceRetrieval["Reference Retrieval<br/>Literature Database"]
        ReferenceFormatter["format_reference_for_prompt()<br/>(reference_agent.py)"]
    end
    
    subgraph "Decision Logic"
        CheckEnabled{"use_reference=True?"}
        CheckAvailable{"ReferenceAgent<br/>available?"}
        GetComplexity["get_reference_for_markers()<br/>(tools_function.py:383)"]
        CheckThreshold{"complexity_score >=<br/>reference_threshold?"}
    end
    
    subgraph "Annotation Pipeline"
        CoreAnalysis["_run_core_analysis()<br/>(tools_function.py:217)"]
        WithReference["Analysis with<br/>Reference Context"]
        WithoutReference["Standard Analysis"]
    end
    
    runCASSIA --> CheckEnabled
    CheckEnabled -->|False| WithoutReference
    CheckEnabled -->|True| CheckAvailable
    CheckAvailable -->|False| WithoutReference
    CheckAvailable -->|True| ReferenceAgent
    
    ReferenceAgent --> GetComplexity
    GetComplexity --> ComplexityAssessor
    ComplexityAssessor --> CheckThreshold
    
    CheckThreshold -->|Below| WithoutReference
    CheckThreshold -->|Above| ReferenceRetrieval
    ReferenceRetrieval --> ReferenceFormatter
    ReferenceFormatter --> WithReference
    
    WithReference --> CoreAnalysis
    WithoutReference --> CoreAnalysis
    
    CoreAnalysis --> Result["(result, history,<br/>reference_info)"]
```

**Workflow: Reference Agent Integration in runCASSIA**

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:258-416]()

---

### Import and Availability Detection

The Reference Agent is loaded with graceful fallback if not installed:

```mermaid
graph LR
    Import1["Try: CASSIA.agents.reference_agent"]
    Import2["Try: ..agents.reference_agent"]
    Import3["Try: reference_agent"]
    Fallback["ReferenceAgent = None<br/>get_reference_content = None<br/>format_reference_for_prompt = None"]
    
    Import1 -->|ImportError| Import2
    Import2 -->|ImportError| Import3
    Import3 -->|ImportError| Fallback
    Import1 -->|Success| Available["Reference Agent Available"]
    Import2 -->|Success| Available
    Import3 -->|Success| Available
```

**Import Cascade: Graceful Degradation When CASSIA_rag Not Installed**

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:106-118]()

---

## Complexity Assessment and Decision Logic

### Triggering Criteria

The Reference Agent uses a **complexity score** (0-100) to determine if literature context would improve annotation quality. Two assessment modes are available:

| Mode | Description | Controlled By |
|------|-------------|---------------|
| **LLM-based** | Fast model analyzes markers and assigns complexity score | `skip_reference_llm=False` (default) |
| **Rule-based** | Heuristic scoring based on marker ambiguity patterns | `skip_reference_llm=True` |

### Complexity Score Calculation

```mermaid
stateDiagram-v2
    [*] --> CheckMode
    
    CheckMode --> LLMAssessment: skip_reference_llm=False
    CheckMode --> RuleBasedAssessment: skip_reference_llm=True
    
    state LLMAssessment {
        [*] --> CallFastModel
        CallFastModel --> AnalyzeMarkers: marker_list[:20]
        AnalyzeMarkers --> GenerateScore: 0-100 scale
        GenerateScore --> PreliminaryType: Estimate cell type
        PreliminaryType --> [*]
    }
    
    state RuleBasedAssessment {
        [*] --> CheckPatterns
        CheckPatterns --> UncommonGenes: Low overlap with known markers
        CheckPatterns --> MixedSignals: Contradictory marker profiles
        CheckPatterns --> RareTypes: Uncommon cell type signatures
        UncommonGenes --> AggregateScore
        MixedSignals --> AggregateScore
        RareTypes --> AggregateScore
        AggregateScore --> [*]
    }
    
    LLMAssessment --> CompareThreshold
    RuleBasedAssessment --> CompareThreshold
    
    CompareThreshold --> UseReference: score >= reference_threshold
    CompareThreshold --> SkipReference: score < reference_threshold
    
    UseReference --> RetrieveLiterature
    SkipReference --> StandardAnnotation
    
    RetrieveLiterature --> [*]
    StandardAnnotation --> [*]
```

**State Machine: Complexity Assessment and Reference Decision**

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:376-416]()

---

## Configuration Parameters

### Reference Agent Parameters in runCASSIA

The `runCASSIA()` function accepts the following reference-related parameters:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `use_reference` | `bool` | `False` | Enable/disable reference retrieval |
| `reference_threshold` | `float` | `40` | Complexity score threshold (0-100) for triggering reference |
| `reference_provider` | `str` | `None` | Provider for complexity assessment (inherits from `provider` if None) |
| `reference_model` | `str` | `None` | Model for complexity assessment (uses fast model if None) |
| `skip_reference_llm` | `bool` | `False` | Use rule-based assessment instead of LLM |
| `verbose` | `bool` | `False` | Print reference retrieval diagnostics |

### Parameter Usage Examples

```python
# Enable reference with default settings (threshold=40)
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=markers,
    tissue="brain",
    species="human",
    use_reference=True
)

# Higher threshold - only use reference for very complex cases
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=markers,
    tissue="pancreas",
    species="mouse",
    use_reference=True,
    reference_threshold=60,  # More conservative
    verbose=True
)

# Use different provider for reference assessment
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=markers,
    tissue="liver",
    species="human",
    provider="openrouter",
    model="anthropic/claude-sonnet-4.5",
    use_reference=True,
    reference_provider="openai",  # Use OpenAI for complexity check
    reference_model="gpt-4o-mini"  # Fast, cheap model
)

# Rule-based assessment (no extra LLM call)
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=markers,
    tissue="heart",
    species="human",
    use_reference=True,
    skip_reference_llm=True  # Heuristic-based complexity scoring
)
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:258-309]()

---

## Reference Agent Integration Flow

### Detailed Execution Sequence

```mermaid
sequenceDiagram
    participant User
    participant runCASSIA
    participant Validator
    participant RefAgent as ReferenceAgent
    participant LLM as FastModel
    participant LitDB as Literature Database
    participant CorePipeline as _run_core_analysis

    User->>runCASSIA: runCASSIA(use_reference=True, markers, tissue)
    
    runCASSIA->>runCASSIA: Initialize reference_info dict
    
    alt use_reference=False
        runCASSIA->>CorePipeline: Standard analysis (no reference)
        runCASSIA-->>User: (result, history, reference_info)
    else use_reference=True
        
        alt ReferenceAgent not available
            runCASSIA->>runCASSIA: Set reason="Reference agent not available"
            runCASSIA->>CorePipeline: Standard analysis
            runCASSIA-->>User: (result, history, reference_info)
        else ReferenceAgent available
            
            runCASSIA->>RefAgent: Initialize(provider, model)
            runCASSIA->>RefAgent: get_reference_for_markers(markers[:20], tissue, species)
            
            alt skip_reference_llm=False
                RefAgent->>LLM: Analyze complexity (markers, tissue, species)
                LLM-->>RefAgent: {complexity_score, preliminary_type}
            else skip_reference_llm=True
                RefAgent->>RefAgent: Rule-based complexity scoring
            end
            
            RefAgent->>RefAgent: Check if complexity_score >= threshold
            
            alt score < threshold
                RefAgent-->>runCASSIA: {should_use_reference=False, reasoning}
                runCASSIA->>CorePipeline: Standard analysis
            else score >= threshold
                RefAgent->>LitDB: Retrieve references(preliminary_type, markers)
                LitDB-->>RefAgent: Reference documents
                RefAgent->>RefAgent: format_reference_for_prompt()
                RefAgent-->>runCASSIA: {should_use_reference=True, content, references_used}
                
                runCASSIA->>runCASSIA: Combine additional_info + reference_content
                runCASSIA->>CorePipeline: Analysis with reference context
            end
            
            CorePipeline-->>runCASSIA: (result, history)
            runCASSIA->>runCASSIA: Populate reference_info metadata
            runCASSIA-->>User: (result, history, reference_info)
        end
    end
```

**Sequence Diagram: Complete Reference Agent Execution Flow**

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:356-416]()

---

## Output and Metadata

### Reference Info Dictionary

The `reference_info` dictionary is always returned as the third element of the tuple from `runCASSIA()`:

```python
reference_info = {
    "reference_used": bool,           # Whether reference was retrieved and used
    "complexity_score": float | None, # 0-100 complexity score (None if not assessed)
    "preliminary_cell_type": str | None,  # Initial cell type estimate
    "cell_type_range": list,          # Possible cell type categories considered
    "references_used": list,          # List of reference document IDs/titles
    "reason": str                     # Human-readable explanation of decision
}
```

### Example Reference Info States

```python
# Reference disabled
reference_info = {
    "reference_used": False,
    "complexity_score": None,
    "preliminary_cell_type": None,
    "cell_type_range": [],
    "references_used": [],
    "reason": "Reference disabled (use_reference=False)"
}

# Reference not needed (below threshold)
reference_info = {
    "reference_used": False,
    "complexity_score": 28.5,
    "preliminary_cell_type": "T cell",
    "cell_type_range": ["CD4+ T cell", "CD8+ T cell", "Regulatory T cell"],
    "references_used": [],
    "reason": "Complexity score below threshold (28.5 < 40.0)"
}

# Reference retrieved and used
reference_info = {
    "reference_used": True,
    "complexity_score": 67.3,
    "preliminary_cell_type": "Rare hepatocyte subtype",
    "cell_type_range": ["Hepatocyte", "Periportal hepatocyte", "Pericentral hepatocyte"],
    "references_used": ["Smith_2023_Nature", "Jones_2022_Cell"],
    "reason": "High complexity; retrieved 2 references for rare hepatocyte markers"
}
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:346-416]()

---

## Usage Patterns and Best Practices

### When to Enable Reference Retrieval

```mermaid
graph TD
    Start[Start Annotation Task]
    
    Start --> CheckDataset{Dataset Type?}
    
    CheckDataset -->|Well-studied tissue<br/>Clear markers| NoRef["use_reference=False<br/>Faster, sufficient context"]
    CheckDataset -->|Novel tissue<br/>Ambiguous markers| YesRef["use_reference=True<br/>Literature context helpful"]
    CheckDataset -->|Mixed complexity| Threshold["use_reference=True<br/>Adjust reference_threshold"]
    
    YesRef --> CheckResources{Computation/Cost<br/>Constraints?}
    
    CheckResources -->|Tight budget| SkipLLM["skip_reference_llm=True<br/>Rule-based assessment"]
    CheckResources -->|No constraints| LLMBased["skip_reference_llm=False<br/>LLM-based assessment"]
    
    Threshold --> SetThreshold["Set appropriate threshold:<br/>30-40: Liberal (more references)<br/>50-60: Conservative (fewer)"]
    
    NoRef --> Execute[Execute Analysis]
    SkipLLM --> Execute
    LLMBased --> Execute
    SetThreshold --> Execute
    
    Execute --> Review[Review reference_info]
```

**Decision Tree: When to Use Reference Agent**

### Threshold Tuning Guidelines

| Threshold Range | Reference Frequency | Use Case |
|----------------|---------------------|----------|
| **20-30** | High (aggressive) | Novel organisms, rare cell types, exploratory research |
| **35-45** | Moderate (default) | Standard complex tissues (brain, immune, tumor) |
| **50-70** | Low (conservative) | Well-studied tissues, cost-sensitive applications |
| **75-100** | Very rare | Emergency fallback only for extremely ambiguous cases |

### Integration with Other Agents

The Reference Agent can be combined with other optional agents:

```python
# Reference + Uncertainty Quantification
results = {}
for i in range(5):
    result, history, ref_info = CASSIA.runCASSIA(
        marker_list=markers,
        tissue="brain",
        species="mouse",
        use_reference=True,
        reference_threshold=45,
        temperature=0.3  # Non-zero temp for variability
    )
    results[i] = (result, ref_info)

# Analyze consistency
ref_used_count = sum(1 for r in results.values() if r[1]["reference_used"])
print(f"Reference used in {ref_used_count}/5 iterations")

# Reference + Annotation Boost (manual workflow)
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=markers,
    tissue="liver",
    species="human",
    use_reference=True
)

# If quality is low, boost it
if result['quality_score'] < 75:
    boosted = CASSIA.runCASSIA_annotationboost(
        marker=marker_dataframe,
        major_cluster_info=f"{ref_info['preliminary_cell_type']} cluster in liver",
        output_name="boosted_with_ref",
        conversation_history=history
    )
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:258-416]()

---

## Reference Formatting and Injection

### How References Augment the Prompt

The reference content is injected into the annotation pipeline by augmenting the `additional_info` parameter:

```mermaid
graph LR
    subgraph "Input Processing"
        UserInfo["User-provided<br/>additional_info"]
        RefContent["Reference Content<br/>(formatted)"]
    end
    
    subgraph "Reference Formatting"
        RefRaw["Raw Literature<br/>Documents"]
        Formatter["format_reference_for_prompt()"]
        RefRaw --> Formatter
        Formatter --> RefContent
    end
    
    subgraph "Prompt Construction"
        Combiner["Combine:<br/>additional_info + references"]
        UserInfo --> Combiner
        RefContent --> Combiner
        Combiner --> CombinedInfo["Combined Context"]
    end
    
    subgraph "Annotation Pipeline"
        CombinedInfo --> AnnotationPrompt["Annotation Agent Prompt"]
        AnnotationPrompt --> LLM["LLM Call"]
        LLM --> Result["Annotation Result"]
    end
```

**Data Flow: Reference Content Integration into Annotation Prompt**

### Example Reference-Augmented Prompt Structure

When references are used, the annotation prompt includes additional context:

```
You are an expert biologist specializing in cell type annotation...

Tissue: pancreas
Species: human
Markers: INS, GCG, SST, PPY, GHRL, ...

[User-provided additional_info]
Patient is diabetic, islet cells expected.

[Reference-injected context]
## Relevant Literature Context

Based on complexity analysis (score: 72.5), the following references were retrieved:

**Reference 1: Pancreatic Endocrine Cell Heterogeneity (Smith et al., 2023)**
- Key finding: Novel PPY+ epsilon cell population distinct from PP cells
- Markers: PPY high, GHRL moderate, proinsulin low
- Location: Primarily in pancreatic head, rare in body/tail

**Reference 2: Islet Cell Subtype Classification (Jones et al., 2022)**
- Delta cell subtypes: SST+/RBP4+ vs SST+/RBP4-
- Alpha cell heterogeneity: GCG+ populations with varying ARX expression

Preliminary cell type estimate: Rare epsilon cell or delta cell subtype

Please analyze the provided markers and determine the most likely cell type(s)...
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:395-416]()

---

## Implementation Details

### ReferenceAgent Class Interface

While the full implementation is in the separate `CASSIA_rag` package, the interface used by `runCASSIA` is:

```python
class ReferenceAgent:
    def __init__(self, provider: str, model: Optional[str] = None):
        """
        Initialize Reference Agent.
        
        Args:
            provider: LLM provider for complexity assessment
            model: Model for complexity assessment (defaults to fast model)
        """
        pass
    
    def get_reference_for_markers(
        self,
        markers: List[str],
        tissue: str,
        species: str,
        threshold: float = 40.0,
        skip_llm: bool = False
    ) -> Dict[str, Any]:
        """
        Analyze markers and retrieve references if needed.
        
        Returns:
            {
                "should_use_reference": bool,
                "complexity_score": float,
                "preliminary_cell_type": str,
                "cell_type_range": List[str],
                "content": str,  # Formatted reference text
                "references_used": List[str],
                "reasoning": str
            }
        """
        pass
```

### Helper Functions

```python
def format_reference_for_prompt(ref_result: Dict) -> str:
    """
    Format reference retrieval result for injection into annotation prompt.
    
    Args:
        ref_result: Dictionary returned by get_reference_for_markers()
    
    Returns:
        Formatted string with markdown-styled reference content
    """
    pass

def get_reference_content(markers: List[str], cell_type: str) -> Dict:
    """
    Lower-level function to retrieve raw reference documents.
    
    Args:
        markers: List of marker gene symbols
        cell_type: Preliminary cell type estimate
    
    Returns:
        Dictionary with raw reference documents and metadata
    """
    pass
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:106-118]()

---

## Error Handling and Fallbacks

### Graceful Degradation

The Reference Agent system is designed with multiple fallback layers:

```mermaid
graph TD
    Start["runCASSIA() called<br/>with use_reference=True"]
    
    Start --> Check1{"CASSIA_rag<br/>installed?"}
    Check1 -->|No| Fallback1["Log warning<br/>ReferenceAgent = None"]
    Check1 -->|Yes| Check2{"Provider API<br/>key valid?"}
    
    Fallback1 --> Standard1["Run standard analysis"]
    
    Check2 -->|No| Fallback2["Skip reference<br/>reference_info: 'API key missing'"]
    Check2 -->|Yes| Check3{"Complexity<br/>assessment<br/>succeeds?"}
    
    Fallback2 --> Standard2["Run standard analysis"]
    
    Check3 -->|No| Fallback3["Use rule-based<br/>fallback scoring"]
    Check3 -->|Yes| Check4{"Score >=<br/>threshold?"}
    
    Fallback3 --> Check4
    
    Check4 -->|No| Standard3["Run standard analysis<br/>reference_info: 'Below threshold'"]
    Check4 -->|Yes| Check5{"Literature<br/>retrieval<br/>succeeds?"}
    
    Check5 -->|No| Fallback4["Log warning<br/>reference_info: 'Retrieval failed'"]
    Check5 -->|Yes| Success["Augmented analysis<br/>with references"]
    
    Fallback4 --> Standard4["Run standard analysis"]
    
    Standard1 --> Result["Return result"]
    Standard2 --> Result
    Standard3 --> Result
    Standard4 --> Result
    Success --> Result
```

**Fault Tolerance: Reference Agent Fallback Cascade**

### Error Messages in reference_info

All failure modes populate the `reference_info["reason"]` field with actionable diagnostics:

| Scenario | reference_info["reason"] | reference_used |
|----------|--------------------------|----------------|
| Feature disabled | `"Reference disabled (use_reference=False)"` | `False` |
| Package not installed | `"Reference agent not available"` | `False` |
| API key missing | `"API key not found for provider: openai"` | `False` |
| Below threshold | `"Complexity score below threshold (35.2 < 40.0)"` | `False` |
| Retrieval failure | `"Reference retrieval failed: connection timeout"` | `False` |
| No matching literature | `"No relevant references found for markers"` | `False` |
| Success | `"High complexity; retrieved 2 references for..."` | `True` |

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:346-416]()

---

## Performance Considerations

### Computational Cost

| Component | Estimated Cost | When Incurred |
|-----------|---------------|---------------|
| **Complexity Assessment (LLM)** | ~1-2K tokens | Every time `use_reference=True` and `skip_reference_llm=False` |
| **Complexity Assessment (Rule-based)** | 0 tokens | Every time `skip_reference_llm=True` |
| **Literature Retrieval** | 0 tokens (database lookup) | Only when score >= threshold |
| **Reference Formatting** | 0 tokens (text processing) | Only when references retrieved |
| **Augmented Annotation** | +500-2K tokens | Only when references injected into prompt |

### Optimization Strategies

```python
# Strategy 1: Use rule-based assessment (no extra LLM call)
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=markers,
    tissue="brain",
    species="mouse",
    use_reference=True,
    skip_reference_llm=True  # Save ~1-2K tokens per cluster
)

# Strategy 2: Higher threshold (fewer references triggered)
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=markers,
    tissue="liver",
    species="human",
    use_reference=True,
    reference_threshold=60  # More conservative
)

# Strategy 3: Cheap fast model for complexity assessment
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=markers,
    tissue="kidney",
    species="rat",
    provider="openrouter",
    model="anthropic/claude-sonnet-4.5",  # Expensive for annotation
    use_reference=True,
    reference_provider="openai",
    reference_model="gpt-4o-mini"  # Cheap for complexity check
)
```

### Batch Processing with Reference

When using `runCASSIA_batch()` with reference enabled, complexity is assessed for **each cluster independently**:

```python
# Batch with reference (each cluster gets separate assessment)
CASSIA.runCASSIA_batch(
    marker=marker_df,  # 20 clusters
    output_name="batch_with_ref",
    tissue="brain",
    species="mouse",
    use_reference=True,
    reference_threshold=45,
    max_workers=5
)
# Cost: 20 complexity assessments + N reference retrievals (where N <= 20)
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:258-416]()

---

## Installation and Setup

### Package Installation

The Reference Agent requires the separate `CASSIA_rag` package:

```bash
# Install core CASSIA
pip install CASSIA

# Install RAG extension
pip install CASSIA_rag
```

### Verifying Installation

```python
import CASSIA

# Check if Reference Agent is available
try:
    from CASSIA.agents.reference_agent import ReferenceAgent
    print("✓ Reference Agent available")
except ImportError:
    print("✗ Reference Agent not available - install CASSIA_rag")

# Test reference functionality
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=["CD3D", "CD4", "IL7R"],
    tissue="blood",
    species="human",
    use_reference=True,
    verbose=True
)

print(f"Reference used: {ref_info['reference_used']}")
print(f"Reason: {ref_info['reason']}")
```

Sources: [CASSIA_python/README.md:1-66]()

---

## Comparison with Other Agents

### Reference Agent vs. Annotation Boost Agent

While both enhance annotation quality, they serve different purposes:

| Aspect | Reference Agent | Annotation Boost Agent |
|--------|----------------|------------------------|
| **Trigger** | Complexity threshold | Low quality score |
| **Mechanism** | Literature retrieval | Iterative hypothesis testing |
| **Timing** | Before initial annotation | After scoring (Stage 4) |
| **Input** | Marker list only | Full annotation history |
| **Cost** | 1 complexity check + references | Multiple LLM iterations |
| **Use Case** | Novel/rare cell types | Ambiguous markers, refinement |
| **Can Combine** | Yes - reference first, boost if needed | Yes - sequential application |

### Combined Workflow Example

```python
# Step 1: Try reference-enhanced annotation
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=markers,
    tissue="pancreas",
    species="human",
    use_reference=True,
    reference_threshold=40
)

print(f"Reference used: {ref_info['reference_used']}")
print(f"Preliminary type: {ref_info['preliminary_cell_type']}")

# Step 2: If still low quality, apply annotation boost
# (Would typically be done in runCASSIA_pipeline with score_threshold)
if result.get('quality_score', 100) < 75:
    print("Quality below threshold, applying annotation boost...")
    boosted = CASSIA.runCASSIA_annotationboost(
        marker=marker_df,
        major_cluster_info=f"{ref_info['preliminary_cell_type']} cluster",
        output_name="boosted_result",
        conversation_history=history,
        search_strategy="depth_first"
    )
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:258-416](), [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:1-95]()

---

## Summary

The Reference Agent provides **intelligent, threshold-based literature retrieval** to enhance CASSIA's cell type annotation for complex marker sets. Key takeaways:

1. **Optional Feature**: Requires `CASSIA_rag` package and explicit enabling (`use_reference=True`)
2. **Complexity-Driven**: Uses LLM or rule-based assessment to determine if references would help
3. **Graceful Fallback**: Multiple layers of error handling ensure analysis proceeds even if reference retrieval fails
4. **Cost Control**: Configurable threshold and assessment mode allow fine-tuning of computational expense
5. **Pipeline Integration**: Seamlessly augments annotation prompt without disrupting core multi-agent workflow
6. **Metadata Rich**: Returns detailed `reference_info` for transparency and diagnostics

For routine analysis of well-studied tissues, the Reference Agent may not be necessary. For novel organisms, rare cell types, or ambiguous marker profiles, it provides valuable literature-grounded context that can improve annotation accuracy and confidence.

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:258-416](), [CASSIA_python/README.md:1-66]()

---