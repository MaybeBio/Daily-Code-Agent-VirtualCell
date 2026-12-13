

The Reference Agent provides intelligent, context-aware document retrieval for cell type annotation tasks. It uses a **two-step ReAct workflow** where the LLM first assesses annotation complexity, then selectively retrieves expert-curated reference content only when needed. This approach optimizes both accuracy and cost by avoiding unnecessary API calls for clear, unambiguous marker sets.

The Reference Agent integrates seamlessly into CASSIA's batch annotation pipeline through the `use_reference` parameter, automatically injecting relevant domain knowledge into annotation prompts while maintaining full transparency about which references were consulted and why.

Sources: [reference_agent.py](CASSIA_python/CASSIA/agents/reference_agent/reference_agent.py#L1-L200), [complexity_scorer.py](CASSIA_python/CASSIA/agents/reference_agent/complexity_scorer.py#L1-L100)

## Two-Step ReAct Architecture

The Reference Agent implements a cognitive workflow that mirrors expert human annotation practices: first evaluate the difficulty of the task, then seek reference information if the markers are ambiguous or complex. This architecture reduces LLM API costs by ~40-60% while maintaining high annotation accuracy for both straightforward and challenging cell types.

```mermaid
flowchart LR
    A[Input: Marker Genes] --> B[Step 1: Complexity Assessment]
    
    subgraph B ["Step 1: LLM Assessment (No Router)"]
        B1[Analyze Top 20 Markers]
        B2[Identify Preliminary Cell Type]
        B3[Rate Complexity 0-100]
        B4{Requires Reference?}
    end
    
    B4 -->|No| C[Direct Annotation<br/>No Reference Needed]
    B4 -->|Yes| D[Step 2: Reference Selection]
    
    subgraph D ["Step 2: Router-Aware Selection"]
        D1[Load Reference Router]
        D2[LLM Selects 1-3 References]
        D3[Extract Relevant Sections]
    end
    
    D --> E[Inject Reference into Prompt]
    E --> F[Annotation with Context]
    
    C --> G[Output with Reference Stats]
    F --> G
```

The two-step process is orchestrated through the `assess_complexity()` function in `complexity_scorer.py`, which calls `assess_complexity_step1()` first (without router visibility), then conditionally calls `select_references_step2()` (with router visibility) only when the LLM determines reference retrieval is beneficial.

Sources: [complexity_scorer.py](CASSIA_python/CASSIA/agents/reference_agent/complexity_scorer.py#L350-L421), [reference_agent.py](CASSIA_python/CASSIA/agents/reference_agent/reference_agent.py#L100-L190)

## Core Components

The Reference Agent module consists of four tightly integrated components that work together to provide intelligent reference retrieval:

| Component | File | Primary Responsibility | Key Functions |
|-----------|------|----------------------|---------------|
| **ReferenceAgent** | `reference_agent.py` | Main orchestrator and entry point | `get_reference_for_markers()`, `format_reference_for_prompt()` |
| **Complexity Scorer** | `complexity_scorer.py` | Two-step LLM-based assessment | `assess_complexity_step1()`, `select_references_step2()` |
| **Reference Selector** | `reference_selector.py` | Metadata-based scoring and ranking | `select_references()`, `_score_indexed_references()` |
| **Section Extractor** | `section_extractor.py` | Content extraction from markdown files | `extract_sections()`, `get_section_by_path()` |
| **Utilities** | `utils.py` | File loading and index management | `get_references_dir()`, `load_reference_index()` |

The `ReferenceAgent` class provides a clean Python API for programmatic access, while the module-level functions (`get_reference_content()`, `format_reference_for_prompt()`) offer convenient wrappers for common use cases.

Sources: [__init__.py](CASSIA_python/CASSIA/agents/reference_agent/__init__.py#L1-L25), [reference_agent.py](CASSIA_python/CASSIA/agents/reference_agent/reference_agent.py#L40-L120)

## Step 1: Complexity Assessment

The first LLM call analyzes marker genes to determine whether reference documentation would improve annotation accuracy. This assessment happens **without exposing the reference library structure**, ensuring unbiased complexity evaluation.

The complexity score ranges from 0-100:
- **0-30**: Clear, unambiguous markers pointing to a specific cell type
- **31-60**: Some ambiguity, multiple subtypes possible  
- **61-80**: High complexity, markers suggest multiple lineages or rare cell types
- **81-100**: Very ambiguous, conflicting markers or unusual expression patterns

The Step 1 prompt requires the LLM to return structured JSON output:

```json
{
    "preliminary_cell_type": "CD4+ T cell",
    "cell_type_range": ["CD4+ T cell", "Regulatory T cell", "Helper T cell"],
    "complexity_score": 65,
    "requires_reference": true,
    "reasoning": "Markers suggest CD4+ T lineage but FOXP3 indicates possible Treg subtype"
}
```

The system defaults to fast models (Gemini 2.5 Flash, GPT-4o Mini, Claude 3 Haiku) for cost efficiency in this preliminary assessment phase. If the LLM assessment fails or times out, the system defaults to `requires_reference=True` as a safety measure, ensuring difficult cases still get reference support.

Sources: [complexity_scorer.py](CASSIA_python/CASSIA/agents/reference_agent/complexity_scorer.py#L50-L130), [complexity_scorer.py](CASSIA_python/CASSIA/agents/reference_agent/complexity_scorer.py#L400-L440)

## Step 2: Reference Selection

When Step 1 determines reference retrieval is needed (`requires_reference=True`), Step 2 presents the **reference library router** to the LLM, which then selects 1-3 specific reference files most relevant to the annotation task.

The router is a structured markdown document (`references_brain/_router.md`) that maps reference documents to cell types, lineages, and biological contexts. The LLM uses this routing information to make targeted selections:

```json
{
    "selected_references": ["t_cell/cd4/treg.md", "t_cell/cd4/_overview.md"],
    "reasoning": "FOXP3 expression suggests regulatory T cell subtype; overview provides context"
}
```

> [!TIP]
> The router-based selection prevents the LLM from hallucinating reference paths. All selected paths must exist in the reference library, ensuring grounded retrieval. The system normalizes paths automatically (removing leading slashes, handling both forward and backward slashes) for cross-platform compatibility.

This two-step separation is crucial for cost optimization: Step 1 can be run on ultra-fast models since it only needs to assess complexity, while Step 2 also uses fast models but benefits from the structured router to make precise selections without expensive semantic search operations.

Sources: [complexity_scorer.py](CASSIA_python/CASSIA/agents/reference_agent/complexity_scorer.py#L145-L220), [reference_agent.py](CASSIA_python/CASSIA/agents/reference_agent/reference_agent.py#L130-L180)

## Batch Integration with runCASSIA_batch

The Reference Agent integrates into batch processing through the `use_reference` parameter in `runCASSIA_batch()`. When enabled, the workflow automatically:

1. Retrieves top marker genes for each cluster
2. Runs two-step complexity assessment per cluster
3. Injects selected reference content into annotation prompts
4. Tracks reference usage statistics across the batch
5. Adds "Reference Used" and "Complexity Score" columns to output

```python
from CASSIA import runCASSIA_batch

results = runCASSIA_batch(
    marker=marker_df,
    output_name="batch_with_reference_results",
    n_genes=30,
    model="google/gemini-2.5-flash",
    tissue="large intestine",
    species="human",
    provider="openrouter",
    use_reference=True,  # Enable reference agent
    verbose=True
)
```

The batch function maintains reference statistics throughout processing:
- **Used**: Number of clusters where references were retrieved
- **Not Needed**: Number of clusters where complexity was low enough to skip references
- **Errors**: Number of reference retrieval failures (logged separately)

Output CSV files include additional columns when `use_reference=True`:
- `Reference Used`: Yes/No indicating whether reference content was injected
- `Complexity Score`: The Step 1 complexity assessment value (0-100)

> [!TIP]
> The `runCASSIA_batch_with_reference()` function is deprecated but maintained for backward compatibility. New code should use `runCASSIA_batch(use_reference=True)` instead. Both interfaces provide identical functionality.

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L890-L920), [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L1000-L1010)

## Programmatic API Usage

For fine-grained control over reference retrieval, you can use the ReferenceAgent class directly in your code:

```python
from CASSIA.agents.reference_agent import ReferenceAgent, format_reference_for_prompt

# Initialize agent
agent = ReferenceAgent(
    provider="openrouter",
    model="google/gemini-2.5-flash"
)

# Get reference for specific markers
result = agent.get_reference_for_markers(
    markers=["FOXP3", "IL2RA", "CTLA4", "CD4"],
    tissue="large intestine",
    species="human",
    depth="auto"  # Automatically choose summary/detailed based on complexity
)

# Check result structure
if result['should_use_reference']:
    print(f"Preliminary type: {result['preliminary_cell_type']}")
    print(f"Complexity: {result['complexity_score']}/100")
    print(f"References used: {result['references_used']}")
    
    # Format for prompt injection
    formatted_ref = format_reference_for_prompt(result)
    print(f"Content length: {len(formatted_ref)} chars")
```

The `depth` parameter controls extraction granularity:
- `summary`: Brief overview sections only
- `detailed`: Comprehensive marker tables and subtype definitions
- `auto`: Selects detailed for complexity >70, summary otherwise

For scenarios requiring minimal latency, you can use `skip_llm=True` to bypass the LLM assessment and rely on rule-based complexity checking:

```python
result = agent.get_reference_for_markers(
    markers=my_markers,
    skip_llm=True  # Use fast rule-based check instead of LLM
)
```

This mode is useful for high-throughput pipelines where API latency is more critical than reference selection precision.

Sources: [reference_agent.py](CASSIA_python/CASSIA/agents/reference_agent/reference_agent.py#L200-L300), [reference_agent.py](CASSIA_python/CASSIA/agents/reference_agent/reference_agent.py#L330-L357)

## Reference Library Structure

The reference library uses a hierarchical markdown organization with frontmatter metadata for programmatic discovery:

```
references/
├── t_cell/
│   ├── cd4/
│   │   ├── _overview.md
│   │   ├── treg.md
│   │   └── th17.md
│   ├── cd8/
│   │   ├── _overview.md
│   │   ├── cytotoxic.md
│   │   └── memory.md
│   └── _index.md
├── myeloid/
│   ├── macrophage/
│   ├── monocyte/
│   └── dendritic_cell/
└── b_cell/
    ├── plasma/
    └── naive/
```

Each reference file includes YAML frontmatter with metadata for routing and scoring:

```yaml
---
category: t_cell
cell_types: ["Regulatory T cell", "Treg", "FOXP3+ T cell"]
trigger_markers: ["FOXP3", "IL2RA", "CTLA4", "TNFRSF18"]
exclusion_markers: ["CD8A", "NCAM1"]
priority: 2
tags: ["immune", "adaptive", "regulatory"]
---

# Regulatory T Cells (Tregs)

## Definition
Regulatory T cells (Tregs) are a specialized subpopulation of T cells...
```

The `_router.md` file serves as the routing table that Step 2 presents to the LLM. It contains a structured overview of all available references organized by lineage and specificity level.

Sources: [reference_selector.py](CASSIA_python/CASSIA/agents/reference_agent/reference_selector.py#L100-L180), [reference_agent.py](CASSIA_python/CASSIA/agents/reference_agent/reference_agent.py#L50-L90)

## Cost and Performance Optimization

The Reference Agent is designed for cost-efficient operation through several optimization strategies:

### Model Selection Defaults

| Provider | Default Model | Cost Efficiency | Use Case |
|----------|---------------|-----------------|----------|
| OpenRouter | `google/gemini-2.5-flash` | Ultra-low cost | Step 1 complexity, Step 2 selection |
| OpenAI | `gpt-4o-mini` | Low cost | Same as above |
| Anthropic | `claude-3-haiku` | Low cost | Same as above |
| Main Annotation | User-specified | Variable | Final annotation (with reference) |

The separation between reference assessment models (fast/cheap) and annotation models (user-configured) allows fine-grained cost control. You can specify custom models for reference retrieval:

```python
from CASSIA import runCASSIA_batch

runCASSIA_batch(
    # Use cheap model for reference retrieval
    reference_model="google/gemini-2.5-flash",
    # Use powerful model for actual annotation
    model="openai/gpt-4o",
    use_reference=True
)
```

### Complexity Threshold Tuning

You can adjust the complexity threshold for reference retrieval by modifying the `assess_complexity_step1()` prompt or implementing a custom scoring function:

```python
from CASSIA.agents.reference_agent.complexity_scorer import assess_complexity_step1

# More aggressive reference retrieval
result = assess_complexity_step1(
    markers=my_markers,
    provider="openrouter",
    model="google/gemini-2.5-flash"
)

# Manual threshold adjustment
if result['complexity_score'] > 40:  # Lower threshold = more references
    # Proceed to Step 2
    pass
```

Typical cost breakdown per 100 clusters:
- **No Reference**: ~0 LLM calls (if skip_llm=True) or ~100 cheap calls
- **With Reference**: ~100 cheap calls (Step 1) + ~40-60 cheap calls (Step 2) + ~100 main calls
- **Total Overhead**: Approximately 5-15% additional cost for reference retrieval

Sources: [complexity_scorer.py](CASSIA_python/CASSIA/agents/reference_agent/complexity_scorer.py#L110-L130), [complexity_scorer.py](CASSIA_python/CASSIA/agents/reference_agent/complexity_scorer.py#L400-L521)

## Troubleshooting and Debugging

### Common Issues

| Issue | Cause | Solution |
|-------|-------|----------|
| References not retrieved | Complexity score too low | Adjust threshold or use `skip_llm=True` |
| Router not found | Missing `_router.md` file | Reinstall CASSIA or check reference directory |
| Empty reference content | Path normalization error | Check reference paths in index |
| API errors in Step 2 | Invalid provider/model config | Validate API keys and provider settings |

### Debugging Reference Retrieval

Enable verbose logging to see the two-step decision process:

```python
import logging
logging.basicConfig(level=logging.DEBUG)

from CASSIA.agents.reference_agent import ReferenceAgent

agent = ReferenceAgent()
result = agent.get_reference_for_markers(
    markers=["FOXP3", "CD4"],
    verbose=True  # Shows Step 1 and Step 2 decisions
)

# Inspect full result
import pprint
pprint.pprint(result)
```

Key fields to inspect in the result dictionary:
- `should_use_reference`: Boolean indicating whether references were used
- `complexity_score`: Numeric value from Step 1
- `preliminary_cell_type`: Initial classification from Step 1
- `selected_references`: List of paths chosen in Step 2
- `reasoning`: Combined explanation from both steps

Sources: [reference_agent.py](CASSIA_python/CASSIA/agents/reference_agent/reference_agent.py#L200-L300), [test_batch_with_reference.py](Test/12_batch_with_reference/test_batch_with_reference.py#L50-L90)

## Next Steps

For deeper understanding of related components:

- **Agent Architecture**: See [Multi-Agent System Architecture](6-multi-agent-system-architecture) for how the Reference Agent fits into CASSIA's broader multi-agent ecosystem
- **Advanced Annotation**: [AnnotationBoost: Iterative Deep Analysis](19-annotationboost-iterative-deep-analysis) extends reference-informed annotation with iterative analysis
- **Quality Validation**: [Understanding and Configuring Validator Versions](16-understanding-and-configuring-validator-versions-v0-v1-v2) explains how validator agents use reference content
- **Batch Processing**: [runCASSIA_batch: Parallel Cluster Annotation](10-runcassia_batch-parallel-cluster-annotation) details the complete batch workflow with reference integration
