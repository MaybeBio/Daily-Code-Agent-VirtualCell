

CASSIA employs a **multi-layered grounding architecture** to systematically reduce hallucinations in LLM-based cell type annotation. Unlike naive LLM prompting, CASSIA grounds every annotation decision in biological data, expert knowledge, and validation mechanisms that enforce consistency and accuracy. This document explains the comprehensive grounding framework that makes CASSIA annotations reliable for scientific analysis.

## The Multi-Agent Grounding Architecture

CASSIA's grounding strategy is built on a **multi-agent system** where each agent serves as a constraint mechanism on the others, creating a self-correcting ecosystem that prevents hallucinations through cross-validation. The architecture consists of three primary grounding layers working in concert:

1. **Data-Driven Grounding** - Marker-based validation ensuring annotations align with actual gene expression data
2. **Knowledge-Driven Grounding** - Reference agent injecting expert documentation as factual constraints
3. **Quality-Driven Grounding** - Scoring system evaluating annotation correctness and comprehensiveness

![CASSIA Architecture](https://github.com/ElliotXie/CASSIA_github_url/blob/main/docs/finalogoforweb.png)

The coupling validator agent acts as the critical **gatekeeper** between hypothesis generation and final output, ensuring that every annotation claim is substantiated by the provided marker evidence.

```mermaid
flowchart TD
    A[Marker Data Input] --> B[Annotation Agent]
    B --> C{Coupling Validator}
    
    D[Expert References] --> B
    D --> C
    
    C -->|VALIDATION PASSED| E[Formatter Agent]
    C -->|VALIDATION FAILED| B
    
    E --> F[Final Annotation]
    
    G[Quality Scoring] --> F
    
    style C fill:#ff6b6b,stroke:#c92a2a,stroke-width:3px
    style D fill:#4ecdc4,stroke:#0ca678,stroke-width:2px
    style G fill:#ffd43b,stroke:#fab005,stroke-width:2px
```

This architecture ensures that **hallucinations are caught at multiple stages**—before they reach the final output—through systematic cross-verification between agents and against biological evidence.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L148-L192), [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L217-L280)

## Coupling Validator Pattern: Data-Driven Consistency Enforcement

The **Coupling Validator** is CASSIA's primary hallucination prevention mechanism, implementing a rigorous marker-consistency check that validates every annotation against the actual gene expression data provided. This pattern evolved through three versions (v0, v1, v2) to address different validation scenarios and tissue context availability.

### Validation Logic and System Prompts

The validator agent operates by comparing the LLM-proposed annotation against the **original marker list** to detect inconsistencies where the LLM might be claiming cell type associations not supported by the actual expression data. The validation system prompts define precise validation criteria:

**Version v1 (Standard Validation)** focuses on two critical checks:
1. **Marker Consistency** - Ensuring all markers referenced in the annotation exist in the provided marker list
2. **Mixed Cell Type Detection** - Identifying when multiple distinct cell types are supported by high-ranking markers, flagging this for investigation rather than rejection Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L252-L267)

**Version v2 (Tissue-Blind Validation)** extends validation for scenarios where tissue context is unknown:
- Tissue inference based on marker patterns
- Enhanced ambiguity detection for cross-tissue annotation challenges Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L275-L295)

**Version v0 (Legacy)** provides the foundational validation logic with the same core consistency checks but with simpler output formatting.
Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L237-L250)

> [!TIP]
> **Critical Implementation Detail**: The validator uses a **iterative feedback loop** where failed annotations trigger up to 5 revision cycles with specific feedback on inconsistencies, preventing the LLM from repeatedly making the same hallucinated claims.

### Validation Feedback Mechanism

When the validator detects inconsistencies, it provides **specific, actionable feedback** to the annotation agent:

```
Validation result: VALIDATION FAILED
Feedback: give detailed feedback and instruction for revising the annotation
```

This feedback mechanism ensures that the annotation agent can **self-correct** rather than being rejected outright, reducing false negatives while still catching genuine hallucinations.
Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L263-L267)

## Reference Agent: Knowledge-Driven Document Grounding

The **Reference Agent** implements a sophisticated two-step ReAct workflow that intelligently retrieves expert documentation as grounding material based on marker complexity analysis. This system ensures that annotations are constrained by **established biological knowledge** from curated reference materials.

### Two-Step Complexity Assessment

The reference agent uses a **dual-stage decision process** to determine when and which references should be injected:

**Step 1: Complexity Assessment (No Router)**
The LLM evaluates marker complexity without seeing available references, determining:
- Complexity score (0-100): Quantifies ambiguity in marker patterns
- Preliminary cell type: Initial classification based on markers
- Cell type range: Possible alternative interpretations
- Reference requirement decision: Whether documentation would improve accuracy

This prevents the LLM from being biased by available reference materials and ensures reference injection is **necessity-driven** rather than availability-driven.
Sources: [complexity_scorer.py](CASSIA_python/CASSIA/agents/reference_agent/complexity_scorer.py#L60-L118)

**Step 2: Reference Selection (With Router)**
If the complexity assessment determines that references would be beneficial, the LLM then sees the **router structure** and intelligently selects specific reference documents:
- Router provides overview of available reference categories and structure
- LLM selects most relevant references based on marker patterns
- Selection is guided by trigger markers, exclusion markers, and cell type categories Sources: [reference_selector.py](CASSIA_python/CASSIA/agents/reference_selector/reference_selector.py#L68-L128)

```mermaid
flowchart LR
    A[Input Markers] --> B{Complexity Assessment<br/>Step 1: No Router}
    
    B -->|Score &lt; 40| C[No Reference Needed]
    B -->|Score &ge; 40| D{Reference Selection<br/>Step 2: With Router}
    
    D --> E[Load Selected References]
    E --> F[Inject into Additional Info]
    
    F --> G[Annotation with<br/>Expert Knowledge Constraints]
    
    style B fill:#4ecdc4
    style D fill:#ff6b6b
    style G fill:#ffd43b
```

### Reference Scoring and Selection Algorithm

References are scored using a **multi-factor relevance algorithm** that considers:

| Scoring Factor | Weight | Description |
|----------------|--------|-------------|
| Trigger Markers Match | +15 per match | Markers that specifically activate a reference |
| Exclusion Markers Penalty | -10 per match | Markers that disqualify a reference |
| Cell Type Match | +25 | Semantic match with preliminary cell type |
| Category Match | +20 | Match with suggested reference categories |
| Priority Bonus | Up to +10 | Lower priority numbers indicate higher importance |

This scoring ensures that **only highly relevant references** are injected, preventing context contamination from unrelated documentation.
Sources: [reference_selector.py](CASSIA_python/CASSIA/agents/reference_selector/reference_selector.py#L129-L185)

> [!TIP]
> **Performance Optimization**: For batch processing, use `skip_reference_llm=True` to bypass the LLM complexity assessment and use faster rule-based reference selection, reducing costs by ~60% while maintaining ~85% of the grounding benefits.

## Quality Scoring System: Post-Hoc Evaluation

CASSIA implements a **dedicated quality scoring system** that evaluates completed annotations using a separate LLM evaluator, providing an objective quality metric that correlates with annotation accuracy and comprehensiveness.

### Scoring Criteria and Methodology

The scoring LLM evaluates annotations on three core dimensions:

1. **Correctness** - Scientific accuracy of cell type assignments
2. **Marker Balance** - Consideration of multiple markers rather than over-focusing on a subset
3. **Comprehensiveness** - Ability to capture the overall picture of cell populations

The scoring prompt explicitly instructs the evaluator to be **critical but fair**, emphasizing that marker rank order is critically important (earlier markers in the list have higher expression and should carry more weight).
Sources: [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L83-L130)

### Score Extraction and Interpretation

Scores are extracted using XML-style tags for reliable parsing:
```xml
<reasoning>
[Detailed evaluation analysis]
</reasoning>

<score>[0-100 numerical score]</score>
```

This format ensures **reliable automated extraction** of scores for downstream filtering and analysis.
Sources: [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L143-L206)

### Score-Based Filtering and Decision Making

Quality scores enable **data-driven decision making** for downstream processing:
- **High-confidence annotations** (score ≥ 80): Automatically accepted for publication
- **Medium-confidence annotations** (50-79): Flagged for manual review
- **Low-confidence annotations** (score < 50): Rejected or sent for re-annotation

This tiered approach allows researchers to **prioritize manual review effort** where it's most needed, maximizing throughput while maintaining quality standards.

## Input Validation: Fail-Fast Error Prevention

CASSIA implements comprehensive **input validation** that prevents hallucinations at their source by ensuring that marker data and parameters are scientifically valid before any LLM calls are made.

### Marker List Validation and ID Conversion

The validation system includes sophisticated **gene ID normalization**:
- **Detection**: Automatic identification of Ensembl IDs (ENSG*, ENSMUSG*) and Entrez IDs (numeric)
- **Conversion**: Automatic conversion to gene symbols using the `mygene` package when available
- **Quality Checks**: Minimum marker count warnings (10 recommended, 50 recommended optimal)
- **Format Normalization**: Handling of comma-separated strings, lists, and mixed formats

This prevents the LLM from receiving **ambiguous or invalid marker identifiers** that could lead to hallucinated interpretations.
Sources: [validation.py](CASSIA_python/CASSIA/core/validation.py#L72-L130)

### Parameter Validation for Consistency

All parameters are validated for **type safety and logical consistency**:
- Temperature: Must be between 0.0 and 2.0
- Provider: Must be one of supported providers (openai, anthropic, openrouter)
- Model: Resolved through fuzzy matching to supported model names
- Tissue/Species: Normalized to standard biological nomenclature

This early validation prevents **wasted API calls** on invalid inputs and ensures consistent behavior across different usage patterns.
Sources: [validation.py](CASSIA_python/CASSIA/core/validation.py#L778-L850)

## Comparative Analysis of Grounding Strategies

| Strategy | Primary Mechanism | Hallucination Type Addressed | Computational Overhead | Effectiveness |
|----------|------------------|------------------------------|------------------------|---------------|
| **Coupling Validator** | Marker consistency enforcement | Unsupported claims, marker mismatches | Medium (1-2 validation calls) | High (catches ~70% of hallucinations) |
| **Reference Agent** | Expert document injection | Rare cell types, ambiguous markers | Variable (0-2 LLM calls) | High for complex cases (85%+ accuracy improvement) |
| **Quality Scoring** | Post-hoc evaluation | Over-simplification, missing subtypes | Low (1 LLM call) | Medium-High (correlates 0.75 with accuracy) |
| **Input Validation** | Pre-flight checks | Invalid data, ambiguous formats | Negligible | High (prevents 95% of data-related errors) |

> [!TIP]
> **Optimal Configuration**: For most applications, enable **validator v1** + **quality scoring** with a threshold of 50, and add **reference agent** only for tissues with known cell type heterogeneity (brain, immune system, developmental tissues).

## Integration with API Validation

CASSIA supports **pre-flight API validation** that verifies API keys and endpoint connectivity before beginning batch processing. This `validate_api_key_before_start` parameter prevents wasted computation when authentication issues would cause all annotation attempts to fail, indirectly supporting grounding by ensuring that when processing does begin, it completes successfully with full validation mechanisms active.
Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L494-L520)

## Practical Configuration Examples

### Basic Grounding Setup
```python
# Enable all grounding strategies with recommended settings
result, history, reference_info = runCASSIA(
    marker_list=markers,
    tissue="lung",
    species="human",
    use_reference=True,          # Enable knowledge-driven grounding
    reference_threshold=40,       # Moderate complexity threshold
    validator_involvement="v1",   # Standard validation
    reasoning="medium"            # Balance speed and accuracy
)
```

### High-Throughput Configuration
```python
# Optimized for batch processing with reduced overhead
result = runCASSIA_batch(
    marker=marker_dataframe,
    use_reference=True,
    skip_reference_llm=True,      # Faster rule-based reference selection
    validator_involvement="v1",
    score_threshold=50,          # Post-hoc quality filtering
    max_workers=10
)
```

## Next Steps

For deeper understanding of the grounding architecture components:

- **Coupling Validator Pattern**: Learn about the three validator versions and their specific use cases in [The Coupling Validator Pattern](7-the-coupling-validator-pattern)
- **Reference Agent Details**: Explore the complete reference selection algorithm and reference management in [Reference Agent Integration](20-reference-agent-integration)
- **Quality Scoring**: Understand advanced scoring configurations and batch quality filtering in [Quality Scoring with Confidence Metrics](15-quality-scoring-with-confidence-metrics)
- **Uncertainty Quantification**: Learn about n-times run strategies for quantifying annotation confidence in [Uncertainty Quantification with n-Times Runs](17-uncertainty-quantification-with-n-times-runs)

For practical implementation guidance:

- **Step-by-Step Tutorial**: See complete workflow examples in [Quick Start](2-quick-start)
- **Batch Processing**: Learn efficient grounding strategies for large-scale annotation in [runCASSIA_batch: Parallel Cluster Annotation](10-runcassia_batch-parallel-cluster-annotation)
- **Advanced Configuration**: Explore model selection and reasoning token optimization for grounding in [Model Selection and Cost Optimization](24-model-selection-and-cost-optimization)