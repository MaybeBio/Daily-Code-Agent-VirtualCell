

This page explains CASSIA's quality scoring system, which provides automated evaluation of cell type annotation quality using LLM-based assessment. The scoring system enables you to objectively measure annotation accuracy, consistency across multiple runs, and generate confidence metrics for biological decision-making.

## Overview of Quality Scoring

CASSIA implements a comprehensive quality assessment framework with two complementary approaches: **annotation quality scoring** and **uncertainty quantification**. Annotation quality scoring evaluates individual annotations using expert LLM judges, while uncertainty quantification measures consistency across multiple independent runs to calculate consensus metrics.

The scoring system operates on a 0-100 scale where higher scores indicate better quality annotations. This enables you to:
- Objectively compare annotations across different clusters
- Identify low-confidence predictions that need manual review
- Track annotation quality improvements through iterative refinement
- Generate confidence metrics for downstream analysis

Sources: [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L1-L10), [test_quality_scoring.py](Test/04_quality_scoring/test_quality_scoring.py#L1-L10)

## Annotation Quality Scoring

### How Annotation Scoring Works

The annotation quality scoring system uses a specialized LLM agent that evaluates your annotations based on multiple criteria. The scoring agent receives the complete annotation context including marker genes, tissue/species information, and the full conversation history between the annotation agent and coupling validator.

The scoring prompt instructs the LLM to evaluate annotations based on:
1. **Correctness** - scientific accuracy of cell type assignments
2. **Marker balance** - whether multiple markers are considered rather than over-focusing on specific ones
3. **Comprehensive coverage** - ability to capture the overall picture of cell populations
4. **Marker ranking awareness** - consideration that higher-ranked markers (appearing first) should carry more weight

The LLM outputs both a numerical score (0-100) and detailed reasoning explaining its evaluation. This reasoning is invaluable for understanding why specific annotations received their scores and identifying areas for improvement.

Sources: [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L83-L142), [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L206-L219)

### Scoring Output Format

The scoring agent uses a structured XML-like output format that includes both reasoning and score:

```xml
<reasoning>
[Detailed analysis of annotation quality, discussing strengths and weaknesses with specific examples]
</reasoning>
<score>[Numerical score between 0 and 100]</score>
```

The system employs robust extraction logic with multiple regex patterns to handle variations in LLM output formats. Score patterns include `<score>85</score>`, `Score: 85`, `85/100`, `85 out of 100`, and `85%`. Reasoning extraction similarly supports multiple formats including `<reasoning>...</reasoning>`, `Reasoning: ...`, and `Analysis: ...`.

Sources: [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L143-L204)

### Batch Scoring with runCASSIA_score_batch

The `runCASSIA_score_batch()` function is the primary API for scoring annotation results. It processes multiple clusters in parallel, automatically loading conversation histories and generating quality scores.

```python
from CASSIA import runCASSIA_score_batch

results = runCASSIA_score_batch(
    input_file="batch_results_summary.csv",
    output_file="scored_results.csv",
    max_workers=4,
    model="google/gemini-2.5-flash",
    provider="openrouter"
)
```

**Key Parameters:**
- `input_file`: Path to batch results CSV (with or without .csv extension)
- `output_file`: Output path for scored results (optional, defaults to `{input}_scored.csv`)
- `max_workers`: Number of parallel workers (default: 4)
- `model`: LLM model for scoring (uses agent default if None)
- `provider`: AI provider ('openai', 'anthropic', or 'openrouter')
- `generate_report`: Whether to generate HTML report (default: True)
- `conversations_json_path`: Optional path to conversation histories JSON file
- `reasoning`: Reasoning effort level ("low", "medium", "high")

The function automatically detects the conversations JSON file by looking for patterns like `{base}_conversations.json` derived from the input file name. This enables seamless integration with batch annotation workflows.

Sources: [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L314-L420), [test_quality_scoring.py](Test/04_quality_scoring/test_quality_scoring.py#L87-L103)

### Score Range Interpretation

Understanding score ranges helps you make informed decisions about annotation quality:

| Score Range | Quality Level | Recommended Action |
|-------------|---------------|-------------------|
| 90-100 | Excellent | High confidence, proceed with downstream analysis |
| 75-89 | Good | Generally reliable, spot-check edge cases |
| 60-74 | Moderate | Review manual, consider additional validation |
| 40-59 | Fair | Requires manual review or re-annotation |
| 0-39 | Poor | Likely incorrect, investigate or discard |

The scoring system considers that a perfect score of 100 represents annotations that capture all aspects of the data correctly with no obvious misclassifications or oversights.

Sources: [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L106-L118), [README.md](Test/04_quality_scoring/README.md#L14-L19)

### Complete Workflow Example

Here's a complete example showing the full annotation-to-scoring workflow:

```python
from CASSIA import runCASSIA_batch, runCASSIA_score_batch

# Step 1: Run batch annotation
runCASSIA_batch(
    marker=marker_dataframe,
    output_name="my_annotation",
    n_genes=30,
    tissue="large intestine",
    species="human",
    model="google/gemini-2.5-flash",
    provider="openrouter",
    validator_involvement="v1"
)

# Step 2: Score the annotations
scored_results = runCASSIA_score_batch(
    input_file="my_annotation_summary.csv",
    model="google/gemini-2.5-flash",
    provider="openrouter"
)

# Step 3: Analyze scores
print(f"Average score: {scored_results['Score'].mean():.1f}")
print(f"Min score: {scored_results['Score'].min()}")
print(f"Max score: {scored_results['Score'].max()}")
```

Sources: [test_quality_scoring.py](Test/04_quality_scoring/test_quality_scoring.py#L66-L103)

## Uncertainty Quantification

### Consensus-Based Confidence Metrics

CASSIA provides uncertainty quantification through the `runCASSIA_n_times()` function, which runs the annotation process multiple times independently and calculates consensus metrics. This approach measures the stability and reliability of annotations across different LLM runs.

The core idea is simple: if multiple independent runs produce similar annotations, you can have higher confidence in the result. Conversely, high variability suggests uncertainty that may require manual investigation.

The uncertainty quantification system includes:
- **Consensus similarity scoring** - numerical measure of agreement across runs
- **Agent unification** - normalizes cell type names across runs
- **Agent judgment** - LLM-based final consensus determination
- **Consensus scores** - 0-100 scale indicating result robustness

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L76-L125), [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L507-L570)

### Consensus Similarity Calculation

The consensus similarity score quantifies how closely multiple annotation runs agree with each other. The calculation uses weighted agreement for both general cell types and subtypes:

```python
from CASSIA.agents.uncertainty import consensus_similarity_flexible

# Calculate consensus from multiple runs
similarity_score, consensus_general, consensus_sub = consensus_similarity_flexible(
    results=run_results,
    main_weight=0.7,  # Weight for general cell type agreement
    sub_weight=0.3    # Weight for subtype agreement
)
```

The algorithm works as follows:
1. Extract general and sub cell types from all runs
2. Identify the most common (consensus) types
3. Calculate weighted agreement with consensus for each run
4. Normalize to produce a similarity score between 0 and 1

Higher `main_weight` emphasizes general cell type consistency, while higher `sub_weight` emphasizes subtype consistency. The default (0.7/0.3) reflects that general type agreement is more important for biological interpretation.

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L507-L570)

### Batch Uncertainty Analysis

The `runCASSIA_similarity_score_batch()` function provides end-to-end uncertainty quantification for batch annotations:

```python
from CASSIA.agents.uncertainty import runCASSIA_similarity_score_batch

results = runCASSIA_similarity_score_batch(
    marker=marker_dataframe,
    file_pattern="my_annotation_batch",
    output_name="uncertainty_results",
    max_workers=10,
    model="anthropic/claude-3.5-sonnet",
    provider="openrouter",
    main_weight=0.7,
    sub_weight=0.3,
    generate_report=True
)
```

This function:
1. Organizes multiple run results by cluster
2. Applies agent unification to standardize cell type names
3. Calculates consensus similarity for each cluster
4. Uses agent judgment to determine final consensus and mixed cell types
5. Generates a comprehensive HTML report with uncertainty visualizations

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L1356-L1420), [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L1005-L1203)

### Agent Judgment for Consensus Determination

The `agent_judgement()` function uses LLM intelligence to determine the final consensus cell type from multiple runs. It outputs structured JSON with three components:

```json
{
  "final_results": [
    "General cell type here",
    "Sub cell type here"
  ],
  "possible_mixed_celltypes": [
    "Mixed cell type 1 here",
    "Mixed cell type 2 here"
  ],
  "consensus_score": 0-100
}
```

The LLM analyzes all run results and determines:
- **Final consensus** - the most supported cell type assignment
- **Mixed cell types** - if there's strong evidence for multiple populations
- **Consensus score** - 0-100 indicating result robustness (higher = more consistent runs)

This approach leverages LLM reasoning capabilities to handle complex cases where simple majority voting might be insufficient, such as distinguishing between mixed populations and uncertain annotations.

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L716-L789)

## Architecture and Data Flow

The quality scoring system integrates seamlessly with CASSIA's multi-agent architecture through a modular design. The scoring process begins after batch annotations are complete, with parallel scoring workers processing multiple clusters simultaneously. Each scoring worker loads the complete conversation history for its assigned cluster, then calls the scoring LLM with marker data and context. The scoring LLM evaluates the annotation quality and returns a score with reasoning, which is aggregated into the results DataFrame. An HTML report can be generated automatically to visualize the scored results.

Uncertainty quantification follows a similar but more complex workflow. Multiple independent annotation runs are organized by cluster, with agent unification standardizing cell type names across runs. Consensus similarity is calculated for each cluster, then an LLM-based agent judgment determines the final consensus and provides a robustness score.

```mermaid
flowchart TD
    subgraph AS["Annotation Quality Scoring"]
        A[Batch Annotation Results] --> B[runCASSIA_score_batch]
        B --> C[Parallel Scoring Workers]
        C --> D[Load Conversation History]
        D --> E[Call Scoring LLM]
        E --> F[Extract Score & Reasoning]
        F --> G[Aggregate Results]
        G --> H[Generate HTML Report]
    end
    
    subgraph UQ["Uncertainty Quantification"]
        I[Multiple Independent Runs] --> J[Organize by Cluster]
        J --> K[Agent Unification]
        K --> L[Calculate Consensus Similarity]
        L --> M[Agent Judgment]
        M --> N[Final Consensus & Robustness Score]
    end
    
    B -.-> O[Quality Scores DataFrame]
    N -.-> P[Uncertainty Metrics DataFrame]
```

Sources: [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L258-L312), [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L927-L1004)

## HTML Report Generation

Quality scoring results are automatically visualized in interactive HTML reports. The report includes scored results with color-coded quality indicators, conversation history modal popups for each cluster, search and filter functionality, and export options.

The report parser handles both structured dictionary format (from new pipeline versions) and legacy string format with section delimiters. It extracts annotations, validators, formatting, and scoring sections into a structured representation for display.

Key features include:
- Score color coding (green for high scores, red for low scores)
- Clickable clusters to view full conversation history
- Scoring reasoning displayed alongside scores
- Export to CSV functionality

Sources: [generate_batch_report.py](CASSIA_python/CASSIA/reports/generate_batch_report.py#L1-L80), [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L507-L560)

> [!TIP]
> The scoring system uses agent defaults from `model_settings.json` when model or temperature parameters are not specified. Configure scoring defaults for each provider using `get_agent_default("scoring", provider)` to ensure consistent scoring behavior across your workflows.

> [!TIP]
> For large datasets, consider using uncertainty quantification with `n=3` or `n=5` runs rather than full annotation quality scoring. The consensus approach provides robust confidence metrics at lower computational cost while identifying clusters that need manual review.

## Configuration and Best Practices

### Model Selection for Scoring

Different scoring models offer tradeoffs between accuracy and cost:

| Model Category | Recommended Models | Best For |
|----------------|-------------------|----------|
| Fast | google/gemini-2.5-flash, deepseek/deepseek-chat-v3-0324 | Large datasets, quick iteration |
| Balanced | anthropic/claude-3.5-sonnet, openai/gpt-4o-mini | Most use cases, good balance |
| High Accuracy | openai/gpt-4o, anthropic/claude-3-opus | Critical annotations, small datasets |

Configure scoring defaults in `model_settings.json` under the "scoring" key for each provider.

Sources: [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json), [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L206-L219)

### Parameter Tuning

**For Annotation Quality Scoring:**
- Set `max_workers` based on your API rate limits (typically 3-10)
- Use `reasoning="high"` for complex cases where detailed evaluation is needed
- Set `generate_report=False` when called from pipelines to avoid duplicate reports

**For Uncertainty Quantification:**
- Start with `n=3` runs for initial analysis
- Use `main_weight=0.7, sub_weight=0.3` for balanced consensus
- Increase to `n=5` for critical annotations requiring high confidence
- Adjust weights based on biological importance (increase main_weight if general cell type is more critical)

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L76-L125), [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L314-L355)

### Integration with Workflows

Quality scoring integrates naturally with other CASSIA features:

1. **Post-Batch Annotation**: Score results immediately after `runCASSIA_batch()` completes
2. **Pipeline Integration**: Use `generate_report=False` to avoid duplicate reports in end-to-end pipelines
3. **Reference-Based Validation**: Combine quality scores with Symphony comparison metrics for comprehensive validation
4. **Annotation Boost**: Re-score annotations after using AnnotationBoost for iterative improvement

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L494-L520), [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L1548-L1653)

## Error Handling and Troubleshooting

### Common Issues

**Issue: Scores not extracting correctly**
- **Cause**: LLM output format variation
- **Solution**: The extraction function uses multiple regex patterns; check the raw response if scores are None. Add new patterns if needed for your specific model.

**Issue: All scores are very low**
- **Cause**: Marker data quality or model mismatch
- **Solution**: Verify marker rankings match biological expectations. Ensure the scoring model understands your tissue/species context.

**Issue: Conversation history not loading**
- **Cause**: Missing conversations JSON file
- **Solution**: Check that `{base}_conversations.json` exists in the same directory as your results CSV. The function auto-detects this file.

**Issue: High API costs from scoring**
- **Cause**: Scoring large datasets with expensive models
- **Solution**: Use faster models (Gemini 2.5 Flash) for initial scoring, then re-score only low-confidence clusters with higher-quality models.

Sources: [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L143-L204), [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py#L355-L420)

### Validation and Verification

Always verify scoring results by:
1. Reviewing scoring reasoning for low-score clusters
2. Cross-checking scores against known biological expectations
3. Comparing scores from different models for consistency
4. Examining the conversation history for unusual patterns

The test suite in `Test/04_quality_scoring/` provides reference implementations and expected output formats for validation.

Sources: [test_quality_scoring.py](Test/04_quality_scoring/test_quality_scoring.py#L43-L120), [README.md](Test/04_quality_scoring/README.md#L1-L36)

## Next Steps

For comprehensive validation strategies, explore [Understanding and Configuring Validator Versions (v0/v1/v2)](16-understanding-and-configuring-validator-versions-v0-v1-v2) to understand how coupling validation affects annotation quality. For deeper uncertainty analysis, read [Uncertainty Quantification with n-Times Runs](17-uncertainty-quantification-with-n-times-runs) for advanced techniques including mixed cell type detection. For automated end-to-end workflows that include quality scoring, see [runCASSIA_pipeline: End-to-End Automated Workflow](11-runcassia_pipeline-end-to-end-automated-workflow).