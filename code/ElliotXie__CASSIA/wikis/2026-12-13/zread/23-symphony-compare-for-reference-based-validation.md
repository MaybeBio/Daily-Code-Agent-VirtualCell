

Symphony Compare is CASSIA's advanced multi-model ensemble system that orchestrates multiple AI models to reach consensus on cell type annotations. Think of it as a virtual panel of expert biologists debating and refining their analyses to arrive at the most accurate classification. This module is particularly valuable for **reference-based validation** where you need to verify annotations against known cell types or resolve ambiguous classifications.

## Core Architecture

The system operates on a three-movement symphony metaphor, orchestrating parallel model analysis, consensus detection, and iterative discussion rounds when models disagree.

```mermaid
flowchart TB
    A[Symphony Compare Input] --> B[Movement I: Initial Analysis]
    B --> C[Parallel Model Execution<br/>2-4 AI Models]
    C --> D[Consensus Detection]
    D --> E{Consensus ≥ Threshold?}
    E -->|Yes| F[Movement III: Synthesis]
    E -->|No| G[Movement II: Discussion Rounds]
    G --> H[Model Debate & Critique]
    H --> I[Refined Scoring]
    I --> D
    F --> J[Generate CSV & HTML Reports]
```

> [!TIP]
> The consensus threshold defaults to 2/3 (66.7%), meaning at least two out of three models must agree on the same cell type for consensus to be reached. This balanced threshold prevents premature agreement while ensuring efficient decision-making.

## Multi-Model Orchestration

Symphony Compare assigns unique researcher personas to each AI model, fostering diverse analytical perspectives that reduce individual model bias.

### Model Presets

The system provides curated model ensembles optimized for different use cases:

| Preset | Models Included | Use Case | Cost | Accuracy |
|--------|----------------|----------|------|----------|
| **budget** | DeepSeek V3.2, Grok 4 Fast, Kimi K2, Gemini Flash | Cost-effective testing, exploratory analysis | Low | Good |
| **premium** | Gemini 3 Pro, Claude Sonnet 4.5, GPT-5.1, Grok 4 | Production validation, critical decisions | High | Best |
| **custom** | User-specified list | Specific requirements | Variable | Variable |

Each model receives a distinguished researcher persona (e.g., "Dr. Ada Lovelace", "Dr. Alan Turing"), which influences their analytical approach and encourages diverse perspectives.
Sources: [symphony_compare.py](CASSIA_python/CASSIA/comparison/symphony_compare.py#L220-L240)

## Consensus Building Process

### Movement I: Initial Analysis

The system launches parallel LLM requests, each model independently analyzing the marker set against all candidate cell types. Each response must follow a structured format:

```
<celltype>Cell Type Name</celltype>
<reasoning>Detailed analysis of marker relevance...</reasoning>
<score>Numeric score 0-100</score>
```

This structured output enables reliable extraction of scores and reasoning for downstream processing.
Sources: [symphony_compare.py](CASSIA_python/CASSIA/comparison/symphony_compare.py#L275-L290)

### Consensus Detection

After initial analysis, the system identifies each model's "winner" (highest-scoring cell type) and calculates the consensus ratio:

```python
consensus_ratio = (count of models agreeing on winner) / (total successful models)
```

If `consensus_ratio >= consensus_threshold`, the system proceeds directly to final synthesis.
Sources: [symphony_compare.py](CASSIA_python/CASSIA/comparison/symphony_compare.py#L335-L350)

### Movement II: Discussion Rounds

When consensus isn't reached, Symphony Compare triggers structured debate rounds. Each model receives a specialized prompt containing:

1. **Original analysis request** (the initial prompt)
2. **All peer analyses** from previous round
3. **Specific instruction** to critique peers then provide refined analysis

The discussion template enforces a two-phase response:
- **Phase 1**: Critique each peer's analysis in `<discussion>` tags
- **Phase 2**: Provide refined scores using the standard `<celltype>`, `<reasoning>`, `<score>` format

This iterative process typically converges within 1-3 rounds, with models adjusting their scores based on compelling peer arguments.
Sources: [symphony_compare.py](CASSIA_python/CASSIA/comparison/symphony_compare.py#L390-L450)

### Movement III: Synthesis

The final phase aggregates results across all rounds, computing summary statistics for each cell type:

- **Mean score**: Average across all models in final round
- **Score range**: Min and max values showing inter-model agreement
- **Standard deviation**: Measure of model disagreement

These metrics provide quantitative confidence measures alongside the categorical consensus decision.
Sources: [symphony_compare.py](CASSIA_python/CASSIA/comparison/symphony_compare.py#L460-L490)

## API Reference

### symphonyCompare()

The primary function for multi-model cell type comparison with consensus building.

```python
from CASSIA import symphonyCompare

results = symphonyCompare(
    tissue="peripheral blood",
    celltypes=["T cell", "B cell", "NK cell", "Monocyte"],
    marker_set="CD3, CD4, CD8, CD19, CD20, CD16, CD56, CD14",
    species="human",
    model_preset="budget",
    output_dir="./results",
    enable_discussion=True,
    max_discussion_rounds=3,
    consensus_threshold=0.67,
    generate_report=True,
    verbose=True
)

print(f"Consensus: {results['consensus']}")
print(f"Confidence: {results['confidence']:.1%}")
```

#### Key Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `tissue` | str | Required | Tissue context (e.g., "blood", "brain", "liver") |
| `celltypes` | List[str] | Required | 2-4 cell types to compare |
| `marker_set` | str | Required | Comma-separated gene markers |
| `species` | str | "human" | Species being analyzed |
| `model_preset` | str | "budget" | "budget", "premium", or "custom" |
| `custom_models` | List[str] | None | Custom models when preset="custom" |
| `enable_discussion` | bool | True | Enable debate rounds when no consensus |
| `max_discussion_rounds` | int | 3 | Maximum discussion iterations |
| `consensus_threshold` | float | 2/3 | Fraction required for consensus |
| `generate_report` | bool | True | Generate interactive HTML report |
| `validate_api_key_before_start` | bool | True | Pre-validate API credentials |

#### Return Value

```python
{
    'results': [...],           # Full list of all model responses
    'consensus': 'T cell',     # Consensus cell type (or None)
    'confidence': 0.85,        # Confidence level (0-1)
    'csv_file': 'path/to/results.csv',
    'html_file': 'path/to/report.html',
    'summary': {
        'models_used': 3,
        'total_rounds': 2,
        'consensus_reached': True,
        'celltype_scores': {
            'T cell': {'mean': 85.0, 'min': 80.0, 'max': 90.0, 'std': 4.1},
            'B cell': {'mean': 45.0, 'min': 40.0, 'max': 50.0, 'std': 3.5},
            ...
        }
    },
    'dataframe': <pd.DataFrame>  # Results as DataFrame
}
```

Sources: [symphony_compare.py](CASSIA_python/CASSIA/comparison/symphony_compare.py#L65-L160)

## Output Formats

### CSV Output

The structured CSV file contains detailed results from all rounds:

| Column | Description |
|--------|-------------|
| `model` | AI model identifier |
| `researcher` | Researcher persona name |
| `round` | "initial", "discussion_1", "discussion_2", etc. |
| `status` | "success" or "error" |
| `{celltype}_score` | Numeric score (0-100) for each cell type |
| `{celltype}_reasoning` | Detailed reasoning for each score |
| `discussion` | Peer critique (discussion rounds only) |
| `tissue` | Tissue context |
| `species` | Species context |

This format enables downstream analysis and reproducibility.
Sources: [test_symphony_compare.py](Test/10_symphony_compare/test_symphony_compare.py#L155-L165)

### Interactive HTML Report

The HTML report provides a visual summary with:
- **Round-by-round summaries**: Track how opinions evolved
- **Score tables**: Color-coded highlighting (green=high, yellow=medium, red=low)
- **Detailed reasoning**: Expandable sections for full model arguments
- **Discussion transcripts**: Peer critiques and debates
- **Progress charts**: Visual score progression across rounds

The report uses responsive design with professional styling suitable for presentations or documentation.
Sources: [cell_type_comparison.py](CASSIA_python/CASSIA/evaluation/cell_type_comparison.py#L120-L400)

## Use Cases

### Reference-Based Validation

Symphony Compare excels at validating cluster annotations against known cell types:

```python
# Validate plasma cell cluster annotation
results = symphonyCompare(
    tissue="large intestine",
    celltypes=["Plasma cell", "B cell", "T cell", "Memory B cell"],
    marker_set="IGHG1, IGHG2, IGHG3, CD38, CD27, SDC1, MZB1, XBP1",
    model_preset="premium"
)

if results['consensus'] == "Plasma cell" and results['confidence'] > 0.8:
    print("✓ Annotation validated with high confidence")
else:
    print(f"⚠ Consensus suggests {results['consensus']}, review recommended")
```

### Ambiguous Cluster Resolution

For clusters with unclear identity, Symphony Compare provides a structured approach:

```python
# Resolve ambiguous immune cell cluster
results = symphonyCompare(
    tissue="peripheral blood",
    celltypes=["NK cell", "NKT cell", "Activated CD8 T cell", "Gamma delta T cell"],
    marker_set="NCAM1, KLRB1, TRGC1, TRDC, CD3D, CD8A, GZMB, NKG7",
    enable_discussion=True,
    max_discussion_rounds=3
)

# Examine score distribution
for ct, scores in results['summary']['celltype_scores'].items():
    if scores['mean'] > 70:
        print(f"{ct}: {scores['mean']:.1f} (std={scores['std']:.1f})")
```

### Cost-Optimized Testing

Use the budget preset for exploratory analysis:

```python
# Quick screening with budget models
results = symphonyCompare(
    tissue="brain",
    celltypes=["Astrocyte", "Oligodendrocyte", "Microglia"],
    marker_set="GFAP, AQP4, SLC1A2, MBP, PLP1, MOG, AIF1, CX3CR1",
    model_preset="budget",
    enable_discussion=False  # Disable for speed
)

# If results unclear, re-run with premium preset
if results['confidence'] < 0.6:
    print("Low confidence - re-running with premium models...")
    results = symphonyCompare(..., model_preset="premium", enable_discussion=True)
```

> [!TIP]
> For production-grade validation, use `model_preset="premium"` with `enable_discussion=True`. The additional cost is justified by the higher accuracy and reliability, especially for critical annotations or publications.

## Integration with CASSIA Pipeline

Symphony Compare can be integrated into batch annotation workflows as a validation step:

```python
from CASSIA import runCASSIA_batch, symphonyCompare

# Annotate clusters
annotations = runCASSIA_batch(
    tissue="lung",
    markers_df=markers,
    model="claude-sonnet-4.5"
)

# Validate ambiguous clusters
for cluster_id, annotation in annotations.items():
    if annotation['confidence'] < 0.7:
        # Cross-validate with Symphony Compare
        top_markers = annotation['top_15_markers']
        results = symphonyCompare(
            tissue="lung",
            celltypes=[annotation['celltype'], "Alternative 1", "Alternative 2"],
            marker_set=", ".join(top_markers),
            model_preset="premium"
        )
        
        # Update annotation if consensus differs
        if results['consensus'] != annotation['celltype'] and results['confidence'] > 0.8:
            print(f"Cluster {cluster_id}: {annotation['celltype']} → {results['consensus']}")
```

## Advanced Configuration

### Custom Model Selection

Define your own model ensemble:

```python
results = symphonyCompare(
    tissue="blood",
    celltypes=["T cell", "B cell"],
    marker_set="CD3, CD19",
    model_preset="custom",
    custom_models=[
        "anthropic/claude-3.7-sonnet",
        "openai/gpt-4-turbo",
        "google/gemini-2.5-pro-preview"
    ]
)
```

### Model Configuration

Modify model presets by editing `model_config.json`:

```json
{
  "presets": {
    "my_ensemble": [
      "anthropic/claude-3.7-sonnet",
      "google/gemini-2.5-pro-preview",
      "deepseek/deepseek-v3"
    ]
  },
  "personas": {
    "anthropic/claude-3.7-sonnet": "Dr. Shannon",
    "google/gemini-2.5-pro-preview": "Dr. Noether",
    "deepseek/deepseek-v3": "Dr. Turing"
  }
}
```

Sources: [symphony_compare.py](CASSIA_python/CASSIA/comparison/symphony_compare.py#L225-L250)

## Best Practices

1. **Start with budget preset** for exploratory analysis and hypothesis testing
2. **Enable discussion rounds** when validation is critical for publications or clinical decisions
3. **Use consensus threshold 0.67-0.75** for balanced decision-making
4. **Review HTML reports** to understand model reasoning and identify marker-specific disagreements
5. **Validate with tissue-specific contexts** - always provide accurate `tissue` and `species` parameters
6. **Combine with other validators** - use Symphony Compare alongside [Quality Scoring with Confidence Metrics](15-quality-scoring-with-confidence-metrics) for comprehensive validation

## Troubleshooting

### All Models Fail Authentication

If you see "ALL MODELS FAILED - AUTHENTICATION ERROR", verify your API key:

```bash
# Check environment variable
echo $OPENROUTER_API_KEY

# Or set directly in code
results = symphonyCompare(..., api_key="your-key-here")
```

### No Consensus Reached

If consensus isn't reached after maximum rounds:
- Increase `max_discussion_rounds` to 4-5
- Lower `consensus_threshold` slightly (e.g., 0.6)
- Examine the HTML report to understand if disagreement stems from ambiguity or marker quality
- Consider reviewing marker selection - markers may not sufficiently discriminate candidates

### High Score Variance

If `std` is high (>20) in summary statistics:
- Models disagree significantly, indicating ambiguity
- Consider adding more discriminating markers
- Review the discussion section in the HTML report to understand differing interpretations

## Next Steps

For comprehensive annotation workflows, consider combining Symphony Compare with:

- [Reference Agent Integration](20-reference-agent-integration) - Leverage knowledge bases for additional context
- [Quality Scoring with Confidence Metrics](15-quality-scoring-with-confidence-metrics) - Quantitative confidence assessment
- [HTML Report Generation and Customization](29-html-report-generation-and-customization) - Create publication-ready validation reports
- [runCASSIA_batch: Parallel Cluster Annotation](10-runcassia_batch-parallel-cluster-annotation) - Integrate Symphony Compare into batch workflows
