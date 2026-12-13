# Reports and Visualization

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/inst/python/CASSIA/agents/merging/merging_annotation.py](CASSIA_R/inst/python/CASSIA/agents/merging/merging_annotation.py)
- [CASSIA_R/inst/python/CASSIA/core/model_settings.py](CASSIA_R/inst/python/CASSIA/core/model_settings.py)
- [CASSIA_R/inst/python/CASSIA/data/model_settings.json](CASSIA_R/inst/python/CASSIA/data/model_settings.json)
- [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py](CASSIA_R/inst/python/CASSIA/evaluation/scoring.py)
- [CASSIA_R/inst/python/CASSIA/reports/generate_reports.py](CASSIA_R/inst/python/CASSIA/reports/generate_reports.py)
- [CASSIA_python/CASSIA/agents/merging/merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py)
- [CASSIA_python/CASSIA/data/model_settings.json](CASSIA_python/CASSIA/data/model_settings.json)
- [CASSIA_python/CASSIA/evaluation/scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py)
- [CASSIA_python/CASSIA/reports/generate_reports.py](CASSIA_python/CASSIA/reports/generate_reports.py)
- [CASSIA_python/README.md](CASSIA_python/README.md)
- [CASSIA_python/logo.png](CASSIA_python/logo.png)
- [CASSIA_python/logo2.png](CASSIA_python/logo2.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/single-cluster-analysis.md)

</details>



## Purpose and Scope

This page documents CASSIA's reporting and visualization capabilities. CASSIA generates multiple output formats to present cell type annotation results: interactive HTML reports with embedded visualizations, structured CSV files for downstream analysis, and JSON conversation logs for reproducibility. 

For information about the quality scoring system that produces the scores displayed in reports, see [Quality Scoring Agent](#8.3). For details on the output file formats and column specifications, see [Output Files](#10.3).

---

## Overview of Report Generation

CASSIA produces three main categories of output artifacts that work together to provide comprehensive analysis results:

| Output Type | Primary Use | Key Features |
|-------------|-------------|--------------|
| **HTML Reports** | Visual exploration and interpretation | Interactive elements, embedded charts, conversation tooltips |
| **CSV Files** | Downstream analysis and data processing | Structured tabular data, compatible with R/Python/Excel |
| **JSON Files** | Reproducibility and debugging | Complete conversation history, raw LLM responses |

### Report Generation Points

Reports are generated at multiple stages of the CASSIA workflow:

```mermaid
graph TD
    Batch["runCASSIA_batch()"] --> SummaryCSV["*_summary.csv"]
    Batch --> ConvJSON["*_conversations.json"]
    
    SummaryCSV --> Scoring["runCASSIA_score_batch()"]
    ConvJSON --> Scoring
    
    Scoring --> ScoredCSV["*_scored.csv"]
    Scoring --> AutoReport["Automatic HTML Report"]
    
    Pipeline["runCASSIA_pipeline()"] --> PipelineScored["*_scored.csv"]
    Pipeline --> PipelineMerged["*_merged.csv"]
    Pipeline --> PipelineFinal["*_FINAL_RESULTS.csv"]
    Pipeline --> PipelineReport["*_report.html"]
    
    ScoredCSV --> ManualGen["Manual Report Generation"]
    ManualGen --> CustomReport["Custom HTML Report"]
    
    style AutoReport fill:#e1f5ff
    style PipelineReport fill:#e1f5ff
    style CustomReport fill:#e1f5ff
```

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:314-534](), [CASSIA_python/CASSIA/reports/generate_reports.py:45-221]()

---

## Output File Types

### CSV File Outputs

CASSIA generates several CSV files throughout the analysis workflow. Each file serves a specific purpose and contains cumulative information from previous stages:

| File Pattern | Generated By | Contents | Typical Size |
|--------------|--------------|----------|--------------|
| `*_summary.csv` | `runCASSIA_batch()` | Cluster IDs, predicted cell types, marker genes, conversation history | Base file |
| `*_scored.csv` | `runCASSIA_score_batch()` | All summary data + quality scores (0-100) + scoring reasoning | +2 columns |
| `*_merged.csv` | `merge_annotations_all()` | All scored data + 3 levels of hierarchical groupings | +3 columns |
| `*_FINAL_RESULTS.csv` | `runCASSIA_pipeline()` | Complete pipeline output with all annotations, scores, and groupings | All columns |

**Key Column Names**:

```mermaid
graph LR
    Summary["Summary CSV Columns"] --> ClusterID["Cluster ID"]
    Summary --> PredGeneral["Predicted General Cell Type"]
    Summary --> PredDetailed["Predicted Detailed Cell Type"]
    Summary --> Markers["Top Marker Genes"]
    Summary --> Species["Species"]
    Summary --> Tissue["Tissue"]
    
    Scored["Additional in Scored CSV"] --> Score["Score"]
    Scored --> ScoringReason["Scoring_Reasoning"]
    
    Merged["Additional in Merged CSV"] --> Group1["Merged_Grouping_1<br/>(broad)"]
    Merged --> Group2["Merged_Grouping_2<br/>(detailed)"]
    Merged --> Group3["Merged_Grouping_3<br/>(very_detailed)"]
```

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:388-411](), [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:68-74]()

### JSON Conversation Files

Conversation files (`*_conversations.json`) store the complete interaction history with LLMs, structured by cluster:

```json
{
  "0": {
    "annotations": [
      "First annotation attempt with full reasoning...",
      "Refined annotation after validation feedback..."
    ],
    "validations": [
      "Validation check showing consistency issues...",
      "Validation confirmed consistency..."
    ],
    "formatting": "Final structured JSON output..."
  },
  "1": {
    "annotations": [...],
    "validations": [...],
    "formatting": "..."
  }
}
```

This structure allows the scoring agent to reconstruct the complete reasoning chain when evaluating annotation quality.

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:49-80]()

### HTML Report Files

HTML reports are self-contained files with embedded visualizations and interactive features. They are automatically generated with a `_report.html` suffix and require no external dependencies to view.

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:534-810]()

---

## HTML Report Structure

### Main Report Components

CASSIA generates interactive HTML reports using embedded CSS, JavaScript, and base64-encoded images. The report generation system creates different report types for different analysis contexts:

```mermaid
graph TD
    ReportGen["Report Generation System"]
    
    ReportGen --> BatchReport["Batch Analysis Report"]
    ReportGen --> ScoringReport["Scoring Report"]
    ReportGen --> SubclusterReport["Subclustering Report"]
    ReportGen --> EvalReport["Evaluation Report"]
    
    BatchReport --> BRComponents["Components"]
    BRComponents --> BRCluster["Cluster Navigation"]
    BRComponents --> BRAnnot["Annotation Display"]
    BRComponents --> BRConv["Conversation Tooltips"]
    
    ScoringReport --> SRComponents["Components"]
    SRComponents --> SRScore["Score Distribution Chart"]
    SRComponents --> SRMetrics["Summary Metrics"]
    SRComponents --> SRSamples["Sample Results Table"]
    
    SubclusterReport --> SCComponents["Components"]
    SCComponents --> SCTable["Main/Subtype Table"]
    SCComponents --> SCMarkers["Marker Popup Modals"]
    SCComponents --> SCReason["Reasoning Boxes"]
    
    style BatchReport fill:#e1f5ff
    style ScoringReport fill:#fff4e1
    style SubclusterReport fill:#f0fdf4
    style EvalReport fill:#fef2f2
```

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:45-527]()

### Batch Analysis Report Structure

The primary report type displays all cluster annotations in a navigable format:

```mermaid
graph TD
    HTMLDoc["HTML Document"] --> Head["<head> Section"]
    HTMLDoc --> Body["<body> Section"]
    
    Head --> CSS["Embedded CSS<br/>Styling"]
    Head --> JS["Embedded JavaScript<br/>Interactivity"]
    
    Body --> Container["Main Container"]
    Container --> Header["Report Header<br/>Title + Metadata"]
    Container --> ClusterList["Cluster List<br/>Navigation Links"]
    Container --> ClusterSections["Cluster Sections"]
    
    ClusterSections --> ClusterCard["Cluster Card"]
    ClusterCard --> CardHeader["Cluster ID + Score"]
    ClusterCard --> Annotation["Main/Sub Cell Types"]
    ClusterCard --> Markers["Top Marker Genes"]
    ClusterCard --> Details["Collapsible Details"]
    
    Details --> ConvHistory["Conversation History<br/>(tooltips)"]
    Details --> Reasoning["Annotation Reasoning"]
    Details --> ScoreReason["Score Reasoning"]
```

The report uses specific CSS classes for styling and JavaScript for interactive elements:

**Key CSS Classes**:
- `.cluster-card` - Individual cluster display containers [CASSIA_python/CASSIA/reports/generate_reports.py:698-710]()
- `.annotation-section` - Cell type annotation display [CASSIA_python/CASSIA/reports/generate_reports.py:711-724]()
- `.score-badge` - Color-coded score indicators [CASSIA_python/CASSIA/reports/generate_reports.py:725-742]()
- `.tooltip` - Hover-activated conversation history display [CASSIA_python/CASSIA/reports/generate_reports.py:767-785]()

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:534-810]()

### Interactive Features

Reports include several interactive elements implemented with JavaScript:

| Feature | Trigger | Functionality | Implementation |
|---------|---------|---------------|----------------|
| **Navigation Links** | Click | Smooth scroll to cluster section | `scrollIntoView({behavior: "smooth"})` |
| **Conversation Tooltips** | Hover on 📋 icon | Display full conversation history | CSS `:hover` + absolute positioning |
| **Collapsible Details** | Click "Show Details" | Expand/collapse additional information | JavaScript `display` toggle |
| **Marker Popups** | Click "Show Markers" (subclustering) | Modal with full marker list | JavaScript modal overlay |

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:767-785](), [CASSIA_python/CASSIA/reports/generate_reports.py:312-344]()

### Score Visualization

Scoring reports include embedded matplotlib/seaborn charts converted to base64-encoded PNG images:

```mermaid
graph LR
    Data["Score Data"] --> Matplotlib["matplotlib.pyplot"]
    Matplotlib --> Figure["Create Figure"]
    Figure --> Seaborn["seaborn.histplot()"]
    Seaborn --> Buffer["BytesIO Buffer"]
    Buffer --> Base64["base64.b64encode()"]
    Base64 --> HTML["Embed in HTML<br/><img src='data:image/png;base64,...'>"]
```

The chart generation adapts to the score scale:
- **0-100 Scale**: Binned histogram with 5 bins (0-20, 20-40, 40-60, 60-80, 80-100)
- **0-5 Scale**: Discrete histogram with 6 bins (backward compatibility for older scoring systems)

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:62-99]()

### Subclustering Report Specifics

Subclustering reports use a specialized format optimized for displaying hierarchical cell type information:

**Report Structure**:
1. **Main Table**: Shows cluster ID, main cell type, sub cell type, and reasoning
2. **Marker Display**: Button-triggered modal popups for full marker lists
3. **Reasoning Boxes**: Styled containers with markdown-to-HTML conversion

**Markdown Conversion**: The report system converts basic markdown syntax to HTML for better formatting in reasoning sections:
- `**text**` → `<strong>text</strong>` (bold)
- `*text*` → `<em>text</em>` (italic)
- Newlines → `<br>` (line breaks)

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:251-376](), [CASSIA_python/CASSIA/reports/generate_reports.py:238-249]()

---

## Score Interpretation

### Score Scale and Bands

CASSIA uses a **0-100 scale** for quality scoring, where the LLM evaluates the correctness and comprehensiveness of annotations based on marker gene evidence and reasoning quality.

| Score Range | Confidence Level | Interpretation | Recommended Action |
|-------------|------------------|----------------|-------------------|
| **90-100** | High | Strong evidence supports the annotation. Multiple markers align with the predicted cell type. | Accept annotation |
| **76-89** | Good | Adequate evidence with minor uncertainties. Most markers support the prediction. | Generally acceptable; review if critical |
| **<75** | Low | Insufficient evidence or inconsistencies detected. Limited marker support. | Run through Annotation Boost Agent; consider alternative interpretations |

The scoring system evaluates multiple aspects of annotation quality:

```mermaid
graph TD
    Scoring["Quality Scoring Criteria"] --> Correctness["Scientific Correctness"]
    Scoring --> Balance["Marker Balance"]
    Scoring --> Comprehensiveness["Comprehensive View"]
    
    Correctness --> MarkerAlign["Do markers align with<br/>predicted cell type?"]
    Correctness --> BioAccuracy["Is annotation biologically<br/>accurate?"]
    
    Balance --> MarkerWeight["Are all top markers<br/>considered?"]
    Balance --> NoOverfocus["Avoids over-focusing<br/>on single marker?"]
    Balance --> Ranking["Considers marker<br/>rank/importance?"]
    
    Comprehensiveness --> CellPop["Captures general picture<br/>of population?"]
    Comprehensiveness --> NoMisclass["No obvious<br/>misclassifications?"]
```

**Scoring Prompt Evaluation Points** (from prompt):
1. Correctness of annotations
2. Balanced consideration of multiple markers rather than over-focusing on a specific one
3. Ability to capture the general picture of cell populations
4. Consideration of marker rank (first markers are more important)
5. Scientific accuracy

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:83-140](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md:79-86]()

### Score Display in Reports

Scores are displayed with color-coded badges and accompanying reasoning:

```mermaid
graph LR
    ScoreValue["Score Value"] --> ColorBadge["Color-Coded Badge"]
    ColorBadge --> High["90-100<br/>Green Background"]
    ColorBadge --> Good["76-89<br/>Yellow Background"]
    ColorBadge --> Low["<75<br/>Red Background"]
    
    ScoreValue --> Reasoning["Score Reasoning Text"]
    Reasoning --> ReasonBox["Detailed Explanation<br/>from Scoring Agent"]
```

The scoring reasoning text explains the rationale behind each score, citing specific markers and potential issues.

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:725-742]()

### Score-Based Workflow Decisions

In pipeline mode, scores automatically trigger conditional logic:

```mermaid
graph TD
    Score["Quality Score"] --> Check{Score >= Threshold?}
    Check -->|Yes| Accept["High Quality Path"]
    Check -->|No| Boost["Annotation Boost Path"]
    
    Accept --> Merge["Optional Merging"]
    Merge --> Final["Final Results"]
    
    Boost --> Refine["Iterative Refinement"]
    Refine --> GeneCheck["<check_genes> Loop"]
    GeneCheck --> NewAnnotation["Refined Annotation"]
    NewAnnotation --> Merge
```

The default threshold is **75**, configurable via the `score_threshold` parameter in `runCASSIA_pipeline()`.

**Sources**: [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md:79-86]()

---

## Report Generation Functions

### Automatic Report Generation

The `runCASSIA_score_batch()` function automatically generates HTML reports unless explicitly disabled:

```python
# Automatic report generation (default)
CASSIA.runCASSIA_score_batch(
    input_file="my_annotation_summary.csv",
    output_file="my_annotation_scored.csv",
    model="openai/gpt-5.1",
    provider="openrouter",
    generate_report=True  # Default behavior
)
# Generates: my_annotation_scored_report.html
```

The automatic generation occurs after all scoring completes and saves the report with a `_report.html` suffix.

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:504-527]()

### Manual Report Generation

Reports can be generated manually from existing CSV files using the report generation module:

```python
from CASSIA.reports.generate_batch_report import generate_batch_html_report_from_data

# Load your data
import pandas as pd
df = pd.read_csv("my_annotation_scored.csv")

# Generate report
generate_batch_html_report_from_data(
    rows=df.to_dict('records'),
    output_path="custom_report.html",
    report_title="Custom Analysis Report"
)
```

This allows regenerating reports with different settings or creating reports from modified data.

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:507-524]()

### Report Generation in Pipeline Mode

The `runCASSIA_pipeline()` function generates a comprehensive report that includes all pipeline stages:

```mermaid
graph TD
    Pipeline["runCASSIA_pipeline()"] --> Stage1["Stage 1: Annotation"]
    Stage1 --> Stage2["Stage 2: Scoring"]
    Stage2 --> Stage3["Stage 3: Conditional Boost"]
    Stage3 --> Stage4["Stage 4: Merging"]
    
    Stage4 --> FinalCSV["*_FINAL_RESULTS.csv"]
    FinalCSV --> ReportGen["Report Generation"]
    
    ReportGen --> Sections["Report Sections"]
    Sections --> Summary["Summary Statistics"]
    Sections --> ScoreDist["Score Distribution"]
    Sections --> ByCluster["Per-Cluster Details"]
    Sections --> Merged["Hierarchical Groupings"]
    
    style ReportGen fill:#e1f5ff
```

Pipeline reports include additional information not present in basic reports:
- Annotation boost iterations (if triggered)
- Three levels of merged groupings
- Complete workflow provenance

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:504-527]()

### Subclustering Report Generation

Subclustering analyses generate specialized reports with a different structure:

```python
CASSIA.runCASSIA_subclusters(
    input_marker="markers.csv",
    major_cluster_name="0",
    model="anthropic/claude-sonnet-4.5",
    provider="openrouter"
)
# Generates: subclustering_batch_results.html
```

The report includes:
- Main cell type for the major cluster
- Sub-population predictions
- Key distinguishing markers for each sub-population
- Reasoning for sub-cluster identification

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:251-376]()

---

## Visualization Components

### Score Distribution Charts

The primary visualization in scoring reports is a histogram showing the distribution of quality scores across all clusters:

```mermaid
graph TD
    ChartGen["Chart Generation"] --> CreateFig["plt.figure(figsize=(14, 7))"]
    CreateFig --> SetStyle["sns.set_theme(style='whitegrid')"]
    SetStyle --> Histogram["sns.histplot()"]
    
    Histogram --> Bins{Score Scale?}
    Bins -->|0-100| Continuous["5 bins: 0-20, 20-40, 40-60,<br/>60-80, 80-100"]
    Bins -->|0-5| Discrete["6 bins: 0, 1, 2, 3, 4, 5"]
    
    Continuous --> Annotate["Add count labels<br/>on each bar"]
    Discrete --> Annotate
    
    Annotate --> SaveBuffer["Save to BytesIO buffer"]
    SaveBuffer --> Encode["base64.b64encode()"]
    Encode --> Embed["Embed in HTML as<br/>data URL"]
```

**Chart Styling**:
- Color palette: `sns.color_palette("crest", 6)` for consistent coloring
- Grid: Y-axis gridlines with `linestyle='--', alpha=0.7`
- Annotations: Count values displayed on top of each bar
- Size: 14x7 inches for readability

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:62-99]()

### Sample Results Tables

Reports include tables showing example annotations for each score band or score value:

```mermaid
graph TD
    Table["Sample Results Table"] --> Header["Column Headers"]
    Header --> ClusterCol["Cluster ID"]
    Header --> PredCol["Predicted Cell Type"]
    Header --> ScoreCol["Score"]
    Header --> ReasonCol["Reasoning<br/>(truncated)"]
    
    Table --> Rows["Table Rows"]
    Rows --> Sampling{Sampling Strategy}
    
    Sampling -->|0-100 Scale| BinSample["Up to 5 samples<br/>per score bin"]
    Sampling -->|0-5 Scale| ScoreSample["Up to 5 samples<br/>per score value"]
    
    BinSample --> Format["Format and<br/>Display"]
    ScoreSample --> Format
```

The sampling ensures representation across the full score range while keeping the report size manageable.

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:139-167]()

### Metrics Summary Display

Summary statistics are displayed in a styled box at the top of scoring reports:

| Metric | Description | Calculation |
|--------|-------------|-------------|
| **Mean Score** | Average quality score | `df['Score'].mean()` |
| **Median Score** | Middle value of score distribution | `df['Score'].median()` |
| **Min/Max Score** | Range of observed scores | `df['Score'].min()` / `.max()` |
| **Std Score** | Score variability | `df['Score'].std()` |
| **Count** | Total number of clusters scored | `len(df)` |
| **Score Ratio** | Percentage of maximum possible score | `(sum / (count * 100)) * 100` |

For 0-5 scale scoring (legacy), additional ratio metrics are calculated for each score value (perfect, very good, good, partial, poor, nonsensical).

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:13-43](), [CASSIA_python/CASSIA/reports/generate_reports.py:101-120]()

---

## Report File Naming Conventions

CASSIA follows consistent naming conventions for output files to maintain workflow traceability:

```mermaid
graph TD
    Base["Base Name<br/>'MyAnalysis'"] --> Batch["runCASSIA_batch()"]
    
    Batch --> Summary["MyAnalysis_summary.csv"]
    Batch --> Conv["MyAnalysis_conversations.json"]
    
    Summary --> Scoring["runCASSIA_score_batch()"]
    Conv --> Scoring
    
    Scoring --> Scored["MyAnalysis_scored.csv"]
    Scoring --> Report["MyAnalysis_scored_report.html"]
    
    Scored --> Merge["merge_annotations_all()"]
    Merge --> Merged["MyAnalysis_merged.csv"]
    
    Pipeline["runCASSIA_pipeline()"] --> Final["MyAnalysis_FINAL_RESULTS.csv"]
    Pipeline --> PipelineReport["MyAnalysis_report.html"]
```

**Automatic File Detection**: When scoring, CASSIA automatically detects the corresponding conversations JSON file by pattern matching:
1. `{base}_summary.csv` → looks for `{base}_conversations.json`
2. `{base}_scored.csv` → looks for `{base}_conversations.json` (re-scoring)
3. `{base}.csv` → looks for `{base}_conversations.json` (fallback)

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:349-374]()

---

## Customization and Extension

### Styling Customization

HTML reports use embedded CSS that can be customized by modifying the report generation templates. Key style sections:

| Style Section | Controls | Location in Code |
|--------------|----------|------------------|
| `.container` | Main report container, padding, background | Line ~574 |
| `.cluster-card` | Individual cluster appearance | Line ~698 |
| `.score-badge` | Score color coding thresholds | Line ~725 |
| `.tooltip` | Conversation history popup styling | Line ~767 |

The CSS is embedded directly in the HTML generation functions, requiring code modification to change styles.

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:561-810]()

### Report Template Locations

Different report types use different generation functions:

| Report Type | Function Name | Source File |
|-------------|---------------|-------------|
| Batch Analysis | `generate_batch_html_report_from_data()` | `reports/generate_batch_report.py` |
| Scoring/Evaluation | `generate_html_report()` | `reports/generate_reports.py` |
| Subclustering | `generate_subclustering_report()` | `reports/generate_reports.py` |
| Analysis History | `generate_analysis_html_report()` | `reports/generate_reports.py` |

Each function accepts parameters for customization such as `report_title`, `html_report_path`, and `model_name`.

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:45-527]()

### Adding Custom Sections

To add custom sections to reports, modify the HTML template strings within the generation functions. The general pattern:

1. Collect additional data needed for the new section
2. Create HTML content with proper styling
3. Insert into the main HTML template at the desired position
4. Ensure CSS classes are defined for styling

Example structure for adding a new section:
```python
custom_section = f"""
<div class="section">
    <h2>Custom Section Title</h2>
    <p>Custom content goes here...</p>
    {custom_data_html}
</div>
"""
# Insert into main template
```

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:169-217]()

---

## Report Generation Flow

### Complete Report Generation Pipeline

The following diagram shows how data flows through the system to produce final reports:

```mermaid
graph TD
    Input["Marker Gene Data"] --> Annotation["runCASSIA_batch()"]
    
    Annotation --> OutputCSV["*_summary.csv<br/>Structured annotation data"]
    Annotation --> OutputJSON["*_conversations.json<br/>Complete LLM interactions"]
    
    OutputCSV --> Scoring["runCASSIA_score_batch()"]
    OutputJSON --> Scoring
    
    Scoring --> ScoredCSV["*_scored.csv<br/>Annotations + quality scores"]
    
    ScoredCSV --> ReportGen["generate_batch_html_report_from_data()"]
    
    ReportGen --> ProcessData["Process DataFrame<br/>to row dictionaries"]
    ProcessData --> BuildHTML["Build HTML Structure"]
    
    BuildHTML --> Header["Create Header<br/>Title + Metadata"]
    BuildHTML --> NavLinks["Create Navigation Links"]
    BuildHTML --> ClusterCards["Generate Cluster Cards"]
    
    ClusterCards --> ForEach["For each cluster:"]
    ForEach --> CardHeader["Cluster ID + Score Badge"]
    ForEach --> Annotations["Main/Sub Cell Types"]
    ForEach --> Markers["Top Marker Genes"]
    ForEach --> ConvTooltip["Conversation History<br/>(as tooltip)"]
    ForEach --> ScoreReason["Score Reasoning"]
    
    NavLinks --> FinalHTML["Assembled HTML Document"]
    ClusterCards --> FinalHTML
    Header --> FinalHTML
    
    FinalHTML --> WriteFile["Write to *_report.html"]
    
    style OutputCSV fill:#e1f5ff
    style OutputJSON fill:#fff4e1
    style ScoredCSV fill:#f0fdf4
    style FinalHTML fill:#fef2f2
```

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:504-527](), [CASSIA_python/CASSIA/reports/generate_reports.py:534-810]()

### Visualization Data Flow

Chart generation follows a separate path that integrates with HTML assembly:

```mermaid
graph LR
    ScoredData["Scored DataFrame"] --> ExtractScores["Extract 'Score' column"]
    ExtractScores --> Matplotlib["Create matplotlib figure"]
    
    Matplotlib --> ConfigPlot["Configure plot:<br/>- Size (14x7)<br/>- Style (whitegrid)<br/>- Palette (crest)"]
    
    ConfigPlot --> DrawHist["Draw histogram<br/>seaborn.histplot()"]
    DrawHist --> Annotate["Add bar labels<br/>with counts"]
    
    Annotate --> SaveBuffer["Save to BytesIO<br/>as PNG"]
    SaveBuffer --> Encode["Base64 encode"]
    Encode --> EmbedHTML["Embed as data URL<br/>in HTML <img> tag"]
```

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:62-99]()

---

## Integration with Other Components

### Conversation History Integration

The scoring system uses conversation histories to provide context for quality evaluation:

```mermaid
graph TD
    ConvJSON["*_conversations.json"] --> LoadJSON["Load JSON data<br/>json.load()"]
    LoadJSON --> ClusterData["Per-cluster data structure"]
    
    ClusterData --> Annotations["annotations: [list]"]
    ClusterData --> Validations["validations: [list]"]
    ClusterData --> Formatting["formatting: string"]
    
    Annotations --> Interleave["Interleave annotations<br/>and validations"]
    Validations --> Interleave
    Formatting --> Append["Append to history"]
    
    Interleave --> History["Complete history string"]
    Append --> History
    
    History --> ScoringPrompt["Include in scoring prompt"]
    History --> ReportDisplay["Display in report tooltips"]
```

The `get_conversation_history_from_json()` function reconstructs the conversation flow by interleaving annotation attempts with validation feedback.

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:49-80]()

### Model Settings Integration

Reports display model information pulled from the model settings system:

```mermaid
graph LR
    Settings["model_settings.json"] --> Resolve["resolve_model_name()"]
    Resolve --> ModelID["Actual model identifier"]
    
    UserInput["User-specified model"] --> Resolve
    
    ModelID --> FunctionCall["runCASSIA_score_batch()"]
    FunctionCall --> ReportMeta["Report metadata section"]
    
    ReportMeta --> DisplayModel["Model: {model_name}"]
    ReportMeta --> DisplayProvider["Provider: {provider}"]
```

**Sources**: [CASSIA_python/CASSIA/core/model_settings.py:166-236](), [CASSIA_python/CASSIA/evaluation/scoring.py:341-347]()

---

## Performance and Scalability

### Report Size Considerations

HTML reports can grow large for analyses with many clusters. File size scales with:

| Factor | Impact | Mitigation |
|--------|--------|------------|
| **Number of clusters** | ~10-20 KB per cluster | Paginate for >100 clusters |
| **Conversation length** | Proportional to validation iterations | Store in collapsed sections |
| **Embedded images** | ~50-100 KB per chart | Use PNG compression |
| **Base64 encoding** | +33% overhead | Consider external image files for very large analyses |

For typical analyses (10-50 clusters), report files range from 500 KB to 2 MB.

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:62-99]()

### Report Generation Time

Report generation is generally fast relative to LLM analysis time:

- **HTML assembly**: <1 second for 50 clusters
- **Chart generation**: 1-2 seconds per chart
- **Total overhead**: <5 seconds for typical reports

The `generate_report` parameter in `runCASSIA_score_batch()` allows disabling automatic generation when reports are not needed (e.g., in programmatic pipelines).

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:314-333]()

---

## Troubleshooting Report Issues

### Common Report Generation Errors

| Error | Cause | Solution |
|-------|-------|----------|
| "Conversations JSON not found" | Missing `*_conversations.json` file | Ensure `runCASSIA_batch()` completed successfully; check file paths |
| "No score column found" | Trying to generate scoring report from unscored data | Run `runCASSIA_score_batch()` first |
| Empty or corrupted HTML | Character encoding issues | Check that input CSV uses UTF-8 encoding |
| Missing charts | matplotlib/seaborn import failure | Verify visualization dependencies installed |

**Sources**: [CASSIA_python/CASSIA/evaluation/scoring.py:349-384](), [CASSIA_python/CASSIA/reports/generate_reports.py:377-437]()

### Debugging Report Content

To debug report generation issues:

1. **Check intermediate CSV files**: Verify data integrity before report generation
2. **Test manual generation**: Use `generate_batch_html_report_from_data()` directly with sample data
3. **Inspect conversation JSON**: Ensure valid JSON structure with expected keys
4. **Review error messages**: Report generation exceptions include traceback information

**Sources**: [CASSIA_python/CASSIA/reports/generate_reports.py:377-437]()

---

## Summary

CASSIA's reporting system provides:

- **Multiple output formats**: CSV for analysis, JSON for reproducibility, HTML for visualization
- **Automatic generation**: Reports created by default after scoring operations  
- **Interactive features**: Navigation, tooltips, collapsible sections
- **Visual analytics**: Score distributions, sample displays, metrics summaries
- **Score interpretation**: 0-100 scale with clear action thresholds
- **Flexible generation**: Automatic or manual, with customization options
- **Integrated workflow**: Reports incorporate all pipeline stages

For details on the data that populates these reports, see [Input Data Formats](#10.1) and [Output Files](#10.3). For information on the scoring system that generates quality metrics, see [Quality Scoring Agent](#8.3).

---