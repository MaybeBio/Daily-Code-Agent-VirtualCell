

CASSIA employs a sophisticated multi-agent prompt architecture designed for robust cell type annotation accuracy. The system uses carefully engineered system prompts across different agent types, each optimized for specific tasks within the annotation workflow. This documentation explores CASSIA's prompt engineering patterns, system prompt versions, and customization strategies for advanced users.

## System Prompt Architecture Overview

CASSIA's prompt engineering follows a modular multi-agent pattern where specialized agents receive distinct system prompts tailored to their specific responsibilities. The architecture separates concerns across annotation, validation, formatting, and reference retrieval tasks, enabling each agent to focus on its core competency while maintaining consistency through structured communication protocols.

The system prompt framework supports three validator evolution stages (v0, v1, v2), two main annotation contexts (tissue-aware vs tissue-blind), and multiple search strategies for iterative analysis. Each prompt version incorporates domain-specific knowledge about single-cell RNA sequencing analysis, ensuring that LLMs operate within scientifically grounded constraints.

![CASSIA Prompt Architecture](https://github.com/ElliotXie/CASSIA/blob/main/docs/finallogo.png?raw=true)

```mermaid
graph TB
    A[User Input: Marker List + Context] --> B[Final Annotation Agent]
    B --> C{Validator Selection}
    C -->|v0| D[Validator v0 - Basic]
    C -->|v1| E[Validator v1 - Enhanced]
    C -->|v2| F[Validator v2 - Tissue-Agnostic]
    
    D --> G{Validation Passed?}
    E --> G
    F --> G
    
    G -->|Yes| H[Formatting Agent - Standard]
    G -->|No| I["Formatting Agent - Failed Analysis"]
    
    H --> J[Structured JSON Output]
    I --> J
    
    K[Reference Agent] -.Optional Context.-> B
    L[Annotation Boost] -.Iterative Deep Dive.-> B
    
    style B fill:#e1f5ff
    style D fill:#fff4e1
    style E fill:#fff4e1
    style F fill:#fff4e1
    style H fill:#e8f5e9
    style I fill:#ffebee
```

## Agent System Prompts and Versions

CASSIA's system prompts are organized by agent type, with evolution versions that progressively enhance capabilities. The core agents include the Final Annotation Agent, Coupling Validator Agent, and Formatting Agent, each receiving carefully crafted system instructions that guide their behavior and output format.

### Final Annotation Agent System Prompts

The Final Annotation Agent serves as the primary decision-maker in cell type annotation, receiving either v1 (tissue-aware) or v2 (tissue-blind) system prompts depending on the analysis context. The v1 prompt assumes known tissue origin and includes step-by-step instructions for marker analysis, while v2 prompt adds tissue type inference capabilities when origin is unspecified.

The v1 prompt instructs the agent to: extract key functional markers, identify cell type markers, cross-reference databases, determine general cell type, identify top 3 probable subtypes, and provide a concise summary. This structured approach ensures comprehensive analysis while maintaining traceability of reasoning steps.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L196-L236)

**Final Annotation Agent v1 Structure:**
```python
final_annotation_system_v1 = """
You are a professional computational biologist with expertise in scRNA-seq.
A list of highly expressed markers ranked by expression intensity will be provided.

Steps to Follow:
1. List Key Functional Markers with role explanations
2. List Key Cell Type Markers with role explanations  
3. Cross-reference Known Databases and literature
4. Determine Most Probable General Cell Type
5. Identify Top 3 Most Probable Sub Cell Types (ranked)
6. Provide Concise Summary of Analysis

Include step-by-step reasoning. State "FINAL ANNOTATION COMPLETED" when done.
"""
```

The v2 variant adds critical tissue inference capabilities (Step 4: Determine possible tissue type) before proceeding to cell type identification, making it suitable for exploratory analyses where tissue origin is unknown.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L216-L236)

### Coupling Validator Agent System Prompts

The Coupling Validator implements CASSIA's signature validation pattern with three evolutionary versions (v0, v1, v2) offering progressively sophisticated validation criteria. All versions assess marker consistency and consider mixed cell type possibilities, but v2 adds tissue-agnostic validation capabilities.

**Validator Evolution Comparison:**

| Version | Validation Focus | Mixed Cell Detection | Tissue Context | Output Format |
|---------|------------------|---------------------|----------------|---------------|
| **v0** | Basic marker consistency | Basic support | Tissue-specific | Simple pass/fail with feedback |
| **v1** | Enhanced consistency | Improved sensitivity | Tissue-specific | Structured output format |
| **v2** | Marker + tissue validation | Advanced detection | Tissue-agnostic inference | Structured with tissue consistency checks |

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L237-L277)

**Coupling Validator v2 - Most Advanced:**
```python
coupling_validator_system_v2 = """
You are an expert biologist specializing in single-cell analysis. 
Your critical role is to validate the final annotation results for a cell cluster 
where the tissue of origin is not specified.

Steps to Follow:
1. Marker Consistency: Verify markers in provided list and consistency with cell type
2. Tissue-Agnostic Validation: Ensure suggested possible tissues match marker expression
3. Mixed Cell Type Consideration: Flag only when multiple distinct types are strongly 
   supported by high-ranking markers

Output Format:
If pass:
  Validation result: VALIDATION PASSED
If failed:
  Validation result: VALIDATION FAILED
  Feedback: Detailed feedback and revision instructions
"""
```

> [!TIP]
> Validator versions are not backward compatible—v2 introduces tissue-agnostic validation logic that requires different prompt context. When switching validator versions, ensure the corresponding final annotation prompt (v1 vs v2) is aligned to maintain workflow coherence.

### Formatting Agent System Prompts

The Formatting Agent receives three distinct system prompts depending on analysis outcome and context: `formatting_system_tissue_blind`, `formatting_system_non_tissue_blind`, and `formatting_system_failed`. Each prompt enforces strict JSON output formatting with proper escaping requirements, ensuring downstream processing reliability.

The tissue-blind formatter includes `possible_tissues` field in the output JSON, while the standard formatter focuses on main_cell_type, sub_cell_types, and possible_mixed_cell_types. The failed analysis formatter provides detailed feedback on what went wrong and suggested next steps for troubleshooting.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L299-L341)

## Prompt Construction and Workflow Integration

The user-facing prompt is dynamically constructed using the `construct_prompt` function, which integrates static system prompts with runtime data including marker lists, tissue context, species information, and additional dataset metadata. This construction follows a template-based approach that ensures consistency across different analysis scenarios.

**Prompt Construction Flow:**
```mermaid
flowchart LR
    A[User Data Input] --> B{Has Tissue Info?}
    B -->|Yes| C[Include Tissue in Prompt]
    B -->|No/None| D[Omit Tissue Reference]
    C --> E[Add Ranked Marker List]
    D --> E
    E --> F{Has Additional Info?}
    F -->|Yes| G[Append Additional Context]
    F -->|No| H[Use Standard Template]
    G --> I[Final Prompt]
    H --> I
    I --> J[Submit to Annotation Agent]
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L108-L119)

The `construct_prompt` function assembles the final prompt by:
1. Starting with species context ("annotate a single-cell {species} dataset")
2. Conditionally adding tissue context if provided
3. Inserting comma-separated ranked marker list
4. Optionally appending additional dataset information

This modular construction allows the same core analysis logic to handle diverse annotation scenarios while maintaining prompt coherence.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L108-L119)

## Multi-Agent Conversation Management

CASSIA implements a sophisticated conversation orchestration pattern where agents communicate through structured message passing. The Agent class maintains conversation history and supports iterative refinement loops, enabling the system to recover from validation failures through targeted feedback incorporation.

**Conversation Loop Mechanism:**

The analysis workflow implements a maximum of 3 validation iterations, where failed annotations trigger refined prompts incorporating specific validator feedback. The `final_annotation` function manages the annotation conversation with a maximum of 5 internal iterations per validation round, providing multiple opportunities for the agent to reach completion.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L122-L147), [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L361-L426)

**Refined Prompt Construction on Validation Failure:**
```python
if iteration > 1:
    current_prompt = f"""Previous annotation attempt failed validation. 
    Please review your previous response and the validation feedback, 
    then provide an updated annotation:

Previous response: {final_annotation_conversation[-1][1]}
Validation feedback: {validation_result}
Original prompt: {prompt}

Please provide an updated annotation addressing the validation feedback."""
```

This feedback-aware prompt construction enables the system to iteratively improve annotations based on validator critiques, a key mechanism for achieving high accuracy in complex cell type identification scenarios.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L367-L375)

## Reference Agent Prompt Engineering

The Reference Agent implements a sophisticated ReAct (Reasoning + Acting) pattern for intelligent reference document retrieval and context injection. The agent uses a TWO-STEP workflow: first assessing marker complexity to determine if reference is needed, then selecting specific references from a router based on marker profiles.

**Reference Agent System Prompt Strategy:**

The agent operates without a traditional system prompt, instead using dynamically constructed task-specific prompts at each ReAct step. Step 1 prompts focus on complexity assessment and preliminary cell type inference, while Step 2 prompts present the reference router and request specific reference selections.

Sources: [reference_agent.py](CASSIA_python/CASSIA/agents/reference_agent/reference_agent.py#L35-L120)

**Reference Retrieval Workflow:**
```mermaid
sequenceDiagram
    participant U as User
    participant RA as ReferenceAgent
    participant LLM1 as Complexity LLM
    participant LLM2 as Selection LLM
    participant Ref as Reference Index
    
    U->>RA: get_reference_for_markers(markers, tissue, species)
    RA->>LLM1: Assess complexity + determine if reference needed
    LLM1-->>RA: complexity_score + requires_reference + preliminary_cell_type
    
    alt requires_reference == True
        RA->>LLM2: Present reference router + request selections
        LLM2-->>RA: selected_references + reasoning
        RA->>Ref: Load selected references
        Ref-->>RA: Extracted content sections
        RA->>RA: Format content for injection
    end
    
    RA-->>U: Structured result with content/references_used
```

The agent supports depth configuration ('summary', 'detailed', or 'auto') and maximum content length parameters, enabling fine-tuned control over reference granularity. The `skip_llm` parameter allows rule-based reference selection without complexity assessment for performance-critical scenarios.

Sources: [reference_agent.py](CASSIA_python/CASSIA/agents/reference_agent/reference_agent.py#L79-L120)

## Marker Extraction Prompts

For building custom reference databases, CASSIA provides specialized prompts for extracting marker gene information from scientific papers. The `extract_markers_from_paper.md` prompt instructs LLMs to systematically extract cell types, positive/negative markers with expression levels, differentiation criteria, and potential pitfalls in a structured YAML format.

**Marker Extraction Prompt Structure:**
```markdown
You are an expert in single-cell RNA sequencing analysis. 
Extract marker gene information from scientific papers to create 
a reference for cell type annotation.

What to Extract:
1. Cell Types: List all cell types and subtypes with their markers
2. Markers: Positive markers (highly expressed), Negative markers (absent/low), 
   Expression levels (high/moderate/low/present/absent)
3. Differentiation: How to distinguish similar cell types using markers
4. Pitfalls: Markers that can be misleading or context-dependent

Output Format: YAML with paper_source, species, tissue, cell_types 
(with positive/negative markers), differentiation rules, and pitfalls
```

Sources: [extract_markers_from_paper.md](CASSIA_python/CASSIA/agents/reference_agent/prompts/extract_markers_from_paper.md)

> [!TIP]
> When building custom reference databases, ensure extracted markers use exact HGNC gene symbols and include both positive and negative markers. The YAML output format enables automated parsing and integration with CASSIA's reference router system.

## Annotation Boost Prompt Strategies

Annotation Boost implements iterative deep analysis with distinct prompt strategies for breadth-first and depth-first search patterns. The system provides multiple prompt generation functions (`prompt_hypothesis_generator`, `prompt_hypothesis_generator2`, `prompt_hypothesis_generator_depth_first`) that optimize for different exploration strategies.

### Breadth-First Search Prompts

The breadth-first prompt (`prompt_hypothesis_generator`) encourages systematic exploration of multiple hypotheses simultaneously, requesting up to 3 follow-up checks with carefully formatted gene lists. The prompt enforces strict XML tag formatting (`<check_genes>GENE1,GENE2,GENE3</check_genes>`) for reliable parsing and requires reasoning tags for hypothesis justification.

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L242-L310)

**Breadth-First Prompt Key Features:**
- Brief evaluation of current annotation robustness
- Design up to 3 follow-up checks with gene lists
- Strict XML tag format enforcement for gene lists
- Reasoning tags for hypothesis justification
- Confidence levels in final annotations

### Depth-First Search Prompts

The depth-first variant (`prompt_hypothesis_generator_depth_first`) enforces methodical exploration of ONE hypothesis at a time with critical workflow rules: never complete immediately after requesting genes, wait for expression results before conclusions, complete at least 2 rounds of gene checking before final annotation, and each round must follow request genes → receive data → analyze → pivot/go deeper.

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L139-L241)

**Search Strategy Comparison:**

| Feature | Breadth-First | Depth-First |
|---------|--------------|-------------|
| **Hypothesis Count** | Up to 3 simultaneous | One at a time |
| **Exploration Pattern** | Wide exploration | Deep validation |
| **Completion Timing** | After hypothesis convergence | After minimum 2 gene rounds |
| **Best For** | Complex ambiguous clusters | Refining confident hypotheses |
| **Gene Check Format** | XML tags required | XML tags required |
| **Confidence Reporting** | High/medium/low | High/medium/low |

## Customization and Advanced Prompt Configuration

Advanced users can customize system prompts by modifying the prompt definitions in `main_function_code.py` or by providing custom prompts through the agent initialization interface. CASSIA's modular architecture allows system prompt injection at multiple levels, enabling domain-specific adaptations without modifying core analysis logic.

**Custom System Prompt Injection Pattern:**
```python
# Initialize agent with custom system prompt
custom_annotation_agent = Agent(
    system="You are a specialized neurobiologist expert in brain cell types...",
    model="gpt-4o",
    temperature=0.7
)

# Override validator system prompt for domain-specific validation
custom_validator_agent = Agent(
    system="You are a neuroanatomy specialist validating brain cell annotations...",
    model="gpt-4o"
)
```

> [!TIP]
> When customizing system prompts, maintain the structured output format requirements (JSON structure, completion phrases like "FINAL ANNOTATION COMPLETED") to ensure compatibility with downstream processing agents. Changing output formats may require corresponding updates to extraction and formatting logic.

## Reasoning Token Integration

For models supporting reasoning tokens (OpenAI o1, o3-mini, and DeepSeek models), CASSIA automatically injects reasoning configuration through the `reasoning` parameter in the pipeline. The `overall_reasoning` parameter propagates to all pipeline stages (annotation, scoring, merging, annotation boost) unless overridden at the stage level.

**Reasoning Token Configuration:**
```python
# Pipeline-level reasoning configuration
runCASSIA_pipeline(
    output_file_name="brain_analysis",
    tissue="brain",
    species="human",
    marker=marker_data,
    overall_reasoning={"max_completion_tokens": 5000},
    # Stage-specific overrides
    annotation_reasoning={"max_completion_tokens": 4000},
    annotationboost_reasoning={"max_completion_tokens": 6000}
)
```

The reasoning configuration is resolved through a two-level hierarchy: stage-specific overrides take precedence over `overall_reasoning`, which applies as default to all stages. The pipeline prints resolved configuration for transparency.

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L130-L155)

## Best Practices for Prompt Engineering

When working with CASSIA's prompt system, several best practices ensure reliable and accurate annotations:

**System Prompt Customization:**
1. Preserve structured output requirements (JSON format, completion phrases)
2. Maintain domain-specific constraints while enabling flexibility
3. Align validator and annotation prompt versions (v1 with v1, v2 with v2)
4. Include negative marker considerations for improved discrimination

**Marker List Formatting:**
1. Use comma-separated gene symbols without numbering
2. Limit to top 20-30 most informative markers
3. Include both positive and negative markers when possible
4. Ensure consistent ranking (expression intensity or statistical significance)

**Reference Integration:**
1. Use YAML-formatted reference documents for automated parsing
2. Include species and tissue metadata in reference documents
3. Document differentiation rules between similar cell types
4. Note potential pitfalls and context-dependent markers

**Troubleshooting Prompt Issues:**
1. Enable `conversation_history_mode="full"` to analyze agent reasoning
2. Review validator feedback for annotation refinement guidance
3. Check for completion phrases in annotation responses
4. Verify JSON parsing in formatting agent responses

## Next Steps

For deeper understanding of related architectural patterns:
- **Multi-Agent System Architecture**: Learn about the agent orchestration patterns and conversation management in [Multi-Agent System Architecture](6-multi-agent-system-architecture)
- **Coupling Validator Pattern**: Explore the validation mechanism evolution and configuration options in [The Coupling Validator Pattern](7-the-coupling-validator-pattern)
- **AnnotationBoost**: Master iterative deep analysis strategies in [AnnotationBoost: Iterative Deep Analysis](19-annotationboost-iterative-deep-analysis)
- **Model Settings**: Configure model aliases and provider defaults in [Model Settings and Aliases Configuration](25-model-settings-and-aliases-configuration)

For practical implementation guidance:
- **Quality Scoring**: Understand how prompt quality affects confidence metrics in [Quality Scoring with Confidence Metrics](15-quality-scoring-with-confidence-metrics)
- **Uncertainty Quantification**: Learn about n-times runs for robust annotations in [Uncertainty Quantification with n-Times Runs](17-uncertainty-quantification-with-n-times-runs)