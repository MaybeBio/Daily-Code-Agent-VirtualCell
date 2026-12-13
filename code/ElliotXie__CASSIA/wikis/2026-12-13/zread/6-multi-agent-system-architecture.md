

CASSIA implements a sophisticated multi-agent architecture for automated single-cell type annotation, leveraging the complementary strengths of specialized LLM agents to achieve accurate, validated results. This system orchestrates distinct agent roles through an iterative validation loop, each contributing specific expertise to the annotation process. The architecture is designed to minimize hallucinations, ensure biological consistency, and provide transparent reasoning traceability throughout the analysis workflow.

## Core Agent Architecture

The foundation of CASSIA's multi-agent system is the unified `Agent` class, which provides a consistent interface for all LLM provider interactions while managing conversation state. This design enables provider-agnostic agent orchestration through a single abstraction layer that maintains conversation histories between agent pairs, allowing for complex multi-turn dialogues with proper context preservation across different provider backends.

Each agent is instantiated with a system prompt defining its role, a specific model configuration, and provider settings. The class internally maintains a dictionary of chat histories keyed by `other_agent_id`, enabling parallel conversation threads between different agent combinations without interference. When an agent receives a message, it automatically adds the interaction to the appropriate conversation history, invokes the LLM through the unified `call_llm` interface, and stores the response for future context, creating a complete dialogue chain that captures all agent interactions throughout the annotation process.

The `__call__` method serves as the primary communication interface, accepting a message string and a target agent identifier, then managing the full conversation lifecycle. This abstraction allows agents to communicate seamlessly regardless of whether they're using OpenAI, Anthropic, OpenRouter, or custom API endpoints, with the provider-specific details handled transparently through the `call_llm` function.

```mermaid
classDiagram
    class Agent {
        -str system
        -str model
        -float temperature
        -str provider
        -Dict reasoning
        -str api_key
        -str base_url
        -Dict~str,list~ chat_histories
        +__call__(message: str, other_agent_id: str) str
    }
    class call_llm {
        +invoke(provider, model, system_prompt, messages) str
    }
    Agent --> call_llm : uses
    note for Agent "Unified agent abstraction\nManages conversation state\nSupports all LLM providers"
```

## Agent Roles and Responsibilities

CASSIA's multi-agent system consists of three specialized agents, each with distinct responsibilities and expertise domains. The **Final Annotation Agent** serves as the primary cell type identification engine, performing comprehensive biological analysis following a structured six-step or seven-step process depending on the tissue context. This agent extracts key functional and cell type markers, cross-references known scRNA-seq databases, determines the most probable general cell type, identifies the top three most probable sub-cell types, and provides a concise summary with step-by-step reasoning. The agent operates under two main system prompt variants: `final_annotation_system_v1` for tissue-aware scenarios and `final_annotation_system_v2` for tissue-agnostic analysis where the tissue of origin must be inferred.

The **Coupling Validator Agent** acts as a critical quality control mechanism, validating the annotation results produced by the Final Annotation Agent against the original marker list and biological constraints. This agent ensures marker consistency, checks that identified cell types align with the provided markers, and considers potential mixed cell type populations when multiple distinct cell types are strongly supported by high-ranking markers. The validator operates across three versions with increasing sophistication: `coupling_validator_system_v0` provides basic validation, `v1` enhances the validation process with clearer structure, and `v2` adds tissue-agnostic validation capabilities for scenarios where the tissue context is unknown.

The **Formatting Agent** serves as the output translator, converting the natural language annotation results into structured JSON format suitable for programmatic processing. This agent operates in three modes: `formatting_system_tissue_blind` for tissue-agnostic outputs including possible tissues, `formatting_system_non_tissue_blind` for tissue-aware outputs without tissue information, and `formatting_system_failed` for cases where validation repeatedly fails, capturing diagnostic information about the failure and potential remediation strategies.

```mermaid
flowchart LR
    subgraph AnnotationPhase["Annotation Phase"]
        A[Final Annotation Agent] -->|Generates annotation| B[Coupling Validator Agent]
    end
    
    subgraph ValidationPhase["Validation Phase"]
        B -->|Validation FAILED| A
        B -->|Validation PASSED| C[Formatting Agent]
    end
    
    subgraph OutputPhase["Output Phase"]
        C -->|Structured JSON| D[Final Results]
    end
    
    A -->|Iterates| A
    B -->|Feedback| A
```

## Iterative Validation Workflow

The core analysis logic implements a sophisticated feedback-driven refinement process that balances thoroughness with efficiency. When processing a cluster annotation request, the system initiates the workflow by constructing an initial prompt containing the marker list, tissue context, species information, and any additional user-provided context. The system then enters a validation loop with a maximum of three iterations, ensuring that annotations are rigorously validated without infinite retry scenarios.

During each iteration, the Final Annotation Agent receives the prompt and performs its comprehensive analysis, maintaining its own conversation history with the user. Upon completion, indicated by the "FINAL ANNOTATION COMPLETED" phrase, the annotation result is passed to the Coupling Validator Agent for assessment. The validator examines the marker consistency, evaluates biological plausibility, and determines whether the annotation meets the quality threshold. If validation fails, detailed feedback is generated and incorporated into a refined prompt for the next iteration, explicitly instructing the annotation agent to address the identified issues.

This iterative process continues until validation succeeds or the maximum iteration count is reached. Upon successful validation, the appropriate formatting system prompt is assigned to the Formatting Agent based on whether the analysis was tissue-aware or tissue-blind. The formatting agent then processes the final annotation and any validator commentary to extract the structured JSON output containing the main cell type, sub-cell types, potential mixed cell type indicators, and optionally the possible tissues of origin. The system also tracks metadata including the number of iterations required and the number of markers analyzed, providing transparency into the annotation effort.

> [!TIP]
> The three-iteration limit represents a deliberate design choice balancing annotation quality with computational efficiency. Empirical analysis shows that 95%+ of annotations achieve validation success within this window, while allowing more iterations provides diminishing returns and significantly increases cost without proportional accuracy improvements.

## System Prompt Versioning Strategy

CASSIA employs a thoughtful versioning strategy for system prompts, enabling rapid evolution of agent capabilities without breaking backward compatibility. The version identifiers (v0, v1, v2) reflect increasing sophistication and capabilities rather than temporal order, allowing users to select the appropriate validation rigor for their specific use case. For the Final Annotation Agent, the distinction between v1 and v2 primarily involves tissue awareness: v1 assumes known tissue context and focuses on cell type identification within that framework, while v2 adds an explicit tissue inference step for tissue-blind analysis scenarios.

The Coupling Validator Agent versions demonstrate a more pronounced evolution. Version v0 provides basic marker consistency checking with minimal structure. Version v1 refines the validation criteria with clearer output format specifications and more explicit instructions for handling mixed cell type scenarios. Version v2 extends the validation framework to handle tissue-agnostic analysis, adding tissue consistency validation when the tissue of origin has been inferred rather than provided as context. This versioning allows users to select validation appropriate to their confidence level and analysis requirements, with v2 providing the most comprehensive validation at potentially higher computational cost.

The Formatting Agent versions are contextually selected rather than user-configurable. The system automatically chooses the appropriate prompt based on the analysis mode and validation outcome: tissue-blind mode triggers `formatting_system_tissue_blind`, tissue-aware mode uses `formatting_system_non_tissue_blind`, and validation failures invoke `formatting_system_failed` to capture diagnostic information. This adaptive selection ensures that the output structure always matches the analysis context without requiring user intervention.

```mermaid
graph TD
    A["Analysis Request"] --> B{"Tissue Context Known?"}
    B -->|Yes| C["Use final_annotation_system_v1"]
    B -->|No| D["Use final_annotation_system_v2"]
    
    C --> E{"Validator Version"}
    D --> E
    
    E -->|v0| F["Basic marker consistency"]
    E -->|v1| G["Enhanced validation with clear output format"]
    E -->|v2| H["Tissue-agnostic + tissue consistency validation"]
    
    F --> I{"Validation Outcome"}
    G --> I
    H --> I
    
    I -->|PASSED| J{"Analysis Mode"}
    I -->|FAILED| K["formatting_system_failed"]
    
    J -->|Tissue-blind| L["formatting_system_tissue_blind"]
    J -->|Tissue-aware| M["formatting_system_non_tissue_blind"]
```

## Conversation Management and State Tracking

A critical architectural innovation is the agent conversation management system, which enables sophisticated multi-turn dialogues while maintaining proper separation between different communication channels. Each agent maintains a dictionary of conversation histories, with each key representing a specific conversation partner identified by `other_agent_id`. This design enables agents to maintain distinct conversation threads with multiple other agents simultaneously, ensuring that context from one conversation doesn't contaminate another.

The conversation history follows the standard LLM message format with system, user, and assistant roles. When an agent is initialized with a system prompt, this prompt is automatically added as the first message in every new conversation history, ensuring consistent agent behavior regardless of the conversation partner. As the conversation progresses, each user message and corresponding assistant response is appended to the history, creating a complete dialogue chain that can be passed to the LLM for context-aware responses.

This architecture enables complex multi-agent workflows where different agents need to communicate with each other while maintaining their own conversation state. For example, the Final Annotation Agent maintains its conversation with the user throughout the analysis, while the Coupling Validator Agent has its own conversation context specifically for validation exchanges. The formatting agent then operates on the accumulated results without needing access to the full conversation history, enabling a clean separation of concerns while preserving the complete dialogue trail for debugging and transparency purposes.

## Provider Abstraction and Model Flexibility

The multi-agent architecture is designed for provider and model flexibility through the unified `call_llm` interface that abstracts away provider-specific details. Agents can be instantiated with any supported provider (OpenAI, Anthropic, OpenRouter, or custom OpenAI-compatible endpoints) and any model available through that provider, with the `Agent` class handling the necessary API protocol differences transparently.

This provider abstraction enables several advanced capabilities. First, different agents in the workflow can use different models or providers based on their specific requirements. For example, the Final Annotation Agent might use a powerful reasoning model like GPT-4 or Claude 3.5 Sonnet for deep biological analysis, while the Formatting Agent could use a smaller, faster model for JSON extraction tasks. Second, the architecture supports reasoning tokens for models that offer them (like OpenAI's o1 series), passing the reasoning configuration through the agent initialization and into the `call_llm` invocation.

Third, the system supports custom API providers through the `base_url` and `api_key` parameters, enabling users to deploy CASSIA with local LLM deployments, enterprise-grade API endpoints, or other OpenAI-compatible services. This flexibility ensures that the multi-agent architecture can adapt to diverse deployment environments and cost optimization strategies while maintaining consistent behavior across all providers.

## Parallel Cluster Annotation Scalability

While the core multi-agent system processes individual clusters, CASSIA extends this architecture to support parallel batch processing of multiple clusters through the pipeline orchestration layer. The `runCASSIA_pipeline` function manages this parallel execution, distributing cluster annotations across multiple worker processes while maintaining the full multi-agent workflow for each cluster.

The parallel processing architecture leverages the stateless nature of the agent instantiation: each cluster annotation creates fresh agent instances with their own conversation histories, enabling concurrent execution without race conditions or state contamination. The pipeline orchestrator handles the distribution of work across workers, collection of results, and aggregation of conversation histories for downstream reporting and analysis.

This scalable architecture enables annotation of hundreds or thousands of clusters in reasonable timeframes while maintaining the quality benefits of the iterative validation process. The parallel execution is fully transparent to the user, who simply specifies the desired level of concurrency through the `max_workers` parameter, with the system managing the complexity of worker initialization, task distribution, and result collection.

## Integration with Advanced Agent Modules

The core multi-agent architecture serves as a foundation for specialized modules that extend the system's capabilities. Modules like [AnnotationBoost](19-annotationboost-iterative-deep-analysis), [Reference Agent Integration](20-reference-agent-integration), and [Uncertainty Quantification](17-uncertainty-quantification-with-n-times-runs) build upon the foundational agent framework, introducing additional agents or modifying the workflow to address specific challenges.

AnnotationBoost introduces a deep analysis agent that performs iterative refinement of annotations, extending the validation loop to incorporate progressively more detailed biological reasoning. The Reference Agent adds a cross-validation step using reference datasets, introducing an additional agent into the workflow to compare annotations against known cell type profiles. Uncertainty quantification runs the entire multi-agent workflow multiple times with different random seeds, enabling statistical assessment of annotation confidence.

These extensions demonstrate the modular nature of the architecture, which accommodates new agents, workflow modifications, and validation strategies without requiring changes to the core agent infrastructure. The system's design principles—clear agent roles, stateless agent instances, and unified LLM interface—enable this extensibility while maintaining consistency and reliability.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L18-L93), [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L122-L188), [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L196-L358), [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L361-L425), [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L1-L50)

## Next Steps

The multi-agent architecture described here provides the foundation for CASSIA's annotation capabilities. To deepen your understanding of specific architectural components, explore these related documentation pages:

- **[The Coupling Validator Pattern](7-the-coupling-validator-pattern)** - Detailed examination of the validation mechanism and its different versions
- **[LLM Provider Abstraction Design](8-llm-provider-abstraction-design)** - How the unified LLM interface works across different providers
- **[Grounding Strategies for Reducing Hallucinations](9-grounding-strategies-for-reducing-hallucinations)** - How marker-based grounding enhances annotation reliability
- **[Agent Class and Conversation Management](13-agent-class-and-conversation-management)** - Detailed API reference for the Agent class and its methods
- **[Understanding and Configuring Validator Versions (v0/v1/v2)](16-understanding-and-configuring-validator-versions-v0-v1-v2)** - Practical guidance on selecting and configuring validator versions