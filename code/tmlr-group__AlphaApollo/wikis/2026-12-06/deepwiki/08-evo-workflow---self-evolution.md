# Evo Workflow - Self-Evolution

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphaapollo/__init__.py](alphaapollo/__init__.py)
- [alphaapollo/core/environments/env_manager.py](alphaapollo/core/environments/env_manager.py)

</details>



## Purpose and Scope

This document describes the **Evo Workflow**, AlphaApollo's self-evolution system for iterative solution refinement through multi-model interaction. The workflow orchestrates a policy model that generates solutions and a verifier model that provides feedback, enabling solutions to evolve over multiple rounds until they meet quality criteria or reach maximum iteration limits.

For supervised fine-tuning workflows, see [SFT Workflow](#3.2). For reinforcement learning-based training, see [RL Workflow](#3.3). For basic agentic reasoning evaluation, see [Test Workflow](#3.1).

---

## Workflow Overview

The Evo workflow implements a **multi-round, multi-model refinement loop** where:
1. A **policy model** generates candidate solutions
2. A **verifier model** evaluates and provides feedback on those solutions
3. Solutions are iteratively refined based on verifier feedback
4. The process continues until a solution is accepted or maximum rounds are reached

This differs from standard RL workflows by using explicit verifier feedback rather than environment rewards alone, and from SFT by performing iterative refinement rather than single-pass training.

**Sources**: [README.md:108-122](), [alphaapollo/__init__.py:1-4]()

---

## Architecture Components

### Workflow Entry Point

```mermaid
graph TB
    API["alphaapollo.workflows.evo"]
    FACTORY["make_envs factory"]
    ENV_MGR["InformalMathEvolvingEnvironmentManager"]
    ENV_IMPL["InformalMathEvolvingMultiProcessEnv"]
    SINGLE_ENV["InformalMathEvolvingEnv"]
    
    API -->|"calls"| FACTORY
    FACTORY -->|"creates"| ENV_MGR
    ENV_MGR -->|"manages"| ENV_IMPL
    ENV_IMPL -->|"contains"| SINGLE_ENV
    
    subgraph "Evolution-Specific"
        VERIFIER_MODE["verifier mode flag"]
        PREV_SOLS["previous_solutions context"]
        POLICY_SOLS["policy_solutions storage"]
    end
    
    ENV_MGR -->|"uses"| VERIFIER_MODE
    ENV_MGR -->|"uses"| PREV_SOLS
    ENV_MGR -->|"stores"| POLICY_SOLS
```

**Diagram: Evo Workflow Component Hierarchy**

The entry point is exposed via `alphaapollo.workflows.evo` in the public API. The workflow uses the `make_envs` factory to instantiate `InformalMathEvolvingEnvironmentManager`, which is specifically designed for self-evolution scenarios.

**Sources**: [alphaapollo/__init__.py:1-4](), [alphaapollo/core/environments/env_manager.py:412-454]()

---

## Policy and Verifier Models

### Model Roles

| Model | Role | Input | Output |
|-------|------|-------|--------|
| **Policy Model** | Solution Generator | Question + previous solutions (optional) + history | Candidate solution with tool calls |
| **Verifier Model** | Feedback Provider | Question + policy solution + history | Verification feedback or acceptance report |

### Model Configuration

The workflow requires two model configurations passed via command-line arguments:

- `policy_model_cfg.model_name`: Identifier for the policy model endpoint
- `policy_model_cfg.base_url`: API endpoint for policy model (e.g., `http://localhost:8000/v1`)
- `verifier_cfg.model_name`: Identifier for the verifier model endpoint
- `verifier_cfg.base_url`: API endpoint for verifier model

Both models are served externally (typically via Ray Serve) before running the workflow:

```bash
python alphaapollo/utils/ray_serve_llm.py \
  --model_path Qwen/Qwen3-4B-Instruct-2507 \
  --gpus "0,1" \
  --port 8000 \
  --model_id "qwen3_4b_inst"
```

**Sources**: [README.md:109-122]()

---

## Environment Management

### InformalMathEvolvingEnvironmentManager

The `InformalMathEvolvingEnvironmentManager` class [alphaapollo/core/environments/env_manager.py:53-259]() specializes the base environment manager for self-evolution scenarios.

#### Key Methods

```mermaid
graph LR
    RESET["reset(kwargs, verifier, use_previous_solutions)"]
    STEP["step(text_actions, store_full_action, verifier, ...)"]
    BUILD_OBS["build_text_obs(text_obs, init, verifier, ...)"]
    SANITIZE["_sanitize_action_for_memory(action, reason)"]
    
    RESET -->|"initializes"| BUILD_OBS
    STEP -->|"processes actions"| SANITIZE
    STEP -->|"builds observations"| BUILD_OBS
    
    subgraph "State Management"
        TASKS["self.tasks (questions)"]
        MEMORY["self.memory (EvolvingMemory/NDimensional/Simple)"]
        POLICY_SOLS["self.policy_solutions (dict)"]
    end
    
    RESET -->|"stores"| TASKS
    RESET -->|"resets"| MEMORY
    BUILD_OBS -->|"stores"| POLICY_SOLS
```

**Diagram: InformalMathEvolvingEnvironmentManager Core Methods**

**Sources**: [alphaapollo/core/environments/env_manager.py:53-259]()

### Reset Method

The `reset` method [alphaapollo/core/environments/env_manager.py:80-99]() accepts three critical parameters:

- `verifier` (bool): Whether to use verifier prompts instead of policy prompts
- `use_previous_solutions` (bool): Whether to inject previous round solutions into policy prompts
- `kwargs`: Dataset entries containing `question`, `ground_truth`, and optionally `previous_solutions`

```python
observations, infos = env_manager.reset(
    kwargs=dataset_batch,
    verifier=True,  # Use verifier mode
    use_previous_solutions=False
)
```

The method:
1. Resets the underlying multi-process environments
2. Extracts questions from kwargs
3. Resets memory for the batch
4. Builds initial observations using appropriate prompts

**Sources**: [alphaapollo/core/environments/env_manager.py:80-99]()

### Step Method

The `step` method [alphaapollo/core/environments/env_manager.py:101-184]() handles action execution with evolution-specific logic:

#### Action Sanitization

```mermaid
graph TD
    TEXT_ACTION["text_actions: List[str]"]
    PROJECTION["projection_f(text_actions)"]
    VALIDATE["Check for empty actions or &lt;report&gt; tags"]
    
    SANITIZE_EMPTY["_sanitize_action_for_memory('', 'empty_action')"]
    SANITIZE_REPORT["_sanitize_action_for_memory(action, 'report')"]
    SANITIZE_NORMAL["_sanitize_action_for_memory(action, None)"]
    
    FORCE_DONE["force_done[idx] = True"]
    MARK_INVALID["valids[idx] = 0"]
    
    TEXT_ACTION --> PROJECTION
    PROJECTION --> VALIDATE
    
    VALIDATE -->|"is empty"| SANITIZE_EMPTY
    VALIDATE -->|"has &lt;report&gt;"| SANITIZE_REPORT
    VALIDATE -->|"normal"| SANITIZE_NORMAL
    
    SANITIZE_EMPTY --> FORCE_DONE
    SANITIZE_EMPTY --> MARK_INVALID
    SANITIZE_REPORT --> FORCE_DONE
    
    FORCE_DONE --> MEMORY_STORE["Store sanitized action in memory"]
```

**Diagram: Action Sanitization and Forced Termination Logic**

The method implements special handling for:
- **Empty actions**: Marked invalid, force episode termination, stored as `[EMPTY_ACTION]`
- **Report responses**: Force termination (verifier has accepted), stored as `[REPORT_REDACTED]`
- **Already-done environments**: Preserved state via `env_dones` parameter

**Sources**: [alphaapollo/core/environments/env_manager.py:101-184]()

#### Memory Storage

The step method stores different data depending on memory type:

| Memory Type | Stored Fields |
|-------------|---------------|
| `score` or `ndimensional` | `text_obs`, `action`, `meta_info.score` |
| `simple` | `text_obs`, `action` |

The `store_full_action` parameter controls whether to store raw text actions or projected actions.

**Sources**: [alphaapollo/core/environments/env_manager.py:158-170]()

### Observation Building

The `build_text_obs` method [alphaapollo/core/environments/env_manager.py:186-258]() constructs prompts based on agent role and conversation state:

```mermaid
graph TB
    BUILD_OBS["build_text_obs(text_obs, init, verifier, ...)"]
    
    CHECK_INIT{{"init == True?"}}
    CHECK_VERIFIER{{"verifier == True?"}}
    
    POLICY_INIT_PROMPT["get_policy_prompt(use_history=False, ...)"]
    POLICY_CONT_PROMPT["get_policy_prompt(use_history=True, ...)"]
    VERIFIER_INIT_PROMPT["get_verifier_prompt(use_history=False)"]
    VERIFIER_CONT_PROMPT["get_verifier_prompt(use_history=True)"]
    
    FETCH_MEMORY["memory.fetch(history_length)"]
    STORE_POLICY_SOL["self.policy_solutions[i] = text_obs[i]"]
    
    BUILD_OBS --> CHECK_INIT
    
    CHECK_INIT -->|"True"| CHECK_VERIFIER
    CHECK_INIT -->|"False"| FETCH_MEMORY
    
    CHECK_VERIFIER -->|"True"| VERIFIER_INIT_PROMPT
    CHECK_VERIFIER -->|"False"| POLICY_INIT_PROMPT
    
    VERIFIER_INIT_PROMPT --> STORE_POLICY_SOL
    
    FETCH_MEMORY --> CHECK_VERIFIER
    CHECK_VERIFIER -->|"True"| VERIFIER_CONT_PROMPT
    CHECK_VERIFIER -->|"False"| POLICY_CONT_PROMPT
```

**Diagram: Observation Building Decision Tree**

**Sources**: [alphaapollo/core/environments/env_manager.py:186-258]()

#### Verifier Mode Prompts

When `verifier=True`, the observation includes:
- Question text
- Policy solution from `self.policy_solutions[i]` (stored during reset)
- Memory context (for continuation steps)
- Step count

Template selection uses `get_verifier_prompt(enable_python_code, use_history)` from the prompts module.

**Sources**: [alphaapollo/core/environments/env_manager.py:215-243]()

#### Policy Mode Prompts

When `verifier=False`, the observation includes:
- Question text
- Previous solutions (if `use_previous_solutions=True`)
- Memory context (for continuation steps)
- Step count

Template selection uses `get_policy_prompt(enable_python_code, use_history, use_previous_solutions, enable_local_rag)`.

**Sources**: [alphaapollo/core/environments/env_manager.py:226-254]()

---

## Multi-Round Evolution Process

### Evolution Loop Structure

```mermaid
sequenceDiagram
    participant Dataset
    participant PolicyEnv as "InformalMathEvolvingEnvironmentManager<br/>(Policy Mode)"
    participant PolicyModel as "Policy Model API"
    participant VerifierEnv as "InformalMathEvolvingEnvironmentManager<br/>(Verifier Mode)"
    participant VerifierModel as "Verifier Model API"
    participant Storage as "Solution Storage"
    
    Note over Dataset,Storage: Round 1: Initial Solution Generation
    
    Dataset->>PolicyEnv: reset(kwargs, verifier=False)
    PolicyEnv->>PolicyModel: Generate solution for question
    PolicyModel-->>PolicyEnv: Initial solution
    
    loop Multi-step policy reasoning
        PolicyEnv->>PolicyModel: Continue with memory context
        PolicyModel-->>PolicyEnv: Refined solution or final answer
    end
    
    PolicyEnv->>Storage: Store policy solution
    
    Note over Dataset,Storage: Round 1: Verification
    
    Storage->>VerifierEnv: reset(kwargs + policy_solution, verifier=True)
    VerifierEnv->>VerifierModel: Verify policy solution
    VerifierModel-->>VerifierEnv: Feedback or acceptance
    
    alt Solution Accepted (contains &lt;report&gt;)
        VerifierEnv->>Storage: Mark as accepted, store final
    else Solution Needs Refinement
        VerifierEnv->>Storage: Store feedback as previous_solutions
        
        Note over Dataset,Storage: Round 2+: Refinement
        
        Storage->>PolicyEnv: reset(kwargs, use_previous_solutions=True, previous_solutions=feedback)
        PolicyEnv->>PolicyModel: Generate refined solution with feedback
        PolicyModel-->>PolicyEnv: Refined solution
        
        PolicyEnv->>Storage: Store refined solution
        Storage->>VerifierEnv: reset(kwargs + refined_solution, verifier=True)
        
        Note over VerifierEnv: Repeat until accepted or max rounds
    end
```

**Diagram: Multi-Round Policy-Verifier Evolution Sequence**

**Sources**: [alphaapollo/core/environments/env_manager.py:80-258]()

### Round Transition Mechanics

Between rounds, the workflow:

1. **Extracts policy solution** from the policy environment's final state
2. **Passes to verifier** via `reset(kwargs, verifier=True)` where `kwargs[i]['policy_solution']` contains the text
3. **Stores verifier feedback** in `previous_solutions` field
4. **Reinitializes policy** with `reset(kwargs, use_previous_solutions=True, previous_solutions=feedback)`

The `self.policy_solutions` dictionary [alphaapollo/core/environments/env_manager.py:223-225]() maintains policy outputs for verifier access:

```python
# During verifier reset with init=True
if not hasattr(self, 'policy_solutions'):
    self.policy_solutions = {}
self.policy_solutions[i] = text_obs[i]  # Store policy solution

# During verifier continuation steps
policy_sol = self.policy_solutions.get(i, "") if hasattr(self, 'policy_solutions') else ""
```

**Sources**: [alphaapollo/core/environments/env_manager.py:223-243]()

---

## Memory Systems

The evolving environment supports three memory types, selected via `config.env.informal_math_evolving.memory_type`:

### Memory Type Selection

```mermaid
graph TD
    INIT["InformalMathEvolvingEnvironmentManager.__init__"]
    CHECK_TYPE{{"memory_type value"}}
    
    EVOLVING["EvolvingMemory(sort_key='score', descending=True)"]
    NDIM["NDimensionalMemory(dimensions=['complexity', 'performance'], ...)"]
    SIMPLE["SimpleMemory()"]
    ERROR["ValueError: Invalid memory type"]
    
    INIT --> CHECK_TYPE
    CHECK_TYPE -->|"'score'"| EVOLVING
    CHECK_TYPE -->|"'ndimensional'"| NDIM
    CHECK_TYPE -->|"'simple'"| SIMPLE
    CHECK_TYPE -->|"other"| ERROR
    
    EVOLVING --> ASSIGN["self.memory = ..."]
    NDIM --> ASSIGN
    SIMPLE --> ASSIGN
```

**Diagram: Memory Type Instantiation Logic**

**Sources**: [alphaapollo/core/environments/env_manager.py:57-68]()

### Memory Operations

| Operation | Method | Purpose |
|-----------|--------|---------|
| **Reset** | `memory.reset(batch_size)` | Initialize empty memory for new batch |
| **Store** | `memory.store({text_obs, action, meta_info})` | Save step data |
| **Fetch** | `memory.fetch(history_length, obs_key, action_key)` | Retrieve recent history |

For EvolvingMemory and NDimensionalMemory, the `meta_info.score` field enables intelligent retrieval:
- **EvolvingMemory**: Returns highest-scored entries first
- **NDimensionalMemory**: Balances complexity (action length) and performance (score)

For detailed memory system documentation, see [Memory Systems](#6.2).

**Sources**: [alphaapollo/core/environments/env_manager.py:85-86](), [alphaapollo/core/environments/env_manager.py:158-170](), [alphaapollo/core/environments/env_manager.py:196-205]()

---

## Configuration

### Environment Configuration

The evolving environment requires specific configuration in `config.env.informal_math_evolving`:

| Parameter | Type | Purpose | Default |
|-----------|------|---------|---------|
| `memory_type` | str | Memory implementation (`"score"`, `"ndimensional"`, `"simple"`) | Required |
| `enable_python_code` | bool | Enable `<python_code>` tool in prompts | `false` |
| `enable_local_rag` | bool | Enable `<local_rag>` tool in prompts | `false` |

Additional shared configuration from `config.env`:

| Parameter | Type | Purpose |
|-----------|------|---------|
| `env_name` | str | Must contain `"informal_math_evolving"` |
| `history_length` | int | Number of memory entries to include in observations |
| `max_steps` | int | Maximum reasoning steps per episode |
| `seed` | int | Random seed for environment initialization |

**Sources**: [alphaapollo/core/environments/env_manager.py:57-68](), [alphaapollo/core/environments/env_manager.py:210-211](), [alphaapollo/core/environments/env_manager.py:440-450]()

### Example Configuration

```bash
python3 -m alphaapollo.workflows.evo \
  --preprocess.data_source=math-ai/aime24 \
  --run.dataset_name=aime24 \
  --policy_model_cfg.model_name=qwen3_4b_inst \
  --policy_model_cfg.base_url=http://localhost:8000/v1 \
  --verifier_cfg.model_name=qwen3_4b_inst \
  --verifier_cfg.base_url=http://localhost:8000/v1 \
  --env.informal_math_evolving.memory_type=score \
  --env.informal_math_evolving.enable_python_code=true \
  --env.max_steps=4 \
  --env.history_length=2
```

**Sources**: [README.md:114-122]()

---

## Execution Flow

### Complete Evolution Workflow

```mermaid
flowchart TD
    START["Start Evo Workflow"]
    SERVE["Serve policy and verifier models externally"]
    LOAD_DATA["Load dataset via preprocess.data_source"]
    INIT_ENV["Initialize InformalMathEvolvingEnvironmentManager"]
    
    START --> SERVE
    SERVE --> LOAD_DATA
    LOAD_DATA --> INIT_ENV
    
    subgraph "For Each Question in Dataset"
        ROUND_INIT["round = 0"]
        
        subgraph "Policy Phase"
            RESET_POLICY["env.reset(kwargs, verifier=False, use_previous_solutions=(round>0))"]
            POLICY_LOOP["Multi-step policy reasoning<br/>(up to max_steps)"]
            EXTRACT_SOL["Extract final policy solution"]
        end
        
        subgraph "Verifier Phase"
            RESET_VERIFIER["env.reset(kwargs + policy_solution, verifier=True)"]
            VERIFIER_LOOP["Multi-step verifier evaluation"]
            CHECK_REPORT{{"Contains &lt;report&gt;?"}}
            ACCEPT["Mark solution as accepted"]
            FEEDBACK["Extract verifier feedback"]
        end
        
        INCREMENT["round += 1"]
        CHECK_MAX{{"round >= max_rounds?"}}
        UPDATE_PREV["Update previous_solutions with feedback"]
        
        ROUND_INIT --> RESET_POLICY
        RESET_POLICY --> POLICY_LOOP
        POLICY_LOOP --> EXTRACT_SOL
        EXTRACT_SOL --> RESET_VERIFIER
        RESET_VERIFIER --> VERIFIER_LOOP
        VERIFIER_LOOP --> CHECK_REPORT
        
        CHECK_REPORT -->|"Yes"| ACCEPT
        CHECK_REPORT -->|"No"| FEEDBACK
        FEEDBACK --> INCREMENT
        INCREMENT --> CHECK_MAX
        CHECK_MAX -->|"No"| UPDATE_PREV
        UPDATE_PREV --> RESET_POLICY
        CHECK_MAX -->|"Yes"| FINAL_SOL["Store final solution"]
        ACCEPT --> FINAL_SOL
    end
    
    INIT_ENV --> ROUND_INIT
    FINAL_SOL --> RESULTS["Aggregate results across dataset"]
    RESULTS --> END["End Workflow"]
```

**Diagram: Complete Evo Workflow Execution Flow**

**Sources**: [alphaapollo/core/environments/env_manager.py:53-259](), [README.md:108-122]()

### Key Execution Details

1. **Environment Factory**: The `make_envs` function [alphaapollo/core/environments/env_manager.py:440-450]() detects `"informal_math_evolving"` in `config.env.env_name` and creates both training and validation environment managers.

2. **Projection Function**: `informal_math_evolving_projection` parses agent outputs to extract tool calls and validate actions.

3. **Multi-Process Execution**: Environments are vectorized via `build_informal_math_evolving_envs` with `group_n` workers for parallel execution.

4. **Forced Termination**: Empty actions or `<report>` tags trigger immediate episode termination via the `force_done` mechanism [alphaapollo/core/environments/env_manager.py:113-156]().

5. **State Preservation**: The `env_dones` parameter allows external control of episode termination without modifying environment state.

**Sources**: [alphaapollo/core/environments/env_manager.py:101-184](), [alphaapollo/core/environments/env_manager.py:440-450]()

---

## Comparison with Training Workflow

### Evolving vs Training Environment Managers

| Feature | InformalMathEvolvingEnvironmentManager | InformalMathTrainingEnvironmentManager |
|---------|---------------------------------------|---------------------------------------|
| **Primary Use Case** | Self-evolution with verifier feedback | Standard RL/SFT training |
| **Verifier Support** | Yes, via `verifier` parameter | No |
| **Previous Solutions** | Yes, via `use_previous_solutions` | No |
| **Action Sanitization** | Yes, handles empty/report actions | No special handling |
| **Policy Solution Storage** | `self.policy_solutions` dict | Not applicable |
| **Forced Termination** | Yes, for empty actions and reports | No |
| **Config Prefix** | `config.env.informal_math_evolving` | `config.env.informal_math` |
| **Prompt Templates** | `get_policy_prompt`, `get_verifier_prompt` | `get_policy_training_prompt` |

**Sources**: [alphaapollo/core/environments/env_manager.py:53-259](), [alphaapollo/core/environments/env_manager.py:281-408]()

### When to Use Evo Workflow

Use the Evo workflow when:
- You have separate policy and verifier models
- Solutions require iterative refinement based on explicit feedback
- You want to implement critic-based improvement loops
- Verifier acceptance is a stopping criterion

Use the RL workflow ([RL Workflow](#3.3)) when:
- You have a single policy model to train
- Rewards come from environment evaluation
- You want to apply standard RL algorithms (GRPO, PPO, DAPO)

Use the SFT workflow ([SFT Workflow](#3.2)) when:
- You have labeled solution trajectories
- You want supervised fine-tuning without RL
- No iterative refinement is needed

**Sources**: [README.md:32-42]()

---

This completes the documentation for the Evo Workflow - Self-Evolution system. For environment implementation details, see [Informal Math Evolving Environment](#5.4). For memory system internals, see [Memory Systems](#6.2). For prompt template details, see the prompts module at [alphaapollo/core/environments/prompts/]().

---