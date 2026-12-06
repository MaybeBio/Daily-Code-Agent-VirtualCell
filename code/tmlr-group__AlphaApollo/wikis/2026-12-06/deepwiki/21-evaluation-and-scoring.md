# Evaluation and Scoring

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py](alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py)
- [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py](alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py)
- [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py](alphaapollo/core/environments/informal_math_training/utils/qwen_math.py)

</details>



## Purpose and Scope

This document describes the mathematical evaluation systems used in AlphaApollo for computing rewards and verifying solution correctness. The framework implements two distinct evaluation suites:

1. **DAPO Math Evaluation** - Used in evolving environments with Minerva and strict boxed answer criteria
2. **Qwen2.5-Math Evaluation** - Primary evaluation system fully aligned with the official Qwen2.5-Math suite

Both systems extract answers from model-generated solutions and compare them against ground truth using sophisticated normalization and comparison strategies. For information about how these scoring functions integrate into the environment workflow, see [Environment System](#5). For details on tool-based verification, see [Tool Groups](#6.1).

## Evaluation Architecture

The evaluation systems are deployed in different environment contexts and support multiple answer formats and comparison strategies.

```mermaid
graph TB
    subgraph "Environment Contexts"
        TRAIN["InformalMathTrainingEnv"]
        EVOLVE["InformalMathEvolvingEnv"]
    end
    
    subgraph "Evaluation Systems"
        QWEN_TRAIN["qwen_math.compute_score<br/>(training)"]
        QWEN_EVOLVE["qwen_math.compute_score<br/>(evolving)"]
        DAPO["dapo_math.compute_score"]
    end
    
    subgraph "Core Functions"
        EXTRACT_Q["extract_answer"]
        EXTRACT_D["last_boxed_only_string"]
        COMPARE_Q["math_equal"]
        COMPARE_D["verify"]
    end
    
    subgraph "Comparison Methods"
        NORMALIZE["strip_string<br/>normalize_final_answer"]
        STRING["String Equality"]
        NUMERIC["Numerical Comparison<br/>(isclose)"]
        SYMBOLIC["Symbolic Equality<br/>(sympy/latex2sympy2)"]
        SPECIAL["Special Cases<br/>(pm, tuples)"]
    end
    
    TRAIN --> QWEN_TRAIN
    EVOLVE --> QWEN_EVOLVE
    EVOLVE --> DAPO
    
    QWEN_TRAIN --> EXTRACT_Q
    QWEN_EVOLVE --> EXTRACT_Q
    DAPO --> EXTRACT_D
    
    EXTRACT_Q --> COMPARE_Q
    EXTRACT_D --> COMPARE_D
    
    COMPARE_Q --> NORMALIZE
    COMPARE_D --> NORMALIZE
    
    NORMALIZE --> STRING
    NORMALIZE --> NUMERIC
    NORMALIZE --> SYMBOLIC
    NORMALIZE --> SPECIAL
    
    STRING --> REWARD["Reward: 1.0 or 0.0/-1.0"]
    NUMERIC --> REWARD
    SYMBOLIC --> REWARD
    SPECIAL --> REWARD
```

**Sources:** [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:31-51](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:31-51](), [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:239-265]()

## DAPO Math Evaluation System

The DAPO Math evaluation system provides two verification modes optimized for reinforcement learning scenarios. It is implemented in the evolving environment and returns binary rewards.

### Answer Extraction Strategies

DAPO Math focuses on LaTeX boxed expressions as the canonical answer format:

| Function | Purpose | Return Type |
|----------|---------|-------------|
| `last_boxed_only_string()` | Extract last `\boxed{...}` expression with balanced braces | `Optional[str]` |
| `remove_boxed()` | Strip `\boxed{` prefix and `}` suffix | `str` |
| `normalize_final_answer()` | Apply substitutions, removals, and LaTeX normalization | `str` |

```mermaid
graph LR
    INPUT["Solution String"]
    
    subgraph "Extraction Phase"
        FIND["last_boxed_only_string<br/>Find rightmost \\boxed{...}"]
        STRIP["remove_boxed<br/>Extract inner content"]
    end
    
    subgraph "Normalization Phase"
        SPLIT["Split on '='<br/>Take last segment"]
        SUBS["Apply SUBSTITUTIONS<br/>(an, a, spaces, etc.)"]
        REMOVE["Remove REMOVED_EXPRESSIONS<br/>(units, text markers)"]
        LATEX["Normalize LaTeX<br/>(\\text, \\frac, \\sqrt)"]
        CLEAN["Remove $ and commas"]
    end
    
    OUTPUT["Normalized Answer"]
    
    INPUT --> FIND
    FIND --> STRIP
    STRIP --> SPLIT
    SPLIT --> SUBS
    SUBS --> REMOVE
    REMOVE --> LATEX
    LATEX --> CLEAN
    CLEAN --> OUTPUT
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:20-63](), [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:125-163]()

### Verification Modes

The `verify()` function supports two distinct verification strategies:

#### Minerva Criteria

The Minerva mode (`is_correct_minerva()`) extracts answers using regex patterns and applies normalization:

1. **Pattern Matching**: Searches for `Answer: <value>` pattern (case-insensitive)
2. **Extraction**: Takes last match if multiple exist, returns `[INVALID]` if none found
3. **Normalization**: Both prediction and ground truth undergo `normalize_final_answer()`
4. **Comparison**: Direct string equality after normalization

```python
# Pattern used for extraction
answer_pattern = r"(?i)Answer\s*:\s*([^\n]+)"
```

#### Strict Box Criteria

The strict box mode (`is_correct_strict_box()`) enforces exact boxed answer format:

1. **Truncation**: Examines only last 100 characters (or from pause token)
2. **Extraction**: Must find valid `\boxed{...}` expression
3. **Comparison**: Exact string equality without normalization
4. **Scoring**: Returns `1` for correct, `-1` for incorrect (vs. `True`/`False`)

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:166-237]()

### Reward Computation

The `compute_score()` function is the primary interface for reward signals:

```mermaid
graph TD
    INPUT["solution_str, ground_truth"]
    TRUNCATE["Truncate to last 300 chars"]
    VERIFY["verify()<br/>strict_box_verify flag"]
    
    subgraph "Verification Modes"
        STRICT["is_correct_strict_box<br/>Returns: 1 or -1"]
        MINERVA["is_correct_minerva<br/>Returns: True or False"]
    end
    
    CONVERT["Convert to reward:<br/>correct → 1.0<br/>incorrect → -1.0"]
    OUTPUT["Reward: float"]
    
    INPUT --> TRUNCATE
    TRUNCATE --> VERIFY
    VERIFY --> STRICT
    VERIFY --> MINERVA
    STRICT --> CONVERT
    MINERVA --> CONVERT
    CONVERT --> OUTPUT
```

The 300-character truncation is based on empirical observation that the longest answer in MATH-500 has 159 characters, providing a safe buffer.

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:239-265]()

### Normalization Rules

The `normalize_final_answer()` function applies extensive transformations:

| Category | Examples | Purpose |
|----------|----------|---------|
| **Substitutions** | `"an "` → `""`, `"a "` → `""`, `r"\ "` → `""` | Remove articles and spaces |
| **Unit Removals** | `square`, `dollars`, `mph`, `inches`, `km`, `meters` | Strip measurement units |
| **LaTeX Cleanup** | `\text{...}`, `\textbf{...}`, `\overline{...}`, `\boxed{...}` | Normalize LaTeX commands |
| **Shorthand Expansion** | `\fracab` → `\frac{a}{b}`, `\sqrta` → `\sqrt{a}` | Fix incomplete LaTeX |
| **Numeric Cleanup** | Remove commas from digit sequences | Normalize number format |

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:67-163]()

## Qwen2.5-Math Evaluation System

The Qwen2.5-Math evaluation system provides comprehensive answer extraction and comparison aligned with the official Qwen2.5-Math evaluation suite. It supports multiple answer formats and employs a multi-path comparison strategy.

### Answer Extraction Pipeline

The `extract_answer()` function implements a fallback hierarchy for different answer formats:

```mermaid
graph TD
    INPUT["Prediction String"]
    
    CHECK1["find_box()<br/>Look for \\boxed{} or \\fbox{}"]
    CHECK2["extract_answer_segment()<br/>Look for &lt;answer&gt;...&lt;/answer&gt;"]
    CHECK3["GSM8K Pattern<br/>Look for #### number"]
    CHECK4["Answer Pattern<br/>Look for 'The answer is X'"]
    CHECK5["Fallback<br/>Take last line"]
    
    OUTPUT["Extracted Answer"]
    
    INPUT --> CHECK1
    CHECK1 -->|"Found"| OUTPUT
    CHECK1 -->|"Not found"| CHECK2
    CHECK2 -->|"Found"| OUTPUT
    CHECK2 -->|"Not found"| CHECK3
    CHECK3 -->|"Found"| OUTPUT
    CHECK3 -->|"Not found"| CHECK4
    CHECK4 -->|"Found"| OUTPUT
    CHECK4 -->|"Not found"| CHECK5
    CHECK5 --> OUTPUT
```

**Answer Format Support:**

| Format | Pattern | Example |
|--------|---------|---------|
| LaTeX Boxed | `\boxed{...}` or `\fbox{...}` | `\boxed{42}` |
| XML Tags | `<answer>...</answer>` | `<answer>42</answer>` |
| GSM8K | `#### number` | `#### 42` |
| Natural Language | `The answer is X` | `The final answer is 42` |
| Last Line | Final non-empty line | Any text on last line |

**Sources:** [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:147-169](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:147-174]()

### String Normalization

The `strip_string()` function performs comprehensive normalization before comparison:

```mermaid
graph TB
    INPUT["Raw String"]
    
    subgraph "Phase 1: LaTeX Unwrapping"
        UNWRAP["Remove \\text{}, \\mbox{}"]
    end
    
    subgraph "Phase 2: Symbol Normalization"
        SYMBOLS["Remove degrees: ^{\\circ}, \\circ, °"]
        PERCENT["Remove percent: \\%, %"]
        UNITS["Remove units: inches, degrees, etc."]
    end
    
    subgraph "Phase 3: LaTeX Cleanup"
        NEWLINE["Remove newlines"]
        PERIOD["Strip trailing period"]
        SPACING["Remove \\!, \\ , \\\\"]
        FRAC_NORM["Normalize tfrac, dfrac → frac"]
        PAREN["Remove \\left, \\right"]
        DOLLAR["Remove $ signs"]
    end
    
    subgraph "Phase 4: LaTeX Fixing"
        FIX_FRAC["_fix_fracs()<br/>Fix shorthand fractions"]
        FIX_SQRT["_fix_sqrt()<br/>Fix shorthand sqrt"]
    end
    
    subgraph "Phase 5: Final Cleanup"
        SPACES["Remove all spaces"]
        ZERO_WIDTH["Remove zero-width spaces"]
    end
    
    OUTPUT["Normalized String"]
    
    INPUT --> UNWRAP
    UNWRAP --> SYMBOLS
    SYMBOLS --> PERCENT
    PERCENT --> UNITS
    UNITS --> NEWLINE
    NEWLINE --> PERIOD
    PERIOD --> SPACING
    SPACING --> FRAC_NORM
    FRAC_NORM --> PAREN
    PAREN --> DOLLAR
    DOLLAR --> FIX_FRAC
    FIX_FRAC --> FIX_SQRT
    FIX_SQRT --> SPACES
    SPACES --> ZERO_WIDTH
    ZERO_WIDTH --> OUTPUT
```

**Sources:** [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:91-134](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:91-134]()

### Multi-Path Comparison Strategy

The `math_equal()` function implements a sophisticated comparison pipeline with multiple fallback paths:

```mermaid
graph TD
    START["prediction, reference"]
    NORM["Apply strip_string()<br/>to both"]
    
    PATH0["Path 0: String Equality<br/>normalized_pred == normalized_ref"]
    PATH1["Path 1: Numerical<br/>is_digit() + isclose()"]
    PATH2["Path 2: Unordered Tuples<br/>Split on commas, sort, compare"]
    PATH3["Path 3: Symbolic<br/>symbolic_equal()"]
    SPECIAL["Special: ± Handling<br/>check_pm_match()"]
    
    SUCCESS["Return True"]
    FAIL["Return False"]
    
    START --> SPECIAL
    SPECIAL -->|"± match"| SUCCESS
    SPECIAL -->|"No match"| NORM
    
    NORM --> PATH0
    PATH0 -->|"Equal"| SUCCESS
    PATH0 -->|"Not equal"| PATH1
    
    PATH1 -->|"Both numeric & close"| SUCCESS
    PATH1 -->|"Not numeric or not close"| PATH2
    
    PATH2 -->|"Sorted lists equal"| SUCCESS
    PATH2 -->|"Not equal"| PATH3
    
    PATH3 -->|"Symbolically equal"| SUCCESS
    PATH3 -->|"Not equal"| FAIL
```

**Comparison Path Details:**

| Path | Condition | Method | Tolerance |
|------|-----------|--------|-----------|
| **Special** | Contains `\pm` | Parse `A ± B` into `{A+B, A-B}` set | Exact |
| **Path 0** | After normalization | Direct string equality | Exact |
| **Path 1** | Both parse as numbers | `isclose(pred, ref, rel_tol=1e-4)` | 0.01% |
| **Path 2** | Multiple comma-separated values | Sort components, compare as sets | Exact |
| **Path 3** | LaTeX/symbolic expressions | `sympy.simplify()` or `latex2sympy` | Exact |

**Sources:** [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:223-288](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:216-281]()

### Symbolic Equality

The `symbolic_equal()` function handles algebraic expressions:

```mermaid
graph TD
    INPUT["Expression a, Expression b"]
    CHECK["latex2sympy available?"]
    
    subgraph "With latex2sympy"
        PARSE_L["Parse both via latex2sympy<br/>Fallback to parse_expr<br/>Fallback to raw string"]
        SIMPLIFY_L["simplify(parsed_a - parsed_b) == 0"]
    end
    
    subgraph "Without latex2sympy (training only)"
        TIMEOUT["Set 10-second alarm"]
        SIMPLIFY_S["simplify(a) == simplify(b)"]
        CLEAR["Clear alarm"]
    end
    
    RESULT["Return True/False"]
    
    INPUT --> CHECK
    CHECK -->|"Available"| PARSE_L
    CHECK -->|"Not available"| TIMEOUT
    
    PARSE_L --> SIMPLIFY_L
    TIMEOUT --> SIMPLIFY_S
    SIMPLIFY_S --> CLEAR
    
    SIMPLIFY_L --> RESULT
    CLEAR --> RESULT
```

**Implementation Differences:**

- **Training Environment**: Includes timeout protection (10 seconds) to prevent infinite loops in symbolic computation
- **Evolving Environment**: No timeout, assumes latex2sympy is available

**Sources:** [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:186-220](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:191-213]()

### Special Case: Plus-Minus Handling

The `check_pm_match()` nested function handles the `\pm` notation:

**Example:**
- Reference: `5 \pm 3`
- Prediction: `8, 2` or `2, 8`
- Expected sets: `{8, 2}` equals `{5+3, 5-3}` = `{8, 2}` ✓

The comparison is order-agnostic, splitting on commas or semicolons and comparing as normalized sets.

**Sources:** [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:236-254](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:229-247]()

### Reward Computation

The `compute_score()` function wraps the comparison logic:

```python
def compute_score(solution_str: str, ground_truth: Any) -> float:
    """
    Returns:
        float: 1.0 if correct, 0.0 if incorrect
    """
    try:
        pred_answer = extract_answer(solution_str)
        is_correct = math_equal(pred_answer, str(ground_truth))
        return 1.0 if is_correct else 0.0
    except Exception as e:
        # Error handling with logging
        return 0.0
```

Unlike DAPO Math which returns -1.0 for incorrect answers, Qwen2.5-Math returns 0.0 for sparse reward RL scenarios.

**Sources:** [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:31-51](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:31-51]()

## Evaluation System Comparison

The following table summarizes the key differences between the two evaluation systems:

| Feature | DAPO Math | Qwen2.5-Math |
|---------|-----------|--------------|
| **Primary Use** | Evolving environment | Training and evolving environments |
| **Answer Formats** | LaTeX `\boxed{}` only | Multiple (boxed, tags, GSM8K, natural) |
| **Normalization** | `normalize_final_answer()` with units/text removal | `strip_string()` with comprehensive LaTeX cleanup |
| **Comparison** | String equality after normalization | Multi-path (string, numeric, symbolic, tuples) |
| **Rewards** | `1.0` / `-1.0` | `1.0` / `0.0` |
| **Modes** | Minerva or Strict Box | Single unified mode |
| **Symbolic Equality** | Not supported | Supported via sympy/latex2sympy2 |
| **Special Cases** | None | `\pm` notation, unordered tuples |
| **Timeout Protection** | No | Yes (training only, 10s for symbolic) |
| **Truncation** | Last 300 chars | Full solution string |

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:1-265](), [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:1-301](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:1-294]()

## Integration with Environment Workflow

The scoring functions integrate into the environment step cycle:

```mermaid
sequenceDiagram
    participant Env as "Environment"
    participant Eval as "Evaluation Module"
    participant Extract as "extract_answer /<br/>last_boxed_only_string"
    participant Compare as "math_equal / verify"
    
    Note over Env: Agent completes episode
    Env->>Env: "Detect terminal state"
    Env->>Eval: "compute_score(solution, ground_truth)"
    
    Eval->>Extract: "Extract answer from solution"
    Extract-->>Eval: "Extracted answer"
    
    Eval->>Compare: "Compare with ground truth"
    
    alt Qwen2.5-Math
        Compare->>Compare: "Try string equality"
        Compare->>Compare: "Try numeric comparison"
        Compare->>Compare: "Try tuple comparison"
        Compare->>Compare: "Try symbolic equality"
    else DAPO Math
        Compare->>Compare: "Normalize both answers"
        Compare->>Compare: "String equality"
    end
    
    Compare-->>Eval: "is_correct: bool"
    Eval-->>Env: "reward: 1.0 or 0.0/-1.0"
    
    Note over Env: "Reward signal for RL training"
```

The reward is only computed at terminal states (when `done=True`), making this a sparse reward reinforcement learning environment. For information about the complete environment step cycle, see [Environment Manager Base](#5.1).

**Sources:** [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:31-51](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:31-51](), [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:239-265]()

---