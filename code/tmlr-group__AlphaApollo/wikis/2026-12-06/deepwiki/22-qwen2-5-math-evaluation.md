# Qwen2.5-Math Evaluation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py](alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py)
- [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py](alphaapollo/core/environments/informal_math_training/utils/qwen_math.py)

</details>



This document describes the Qwen2.5-Math evaluation system used in AlphaApollo for computing reward signals during training and evaluating model performance during testing. The system extracts answers from model-generated solutions and compares them against ground truth using multiple comparison strategies.

For detailed information about the mathematical comparison algorithms (normalization, symbolic equality, numerical comparison), see [Mathematical Answer Comparison](#7.2). This page focuses on the overall evaluation architecture, answer extraction mechanisms, and integration with AlphaApollo's environment system.

## Overview

The Qwen2.5-Math evaluation system is aligned with the official Qwen2.5-Math evaluation suite and provides a binary scoring function: 1.0 for correct answers and 0.0 for incorrect answers. The system is implemented in two locations within the codebase:

- Training environment: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py]()
- Evolving environment: [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py]()

Both implementations share identical evaluation logic but exist in separate locations to support the training and evolution workflows independently.

**Evaluation Flow Diagram**

```mermaid
graph TB
    SolutionStr["Solution String<br/>(model output)"]
    GroundTruth["Ground Truth Answer<br/>(dataset reference)"]
    
    ComputeScore["compute_score()"]
    ExtractAnswer["extract_answer()"]
    MathEqual["math_equal()"]
    
    PredAnswer["Predicted Answer<br/>(extracted string)"]
    Score["Score<br/>(1.0 or 0.0)"]
    
    SolutionStr --> ComputeScore
    GroundTruth --> ComputeScore
    
    ComputeScore --> ExtractAnswer
    ExtractAnswer --> PredAnswer
    
    PredAnswer --> MathEqual
    GroundTruth --> MathEqual
    
    MathEqual --> Score
    
    Error["Exception Handler<br/>Returns 0.0"]
    ComputeScore -.->|on error| Error
    Error --> Score
```

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:31-51](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:31-51]()

## Main Entry Point: compute_score()

The `compute_score()` function serves as the primary interface for reward computation. It accepts a solution string (the model's complete response) and a ground truth answer, returning a float score.

| Function | Parameters | Return Type | Description |
|----------|-----------|-------------|-------------|
| `compute_score()` | `solution_str: str`, `ground_truth: Any` | `float` | Main evaluation function returning 1.0 for correct, 0.0 for incorrect |

The function implements error handling to ensure that evaluation failures do not crash the training pipeline. When exceptions occur, error details are logged to stdout and the function returns 0.0.

```mermaid
graph LR
    Input["solution_str, ground_truth"]
    Try["Try Block"]
    Extract["extract_answer(solution_str)"]
    Compare["math_equal(pred, ground_truth)"]
    Success["Return 1.0 or 0.0"]
    Except["Exception Handler"]
    Fail["Print error details<br/>Return 0.0"]
    
    Input --> Try
    Try --> Extract
    Extract --> Compare
    Compare --> Success
    
    Try -.->|exception| Except
    Except --> Fail
```

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:31-51]()

## Answer Extraction Strategies

The `extract_answer()` function implements a cascading strategy to extract answers from diverse solution formats. The system attempts multiple extraction methods in priority order, returning the first successful extraction.

**Answer Extraction Decision Tree**

```mermaid
graph TB
    Start["extract_answer(pred_str)"]
    Null{"pred_str<br/>is None?"}
    ReturnEmpty["Return empty string"]
    
    FindBox["find_box(pred_str)<br/>Search for \\boxed{}"]
    BoxFound{"Boxed<br/>found?"}
    ReturnBox["Return boxed content"]
    
    AnswerTag["extract_answer_segment()<br/>Search for &lt;answer&gt; tags"]
    TagFound{"Tag<br/>found?"}
    ReturnTag["Return tag content"]
    
    GSM8K["Regex: #### number<br/>GSM8K format"]
    GSM8KFound{"GSM8K<br/>found?"}
    ReturnGSM8K["Return number<br/>(cleaned)"]
    
    AnswerIs["Regex: The answer is X"]
    AnswerIsFound{"Pattern<br/>found?"}
    ReturnAnswerIs["Return X"]
    
    LastLine["Split by newline"]
    ReturnLastLine["Return last line"]
    
    Start --> Null
    Null -->|yes| ReturnEmpty
    Null -->|no| FindBox
    
    FindBox --> BoxFound
    BoxFound -->|yes| ReturnBox
    BoxFound -->|no| AnswerTag
    
    AnswerTag --> TagFound
    TagFound -->|yes| ReturnTag
    TagFound -->|no| GSM8K
    
    GSM8K --> GSM8KFound
    GSM8KFound -->|yes| ReturnGSM8K
    GSM8KFound -->|no| AnswerIs
    
    AnswerIs --> AnswerIsFound
    AnswerIsFound -->|yes| ReturnAnswerIs
    AnswerIsFound -->|no| LastLine
    
    LastLine --> ReturnLastLine
```

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:147-173]()

### Strategy 1: LaTeX Boxed Answers

The highest-priority extraction strategy searches for LaTeX boxed expressions using the `find_box()` function. This supports both `\boxed{}` and `\fbox{}` formats, which are standard in mathematical problem-solving.

The function uses the `regex` library (not `re`) to handle nested braces correctly, extracting the last occurrence when multiple boxed expressions exist.

```mermaid
graph LR
    Input["Solution string"]
    SearchBoxed["regex.findall()<br/>\\boxed{...}"]
    FoundBoxed{"Found<br/>results?"}
    SearchFbox["regex.findall()<br/>\\fbox{...}"]
    FoundFbox{"Found<br/>results?"}
    ReturnLast["Return last match"]
    ReturnNone["Return None"]
    
    Input --> SearchBoxed
    SearchBoxed --> FoundBoxed
    FoundBoxed -->|yes| ReturnLast
    FoundBoxed -->|no| SearchFbox
    SearchFbox --> FoundFbox
    FoundFbox -->|yes| ReturnLast
    FoundFbox -->|no| ReturnNone
```

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:137-144]()

### Strategy 2: Answer Tags

The `extract_answer_segment()` function searches for XML-style `<answer>` tags in the solution string. This format is commonly used by models trained to structure their outputs.

The function uses `re.finditer()` with the `re.DOTALL` flag to match across newlines and returns the last occurrence if multiple answer tags are present.

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:290-301](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:283-294]()

### Strategy 3: GSM8K Format

The GSM8K dataset format uses `#### number` to denote final answers. This strategy extracts numeric answers following the `####` marker, removing commas and dollar signs for normalization.

Pattern: `r"####\s*(-?[0-9\.\,]+)"`

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:158-160]()

### Strategy 4: Natural Language Pattern

This strategy searches for natural language patterns like "The answer is X" or "The final answer is X". It uses a flexible regex pattern that matches various phrasings and extracts the content following the pattern.

Pattern: `r'(?:[Tt]he(?:\s+final)?(?:\s+answer)?(?:\s+is)?:?)\s*([^\n]+)'`

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:163-165]()

### Strategy 5: Last Line Fallback

As a last resort, the system assumes the answer is in the last line of the solution. This handles cases where the model places its final answer at the end without special formatting.

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:168-169]()

## Answer Comparison: math_equal()

The `math_equal()` function compares predicted and reference answers using a sophisticated multi-path comparison strategy. This function is detailed in [Mathematical Answer Comparison](#7.2), but the high-level comparison paths are:

| Priority | Comparison Type | Description |
|----------|----------------|-------------|
| Special | Plus-Minus (`\pm`) | Checks if `A ± B` notation matches a two-element list |
| 0 | Normalized String Equality | Direct string comparison after `strip_string()` normalization |
| 1 | Numerical Comparison | Parses as floats and uses `isclose()` with `rel_tol=1e-4` |
| 2 | Unordered Tuple/Vector | Compares multi-element answers order-agnostically |
| 3 | Symbolic Comparison | Uses sympy/latex2sympy2 for algebraic equivalence |

**Code Entity Mapping**

```mermaid
graph TB
    subgraph "Core Functions"
        CS["compute_score()<br/>Line 31-51"]
        EA["extract_answer()<br/>Line 147-173"]
        ME["math_equal()<br/>Line 223-288"]
    end
    
    subgraph "Extraction Helpers"
        FB["find_box()<br/>Line 137-144"]
        EAS["extract_answer_segment()<br/>Line 290-301"]
    end
    
    subgraph "Normalization"
        SS["strip_string()<br/>Line 91-134"]
        FF["_fix_fracs()<br/>Line 54-83"]
        FS["_fix_sqrt()<br/>Line 86-88"]
    end
    
    subgraph "Comparison Helpers"
        PD["parse_digits()<br/>Line 172-179"]
        ID["is_digit()<br/>Line 182-184"]
        SE["symbolic_equal()<br/>Line 186-220"]
    end
    
    CS --> EA
    CS --> ME
    
    EA --> FB
    EA --> EAS
    
    ME --> SS
    ME --> PD
    ME --> ID
    ME --> SE
    
    SS --> FF
    SS --> FS
```

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:1-301]()

## String Normalization

The `strip_string()` function performs comprehensive normalization to handle LaTeX formatting, units, and mathematical notation inconsistencies. This normalization is critical for both string equality checks and as a preprocessing step before symbolic comparison.

**Normalization Operations**

| Operation | Example | Purpose |
|-----------|---------|---------|
| LaTeX text removal | `\text{meters}` → `meters` | Remove text wrappers |
| Unit removal | `45°`, `45\circ` → `45` | Remove degree symbols |
| Percentage removal | `50\%`, `50%` → `50` | Remove percent signs |
| Fraction normalization | `\tfrac`, `\dfrac` → `\frac` | Standardize fraction commands |
| Bracket removal | `\left(`, `\right)` → `(`, `)` | Remove sizing commands |
| Whitespace removal | `a + b` → `a+b` | Eliminate spacing differences |

The function also calls `_fix_fracs()` to add missing braces in fraction notation and `_fix_sqrt()` to add braces around square root arguments.

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:91-134]()

## Symbolic Comparison

The `symbolic_equal()` function provides algebraic equivalence checking using symbolic mathematics libraries. The system has an optional dependency on `latex2sympy2` for improved LaTeX parsing, with fallback to pure sympy parsing.

**Symbolic Equality Flow**

```mermaid
graph TB
    Input["Two expressions: a, b"]
    CheckLib{"latex2sympy2<br/>available?"}
    
    PathLatex["Try: latex2sympy(a) - latex2sympy(b)"]
    PathSympy["Try: parse_expr(a) - parse_expr(b)"]
    
    Simplify["simplify(difference)"]
    CheckZero{"Result == 0?"}
    
    ReturnTrue["Return True"]
    ReturnFalse["Return False"]
    
    Input --> CheckLib
    
    CheckLib -->|yes| PathLatex
    CheckLib -->|no| PathSympy
    
    PathLatex --> Simplify
    PathSympy --> Simplify
    
    Simplify --> CheckZero
    CheckZero -->|yes| ReturnTrue
    CheckZero -->|no| ReturnFalse
    
    PathLatex -.->|exception| ReturnFalse
    PathSympy -.->|exception| ReturnFalse
    Simplify -.->|exception| ReturnFalse
```

The training environment version includes a timeout mechanism using `signal.SIGALRM` to prevent hanging on complex symbolic simplifications (10-second timeout). The evolving environment version lacks this timeout protection.

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:186-220](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:191-220]()

## Integration with Environment System

The Qwen2.5-Math evaluation system is integrated into AlphaApollo's environment architecture as the reward computation mechanism. Both training and evolving environments import and use `compute_score()` to evaluate solution correctness.

**Environment Integration Points**

```mermaid
graph TB
    subgraph "Training Environment"
        TrainEnv["InformalMathTrainingEnv"]
        TrainQwen["qwen_math.compute_score()"]
        TrainEnv --> TrainQwen
    end
    
    subgraph "Evolving Environment"
        EvolveEnv["InformalMathEvolvingEnv"]
        EvolveQwen["qwen_math.compute_score()"]
        EvolveEnv --> EvolveQwen
    end
    
    subgraph "Shared Evaluation Logic"
        ExtractLogic["extract_answer()"]
        CompareLogic["math_equal()"]
        NormLogic["strip_string()"]
        SymbLogic["symbolic_equal()"]
    end
    
    TrainQwen --> ExtractLogic
    EvolveQwen --> ExtractLogic
    
    TrainQwen --> CompareLogic
    EvolveQwen --> CompareLogic
    
    CompareLogic --> NormLogic
    CompareLogic --> SymbLogic
```

The evaluation is called during the environment's terminal state processing to compute the reward signal that drives reinforcement learning algorithms (GRPO, PPO, DAPO) in the RL workflow and provides success metrics in the test workflow.

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py]()

## Dependencies

The Qwen2.5-Math evaluation system has the following dependencies:

| Package | Purpose | Optional |
|---------|---------|----------|
| `re` | Standard regex operations | No |
| `regex` | Advanced regex with nested brace support | No |
| `math.isclose` | Numerical comparison with tolerance | No |
| `sympy` | Symbolic mathematics | No |
| `latex2sympy2` | LaTeX to SymPy expression parsing | Yes |

The `latex2sympy2` package is optional. If unavailable, the system falls back to using only `sympy.parse_expr()` for symbolic parsing, which may have reduced LaTeX parsing capabilities.

A runtime check determines library availability:

```python
try:
    from latex2sympy2 import latex2sympy
    LATEX2SYMPY_AVAILABLE = True
except ImportError:
    LATEX2SYMPY_AVAILABLE = False
```

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:24-29]()

## Error Handling

The evaluation system implements defensive error handling at multiple levels:

1. **Top-level exception handling**: `compute_score()` wraps all evaluation logic in a try-except block, printing diagnostic information and returning 0.0 on any exception
2. **Parsing exceptions**: Each parsing attempt (symbolic, numeric) catches exceptions and returns False/None rather than propagating errors
3. **Timeout protection**: The training environment's `symbolic_equal()` includes a 10-second timeout to prevent infinite loops in symbolic simplification

This defensive approach ensures that evaluation errors never crash training runs, though it means some legitimate correct answers may be scored as incorrect if evaluation fails.

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:42-51](), [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:186-220]()

---