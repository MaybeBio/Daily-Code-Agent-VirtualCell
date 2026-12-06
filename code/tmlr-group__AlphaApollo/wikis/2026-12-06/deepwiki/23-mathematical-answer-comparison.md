# Mathematical Answer Comparison

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py](alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py)
- [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py](alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py)

</details>



## Purpose and Scope

This document describes the mathematical answer comparison systems used in AlphaApollo for evaluating whether model-generated solutions match ground truth answers. The comparison logic handles multiple answer formats, normalizes LaTeX expressions, performs symbolic equality checks, and provides numerical comparisons with appropriate tolerance.

For information about the overall evaluation framework and scoring mechanisms, see [Qwen2.5-Math Evaluation](#7.1). This page focuses specifically on the answer extraction, normalization, and comparison algorithms.

## Overview

AlphaApollo implements two distinct answer comparison strategies:

1. **Minerva-style comparison** - Based on pattern matching and string normalization, adapted from the HENDRYCKS MATH evaluation harness
2. **Qwen2.5-Math comparison** - A more sophisticated approach with symbolic equality checking and multiple fallback paths

Both strategies share common components for answer extraction and normalization but differ in their comparison logic.

```mermaid
graph TB
    subgraph "Answer Extraction"
        INPUT["Model Solution String"]
        BOXED["last_boxed_only_string()"]
        TAG["extract_answer_segment()"]
        PATTERN["Pattern Matching<br/>(Answer:, ####)"]
        INPUT --> BOXED
        INPUT --> TAG
        INPUT --> PATTERN
    end
    
    subgraph "Normalization"
        NORM["normalize_final_answer()<br/>(Minerva)"]
        STRIP["strip_string()<br/>(Qwen2.5-Math)"]
        FIX_FRAC["_fix_fracs()"]
        FIX_SQRT["_fix_sqrt()"]
        
        STRIP --> FIX_FRAC
        STRIP --> FIX_SQRT
    end
    
    subgraph "Comparison Strategies"
        STRING["String Equality"]
        NUMERIC["Numerical Comparison<br/>parse_digits() + isclose()"]
        SYMBOLIC["Symbolic Equality<br/>symbolic_equal()"]
        TUPLE["Unordered Tuple<br/>Comparison"]
        PM["Plus-Minus<br/>Expansion Check"]
    end
    
    BOXED --> NORM
    BOXED --> STRIP
    TAG --> STRIP
    PATTERN --> NORM
    PATTERN --> STRIP
    
    NORM --> STRING
    STRIP --> STRING
    STRIP --> NUMERIC
    STRIP --> SYMBOLIC
    STRIP --> TUPLE
    STRIP --> PM
    
    STRING --> RESULT["Comparison Result"]
    NUMERIC --> RESULT
    SYMBOLIC --> RESULT
    TUPLE --> RESULT
    PM --> RESULT
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:20-47](), [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:125-163](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:31-51](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:147-173]()

## Answer Extraction

### Boxed Expression Extraction

The `last_boxed_only_string` function extracts the last LaTeX `\boxed{}` expression from a solution string. This is the standard format for MATH dataset answers and many mathematical problem-solving models.

| Function | Purpose | Return Value |
|----------|---------|--------------|
| `last_boxed_only_string(string)` | Extract last `\boxed{...}` expression | Complete boxed string or `None` |
| `remove_boxed(s)` | Strip `\boxed{}` wrapper | Content inside boxed expression |

The extraction algorithm maintains a brace counter to correctly handle nested braces:

```mermaid
graph LR
    START["Find last '\\boxed{'"]
    SCAN["Scan characters"]
    OPEN["Increment counter<br/>on '{'"]
    CLOSE["Decrement counter<br/>on '}'"]
    FOUND["Counter reaches 0:<br/>Extract substring"]
    NONE["No valid boxed:<br/>Return None"]
    
    START --> SCAN
    SCAN -->|"{" found| OPEN
    SCAN -->|"}" found| CLOSE
    CLOSE -->|counter == 0| FOUND
    SCAN -->|end of string| NONE
    OPEN --> SCAN
    CLOSE --> SCAN
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:20-47](), [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:50-62](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:137-144]()

### Multi-Format Answer Extraction

The `extract_answer` function in Qwen2.5-Math evaluation implements a priority-based extraction strategy:

| Priority | Format | Pattern | Example |
|----------|--------|---------|---------|
| 1 | Boxed LaTeX | `\boxed{...}` or `\fbox{...}` | `\boxed{42}` |
| 2 | Answer tags | `<answer>...</answer>` | `<answer>42</answer>` |
| 3 | GSM8K format | `#### number` | `#### 42` |
| 4 | Natural language | "The answer is X" | "The answer is 42" |
| 5 | Last line | Final non-empty line | Last line of solution |

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:147-173](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:283-294]()

## Answer Normalization

### Minerva-Style Normalization

The `normalize_final_answer` function applies extensive normalization to mathematical expressions:

```mermaid
graph TB
    INPUT["Input Answer String"]
    
    subgraph "Step 1: Equation Handling"
        SPLIT["Split on '='<br/>Take last part"]
    end
    
    subgraph "Step 2: Substitutions"
        SUB1["Remove articles: 'a', 'an'"]
        SUB2["Remove spaces and separators"]
        SUB3["Replace mbox → text"]
        SUB4["Normalize 'and' separators"]
    end
    
    subgraph "Step 3: Unit Removal"
        REMOVE["Remove 80+ unit types:<br/>square, dollars, mph,<br/>inches, hours, meters, etc."]
    end
    
    subgraph "Step 4: LaTeX Normalization"
        LATEX1["Extract from $...$ delimiters"]
        LATEX2["Strip \\text{}, \\textbf{},<br/>\\overline{}, \\boxed{}"]
        LATEX3["Fix shorthand: \\fracab → \\frac{a}{b}"]
        LATEX4["Fix shorthand: \\sqrta → \\sqrt{a}"]
    end
    
    subgraph "Step 5: Number Handling"
        NUM["Remove commas from<br/>pure numeric strings"]
    end
    
    INPUT --> SPLIT
    SPLIT --> SUB1
    SUB1 --> SUB2
    SUB2 --> SUB3
    SUB3 --> REMOVE
    REMOVE --> LATEX1
    LATEX1 --> LATEX2
    LATEX2 --> LATEX3
    LATEX3 --> LATEX4
    LATEX4 --> NUM
    NUM --> OUTPUT["Normalized String"]
```

**Substitution Table:**

| Before | After | Purpose |
|--------|-------|---------|
| `"an "` | `""` | Remove articles |
| `"a "` | `""` | Remove articles |
| `".$"` | `"$"` | Clean separators |
| `"\\$"` | `""` | Remove dollar signs |
| `r"\ "` | `""` | Remove escaped spaces |
| `" "` | `""` | Remove all spaces |
| `"mbox"` | `"text"` | Normalize LaTeX commands |

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:125-163](), [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:67-122]()

### Qwen2.5-Math String Normalization

The `strip_string` function provides enhanced normalization with focus on unit handling and LaTeX cleanup:

```mermaid
graph TB
    INPUT["Input String"]
    
    subgraph "Text/Unit Wrapper Removal"
        TEXT["Strip \\text{...}"]
        MBOX["Strip \\mbox{...}"]
    end
    
    subgraph "Degree/Percentage Symbols"
        DEG1["Remove ^{\\circ}"]
        DEG2["Remove \\circ"]
        DEG3["Remove ° character"]
        PERC1["Remove \\%"]
        PERC2["Remove % character"]
    end
    
    subgraph "Unit Removal"
        UNIT1["Remove 'degrees'"]
        UNIT2["Remove 'inches^2'"]
        UNIT3["Remove 'square inches'"]
    end
    
    subgraph "LaTeX Command Normalization"
        NEWLINE["Remove \\n"]
        PERIOD["Remove trailing '.'"]
        EXCLAIM["Remove \\!"]
        BACKSLASH["Normalize \\\\"]
        FRAC["tfrac, dfrac → frac"]
        PAREN["Remove \\left, \\right"]
        DOLLAR["Remove $ signs"]
    end
    
    subgraph "Final Fixes"
        FIXF["_fix_fracs()"]
        FIXS["_fix_sqrt()"]
        SPACE["Remove all spaces"]
        ZERO["Remove zero-width spaces"]
    end
    
    INPUT --> TEXT
    TEXT --> MBOX
    MBOX --> DEG1
    DEG1 --> DEG2
    DEG2 --> DEG3
    DEG3 --> PERC1
    PERC1 --> PERC2
    PERC2 --> UNIT1
    UNIT1 --> UNIT2
    UNIT2 --> UNIT3
    UNIT3 --> NEWLINE
    NEWLINE --> PERIOD
    PERIOD --> EXCLAIM
    EXCLAIM --> BACKSLASH
    BACKSLASH --> FRAC
    FRAC --> PAREN
    PAREN --> DOLLAR
    DOLLAR --> FIXF
    FIXF --> FIXS
    FIXS --> SPACE
    SPACE --> ZERO
    ZERO --> OUTPUT["Normalized String"]
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:91-134](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:54-83](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:86-88]()

## Comparison Strategies

### Minerva Criteria Comparison

The `is_correct_minerva` function implements a straightforward comparison approach:

```mermaid
graph TB
    SOLUTION["Solution String"]
    GT["Ground Truth"]
    
    EXTRACT["Extract answer using<br/>regex pattern<br/>'Answer: (...)' "]
    NORMALIZE_PRED["normalize_final_answer(pred)"]
    
    CHECK_GT["gt_need_extract?"]
    BOXED["Extract from boxed:<br/>last_boxed_only_string()<br/>then remove_boxed()"]
    NORMALIZE_GT["normalize_final_answer(gt)"]
    
    COMPARE["String equality:<br/>pred == gt"]
    
    SOLUTION --> EXTRACT
    EXTRACT --> NORMALIZE_PRED
    
    GT --> CHECK_GT
    CHECK_GT -->|Yes| BOXED
    CHECK_GT -->|No| NORMALIZE_GT
    BOXED --> NORMALIZE_GT
    
    NORMALIZE_PRED --> COMPARE
    NORMALIZE_GT --> COMPARE
    
    COMPARE --> RESULT["(is_correct, normalized_pred)"]
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:166-191]()

### Strict Box Verification

The `is_correct_strict_box` function checks only the last 100 characters of the prediction for a boxed answer:

| Step | Operation | Purpose |
|------|-----------|---------|
| 1 | Extract last 100 chars | Focus on final answer region |
| 2 | Find boxed expression | `last_boxed_only_string()` |
| 3 | Remove boxed wrapper | `remove_boxed()` |
| 4 | Exact string match | Compare with ground truth |
| 5 | Return 1 or -1 | Reward signal for RL |

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:194-216]()

### Qwen2.5-Math Multi-Path Comparison

The `math_equal` function implements a sophisticated multi-path comparison strategy with fallbacks:

```mermaid
graph TB
    PRED["Prediction"]
    REF["Reference"]
    
    NORM_PRED["strip_string(pred)"]
    NORM_REF["strip_string(ref)"]
    
    PATH0["Path 0: Direct String Match<br/>pred == ref"]
    PATH1["Path 1: Numerical Comparison<br/>is_digit() + isclose()"]
    PATH2["Path 2: Unordered Tuple/Vector<br/>sorted(parts) comparison"]
    PATH3["Path 3: Symbolic Equality<br/>symbolic_equal()"]
    PM["Special: Plus-Minus Expansion<br/>A±B vs [A+B, A-B]"]
    
    PRED --> PM
    REF --> PM
    PM -->|Match| TRUE["Return True"]
    
    PRED --> NORM_PRED
    REF --> NORM_REF
    
    NORM_PRED --> PATH0
    NORM_REF --> PATH0
    PATH0 -->|Match| TRUE
    PATH0 -->|No match| PATH1
    
    NORM_PRED --> PATH1
    NORM_REF --> PATH1
    PATH1 -->|Match within tolerance| TRUE
    PATH1 -->|No match| PATH2
    
    NORM_PRED --> PATH2
    NORM_REF --> PATH2
    PATH2 -->|Sets equal after sort| TRUE
    PATH2 -->|No match| PATH3
    
    NORM_PRED --> PATH3
    NORM_REF --> PATH3
    PATH3 -->|Symbolically equal| TRUE
    PATH3 -->|No match| FALSE["Return False"]
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:216-281]()

## Numerical Comparison

### Digit Parsing

The `parse_digits` function converts normalized strings to floating-point numbers:

```mermaid
graph LR
    INPUT["Input String"]
    STRIP["strip_string()"]
    REMOVE_COMMA["Remove commas"]
    PARSE["float() conversion"]
    CATCH["Exception handling"]
    
    INPUT --> STRIP
    STRIP --> REMOVE_COMMA
    REMOVE_COMMA --> PARSE
    PARSE -->|Success| FLOAT["Return float"]
    PARSE -->|Failure| CATCH
    CATCH --> NONE["Return None"]
```

The comparison uses `math.isclose()` with relative tolerance `1e-4` to handle floating-point precision issues.

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:176-188](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:263-267]()

## Symbolic Equality

### Symbol Parsing Strategy

The `symbolic_equal` function attempts multiple parsing strategies to check if two mathematical expressions are equivalent:

| Strategy | Library | Fallback |
|----------|---------|----------|
| LaTeX parsing | `latex2sympy2.latex2sympy()` | If available |
| Expression parsing | `sympy.parse_expr()` | If LaTeX fails |
| Simplification | `sympy.simplify(a - b) == 0` | Final check |

```mermaid
graph TB
    A["Expression A"]
    B["Expression B"]
    
    CHECK_LIB["latex2sympy2<br/>available?"]
    
    subgraph "With latex2sympy2"
        PARSE_LATEX_A["latex2sympy(A)"]
        PARSE_LATEX_B["latex2sympy(B)"]
        FALLBACK_A["On error:<br/>parse_expr(A)"]
        FALLBACK_B["On error:<br/>parse_expr(B)"]
    end
    
    subgraph "Without latex2sympy2"
        SIMPLE_A["simplify(A)"]
        SIMPLE_B["simplify(B)"]
    end
    
    SUBTRACT["Calculate:<br/>parsed_A - parsed_B"]
    SIMPLIFY["simplify(difference)"]
    CHECK["difference == 0"]
    
    A --> CHECK_LIB
    B --> CHECK_LIB
    
    CHECK_LIB -->|Yes| PARSE_LATEX_A
    CHECK_LIB -->|Yes| PARSE_LATEX_B
    CHECK_LIB -->|No| SIMPLE_A
    CHECK_LIB -->|No| SIMPLE_B
    
    PARSE_LATEX_A -->|Error| FALLBACK_A
    PARSE_LATEX_B -->|Error| FALLBACK_B
    
    PARSE_LATEX_A --> SUBTRACT
    PARSE_LATEX_B --> SUBTRACT
    FALLBACK_A --> SUBTRACT
    FALLBACK_B --> SUBTRACT
    
    SIMPLE_A --> EQUAL["A == B"]
    SIMPLE_B --> EQUAL
    
    SUBTRACT --> SIMPLIFY
    SIMPLIFY --> CHECK
    
    CHECK --> RESULT["Return bool"]
    EQUAL --> RESULT
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:191-213]()

## Special Case Handling

### Plus-Minus Expansion

The `math_equal` function handles the special case where one answer contains `\pm` (plus-minus) and the other is a list of two values:

**Example:**
- Reference: `5 \pm 3`
- Prediction: `8, 2` or `2, 8`
- Expected expansion: `{5+3, 5-3} = {8, 2}`

The algorithm:
1. Detects `\pm` pattern using regex `r"(.+?)\s*\\pm\s*(.+)"`
2. Extracts base value `A` and variation `B`
3. Computes normalized set `{A+B, A-B}`
4. Splits the other string on commas/semicolons
5. Compares normalized sets (order-agnostic)

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:228-252]()

### Unordered Tuple/Vector Comparison

When both prediction and reference can be split into multiple parts (comma or semicolon-separated), the comparison performs an order-agnostic check:

```mermaid
graph TB
    PRED["Prediction:<br/>'(1, 2, 3)'"]
    REF["Reference:<br/>'(3, 1, 2)'"]
    
    STRIP_PRED["Strip parentheses/brackets:<br/>'1, 2, 3'"]
    STRIP_REF["Strip parentheses/brackets:<br/>'3, 1, 2'"]
    
    SPLIT_PRED["Split on comma/semicolon:<br/>['1', '2', '3']"]
    SPLIT_REF["Split on comma/semicolon:<br/>['3', '1', '2']"]
    
    SORT_PRED["Sort parts:<br/>['1', '2', '3']"]
    SORT_REF["Sort parts:<br/>['1', '2', '3']"]
    
    COMPARE["sorted(pred) ==<br/>sorted(ref)"]
    
    PRED --> STRIP_PRED
    REF --> STRIP_REF
    STRIP_PRED --> SPLIT_PRED
    STRIP_REF --> SPLIT_REF
    SPLIT_PRED --> SORT_PRED
    SPLIT_REF --> SORT_REF
    SORT_PRED --> COMPARE
    SORT_REF --> COMPARE
    COMPARE --> RESULT["True (Match)"]
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:270-275]()

## Score Computation

### Reward Score Calculation

Both comparison strategies provide `compute_score` functions that return standardized reward values:

| Module | Function | Correct Reward | Incorrect Reward | Notes |
|--------|----------|----------------|------------------|-------|
| `dapo_math` | `compute_score()` | `1.0` | `-1.0` | Sparse reward for RL training |
| `qwen_math` | `compute_score()` | `1.0` | `0.0` | Standard accuracy metric |

The DAPO (Data-Augmented Policy Optimization) reward scheme uses negative rewards for incorrect answers to provide stronger learning signals during reinforcement learning.

```mermaid
graph TB
    INPUT["Solution String + Ground Truth"]
    
    subgraph "DAPO Math Scoring"
        DAPO_LIMIT["Limit to last 300 chars"]
        DAPO_VERIFY["verify()<br/>strict_box or minerva"]
        DAPO_REWARD["correct: 1.0<br/>incorrect: -1.0"]
    end
    
    subgraph "Qwen2.5-Math Scoring"
        QWEN_EXTRACT["extract_answer()"]
        QWEN_COMPARE["math_equal()"]
        QWEN_REWARD["correct: 1.0<br/>incorrect: 0.0"]
    end
    
    INPUT --> DAPO_LIMIT
    INPUT --> QWEN_EXTRACT
    
    DAPO_LIMIT --> DAPO_VERIFY
    DAPO_VERIFY --> DAPO_REWARD
    
    QWEN_EXTRACT --> QWEN_COMPARE
    QWEN_COMPARE --> QWEN_REWARD
    
    DAPO_REWARD --> SCORE["Final Score"]
    QWEN_REWARD --> SCORE
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:239-265](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:31-51]()

## Comparison Strategy Selection

The choice between Minerva and Qwen2.5-Math comparison depends on the use case:

| Use Case | Recommended Strategy | Rationale |
|----------|---------------------|-----------|
| MATH dataset evaluation | Minerva with `gt_need_extract=True` | Ground truth has boxed format |
| GSM8K evaluation | Qwen2.5-Math | Multiple answer formats |
| RL training | DAPO with `strict_box_verify=True` | Forces consistent output format |
| General mathematical QA | Qwen2.5-Math | Robust to format variations |

The `verify` function in `dapo_math` acts as a router between strategies based on the `strict_box_verify` parameter.

**Sources:** [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:219-236]()

---