# Utility Functions

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/base.py](alphaapollo/core/environments/base.py)
- [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py](alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py)
- [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py](alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py)

</details>



This page documents the utility functions used throughout AlphaApollo for data processing, mathematical answer evaluation, and reward computation. These functions support the core environment and workflow operations by providing standardized methods for data type conversion, answer extraction, normalization, and correctness verification.

For information about environment management interfaces, see [Environment Manager APIs](#9.2). For core environment lifecycle methods, see [Environment Core APIs](#9.3).

---

## Overview

AlphaApollo provides utility functions organized into three primary categories:

| Category | Purpose | Primary Modules |
|----------|---------|-----------------|
| Data Conversion | Convert between PyTorch tensors, NumPy arrays, and Python native types | `base.py` |
| Answer Extraction | Extract final answers from model-generated solution strings | `dapo_math.py`, `qwen_math.py` |
| Evaluation & Scoring | Verify correctness and compute reward scores | `dapo_math.py`, `qwen_math.py` |

The codebase supports two evaluation paradigms: **DAPO Math** (strict boxed answer verification) and **Qwen2.5-Math** (robust multi-strategy comparison). These evaluation systems are used throughout the RL and evolution workflows to compute rewards.

Sources: [alphaapollo/core/environments/base.py:25-34](), [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:1-265](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:1-294]()

---

## Data Type Conversion

### to_numpy Function

The `to_numpy()` function provides a unified interface for converting various data types to NumPy arrays. This utility is essential for standardizing data formats when passing information between environments, PyTorch models, and the verl infrastructure.

```mermaid
graph LR
    INPUT["Input Data"]
    CHECK{"Type Check"}
    TORCH["torch.Tensor"]
    NUMPY["np.ndarray"]
    PRIMITIVES["int/float/bool/Tuple/List"]
    OUTPUT["np.ndarray Output"]
    ERROR["ValueError"]
    
    INPUT --> CHECK
    CHECK -->|"isinstance(torch.Tensor)"| TORCH
    CHECK -->|"isinstance(np.ndarray)"| NUMPY
    CHECK -->|"isinstance(primitives)"| PRIMITIVES
    CHECK -->|"other"| ERROR
    
    TORCH -->|".detach().cpu().numpy()"| OUTPUT
    NUMPY -->|"pass through"| OUTPUT
    PRIMITIVES -->|"np.array()"| OUTPUT
```

**Function Signature:**
```python
def to_numpy(data) -> np.ndarray
```

**Type Handling:**

| Input Type | Conversion Method |
|------------|-------------------|
| `torch.Tensor` | `data.detach().cpu().numpy()` |
| `np.ndarray` | Pass through (no conversion) |
| `int`, `float`, `bool` | `np.array(data)` |
| `Tuple`, `List` | `np.array(data)` |
| Other | Raises `ValueError` |

**Usage Context:**

The `to_numpy()` function is used extensively in `EnvironmentManagerBase.step()` to standardize rewards and done flags before returning them to the workflow:

```python
# From EnvironmentManagerBase.step()
rewards = to_numpy(rewards)
dones = to_numpy(dones)
```

Sources: [alphaapollo/core/environments/base.py:25-34](), [alphaapollo/core/environments/base.py:96-97]()

---

## Mathematical Answer Extraction

### DAPO Math Extraction

#### last_boxed_only_string

Extracts the **last** LaTeX boxed expression from a solution string by tracking brace matching.

```mermaid
graph TD
    START["Input: solution_str"]
    FIND["Find last '\\boxed{' position"]
    NOTFOUND{"Found?"}
    SCAN["Scan forward tracking braces"]
    COUNT["num_left_braces_open counter"]
    BRACE{"Character type?"}
    LEFTB["'{': increment counter"]
    RIGHTB["'}': decrement counter"]
    ZERO{"counter == 0?"}
    EXTRACT["Extract substring"]
    RETURN["Return boxed expression"]
    NONE["Return None"]
    
    START --> FIND
    FIND --> NOTFOUND
    NOTFOUND -->|"idx < 0"| NONE
    NOTFOUND -->|"idx >= 0"| SCAN
    SCAN --> COUNT
    COUNT --> BRACE
    BRACE --> LEFTB
    BRACE --> RIGHTB
    LEFTB --> ZERO
    RIGHTB --> ZERO
    ZERO -->|"No"| BRACE
    ZERO -->|"Yes"| EXTRACT
    EXTRACT --> RETURN
```

**Algorithm:** Uses a cursor starting at the last `\boxed{` position, incrementing a counter for each `{` and decrementing for each `}`. When the counter reaches zero, the matching closing brace is found.

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:20-47]()

#### remove_boxed

Removes the `\boxed{...}` wrapper from a string, returning only the content inside.

**Input/Output Examples:**

| Input | Output |
|-------|--------|
| `\boxed{42}` | `42` |
| `\boxed{x^2 + 1}` | `x^2 + 1` |

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:50-62]()

### Qwen2.5-Math Extraction

#### extract_answer

The `extract_answer()` function implements a multi-strategy approach to extract answers from diverse solution formats:

```mermaid
graph TD
    START["Input: pred_str"]
    NULL{"pred_str is None?"}
    BOXED["find_box() - Search for \\boxed{}"]
    FOUND1{"Found?"}
    TAG["extract_answer_segment() - Search <answer> tags"]
    FOUND2{"Found?"}
    GSM8K["Regex: #### number format"]
    FOUND3{"Found?"}
    ANSWER["Regex: 'The answer is X'"]
    FOUND4{"Found?"}
    LASTLINE["Take last line"]
    RETURN["Return extracted answer"]
    EMPTY["Return empty string"]
    
    START --> NULL
    NULL -->|"Yes"| EMPTY
    NULL -->|"No"| BOXED
    BOXED --> FOUND1
    FOUND1 -->|"Yes"| RETURN
    FOUND1 -->|"No"| TAG
    TAG --> FOUND2
    FOUND2 -->|"Yes"| RETURN
    FOUND2 -->|"No"| GSM8K
    GSM8K --> FOUND3
    FOUND3 -->|"Yes"| RETURN
    FOUND3 -->|"No"| ANSWER
    ANSWER --> FOUND4
    FOUND4 -->|"Yes"| RETURN
    FOUND4 -->|"No"| LASTLINE
    LASTLINE --> RETURN
```

**Extraction Priority:**

1. **Boxed LaTeX format:** `\boxed{answer}` or `\fbox{answer}`
2. **XML-style tags:** `<answer>answer</answer>`
3. **GSM8K format:** `#### number`
4. **Natural language:** "The answer is X" or "The final answer is X"
5. **Fallback:** Last line of the solution

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:147-173]()

#### find_box

Uses regex to find boxed answers, supporting both `\boxed{}` and `\fbox{}` LaTeX commands:

```python
res = regex.findall(r"\\boxed\{(.*)\}", string)
if not res:
    res = regex.findall(r"\\fbox\{(.*)\}", string)
```

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:137-144]()

#### extract_answer_segment

Extracts content from `<answer>...</answer>` XML-style tags. Returns the content of the **last** occurrence if multiple tags exist.

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:283-294]()

---

## Answer Normalization

### DAPO Math Normalization

#### normalize_final_answer

Performs comprehensive normalization to prepare answers for comparison:

```mermaid
graph TD
    INPUT["Input: final_answer"]
    SPLIT["Split on '=' and take last part"]
    SUBST["Apply SUBSTITUTIONS list"]
    REMOVE["Remove REMOVED_EXPRESSIONS"]
    LATEX["Normalize LaTeX commands"]
    FRAC["Fix \\frac shorthand"]
    SQRT["Fix \\sqrt shorthand"]
    DOLLAR["Remove dollar signs"]
    COMMA["Remove commas from numbers"]
    OUTPUT["Return normalized string"]
    
    INPUT --> SPLIT
    SPLIT --> SUBST
    SUBST --> REMOVE
    REMOVE --> LATEX
    LATEX --> FRAC
    FRAC --> SQRT
    SQRT --> DOLLAR
    DOLLAR --> COMMA
    COMMA --> OUTPUT
```

**Normalization Steps:**

| Step | Examples |
|------|----------|
| Split on `=` | `x = 42` → `42` |
| Remove articles | `an apple`, `a dog` → `apple`, `dog` |
| Remove units | `square`, `inches`, `mph`, `dollars`, `degrees` |
| Normalize LaTeX | `\text{...}`, `\textbf{...}`, `\overline{...}`, `\boxed{...}` |
| Fix fractions | `\fracab` → `\frac{a}{b}` |
| Fix square roots | `\sqrta` → `\sqrt{a}` |
| Remove formatting | `$`, spaces, commas in numbers |

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:66-163]()

### Qwen2.5-Math Normalization

#### strip_string

Enhanced normalization that handles units, LaTeX commands, and special characters:

```python
# Unit removal examples:
"45 degrees" → "45"
"25 square inches" → "25"
"90^{\circ}" → "90"

# LaTeX normalization:
"\text{answer}" → "answer"
"\tfrac" → "\frac"
"\dfrac" → "\frac"
```

**Key Features:**

- Removes degree symbols (`°`, `^\circ`, `\circ`)
- Removes percentage symbols
- Normalizes fraction and square root commands via `_fix_fracs()` and `_fix_sqrt()`
- Removes zero-width spaces (`\u200b`)
- Strips all regular spaces for robust comparison

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:91-134]()

#### _fix_fracs and _fix_sqrt

Helper functions that convert LaTeX shorthand to standard format:

**_fix_fracs:**
- `\fracab` → `\frac{a}{b}`
- `\frac{abc}{def}` → (unchanged)
- `\fracabc` → `\frac{a}{b}c`

**_fix_sqrt:**
- `\sqrta` → `\sqrt{a}`
- `\sqrtab` → `\sqrt{a}b`

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:54-88]()

---

## Answer Verification and Scoring

### DAPO Math Verification

The DAPO evaluation system provides two verification modes:

```mermaid
graph TD
    VERIFY["verify(solution_str, answer, strict_box_verify, pause_tokens_index)"]
    MODE{"strict_box_verify?"}
    STRICT["is_correct_strict_box()"]
    MINERVA["is_correct_minerva()"]
    EXTRACT_STRICT["Extract last 100 chars"]
    EXTRACT_MIN["Extract via regex pattern"]
    BOX["Find \\boxed{} answer"]
    NORM_MIN["normalize_final_answer()"]
    COMPARE_STRICT["Compare extracted_pred == gt"]
    COMPARE_MIN["Compare normalized pred == gt"]
    SCORE["Return (correct, pred)"]
    
    VERIFY --> MODE
    MODE -->|"True"| STRICT
    MODE -->|"False"| MINERVA
    
    STRICT --> EXTRACT_STRICT
    EXTRACT_STRICT --> BOX
    BOX --> COMPARE_STRICT
    COMPARE_STRICT --> SCORE
    
    MINERVA --> EXTRACT_MIN
    EXTRACT_MIN --> NORM_MIN
    NORM_MIN --> COMPARE_MIN
    COMPARE_MIN --> SCORE
```

#### is_correct_minerva

Verification using the Minerva evaluation criteria:

**Steps:**
1. Extract answer using regex pattern (default: `r"(?i)Answer\s*:\s*([^\n]+)"`)
2. Normalize both prediction and ground truth using `normalize_final_answer()`
3. Compare normalized strings for exact equality

**Parameters:**
- `gt_need_extract`: If `True`, ground truth is boxed LaTeX that needs extraction
- `answer_pattern`: Regex pattern for extraction (customizable)

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:166-191]()

#### is_correct_strict_box

Stricter verification requiring boxed LaTeX format:

**Steps:**
1. Limit to last 100 characters (or from last pause token)
2. Extract boxed answer using `last_boxed_only_string()`
3. Remove boxed wrapper with `remove_boxed()`
4. Compare directly with ground truth (no normalization)

**Returns:**
- `1` if correct
- `-1` if incorrect
- Extracted prediction (or `None` if no box found)

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:194-216]()

#### compute_score (DAPO)

Top-level scoring function for DAPO evaluation:

```python
def compute_score(
    solution_str: str,
    ground_truth: str,
    strict_box_verify: bool = True,
    pause_tokens_index: Optional[list[int]] = None,
) -> float
```

**Behavior:**
- Limits solution to last 300 characters for efficiency
- Calls `verify()` with appropriate mode
- Returns `1.0` if correct, `-1.0` if incorrect

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:239-265]()

---

### Qwen2.5-Math Verification

The Qwen2.5-Math evaluation system implements a sophisticated multi-strategy comparison:

```mermaid
graph LR
    START["compute_score(solution_str, ground_truth)"]
    EXTRACT["extract_answer(solution_str)"]
    EQUAL["math_equal(pred_answer, ground_truth)"]
    PATH0["Path 0: String equality"]
    PATH1["Path 1: Numerical comparison"]
    PATH2["Path 2: Unordered tuple comparison"]
    PATH3["Path 3: Symbolic comparison"]
    PM["Special: \\pm handling"]
    RESULT["Return 1.0 or 0.0"]
    
    START --> EXTRACT
    EXTRACT --> EQUAL
    EQUAL --> PM
    EQUAL --> PATH0
    EQUAL --> PATH1
    EQUAL --> PATH2
    EQUAL --> PATH3
    PM --> RESULT
    PATH0 --> RESULT
    PATH1 --> RESULT
    PATH2 --> RESULT
    PATH3 --> RESULT
```

#### math_equal

The core comparison function implementing multiple verification strategies:

**Path 0: Direct String Equality**
```python
if strip_string(prediction) == strip_string(reference):
    return True
```

**Path 1: Numerical Comparison**
```python
if is_digit(prediction) and is_digit(reference):
    if isclose(parse_digits(prediction), parse_digits(reference), rel_tol=1e-4):
        return True
```

**Path 2: Unordered Tuple/Vector Comparison**

Handles cases where order doesn't matter:
- `(1, 2)` equals `(2, 1)`
- `[3, 4, 5]` equals `[5, 3, 4]`

Implementation splits on commas/semicolons and sorts before comparison.

**Path 3: Symbolic Comparison**

Uses `latex2sympy2` (if available) or `sympy` to check symbolic equality:
```python
if simplify(parse(prediction) - parse(reference)) == 0:
    return True
```

**Special Case: Plus-Minus (±) Handling**

Recognizes that `5 \pm 2` is equivalent to `(7, 3)` or `(3, 7)`:

```python
# If reference is "5 \pm 2" and prediction is "7, 3"
# Extract A=5, B=2, compute {A+B, A-B} = {7, 3}
# Compare sets for order-agnostic match
```

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:216-281]()

#### parse_digits and is_digit

Helper functions for numerical validation:

**parse_digits:**
- Strips string, removes commas
- Attempts float conversion
- Returns `None` if parsing fails

**is_digit:**
- Returns `True` if `parse_digits()` succeeds, `False` otherwise

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:176-188]()

#### symbolic_equal

Symbolic equality checker with fallback:

**Primary Method (with latex2sympy2):**
```python
if simplify(latex2sympy(a) - latex2sympy(b)) == 0:
    return True
```

**Fallback (without latex2sympy2):**
```python
return simplify(a) == simplify(b)
```

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:191-213]()

#### compute_score (Qwen)

Top-level scoring function for Qwen2.5-Math evaluation:

```python
def compute_score(solution_str: str, ground_truth: Any) -> float
```

**Behavior:**
- Extracts answer using multi-strategy extraction
- Compares with ground truth using `math_equal()`
- Returns `1.0` if correct, `0.0` if incorrect
- Catches and logs exceptions, returning `0.0` on error

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:31-51]()

---

## Evaluation System Comparison

### DAPO vs Qwen2.5-Math

```mermaid
graph TD
    subgraph "DAPO Math Evaluation"
        D_INPUT["Solution String"]
        D_LIMIT["Limit to last 300 chars"]
        D_MODE{"strict_box_verify?"}
        D_STRICT["Extract \\boxed{} from last 100 chars"]
        D_MINERVA["Extract via Answer: regex + normalize"]
        D_COMPARE["String equality (exact)"]
        D_SCORE["1.0 correct / -1.0 incorrect"]
    end
    
    subgraph "Qwen2.5-Math Evaluation"
        Q_INPUT["Solution String"]
        Q_EXTRACT["Multi-strategy extraction"]
        Q_NORM["strip_string() normalization"]
        Q_PATHS["Try 4 comparison paths + \\pm special case"]
        Q_SCORE["1.0 correct / 0.0 incorrect"]
    end
    
    D_INPUT --> D_LIMIT
    D_LIMIT --> D_MODE
    D_MODE -->|"True"| D_STRICT
    D_MODE -->|"False"| D_MINERVA
    D_STRICT --> D_COMPARE
    D_MINERVA --> D_COMPARE
    D_COMPARE --> D_SCORE
    
    Q_INPUT --> Q_EXTRACT
    Q_EXTRACT --> Q_NORM
    Q_NORM --> Q_PATHS
    Q_PATHS --> Q_SCORE
```

**Comparison Table:**

| Aspect | DAPO Math | Qwen2.5-Math |
|--------|-----------|--------------|
| **Extraction Strategy** | Single strategy (boxed or regex) | Multi-strategy with fallbacks |
| **Normalization** | Heavy normalization (removes units, LaTeX) | Enhanced normalization + LaTeX fixes |
| **Comparison Method** | Exact string equality after normalization | Multiple paths: string, numerical, symbolic, tuple |
| **Correct Score** | `1.0` | `1.0` |
| **Incorrect Score** | `-1.0` | `0.0` |
| **Special Cases** | None | Plus-minus (±), unordered tuples |
| **Symbolic Math** | No | Yes (via sympy/latex2sympy2) |
| **Error Handling** | Minimal | Exception catching with logging |
| **Primary Use Case** | Strict boxed answer verification | Robust multi-format evaluation |

Sources: [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:1-265](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:1-294]()

---

## Integration with Environment System

The utility functions integrate with the environment system through the reward computation pipeline:

```mermaid
sequenceDiagram
    participant Env as "InformalMath Environment"
    participant Step as "step() method"
    participant Extract as "extract_answer()"
    participant Eval as "compute_score()"
    participant Compare as "math_equal() / verify()"
    participant Reward as "Reward Signal"
    
    Env->>Step: "Agent completes episode"
    Step->>Extract: "solution_str"
    Extract-->>Step: "predicted_answer"
    Step->>Eval: "predicted_answer, ground_truth"
    Eval->>Compare: "Multi-strategy comparison"
    Compare-->>Eval: "True/False"
    Eval-->>Step: "1.0 or 0.0"
    Step->>Reward: "Terminal reward"
    Reward-->>Env: "RL training signal"
```

**Usage in Environment Managers:**

Both `InformalMathTrainingEnvironmentManager` and `InformalMathEvolvingEnvironmentManager` rely on these utility functions:

1. **During Episode:** Solution strings are generated by the agent
2. **At Terminal State:** `compute_score()` is called with the solution and ground truth
3. **Reward Assignment:** The score becomes the reward signal for RL training
4. **Success Evaluation:** The `success_evaluator()` method uses the reward to determine episode success

Sources: [alphaapollo/core/environments/base.py:116-145](), [alphaapollo/core/environments/informal_math_evolving/utils/dapo_math.py:239-265](), [alphaapollo/core/environments/informal_math_evolving/utils/qwen_math.py:31-51]()