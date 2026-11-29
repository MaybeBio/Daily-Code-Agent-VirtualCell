

Biomni-Eval1 is the evaluation benchmark that ships inside the Biomni repository for measuring how well an agent (or a plain LLM) solves real biological reasoning problems. Rather than a monolithic test runner, it is a compact, data-driven system: a Hugging Face-hosted parquet dataset of 433 instances across 10 task types, a unified `BiomniEval1` scorer class in `biomni/eval/`, and a legacy task harness in `biomni/task/` that predates the unified loader. This page documents both layers, their scoring semantics, and how to run evaluations against them. Together with [Biomni-R0 Reasoning Model](23-biomni-r0-reasoning-model) — which was trained using agent interaction data — it forms the "Evaluation and Models" pillar of the platform.

![Biomni Logo](https://github.com/snap-stanford/Biomni/blob/main/figs/biomni_logo.png?raw=true)

## What Biomni-Eval1 Measures

The benchmark spans ten biological reasoning tasks selected to stress different capabilities: retrieving causal genes from GWAS signals, prioritizing variants, diagnosing rare diseases, identifying genes from perturbation screens, detecting patient causal genes, selecting CRISPR delivery methods, and answering lab-protocol questions. The README summarizes the composition as **433 instances spanning 10 biological reasoning tasks**, grouped into GWAS causal gene identification (3 variants), Lab bench Q&A (2 variants), patient gene detection, screen gene retrieval, GWAS variant prioritization, rare disease diagnosis, and CRISPR delivery method selection. Every instance is stored centrally in a single parquet file at `hf://datasets/biomni/Eval1/biomni_eval1_dataset.parquet`, so the benchmark can be consumed without any local data-lake download.

Each row in the dataset follows a fixed schema: a global `instance_id`, a task-scoped `task_instance_id`, `task_name`, a `split` label (`train` or `val`), the natural-language `prompt`, and the `answer` ground truth. The `train`/`val` split exists so few-shot examples can be drawn from training instances while validation instances are scored — a convention made explicit by `get_task_stats()`, which reports counts per split. Because answers live in the same table as prompts, the evaluator is fully self-contained: scoring is pure string/JSON comparison against the stored ground truth, with no external grader model involved.

Sources: [README.md](README.md#L311-L332), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L23-L39), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L178-L185), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L208-L212)

## Benchmark Architecture

Eval1 has two architectural layers that serve different workflows. The **unified loader layer** (`biomni/eval/biomni_eval1.py`) is the modern entry point: one class, one dataset, one `evaluate()` call, with scoring logic dispatched by task name. The **task-harness layer** (`biomni/task/`) is the earlier, object-oriented design: each task is a class that loads its own parquet file from a local `./data` directory, formats prompts, and computes sklearn metrics over arrays of responses. The agent side plugs in via lightweight clients — `qa_llm` for raw-LLM baselines and `A1` for full agentic runs — as covered in [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow).

```mermaid
flowchart TB
    subgraph Data["Data Layer"]
        HF["Hugging Face dataset<br/>biomni/Eval1<br/>(433 instances, 10 tasks)"]
        Local["Local parquet files<br/>./data/hle, ./data/DbQA, ./data/SeqQA"]
    end

    subgraph Unified["Unified Scorer: biomni/eval"]
        EVAL["BiomniEval1"]
        REWARD["_compute_reward() dispatch<br/>8 task-family scorers"]
    end

    subgraph Harness["Task Harness: biomni/task"]
        BASE["base_task<br/>(abstract interface)"]
        HLE["humanity_last_exam"]
        LB["lab_bench"]
    end

    subgraph Agents["Agents Under Test"]
        A1["A1 agent"]
        QA["qa_llm baseline"]
    end

    HF --> EVAL
    EVAL --> REWARD
    Local --> HLE
    Local --> LB
    BASE --> HLE
    BASE --> LB
    HLE --> QA
    LB --> QA
    A1 --> REWARD
    QA --> REWARD
    REWARD --> SCORE["Reward ∈ {0.0, 1.0}"]
```

The critical detail in this diagram is that `BiomniEval1` and the task classes are **decoupled**: `BiomniEval1` never imports from `biomni/task/`. The unified loader reads answers directly from the merged HF dataset, while the task classes each own their data loading and metric computation. If you are building a scoring harness (see [Building Custom Benchmarks](26-building-custom-benchmarks)), the unified layer is the pattern to follow; the task classes remain useful for reproducing the original per-dataset experiments with sklearn-style aggregate metrics.

Sources: [biomni_eval1.py](biomni/eval/biomni_eval1.py#L1-L39), [base_task.py](biomni/task/base_task.py#L1-L19), [hle.py](biomni/task/hle.py#L14-L34), [lab_bench.py](biomni/task/lab_bench.py#L14-L20), [qa_llm.py](biomni/agent/qa_llm.py#L6-L30)

## Task Catalog and Scoring Rules

All scoring in `BiomniEval1._compute_reward()` is binary — the reward is exactly `1.0` or `0.0` — but the *matching rule* varies by task family. The dispatch is prefix-based for the GWAS and lab-bench families (`task_name.startswith(...)`), which is how three GWAS causal-gene variants and two lab-bench variants collapse into two scorer branches. The table below is the complete dispatch map:

| Task family | Dispatch match | Answer format | Scoring rule |
|---|---|---|---|
| `crispr_delivery` | exact | letter `a`–`f` | exact match after `strip().lower()` |
| `gwas_causal_gene_*` (3 variants) | prefix | gene symbol | exact match after `strip().upper()` |
| `gwas_variant_prioritization` | exact | variant ID | exact match after `strip()` (case-sensitive) |
| `hle` | exact | letter `A`–`Z` | exact match after `strip().upper()` |
| `lab_bench_*` (2 variants) | prefix | letter `A`–`Z` | exact match after `strip().upper()` |
| `rare_disease_diagnosis` | exact | JSON object | parsed, then `OMIM_ID` field equality |
| `screen_gene_retrieval` | exact | gene symbol | exact match after `strip().upper()` |
| `patient_gene_detection` | exact | JSON object | `causal_gene` list intersects ground-truth gene set |

Two tasks demand structured parsing rather than string equality. For `rare_disease_diagnosis`, both the user answer and ground truth are parsed as JSON (falling back to Python's `ast.literal_eval` when `json.loads` fails on Python-style quoted strings), and only the `OMIM_ID` field is compared — so formatting differences elsewhere in the JSON are tolerated. For `patient_gene_detection`, the user's `causal_gene` value is coerced to a list, the ground-truth comma-separated string is split into a gene set, and a score of `1.0` is awarded on **any** intersection — a deliberately forgiving rule for multi-gene predictions.

> [!TIP]
> Unknown task names raise `ValueError` inside `_compute_reward`, but `evaluate()` wraps any scoring exception in a `RuntimeError` that preserves the original traceback — use the exception message to distinguish "typo in task name" from "malformed answer JSON" when debugging sweeps.

Sources: [biomni_eval1.py](biomni/eval/biomni_eval1.py#L41-L69), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L71-L158), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L94-L117), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L123-L155)

## The BiomniEval1 API

The class is exported directly from the package root of the eval module, so `from biomni.eval import BiomniEval1` is the only import you need. Construction is deliberately parameterless — the Hugging Face path is hard-coded, and the parquet load happens once in `__init__`, building a `(task_name, task_instance_id)` → row-index map for O(1) lookup on every subsequent call. The quick start from the README is two lines:

```python
from biomni.eval import BiomniEval1

evaluator = BiomniEval1()
score = evaluator.evaluate('gwas_causal_gene_opentargets', 0, 'BRCA1')
```

Note that the lookup key is the **task-scoped** `task_instance_id`, not the global `instance_id` — passing the wrong one raises `ValueError: Instance not found`. The full public surface:

| Method | Signature | Purpose |
|---|---|---|
| `evaluate` | `(task_name, task_instance_id, user_answer) → float` | Score one answer, returns 0.0–1.0 |
| `get_instance` | `(task_name, task_instance_id) → dict` | Full record: prompt, answer, split, both IDs |
| `get_instances_by_task` | `(task_name, split=None) → DataFrame` | Filter instances, optionally by `train`/`val` |
| `batch_evaluate` | `[(task_name, id, answer), ...] → [float]` | Score many; soft-fails to 0.0 on error |
| `list_tasks` | `() → list` | Sorted unique task names |
| `get_task_stats` | `(task_name=None) → dict` | Instance counts, optionally per split |

The `get_instance()` method returns the global and task-scoped IDs side by side, which matters when correlating your agent's logs with dataset rows across the whole benchmark. This API pair — `get_instance` for inputs, `evaluate` for outputs — is the complete contract an evaluation loop needs; nothing in the class requires an agent, so you can score any baseline, from a retrieval-free LLM to a full A1 run.

Sources: [biomni_eval1.py](biomni/eval/biomni_eval1.py#L23-L39), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L41-L69), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L160-L189), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L191-L240), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L242-L258), [__init__.py](biomni/eval/__init__.py#L1-L3), [README.md](README.md#L326-L332)

## Batch Evaluation and Dataset Inspection

For benchmark sweeps, `batch_evaluate()` accepts a list of `(task_name, task_instance_id, user_answer)` tuples and returns a parallel list of scores. Its error semantics differ meaningfully from `evaluate()`: instead of propagating exceptions, it prints the error and appends `0.0`, ensuring one malformed answer in a 433-instance run never aborts the sweep. This is the right default for leaderboard-style scoring, but it means a systematic bug (e.g., wrong answer format for every JSON task) silently degrades to zeros rather than failing loudly.

> [!TIP]
> Because `batch_evaluate()` soft-fails to 0.0, always smoke-test one instance per task with `evaluate()` first — it raises with full traceback context — before launching a batch run where per-instance errors are swallowed.

Inspection utilities round out the class: `get_instances_by_task('hle', split='val')` returns a `DataFrame` copy suitable for building your own prompt queues, and `get_task_stats()` without arguments returns a nested dict of per-task train/val counts. The module also ships a `main()` demo (run via `python biomni/eval/biomni_eval1.py`) that prints all task names, overall and per-task statistics, then evaluates one `gwas_variant_prioritization` instance with both its ground truth (expecting `1.0`) and a wrong answer (expecting `0.0`), followed by a two-entry batch example. Running it is the fastest way to verify your dataset connectivity and understand the expected score ranges.

Sources: [biomni_eval1.py](biomni/eval/biomni_eval1.py#L221-L240), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L242-L258), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L191-L219), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L267-L320)

## The Legacy Task Harness (`biomni/task/`)

Before the unified loader, benchmarks were expressed as task classes implementing a five-method contract defined in `base_task`. This harness still ships and is the reference implementation for the HLE and Lab-Bench subsets in their original form — including the option-shuffling and refrain-option mechanics that the parquet-based loader abstracts away. The contract:

| Method | Role in the harness |
|---|---|
| `get_example(index=None)` | Return `{"prompt", "answer"}` for one instance (random if index omitted) |
| `get_iterator()` | Yield `get_example(i)` over all instances |
| `evaluate(response)` | Compute aggregate metrics over an array of answers |
| `output_class()` | Return a Pydantic model constraining the agent's output |
| `get_prompt_from_input(input)` | Convenience wrapper returning `get_example(input)["prompt"]` |

The `humanity_last_exam` class samples from a local file `./data/hle/test_sampled_biology_medicine.parquet`, validates the requested category against eight academic domains (Biology/Medicine, Chemistry, Physics, etc.) and the answer type (`multipleChoice` or `exactMatch`), then filters rows to the intersection — so instantiating with `category="Biology/Medicine"` yields only biology/medicine multiple-choice questions. Question text is split on the literal marker `"Answer Choices:"`, and options are recovered by scanning for letter prefixes `A.` through `Z.`, with the ground-truth letter stored as `letter_answer`.

The `lab_bench` class covers two sub-datasets — `DbQA` and `SeqQA` — loaded from their own parquet files. Its construction is the most instructive part of the harness: with `np.random.seed(42)` fixed, each question's options are built from `distractors + [ideal] + ["Insufficient information to answer the question."]` and then shuffled, so the abstention option appears at a random letter position per instance. The ground-truth letter (`letter_answer`) and the refrain letter (`letter_refrain`) are both derived by locating their option strings in the shuffled array. Its prompt template is strict about format, demanding a single letter wrapped in `[ANSWER]`/`[/ANSWER]` tags "because we use automatic parsing."

```mermaid
classDiagram
    class base_task {
        +get_example()
        +get_iterator()
        +evaluate()
        +output_class()
        +get_prompt_from_input(input)
    }
    class humanity_last_exam {
        -dataset: category
        -query: questions
        -answer: letters
        +__init__(path, category, answer_type)
        +get_example(index)
        +evaluate(response)
        +output_class() MultipleChoiceOutput
    }
    class lab_bench {
        -dataset: DbQA/SeqQA
        -options: shuffled letters
        -answer: letter_answer
        -refrain_label: letter_refrain
        +__init__(path, dataset)
        +get_example(index)
        +evaluate(response)
        +output_class() MultipleChoiceOutput
    }
    class qa_llm {
        -prompt_modifier
        -log
        +go(input)
        +result_formatting(output_class, task_intention)
    }
    base_task <|-- humanity_last_exam
    base_task <|-- lab_bench
    qa_llm ..> humanity_last_exam : output_class / prompts
    qa_llm ..> lab_bench : output_class / prompts
```

The baseline agent for this harness is `qa_llm` in `biomni/agent/` — a deliberately minimal client that prepends an optional prompt modifier (the `lab_bench_reproduce=True` flag adds "Think step by step") and invokes the LLM in one shot. Its `result_formatting()` method closes the loop with the task classes: it takes the task's `output_class()` Pydantic model and an `evaluateGPT`-style system prompt, then uses LangChain structured output to extract the final answer letter from the full conversation log. This is the pattern for evaluating *any* answer-bearing agent — the task supplies the schema, the checker extracts, the scorer compares.

Sources: [base_task.py](biomni/task/base_task.py#L1-L19), [hle.py](biomni/task/hle.py#L14-L113), [hle.py](biomni/task/hle.py#L136-L146), [lab_bench.py](biomni/task/lab_bench.py#L14-L63), [qa_llm.py](biomni/agent/qa_llm.py#L6-L51), [DETAILS.md](DETAILS.md#L182-L189)

## Aggregate Metrics: Beyond Raw Accuracy

Both task classes share the same four-metric `evaluate()` implementation, which operates on arrays of predicted letters against ground-truth letters via `sklearn.metrics.accuracy_score`. The notable addition over plain accuracy is **abstention-aware scoring**: because every question includes an "Insufficient information" option, the harness separately tracks how often the model abstains (`refrain_ratio`) versus answers (`coverage`), and computes `precision` as accuracy restricted to non-refrain responses. This separates "knows the answer" from "knows when it doesn't know" — a distinction that raw accuracy would conflate.

| Metric | Formula | Interpretation |
|---|---|---|
| `accuracy` | `accuracy_score(ground_truth, response)` | Overall correctness, abstentions counted as wrong |
| `coverage` | `mean(response != refrain_label)` | Fraction of questions answered (not abstained) |
| `refrain_ratio` | `mean(response == refrain_label)` | Fraction of questions abstained |
| `precision` | accuracy on non-refrain subset | Correctness among answered questions |

One implementation caveat deserves attention when using this harness directly: `lab_bench.py` initializes `self.refrain_label` explicitly from the shuffled options, but `hle.py` references `self.refrain_label` inside `evaluate()` without ever assigning it in `__init__` — invoking `hle.evaluate()` as-shipped will raise `AttributeError` unless you set the attribute yourself. If you need abstention metrics on HLE, derive the refrain letter from the options first, mirroring lines 50–55 of `lab_bench.py`. The unified `BiomniEval1` loader is unaffected, since its `hle` scorer is pure string comparison.

Sources: [hle.py](biomni/task/hle.py#L119-L134), [lab_bench.py](biomni/task/lab_bench.py#L46-L60), [lab_bench.py](biomni/task/lab_bench.py#L88-L103), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L86-L88)

## Running an End-to-End Evaluation

A complete evaluation cycle against the unified loader follows a fixed sequence. Whether your system under test is `qa_llm`, a full A1 agent configured per [LLM Provider Abstraction](21-llm-provider-abstraction), or an external pipeline, the loop is identical:

```mermaid
flowchart LR
    S1["Instantiate BiomniEval1<br/>(loads HF parquet)"] --> S2["Select instances<br/>get_instances_by_task / split"]
    S2 --> S3["Run system under test<br/>on each prompt"]
    S3 --> S4["Extract final answer<br/>letter / gene / JSON"]
    S4 --> S5["evaluate() or<br/>batch_evaluate()"]
    S5 --> S6["Aggregate rewards<br/>mean per task & overall"]
```

The only non-trivial step is extraction: the scorer compares normalized strings, so your pipeline must emit answers in the expected shape — a bare letter for multiple-choice tasks, an uppercase gene symbol for gene tasks, and JSON containing `OMIM_ID` or `causal_gene` keys for the structured tasks. Whitespace and case are forgiving; structural shape is not. For agentic runs where the final output is embedded in prose, follow the `qa_llm.result_formatting()` pattern of LLM-driven extraction into a Pydantic schema before scoring.

Sources: [biomni_eval1.py](biomni/eval/biomni_eval1.py#L41-L69), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L221-L240), [qa_llm.py](biomni/agent/qa_llm.py#L32-L51), [lab_bench.py](biomni/task/lab_bench.py#L22-L34)

## Where Eval1 Fits and Next Steps

Biomni-Eval1 anchors the evaluation story of the platform: it defines the task distribution on which agent capabilities — tool retrieval, code execution, multi-step reasoning — are ultimately judged, and it provides the scoring substrate for models like Biomni-R0 that are trained on agent interaction data. For continued reading, the natural progression through this catalog is [Biomni-R0 Reasoning Model](23-biomni-r0-reasoning-model), which explains the reasoning model evaluated against benchmarks of this kind, and [Building Custom Benchmarks](26-building-custom-benchmarks), which extends the patterns documented here into your own task suites. To understand what the agent under test is actually doing between prompt and answer, see [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow), [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection), and [Prompt Design and Self-Critique](12-prompt-design-and-self-critique).
