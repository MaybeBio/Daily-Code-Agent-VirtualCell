

Biomni ships with two reference benchmarks (HLE and Lab-Bench) plus the BiomniEval1 evaluation suite, but the framework is deliberately designed so you can add your own domain-specific evaluations. This page covers the complete benchmark surface of the codebase: the `base_task` interface contract that every task object must implement, the calibration-aware scoring patterns used by the reference tasks, the reward-function architecture behind `BiomniEval1`, and the LLM-driven pipeline that mines new benchmark tasks automatically from biomedical literature. By the end, you will be able to construct a benchmark that plugs into the same iteration → prompting → structured-parsing → scoring loop used internally.

Sources: [base_task.py](biomni/task/base_task.py#L1-L19), [README.md](README.md#L311-L332)

## Benchmark Architecture Overview

Biomni's evaluation stack is organized in three layers. The **task layer** (`biomni/task/`) wraps a dataset behind a uniform interface that exposes examples, iteration, scoring, and an output schema. The **evaluation layer** (`biomni/eval/`) provides dataset-level scoring keyed by `(task_name, task_instance_id)` pairs with per-task reward functions. The **generation layer** (`biomni/biorxiv_scripts/` + two specialized agents) automates the discovery of new task candidates from academic papers — the same mechanism that seeded BiomniEval1's 433 instances across 10 tasks.

```mermaid
flowchart TB
    subgraph GEN["Task Generation Pipeline"]
        PAPERS["bioRxiv metadata CSV"] --> DOWNLOAD["PDF download + PyPDF2<br/>extract_biorxiv_tasks.py"]
        DOWNLOAD --> CHUNK["Chunk + LLM extraction<br/>PaperTaskExtractor"]
        CHUNK --> CONSOL["JSON consolidation<br/>{tasks, databases, software}"]
        CONSOL --> FUNCGEN["Code generation<br/>FunctionGenerator"]
    end

    subgraph TASK["Task Layer - biomni/task/"]
        BASE["base_task<br/>abstract contract"]
        HLE["humanity_last_exam"]
        LB["lab_bench"]
        BASE -.implemented by.-> HLE
        BASE -.implemented by.-> LB
    end

    subgraph MODEL["Model Under Test"]
        AGENT["A1 Agent / qa_llm"]
    end

    subgraph EVAL["Evaluation Layer"]
        REWARD["BiomniEval1<br/>reward dispatch"]
        TASKOBJ["task.evaluate()"]
    end

    FUNCGEN -->|candidate tasks| PAPERS2["Curated Parquet Dataset"]
    PAPERS2 --> BASE
    BASE -->|"get_example()"| AGENT
    AGENT -->|"response"| TASKOBJ
    AGENT -->|"answer"| REWARD
```

The two paths on the right answer different questions: `task.evaluate()` scores a model's responses *against one task object in memory* (producing aggregate metrics), while `BiomniEval1.evaluate()` scores a *single instance* against a hosted parquet dataset (producing a 0.0–1.0 reward). Choose the first for offline experiment loops, the second when you want a standalone, shareable grading server.

Sources: [base_task.py](biomni/task/base_task.py#L1-L19), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L14-L70), [env_collection.py](biomni/agent/env_collection.py#L12-L38), [README.md](README.md#L311-L332)

## The base_task Contract

Every task in `biomni/task/` inherits from `base_task`, a minimal abstract class with five methods. This is the entire interface contract — there is no registration mechanism, no metaclass magic, and no external schema file. If your class implements these five methods, it is a first-class Biomni benchmark task.

| Method | Signature | Purpose | Return Contract |
|---|---|---|---|
| `get_example` | `get_example(index=None)` | Fetch one example; random index when `None` | `dict` with keys `"prompt"` and `"answer"` |
| `get_iterator` | `get_iterator()` | Deterministic full-dataset traversal | Generator yielding `get_example(i)` dicts |
| `evaluate` | `evaluate(response)` | Score an array of responses | Dict of aggregate metrics |
| `output_class` | `output_class()` | Declare the structured output schema | Pydantic `BaseModel` subclass |
| `get_prompt_from_input` | `get_prompt_from_input(input)` | Convenience accessor (inherited, no override needed) | `self.get_example(input)["prompt"]` |

Sources: [base_task.py](biomni/task/base_task.py#L1-L19)

> [!TIP]
> The contract's power lies in its symmetry with the agent side: `output_class()` returns a Pydantic model that is fed into `llm.with_structured_output(output_class)` during grading. Your benchmark is therefore not just a data container — it actively defines the *response grammar* the model under test must produce, which eliminates bespoke answer-parsing code in every experiment script.

Sources: [base_task.py](biomni/task/base_task.py#L1-L19), [qa_llm.py](biomni/agent/qa_llm.py#L32-L51)

## Deconstructing the Reference Tasks

Before writing your own task, study how `humanity_last_exam` and `lab_bench` fulfill the contract. Both follow an identical skeleton: **validate constructor parameters → load parquet → transform to (query, answer) arrays → template prompts → score with sklearn**. Their differences illustrate the two dominant benchmark archetypes in the codebase.

| Dimension | `humanity_last_exam` | `lab_bench` |
|---|---|---|
| Data location | `./data/hle/test_sampled_biology_medicine.parquet` | `./data/{DbQA\|SeqQA}/train-00000-of-00001_test.parquet` |
| Filtering | By `category` (8 allowed values) and `answer_type` | By `dataset` selector (`DbQA`, `SeqQA`) |
| Option handling | Parsed inline from question text (`"Answer Choices:"` marker, A.–Z. split) | Synthesized: distractors + ideal + refrain option, shuffled with `np.random.seed(42)` |
| Prompt shape | `"Question: {question}"` | Full multiple-choice preamble with `[ANSWER]...[/ANSWER]` format enforcement |
| Refrain support | Inherits from response array | Explicit "Insufficient information" option with computed `letter_refrain` |
| Extra payload | None | Optional `protocol` column for ProtocolQA-style prompts |

Sources: [hle.py](biomni/task/hle.py#L14-L101), [lab_bench.py](biomni/task/lab_bench.py#L14-L63)

Three implementation conventions are worth copying verbatim. First, **fail-fast validation**: the constructor raises `ValueError` immediately when `category`, `answer_type`, or `dataset` is outside the allowed set, so misconfiguration surfaces at instantiation rather than mid-evaluation ([hle.py](biomni/task/hle.py#L16-L30), [lab_bench.py](biomni/task/lab_bench.py#L16-L17)). Second, **pinned randomness**: both modules seed `np.random` with 42 at import time and inside the option-shuffling lambda, guaranteeing that shuffles are reproducible across runs ([hle.py](biomni/task/hle.py#L6), [lab_bench.py](biomni/task/lab_bench.py#L9-L36)). Third, **vectorized answer arrays**: storing `self.query` and `self.answer` as NumPy arrays makes `evaluate()` a one-line `accuracy_score` call instead of a Python loop ([lab_bench.py](biomni/task/lab_bench.py#L57-L60)).

A minimal custom task therefore looks like this skeleton — derived directly from the lab_bench pattern:

```python
import numpy as np
import pandas as pd
from biomni.task.base_task import base_task

class my_domain_task(base_task):
    def __init__(self, path="./data", subset="default"):
        # 1. Validate parameters
        if subset not in ["default", "hard"]:
            raise ValueError("subset must be 'default' or 'hard'")
        # 2. Load and filter parquet
        df = pd.read_parquet(path + f"/my_domain/{subset}.parquet")
        # 3. Build prompts and answers as arrays
        self.query = df.question.values
        self.answer = df.ideal_answer.values
        self.refrain_label = df.refrain_letter.values  # optional
        self.prompt = "Domain question: {question}"

    def get_example(self, index=None):
        if index is None:
            index = np.random.randint(len(self.query))
        return {"prompt": self.prompt.format(question=self.query[index]),
                "answer": self.answer[index]}

    def get_iterator(self):
        for i in range(len(self.query)):
            yield self.get_example(i)

    def evaluate(self, response):
        from sklearn.metrics import accuracy_score
        ground_truth = self.answer
        response = np.array(response)
        return {"accuracy": accuracy_score(ground_truth, response)}

    def output_class(self):
        from pydantic import BaseModel, Field
        class DomainOutput(BaseModel):
            """Structured answer for grading."""
            choice: str | None = Field(description="Letter answer, e.g. 'A'")
        return DomainOutput
```

Sources: [hle.py](biomni/task/hle.py#L103-L117), [lab_bench.py](biomni/task/lab_bench.py#L65-L103)

## Calibration-Aware Scoring: The Refrain Pattern

Both reference tasks compute four metrics, not one — and the extra three exist to measure **selective accuracy** (knowing when *not* to answer). `lab_bench` injects an "Insufficient information to answer the question." option into every question and computes the letter position of that option as `letter_refrain` ([lab_bench.py](biomni/task/lab_bench.py#L37-L55)). The shared `evaluate()` then reports:

| Metric | Formula | What It Detects |
|---|---|---|
| `accuracy` | `accuracy_score(ground_truth, response)` | Raw correctness over all responses |
| `coverage` | `mean(response != refrain_label)` | Fraction of questions the model attempted |
| `refrain_ratio` | `mean(response == refrain_label)` | Abstention rate |
| `precision` | `accuracy_score` restricted to non-refrain responses | Accuracy *when the model chose to answer* |

This decomposition matters because a model can game raw accuracy by answering everything (high coverage, low precision) or look precise by abstaining constantly (low coverage). If your benchmark contains questions with genuinely unknown or underdetermined answers, replicate the refrain pattern: add the abstention option, compute its letter label, and keep all four metrics in `evaluate()`'s return dict.

Sources: [lab_bench.py](biomni/task/lab_bench.py#L37-L55), [hle.py](biomni/task/hle.py#L119-L134), [lab_bench.py](biomni/task/lab_bench.py#L88-L103)

## The Structured Output Contract

`output_class()` closes the loop between benchmark and model. The reference implementation returns a Pydantic model whose docstring and field description do double duty as the grading prompt: *"For example, if there is `<answer>A</answer>` in the prompt, the output should be 'A'"* ([hle.py](biomni/task/hle.py#L136-L146)). When a scoring harness invokes `llm.with_structured_output(task.output_class())`, the LLM is forced to emit exactly the schema you declared — no regex, no fragile string splitting.

The consuming side demonstrates the intended integration. `qa_llm` (a lightweight model-under-test used for benchmark reproduction) implements `result_formatting(output_class, task_intention)`: it wraps the full conversation log in an "evaluateGPT" system prompt, pipes it through `with_structured_output(output_class)`, and returns the parsed dict ([qa_llm.py](biomni/agent/qa_llm.py#L32-L51)). `PaperTaskExtractor` reuses the identical pattern ([env_collection.py](biomni/agent/env_collection.py#L285-L313)). Design your `output_class` so that a *single field value* maps unambiguously to one entry in your `self.answer` array — this is what makes `evaluate(response)` trivial.

> [!TIP]
> Note the escaping detail in `result_formatting`: the task intention is sanitized with `.replace('{', '{{').replace('}', '}}')` before being injected into a `ChatPromptTemplate`, because task descriptions containing literal braces (e.g., JSON examples) would otherwise break LangChain's template parser. Reproduce this escaping whenever you interpolate free-text task definitions into prompt templates.

Sources: [hle.py](biomni/task/hle.py#L136-L146), [qa_llm.py](biomni/agent/qa_llm.py#L32-L51), [env_collection.py](biomni/agent/env_collection.py#L285-L313)

## Building a BiomniEval1-Style Reward Harness

When your benchmark must be distributable and gradeable *independently of any task object* (e.g., hosted on HuggingFace and consumed by external teams), follow the `BiomniEval1` architecture. It loads a single parquet file — `hf://datasets/biomni/Eval1/biomni_eval1_dataset.parquet` — and builds an index map keyed by `(task_name, task_instance_id)` for O(1) instance lookup ([biomni_eval1.py](biomni/eval/biomni_eval1.py#L23-L39)).

**Required parquet schema:**

| Column | Type | Role |
|---|---|---|
| `instance_id` | int | Global unique row ID |
| `task_instance_id` | int | ID scoped *within* each task |
| `task_name` | str | Reward-function dispatch key |
| `split` | `train` \| `val` | Partition reported by `get_task_stats()` |
| `prompt` | str | The full question shown to the model |
| `answer` | str | Ground truth (plain value or serialized JSON) |

Sources: [biomni_eval1.py](biomni/eval/biomni_eval1.py#L23-L39), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L160-L185)

The core design decision is the `_compute_reward(task_name, user_answer, ground_truth) -> float` dispatcher: one branch per task family, each returning a reward in `[0.0, 1.0]`. The shipped branches fall into two categories:

| Reward Category | Tasks | Logic |
|---|---|---|
| Exact match, case-insensitive | `crispr_delivery`, `gwas_causal_gene_*`, `gwas_variant_prioritization`, `hle`, `lab_bench_*`, `screen_gene_retrieval` | `1.0` if normalized strings are equal, else `0.0` |
| Structured JSON comparison | `rare_disease_diagnosis` | Parse user/ground-truth JSON, compare `OMIM_ID` field |
| Structured JSON with set intersection | `patient_gene_detection` | Parse `causal_gene` list, reward `1.0` on any intersection with ground-truth gene set |

Sources: [biomni_eval1.py](biomni/eval/biomni_eval1.py#L71-L158)

Two robustness details are load-bearing and should be replicated in custom harnesses. JSON answers are parsed defensively — first with `json.loads`, falling back to `ast.literal_eval` for Python-literal-style strings — and any parse failure scores `0.0` rather than raising ([biomni_eval1.py](biomni/eval/biomni_eval1.py#L94-L117)). The public `evaluate()` wraps reward computation in a `try/except` that re-raises with the `task_name` and instance ID attached, preserving the original traceback chain for debugging ([biomni_eval1.py](biomni/eval/biomni_eval1.py#L63-L69)). For bulk experiments, `batch_evaluate` accepts a list of `(task_name, task_instance_id, user_answer)` tuples, logs per-item errors, and substitutes `0.0` instead of aborting the run ([biomni_eval1.py](biomni/eval/biomni_eval1.py#L221-L240)). Supporting APIs — `list_tasks()`, `get_task_stats()`, `get_instances_by_task()` — give you dataset-level introspection for free.

The end-to-end usage is two lines, as documented in the project README: instantiate `BiomniEval1()` and call `evaluator.evaluate('gwas_causal_gene_opentargets', 0, 'BRCA1')`. To extend the suite, add a new `elif task_name == "your_task"` branch to `_compute_reward` and a batch of rows to your parquet with matching `task_name`.

Sources: [biomni_eval1.py](biomni/eval/biomni_eval1.py#L63-L70), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L221-L240), [README.md](README.md#L311-L332)

## Automated Task Mining from Literature

Manually authoring benchmark questions does not scale. Biomni's generation pipeline mines candidate tasks from bioRxiv papers using two LLM agents and three scripts, producing both task *descriptions* and executable reference *implementations*.

```mermaid
flowchart LR
    A["bioRxiv metadata CSV<br/>filter by subject"] --> B["Download PDF by DOI<br/>rate-limited, sentence-safe<br/>truncation at 200k chars"]
    B --> C["PyPDF2 text extraction"]
    C --> D["PaperTaskExtractor.go()<br/>chunk 4000/overlap 400"]
    D --> E["Per-chunk LLM analysis<br/>12 strict selection guidelines"]
    E --> F["LLM consolidation<br/>JSON: tasks/databases/software"]
    F --> G["Per-paper checkpoint<br/>results/DOI.json"]
    G --> H["Summaries: tasks_summary.csv<br/>frequency_summary.json"]
    H --> I["generate_function.py<br/>FunctionGenerator"]
    I --> J["Executable Python scripts<br/>sanitized filenames"]
```

Sources: [extract_biorxiv_tasks.py](biomni/biorxiv_scripts/extract_biorxiv_tasks.py#L25-L82), [env_collection.py](biomni/agent/env_collection.py#L136-L164), [generate_function.py](biomni/biorxiv_scripts/generate_function.py#L44-L68)

**Stage 1 — Paper collection.** `extract_biorxiv_tasks.py` filters the metadata CSV to published papers (`published != "NA"`) in a subject area, downloads each PDF via the deterministic URL pattern `https://www.biorxiv.org/content/{doi}v1.full.pdf` with a randomized 1–3 second delay to avoid rate limiting, extracts text with PyPDF2, and truncates at 200,000 characters — but only at a sentence boundary (searching backward for the last `.`, `?`, or `!`) to avoid feeding broken text to the extractor. Processed papers are checkpointed as `results/{doi}.json` and skipped on re-run, making the pipeline resumable.

Sources: [extract_biorxiv_tasks.py](biomni/biorxiv_scripts/extract_biorxiv_tasks.py#L85-L158), [extract_biorxiv_tasks.py](biomni/biorxiv_scripts/extract_biorxiv_tasks.py#L181-L208), [extract_biorxiv_tasks.py](biomni/biorxiv_scripts/extract_biorxiv_tasks.py#L241-L247)

**Stage 2 — Task extraction.** `PaperTaskExtractor` (in `biomni/agent/env_collection.py`) splits paper text with LangChain's `RecursiveCharacterTextSplitter` (default 4000 chars, 400 overlap, separators `["\n\n", "\n", ". ", " ", ""]`), runs a chunk-analysis prompt over each piece, then a consolidation prompt over the concatenated results. The chunk prompt enforces twelve strict guidelines that define what *qualifies* as a benchmark-worthy task — only tasks that are (1) extremely common across hundreds of papers, (2) generalizable beyond the source paper, (3) implementable in Python/Linux code, and (4) concretely named, e.g., "RNA-seq Differential Expression Analysis with DESeq2" rather than "Gene Expression Analysis". The consolidation stage emits a strict JSON object with three keys — `tasks`, `databases`, `software` — each entry carrying `task_name`, `description`, `inputs`, `outputs`, `code_implementation`, `frequency`, `standard_methods`, and `example`. JSON parsing is hardened with a code-fence regex fallback and always returns the guaranteed three-key structure ([env_collection.py](biomni/agent/env_collection.py#L196-L245)).

Sources: [env_collection.py](biomni/agent/env_collection.py#L41-L134), [env_collection.py](biomni/agent/env_collection.py#L146-L164), [env_collection.py](biomni/agent/env_collection.py#L196-L245)

**Stage 3 — Reference implementation.** `generate_function.py` feeds each extracted task description to `FunctionGenerator`, whose system prompt casts the LLM as "a senior Python engineer" constrained to output only code (with `main()` and `__main__` guard, dependencies noted in comments, preference for public repositories like HuggingFace/GitHub). Filenames are derived deterministically from the task description — lowercased, non-alphanumerics stripped, first 6 words underscore-joined — and the first fenced code block is extracted via regex. For fleet-scale runs across all of bioRxiv's 25 subject areas (100 papers each, 60-second inter-subject delay), use `process_all_subjects.py`.

Sources: [function_generator.py](biomni/agent/function_generator.py#L36-L62), [function_generator.py](biomni/agent/function_generator.py#L64-L120), [process_all_subjects.py](biomni/biorxiv_scripts/process_all_subjects.py#L17-L114)

The pipeline's tunable parameters, all exposed as CLI flags in `extract_biorxiv_tasks.py`:

| Parameter | Default | Effect |
|---|---|---|
| `--subject` | required | bioRxiv category filter (lowercase match) |
| `--limit` / `--papers-per-subject` | 10 / 100 | Papers processed per run |
| `--model` | `claude-3-haiku-20240307` | Extraction LLM; use a stronger model for higher-quality task candidates |
| `--chunk-size` / `--chunk-overlap` | 4000 / 400 | Text splitter geometry (10000/400 in the fleet-scale script) |
| `--max-paper-length` | 200000 | Sentence-safe truncation ceiling |
| `--random-sample` | off | Sample papers randomly (seeded, 42) instead of taking the head |
| `--save-pdfs` | off | Persist raw PDFs alongside extraction results |

Sources: [extract_biorxiv_tasks.py](biomni/biorxiv_scripts/extract_biorxiv_tasks.py#L25-L82), [process_all_subjects.py](biomni/biorxiv_scripts/process_all_subjects.py#L46-L114)

## Recommended Workflow and Troubleshooting

For a new benchmark, follow this validated sequence: **(1)** curate a parquet dataset with `prompt`/`answer` columns; **(2)** subclass `base_task` following the lab_bench skeleton, with fail-fast validation and pinned seeds; **(3)** define an `output_class` whose single field maps 1:1 to an answer entry; **(4)** decide the scoring mode — aggregate metrics in `evaluate()` for in-process experiments, or a `BiomniEval1`-style reward branch for standalone distribution; **(5)** optionally use the literature pipeline to bootstrap candidate task descriptions, then hand-curate before freezing the dataset.

| Symptom | Likely Cause | Verified Fix |
|---|---|---|
| `ValueError` at task construction | Invalid `category`/`dataset`/`answer_type` | Match the allowed sets enumerated in the constructor's `raise` statements |
| `KeyError` / wrong letter in `evaluate` | Response array misaligned with `self.answer` | Iterate via `get_iterator()` so indices align by construction |
| Options shuffle differs between runs | Missing seed | Pin `np.random.seed(42)` before any shuffle (import-time + in-function, as both reference tasks do) |
| `ValueError: Instance not found: task=..., task_instance_id=...` | ID pair not in parquet index | `task_instance_id` is task-scoped, not the global `instance_id`; verify with `get_instances_by_task()` |
| LangChain template crash with JSON in task text | Unescaped braces | Apply `.replace('{', '{{').replace('}', '}}')` before prompt interpolation |
| Consolidation returns raw text instead of JSON | LLM ignored format directive | Code-fence fallback regex handles markdown-wrapped JSON; upstream failures return an `error` entry in `tasks` — inspect `raw_response` |

Sources: [hle.py](biomni/task/hle.py#L16-L30), [lab_bench.py](biomni/task/lab_bench.py#L9-L36), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L54-L56), [env_collection.py](biomni/agent/env_collection.py#L198-L230), [qa_llm.py](biomni/agent/qa_llm.py#L40-L42)

## Where to Go Next

Custom benchmarks pair naturally with the rest of the extension surface. If your benchmark requires new domain capabilities that existing tasks cannot express, add them via [Contributing New Tools](24-contributing-new-tools); if tasks depend on new datasets or software environments, provision them following [Adding Data and Software](25-adding-data-and-software). To understand how the model under test reasons across your prompts before you score it, read [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow) and [Prompt Design and Self-Critique](12-prompt-design-and-self-critique). For a tour of the official evaluation suite that your custom benchmark can join, see [Biomni-Eval1 Benchmark](22-biomni-eval1-benchmark), and for LLM provider settings that affect extraction quality in the mining pipeline, consult [Configuration System Reference](20-configuration-system-reference).
