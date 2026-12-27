# scBioAgent

**An LLM-powered scientific agent for single-cell RNA-seq analysis,
scientific verification, and automated evaluation.**

![Python](https://img.shields.io/badge/Python-3.11-blue)
![Framework](https://img.shields.io/badge/Framework-Scanpy-green)
![Agent](https://img.shields.io/badge/Agent-Function%20Calling-orange)
![Verifier](https://img.shields.io/badge/Verifier%20Tests-30%2F30-success)

## Overview

scBioAgent is a scientific agent framework that integrates large
language models with executable single-cell bioinformatics tools.

It enables natural language-driven analysis through multi-step
tool invocation, state management, scientific verification,
error recovery, and trajectory-based evaluation.

The project explores how scientific agents can execute and
validate computational workflows using domain-specific tools.

## Key Features

- **Agent Harness** — Multi-step LLM reasoning and tool execution.
- **Tool Calling** — Structured interfaces for six scientific tools.
- **State Management** — Workflow dependency checking and stage tracking.
- **Scientific Verification** — Independent consistency checks.
- **Error Recovery** — Execution feedback and dynamic replanning.
- **Trajectory Collection** — Structured JSONL execution records.
- **Automated Evaluation** — Task-based benchmarks and rule-based rewards.
- **Robustness Testing** — Synthetic fixtures and fault injection.

## Architecture

```mermaid
flowchart TD
    A[User Instruction] --> B[LLM Agent]
    B --> C[Tool Registry]
    C --> D[Agent State]
    D --> E[Scientific Tools]
    E --> F[Scientific Verifier]
    F -->|Error or Warning| B
    F -->|Valid Observation| B
    B --> G[Final Answer]
    D --> H[Execution Trajectories]
    H --> I[Benchmark Evaluator]
    G --> I
    I --> J[Reward and Metrics]
```

## Scientific Tools

| Tool | Function |
|------|----------|
| `inspect_data` | Dataset inspection |
| `quality_control` | Cell and gene filtering |
| `preprocess` | Normalization, HVG selection and PCA |
| `cluster_cells` | Leiden clustering and UMAP |
| `find_markers` | Marker gene identification |
| `annotate_cells` | Evidence-based candidate cell annotation |

## Scientific Verifier

The verifier checks tool outputs against explicit constraints
and dataset-derived evidence.

Validation includes the following checks.

- Dataset dimensions and metadata consistency
- Quality control threshold compliance
- PCA dimensionality and numerical validity
- Cluster counts and cluster size consistency
- Marker gene and adjusted p-value validity
- Cell annotation evidence consistency
- Small-cluster warnings
- T/NK annotation ambiguity warnings

## Example of Autonomous Error Recovery

During an experiment, the agent attempted clustering before
completing the required preprocessing steps.

| Step | Action | Status |
|------|--------|--------|
| 1 | cluster_cells | Error |
| 2 | quality_control | Success |
| 3 | preprocess | Success |
| 4 | cluster_cells | Success |
| 5 | Final response | Completed |

The agent used execution feedback to correct its workflow
and successfully clustered 2,638 cells into seven groups.

## Benchmark

The initial benchmark consists of eight single-cell analysis
tasks based on the PBMC3k dataset.

### Experimental Setup

| Property | Value |
|----------|-------|
| Dataset | PBMC3k |
| Input cells | 2,700 |
| Input genes | 32,738 |
| Benchmark tasks | 8 |
| Experimental configurations | 3 |
| Total task runs | 24 |

Three agent configurations were evaluated.

- **LLM Only** — Language model without dataset access.
- **Tool Calling** — LLM with executable scientific tools.
- **Tool + Verifier** — Tool calling with scientific verification.

### Task Performance

| Configuration | Accuracy | Grounded Success | Mean Reward |
|---------------|---------:|-----------------:|------------:|
| LLM Only | 0% | N/A | N/A |
| Tool Calling | 100% | 100% | 1.00 |
| Tool + Verifier | 100% | 100% | 1.00 |

### Execution Efficiency

| Configuration | Avg. Time (s) | Avg. Calls | Avg. Tokens |
|---------------|--------------:|-----------:|------------:|
| LLM Only | 23.49 | 0.00 | 563 |
| Tool Calling | 41.22 | 3.13 | 6,223 |
| Tool + Verifier | 32.56 | 3.00 | 5,245 |

Each configuration was evaluated once per task.

The LLM-only configuration had no direct access to the local
dataset. Both tool-enabled configurations achieved full
accuracy on this initial benchmark.

Additional tasks and repeated trials are required to establish
the incremental benefits of scientific verification.

[Benchmark results](https://github.com/QuietgraceH/scBioAgent/blob/HEAD/results/benchmark/summary_v2.csv)

## Reward Function

The rule-based reward combines answer correctness and
grounded execution.

$$
R = 0.7A + 0.3G
$$

- A represents answer correctness.
- G represents grounded execution success.

The reward function supports automated trajectory evaluation
and future reinforcement learning experiments.

## Verifier Robustness Testing

Thirty independent test cases were constructed using
synthetic fixtures and fault injection.

| Category | Tests | Passed |
|----------|------:|-------:|
| Data consistency | 4 | 4 |
| QC consistency | 5 | 5 |
| PCA integrity | 5 | 5 |
| Cluster consistency | 5 | 5 |
| Marker validation | 4 | 4 |
| Annotation evidence | 4 | 4 |
| Warning boundaries | 3 | 3 |
| **Total** | **30** | **30** |

All 30 predefined test cases passed.

These tests evaluate verifier behavior under controlled
conditions. Biological annotation accuracy and cross-dataset
generalization require separate evaluation.

[Verifier test summary](https://github.com/QuietgraceH/scBioAgent/blob/HEAD/results/robustness/category_summary_v2.csv)

## Error Analysis

Five false-negative evaluations were identified during
benchmark development.

The original evaluator failed to parse valid JSON answers
when additional reasoning tags were present.

The answer extraction logic was revised, and stored
trajectories were re-evaluated without additional LLM calls.

| Configuration | Original Accuracy | Corrected Accuracy |
|---------------|------------------:|-------------------:|
| LLM Only | 0% | 0% |
| Tool Calling | 50% | 100% |
| Tool + Verifier | 87.5% | 100% |

The changes reflect corrections to the evaluator.
The underlying model responses remained unchanged.

## Example Results

### UMAP Visualization

![UMAP](https://github.com/QuietgraceH/scBioAgent/raw/HEAD/results/figures/umap.png)

### Marker Gene Expression

![MarkerDotplot](https://github.com/QuietgraceH/scBioAgent/raw/HEAD/results/figures/marker_dotplot.png)

## Installation

Clone the repository and enter the project directory.

Create a Python environment.

```bash
conda create -n scbioagent python=3.11
conda activate scbioagent

python -m pip install -r requirements.txt
```

## Configuration

Create a local environment file.

```bash
cp .env.example .env
```

Configure the following environment variables.

```dotenv
LLM_API_KEY=your_api_key_here
LLM_BASE_URL=https://your-api-endpoint/v1
LLM_MODEL=your_model_name
```

The model endpoint must support OpenAI-compatible chat
completions and function calling.

Keep API credentials private.

## Quick Start

Prepare a local H5AD dataset containing raw expression counts.

The public PBMC3k example dataset can be obtained using Scanpy.

```bash
mkdir -p data

python -c "import scanpy as sc; sc.datasets.pbmc3k().write_h5ad('data/pbmc3k_raw.h5ad')"
```

### Inspect a Dataset

```bash
python main.py \
    --data data/pbmc3k_raw.h5ad \
    --question "How many cells and genes are in this dataset?"
```

### Run a Multi-Step Analysis

```bash
python main.py \
    --data data/pbmc3k_raw.h5ad \
    --question "Perform quality control, preprocessing and clustering."
```

### Disable Scientific Verification

```bash
python main.py \
    --data data/pbmc3k_raw.h5ad \
    --question "Perform clustering." \
    --no-verifier
```

### View Available Arguments

```bash
python main.py --help
```

Execution trajectories are saved in the local
`trajectories/` directory by default.

## Project Structure

```text
scBioAgent/
├── agent/
│   ├── harness.py
│   ├── registry.py
│   ├── state.py
│   └── verifier.py
├── tools/
│   └── singlecell.py
├── benchmark/
│   ├── evaluator.py
│   └── tasks.jsonl
├── notebooks/
├── results/
├── main.py
├── requirements.txt
└── README.md
```

## Technology Stack

- Python
- Scanpy
- AnnData
- NumPy
- Pandas
- SciPy
- OpenAI Python SDK
- Pydantic
- Jupyter Notebook

## Limitations

- Evaluation currently focuses on a single public dataset.
- The initial benchmark contains eight tasks.
- Each configuration was evaluated once per task.
- Cell-type annotations are provisional.
- Scientific verification covers predefined constraints.

## Future Work

- Larger-scale scientific benchmarks
- Cross-dataset generalization
- Multi-model evaluation
- Agent-level robustness experiments
- Automated failure recovery evaluation
- Reinforcement learning with scientific rewards
