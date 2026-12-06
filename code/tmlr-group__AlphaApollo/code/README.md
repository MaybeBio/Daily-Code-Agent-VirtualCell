<h1 align="center">
  <img src="https://github.com/tmlr-group/AlphaApollo/raw/HEAD/docs/assets/alphaapollo-logo.png" alt="AlphaApollo logo" width="160"><br>
  AlphaApollo
</h1>

<p align="center"><strong>Deep agentic reasoning for math, software, biology, and robotics.</strong></p>

<p align="center">
  <a href="https://alphaapollo.org/">Website</a> ·
  <a href="https://arxiv.org/abs/2510.06261">Paper</a> ·
  <a href="#results">Results</a> ·
  <a href="#install">Installation</a> ·
  <a href="https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/README.md">Documentation</a> ·
  <a href="https://github.com/tmlr-group/AlphaApollo/blob/HEAD/SAFETY.md">Safety</a> ·
  <a href="https://github.com/tmlr-group/AlphaApollo/blob/HEAD/CONTRIBUTING.md">Contributing</a>
</p>

<p align="center">English · <a href="https://github.com/tmlr-group/AlphaApollo/blob/HEAD/README_zh.md">中文</a></p>

**AlphaApollo** is an open system for **deep agentic reasoning** across domains.
It unifies foundation models, domain tools and skills, specialist models, and
verifiable closed-loop workflows into a single execution architecture across
native runtimes and external agents (such as Pi Coding Agent and Codex),
spanning scientific computation, GPU kernel optimization, virtual-cell
perturbation modeling, and robotic manipulation. Every run captures structured
trajectories, tool artifacts, and execution evidence for inspection,
reproducible benchmarking ([AlphaDiana](https://github.com/tmlr-group/AlphaDiana)),
and automated harness or model optimization ([AlphaHebe](https://github.com/tmlr-group/AlphaHebe)).

## Domains

| Domain | What the agent works with | Start here |
| --- | --- | --- |
| **Math** | Problem statements, scientific computation tools (Python, CGAL, SageMath, Regina, MATLAB), and evaluators for construction and search tasks such as Circle Packing. | [Examples](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/examples/math/README.md) · [Results](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/math/results.md) |
| **Software** | A task workspace, file and command tools, and executable repair checks. | [Examples](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/examples/software/README.md) · [Results](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/software/results.md) |
| **Biology** | Public biological evidence, gene and pathway tools, and optional STATE perturbation models. | [Examples](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/examples/bio/README.md) · [Results](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/bio/results.md) |
| **Robotics** | Multi-view observations and dual-arm control in bounded episodes, combining single-view 3D perception, reusable manipulation skills, and VLA policies. RoboDojo is the primary benchmark. | [Examples](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/examples/robotics/README.md) · [Results](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/robotics/results.md) |

## Results

Headline benchmarks across all four domains. Full per-task breakdowns,
ablations, error bars, and evaluation protocols live in each domain's results
page.

![AlphaApollo cross-domain benchmark results across Math (ALE-Bench Lite), Software (FlashInfer-Bench), Biology (PerturbHD Recall@5%), and Robotics (RoboDojo Fast-50).](https://github.com/tmlr-group/AlphaApollo/raw/HEAD/docs/assets/results-overview.png)

Full reports: [Math](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/math/results.md) · [Software](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/software/results.md) · [Biology](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/bio/results.md) · [Robotics](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/robotics/results.md).

## How it fits together

![AlphaApollo architecture and execution workflow: compose task and config, run the multi-turn Agent Runtime, Domain Layer, and Verify & Control loop on AlphaCore, and record trajectories for AlphaDiana benchmarking and AlphaHebe optimization.](https://github.com/tmlr-group/AlphaApollo/raw/HEAD/docs/assets/alphaapollo-architecture.svg)

AlphaApollo is one of four packages. Install only what your workload needs.

| Package | Role | Needed for |
| --- | --- | --- |
| **AlphaApollo** (this repository) | Workflows, native and external agent loops, verifiers, selection, domain tools, and run records. | Every run. |
| [AlphaCore](https://github.com/tmlr-group/AlphaCore) | Model adapters, sandboxed tool execution, and shared runtime contracts. Ships the `alpha-workflow` / `alpha` CLI (`alphacore-cli`) and the browser Workbench (`alphacore-gui`). | Every run. |
| [AlphaDiana](https://github.com/tmlr-group/AlphaDiana) | Benchmark datasets and graders. Private reference answers stay on the grading side. | Scored benchmark runs. |
| [AlphaHebe](https://github.com/tmlr-group/AlphaHebe) | Harness search (prompt and workflow optimization) and model training. | Improving a harness or a model. |

A run goes through four stages:

1. **Compose.** `WorkflowConfig` defines roles, agent and verifier steps, and
   routes; `RunConfig` binds them to models, tools, inputs, budgets, and output
   storage. Entry points are `alpha-workflow`, the Python
   [`execute_problem()`](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/execution.py) API, and the task service used
   by the Workbench. [Workflow reference](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/workflows/README.md)
2. **Execute.** The native runtime runs each role turn by turn and routes tool
   calls through configured tool grants. External agents such as Pi Coding Agent and Codex
   can run the loop instead. [Runtime and workflows](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/guides/reasoning/runtime-and-workflows.md)
3. **Verify and select.** Feedback can route a candidate to revision, a
   deterministic checker can certify it, and selection policies pick the final
   output. [Reasoning contract](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/reasoning/README.md)
4. **Record.** Results, trajectories, and step checkpoints are written to the
   run directory for inspection, resume, replay, and export.
   [Replay a recorded run](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/examples/basic/replay/README.md)

See [cross-repository interfaces](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/architecture/interfaces.md) and the
[implementation map](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/architecture/layout.md) for details.

## Install

AlphaApollo uses Conda with **Python 3.10+** (**3.12** shown below) and the
AlphaCore runtime. Create a Conda environment, install AlphaCore and its CLI
from GitHub, then install AlphaApollo from a checkout:

```bash
conda create -n alphaapollo python=3.12 pip -y
conda activate alphaapollo

git clone https://github.com/tmlr-group/AlphaApollo.git
cd AlphaApollo
python -m pip install --upgrade pip
python -m pip install \
  "alphacore[memory] @ git+https://github.com/tmlr-group/AlphaCore.git" \
  "alphacore-cli @ git+https://github.com/tmlr-group/AlphaCore.git#subdirectory=alphacore/interfaces/cli"
python -m pip install -e ".[cli]"
```

Live model endpoints, scored benchmarks (AlphaDiana), the browser Workbench,
harness or model improvement (AlphaHebe), and development setups need further
extras. The [installation guide](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/INSTALL.md) lists each profile, and the
[Quickstart guide](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/guides/quickstart.md) walks through your first run.

## Repository layout

```text
.
├── alphaapollo/     Python package: workflows, reasoning, tools, domains, records, configs
├── examples/        Runnable recipes: basic, math, software, bio, robotics, integrations
├── docs/            Installation, guides, architecture, and domain settings
├── tests/           Unit, contract, and integration tests
├── scripts/         Developer checks (package, wheel, workbench) and domain helpers
├── install/         Optional virtual-environment setup script
├── third_party/     Pinned upstream submodules (OpenPI, VLA evaluation harness)
├── .agents/         Development skills for coding agents
└── pyproject.toml   Package metadata, dependencies, and extras
```

## Documentation

- [Installation](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/INSTALL.md) and [Quickstart](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/guides/quickstart.md)
- [Documentation index](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/README.md) and [example catalog](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/examples/README.md)
- [Workbench](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/guides/environments/alpha-workbench.md) and
  [local model setup](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/guides/environments/mac-local-development.md)
- [Contributing](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/CONTRIBUTING.md), [development guide](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/DEVELOPMENT.md), and
  [test map](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/tests/README.md)
- [Changelog](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/CHANGELOG.md), [safety and disclaimer](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/SAFETY.md), and [security policy](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/SECURITY.md)

## Safety and disclaimer

AlphaApollo is experimental research software that can execute model-generated
code, shell commands, external agents, and domain tools. Review
[SAFETY.md](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/SAFETY.md) ([中文](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/SAFETY_zh.md)) for sandbox limitations,
domain-specific cautions (including Biology and Robotics), responsible-use
practices, and disclaimer of warranty before running untrusted workloads.
Report security vulnerabilities privately via [SECURITY.md](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/SECURITY.md).

## Citation

If you use AlphaApollo in your research, please cite:

```bibtex
@article{zhou2025alphaapollo,
  title   = {{AlphaApollo}: A System for Deep Agentic Reasoning},
  author  = {Zhou, Zhanke and Cao, Chentao and Feng, Xiao and Li, Xuan and Li, Zongze and Lu, Xiangyu and Yao, Jiangchao and Huang, Weikai and Cheng, Tian and Zhang, Jianghangfan and Jiang, Tangyu and Xu, Linrui and Zheng, Yiming and Miranda, Brando and Liu, Tongliang and Koyejo, Sanmi and Sugiyama, Masashi and Han, Bo},
  journal = {arXiv preprint arXiv:2510.06261},
  year    = {2025}
}
```

## License

AlphaApollo is released under the [Apache 2.0 license](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/LICENSE). Third-party
attributions are in [NOTICE.txt](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/NOTICE.txt).
