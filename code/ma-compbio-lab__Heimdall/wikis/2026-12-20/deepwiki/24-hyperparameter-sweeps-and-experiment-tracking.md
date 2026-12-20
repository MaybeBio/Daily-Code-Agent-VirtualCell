# Hyperparameter Sweeps and Experiment Tracking

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [scripts/create_sweep.py](scripts/create_sweep.py)
- [scripts/deploy_sweep.sh](scripts/deploy_sweep.sh)
- [sweeps/base_sweep.yaml](sweeps/base_sweep.yaml)
- [sweeps/tmp.yaml](sweeps/tmp.yaml)

</details>



Heimdall utilizes **Weights & Biases (W&B)** for systematic hyperparameter optimization and experiment tracking. The infrastructure is designed to bridge Hydra-based configurations with W&B Sweeps, allowing for automated grid, random, or Bayesian searches across distributed GPU resources.

## Sweep Infrastructure Overview

The sweep system is built around YAML templates that define the search space and execution environment, coupled with Python and Shell scripts that automate the creation of W&B sweep entities.

### Base Templates
Heimdall provides two primary templates for defining sweeps:
*   `sweeps/base_sweep.yaml`: The standard template configured for `bf16` mixed precision training using `accelerate` [sweeps/base_sweep.yaml:1-29]().
*   `sweeps/fp_base_sweep.yaml`: A template variant for full-precision training (referenced in [scripts/create_sweep.py:23-24]()).

These templates define the default search metric as `valid_MatthewsCorrCoef` [sweeps/base_sweep.yaml:4]() and set the default execution command to use `accelerate launch` with the `train.py` program [sweeps/base_sweep.yaml:23-27]().

### Configuration Flow
The following diagram illustrates how natural language CLI arguments are transformed into a W&B Sweep entity.

**Sweep Initialization Pipeline**
```mermaid
graph TD
    User["User CLI Command"] -- "--commands 'model=transformer...'" --> CreateSweep["scripts/create_sweep.py"]
    CreateSweep -- "Reads" --> BaseYAML["sweeps/base_sweep.yaml"]
    CreateSweep -- "Appends overrides" --> TmpYAML["sweeps/tmp.yaml"]
    TmpYAML -- "wandb sweep" --> W&B["W&B Sweep Controller"]
    W&B -- "Returns Sweep ID" --> CreateSweep
    CreateSweep -- "Prints Agent Command" --> Deploy["scripts/deploy_sweep.sh"]
    Deploy -- "eval" --> Agent["wandb agent <sweep_id>"]

    subgraph "Code Entities"
        CreateSweep
        BaseYAML
        TmpYAML
        Deploy
    end
```
Sources: [scripts/create_sweep.py:7-53](), [scripts/deploy_sweep.sh:20-23](), [sweeps/base_sweep.yaml:1-29]()

## Automated Sweep Deployment

The deployment process is handled by two main scripts that coordinate the interaction between the local environment, SLURM (if applicable), and the W&B API.

### `scripts/create_sweep.py`
This script acts as a bridge between Hydra CLI arguments and the W&B YAML format.
1.  **Argument Parsing**: It accepts `--commands` (a string of Hydra overrides), `--project-name`, and `--precision` [scripts/create_sweep.py:7-13]().
2.  **YAML Generation**: It reads `base_sweep.yaml`, appends the specific Hydra overrides provided in `--commands` to the `command` list in the YAML, and writes the result to `sweeps/tmp.yaml` [scripts/create_sweep.py:16-35]().
3.  **Sweep Creation**: It executes the shell command `wandb sweep --entity Heimdall --project <name> sweeps/tmp.yaml` [scripts/create_sweep.py:39]().
4.  **Agent Retrieval**: It captures the `stderr` from the W&B CLI to extract the specific `wandb agent` command required to start the run [scripts/create_sweep.py:40-43]().

### `scripts/deploy_sweep.sh`
A SLURM-compatible wrapper script that automates the entire lifecycle:
1.  Loads necessary modules (e.g., `cuda-12.2`) and activates the `conda` environment [scripts/deploy_sweep.sh:15-18]().
2.  Calls `create_sweep.py` with all passed arguments to generate the sweep on the W&B server [scripts/deploy_sweep.sh:20]().
3.  Captures the returned agent command and immediately executes it via `eval` to begin the sweep worker on the allocated compute node [scripts/deploy_sweep.sh:22-23]().

Sources: [scripts/create_sweep.py:38-50](), [scripts/deploy_sweep.sh:1-24]()

## Search Space Configuration

The search space is defined in the `parameters` section of the sweep YAML. By default, Heimdall focuses on learning rates and batch sizes.

| Parameter | Default Values | Purpose |
| :--- | :--- | :--- |
| `optimizer.args.lr` | `[1e-2, 1e-3, 3e-4]` | Optimizes convergence speed and stability [sweeps/base_sweep.yaml:13](). |
| `tasks.args.batchsize` | `[32, 64]` | Tunes memory utilization and gradient variance [sweeps/base_sweep.yaml:15](). |

The search method can be toggled between `grid`, `random`, or `bayes` within the YAML file [sweeps/base_sweep.yaml:7]().

### Example: `tmp.yaml` Structure
When a sweep is generated, the resulting `tmp.yaml` combines the template with specific model and tokenizer overrides:

```yaml
command:
- accelerate
- launch
- --mixed_precision=bf16
- train.py
- ${args_no_hyphens}
- model=transformer_flash
- fg=identity
- fe=zero
- fc=geneformer
...
method: grid
metric:
  goal: maximize
  name: valid_MatthewsCorrCoef
parameters:
  optimizer.args.lr:
    values: [1e-2, 1e-3, 3e-4]
```
Sources: [sweeps/tmp.yaml:1-32]()

## Integration with Training Loop

The training loop in `train.py` integrates with the sweep infrastructure via the `${args_no_hyphens}` placeholder in the YAML `command` [sweeps/base_sweep.yaml:28]().

**Data Flow: Sweep to Training**
```mermaid
graph LR
    SweepController["W&B Sweep Controller"] -- "Selects Hyperparams" --> Agent["wandb agent"]
    Agent -- "Invokes" --> TrainPy["train.py"]
    TrainPy -- "Hydra Overrides" --> Config["Hydra Config System"]
    Config -- "Sets" --> LR["optimizer.args.lr"]
    Config -- "Sets" --> BS["tasks.args.batchsize"]
    TrainPy -- "Logs Metrics" --> WandBRun["W&B Run Dashboard"]

    subgraph "Execution Context"
        TrainPy
        Config
    end
```

### Experiment Tracking
While the sweep infrastructure manages hyperparameter variations, the `HeimdallTrainer` handles the actual logging of metrics (e.g., Loss, Matthews Correlation Coefficient) to the W&B dashboard. This allows for:
*   Real-time monitoring of validation metrics across different hyperparameter combinations.
*   Automatic association of Hydra configuration metadata with W&B runs.
*   Centralized storage of model performance for comparison across different Fg, Fe, and Fc tokenization strategies.

Sources: [sweeps/base_sweep.yaml:1-29](), [sweeps/tmp.yaml:1-32](), [scripts/create_sweep.py:16-35]()

---