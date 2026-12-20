# User Profiles and Environment Settings

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [noxfile.py](noxfile.py)

</details>



The User Profiles system in Heimdall provides a robust abstraction layer that decouples machine-specific configurations from experiment logic. By utilizing the `user/` configuration directory within the Hydra hierarchy, Heimdall allows multiple researchers to share the same codebase and experiment definitions while maintaining unique paths for datasets, distinct Weights & Biases (WANDB) project settings, and specific hardware acceleration parameters.

## Purpose and Architecture

In a typical Heimdall workflow, experiment configurations define *what* is being trained (e.g., model architecture, task list, hyperparameters), while user profiles define *where* and *how* the training occurs. This separation ensures that experiment files remain portable across different computing environments, from local workstations to high-performance computing (HPC) clusters.

### Data Flow and Configuration Injection

When `train.py` is executed, the `user` variable is used as a primary override. The configuration in `config/user/{user}.yaml` is merged into the global Hydra config object. This object then populates critical environment variables and directory paths used by the `CellRepresentation` for data loading and the `HeimdallTrainer` for logging.

### Configuration Decoupling Diagram
This diagram illustrates how the `user` profile acts as the bridge between the generic `experiment` logic and the physical environment.

"Natural Language Space" to "Code Entity Space" Mapping:
*   **User Profile**: Represented by files in `config/user/*.yaml`.
*   **Experiment Logic**: Represented by files in `config/experiments/*.yaml`.
*   **CLI Entry**: The `train.py` script.

```mermaid
graph TD
    subgraph "Hydra Configuration Hierarchy"
        EXP["config/experiments/exp_name.yaml"]
        USER["config/user/user_name.yaml"]
    end

    CLI["python train.py +experiments=exp_name user=user_name"]

    subgraph "Code Entities"
        TRAIN_PY["train.py"]
        CELL_REP["CellRepresentation"]
        TRAINER["HeimdallTrainer"]
    end

    CLI --> TRAIN_PY
    EXP --> TRAIN_PY
    USER --> TRAIN_PY

    TRAIN_PY -- "data_dir, cache_dir" --> CELL_REP
    TRAIN_PY -- "wandb_project, accelerator" --> TRAINER
    
    style USER stroke-width:4px
```

**Sources:**
*   Implementation of user override in CLI: [noxfile.py:92-98]()
*   Experiment configuration structure: [noxfile.py:43-45]()

---

## Key Configuration Parameters

A user profile typically contains the following categories of settings:

| Category | Key Parameters | Description |
| :--- | :--- | :--- |
| **Paths** | `data_dir`, `cache_dir` | Absolute paths to the root directory of `.h5ad` files and the preprocessed data cache. |
| **Logging** | `wandb_project`, `wandb_entity` | Destination for experiment tracking logs. |
| **Hardware** | `accelerator`, `devices` | Specifies `gpu`, `cpu`, or `tpu` and the number of units to use. |
| **Performance** | `num_workers`, `pin_memory` | DataLoader settings specific to the machine's CPU/RAM capacity. |

---

## Implementation in Testing and CI

The user profile system is deeply integrated into the development workflow via `nox`. The `test_experiments` session in `noxfile.py` demonstrates how different profiles are invoked to validate experiments across environments.

### The `test_experiments` Session

The `test_experiments` function allows developers to specify a user profile using the `user=` positional argument. If no user is specified, it defaults to `lane-shared-dev` [noxfile.py:68-72]().

The session iterates through available experiment YAML files and executes them using the specified user profile:
1.  **Discovery**: It scans `config/experiments/` for all available experiment names [noxfile.py:43-45]().
2.  **Filtering**: It distinguishes between `small_experiments` (e.g., `cta_pancreas`) and `large_experiments` (e.g., `cta_amb`) to allow for `quick_run` or `full_run` modes [noxfile.py:47-66]().
3.  **Execution**: It runs `python train.py` with the `+experiments={exp}` and `user={user}` overrides [noxfile.py:92-98]().

### CI/CD User Profile Mapping
This diagram shows how the `nox` session maps the environment to the code execution.

```mermaid
flowchart LR
    subgraph "Nox Session: test_experiments"
        START["session.run"]
        USER_VAR["user variable (default: lane-shared-dev)"]
        EXP_LIST["experiments list"]
    end

    subgraph "Execution"
        CMD["python train.py"]
        ARG1["+experiments={exp}"]
        ARG2["user={user}"]
    end

    USER_VAR --> CMD
    EXP_LIST --> CMD
    CMD --> ARG1
    CMD --> ARG2
```

**Sources:**
*   Nox session definition: [noxfile.py:41-100]()
*   Default user assignment: [noxfile.py:68-72]()
*   Experiment execution command: [noxfile.py:92-98]()

---

## Creating a New User Profile

To add a new environment (e.g., a new local machine or a specific HPC node), follow these steps:

1.  **Create File**: Create a new YAML file in `Heimdall/config/user/your_name.yaml`.
2.  **Define Paths**: Set `data_dir` to where your AnnData files are stored and `cache_dir` to a high-speed SSD location for preprocessed caches.
3.  **Configure WANDB**: Set your `wandb_project` name to avoid cluttering shared workspaces.
4.  **Test Profile**: Run a small experiment using the new profile via the CLI:
    ```bash
    python train.py +experiments=cta_pancreas user=your_name
    ```
    Or via `nox`:
    ```bash
    nox -e test_experiments -- quick_run user=your_name
    ```

**Sources:**
*   Directory structure logic: [noxfile.py:43-45]()
*   CLI invocation pattern: [noxfile.py:94-96]()

---