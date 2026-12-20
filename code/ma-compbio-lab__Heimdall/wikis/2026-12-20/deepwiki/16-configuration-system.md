# Configuration System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [.readthedocs.yaml](.readthedocs.yaml)
- [LICENSE](LICENSE)
- [requirements.txt](requirements.txt)

</details>



Heimdall utilizes a hierarchical configuration system powered by **Hydra** and **OmegaConf** [requirements.txt:3-5](). This architecture allows for modular, composable, and reusable definitions of experiments, datasets, models, and training parameters. By decoupling the experimental logic from machine-specific paths and hardware settings, Heimdall ensures that researchers can share experiment definitions while maintaining their own local environment profiles.

The system is structured into two primary levels:
1.  **Top-level Configs**: Located in the root of the configuration directory, these serve as the entry points for Hydra.
2.  **Config Groups**: Subdirectories (e.g., `model/`, `dataset/`, `tasks/`) containing modular YAML components that are composed by the top-level files.

### Configuration Hierarchy and Composition

The configuration system follows a "composition over inheritance" philosophy. A single experiment run is typically defined by an "experiment" YAML file that selects specific components from various sub-directories.

#### Composition Flow Diagram
This diagram illustrates how Hydra assembles a complete configuration object from the directory structure.

"Hydra Configuration Assembly"
```mermaid
graph TD
    subgraph "Top-Level Entry"
        ROOT["config.yaml"]
    end

    subgraph "Config Groups (Heimdall/config/)"
        EXP["experiments/*.yaml"]
        DS["dataset/*.yaml"]
        TASK["tasks/*.yaml"]
        MOD["model/*.yaml"]
        USER["user/*.yaml"]
        TOK["fc/, fe/, fg/"]
    end

    ROOT -->|defaults| EXP
    EXP -->|selects| DS
    EXP -->|selects| TASK
    EXP -->|selects| MOD
    EXP -->|selects| TOK
    ROOT -->|overrides| USER

    style ROOT stroke-width:4px
```
Sources: [requirements.txt:3-5]()

### Core Configuration Components

The system is divided into several functional groups, each responsible for a specific aspect of the Heimdall pipeline.

#### 1. Experiments and Datasets
The `experiments/` directory contains the high-level definitions for specific research questions or benchmarks. These files act as "recipes" that stitch together a dataset, one or more tasks, a model architecture, and trainer settings. The `dataset/` directory defines the data sources (e.g., `.h5ad` paths), preprocessing steps, and split strategies.

For details on how to define benchmarks and data splits, see [Experiment and Dataset Configurations](#6.1).

#### 2. Tasks, Models, and Tokenizers
Heimdall separates the "what" (Tasks) from the "how" (Models and Tokenizers).
*   **Tasks**: Define the objective (e.g., classification, regression), the target columns in the data, and the metrics to track.
*   **Models**: Define the neural network backbone, such as Transformer hyperparameters or hidden dimensions.
*   **Tokenizers (Fg, Fe, Fc)**: Define how biological data is converted into tensors. This includes gene identity (Fg), expression values (Fe), and cell-level orchestration (Fc).

For details on wiring these components together, see [Task, Model, and Tokenizer Configurations](#6.2).

#### 3. User Profiles and Environment
To ensure portability, Heimdall uses a `user/` config group. These files contain machine-specific information such as:
*   Local data paths and output directories.
*   Weights & Biases (W&B) entity and project names.
*   Hardware-specific settings (e.g., number of workers, GPU utilization).

For details on creating your own profile, see [User Profiles and Environment Settings](#6.3).

### Natural Language to Code Mapping

The following diagram bridges the conceptual configuration groups to their physical locations and primary Python entry points within the Heimdall codebase.

"Configuration to Code Mapping"
```mermaid
graph LR
    subgraph "Conceptual Layer"
        Recipe["Experiment Recipe"]
        Logic["Model Logic"]
        Env["Environment"]
    end

    subgraph "Config Files"
        Y_EXP["experiments/bench_cta.yaml"]
        Y_MOD["model/transformer.yaml"]
        Y_USR["user/default.yaml"]
    end

    subgraph "Code Entities"
        TRAIN_PY["train.py"]
        H_TRAIN["HeimdallTrainer"]
        H_MOD["HeimdallModel"]
    end

    Recipe --> Y_EXP
    Logic --> Y_MOD
    Env --> Y_USR

    Y_EXP --> TRAIN_PY
    Y_MOD --> H_MOD
    Y_USR --> H_TRAIN
```
Sources: [requirements.txt:3-5](), [LICENSE:1-21]()

### Summary Table of Config Groups

| Directory | Purpose | Key Parameters |
| :--- | :--- | :--- |
| `experiments/` | Main entry points | `dataset`, `task`, `model`, `trainer` |
| `dataset/` | Data source definitions | `path`, `preprocess`, `test_split` |
| `tasks/` | Training objectives | `label_col`, `loss`, `metrics` |
| `model/` | Architecture specs | `n_layers`, `n_heads`, `d_model` |
| `fg/`, `fe/`, `fc/` | Tokenization strategy | `gene_vocab`, `binning`, `ordering` |
| `user/` | Local environment | `data_dir`, `wandb_entity`, `batch_size` |

Sources: [requirements.txt:3-5]()

---