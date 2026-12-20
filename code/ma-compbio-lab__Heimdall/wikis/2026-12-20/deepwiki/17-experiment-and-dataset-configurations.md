# Experiment and Dataset Configurations

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.pre-commit-config.yaml](.pre-commit-config.yaml)
- [.yamllint.yml](.yamllint.yml)

</details>



This page describes the hierarchical configuration system for experiments and datasets in Heimdall. The system leverages **Hydra** to compose complex training runs from modular YAML files, allowing researchers to mix and match datasets, tasks, model architectures, and tokenization strategies.

## Experiment Composition Overview

An experiment in Heimdall is a top-level YAML configuration that acts as a "glue" layer. It defines the high-level parameters and imports specific sub-configs for the dataset, model, and trainer. This structure ensures that a single dataset definition can be reused across multiple model architectures or task variants.

### The Composition Flow

When `train.py` is executed, Hydra resolves the experiment file, which typically follows this structure:

1.  **Defaults List**: Imports specific configs for `dataset`, `model`, `trainer`, `fg`, `fe`, `fc`, `optimizer`, and `scheduler`.
2.  **Overrides**: Modifies specific parameters of the imported configs (e.g., changing the learning rate or batch size for a specific run).
3.  **Task Specification**: Defines which biological tasks (e.g., cell type annotation, spatial neighbor prediction) are active for the run.

### Natural Language to Code Entity Space: Experiment Resolution

The following diagram illustrates how a human-readable experiment name (e.g., `pancreas_cta`) maps to the code entities and configuration files.

| Natural Language Concept | Code Entity / Path |
| :--- | :--- |
| **Experiment Name** | `config/experiments/{name}.yaml` |
| **Dataset Definition** | `config/dataset/{dataset_name}.yaml` |
| **Task Definition** | `config/tasks/{task_name}.yaml` |
| **Configuration Object** | `HeimdallConfig` (Hydra-instantiated) |

**Experiment Configuration Data Flow**

```mermaid
graph TD
    subgraph "Natural Language Space"
        A["'Run Pancreas CTA'"]
    end

    subgraph "Code Entity Space"
        B["train.py"]
        C["config/experiments/pancreas_cta.yaml"]
        D["config/dataset/pancreas.yaml"]
        E["config/tasks/cta.yaml"]
        F["HeimdallConfig Object"]
    end

    A -->|CLI: experiment=pancreas_cta| B
    B -->|Hydra Resolves| C
    C -->|Defaults List| D
    C -->|Defaults List| E
    D & E -->|Merged| F
```

**Sources:**
- `config/experiments/` (Directory structure)
- `config/dataset/` (Directory structure)

---

## Dataset Configurations

Dataset configurations define the physical location of data, preprocessing parameters, and how the data should be partitioned. These are located in `config/dataset/`.

### Key Parameters in Dataset Configs
A typical dataset YAML contains:
- `data_path`: Path to the `.h5ad` or `.zarr` file.
- `gene_column`: The column in `var` containing Ensembl IDs or Gene Symbols.
- `partition_key`: The column in `obs` used for train/val/test splitting.
- `hvg`: Number of highly variable genes to select or a path to a gene list.

### Supported Benchmark Datasets

Heimdall includes configurations for several key biological benchmarks:

| Dataset | Config Name | Description | Key Tasks |
| :--- | :--- | :--- | :--- |
| **Pancreas** | `pancreas` | Multi-dataset pancreas integration. | CTA, Batch Correction |
| **Zheng68k** | `zheng68k` | Peripheral blood mononuclear cells. | CTA, MLM Pretraining |
| **scTab** | `sc_tab_...` | Large-scale Tabula Sapiens splits. | Foundation Model Eval |
| **Spatial Cancer** | `spatial_cancer` | 10x Visium cancer datasets. | Spatial CTA, Neighbor Prop |
| **MERFISH CCC** | `merfish_ccc` | MERFISH data for Cell-Cell Interaction. | CCI, Neighbor Density |
| **scDRS** | `scdrs` | Single-cell Disease Risk Score data. | Regression, Risk Prediction |
| **Perturbation** | `perturbation` | Reverse perturbation prediction. | Perturb-seq analysis |

**Sources:**
- `config/dataset/` (Directory contents)

---

## Experiment Implementation and Data Flow

The experiment configuration determines how the `HeimdallTrainer` interacts with the `CellRepresentation` and `Tasklist`.

### Configuration Logic Diagram

This diagram shows how the `HeimdallConfig` (instantiated from YAML) drives the creation of the core Python objects.

```mermaid
graph TD
    subgraph "Config Entities (YAML)"
        Exp["experiments/*.yaml"]
        DS["dataset/*.yaml"]
        Task["tasks/*.yaml"]
    end

    subgraph "Python Classes (Code)"
        HC["HeimdallConfig"]
        CR["CellRepresentation"]
        TL["Tasklist"]
        HT["HeimdallTrainer"]
    end

    Exp -->|composes| HC
    DS -->|composes| HC
    Task -->|composes| HC

    HC -->|instantiates| CR
    HC -->|instantiates| TL
    HC -->|configures| HT
    
    CR -->|provides data| HT
    TL -->|defines loss/heads| HT
```

**Sources:**
- `config/experiments/` (Directory structure)
- `config/tasks/` (Directory structure)

---

## Adding a New Experiment

To add a new experiment to the Heimdall framework, follow these steps:

1.  **Define the Dataset**: Create `config/dataset/my_dataset.yaml`. Ensure it points to a valid `.h5ad` file and specifies the `gene_column`.
2.  **Define the Tasks**: If using standard tasks (like CTA), you can reuse existing configs in `config/tasks/`. If defining a new task, create `config/tasks/my_task.yaml` specifying the `label_column` and `loss_type`.
3.  **Create the Experiment File**: Create `config/experiments/my_experiment.yaml`.
    - Use the `defaults` block to link your dataset and tasks.
    - Set `model` (e.g., `transformer`) and `trainer` parameters.
4.  **Execute**: Run the experiment via the CLI:
    ```bash
    python train.py experiment=my_experiment user=my_profile
    ```

### Validation and Formatting
All YAML configurations are subject to strict formatting rules enforced by `yamllint` and `yamlfix`. The configuration system ensures that `line-length` is managed and `truthy` values are handled consistently to prevent runtime errors during Hydra resolution.

**Sources:**
- `.yamllint.yml:1-10`()
- `.pre-commit-config.yaml:1-11`()

---