# MVC Benchmark Batch Runner (run_mvc_batch.sh)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [scripts/run_mvc_batch.sh](scripts/run_mvc_batch.sh)

</details>



The `scripts/run_mvc_batch.sh` script is a bash utility designed to automate the benchmarking of the **Multimodal Virtual Cell (MVC)** task across multiple datasets and molecular representations. It serves as the orchestration layer for `train_mvc.py`, managing environment variables, hyperparameter distribution, and logging for systematic evaluation of multimodal fusion performance.

## Execution Logic and Data Flow

The script implements a nested loop structure that iterates through defined datasets and molecular features, ensuring that every combination is evaluated under identical training conditions.

### System Orchestration Diagram

The following diagram illustrates how the batch runner interfaces with the training script and the filesystem.

**MVC Batch Runner Flow**
```mermaid
graph TD
    subgraph "Batch Script (run_mvc_batch.sh)"
        A["START"] --> B["Initialize Configs (GPU_ID, LR, EPOCHS)"]
        B --> C["Create LOG_DIR (results/logs_mvc)"]
        C --> D{"Loop MVC_DATASETS"}
        D --> E{"Loop MOLECULE_FEATURES"}
    end

    subgraph "Execution Unit"
        E --> F["Construct log_file path"]
        F --> G["Call train_mvc.py via CUDA_VISIBLE_DEVICES"]
    end

    subgraph "External Entities"
        G --> H["train_mvc.py"]
        H --> I["results/logs_mvc/*.log"]
        H --> J["results/checkpoints/ (Model Weights)"]
        H --> K["results/csv/ (Metric Reports)"]
    end

    G --> L{"Check Exit Code ($?)"}
    L -- "0" --> M["Report SUCCESS"]
    L -- "!=0" --> N["Report FAILED"]
    N --> O["Continue Loop"]
    M --> O
    O -- "Next Pair" --> E
    O -- "Next Dataset" --> D
    D -- "Done" --> P["END"]
```
**Sources:** [scripts/run_mvc_batch.sh:1-65]()

## Implementation Details

### 1. Environment and Hyperparameters
The script sets a baseline configuration for the MVC task. Notably, the default `EPOCHS` is set to 2 for quick benchmarking, though the script comments acknowledge that MVC models generally require more cycles to converge due to their higher parameter count compared to single-modality models.

| Variable | Value | Description |
| :--- | :--- | :--- |
| `GPU_ID` | `0` | Target GPU for execution [scripts/run_mvc_batch.sh:10](). |
| `EPOCHS` | `2` | Training iterations [scripts/run_mvc_batch.sh:11](). |
| `BATCH_SIZE` | `1024` | Samples per gradient update [scripts/run_mvc_batch.sh:12](). |
| `LR` | `1e-3` | Learning rate for the Adam optimizer [scripts/run_mvc_batch.sh:13](). |
| `LOG_DIR` | `../results/logs_mvc` | Destination for stdout/stderr redirection [scripts/run_mvc_batch.sh:15](). |

**Sources:** [scripts/run_mvc_batch.sh:9-16]()

### 2. Dataset and Feature Arrays
The script targets specific datasets defined in the MVC configuration registry. These datasets contain paired Morphological (CellProfiler) and Transcriptomic (Gene Expression) data.

*   **MVC_DATASETS**: Includes `MVC_BBBC047` and `MVC_BBBC036` [scripts/run_mvc_batch.sh:19]().
*   **MOLECULE_FEATURES**: Supports a sweep of 12 representations, including `ECFP4`, `KPGT`, `UniMolV2`, etc. [scripts/run_mvc_batch.sh:22-27]().

**Sources:** [scripts/run_mvc_batch.sh:18-27]()

### 3. Execution and Logging
The script uses a nested loop to execute the training command for each permutation of dataset and molecular feature.

**Code Entity Mapping**
```mermaid
graph LR
    subgraph "Bash Variable"
        V_DS["$dataset"]
        V_MOL["$mol"]
    end

    subgraph "train_mvc.py Argument"
        A_DS["--dataset_name"]
        A_MOL["--molecule_feature"]
        A_SPL["--split_data_type"]
    end

    V_DS --> A_DS
    V_MOL --> A_MOL
    
    subgraph "Fixed Strategy"
        S_SMILES["'smiles_split'"] --> A_SPL
    end
```

The training command redirects both standard output and standard error to a log file named according to the dataset and feature: `${LOG_DIR}/${dataset}_Mol-${mol}.log` [scripts/run_mvc_batch.sh:38, 51]().

**Sources:** [scripts/run_mvc_batch.sh:34-51]()

### 4. Success and Failure Reporting
After each execution of `train_mvc.py`, the script checks the shell exit code (`$?`). This provides immediate feedback in the terminal regarding the status of the batch run without requiring the user to open individual log files unless a failure is detected.

*   **Success**: Prints `SUCCESS` and the log path [scripts/run_mvc_batch.sh:54-55]().
*   **Failure**: Prints `FAILED` and prompts the user to check the specific log file [scripts/run_mvc_batch.sh:57]().

**Sources:** [scripts/run_mvc_batch.sh:53-58]()

---