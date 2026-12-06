# Image Benchmark Batch Runner (run_image_batch.sh)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [scripts/run_image_batch.sh](scripts/run_image_batch.sh)

</details>



The `scripts/run_image_batch.sh` script serves as the automated orchestration layer for the morphological prediction task in MVCBench. It systematically evaluates the performance of various molecular representations in predicting drug-induced cellular morphology changes across multiple biological datasets.

## Purpose and Scope

The primary goal of this script is to automate the execution of `train_image.py` across a grid of experimental conditions. Specifically, it manages:
*   **Dataset Sweeps**: Iterating through morphological datasets including BBBC047, BBBC036, and cpg0016.
*   **Feature Sweeps**: Testing different molecular encoders (e.g., ECFP4) while keeping the image encoder fixed.
*   **Logging and Monitoring**: Capturing standard output and error streams for each run into structured log files and providing real-time exit-code validation.

## Script Architecture and Data Flow

The script follows a nested loop structure that maps experimental configurations to CLI arguments for the training pipeline.

### Logical Flow Diagram
The following diagram illustrates how the shell script variables are mapped to the Python execution environment and the resulting file system outputs.

**Batch Runner Data Flow**
```mermaid
graph TD
    subgraph "Script Environment [scripts/run_image_batch.sh]"
        IMAGE_DATASETS["IMAGE_DATASETS Array"]
        MOLECULE_FEATURES["MOLECULE_FEATURES Array"]
        IMAGE_ENCODER["IMAGE_ENCODER ('Default')"]
        LOG_DIR["LOG_DIR ('results/logs_image')"]
    end

    subgraph "Execution Loop"
        DatasetLoop["For each dataset in IMAGE_DATASETS"]
        MolLoop["For each mol in MOLECULE_FEATURES"]
    end

    subgraph "Python Process [train_image.py]"
        Args["CLI Arguments: --dataset_name, --molecule_feature, --image_encoder_type"]
    end

    IMAGE_DATASETS --> DatasetLoop
    MOLECULE_FEATURES --> MolLoop
    DatasetLoop --> MolLoop
    IMAGE_ENCODER --> Args
    MolLoop --> Args
    
    Args --> LogFile["log_file (${dataset}_Mol-${mol}.log)"]
    LogFile --> ExitCode{"Exit Code == 0?"}
    ExitCode -- "Yes" --> Success["Print SUCCESS"]
    ExitCode -- "No" --> Failure["Print FAILED"]
```
**Sources:** [scripts/run_image_batch.sh:9-62]()

### Component Mapping
This diagram bridges the shell script variables to the specific code entities they influence within the `MVCBench` architecture.

**System Names to Code Entities**
```mermaid
graph LR
    subgraph "Shell Script Entities"
        S1["IMAGE_DATASETS"]
        S2["MOLECULE_FEATURES"]
        S3["IMAGE_ENCODER"]
    end

    subgraph "Code Logic (src/)"
        C1["DATASET_FILES (configs.py)"]
        C2["EMBEDDING_FILES (configs.py)"]
        C3["VCModel image_encoder (models.py)"]
    end

    S1 -- "Matches keys in" --> C1
    S2 -- "Matches keys in" --> C2
    S3 -- "Passed to" --> C3
```
**Sources:** [scripts/run_image_batch.sh:19-30](), [src/configs.py:1-50](), [src/models.py:112-140]()

## Implementation Details

### 1. Configuration Constants
The script initializes several environment-specific variables at the start of execution:
*   **GPU Management**: `GPU_ID=0` is used to set `CUDA_VISIBLE_DEVICES`, ensuring the workload is pinned to a specific hardware accelerator [scripts/run_image_batch.sh:10-45]().
*   **Hyperparameters**: `EPOCHS=2` and `BATCH_SIZE=1024` are set as defaults. The low epoch count reflects that morphological prediction tasks using pre-extracted CellProfiler features typically converge faster than gene expression tasks [scripts/run_image_batch.sh:11-12]().
*   **Directory Setup**: It creates a dedicated log directory at `../results/logs_image` to prevent file clutter [scripts/run_image_batch.sh:14-15]().

### 2. Experimental Sweep Arrays
The script defines the scope of the benchmark through two main arrays:
*   **`IMAGE_DATASETS`**: Contains `"BBBC047"`, `"BBBC036"`, and `"cpg0016"`. These correspond to the keys in the `DATASET_FILES` registry [scripts/run_image_batch.sh:19]().
*   **`MOLECULE_FEATURES`**: A list of molecular representations to evaluate. While the provided version focuses on `"ECFP4"`, it includes commented-out references to 11 other encoders (e.g., KPGT, UniMolV2) used in full benchmark sweeps [scripts/run_image_batch.sh:22-27]().

### 3. Fixed Image Encoder
Unlike the molecular features, the `IMAGE_ENCODER` is fixed to `"Default"` [scripts/run_image_batch.sh:30](). In the context of `train_image.py` and `src/models.py`, this signifies the use of standard **CellProfiler** features as the target representation, rather than a learned neural image encoder.

### 4. Execution and Error Handling
For every combination of dataset and molecular feature, the script performs the following:
1.  **Log Naming**: Generates a unique log filename using the pattern `${dataset}_Mol-${mol}.log` [scripts/run_image_batch.sh:40]().
2.  **Process Invocation**: Runs `train_image.py` with the `--split_data_type "smiles_split"` argument, ensuring that the model is evaluated on its ability to generalize to unseen chemical structures [scripts/run_image_batch.sh:45-53]().
3.  **Exit-Code Checking**: After the Python process terminates, the script checks the special variable `$?`. If it equals `0`, it reports success; otherwise, it alerts the user to a failure and points to the specific log file for debugging [scripts/run_image_batch.sh:55-59]().

## Summary Table of Script Variables

| Variable | Value/Example | Role |
| :--- | :--- | :--- |
| `IMAGE_DATASETS` | `(BBBC047 BBBC036 cpg0016)` | List of morphological datasets to process |
| `MOLECULE_FEATURES`| `(ECFP4 ...)` | List of drug embeddings to evaluate |
| `IMAGE_ENCODER` | `Default` | Specifies CellProfiler feature target |
| `split_data_type` | `smiles_split` | Ensures evaluation on unseen drugs |
| `log_file` | `BBBC047_Mol-ECFP4.log` | Destination for stdout/stderr |

**Sources:** [scripts/run_image_batch.sh:1-66]()

---