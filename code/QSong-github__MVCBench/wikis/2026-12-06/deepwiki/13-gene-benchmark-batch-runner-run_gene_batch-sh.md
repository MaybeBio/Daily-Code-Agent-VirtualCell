# Gene Benchmark Batch Runner (run_gene_batch.sh)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [scripts/run_gene_batch.sh](scripts/run_gene_batch.sh)

</details>



The `scripts/run_gene_batch.sh` script is the primary automation tool for executing the transcriptomic prediction benchmarks described in the MVCBench framework. It orchestrates large-scale sweeps across diverse datasets, molecular representations, and gene encoders by iteratively invoking `train_gene.py`.

## Purpose and Scope
The script implements the "Biological Focus" evaluation logic of the benchmark, which is divided into two distinct experimental tasks:
1.  **Task 1 (Molecular Focus):** Evaluates how different drug molecular representations impact prediction performance while keeping the gene encoder fixed to the raw expression baseline (`Default`).
2.  **Task 2 (Biological Focus):** Evaluates various foundation models for gene expression (gene encoders) by keeping the molecular representation fixed to a standard baseline (`ECFP4`).

Sources: [scripts/run_gene_batch.sh:4-6](), [scripts/run_gene_batch.sh:47-50](), [scripts/run_gene_batch.sh:81-84]()

## Execution Environment and Parameters

The script defines several environment variables and local parameters to control the training execution:

| Parameter | Value/Default | Description |
| :--- | :--- | :--- |
| `GPU_ID` | `0` | Specifies the physical GPU index for `CUDA_VISIBLE_DEVICES`. |
| `EPOCHS` | `2` (Test) / `500` (Train) | Number of training iterations per model/dataset combination. |
| `BATCH_SIZE` | `1024` | Batch size for the `DataLoader` in `train_gene.py`. |
| `PROJECT_ROOT` | `".."` | Path to the repository root containing `train_gene.py`. |
| `LOG_DIR` | `../results/logs_gene` | Directory where standard output and errors are redirected. |

Sources: [scripts/run_gene_batch.sh:9-14]()

## System Workflow: Shell to Python Execution

The following diagram illustrates how the batch script orchestrates the flow from configuration arrays to the training entry point.

### Batch Runner Orchestration Logic
```mermaid
graph TD
    subgraph "Shell Script: run_gene_batch.sh"
        START["Start Script"] --> ARRAYS["Define ALL_DATASETS, MOLECULE_FEATURES, GENE_ENCODERS"]
        ARRAYS --> TASK1_LOOP["Task 1: Loop ALL_DATASETS x MOLECULE_FEATURES"]
        TASK1_LOOP --> T1_CALL["Call train_gene.py (fixed_gene='Default')"]
        T1_CALL --> TASK2_LOOP["Task 2: Loop ALL_DATASETS x GENE_ENCODERS"]
        TASK2_LOOP --> T2_SKIP{"gene_enc == 'Default'?"}
        T2_SKIP -- "Yes" --> NEXT_G["Skip (Avoid Redundancy)"]
        T2_SKIP -- "No" --> T2_CALL["Call train_gene.py (fixed_mol='ECFP4')"]
        T2_CALL --> END["Benchmark Complete"]
    end

    subgraph "Python Entry Point: train_gene.py"
        T1_CALL -.-> EXEC["main() execution"]
        T2_CALL -.-> EXEC
        EXEC --> PARSE["argparse: --dataset_name, --molecule_feature, --gene_encoder_type"]
        PARSE --> TRAIN["Start Training Pipeline"]
    end
```
Sources: [scripts/run_gene_batch.sh:53-78](), [scripts/run_gene_batch.sh:87-118]()

## Dataset and Feature Arrays

The script targets a comprehensive set of transcriptomic datasets and feature extraction methods:

### Dataset Arrays
*   **BASIC_DATASETS:** Includes core benchmarks: `LINCS`, `CIGS`, `BBBC047`, and `BBBC036`. [scripts/run_gene_batch.sh:18]()
*   **TAHOE_PLATES:** Covers the 14-plate Tahoe-100M dataset (`Tahoe_P1` through `Tahoe_P14`). [scripts/run_gene_batch.sh:19]()
*   **ALL_DATASETS:** The union of the two arrays above, ensuring all transcriptomic profiles are evaluated. [scripts/run_gene_batch.sh:22]()

### Feature Arrays
*   **MOLECULE_FEATURES:** A list of 12 molecular representation methods (e.g., `ECFP4`, `KPGT`, `UniMolV2`). Note: In the provided script, only `ECFP4` is active, with others commented out for modularity. [scripts/run_gene_batch.sh:26-31]()
*   **GENE_ENCODERS:** A list of 12 gene foundation models, categorized into Encoder-only (e.g., `Geneformer`), Encoder-Decoder (e.g., `scGPT`, `STATE`), and Decoder-only (e.g., `tGPT`). [scripts/run_gene_batch.sh:34-39]()

## Task Implementation Details

### Task 1: Molecule Feature Sweep
This task evaluates the predictive power of chemical descriptors. It iterates through `ALL_DATASETS` and `MOLECULE_FEATURES` while forcing `--gene_encoder_type "Default"`. The results are logged to files named `Task1_${dataset}_Mol-${mol}.log`.
Sources: [scripts/run_gene_batch.sh:53-70]()

### Task 2: Gene Encoder Sweep
This task evaluates biological embeddings. It iterates through `ALL_DATASETS` and `GENE_ENCODERS` while forcing `--molecule_feature "ECFP4"`. 
*   **Redundancy Check:** The script includes a conditional check `if [ "$gene_enc" == "Default" ]; then continue; fi` to avoid re-running the `ECFP4` + `Default` combination already completed in Task 1.
*   **Logging:** Results are logged to `Task2_${dataset}_Gene-${gene_enc}.log`.
Sources: [scripts/run_gene_batch.sh:87-110]()

## Error Handling and Logging

The script uses a standard Unix exit code check (`$?`) to determine the success of each `train_gene.py` execution. 

### Data Flow and Logging Diagram
```mermaid
graph LR
    subgraph "Process Management"
        SCRIPT["run_gene_batch.sh"]
        CMD["python train_gene.py"]
        EXIT_CODE{"$? -eq 0?"}
    end

    subgraph "Filesystem Output"
        LOG_DIR["results/logs_gene/"]
        STDOUT_ERR[".log file"]
        SAVE_DIR["results/ (Model Checkpoints/CSVs)"]
    end

    SCRIPT -->|"--save_dir_root"| CMD
    CMD -->|"> log_file 2>&1"| STDOUT_ERR
    CMD -.->|Writes| SAVE_DIR
    STDOUT_ERR -.->|Stored in| LOG_DIR
    CMD --> EXIT_CODE
    EXIT_CODE -- "Success" --> SUCCESS_MSG["echo SUCCESS"]
    EXIT_CODE -- "Failure" --> FAIL_MSG["echo FAILED"]
```
Sources: [scripts/run_gene_batch.sh:70-76](), [scripts/run_gene_batch.sh:110-116]()

The use of `2>&1` ensures that both standard output (training metrics, progress bars) and standard error (tracebacks, environment warnings) are captured in the log file for post-hoc debugging. All experiments utilize `smiles_split` to ensure the model generalizes to unseen chemical structures. [scripts/run_gene_batch.sh:68](), [scripts/run_gene_batch.sh:108]()

---