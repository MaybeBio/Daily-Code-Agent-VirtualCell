# Batch Benchmarking Scripts

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [scripts/run_gene_batch.sh](scripts/run_gene_batch.sh)
- [scripts/run_image_batch.sh](scripts/run_image_batch.sh)
- [scripts/run_mvc_batch.sh](scripts/run_mvc_batch.sh)

</details>



The `scripts/` directory contains shell scripts designed to automate large-scale evaluation across the three primary tasks of the MVCBench framework. These scripts orchestrate complex sweeps across various molecular representations, gene encoders, and biological datasets by wrapping the core Python training pipelines.

### Automation Overview

The batch runners manage environment variables, directory structures, and nested loops to execute a series of experiments. Each script targets a specific scientific goal: evaluating drug molecular representations, benchmarking gene expression encoders, or assessing multimodal fusion performance.

**Batch Script Orchestration Logic**

```mermaid
graph TD
    subgraph "Batch Control Space"
        B1["run_gene_batch.sh"]
        B2["run_image_batch.sh"]
        B3["run_mvc_batch.sh"]
    end

    subgraph "Python Execution Space"
        P1["train_gene.py"]
        P2["train_image.py"]
        P3["train_mvc.py"]
    end

    B1 -->|"--dataset_name --molecule_feature"| P1
    B2 -->|"--dataset_name --molecule_feature"| P2
    B3 -->|"--dataset_name --molecule_feature"| P3

    subgraph "Log & Result Space"
        L1["results/logs_gene/"]
        L2["results/logs_image/"]
        L3["results/logs_mvc/"]
    end

    P1 --> L1
    P2 --> L2
    P3 --> L3
```

**Sources:**
- [scripts/run_gene_batch.sh:8-14]()
- [scripts/run_image_batch.sh:9-15]()
- [scripts/run_mvc_batch.sh:9-17]()

---

### Gene Benchmark Batch Runner (run_gene_batch.sh)

The `run_gene_batch.sh` script automates the transcriptomic prediction tasks. It is structured into two distinct experiments as defined in the MVCBench paper:

1.  **Task 1: Molecular Representation Sweep**: Keeps the `gene_encoder_type` fixed to `Default` (raw expression) while iterating through 12 different `MOLECULE_FEATURES` (e.g., ECFP4, KPGT, UniMolV2) [scripts/run_gene_batch.sh:46-51]().
2.  **Task 2: Gene Encoder Sweep**: Keeps the `molecule_feature` fixed to `ECFP4` while iterating through various gene foundation models like `scGPT`, `Geneformer`, and `STATE` [scripts/run_gene_batch.sh:80-85]().

It iterates over a comprehensive set of datasets including `BASIC_DATASETS` (LINCS, CIGS, BBBC047, BBBC036) and the 14-plate `TAHOE_PLATES` [scripts/run_gene_batch.sh:18-22]().

For details, see [Gene Benchmark Batch Runner (run_gene_batch.sh)](#4.1).

**Sources:**
- [scripts/run_gene_batch.sh:18-39]()
- [scripts/run_gene_batch.sh:53-78]()
- [scripts/run_gene_batch.sh:87-118]()

---

### Image Benchmark Batch Runner (run_image_batch.sh)

The `run_image_batch.sh` script focuses on morphological prediction using CellProfiler features. Unlike the gene script, it primarily sweeps across molecular representations while keeping the `IMAGE_ENCODER` fixed to `Default` [scripts/run_image_batch.sh:29-30]().

It targets morphological datasets including `BBBC047`, `BBBC036`, and `cpg0016` [scripts/run_image_batch.sh:19](). The script ensures that results are isolated in the `results/logs_image` directory with a naming convention of `${dataset}_Mol-${mol}.log` [scripts/run_image_batch.sh:14-40]().

For details, see [Image Benchmark Batch Runner (run_image_batch.sh)](#4.2).

**Sources:**
- [scripts/run_image_batch.sh:19-27]()
- [scripts/run_image_batch.sh:37-62]()

---

### MVC Benchmark Batch Runner (run_mvc_batch.sh)

The `run_mvc_batch.sh` script automates the Multimodal Virtual Cell (MVC) task, which requires paired transcriptomic and morphological data. It specifically utilizes the `MVC_BBBC047` and `MVC_BBBC036` datasets [scripts/run_mvc_batch.sh:19]().

This script handles the higher complexity of the `MVCModel` by allowing configuration of the learning rate (`LR`) [scripts/run_mvc_batch.sh:13](). It executes a nested loop over the MVC datasets and molecular features, invoking `train_mvc.py` with the `smiles_split` strategy to evaluate how well the multimodal system generalizes to unseen drugs [scripts/run_mvc_batch.sh:34-61]().

For details, see [MVC Benchmark Batch Runner (run_mvc_batch.sh)](#4.3).

**Sources:**
- [scripts/run_mvc_batch.sh:13-27]()
- [scripts/run_mvc_batch.sh:34-61]()

---

### Common Execution Patterns

All three scripts share a unified execution and error-handling pattern to ensure reliability during long-running sweeps:

| Feature | Implementation Detail |
| :--- | :--- |
| **GPU Management** | Controlled via `GPU_ID` and `CUDA_VISIBLE_DEVICES` [scripts/run_gene_batch.sh:62]() |
| **Logging** | Standard output and error are redirected to `.log` files in task-specific subdirectories [scripts/run_image_batch.sh:53]() |
| **Error Handling** | Checks the exit code (`$?`) of the Python process to report `SUCCESS` or `FAILED` for each iteration [scripts/run_mvc_batch.sh:54-58]() |
| **Data Splitting** | Defaults to `smiles_split` to ensure rigorous drug-based cross-validation [scripts/run_gene_batch.sh:68]() |

**Batch Runner Data Flow**

```mermaid
graph LR
    subgraph "Input Configurations"
        D["Dataset List"]
        M["Molecule Feature List"]
        G["Gene Encoder List"]
    end

    subgraph "Execution Loop"
        L["Loop over Datasets/Features"]
        S["Check Exit Code ($?)"]
    end

    subgraph "Output Artifacts"
        LOG["Task_*.log"]
        CSV["results/*.csv"]
        PTH["results/*.pth"]
    end

    D --> L
    M --> L
    G --> L
    L --> S
    S -->|Success| LOG
    S -->|Success| CSV
    S -->|Success| PTH
```

**Sources:**
- [scripts/run_gene_batch.sh:72-76]()
- [scripts/run_image_batch.sh:55-59]()
- [scripts/run_mvc_batch.sh:54-58]()

---