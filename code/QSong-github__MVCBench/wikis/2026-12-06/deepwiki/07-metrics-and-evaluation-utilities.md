# Metrics and Evaluation Utilities

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/metrics.py](src/metrics.py)
- [src/utils.py](src/utils.py)

</details>



This page documents the evaluation framework of MVCBench, primarily implemented in `src/metrics.py` and `src/utils.py`. The framework is designed to evaluate virtual cell profile predictions across transcriptomic and morphological modalities using both absolute (Raw) and relative (Systema) statistical measures.

## Overview of Evaluation Logic

The evaluation process in MVCBench operates on a per-sample basis to capture the biological fidelity of individual drug-induced perturbations. The pipeline transitions from raw predicted values to biologically meaningful "Systema" metrics by accounting for the baseline state (centroid) of the cell population.

### Data Flow for Metrics Computation

The diagram below illustrates how raw model outputs are processed through the metrics utilities to produce the final evaluation report.

**Metrics Calculation Pipeline**
```mermaid
graph TD
    subgraph "Model Output Space"
        Y_PRED["y_pred (Predicted Profile)"]
        Y_TRUE["y_true (Ground Truth Profile)"]
    end

    subgraph "Reference Space"
        CENTROID["Centroid (Baseline/Control)"]
    end

    subgraph "src/metrics.py"
        COMP_ALL["compute_all_metrics()"]
        GET_PCC["get_pcc()"]
        GET_RMSE["get_rmse()"]
    end

    Y_PRED --> COMP_ALL
    Y_TRUE --> COMP_ALL
    CENTROID -.->|"Optional"| COMP_ALL

    COMP_ALL -->|"Direct Comparison"| GET_PCC
    COMP_ALL -->|"Direct Comparison"| GET_RMSE
    
    COMP_ALL -->|"Delta Calculation"| DELTA["Delta = Y - Centroid"]
    DELTA -->|"Systema Comparison"| GET_PCC_SYS["get_pcc()"]
    DELTA -->|"Systema Comparison"| GET_RMSE_SYS["get_rmse()"]

    GET_PCC --> RAW_PCC["Raw PCC"]
    GET_RMSE --> RAW_RMSE["Raw RMSE"]
    GET_PCC_SYS --> SYS_PCC["Systema PCC"]
    GET_RMSE_SYS --> SYS_RMSE["Systema RMSE"]
```
**Sources:** [src/metrics.py:31-63](), [src/utils.py:39-110]()

---

## Core Metric Functions

### Pearson Correlation Coefficient (PCC)
MVCBench implements two versions of PCC calculation. The optimized version in `src/metrics.py` uses vectorized operations to center data and compute the dot product of norms, avoiding slow loops over samples.

*   **Implementation:** `get_pcc(y_true, y_pred)` [src/metrics.py:6-24]()
*   **Logic:**
    1.  Centers `y_true` and `y_pred` by subtracting the mean of each row (sample) [src/metrics.py:13-14]().
    2.  Computes the numerator as the dot product of centered vectors [src/metrics.py:17]().
    3.  Computes the denominator as the product of vector norms [src/metrics.py:20]().
    4.  Adds a small epsilon ($1e-8$) to prevent division by zero [src/metrics.py:23]().

A per-sample loop implementation is also available in `src/utils.py` as `calculate_pcc_per_sample` [src/utils.py:39-77]().

### Root Mean Squared Error (RMSE)
RMSE measures the absolute deviation between predicted and true feature values (e.g., gene expression levels or morphological feature magnitudes).

*   **Implementation:** `get_rmse(y_true, y_pred)` [src/metrics.py:26-29]()
*   **Logic:** Calculates the mean squared error per row, takes the square root, and then averages across all samples [src/metrics.py:28-29]().

A corresponding per-sample utility exists in `src/utils.py` as `calculate_rmse_per_sample` [src/utils.py:79-110]().

---

## Systema Metrics (Centroid-Relative)

A key contribution of MVCBench is the "Systema" metric suite. While raw PCC/RMSE measures the similarity of the final state, Systema metrics evaluate the model's ability to predict the **direction and magnitude of the change** induced by a drug.

### Computation Logic
If a `centroid` (typically the mean profile of non-treated control cells) is provided to `compute_all_metrics`, the utility calculates the delta vectors:
$$\Delta_{true} = y_{true} - centroid$$
$$\Delta_{pred} = y_{pred} - centroid$$

The PCC and RMSE are then calculated between $\Delta_{true}$ and $\Delta_{pred}$ [src/metrics.py:57-61]().

| Metric | Code Key | Description |
| :--- | :--- | :--- |
| **Raw PCC** | `{prefix}pcc` | Correlation of absolute feature values. |
| **Raw RMSE** | `{prefix}rmse` | Absolute error of feature values. |
| **Systema PCC** | `{prefix}systema_pcc` | Correlation of the perturbation effect (direction). |
| **Systema RMSE** | `{prefix}systema_rmse` | Error in the predicted magnitude of change. |

**Sources:** [src/metrics.py:31-63]()

---

## Utility Functions for Data Handling

The `src/utils.py` file contains several helper functions for managing the data structures used during evaluation and persistence.

### HDF5 Serialization
Evaluation results and predicted profiles are often saved using HDF5 for efficiency.
*   **`load_from_HDF(fname)`**: Loads HDF5 datasets into a Python dictionary. It automatically handles byte-string conversion for metadata like SMILES or compound IDs [src/utils.py:24-32]().
*   **`save_to_HDF(fname, data)`**: Saves a dictionary of numpy arrays to HDF5. It converts Python strings to `np.bytes_` to ensure compatibility with the HDF5 format [src/utils.py:114-121]().

### Dictionary Manipulation
These functions are used to slice and combine datasets during the evaluation of different folds or batches.
*   **`selectFromDict(d, keys)`**: Extracts a subset of keys from a dictionary [src/utils.py:122-130]().
*   **`subsetDict(d, ind)`**: Subsets every numpy array within a dictionary based on a list of indices [src/utils.py:132-141]().
*   **`concatDictElemetwise(a, b)`**: Concatenates arrays from two dictionaries sharing the same keys along the sample axis (axis 0) [src/utils.py:143-150]().

### Reproducibility
*   **`setup_seed(seed)`**: Centralizes seed setting for `numpy`, `random`, `torch`, and `cudnn` to ensure deterministic evaluation results [src/utils.py:14-22]().

---

## Association of Code Entities to Metrics Space

This diagram maps the high-level evaluation concepts to the specific functions and variables found in the codebase.

**Code Entity Mapping**
```mermaid
graph LR
    subgraph "Metric Concepts"
        PCC["Pearson Correlation"]
        RMSE["Mean Squared Error"]
        SYS["Systema (Delta)"]
    end

    subgraph "src/metrics.py"
        F_PCC["get_pcc()"]
        F_RMSE["get_rmse()"]
        F_ALL["compute_all_metrics()"]
    end

    subgraph "src/utils.py"
        F_S_PCC["calculate_pcc_per_sample()"]
        F_S_RMSE["calculate_rmse_per_sample()"]
    end

    PCC --- F_PCC
    PCC --- F_S_PCC
    RMSE --- F_RMSE
    RMSE --- F_S_RMSE
    SYS --- F_ALL
    
    F_ALL -.->|"calls"| F_PCC
    F_ALL -.->|"calls"| F_RMSE
```

**Sources:** [src/metrics.py:6-63](), [src/utils.py:39-110]()

---