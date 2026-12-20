# Task, Model, and Tokenizer Configurations

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/models/__init__.py](Heimdall/models/__init__.py)
- [Heimdall/models/_head.py](Heimdall/models/_head.py)
- [Heimdall/models/_models.py](Heimdall/models/_models.py)
- [Heimdall/models/_reducers.py](Heimdall/models/_reducers.py)
- [tests/test_config.py](tests/test_config.py)

</details>



This page details the configuration infrastructure of Heimdall, specifically focusing on how the system parameterizes tasks, model architectures, and the three-layer tokenization pipeline ($F_g, F_e, F_c$). Heimdall uses [Hydra](https://hydra.cc/) to manage a hierarchical configuration system located in `Heimdall/config`.

## Task Configurations

Task configurations (located in `Heimdall/config/tasks/`) define how the model interprets data columns and evaluates performance. A task YAML file specifies the label column in the `AnnData` object, the loss function, the prediction head architecture, and the metrics to be tracked.

### Key Components
*   **Label Mapping**: Defines the `obs` column in the dataset to be used as the target.
*   **Head Configuration**: Specifies which prediction head class to instantiate (e.g., `LinearCellPredHead` for cell-level classification).
*   **Loss Configuration**: Defines the loss class (e.g., `CrossEntropyFocalLoss`) and its hyperparameters.
*   **Reducer Configuration**: For paired-cell tasks (e.g., cell-cell interaction), defines how embeddings from two cells are combined (e.g., `SymmetricConcatReducer`).

### Code Entity Mapping: Task to Model
The following diagram illustrates how task configurations drive the instantiation of components within the `HeimdallModel`.

**Task Configuration Data Flow**
```mermaid
graph TD
    subgraph "Config Space (YAML)"
        T[("task/task_name.yaml")]
        H_CFG["head_config: class_path"]
        L_CFG["loss_config: class_path"]
        R_CFG["reducer_config: class_path"]
    end

    subgraph "Code Space (Python)"
        HM["HeimdallModel"]
        ST["Subtask (from Tasklist)"]
        HEAD["nn.ModuleDict: self.heads"]
        RED["nn.ModuleDict: self.reducers"]
    end

    T --> H_CFG
    T --> R_CFG
    H_CFG -- "instantiate_from_config" --> HEAD
    R_CFG -- "instantiate_from_config" --> RED
    HM -- "iterates" --> ST
    ST -- "provides configs" --> HEAD
    ST -- "provides configs" --> RED
```
Sources: [Heimdall/models/_models.py:15-51](), [Heimdall/models/_setup.py:1-20]()

## Model and Encoder Configurations

Model configurations (located in `Heimdall/config/model/`) parameterize the encoder backbone. The primary abstraction is the `CellSentenceModel`, which handles the embedding of gene identities and expression values before passing them to an encoder like a `Transformer`.

### Encoder Implementations
1.  **Transformer**: A standard transformer encoder with optional Flash Attention support [Heimdall/models/_models.py:15-17]().
2.  **Average**: A baseline that averages gene embeddings [Heimdall/models/_models.py:11-11]().
3.  **ExpressionWeightedSum**: Computes a weighted sum of gene embeddings based on their expression values [Heimdall/models/_models.py:13-13]().
4.  **ExpressionOnly**: A bypass model that uses raw expression vectors directly [Heimdall/models/_models.py:104-127]().

### Positional Encodings
Heimdall supports multiple positional encoding strategies defined in the model config:
*   `BERT`: Learnable absolute positional embeddings [Heimdall/models/_models.py:173-174]().
*   `sincos`: Fixed sinusoidal embeddings [Heimdall/models/_models.py:175-176]().
*   `none`: No positional information is added [Heimdall/models/_models.py:171-172]().

Sources: [Heimdall/models/_models.py:128-189](), [Heimdall/models/__init__.py:10-17]()

## Tokenizer Configurations ($F_g, F_e, F_c$)

The tokenization pipeline is split into three modular layers, each with its own configuration directory.

### $F_g$: Gene Identity (Feature Gene)
Configured in `Heimdall/config/fg/`. This layer maps gene identifiers (e.g., Ensembl IDs) to initial embeddings.
*   **IdentityFg**: Maps genes to an integer vocabulary index.
*   **PretrainedFg**: Loads embeddings from external models like ESM2, Gene2Vec, or GenePT.
*   **Parameters**: Includes `d_embedding` and whether the weights are `frozen` [Heimdall/models/_models.py:156-161]().

### $F_e$: Expression Value (Feature Expression)
Configured in `Heimdall/config/fe/`. This layer transforms continuous expression values into embeddings.
*   **BinningFe**: Quantile-based binning (used by scGPT).
*   **ScBERTBinningFe**: Specific binning logic for scBERT.
*   **IdentityFe**: Passes raw values through.

### $F_c$: Cell-Level Orchestration (Feature Cell)
Configured in `Heimdall/config/fc/`. This layer manages the sequence construction, including ordering (Random, Chromosome, or Expression-based) and length constraints (`max_input_length`).

**Tokenizer Wiring Diagram**
```mermaid
graph LR
    subgraph "Tokenizer Layers"
        FG["Fg (Gene Identity)"]
        FE["Fe (Expression)"]
        FC["Fc (Cell Orchestration)"]
    end

    subgraph "Model Components"
        GE["self.gene_embeddings"]
        EE["self.expression_embeddings"]
        PE["self.position_embeddings"]
        CLS["self.cls_token"]
    end

    FG -- "instantiate_from_config" --> GE
    FE -- "instantiate_from_config" --> EE
    FC -- "max_input_length" --> PE
    FC -- "metadata_embeddings" --> ME["self.metadata_embeddings"]
```
Sources: [Heimdall/models/_models.py:150-186](), [tests/test_config.py:5-14]()

## Prediction Heads and Reducers

Task configurations wire specific head and reducer classes to the model's output.

### Prediction Heads
Heads consume the encoder output and return a `TransformerOutput` dataclass [Heimdall/models/_head.py:10-44]().

| Class | Mixin | Description |
| :--- | :--- | :--- |
| `LinearCellPredHead` | `CellPredHeadMixin` | Predicts from the `[CLS]` token [Heimdall/models/_head.py:90-91](). |
| `LinearSeqPredHead` | `SeqPredHeadMixin` | Predicts for every gene token in the sequence [Heimdall/models/_head.py:102-103](). |
| `NonnegativeFactorizationPredHead` | `GenericPredHeadMixin` | Uses NMF for constrained output (e.g., topic modeling) [Heimdall/models/_head.py:131-132](). |

### Pair Reducers
Used in `PairedInstanceDataset` contexts to combine two cell representations $z_1$ and $z_2$ [Heimdall/models/_reducers.py:7-13]().

*   **SumReducer / MeanReducer**: Simple element-wise operations [Heimdall/models/_reducers.py:23-31]().
*   **AsymmetricConcatReducer**: Concatenates $[z_1, z_2]$ and applies a linear layer [Heimdall/models/_reducers.py:33-40]().
*   **SymmetricConcatReducer**: Ensures $f(z_1, z_2) = f(z_2, z_1)$ by summing projections of both orderings [Heimdall/models/_reducers.py:43-53]().

Sources: [Heimdall/models/_head.py:46-133](), [Heimdall/models/_reducers.py:1-54]()

---