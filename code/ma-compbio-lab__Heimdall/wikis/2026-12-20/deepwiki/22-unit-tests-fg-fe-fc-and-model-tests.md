# Unit Tests: Fg, Fe, Fc, and Model Tests

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [tests/conftest.py](tests/conftest.py)
- [tests/test_config.py](tests/test_config.py)
- [tests/test_f_c.py](tests/test_f_c.py)
- [tests/test_f_e.py](tests/test_f_e.py)
- [tests/test_f_g.py](tests/test_f_g.py)
- [tests/test_utils.py](tests/test_utils.py)

</details>



This page details the unit testing infrastructure for the Heimdall framework. The test suite is designed to validate the three-layer tokenization decomposition ($F_g$, $F_e$, $F_c$), configuration resolution, and utility functions. It utilizes `pytest` with extensive fixtures to simulate single-cell data structures without requiring massive `.h5ad` files.

## Test Suite Architecture

The test suite is organized to mirror the core library structure. It relies on a central `conftest.py` to provide mock data representations and shared component instances.

### Natural Language to Code Entity Mapping: Tokenization Tests

The following diagram illustrates how biological concepts and tokenization layers described in the documentation map to specific test files and classes.

**Tokenization Test Mapping**
```mermaid
graph TD
    subgraph "Natural Language Space"
        GeneID["Gene Identity (Fg)"]
        ExprVal["Expression Values (Fe)"]
        CellOrch["Cell Orchestration (Fc)"]
    end

    subgraph "Code Entity Space"
        test_f_g["tests/test_f_g.py"]
        test_f_e["tests/test_f_e.py"]
        test_f_c["tests/test_f_c.py"]
        
        IdentityFg["IdentityFg"]
        TorchTensorFg["TorchTensorFg"]
        BinningFe["BinningFe"]
        ScBERTBinningFe["ScBERTBinningFe"]
        FcClass["Fc"]
    end

    GeneID --> test_f_g
    ExprVal --> test_f_e
    CellOrch --> test_f_c

    test_f_g --> IdentityFg
    test_f_g --> TorchTensorFg
    test_f_e --> BinningFe
    test_f_e --> ScBERTBinningFe
    test_f_c --> FcClass
```
Sources: [tests/test_f_g.py:9-10](), [tests/test_f_e.py:14-14](), [tests/test_f_c.py:13-13]()

## Fixtures and Mock Data (`conftest.py`)

To facilitate testing without the overhead of the full `CellRepresentation` pipeline, `conftest.py` defines `MockCellRepresentation`. This class bypasses heavy I/O by wrapping an in-memory `AnnData` object while providing the necessary interface for $F_g$, $F_e$, and $F_c$ layers.

### Key Fixtures
| Fixture | Description |
| :--- | :--- |
| `mock_dataset` | An `AnnData` object with 4 genes and 4 cells, including a "fake_gene" to test vocabulary filtering. |
| `zero_expression_mock_dataset` | A dataset specifically designed with zeros in the expression matrix to test binning and padding logic. |
| `identity_fg` | A basic `IdentityFg` instance configured with a vocab size of 6 and embedding dimension of 128. |
| `scgpt_fc` | A pre-configured `Fc` layer simulating scGPT-style random ordering and binning. |

Sources: [tests/conftest.py:24-42](), [tests/conftest.py:115-135](), [tests/conftest.py:170-191](), [tests/conftest.py:194-211]()

## Fg Tests (`test_f_g.py`)

The $F_g$ tests verify that gene identifiers (Ensembl IDs) are correctly mapped to embedding indices or loaded from external pretrained weights.

*   **IdentityFg**: Validates that gene names map to their sequential indices and that special tokens (`pad_value`, `mask_value`) are correctly assigned [tests/test_f_g.py:12-21]().
*   **TorchTensorFg**: Tests loading pretrained embeddings (e.g., ESM2). It verifies both raw embedding loading and the optional PCA reduction step [tests/test_f_g.py:23-63]().
*   **CSVFg**: Validates loading embeddings from text-based formats like Gene2Vec [tests/test_f_g.py:107-145]().

Sources: [tests/test_f_g.py:1-145]()

## Fe Tests (`test_f_e.py`)

$F_e$ tests focus on expression value discretization and transformation.

*   **Binning Logic**: `test_binning_fe` ensures that values in the expression matrix are correctly binned according to specified quantiles [tests/test_f_e.py:69-91]().
*   **Padding and Masking**: Tests verify that `pad_value` is typically set to `num_bins + 1` and `mask_value` to `num_bins + 2` [tests/test_f_e.py:65-67]().
*   **scBERT Binning**: Specifically tests the unique binning strategy used by scBERT where values are transformed into specific integer tokens [tests/test_f_e.py:93-124]().

Sources: [tests/test_f_e.py:1-180]()

## Fc Tests (`test_f_c.py`)

The $F_c$ layer orchestrates the outputs of $F_g$ and $F_e$. Tests here ensure that the final model inputs (sequences) are correctly ordered and padded.

*   **Dummy Getitem**: Verifies that requesting a dummy index returns a dictionary of arrays filled with padding values [tests/test_f_c.py:10-22]().
*   **Geneformer Logic**: Validates that Geneformer-style $F_c$ produces sequences sorted by expression value and correctly applies sequence length constraints [tests/test_f_c.py:24-51]().
*   **scGPT Logic**: Validates random ordering and that `expression_padding` is correctly generated for the transformer attention mask [tests/test_f_c.py:53-95]().

Sources: [tests/test_f_c.py:1-200]()

## Configuration and Utilities

### Configuration Resolution (`test_config.py`)
Heimdall uses a complex Hydra configuration. `test_config_with_overrides` ensures that the `OmegaConf` resolver correctly handles interpolation and overrides (e.g., setting `scfm/fg=identity`) while maintaining consistency between dimensions like `d_embedding` [tests/test_config.py:5-12]().

### Utility Functions (`test_utils.py`)
This file tests critical numerical and ID mapping functions:
*   **searchsorted2d**: Validates the optimized 2D binning search used in $F_e$ for both standard NumPy arrays and `awkward` arrays [tests/test_utils.py:9-54]().
*   **ID Mapping**: `test_symbol_to_ensembl` ensures that gene symbols are correctly converted to Ensembl IDs using the internal mapping tables, handling edge cases like missing genes or multi-mapping identifiers [tests/test_utils.py:56-84]().

**Utility Implementation Flow**
```mermaid
graph LR
    subgraph "Data Transformation"
        RawExpr["Raw Expression"] --> searchsorted2d["utils.searchsorted2d"]
        searchsorted2d --> BinnedExpr["Binned Tokens"]
    end

    subgraph "ID Normalization"
        Symbols["Gene Symbols"] --> symbol_to_ensembl["utils.symbol_to_ensembl"]
        symbol_to_ensembl --> EnsemblIDs["Ensembl IDs"]
    end
```
Sources: [tests/test_utils.py:9-17](), [tests/test_utils.py:56-62]()

## Running Tests

Tests are executed using `pytest`. The environment must have the `DATA_PATH` variable set (usually via `.env`) to locate gene mapping tables.

```bash
# Run all unit tests
pytest tests/

# Run specific tokenization tests
pytest tests/test_f_g.py tests/test_f_e.py tests/test_f_c.py

# Run with verbose output and no capture
pytest -vv -s tests/
```

### Adding New Test Cases
When adding a new component (e.g., a new $F_g$ strategy):
1.  Define a new fixture in `tests/conftest.py` if the component requires specific configuration.
2.  Add a test function in the corresponding `test_f_*.py` file.
3.  Use `mock_dataset` to verify that the component handles both valid and "fake" genes correctly.
4.  Assert that output shapes and special token values (pad/mask) match the expected configuration.

Sources: [tests/conftest.py:18-18](), [tests/test_f_g.py:12-12]()

---