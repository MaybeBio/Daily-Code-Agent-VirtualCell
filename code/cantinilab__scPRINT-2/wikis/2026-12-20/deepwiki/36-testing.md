# Testing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/main.yml](.github/workflows/main.yml)
- [.github/workflows/release.yml](.github/workflows/release.yml)
- [Makefile](Makefile)
- [README.md](README.md)
- [docs/index.md](docs/index.md)
- [docs/tokenizers.md](docs/tokenizers.md)
- [mkdocs.yml](mkdocs.yml)
- [scprint2/__init__.py](scprint2/__init__.py)
- [scprint2/cli.py](scprint2/cli.py)
- [tests/test_base.py](tests/test_base.py)

</details>



This page documents the test suite structure, how to run tests locally, coverage requirements, and CI integration for the scPRINT-2 codebase. Testing ensures model functionality, task implementations, and training workflows operate correctly.

For information about the CI/CD pipeline that orchestrates test execution, see [CI/CD Pipeline](#8.2). For guidelines on writing tests when contributing, see [Contributing Guidelines](#8.1).

## Test Suite Structure

The scPRINT-2 test suite is organized as a single comprehensive test file that validates core functionality across model loading, inference tasks, and training loops. The suite uses `pytest` as the testing framework with coverage reporting via `codecov`.

### Test Organization

The primary test file is located at [tests/test_base.py:1-200](), which contains a single comprehensive test function `test_base()` that validates multiple system components sequentially:

| Component Tested | Lines | Purpose |
|------------------|-------|---------|
| Package metadata | 19-20 | Verifies package name is "scprint2" |
| Ontology setup | 21-32 | Populates lamindb with required ontologies |
| Model loading | 33-54 | Downloads checkpoint and loads scPRINT2 model |
| Preprocessing | 39-46 | Validates Preprocessor integration |
| Denoising task | 55-68 | Tests expression denoising with downsampling |
| Embedding task | 70-94 | Validates cell embeddings and classification |
| GRN inference task | 96-109 | Tests gene regulatory network extraction |
| Data collection | 110-114 | Creates lamindb artifact and collection |
| DataModule setup | 115-136 | Validates data loading infrastructure |
| Model initialization | 137-153 | Tests model creation from scratch |
| Training loop | 154-189 | Verifies loss decreases over epochs |

**Test Data Requirements**

The test suite requires several data artifacts:
- **Test AnnData**: [tests/test.h5ad]() - Small dataset for validation
- **Model Checkpoint**: Downloaded from HuggingFace if not present ([tests/test_base.py:35-37]())
- **Gene Embeddings**: [tests/test_emb.parquet]() - Minimal gene embedding set

Sources: [tests/test_base.py:1-200]()

### Test Execution Flow

```mermaid
graph TB
    Start["Test Entry: test_base()"]
    Setup["Setup Phase<br/>populate_my_ontology()<br/>_adding_scbasecamp_genes()"]
    LoadData["Load Test Data<br/>test.h5ad<br/>test_emb.parquet<br/>small-v2.ckpt"]
    Preprocess["Preprocess<br/>Preprocessor()"]
    
    subgraph "Inference Tests"
        Denoise["Denoiser Task<br/>max_cells=10<br/>downsample_expr=0.7"]
        Embed["Embedder Task<br/>doclass=True<br/>pred_embedding=[...]"]
        GRN["GNInfer Task<br/>layer=[0,1]<br/>filtration=none"]
    end
    
    subgraph "Training Tests"
        CreateCollection["Create lamindb Collection"]
        InitDataModule["Initialize DataModule<br/>batch_size=1<br/>validation_split=0.1"]
        InitModel["Initialize scPRINT2<br/>d_model=64<br/>nhead=1<br/>nlayers=1"]
        ConfigTrainer["Configure Trainer<br/>max_epochs=10<br/>gradient_clip_val=500"]
        RunTraining["Run 2 Training Iterations<br/>Assert loss decreases"]
    end
    
    Start --> Setup
    Setup --> LoadData
    LoadData --> Preprocess
    Preprocess --> Denoise
    Denoise --> Embed
    Embed --> GRN
    GRN --> CreateCollection
    CreateCollection --> InitDataModule
    InitDataModule --> InitModel
    InitModel --> ConfigTrainer
    ConfigTrainer --> RunTraining
    
    Denoise -.Assert.-> DenoisMetric["reco2full > noisy2full"]
    Embed -.Assert.-> EmbedMetric["scprint_emb in obsm<br/>No NaNs<br/>pred_* in obs"]
    GRN -.Assert.-> GRNMetric["GRN in varp"]
    RunTraining -.Assert.-> TrainMetric["current_loss < initial_loss"]
```

Sources: [tests/test_base.py:19-189]()

## Running Tests Locally

### Prerequisites

Before running tests, ensure the development environment is properly configured:

1. **Install development dependencies** using `uv`:
   ```bash
   make install
   ```

2. **Initialize lamindb** (if not already done):
   ```bash
   lamin init --storage ./testdb --name test --modules bionty
   lamin connect anonymous/testdb
   ```

The test suite automatically handles ontology population and checkpoint downloading during execution.

Sources: [Makefile:20-22](), [README.md:121-136]()

### Running the Full Test Suite

The primary way to run tests is via the `Makefile` target, which combines linting and testing:

```bash
make test
```

This command executes the following sequence ([Makefile:33-38]()):
1. Runs `make lint` to check code quality via `ruff`
2. Executes `pytest` with coverage tracking
3. Generates `coverage.xml` and `htmlcov/` directory

**Pytest Options Used**

| Flag | Purpose |
|------|---------|
| `-v` | Verbose output showing each test |
| `-x` | Stop on first failure |
| `--cov-config .coveragerc` | Use coverage configuration file |
| `--cov=scprint2` | Track coverage for scprint2 package |
| `-l` | Show local variables in tracebacks |
| `--tb=short` | Short traceback format |
| `--maxfail=1` | Stop after first failure |

Sources: [Makefile:33-38]()

### Running Individual Tests

To run specific test functions or with custom options:

```bash
# Run only test_base function
source .venv/bin/activate
pytest tests/test_base.py::test_base -v

# Run with full tracebacks
pytest tests/test_base.py -v --tb=long

# Run without coverage
pytest tests/test_base.py -v --no-cov
```

### Watch Mode

For active development, the `watch` target reruns tests on file changes:

```bash
make watch
```

This uses `entr` to monitor Python files and trigger test execution ([Makefile:41-42]()).

Sources: [Makefile:40-42]()

## Test Coverage

The project tracks code coverage using `pytest-cov` with reporting to Codecov.

### Current Coverage Status

As stated in the README, **>50% of the code is covered** by the current unit test suite ([README.md:566-567]()). The coverage badge is displayed at the top of the README:

```markdown
[![codecov](https://codecov.io/github/cantinilab/scPRINT-2/graph/badge.svg?token=UQEA9DN2MX)](https://codecov.io/github/cantinilab/scPRINT-2)
```

**Coverage Limitations**: The README notes "code coverage is not right as I am using the command line interface for now" ([README.md:566]()), indicating that CLI-invoked code paths are not fully tracked by the test suite.

### Coverage Reports

After running `make test`, coverage reports are generated in two formats:

1. **XML Report**: `coverage.xml` - Machine-readable format for CI integration
2. **HTML Report**: `htmlcov/index.html` - Human-readable browsable report

To view the HTML report:
```bash
make test
xdg-open htmlcov/index.html  # Linux
open htmlcov/index.html       # macOS
```

Sources: [Makefile:36-38](), [README.md:3,566-567]()

## Test Components

### Model Loading and Configuration

The test suite validates model loading from checkpoints with custom configurations ([tests/test_base.py:48-54]()):

```python
model = scPRINT2.load_from_checkpoint(
    ckpt_path,
    precpt_gene_emb=None,
    transformer="normal",  # Forces normal transformer (no flash attention)
    gene_pos_file=None,
)
```

**Key Assertions**:
- Model loads successfully from checkpoint
- Gene embeddings can be omitted (loaded from checkpoint weights)
- Transformer type can be overridden
- Model works without gene position file

### Denoiser Task Tests

Validates expression denoising with synthetic noise injection ([tests/test_base.py:55-68]()):

**Configuration**:
- `max_cells=10` - Test on subset of cells
- `batch_size=2` - Small batches for memory efficiency
- `downsample_expr=0.7` - 70% downsampling to simulate noise
- `predict_depth_mult=10` - Predict at 10× sequencing depth

**Assertion**: 
```python
assert metrics["reco2full"] - metrics["noisy2full"] > 0, "Model is not denoising"
```
This verifies that reconstructed expression correlates better with full data than noisy input.

### Embedder Task Tests

Tests cell embedding generation and multi-label classification ([tests/test_base.py:70-94]()):

**Configuration**:
- `doclass=True` - Enable classification
- `pred_embedding=["cell_type_ontology_term_id", "disease_ontology_term_id", ...]` - Predict 4 ontology classes
- `doplot=True` - Generate UMAP visualizations

**Assertions**:
```python
assert "scprint_emb" in adata_emb.obsm, "Cell embedding failed"
assert np.isnan(adata_emb.obsm["scprint_emb"]).sum() == 0, "Cell embedding contains NaNs"
assert any(col.startswith("pred_") for col in adata_emb.obs.columns), "Classification failed"
```

### GRN Inference Task Tests

Validates gene regulatory network extraction from attention patterns ([tests/test_base.py:96-109]()):

**Configuration**:
- `layer=[0, 1]` - Extract attention from first two transformer layers
- `preprocess="softmax"` - Softmax normalization of attention
- `head_agg="mean_full"` - Aggregate across all attention heads
- `filtration="none"` - No edge filtering
- `num_genes=100` - Analyze 100 genes
- `max_cells=10` - Use 10 cells

**Assertion**:
```python
assert "GRN" in grn_adata.varp, "GRN inference failed"
```

### Training Loop Tests

Validates end-to-end training with loss convergence ([tests/test_base.py:137-189]()):

**Test Strategy**:
1. Create lamindb collection from test data
2. Initialize `DataModule` with validation/test splits
3. Create small `scPRINT2` model (64-dim, 1 layer, 1 head)
4. Configure `Trainer` with overfit mode (`overfit_batches=1`)
5. Run 2 training iterations
6. Assert loss decreases between iterations

**Model Configuration for Testing**:
- `d_model=64` - Reduced dimension (vs 512+ in production)
- `nhead=1` - Single attention head
- `num_heads_kv=1` - Single key-value head
- `nlayers=1` - Single transformer layer
- `transformer="normal"` - No flash attention
- `mvc_decoder="inner product"` - Efficient decoder

Sources: [tests/test_base.py:33-189]()

## Continuous Integration

### GitHub Actions Workflow

The CI pipeline is defined in [.github/workflows/main.yml:1-59]() and runs on every push or pull request to the `main` branch.

```mermaid
graph LR
    subgraph "Trigger Events"
        Push["git push to main"]
        PR["Pull Request to main"]
        Manual["workflow_dispatch"]
    end
    
    subgraph "CI Job: ubuntu-latest, Python 3.11"
        Checkout["actions/checkout@v4"]
        FreeDisk["Free Disk Space<br/>jlumbroso/free-disk-space<br/>Remove Android, .NET, Docker"]
        InstallUV["Install uv<br/>astral-sh/setup-uv@v3"]
        SetupPython["Setup Python 3.11<br/>actions/setup-python@v5"]
        MakeVenv["make virtualenv<br/>Install dependencies"]
        Lint["make lint<br/>ruff check --fix"]
        Test["make test<br/>pytest with coverage"]
        Codecov["Upload to Codecov<br/>codecov/codecov-action@v5"]
    end
    
    Push --> Checkout
    PR --> Checkout
    Manual --> Checkout
    
    Checkout --> FreeDisk
    FreeDisk --> InstallUV
    InstallUV --> SetupPython
    SetupPython --> MakeVenv
    MakeVenv --> Lint
    Lint --> Test
    Test --> Codecov
    
    Lint -.fail_ci.-> Stop1["CI Fails"]
    Test -.fail_ci.-> Stop2["CI Fails"]
    Codecov -.fail_ci_if_error.-> Stop3["CI Fails"]
```

Sources: [.github/workflows/main.yml:1-59]()

### CI Configuration Details

**Matrix Strategy**:
- **Python Versions**: 3.11 only ([.github/workflows/main.yml:21]())
- **Operating Systems**: ubuntu-latest ([.github/workflows/main.yml:22]())
- **Strategy**: `fail-fast: true` - Stop all jobs on first failure ([.github/workflows/main.yml:19]())

**Disk Space Optimization**:
The workflow frees ~6GB by removing unnecessary tools ([.github/workflows/main.yml:26-39]()):
- Android SDK
- .NET runtime
- Haskell toolchain
- Docker images (not build cache)

**Linting**:
- Uses `ruff` linter with auto-fix enabled
- Configuration: `continue-on-error: false` - Must pass for CI to succeed ([.github/workflows/main.yml:50]())

**Testing**:
- Runs full test suite via `make test`
- Configuration: `continue-on-error: false` - Must pass for CI to succeed ([.github/workflows/main.yml:53]())

**Coverage Reporting**:
- Automatically uploads coverage to Codecov
- Uses token from secrets: `CODECOV_TOKEN`
- Configuration: `fail_ci_if_error: true` - Fail if coverage upload fails ([.github/workflows/main.yml:57]())

Sources: [.github/workflows/main.yml:1-59]()

### Expected Runtime

The README notes that the CI workflow "provides an expected runtime for the installation and run of scPRINT-2" ([README.md:341-343](), [docs/index.md:324-328]()). Based on the workflow configuration:

| Phase | Estimated Time |
|-------|----------------|
| Checkout & Setup | ~1-2 minutes |
| Free Disk Space | ~2-3 minutes |
| Install Dependencies | ~5-10 minutes |
| Linting | ~30 seconds |
| Testing | ~10-15 minutes |
| Coverage Upload | ~30 seconds |
| **Total** | **~20-30 minutes** |

The test suite uses a small model checkpoint and limited data to keep CI runtime manageable while still validating core functionality.

Sources: [README.md:336-343](), [docs/index.md:322-329]()

## Test Dependencies and Fixtures

### Test Data Artifacts

The test suite requires three artifacts in the [tests/]() directory:

| Artifact | Type | Purpose | Provisioning |
|----------|------|---------|--------------|
| `test.h5ad` | AnnData | Small dataset for inference testing | Pre-committed to repository |
| `test_emb.parquet` | DataFrame | Minimal gene embeddings (subset) | Pre-committed to repository |
| `small-v2.ckpt` | Model Checkpoint | Pretrained small model weights | Downloaded from HuggingFace on first run |

**Checkpoint Download Logic** ([tests/test_base.py:34-37]()):
```python
if not os.path.exists(ckpt_path):
    url = "https://huggingface.co/jkobject/scPRINT/resolve/main/18hebyht-final-small.ckpt"
    urllib.request.urlretrieve(url, ckpt_path)
```

### Ontology Initialization

Tests require ontology setup before execution ([tests/test_base.py:21-32]()):
1. **`populate_my_ontology()`**: Loads vertebrate organisms, sex terms, human and mouse
2. **`_adding_scbasecamp_genes()`**: Adds scBasecamp gene vocabulary

This ensures lamindb has necessary biological ontologies for preprocessing and classification.

### External Dependencies

The test suite imports from multiple packages:

| Package | Components Used |
|---------|-----------------|
| `lamindb` | Artifact, Collection creation |
| `scanpy` | `sc.read_h5ad()` for loading data |
| `lightning.pytorch` | `Trainer` for training tests |
| `scdataloader` | `DataModule`, `Preprocessor` |
| `scprint2` | `scPRINT2` model, tasks (`Denoiser`, `Embedder`, `GNInfer`) |

Sources: [tests/test_base.py:1-17](), [tests/test_base.py:21-37]()

### Test Configuration and Fixtures

```mermaid
graph TB
    subgraph "Test Setup Phase"
        TestEntry["test_base() Entry"]
        PopulateOnt["populate_my_ontology()<br/>vertebrates, human, mouse"]
        AddGenes["_adding_scbasecamp_genes()"]
        LoadAdata["sc.read_h5ad('test.h5ad')"]
        DropCols["Drop 'is_primary_data' column"]
        SetOrganism["Set organism_ontology_term_id"]
        CheckCkpt{"Checkpoint exists?"}
        DownloadCkpt["urllib.request.urlretrieve()<br/>from HuggingFace"]
    end
    
    subgraph "Test Fixtures"
        Adata["adata: AnnData<br/>Preprocessed dataset"]
        Model["model: scPRINT2<br/>small-v2.ckpt<br/>64-dim, 1-layer"]
        GeneEmbs["test_emb.parquet<br/>Gene embeddings"]
        Collection["lamindb Collection<br/>test dataset"]
    end
    
    subgraph "Test Execution"
        DenoiserTest["Denoiser Test"]
        EmbedderTest["Embedder Test"]
        GRNTest["GRNInfer Test"]
        TrainingTest["Training Test"]
    end
    
    TestEntry --> PopulateOnt
    PopulateOnt --> AddGenes
    AddGenes --> LoadAdata
    LoadAdata --> DropCols
    DropCols --> SetOrganism
    SetOrganism --> CheckCkpt
    CheckCkpt -->|No| DownloadCkpt
    CheckCkpt -->|Yes| Adata
    DownloadCkpt --> Adata
    
    Adata --> DenoiserTest
    Adata --> EmbedderTest
    Adata --> GRNTest
    
    Model --> DenoiserTest
    Model --> EmbedderTest
    Model --> GRNTest
    
    GeneEmbs --> Model
    
    Collection --> TrainingTest
    Model --> TrainingTest
    
    DenoiserTest --> Success["All Tests Pass"]
    EmbedderTest --> Success
    GRNTest --> Success
    TrainingTest --> Success
```

Sources: [tests/test_base.py:19-189]()

---