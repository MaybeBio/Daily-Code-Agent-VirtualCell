

`nanomirrors` treats the scverse **AnnData** container as the single interchange format for all models — scGPT, Geneformer, and State all read from the same `.h5ad` object rather than defining model-specific file formats. This uniformity is only possible because the library imposes a strict schema on which AnnData slots (`X`, `obs`, `var`, `uns`) carry which semantics, and on how perturbation labels and gene identifiers must be written. This page documents that contract precisely: the required fields, the validation rules enforced by `validate_adata()`, the labeling conventions for perturbation experiments, and how each field is consumed by the dataset adapters that feed the trainers. After reading, you will be able to prepare any `.h5ad` file — local or Hub-hosted — that passes validation for cell embedding or perturbation response prediction.

Sources: [schema.py](src/nanomirrors/data/schema.py#L22-L80), [dataset.py](src/nanomirrors/data/dataset.py#L22-L36)

## The AnnData Contract at a Glance

AnnData organizes a single-cell experiment into four slots: `X` (the expression matrix, cells × genes), `obs` (per-cell annotations), `var` (per-gene annotations), and `uns` (unstructured dataset-level metadata). `nanomirrors` maps these slots onto its pipeline in a fixed way: `var` carries gene identity in two parallel columns, `obs` carries perturbation state and train/test membership, `uns` declares dataset-level facts such as the organism, and `X` is the numeric payload that dataset adapters densify into PyTorch tensors. The diagram below traces this flow; each stage is detailed in the sections that follow.

```mermaid
flowchart LR
    A["AnnData .h5ad<br/>X · obs · var · uns"] --> B{"validate_adata()<br/>schema check"}
    B --> C["split assignment<br/>obs['split'] (PRP only)"]
    C --> D["Dataset adapters<br/>Cell / Perturbation / Paired*"]
    D --> E["Model-specific<br/>input encoders"]
    E --> F["Trainer loop<br/>(AMP + early stopping)"]
```

The pipeline is symmetric for all three models: only the input encoder stage differs, which is exactly why the upstream schema must be uniform. The unified entry point in [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow) depends on this: it reads `n_genes` from `data.shape[1]` and hands the AnnData object straight to the trainer.

Sources: [schema.py](src/nanomirrors/data/schema.py#L4-L20), [example_perturbation_response_prediction.py](example_perturbation_response_prediction.py#L5-L18)

## Schema Reference: Field-by-Field

All schema field names are defined as module-level constants in `schema.py`, so downstream code never hard-codes strings. The table below is the authoritative field inventory. Note the requirement asymmetry: gene columns in `var` and `organism` in `uns` are required for **every** task type, while the perturbation fields in `obs` and the method/covariate keys in `uns` are only enforced when `validate_adata()` is called with `type="perturbation"`.

| Slot | Field | Constant | Required when | Purpose |
|---|---|---|---|---|
| `var` | `gene_symbol` | `GENE_SYMBOLS_COL` | Always | HGNC-style gene symbols for models keyed on symbols |
| `var` | `gene_ensembl` | `GENE_ENSEMBL_IDS_COL` | Always | Ensembl IDs (base IDs without version suffix) for Ensembl-keyed vocabularies |
| `obs` | `perturbation` | `PERTURBATION_COL` | Perturbation tasks | Perturbation label per cell; the token `control` marks unperturbed cells |
| `obs` | `is_control` | `IS_CTRL_COL` | Perturbation tasks | Boolean flag that must agree with `perturbation == "control"` |
| `obs` | `split` (optional) | — | PRP training script | One of `train` / `val` / `test` / `control` |
| `uns` | `organism` | `ORGANISM_KEY` | Always | Species declaration, e.g. `"human"` |
| `uns` | `perturbation_method` | `PERTURBATION_METHOD_KEY` | Perturbation tasks | Experimental method from the whitelist: `CRISPRi`, `CRISPRa`, `CRISPR-Cas9` |
| `uns` | `covariates` | `COVARIATES_KEY` | Perturbation tasks | Declares dataset-level covariate metadata |

Two observations about scope. First, `PERTURBATION_METHODS` (the whitelist above) is defined as the canonical vocabulary in `schema.py` and mirrored in the State task script, but `validate_adata()` checks only field *presence*, not membership in that list — the whitelist documents intent rather than enforcing it. Second, `uns["covariates"]` is a required *dataset-level* key, whereas the actual covariate grouping used during pairing is supplied explicitly per-instance via `pair_covariates` arguments listing `obs` column names.

Sources: [schema.py](src/nanomirrors/data/schema.py#L4-L41), [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L71-L88), [state_prp.py](src/nanomirrors/tasks/state_prp.py#L25-L29)

## Perturbation Labeling Conventions

The labeling contract for perturbation data is strict, and most validation failures trace back to it. The **control token** is the literal string `"control"` in the `perturbation` column — case-sensitive, and the only acceptable label for unperturbed cells. Combinatorial perturbations use `+` (`COMBO_SEP`) as the separator, so a dual knockout of genes A and B is written as `"A+B"`; the set-level dataset class splits on this token. The `is_control` column is not merely redundant with the token: the validator checks that it *exactly equals* the boolean expression `perturbation == "control"` across all cells, catching silent inconsistencies between the two representations.

The validator additionally enforces that perturbation labels contain no `NaN` values, that at least one control cell exists, and that the dataset contains **at least two** unique perturbation labels — a dataset with only controls (or only one condition) cannot support contrastive perturbation modeling and is rejected. Note that `is_control` is read as a boolean array via `to_numpy()` during pairing, so it must be stored as a proper boolean dtype in `obs`, not as strings.

> [!TIP]
> Although the non-perturbation validation path (`type=None`) declares no required `obs` columns, the label-integrity checks at the end of `validate_adata()` execute **unconditionally** — they access `adata.obs["perturbation"]` regardless of `type`. Passing a plain cell-embedding AnnData without a `perturbation` column to the validator will therefore raise a pandas `KeyError`, not a schema error. Embedding workflows that never call `validate_adata()` are unaffected.

Sources: [schema.py](src/nanomirrors/data/schema.py#L14-L17), [schema.py](src/nanomirrors/data/schema.py#L61-L78), [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L172-L186)

## Gene Identifier Conventions in `var`

Every AnnData object must carry **both** `gene_symbol` and `gene_ensembl` in `var`, because the three supported models are keyed in different identifier spaces: Geneformer's vocabulary resolves through Ensembl IDs, while symbol-keyed vocabularies need HGNC symbols. The `add_gene_symbol_and_ensembl()` utility completes the missing side of this pair using the mygene web service. Its detection logic is deliberately simple: if `var_names` start with `"ENS"`, they are treated as Ensembl IDs (with `var_names_make_unique()` applied first to guarantee uniqueness); otherwise they are treated as symbols.

```mermaid
flowchart LR
    VN["var_names"] -->|"starts with 'ENS'"| EN["gene_ensembl ← var_names<br/>gene_symbol ← mygene lookup"]
    VN -->|"otherwise"| SY["gene_symbol ← var_names<br/>gene_ensembl ← mygene lookup"]
    EN --> OK["both var columns populated"]
    SY --> OK
```

Two conventions matter in practice. Ensembl IDs carry **version suffixes** in the wild (`ENSG00000141510.16`); both the completion utility and the model-side tokenizers strip these (`split(".")[0]` on Ensembl-like identifiers) so the same gene matches the vocabulary regardless of suffix. And when only one side pre-exists, the missing column is produced by mapping rather than trusted: unmatched queries map to `None`, which will later surface as coverage warnings at tokenization. The deep mechanics of normalization are covered in [Gene Identifier Normalization](16-gene-identifier-normalization); the essential schema fact is that the two `var` columns are the *bridge* — the Geneformer input encoder canonicalizes any incoming gene string through symbol→Ensembl mapping and version stripping before vocabulary lookup.

Sources: [utils.py](src/nanomirrors/data/utils.py#L4-L42), [utils.py](src/nanomirrors/data/utils.py#L44-L88), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L46-L59)

## Schema Validation Pipeline

`validate_adata()` is the gatekeeper every perturbation dataset passes through. It is exported from `nanomirrors.data` alongside the loaders, and the unified PRP entry script calls it with `type="perturbation"` immediately after loading. The decision logic branches on `type`, accumulates the required-field lists, checks each slot, and then runs the label-integrity rules. On success it returns the *same* AnnData object (no copy, no mutation beyond nothing — it is purely a read-only check) and prints a confirmation line.

```mermaid
flowchart TD
    S["validate_adata(adata, type)"] -->|"type='perturbation'"| P["obs: perturbation, is_control<br/>uns: perturbation_method, covariates, organism"]
    S -->|"type=None"| B["uns: organism only"]
    P --> G["var: gene_symbol, gene_ensembl"]
    B --> G
    G --> L["Label integrity:<br/>no NaN · ≥1 'control' cell<br/>is_control ≡ (pert == 'control')<br/>≥2 unique perturbations"]
    L --> OK["returns adata · 'Data passed schema validation successfully.'"]
```

The failure modes are all `ValueError` with specific messages, making programmatic diagnosis straightforward. The table below maps each message to its cause and remedy — this doubles as a troubleshooting guide when preparing your own `.h5ad` files.

| Error message | Root cause | Fix |
|---|---|---|
| `Missing obs column: perturbation` / `...is_control` | Annotation columns absent from `obs` | Add both columns before validation |
| `Missing adata.var['gene_symbol']` / `...gene_ensembl` | Gene identity columns absent | Run `add_gene_symbol_and_ensembl(adata)` |
| `Missing adata.uns['organism']` (etc.) | Dataset-level metadata absent | Set `adata.uns["organism"] = "human"` and, for PRP, `perturbation_method` / `covariates` |
| `Missing perturbation labels` | `NaN` in `perturbation` column | Fill or drop unannotated cells |
| `No control perturbations found, or the control condition is not labeled as 'control'` | Unperturbed cells use a different token (e.g. `"non-targeting"`, `"ctrl"`) | Relabel to exactly `"control"` |
| `is_control inconsistent with perturbation` | Boolean flag disagrees with the token | Set `adata.obs["is_control"] = adata.obs["perturbation"] == "control"` |
| `Only one unique perturbation found` | Single-condition dataset | Provide at least one perturbed condition plus controls |

Sources: [schema.py](src/nanomirrors/data/schema.py#L45-L80), [data/__init__.py](src/nanomirrors/data/__init__.py#L1-L14), [perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L117-L125)

## The Optional `split` Column

For perturbation response prediction training, the unified task script recognizes an optional `split` column in `obs`. When present, it must contain at least the four values `train`, `val`, `test`, and `control`; when absent, the script synthesizes it automatically — perturbed cells are assigned randomly with probabilities `[0.7, 0.1, 0.2]` across train/val/test, while every control cell receives the dedicated value `"control"`. The three resulting data partitions are then *overlapping by design*: control cells are appended to each of train, val, and test, because every evaluation requires unperturbed baselines to compare against.

This split convention is a *task-layer* convention rather than part of `validate_adata()` itself — the validator does not check for it. If you invoke the task CLI with a custom `--split_col`, the same four-value contract applies to your chosen column. The model-specific task scripts (`state_prp.py`, `geneformer_prp.py`) use a stricter variant that assumes the column exists with those exact values, since they skip the auto-assignment path.

Sources: [perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L26-L43), [perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L66), [state_prp.py](src/nanomirrors/tasks/state_prp.py#L31-L36)

## From AnnData to Tensors: Dataset Adapters

The schema exists to serve four PyTorch `Dataset` classes that bridge AnnData and the trainers. All of them share a common conversion rule implemented in `_to_numpy`: sparse matrices in `X` are densified and cast to `float32` at access time, so `X` may be stored sparse in the `.h5ad` without the adapters caring. The adapters differ in how much annotation they surface and in whether they materialize control-cell pairing — the pairing *strategies* themselves are the subject of [Control-Cell Pairing Strategies](17-control-cell-pairing-strategies); here we document only their schema-facing signatures.

| Adapter | Input fields consumed | Output keys | Notes |
|---|---|---|---|
| `CellDataset` | `X` | `exprs` | Per-cell embedding iteration |
| `PerturbationDataset` | `X`, `obs["perturbation"]` | `exprs`, `perturbations`, `is_ctrl` | `is_ctrl` is derived as `perturbation == "control"` at access time |
| `PairedPerturbationDataset` | `X`, `perturbation`, `is_control`, optional pair-covariate `obs` columns | `exprs`, `ctrl_exprs`, `perturbations`, `covariates`, `is_ctrl` | Samples `n_ctrl` controls per target cell; pairings resampled every epoch |
| `PairedSetPerturbationDataset` | Same as above, grouped by `set_covariates` | `exprs`, `ctrl_exprs`, `perturbations`, `covariates` | Fixed-size cell sets (default 512) whose grouping must include the perturbation column; splits combo labels on `+` |

Two behaviors of the paired classes deserve attention. Both index control pools by covariate group — when `pair_covariates` like `["cell_type"]` is supplied, controls are only sampled from cells sharing the target's covariate values, and an empty group raises immediately. And `PairedSetPerturbationDataset` chunks each covariate group into fixed-size sets, padding the final partial set by resampling its own members with replacement.

> [!TIP]
> Control pairing in both paired datasets happens **on the fly** (the docstrings state explicitly that pairings may change across epochs), and partial sets are padded by re-sampling existing cells with replacement. Consequently, `ctrl_exprs` are stochastic per epoch and padded sets contain duplicated cells — reproducibility is anchored by the `random_seed` constructor argument, not by the dataset storing fixed pairs.

Sources: [dataset.py](src/nanomirrors/data/dataset.py#L15-L36), [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L14-L42), [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L91-L157), [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L229-L263)

## Reference Datasets from the Hub

The fastest way to obtain schema-compliant AnnData objects is to load one of the preprocessed reference datasets: `load_dataset("adamson2016" | "arc_replogle_nadig" | "norman2019")` downloads a `processed.h5ad` from the Hugging Face dataset repository `windmirror/perturb_datasets` and reads it via scanpy's `read_h5ad`, passing any extra keyword arguments through. These files already satisfy every field in the schema table above, which is why the quickstart example can hand `data` directly to a trainer after reading `n_genes` from `data.shape[1]`. Caching behavior, revision pinning, and the full download path are covered in [Hub Dataset Loading and Caching](15-hub-dataset-loading-and-caching). Local files follow the same contract: the task CLI accepts `--input` (local path) or `--input_url` (scanpy's backup-URL download) and then applies identical validation.

Sources: [load.py](src/nanomirrors/data/load.py#L4-L36), [example_perturbation_response_prediction.py](example_perturbation_response_prediction.py#L5-L18), [perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L108-L120)

## A Minimal Compliant Example

Assembling the conventions, the smallest script that produces a valid perturbation AnnData from your own data is: load or construct the expression matrix, complete the gene columns, stamp the `uns` metadata, write the `obs` annotations, then validate. The example below follows the exact detection order of `add_gene_symbol_and_ensembl()` (Ensembl first if the header looks like Ensembl IDs).

```python
import anndata as ad
import numpy as np
from nanomirrors.data import validate_adata, add_gene_symbol_and_ensembl

adata = ad.AnnData(
    X=np.random.rand(100, 50).astype(np.float32),     # cells x genes, dense or sparse
    obs=pd.DataFrame({
        "perturbation": ["KLF4"] * 80 + ["control"] * 20,
    }, index=[f"cell_{i}" for i in range(100)]),
    var=pd.DataFrame(index=ensembl_ids),               # var_names = Ensembl-like
)
adata.var_names_make_unique()

adata = add_gene_symbol_and_ensembl(adata, organism="human")  # completes both var columns
adata.obs["is_control"] = adata.obs["perturbation"] == "control"
adata.uns["organism"] = "human"
adata.uns["perturbation_method"] = "CRISPR-Cas9"
adata.uns["covariates"] = ["cell_type"]                       # dataset-level declaration

adata = validate_adata(adata, type="perturbation")            # gatekeeper
```

For the embedding workflow the contract is lighter: `AutoInputEncoder.from_pretrained(model_name, gene_names=...)` accepts the gene list directly (as shown in the [Cell Embedding Workflow](3-cell-embedding-workflow)), so the AnnData slots are only intermediaries rather than validated inputs. The dual-identifier requirement still holds indirectly, because symbol-keyed and Ensembl-keyed vocabularies must both resolve your gene panel.

Sources: [utils.py](src/nanomirrors/data/utils.py#L14-L38), [schema.py](src/nanomirrors/data/schema.py#L22-L80), [example.py](example.py#L10-L14)

## Where to Go Next

The natural continuation from this page is deeper coverage of the layers that consume each schema region: [Hub Dataset Loading and Caching](15-hub-dataset-loading-and-caching) for how the reference `.h5ad` files arrive on disk, [Gene Identifier Normalization](16-gene-identifier-normalization) for the mygene-based completion pipeline in full, and [Control-Cell Pairing Strategies](17-control-cell-pairing-strategies) for the sampling dynamics summarized in the adapters table above. If your goal is to evaluate trained perturbation models, the metrics computed from the `perturbations` and `covariates` keys surfaced by the paired datasets are documented in [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis).
