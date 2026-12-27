

Every benchmark run in scfm-benchscope is described by YAML, but no single experiment file is self-contained. Instead, the system composes each run from a library of reusable **dataset**, **model**, and **task** fragments, applies experiment-local overrides, and validates the result before any GPU time is spent. This page explains the composition model, the merge engine that implements it, the path resolution rules, the post-merge constraint gate, and the grid-search extension — everything between "a directory of YAML fragments" and "the resolved config the runner consumes." For what happens *after* the merge (data loading, extraction), see [Experiment Runner Pipeline](7-experiment-runner-pipeline) and [Data Loading and Preprocessing](9-data-loading-and-preprocessing).

Sources: [docs/experiment-configuration.md](docs/experiment-configuration.md#L1-L5), [src/scfm_cancer_eval/utils/exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L1-L5)

## Composition Model: Fragment Library and Entry Files

The bundled fragment library lives inside the installable package at `src/scfm_cancer_eval/yaml/`, organized into five families: `datasets/` (data + QC + preprocessing per disease/task), `models/` (one embedding block per checkpoint), `exp/` (thin per-model-per-dataset entry files), `grids/` (finetune hyperparameter sweeps), and `tasks/` plus `constraints/` (shared classifier defaults and machine-readable validation rules). The dataset family is itself subdivided by cancer type — `brca`, `crc`, `luad`, `melanoma`, `pancancer` — with subdirectories per prediction task (e.g. `brca/cell_type/`, `crc/mmr/`), and the `models/` family mirrors the supported extractor catalog (geneformer, scgpt, scvi, scfoundation, scimilarity, and others).

Sources: [src/scfm_cancer_eval/yaml/](src/scfm_cancer_eval/yaml), [docs/experiment-configuration.md](docs/experiment-configuration.md#L3-L4)

An entry file in `exp/` names its ingredients via *include keys* and adds only its deltas. The real Geneformer/BRCA entry file is 22 lines: it declares a `run_id`, lists two `bases` (a dataset fragment and a model fragment), and then overrides `preprocessing.skip`, tunes the `hvg` block, and skips classification:

```yaml
run_id: 'geneformer_V1-10M-i2048_brca_cell_type'
bases:
  - datasets/brca/cell_type/dataset_full.yaml
  - models/geneformer/V1-10M-i2048.yaml
preprocessing:
  skip: true
hvg:
  flavor: seurat
  layer: counts
  normalize_before_hvg: True
  n_top_genes: 4096
classification:
  skip: true
```

Sources: [src/scfm_cancer_eval/yaml/exp/geneformer/V1-10M-i2048/brca_cell_type.yaml](src/scfm_cancer_eval/yaml/exp/geneformer/V1-10M-i2048/brca_cell_type.yaml#L1-L22)

The fragments themselves are plain section files. A model fragment contributes a complete `embedding` block (method, extractor `module`/`class`, and `params`); a dataset fragment contributes `dataset` (loader class, `path`, `label_key`, `batch_key`, `label_map`) plus baseline `qc`, `preprocessing`, and `hvg` defaults; a task fragment contributes a reusable RandomForest `classification` block. Fragments may even compose other fragments — `dataset_shared.yaml` is a pure alias that includes `dataset_full.yaml` via `bases`, proving that includes recurse through arbitrary depth.

Sources: [src/scfm_cancer_eval/yaml/models/geneformer/V1-10M-i2048.yaml](src/scfm_cancer_eval/yaml/models/geneformer/V1-10M-i2048.yaml#L1-L15), [src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_full.yaml](src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_full.yaml#L1-L36), [src/scfm_cancer_eval/yaml/tasks/classification.yaml](src/scfm_cancer_eval/yaml/tasks/classification.yaml#L1-L7), [src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_shared.yaml](src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_shared.yaml#L1-L4)

The end-to-end data flow of one experiment looks like this:

```mermaid
graph TB
    subgraph LIB["Fragment library — src/scfm_cancer_eval/yaml/"]
        D["datasets/<br/>dataset + qc + preprocessing + hvg"]
        M["models/<br/>embedding block"]
        T["tasks/<br/>classification block"]
        C["constraints/<br/>embedding_data_requirements.yaml"]
    end
    E["exp/<...>/brca_cell_type.yaml<br/>entry file (include keys + overrides)"]
    X["exp_yaml_merge.load_merged_experiment_config"]
    R["resolved config dict"]
    V["validate_exp_constraints"]
    RUN["Experiment runner"]
    GS["grid_search_finetune"]

    E -- "include keys" --> X
    D --> X
    M --> X
    T --> X
    X --> R
    C --> V
    R --> V
    V --> RUN
    R --> RUN
    GS -. "generates trial entry files" .-> E
```

Sources: [src/scfm_cancer_eval/utils/exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L35-L103), [src/scfm_cancer_eval/utils/validate_exp_constraints.py](src/scfm_cancer_eval/utils/validate_exp_constraints.py#L1-L17)

## The Merge Engine: `exp_yaml_merge.py`

The entire merge engine is a single 104-line module, `src/scfm_cancer_eval/utils/exp_yaml_merge.py`, deliberately free of the heavy experiment stack (torch, scanpy) so that validators and tests can import it cheaply. It exports three functions: `deep_merge_dicts`, `resolve_base_path`, and `load_merged_experiment_config`, and its docstring states its contract explicitly — merge "the same way as `run_exp.get_configs`," used by `validate_exp_constraints` without importing the full experiment stack.

Sources: [src/scfm_cancer_eval/utils/exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L1-L14)

The loader `load_merged_experiment_config` accepts an absolute path or a path relative to `PARAMS_PATH`, then recursively walks includes. On each file it (1) records the absolute path in a `visited` set and raises `ValueError("Cyclic YAML bases detected: ...")` on revisits, (2) `yaml.safe_load`s the file, (3) extracts include keys, (4) merges them left-to-right into an accumulator, and (5) merges the file's remaining local keys last so they win.

Sources: [src/scfm_cancer_eval/utils/exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L42-L103)

Include-key extraction supports both a modern and a legacy vocabulary. When `dataset`, `model`, or `classification` is a **string or list**, they are popped and treated as include paths; when they are a **mapping**, they are the section itself and survive as local content. The legacy keys `datasets`, `models`, `classifications`, `bases`, and `defaults` are always popped and honored, which keeps older experiment files working unchanged. All extracted lists are concatenated in a fixed order and merged sequentially.

Sources: [src/scfm_cancer_eval/utils/exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L56-L99), [docs/experiment-configuration.md](docs/experiment-configuration.md#L24-L25)

**Merge order** is therefore deterministic and documented in both the code and the user guide:

| Priority | Source | Keys consumed | Wins over |
|---|---|---|---|
| 1 (lowest) | dataset includes | `dataset` (str/list) + `datasets` | nothing |
| 2 | model includes | `model` (str/list) + `models` | dataset includes |
| 3 | classification includes | `classification` (str/list) + `classifications` | 1–2 |
| 4 | generic bases | `bases`, falling back to `defaults` | 1–3 |
| 5 (highest) | local file keys | everything else in the entry file | all above |

Sources: [src/scfm_cancer_eval/utils/exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L85-L99), [docs/experiment-configuration.md](docs/experiment-configuration.md#L27-L33), [tests/test_config_merge.py](tests/test_config_merge.py#L19-L83)

> [!TIP]
> The cycle guard uses a DFS `visited` set with add-on-entry / remove-on-exit (exp_yaml_merge.py#L48-L51, L100). This means a **diamond** include — two sibling fragments both including the same shared fragment — is perfectly legal because the first sibling releases the lock before the second visits it. Only a true cycle (a file revisiting one of its own ancestors) is rejected, so you can share `dataset_full.yaml` across many experiments without tripping the guard.

## Merge Semantics: `deep_merge_dicts`

The merge primitive implements "later values win" with one structural exception: when both sides hold a mapping, it recurses; anything else (lists, scalars, type changes) is **replaced wholesale** by a `copy.deepcopy` of the override. This gives you nested-map union with last-writer-wins leaves — the standard overlay semantics that make override blocks small.

Sources: [src/scfm_cancer_eval/utils/exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L17-L24), [docs/experiment-configuration.md](docs/experiment-configuration.md#L31-L33)

| Merge scenario | base (`dataset_full.yaml`) | override (entry file) | resolved result |
|---|---|---|---|
| Nested dict key | `hvg: {flavor: seurat}` | `hvg: {n_top_genes: 4096}` | both keys kept |
| Same scalar leaf | `hvg.n_top_genes: 4096` | `hvg.n_top_genes: 2048` | `2048` (override) |
| List value | `train_funcs: [avg, mil, vote]` | `train_funcs: [avg]` | `[avg]` — replaced, **not** concatenated |
| Dict → scalar flip | `preprocessing: {...}` | `preprocessing: {skip: true}` | recursive union |

Sources: [src/scfm_cancer_eval/utils/exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L17-L24), [tests/test_config_merge.py](tests/test_config_merge.py#L65-L74)

The composition test suite locks these semantics in: `test_composes_sections_in_documented_order` builds four synthetic fragments and asserts that `shared.winner` ends as `"local"` while `shared.nested` accumulates `{dataset, model, base, local}` keys — direct evidence of union-at-depth, replace-at-leaf, local-last. It also asserts that **all** include keys (`model`, `models`, `datasets`, `classifications`, `bases`, `defaults`) are stripped from the resolved mapping, so the runner never sees include syntax.

Sources: [tests/test_config_merge.py](tests/test_config_merge.py#L19-L83)

## Path Resolution Model

Include paths are resolved by `resolve_base_path` with exactly three rules: absolute paths are used as-is; paths beginning with `.` (i.e. `./` or `../`) resolve relative to the *including* file's directory; everything else resolves under `PARAMS_PATH`. This is tested by `test_dot_include_is_relative_to_including_file`, which nests an experiment two directories deep and verifies `./fragment.yaml` resolves next to it rather than under the package root.

Sources: [src/scfm_cancer_eval/utils/exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L27-L32), [tests/test_config_merge.py](tests/test_config_merge.py#L85-L100), [docs/experiment-configuration.md](docs/experiment-configuration.md#L34-L38)

`PARAMS_PATH` itself is defined in `setup_path.py`: it defaults to the bundled `yaml/` directory inside the installed package, but the `SCFM_PARAMS_PATH` environment variable re-anchors the entire fragment universe to a custom tree — the mechanism you use when evaluating your own model without touching the package (see [Evaluating Your Own Model](5-evaluating-your-own-model)). The same module defines the sibling anchors `DATA_PATH`, `OUTPUT_PATH`, and `MODELS_PATH`, which downstream consumers use to resolve *value-level* paths after the merge.

Sources: [src/scfm_cancer_eval/setup_path.py](src/scfm_cancer_eval/setup_path.py#L5-L21), [docs/experiment-configuration.md](docs/experiment-configuration.md#L40-L43)

| Path kind | Example | Resolution rule | Anchor |
|---|---|---|---|
| Absolute include | `/shared/exp/brca.yaml` | used as-is (`normpath`) | filesystem |
| Relative include | `./../shared/fragment.yaml` | relative to including file | file's directory |
| Library include | `models/geneformer/V1-10M-i2048.yaml` | under `SCFM_PARAMS_PATH` or bundled `yaml/` | `PARAMS_PATH` |
| Dataset `path` value | `brca_full/cells_only_13gigs.h5ad` | under `SCFM_DATA_PATH` | `DATA_PATH` |
| Checkpoint params in extractor `MODELS_PATH_KEYS` | `Geneformer/V1-10M` | under `SCFM_MODELS_PATH` (recursive, any depth) | `MODELS_PATH` |

Sources: [src/scfm_cancer_eval/setup_path.py](src/scfm_cancer_eval/setup_path.py#L24-L54), [docs/experiment-configuration.md](docs/experiment-configuration.md#L40-L52)

## The Runner Contract: `get_configs` and Required Sections

After merging, the runner enforces a minimal shape. The user-facing contract requires `dataset`, `qc`, `preprocessing`, `embedding`, and `classification` in the resolved mapping, with `run_id`, `hvg`, and `task` optional — a stable `run_id` being recommended because it keys run comparisons and output directories. The runner entry `get_configs` is a compatibility wrapper: it calls `load_merged_experiment_config` and slices the result into the legacy 9-tuple `(run_id, data_config, qc_config, preproc_config, hvg_config, feat_config, classification_config, config, task_config)` consumed by the `Experiment` class, where the last two elements carry the full resolved dict and optional `task` metadata.

Sources: [docs/experiment-configuration.md](docs/experiment-configuration.md#L7-L16), [src/scfm_cancer_eval/run/run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L325-L355)

`test_runner_wrapper_preserves_existing_tuple_contract` pins this interface against a real bundled experiment (`exp/pca/n50/brca_cell_type.yaml`), asserting each tuple slot equals the corresponding resolved section and that each tuple element is *identical* (`assertEqual`) to its slice of the full resolved dict — so wrapper consumers and direct `load_merged_experiment_config` consumers observe the same objects.

Sources: [tests/test_config_merge.py](tests/test_config_merge.py#L111-L144)

One operational property worth knowing: **every run writes the fully merged config** as `resolved_config.yaml` into its output directory, so what actually ran is always reconstructible from disk without re-deriving the include graph — the merged artifact, not the entry file, is the ground truth for reproducibility. Additionally, CLI paths passed to the runner are normalized under `PARAMS_PATH`, and only *absolute* CLI paths get shunted into a content-hashed `external/<hash>/` output subtree.

Sources: [docs/experiment-configuration.md](docs/experiment-configuration.md#L90-L92), [src/scfm_cancer_eval/run/run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L141-L164)

## Post-Merge Constraint Validation: The Scientific Safety Net

Composition alone can assemble a *syntactically valid but scientifically wrong* experiment — the classic failure being double normalization (Scanpy `normalize`+`log1p` applied to data that the embedding model expects raw, or vice versa). The system guards this with a declarative constraint layer: `utils/validate_exp_constraints.py` checks any *merged* config against the machine-readable spec `yaml/constraints/embedding_data_requirements.yaml`, keyed by the resolved `embedding.method` (case-sensitive). The spec's `methods` table registers twelve methods — `geneformer`, `scVI`, `scfoundation`, `scimilarity`, `scgpt`, `cellplm`, `nicheformer`, `scconcept`, `state`, `scBERT`, plus metadata-only entries for the `PCA`/`HVG` baselines — each declaring its counts-scale expectations in `metadata` (e.g. Geneformer expects raw UMIs over the full transcriptome; scFoundation operates on a fixed 19,264-gene space).

Sources: [src/scfm_cancer_eval/utils/validate_exp_constraints.py](src/scfm_cancer_eval/utils/validate_exp_constraints.py#L1-L32), [src/scfm_cancer_eval/yaml/constraints/embedding_data_requirements.yaml](src/scfm_cancer_eval/yaml/constraints/embedding_data_requirements.yaml#L1-L49)

| Constraint rule | Meaning | Example enforcer |
|---|---|---|
| `require_hvg_skip` | `hvg` must be absent or `skip: true` | Geneformer, scVI, scfoundation, scimilarity |
| `require_preprocessing_skip` | `preprocessing.skip` must be true | scVI |
| `forbid_preprocess_normalize_and_log1p` | error/warning if Scanpy normalize+log1p both active | Geneformer (bool form), scfoundation (via defaults) |
| `warn_pre_normalized_T_raw_load` | warn when `pre_normalized: T` meets `load_raw: true` | scfoundation |
| `warn_method_matrix_mismatch` | warn when `matrix_in_x` contradicts method expectations | optional per method |

Sources: [src/scfm_cancer_eval/yaml/constraints/embedding_data_requirements.yaml](src/scfm_cancer_eval/yaml/constraints/embedding_data_requirements.yaml#L10-L25), [src/scfm_cancer_eval/utils/validate_exp_constraints.py](src/scfm_cancer_eval/utils/validate_exp_constraints.py#L96-L150)

The clever part is the **severity matrix**: the validator reads the dataset fragment's `matrix_in_x` declaration (`raw_counts` | `log_normalized` | `other_processed` | `unspecified`, with `unspecified` as the conservative default) and grades the double-normalization offense accordingly. Unknown methods degrade to warnings by default (`unknown_method_severity`), so adding a new extractor never blocks runs until someone writes its constraints entry.

| `matrix_in_x` | normalize + log1p active → severity |
|---|---|
| `raw_counts` | **error** (double transform certain) |
| `log_normalized` | warning |
| `other_processed` | warning |
| `unspecified` | **error** (conservative) |

Sources: [src/scfm_cancer_eval/utils/validate_exp_constraints.py](src/scfm_cancer_eval/utils/validate_exp_constraints.py#L41-L50), [src/scfm_cancer_eval/yaml/constraints/embedding_data_requirements.yaml](src/scfm_cancer_eval/yaml/constraints/embedding_data_requirements.yaml#L31-L39)

## Validation Workflows

There are three enforcement points, all sharing the same engine and spec. First, `SCFM_VALIDATE_EXP=1` makes the `Experiment` runner validate its merged config right after loading, so a bad include graph fails fast at run start. Second, the standalone validator runs per-file from the CLI (`python -m scfm_cancer_eval.utils.validate_exp_constraints exp/...yaml`) and exits non-zero on any error. Third, the repository-wide sweep `scripts/validate_all_yaml.py` parses **every** `yaml/**/*.yaml` for syntax, merges every `exp/**` entry through the production engine, applies constraints, and optionally opens real H5ADs to dry-run `matrix_in_x` inference; it exits 1 on any parse error, merge failure, or constraint error.

Sources: [src/scfm_cancer_eval/utils/validate_exp_constraints.py](src/scfm_cancer_eval/utils/validate_exp_constraints.py#L5-L16), [scripts/validate_all_yaml.py](scripts/validate_all_yaml.py#L1-L19), [scripts/validate_all_yaml.py](scripts/validate_all_yaml.py#L45-L92)

```bash
# Validate one experiment before it runs
SCFM_VALIDATE_EXP=1 pixi run -e default run-exp EXPERIMENT.yaml

# Check the bundled collection without running models
pixi run -e default python scripts/validate_all_yaml.py

# JSON report + real H5AD matrix dry-run (minutes)
python scripts/validate_all_yaml.py --format json --matrix-in-x-dry-run
```

Sources: [docs/experiment-configuration.md](docs/experiment-configuration.md#L84-L90), [scripts/validate_all_yaml.py](scripts/validate_all_yaml.py#L14-L19)

The module dependency graph shows why this layering is cheap: every consumer funnels through the same import-light merge module, and only the constraint validator touches the spec file.

```mermaid
graph LR
    CLI["run_exp CLI"] --> GC["get_configs"]
    GC --> LM["exp_yaml_merge<br/>load_merged_experiment_config"]
    VEC["validate_exp_constraints"] --> LM
    VAY["scripts/validate_all_yaml.py"] --> VCF["validate_config_file"]
    VCF --> LM
    VCF --> SPEC["constraints/<br/>embedding_data_requirements.yaml"]
    GS["grid_search_finetune"] --> LM
    LM --> SP["setup_path<br/>PARAMS_PATH / SCFM_PARAMS_PATH"]
    TEST["tests/test_config_merge.py"] --> LM
```

Sources: [src/scfm_cancer_eval/run/run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L99-L102), [src/scfm_cancer_eval/utils/validate_exp_constraints.py](src/scfm_cancer_eval/utils/validate_exp_constraints.py#L27-L28), [src/scfm_cancer_eval/run/grid_search_finetune.py](src/scfm_cancer_eval/run/grid_search_finetune.py#L31-L32)

## Grid Search: Composition as Code

The YAML system's final consumer is programmatic. `grid_search_finetune` reads a grid definition from `yaml/grids/`, computes the cartesian product of parameter lists via `expand_grid` (learning rate, epochs, freeze depth, etc.), and for each combo `build_trial_yaml` loads the base entry file, overrides `run_id`, and injects the combo into `classification.params` — producing one lightweight trial YAML per point, each of which flows through the *same* merge engine. Trials run in-process by default and aggregate into a metric-ranked summary CSV; the whole sweep is driven by `run/grid_search_gf_finetune.sh` or the module CLI shown in its docstring.

Sources: [src/scfm_cancer_eval/run/grid_search_finetune.py](src/scfm_cancer_eval/run/grid_search_finetune.py#L1-L14), [src/scfm_cancer_eval/run/grid_search_finetune.py](src/scfm_cancer_eval/run/grid_search_finetune.py#L92-L116), [src/scfm_cancer_eval/yaml/grids/](src/scfm_cancer_eval/yaml/grids)

```mermaid
flowchart LR
    G["yaml/grids/<br/>gf_finetune_small.yaml"] --> EG["expand_grid<br/>itertools.product"]
    EG --> TY["build_trial_yaml<br/>run_id + classification.params overlay"]
    TY --> Y["trial entry YAML"]
    Y --> LM["load_merged_experiment_config<br/>(same merge engine)"]
    LM --> RUN["trial run<br/>milcv metrics"]
    RUN --> AG["summary CSV<br/>ranked by AUC"]
```

Sources: [src/scfm_cancer_eval/run/grid_search_finetune.py](src/scfm_cancer_eval/run/grid_search_finetune.py#L92-L116)

> [!TIP]
> Because `deep_merge_dicts` deep-copies every leaf (exp_yaml_merge.py#L18, L23), the resolved config shares **no mutable state** with any source fragment or with configs loaded by other consumers. That is what makes grid search's in-place `params` mutation of trial dicts, and the runner's downstream rewriting of checkpoint paths under `MODELS_PATH` (setup_path.py#L37-L54), safe to do without contaminating sibling experiments loaded from the same files.

## Design Assessment

Summarizing the architectural trade-offs of this system compared with the two common alternatives — monolithic per-experiment YAML and imperative Python config builders:

| Dimension | Fragment composition (this system) | Monolithic YAML files | Imperative config code |
|---|---|---|---|
| N×M experiment coverage | ~20-line entry files per pair | ~300-line duplicated files | high boilerplate |
| Scientific guardrails | declarative, spec-driven, severity-graded | none inherent | ad-hoc asserts |
| Diff/review ergonomics | model/dataset changes isolated to one fragment | changes ripple across dozens of files | opaque |
| Self-description | `resolved_config.yaml` per run | the file itself | none |
| Failure modes managed | cycle rejection, include-key stripping, deepcopy isolation | copy-paste drift | hidden coupling |
| Cost | one extra merge hop + constraints discipline | none | framework lock-in |

Sources: [src/scfm_cancer_eval/utils/exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L17-L103), [src/scfm_cancer_eval/yaml/constraints/embedding_data_requirements.yaml](src/scfm_cancer_eval/yaml/constraints/embedding_data_requirements.yaml#L26-L33), [docs/experiment-configuration.md](docs/experiment-configuration.md#L27-L38)

The governing principle is that **composition is pure, validation is declarative, and the resolved artifact is authoritative**. A single shared engine serves the runner, the validators, the tests, and the grid search — so "what the runner merges" and "what the validator checks" can never drift apart, and every behavior documented here is pinned by an executable test rather than by convention.

Sources: [src/scfm_cancer_eval/utils/exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L1-L5), [tests/test_config_merge.py](tests/test_config_merge.py#L111-L144)

## Where to Go Next

To author your own experiment files against a custom fragment tree, continue with [Evaluating Your Own Model](5-evaluating-your-own-model), which walks the `SCFM_PARAMS_PATH` workflow end-to-end. To trace how the resolved mapping drives data loading and extraction, read [Experiment Runner Pipeline](7-experiment-runner-pipeline) and then [Data Loading and Preprocessing](9-data-loading-and-preprocessing); the `dataset.path`, `label_key`/`batch_key`, and `matrix_in_x` conventions introduced here are consumed there. For how new model fragments and their constraints entries enter the catalog through the governance gates, see [Discovery Agent and Model Catalog](19-discovery-agent-and-model-catalog) and [Pre-Run Approval Bundles](22-pre-run-approval-bundles), and for the merge engine's role in the automated safety net, see [Test Suite and Adversarial Gates](25-test-suite-and-adversarial-gates).
