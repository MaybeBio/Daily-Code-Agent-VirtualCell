

This page is your orientation map for the VCDesign repository. It shows what lives at every level of the source tree, which files you actually *execute* to use the system, and how the pieces connect. By the end you will be able to locate any capability in this codebase and know the exact command that runs it — without having read a single scientific detail yet.

## The Big Picture: What Lives Where

VCDesign is a research code package for **finite-budget intervention design in virtual cells**: it ranks the experiments worth running rather than just predicting outcomes. The repository separates four concerns into distinct top-level directories: human-readable documentation at the root, configuration in `configs/`, a runnable demo in `examples/`, versioned source packages under `src/gene_open_inverse/`, and integrity utilities in `tools/`. Large biological datasets (frozen inputs, checkpoints, run records) deliberately do **not** live here — they are hosted in a companion Hugging Face dataset, while GitHub holds only source, configuration, the synthetic demo, and the manuscript [README.md](README.md#L213-L214).

```text
VCDesign/
├── README.md, README_zh-CN.md        ← project overview (EN / 中文)
├── REPRODUCE.md                      ← complete command sequence, in order
├── PROJECT_STRUCTURE.md              ← condensed structure + entry point table
├── DATA_SOURCES.md                   ← exact dataset versions and citations
├── CODE_PACKAGE_README.md            ← README variant shipped in code packages
├── pyproject.toml                    ← package identity and install contract
├── index.html                        ← project website page
├── paper/VCDesign.pdf                ← the manuscript
├── assets/                           ← overview figure + site styling
├── configs/paper_run_v1.json         ← the frozen paper-run contract
├── examples/ced_demo.py              ← synthetic end-to-end smoke demo
├── src/gene_open_inverse/            ← ALL source code (16 subpackages)
└── tools/                            ← release utilities (verify, package)
```

![VCDesign framework overview](https://github.com/Boom5426/VCDesign/blob/main/assets/vcdesign_overview.png?raw=true)

The two files you will consult most as a newcomer are [REPRODUCE.md](REPRODUCE.md#L1-L47), which gives the exact numbered command sequence, and [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L19-L29), which condenses every entry point into a single table.

Sources: [README.md](README.md#L195-L214), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L1-L17), [REPRODUCE.md](REPRODUCE.md#L1-L17)

## Package Identity: The `pyproject.toml` Contract

The install contract is strict and worth reading line by line. The package is named `vcdesign-ced` at version `0.3.1`, and it **requires Python 3.11 exactly** (`>=3.11,<3.12`) — this is why the quick start creates a `python3.11` virtual environment. Only NumPy is a hard dependency; everything else (PyTorch, scikit-learn, anndata, matplotlib, pytest) is split into *optional extras* you select at install time, so a CPU-only demo user never pulls a CUDA stack they do not need [pyproject.toml](pyproject.toml#L5-L18).

| Install extra | Contents | When you need it |
|---|---|---|
| *(base)* | `numpy` only | Almost nothing — always installed |
| `model` | scipy, torch | Training and CED runs |
| `data` | anndata, pandas, scikit-learn | Data pack building |
| `figures` | matplotlib, scipy | Plotting |
| `dev` | pytest | Running the protocol tests |

Two packaging settings define where Python looks for code: packages are discovered under `src/` matching the pattern `gene_open_inverse*` with namespaces enabled, and pytest's `testpaths` points at `src/gene_open_inverse` — which means a bare `python -m pytest -q` from the repository root automatically discovers every protocol test in every subpackage [pyproject.toml](pyproject.toml#L20-L30).

Sources: [pyproject.toml](pyproject.toml#L1-L30), [README.md](README.md#L79-L108)

## The Entry Point Catalog

An **entry point** is any command you can type at a shell to make something happen. This repository uses three styles: standalone scripts (`python examples/ced_demo.py`), module invocations (`python -m package.module`, which runs a file inside the installed package), and pytest (which walks every `test_protocol.py`). The full verified catalog:

| # | Task | Command | Where the code lives |
|---|---|---|---|
| 1 | Synthetic end-to-end check (no data download) | `python examples/ced_demo.py` | [examples/ced_demo.py](examples/ced_demo.py#L17-L48) |
| 2 | Run all protocol tests | `python -m pytest -q` | every `test_protocol.py` under `src/` |
| 3 | Train the final base scorer | `python -m gene_open_inverse.final_clean_model_v1.train --config configs/paper_run_v1.json --output outputs/final_clean_train --device cuda` | [train.py](src/gene_open_inverse/final_clean_model_v1/train.py#L42-L59) |
| 4 | Candidate Effect Distillation (Phases 1–6) | `python -m gene_open_inverse.candidate_effect_distillation_v1.run` | [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L1-L43) |
| 5 | Four-context data pack processing | `python -m gene_open_inverse.four_context_v1.build` | [build.py](src/gene_open_inverse/four_context_v1/build.py#L1-L12) |
| 6 | External-baseline result tables | `python -m gene_open_inverse.external_baselines_v1.tables` | [tables.py](src/gene_open_inverse/external_baselines_v1/tables.py#L1-L17) |
| 7 | Verify the downloaded data snapshot | `python tools/verify_processed_data.py --root .` | [verify_processed_data.py](tools/verify_processed_data.py#L19-L48) |
| 8 | Build a portable code package | `python tools/build_code_package.py` | [build_code_package.py](tools/build_code_package.py#L1-L53) |

> [!TIP]
> Every long-running entry point takes **explicit** `--config` and `--output` arguments, and the training stage refuses to overwrite an existing output directory (`mkdir(exist_ok=False)`). This is deliberate: paper runs must never silently clobber prior results, so always pass a fresh output path.

Entry points 1 and 2 are safe to run immediately after installation — the demo is fully synthetic and downloads no biological data, while the tests verify protocol contracts in-process [README.md](README.md#L79-L94). Entry points 3–6 operate on frozen research assets and belong to the reproduction pipeline documented in [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-contracts).

Sources: [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L19-L31), [REPRODUCE.md](REPRODUCE.md#L19-L39), [README.md](README.md#L187-L193)

## Source Tree Architecture: How the Packages Connect

All source lives in one installable namespace, `gene_open_inverse`, containing sixteen protocol-versioned subpackages. Version suffixes (`_v1`, `_v2`) are part of the architecture: a subpackage name pins a frozen protocol, so results citing `candidate_effect_distillation_v1` remain reproducible even if a `_v2` appears later. Six subpackages form the *application layer* (a stage of the pipeline), while the `model/` directory holds ten *component* subpackages (frozen knowledge features, encoders, samplers) shared across the application layer.

```mermaid
flowchart TD
    DEMO["examples/ced_demo.py<br/>(synthetic smoke test)"] --> CED
    TRAIN["python -m ...final_clean_model_v1.train<br/>(base scorer training)"] --> FCM
    RUN["python -m ...candidate_effect_distillation_v1.run<br/>(CED phases 1-6)"] --> CED
    BUILD["python -m ...four_context_v1.build<br/>(data pack processing)"] --> FC

    subgraph APP["Application layer — pipeline stages"]
        FCM["final_clean_model_v1<br/>train · select · lock · score"]
        CED["candidate_effect_distillation_v1<br/>basis · predictor · fuse"]
        FC["four_context_v1<br/>K562 / RPE1 / HepG2 / Jurkat"]
        EB["external_baselines_v1<br/>GEARS · CellNavi adapters"]
        OV["open_vocab_generalization_v1<br/>masking analyses"]
        REV["revision_v1<br/>post-review corrections"]
    end

    subgraph COMP["Component layer — shared frozen pieces"]
        M["model/<br/>10 versioned subpackages<br/>features · encoders · contracts"]
    end

    FCM --> M
    CED --> M
    FC --> M
    EB --> M
    OV --> M
```

Both key runners document their own guarantees in their module docstrings. The CED runner states that *no measured response of a scored candidate is ever an input*, and that its scoring ladder labels one deliberately non-deployable oracle row so the oracle gap can be split into scoring-rule error versus prediction error [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L1-L43). The training runner states it reuses the incumbent recipe *by construction* — importing the epoch function, sampler, and constants directly rather than reimplementing them — so exactly two things differ from the baseline model: the modality set and the removal of a learnable unknown token [train.py](src/gene_open_inverse/final_clean_model_v1/train.py#L1-L19).

Sources: [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L3-L17), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L1-L43), [train.py](src/gene_open_inverse/final_clean_model_v1/train.py#L1-L19)

## Inside the Key Subpackages: Module Map

Each application subpackage follows a recognizable internal pattern: a `contract.py` holding frozen constants, a `test_protocol.py` enforcing them, and one runnable module per stage. This table tells you which file to open for each concern:

| Subpackage | Purpose | Key modules |
|---|---|---|
| `candidate_effect_distillation_v1` | CED: response basis, effect predictor, score fusion | `basis.py`, `predictor.py`, `fuse.py`, `run.py` |
| `final_clean_model_v1` | Base scorer, checkpoint selection, locked evaluation | `train.py`, `select.py`, `lock.py`, `gcheck.py`, `scoring.py` |
| `four_context_v1` | K562/RPE1/HepG2/Jurkat data contracts + evaluation | `build.py`, `evaluate.py`, `contexts.py`, `smoke.py` |
| `external_baselines_v1` | Comparator adapters and reporting | `gears_fit.py`, `cellnavi_fit.py`, `tables.py`, `verify.py` |
| `open_vocab_generalization_v1` | Response masking and open-vocabulary analyses | analysis runners |
| `revision_v1` | Post-review correction: gene-grouped ridge selection | `grouped_fit.py`, `test_grouped_fit.py` |
| `model/` | Ten frozen component subpackages (features, encoders, samplers) | shared by all application packages |

The remaining subpackages (`evaluation_contract_v1`, `evidence_v1`, `external_context_v1`, `measurement_v2_quad`, `ppm_v1`, `rwed_v1`, `utility_gt_v2`, `action_conditioned_utility_v1`, `decision_consistent_effect_v1`) hold additional frozen protocol definitions consumed by the runners above — you rarely execute them directly, but runners import their constants constantly. A notable cross-cutting example: the fusion normalization option mentioned in the README is exposed as `four_context_v1.evaluate.fuse(base, effect, standardize_over=mask)`, callable as a module when you need non-default standardization [README.md](README.md#L124-L135).

> [!TIP]
> Reading order inside any subpackage: start with `contract.py` (what is frozen), then `test_protocol.py` (what must hold), and only then the runners. The tests double as executable specifications of the protocol.

Sources: [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L3-L17), [README.md](README.md#L195-L211)

## The Demo as a Guided Tour: `examples/ced_demo.py`

The synthetic demo is the fastest way to see the whole CED pipeline in ~48 lines, and its code reads as a map of the real package. It fabricates a low-rank latent space, derives responses and knowledge features from it, then walks the exact four stages the real system uses — making it the safest place to trace data flow before touching frozen assets:

```mermaid
flowchart LR
    A["Synthetic latent space<br/>80 candidates × 32 genes"] --> B["static_features<br/>STRING + MAPKG knowledge"]
    B --> C["randomized_basis<br/>response basis, rank 8"]
    C --> D["RidgePath<br/>knowledge → effect predictor"]
    D --> E["reconstruct + zero<br/>all-missing candidates → 0.0"]
    E --> F["goal cosine + row_z fusion<br/>rank top-B prefix"]
```

Note two details that matter later in the deep dives. First, the demo zeroes out effect scores for candidates missing *all* knowledge modalities (`effect[~features.present_any[train_count:]] = 0.0`) — the "frozen all-missing score" the README's protocol defines [ced_demo.py](examples/ced_demo.py#L29-L44). Second, the fused ranking uses `row_z` from `final_clean_model_v1.scoring`, showing that the base-scorer and CED packages share a scoring vocabulary rather than duplicating it [ced_demo.py](examples/ced_demo.py#L7-L8).

Sources: [examples/ced_demo.py](examples/ced_demo.py#L1-L49), [README.md](README.md#L110-L122)

## Configuration and Frozen Assets: `configs/paper_run_v1.json`

Every long-running entry point consumes a configuration file, and the paper run uses exactly one: `configs/paper_run_v1.json`. It is not a settings file in the usual sense — it is a *run contract* declaring which frozen bytes the run is allowed to read, structured in four blocks [paper_run_v1.json](configs/paper_run_v1.json#L1-L43):

| JSON block | Role | Example |
|---|---|---|
| `assets` | Relative paths to frozen inputs (responses, STRING, MAP-KG, knowledge arrays) | `"string": "inputs/string_features.npz"` |
| `checkpoints` | Named checkpoint registry with epoch and provenance rule | `"FINAL_CLEAN_EPOCH_008"` selected "for CLEAN_BASE and CLEAN_EFFECT" |
| `cached_scores` | Pre-computed comparator score arrays | `"FUNCTION_G_select"` |
| `data_manifest` + `selected_checkpoint_sha256` | Integrity anchors | SHA-256 `58da13d2…9484` |

The schema string `VCDESIGN_PAPER_RUN_V1` at the top follows the same versioning discipline as the subpackages: the config format itself is a frozen protocol. The companion `tools/verify_processed_data.py` closes the loop — it loads `DATA_MANIFEST.json`, validates the schema (`VCDESIGN_PROCESSED_DATA_V1`), rejects absolute paths, duplicates, and symlinks for safety, and checks every file's byte size and SHA-256 digest before printing a verified count [verify_processed_data.py](tools/verify_processed_data.py#L19-L48).

Sources: [configs/paper_run_v1.json](configs/paper_run_v1.json#L1-L43), [tools/verify_processed_data.py](tools/verify_processed_data.py#L1-L53), [README.md](README.md#L148-L162)

## Choosing Your Path Forward

You now hold the map. Based on where you are heading, the catalog suggests three routes. If you want to *run* things next, follow the verification pipeline in [Verifying the Frozen Data Release](4-verifying-the-frozen-data-release), then the full command sequence in [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-contracts). If you want to *understand the science* before touching the pipeline, read the task definition in [Problem Formulation: Finite-Budget Intervention Design](5-problem-formulation-finite-budget-intervention-design) and then the system-level view in [Architecture Overview](6-architecture-overview). If you already ran the demo and want to trace the CED internals you just executed, go directly to [Response Basis via Randomized SVD](7-response-basis-via-randomized-svd) and [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor).

| You want to… | Start here | Then |
|---|---|---|
| Run the frozen release | [Verifying the Frozen Data Release](4-verifying-the-frozen-data-release) | [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-contracts) |
| Understand the method | [Problem Formulation: Finite-Budget Intervention Design](5-problem-formulation-finite-budget-intervention-design) | [Architecture Overview](6-architecture-overview) |
| Deep-dive the CED code | [Response Basis via Randomized SVD](7-response-basis-via-randomized-svd) | [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor) |
| Learn the testing pattern you saw in every package | [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern) | [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls) |
