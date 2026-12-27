

This page documents the two mechanisms that make VCDesign results reproducible: the **four-stage reproduction procedure** defined in `REPRODUCE.md`, and the chain of **run contracts** — schema-pinned JSON configs and manifests — that every stage consumes and produces. The design goal is explicit throughout: outputs are never silently overwritten, every frozen input is hash-recorded, and the training recipe is reused by construction rather than re-created by hand.

Sources: [REPRODUCE.md](/REPRODUCE.md#L1-L17), [train.py](/src/gene_open_inverse/final_clean_model_v1/train.py#L1-L19)

## The Four-Stage Procedure at a Glance

`REPRODUCE.md` prescribes running every command from the repository root and warns up front that "the long-running stages refuse to overwrite an existing output directory" — the no-overwrite rule is a stated contract, not an implementation accident. The public procedure is: (1) install the package and verify the downloaded data snapshot, (2) run software checks, (3) train the primary base scorer under the frozen run config, and (4) inspect the manuscript that defines candidate pools, evaluation protocol, comparator settings, and reported results.

```mermaid
flowchart TD
    A["Stage 1a: pip install -e '.[model,data,dev]'"] --> B["Stage 1b: hf download Boom5426/VCDesign<br/>inputs/ checkpoints/ records/ DATA_MANIFEST.json"]
    B --> C{"tools/verify_processed_data.py --root .<br/>SHA-256 vs DATA_MANIFEST.json"}
    C -->|pass| D["Stage 2: examples/ced_demo.py<br/>then pytest -q"]
    C -->|fail| X1["Stop: snapshot integrity failure"]
    D --> E["Stage 3: final_clean_model_v1.train<br/>--config configs/paper_run_v1.json --device cuda"]
    E --> F["outputs/final_clean_train/<br/>epoch_*.pt + train_manifest.json"]
    F --> G["Stage 4: paper/VCDesign.pdf<br/>protocol + reported results"]
```

| Stage | Command | Gate / contract | Produced artifact |
|---|---|---|---|
| 1. Install + verify | `verify_processed_data.py --root .` | Schema `VCDESIGN_PROCESSED_DATA_V1`, per-file SHA-256 | Verified snapshot report |
| 2. Software checks | `ced_demo.py`, `pytest -q` | Test suite under `src/gene_open_inverse` | Pass/fail |
| 3. Train base scorer | `python3 -m gene_open_inverse.final_clean_model_v1.train` | Run contract `paper_run_v1.json` | Checkpoints + `train_manifest.json` |
| 4. Inspect paper | Read `paper/VCDesign.pdf` | Protocol definition of record | — |

Sources: [REPRODUCE.md](/REPRODUCE.md#L3-L46)

## Stage 1: Environment Pins and Snapshot Verification

The environment contract lives in `pyproject.toml`: Python is pinned to `>=3.11,<3.12`, the base dependency is `numpy>=1.26,<2`, and the extras referenced by the install command map to `model` (scipy/torch `>=2.4,<2.5`), `data` (anndata/pandas/scikit-learn), and `dev` (pytest). The pytest path is rooted at `src/gene_open_inverse`, so Stage 2 exercises exactly the shipped package tree.

Snapshot verification is a standalone 53-line tool with no project imports, which is deliberate: it must run before the package is even exercised. `verify_processed_data.py` reads `DATA_MANIFEST.json`, rejects any manifest whose `schema` is not `VCDESIGN_PROCESSED_DATA_V1`, and then for every entry enforces four properties — the path is relative and unique, the file exists and is not a symlink, the byte size matches, and the streaming SHA-256 matches. Failures are collected and reported as `FAIL <reason>` lines with a final `verified N/M` summary, and the process exits non-zero if anything failed.

| Verifier check | Failure message | Location |
|---|---|---|
| Manifest schema string | `unrecognized processed-data manifest schema` | [verify_processed_data.py](/tools/verify_processed_data.py#L26-L27) |
| Relative, unique path | `invalid or duplicate manifest path` | [verify_processed_data.py](/tools/verify_processed_data.py#L30-L34) |
| Regular file, no symlink | `missing or symlink` | [verify_processed_data.py](/tools/verify_processed_data.py#L36-L39) |
| Exact byte size | `size mismatch` | [verify_processed_data.py](/tools/verify_processed_data.py#L40-L42) |
| Streaming SHA-256 | `SHA-256 mismatch` | [verify_processed_data.py](/tools/verify_processed_data.py#L43-L44) |

Sources: [pyproject.toml](/pyproject.toml#L10-L18), [verify_processed_data.py](/tools/verify_processed_data.py#L19-L48), [REPRODUCE.md](/REPRODUCE.md#L8-L17)

## The Run Contract: `configs/paper_run_v1.json`

The file that Stage 3 passes via `--config` is a schema-versioned contract, `VCDESIGN_PAPER_RUN_V1`, with five sections: `assets` (twelve frozen inputs — freeze files, response caches, STRING/MAP-KG feature packs, candidate knowledge), `checkpoints` (three entries, each with a path, epoch, and a natural-language selection *rule* such as `"frozen GOKA final config endpoint"`), `cached_scores` (five precomputed comparator score arrays), `data_manifest` (pointer to the processed-data manifest), and `selected_checkpoint_sha256` (the SHA-256 of `checkpoints/final_clean_epoch_008.pt`, the frozen reference checkpoint that `REPRODUCE.md` says is recorded in both this config and the data manifest).

The loader is `AuditConfig` in `model/decision_alignment_v1/assets.py`, and its module docstring states the architectural rationale: every path lives in JSON rather than in code, so a run records exactly which frozen artifacts it read, and a different machine can be pointed at a different mirror without editing a module. `load()` validates that all twelve base asset names are present before constructing an immutable dataclass; `asset_arguments()` converts the asset map directly into loader keyword arguments; and `provenance()` returns the SHA-256 of every frozen input actually read — assets, cached scores, and checkpoints alike — for embedding in result records. This is the single seam through which the JSON contract enters the code.

| Config section | Contents | Loader access |
|---|---|---|
| `assets` | 12 frozen input paths (freeze, caches, features) | `asset_arguments()` → loader kwargs |
| `checkpoints` | Path + epoch + selection rule per checkpoint | `config.checkpoints[name]["path"]` |
| `cached_scores` | 5 comparator score arrays | `config.cached_scores` |
| `data_manifest` | Pointer to `DATA_MANIFEST.json` | Cross-link to Stage 1 |
| `selected_checkpoint_sha256` | Hash of the frozen reference checkpoint | Identity anchor |

Sources: [paper_run_v1.json](/configs/paper_run_v1.json#L1-L43), [assets.py](/src/gene_open_inverse/model/decision_alignment_v1/assets.py#L1-L63)

## Training Under Contract: Phase D

The training entry point `final_clean_model_v1/train.py` enforces the no-overwrite rule in its first lines — `output.mkdir(parents=True, exist_ok=False)` raises immediately if the output path exists, matching the `REPRODUCE.md` preamble. It then loads the run contract through `AuditConfig` and applies the frozen asset loader *exactly as frozen*, loading with all three modalities and dropping `TEXT` immediately afterwards, before any tensor exists. Three runtime guards assert contract compliance rather than trusting it: the modality dimensions must equal the strict legal set with no `TEXT`, `TEXT` must not appear in any training tensor, and the model must carry no parameter ending in `unknown_token`.

> [!TIP]
> The most important fidelity decision in the file is what it does *not* contain. The docstring states "the recipe is not reimplemented": `_epoch`, `_role_tensors`, `_seed`, `capture_branch_state`, and every hyperparameter constant are **imported** from the incumbent's `train_factorial` module. Optimizer, scheduler, loss, sampler, batch size, seed, and objective schedule are therefore identical by construction — a divergent copy of the recipe is impossible, not merely unlikely.

The run emits two artifact families, each schema-pinned. Every saved branch checkpoint carries schema `VCDESIGN_FINAL_CLEAN_MODEL_V1` with its epoch, objective, modality list, all-missing rule, and a per-checkpoint SHA-256 recorded into the manifest. The final `train_manifest.json` carries schema `VCDESIGN_FINAL_CLEAN_MODEL_V1_TRAIN` and records the method of record (`CANDIDATE_EFFECT_DISTILLATION_V1`), the full recipe with its import provenance (`"imported not reimplemented"`), modality dimensions, parameter count, per-epoch history including losses and gradient norms, per-checkpoint hashes, and a runtime block with UTC timestamp, Python and torch versions. Frozen constants for all of these fields — arms, fusion form, modality policy — come from `final_clean_model_v1/contract.py`, which is declared "frozen before training, not revisited" and includes the flag `NO_CONFIG_CHANGE_ALLOWED_AFTER_G_CHECK_ACCESS = True`.

Sources: [train.py](/src/gene_open_inverse/final_clean_model_v1/train.py#L42-L108), [contract.py](/src/gene_open_inverse/final_clean_model_v1/contract.py#L34-L61), [REPRODUCE.md](/REPRODUCE.md#L30-L39)

## The Contract Chain: Selection, Lock, and Locked Evaluation

Inside the package, the public Stage 3 is only the first of a four-phase chain, each phase a CLI entry point in `final_clean_model_v1`: **D** (train), **E** (checkpoint selection), **F** (pre-evaluation lock), **G** (locked evaluation). Phase E chooses one checkpoint per arm on `G_select` while "changing nothing else" — architecture, fusion, predictor, feature set, sampler, loss, and query gate are all fixed before it runs. Phase F is the pivot of the contract chain: `lock.py` hashes everything the locked evaluation will use *before* `G_check` is touched, writes the record once, and refuses to overwrite an existing lock — after this file exists, no configuration change is permitted.

```mermaid
flowchart LR
    C1["paper_run_v1.json<br/>VCDESIGN_PAPER_RUN_V1"] -->|"AuditConfig.load"| D["Phase D<br/>train.py"]
    D --> M1["train_manifest.json<br/>VCDESIGN_..._TRAIN"]
    D --> CK["epoch_*.pt<br/>VCDESIGN_FINAL_CLEAN_MODEL_V1"]
    M1 --> E["Phase E<br/>select.py — per-arm<br/>checkpoint on G_select"]
    CK --> E
    E --> SEL["selection record"]
    SEL --> F["Phase F<br/>lock.py"]
    F --> LOCK["lock record<br/>VCDESIGN_FINAL_LOCK_V1<br/>+ lock_sha256"]
    LOCK --> G["Phase G<br/>gcheck.py"]
    C1 --> G
    G --> OUT["VCDESIGN_FINAL_CLEAN_<br/>MODEL_V1_LOCKED_EVALUATION"]
```

The lock record (`VCDESIGN_FINAL_LOCK_V1`) is unusually thorough for a reproduction contract: it records the git commit (with a graceful `UNAVAILABLE` fallback since the release mirror is not a git checkout), a `code_digest` computed over every `.py` file in the four code packages the evaluation depends on, the `G_check_never_used_to_select` attestation block covering method, predictor, fusion, checkpoints, query gate, and feature contract, the frozen query-gate rule, the candidate feature contract, the effect-predictor configuration with the SHA-256 of the distillation artifact, the selected checkpoints per arm with their epochs, hashes, and selection scores, the planned evaluation metrics and bootstrap statistic, and the SHA-256 provenance of every frozen asset. Finally, the record's own serialization is hashed and written back as `lock_sha256`.

Phase G then *consumes* the lock rather than re-deriving any of it: it reads the ridge penalty and selected checkpoints directly from the lock record, re-loads each arm's checkpoint weights by the paths the lock names, and verifies the effect predictor by re-deriving scores and comparing against the saved distillation artifact — raising `RuntimeError` if the maximum absolute error exceeds `1e-3`. Access to `G_check` itself is mediated by `scoring.locked_check_arrays`, which refuses to run without an explicit acknowledgement string. The output record is `VCDESIGN_FINAL_CLEAN_MODEL_V1_LOCKED_EVALUATION`, and it embeds the `lock_sha256` so any result file can be traced back to its exact pre-evaluation configuration.

| Contract artifact | Schema string | Producer | Consumer |
|---|---|---|---|
| Run config | `VCDESIGN_PAPER_RUN_V1` | Authored, frozen | Phases D, E, F, G |
| Training manifest | `VCDESIGN_FINAL_CLEAN_MODEL_V1_TRAIN` | Phase D | Phase E, F |
| Checkpoint payload | `VCDESIGN_FINAL_CLEAN_MODEL_V1` | Phase D | Phase G |
| Selection record | per-arm entries | Phase E | Phase F |
| Pre-evaluation lock | `VCDESIGN_FINAL_LOCK_V1` | Phase F | Phase G (sole source of checkpoints + penalty) |
| Evaluation record | `VCDESIGN_FINAL_CLEAN_MODEL_V1_LOCKED_EVALUATION` | Phase G | Paper tables |
| Code release | `VCDESIGN_CODE_RELEASE_V1` | `build_code_package.py` | Package recipients |

Sources: [select.py](/src/gene_open_inverse/final_clean_model_v1/select.py#L1-L8), [lock.py](/src/gene_open_inverse/final_clean_model_v1/lock.py#L1-L140), [gcheck.py](/src/gene_open_inverse/final_clean_model_v1/gcheck.py#L1-L148)

## Immutability Invariants and the Portable Code Package

The no-overwrite rule is applied uniformly at every mutable boundary: training outputs (`exist_ok=False`), lock records ("the lock refuses to overwrite an existing lock record"), evaluation records ("the locked evaluation refuses to overwrite an existing record"), and package builds (`FileExistsError`, zip opened in exclusive `"x"` mode). A second, adjusted run therefore cannot quietly replace a first one — it must target a new path, leaving the original as evidence. This is the enforcement backbone that makes the schema chain above trustworthy rather than decorative.

> [!TIP]
> The lock's `code_digest` exists because a commit hash alone cannot identify the code that produced a result: the docstring notes the authoring checkout has uncommitted work, so hashing every source file of the four dependent packages — combined into one digest plus per-file SHA-256s — identifies the code *at freeze time* without changing repository state mid-freeze. When reproducing, compare your checkout's per-file hashes against the lock's `files` list.

The final contract artifact is the code package itself, built by `tools/build_code_package.py`. Its builder selects only source contracts (`configs/**/*.json`, `examples/**/*.py`, `src/**/*.py`), flattens `src/gene_open_inverse/` to a top-level `gene_open_inverse/`, rewrites path references for the flattened layout, and then audits every payload against three rule sets: forbidden directories (`checkpoints`, `inputs`, `outputs`, `records`, VCS caches), forbidden generated/data suffixes (`.h5ad`, `.npy`, `.pt`, …), and seven identity/machine-specific regexes covering author names, affiliations, repository URLs, emails, and home-directory paths — a violation in either a filename or file *content* aborts the build. Archive metadata is normalized for determinism: every member gets the fixed release-date timestamp, fixed `0644` permissions, and no extra fields; verification mode then rejects archive comments, duplicate paths, symlinks, unflattened `src/` trees, and any manifest mismatch. The `main()` routine builds, immediately verifies, and prints the archive's own SHA-256 — so a code package is a self-checking, identity-stripped snapshot of the exact logic that produced a run.

| Invariant | Enforcement | Location |
|---|---|---|
| No silent overwrite | `mkdir(exist_ok=False)`, `FileExistsError`, zip mode `"x"` | train, lock, gcheck, build tool |
| Contract completeness | 12 required asset names validated at load | `AuditConfig.load` |
| Recipe identity | Recipe imported, not reimplemented | `train.py` imports |
| Input identity | SHA-256 of every read asset in `provenance()` | `AuditConfig.provenance` |
| Code identity | `code_digest` over 4 packages + `lock_sha256` | `lock.py` |
| Predictior continuity | Re-derivation vs saved scores, tolerance `1e-3` | `gcheck.py` |
| Package purity | Forbidden paths/suffixes/identities, deterministic zip | `build_code_package.py` |

Sources: [lock.py](/src/gene_open_inverse/final_clean_model_v1/lock.py#L30-L61), [gcheck.py](/src/gene_open_inverse/final_clean_model_v1/gcheck.py#L79-L86), [build_code_package.py](/tools/build_code_package.py#L31-L53), [build_code_package.py](/tools/build_code_package.py#L91-L211), [train.py](/src/gene_open_inverse/final_clean_model_v1/train.py#L42-L46)

## Reading Progression

To go deeper on adjacent mechanisms referenced here: the frozen data snapshot and its manifest are covered in [Verifying the Frozen Data Release](4-verifying-the-frozen-data-release); how the Phase D checkpoint curve relates to the locked reference checkpoint is detailed in [Training Pipeline and Locked Checkpoints](12-training-pipeline-and-locked-checkpoints); the general contract-and-protocol testing style these manifests follow is described in [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern); the `G_check` firewall that Phase F's lock enforces is explained in [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls); and post-publication corrections to the frozen contracts are tracked in [Post-Review Corrections and Revision History](21-post-review-corrections-and-revision-history).
