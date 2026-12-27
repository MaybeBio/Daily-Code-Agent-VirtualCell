

This page explains how VCDesign's final base scorer is trained, how checkpoints are captured along the training curve, and how they become *locked* — hashed into a pre-evaluation record that the final evaluation consumes read-only. Everything lives in one package, `src/gene_open_inverse/final_clean_model_v1/`, organized as a sequence of phases: **Phase D (train)**, **Phase E (select)**, **Phase F (lock)**, **Phase G (evaluate)**. The governing contract for the whole sequence is frozen in `contract.py` before any of it runs. The model architecture itself was covered in [Dual-Encoder Capability Model](11-dual-encoder-capability-model); here we treat training mechanics and checkpoint custody.

Sources: [train.py](src/gene_open_inverse/final_clean_model_v1/train.py#L1-L19), [contract.py](src/gene_open_inverse/final_clean_model_v1/contract.py#L1-L31), [REPRODUCE.md](REPRODUCE.md#L26-L39)

## The Phase D–G Pipeline at a Glance

The pipeline is a directed chain of scripts, each producing a JSON artifact that the next phase reads. Two structural rules hold throughout: every long-running stage **refuses to overwrite its own output**, and every artifact that crosses a phase boundary carries a **SHA-256 digest**. Checkpoints are only selected on the `G_select` split; the `G_check` split is sealed until the very last phase, which reads the lock and runs exactly once.

```mermaid
flowchart TD
    D["Phase D: train.py<br/>one network, one curve<br/>checkpoints for branch epochs"] --> M1[("train_manifest.json<br/>+ epoch_NNN.pt (sha256)")]
    M1 --> E["Phase E: select.py<br/>per-arm checkpoint choice on G_select"]
    E --> M2[("selection record<br/>epoch + sha256 per arm")]
    D2["candidate_effect_distillation_v1<br/>(upstream, frozen)"] -->|"ridge penalty +<br/>predicted_effect_G_select.npy"| E
    M2 --> F["Phase F: lock.py<br/>hash code, checkpoints, contract"]
    F --> M3[("VCDESIGN_FINAL_LOCK_V1<br/>self-hashed lock record")]
    M3 --> G["Phase G: gcheck.py<br/>the one locked evaluation<br/>reads lock, never writes over it"]
    G --> M4[("VCDESIGN_FINAL_CLEAN_MODEL_<br/>V1_LOCKED_EVALUATION")]
    style M3 fill:#f9f,stroke:#333
    style G fill:#ff9,stroke:#333
```

Sources: [train.py](src/gene_open_inverse/final_clean_model_v1/train.py#L42-L45), [select.py](src/gene_open_inverse/final_clean_model_v1/select.py#L57-L68), [lock.py](src/gene_open_inverse/final_clean_model_v1/lock.py#L57-L66), [gcheck.py](src/gene_open_inverse/final_clean_model_v1/gcheck.py#L58-L61)

## Phase D: Training by Import, Not Reimplementation

`train.py` does not contain its own training loop. The optimizer, scheduler, loss, sampler, batch size, seed, and objective schedule are **imported from the incumbent module** `global_objective_knowledge_attribution_v1.train_factorial`, so the recipe is "identical by construction rather than by inspection." This is the load-bearing design decision of the whole pipeline: if you want to claim the final model differs from an incumbent in exactly two ways, the strongest evidence is that the training code literally cannot differ anywhere else.

Exactly two things are changed relative to the incumbent, and both are asserted at runtime rather than assumed: the modality set is reduced to the strict legal pair (`STRING`, `MAPKG` — TEXT is loaded by the frozen loader only to be dropped immediately, before any tensor exists), and the capability encoder carries no learnable unknown token (a `RuntimeError` fires if any parameter name ends in `unknown_token`).

| Recipe constant | Value | Source | Role |
|---|---|---|---|
| `SEED` | `20260916` | [train_factorial.py](src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/train_factorial.py#L25-L26) | Python/NumPy/Torch/CUDA seeding |
| `LR` | `1e-4` | same | AdamW learning rate |
| `WEIGHT_DECAY` | `1e-4` | same | AdamW weight decay |
| `CLIP_NORM` | `1.0` | same | gradient clipping inside `_epoch` |
| `BATCH_SIZE` | `8` | same | batch size |
| `BASE_EPOCHS` / `FINAL_EPOCH` | `5` / `10` | same | PAIR→SET schedule boundaries |

Sources: [train.py](src/gene_open_inverse/final_clean_model_v1/train.py#L2-L16), [train.py](src/gene_open_inverse/final_clean_model_v1/train.py#L32-L35), [train.py](src/gene_open_inverse/final_clean_model_v1/train.py#L47-L61), [contract.py](src/gene_open_inverse/final_clean_model_v1/contract.py#L43-L52)

> [!TIP]
> Importing the training loop instead of copying it converts a documentation claim ("the recipe is identical") into a structural guarantee: any future edit to the incumbent's optimizer or scheduler automatically propagates — or breaks — the clean track. When reproducing experiments, this is the difference between *trusting* two codebases match and *knowing* they share one codebase.

## The Training Curve: PAIR→SET Schedule and Checkpoint Capture

Training runs one network for `FINAL_EPOCH = 10` epochs. Epochs 1–5 use the `PAIR` objective; epochs 6–10 switch to `SET`. This matters for checkpoint custody: **checkpoints are only captured for branch epochs** (6 onward), each one written as `epoch_NNN.pt` containing a complete determinism payload.

The capture function, imported from the incumbent, serializes far more than model weights: the optimizer state, the CUDA generator state, and the Python/NumPy/Torch/CUDA RNG states all at once. Any captured checkpoint can therefore resume or replay the exact stochastic trajectory of the training curve. Each checkpoint payload also embeds its own provenance — schema name, epoch, objective, modality list, and the all-missing rule — so a loose `.pt` file remains self-describing.

```mermaid
classDiagram
    class GlobalObjectiveKnowledgeAttributionModel {
        <<incumbent architecture>>
        +capability_encoder
        +encode_candidates()
        +encode_query()
        +score_embeddings()
    }
    class CleanCapabilityEncoder {
        <<the one correction>>
        -unknown_token (deleted)
        +forward() masked pooling
        all-missing candidates -> zero embedding
    }
    class CleanAttributionModel {
        +__init__(modality_dims)
        modality-restricted encoding: NotImplementedError
    }
    GlobalObjectiveKnowledgeAttributionModel <|-- CleanCapabilityEncoder
    GlobalObjectiveKnowledgeAttributionModel <|-- CleanAttributionModel
    CleanAttributionModel o-- CleanCapabilityEncoder
```

Both scoring arms of the final comparison come from this single training run. `CLEAN_BASE` is the raw score of this network; `CLEAN_EFFECT` is the same score fused with the frozen effect branch at `beta = 1`. Because both arms share every weight, `CLEAN_EFFECT − CLEAN_BASE` isolates the causal contribution of the effect branch and nothing else. The manifest records `read_G_check: False`, the full recipe, per-epoch loss history, parameter count, checkpoint paths with their SHA-256 values, and runtime provenance (Python and Torch versions).

Sources: [train.py](src/gene_open_inverse/final_clean_model_v1/train.py#L67-L87), [train_factorial.py](src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/train_factorial.py#L45-L54), [model.py](src/gene_open_inverse/final_clean_model_v1/model.py#L1-L8), [model.py](src/gene_open_inverse/final_clean_model_v1/model.py#L22-L55), [train.py](src/gene_open_inverse/final_clean_model_v1/train.py#L88-L108)

## Phase E: One Checkpoint per Arm, Selected on G_select

Selection is deliberately narrow. Architecture, fusion form, predictor penalty, feature set, sampler, loss, and query gate are all fixed before Phase E runs; the only decision permitted here is **which epoch of the single curve each arm uses**. The selection record states this explicitly: `what_may_change_here: "the checkpoint epoch of each arm, and nothing else"`.

The mechanism: every captured checkpoint is loaded in turn, scored on `G_select` under both scoring rules, and each arm independently keeps the epoch maximizing its median MBRU. Each selection stores the checkpoint path, its SHA-256, and the `G_select` MBRU median that justified it. `G_check` is never read.

Before any of this happens, Phase E performs a integrity check that becomes a running theme: the effect predictor is **rebuilt from `G_fit`** (rank-256 basis, the locked ridge penalty read from the distillation artifact) and verified against the frozen artifact `predicted_effect_G_select.npy`. If the maximum absolute difference exceeds `1e-3`, the run aborts. Recompute-then-verify means the downstream phases can re-derive the predictor themselves while *proving* they recovered the same one.

Sources: [select.py](src/gene_open_inverse/final_clean_model_v1/select.py#L2-L8), [select.py](src/gene_open_inverse/final_clean_model_v1/select.py#L57-L70), [select.py](src/gene_open_inverse/final_clean_model_v1/select.py#L83-L91), [select.py](src/gene_open_inverse/final_clean_model_v1/select.py#L115-L121)

## Phase F: Writing the Pre-Evaluation Lock

Phase F is where checkpoints stop being mutable. `lock.py` assembles a single JSON record — schema `VCDESIGN_FINAL_LOCK_V1` — that captures everything the locked evaluation will depend on, *before* `G_check` is touched. After this file exists, no configuration change is permitted. The record itself refuses to be overwritten (`RuntimeError` if the output path exists), and it ends by hashing its own payload into a `lock_sha256` field.

| Lock record section | Contents |
|---|---|
| `code_digest` | Per-file SHA-256 over every `.py` in the four packages (`final_clean_model_v1`, `candidate_effect_distillation_v1`, `utility_gt_v2`, `action_conditioned_utility_v1`) plus a combined digest |
| `git_commit` + `git_commit_note` | Commit hash, with an explicit note that `code_digest`, not the commit, identifies the code (the authoring checkout had uncommitted work) |
| `selected_checkpoints` | Per arm: epoch, checkpoint path, SHA-256, selecting metric (`G_select` MBRU median), and `selected_on: "G_select"` |
| `effect_predictor` | Basis rank/seed/centering, ridge penalty copied from the distillation cross-validation, and the SHA-256 of `predicted_effect_G_select.npy` |
| `architecture` | Class name, the one-difference description, parameter count, modality dimensions |
| `training_recipe` | Copied verbatim from the training manifest |
| `fusion` | `z_score_additive`, `beta = 1`, with the reason it was chosen before any `G_check` access |
| `G_check_never_used_to_select` | Per-component assertions (method, predictor, fusion, checkpoints, query gate) plus an honest note that earlier programme phases did read `G_check` |
| `evaluation` | Primary and guardrail metrics, the bootstrap statistic, the row roster, and the primary comparison |

The hashing rule is deliberate: every selected checkpoint's SHA-256 is read from the Phase E selection record and copied into the lock, so the evaluation phase consumes hashes rather than raw files, and any byte-level drift between selection and evaluation is detectable.

Sources: [lock.py](src/gene_open_inverse/final_clean_model_v1/lock.py#L2-L27), [lock.py](src/gene_open_inverse/final_clean_model_v1/lock.py#L30-L46), [lock.py](src/gene_open_inverse/final_clean_model_v1/lock.py#L57-L66), [lock.py](src/gene_open_inverse/final_clean_model_v1/lock.py#L79-L104), [lock.py](src/gene_open_inverse/final_clean_model_v1/lock.py#L115-L139)

> [!TIP]
> The code digest exists because a commit hash under-identifies the code: the comment explains the authoring checkout had uncommitted work, so hashing the working-tree files of exactly the four packages the evaluation imports is the only faithful identifier. If you adapt this pattern, hash the *imported* packages, not the whole repository — the lock should identify what the result actually depends on.

## Phase G: The Lock as a Read-Only Contract

`gcheck.py` is the only module in the repository that reaches the `G_check` split, and it does so through `locked_check_arrays`, which requires the caller to pass the explicit acknowledgement string `I_AM_PERFORMING_THE_ONE_LOCKED_FINAL_EVALUATION` — anything else raises `PermissionError`. The function's docstring describes it as "deliberately awkward to call." It refuses to overwrite its own output, so a second, adjusted evaluation run cannot quietly replace the first.

The evaluation reads its ridge penalty and both arm checkpoints *from the lock record* — it does not re-derive them. The effect predictor is rebuilt once more from `G_fit` and again verified against the locked artifact before anything is scored. The released paper run pins one shared checkpoint: `configs/paper_run_v1.json` names `checkpoints/final_clean_epoch_008.pt` (epoch 8) with rule `"selected for CLEAN_BASE and CLEAN_EFFECT"` and fixes its SHA-256 in the top-level `selected_checkpoint_sha256` field. Note the mechanism versus the outcome: the selection protocol *permits* per-arm epochs, while in the released run both arms selected the same epoch 8 checkpoint.

```mermaid
flowchart LR
    L[("lock record<br/>VCDESIGN_FINAL_LOCK_V1")] -->|"ridge_penalty"| P["FrozenEffectPredictor<br/>rebuilt from G_fit"]
    L -->|"selected_checkpoints<br/>[arm].checkpoint + sha256"| C["CleanAttributionModel<br/>load_state_dict strict=True"]
    P --> V{"verify_against<br/>max abs error ≤ 1e-3?"}
    V -->|pass| S["score rows on G_check"]
    V -->|fail| X["RuntimeError: not the locked one"]
    A["ACKNOWLEDGEMENT string"] -->|"required"| GA["locked_check_arrays()<br/>the only G_check accessor"]
    GA --> S
```

The naming is itself part of the contract: the constant `EVALUATION_SPLIT_NAME` is `"locked final evaluation split"` and `EVALUATION_SPLIT_MUST_NOT_BE_CALLED` is `"untouched blind test"` — because earlier phases of the wider programme did read `G_check`, the assertion is narrowly about *this phase's* selections, and the vocabulary is frozen to match. The full firewall architecture around this split is analyzed in [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls).

Sources: [scoring.py](src/gene_open_inverse/final_clean_model_v1/scoring.py#L25-L70), [gcheck.py](src/gene_open_inverse/final_clean_model_v1/gcheck.py#L2-L17), [gcheck.py](src/gene_open_inverse/final_clean_model_v1/gcheck.py#L79-L117), [paper_run_v1.json](configs/paper_run_v1.json#L17-L42)

## Enforcing the Lock with Protocol Tests

The lock discipline is not just convention — `test_protocol.py` pins it as executable assertions. The tests run under the shared contract-and-protocol testing pattern described in [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern).

| Test | What it pins |
|---|---|
| No learnable unknown token | No parameter name ends in `unknown_token`; encoder is the clean one ([test_protocol.py](src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L16-L21)) |
| All-missing neutrality | Candidates with no legal modality score exactly zero against every query ([test_protocol.py](src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L24-L41)) |
| Acknowledgement gate | Wrong acknowledgement strings (empty, `"yes"`, lowercase copy) all raise `PermissionError` ([test_protocol.py](src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L54-L60)) |
| Frozen loader still seals `G_check` | Source of `GlobalAttributionAssets.role_arrays` still contains the refusal for non-`G_fit`/`G_select` callers ([test_protocol.py](src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L63-L71)) |
| Fusion has no fitted coefficient | `z_score_additive`, `beta = 1.0`, selected before `G_check`, "Not selected on performance" ([test_protocol.py](src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L74-L83)) |
| Honest split naming | `locked final evaluation split` / not `untouched blind test`; no config change after `G_check` access ([test_protocol.py](src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L102-L105)) |

Sources: [test_protocol.py](src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L1-L14)

## Reproducing the Pipeline and the Released Checkpoint

To retrain from scratch, the reproduction guide runs Phase D directly: `python3 -m gene_open_inverse.final_clean_model_v1.train --config configs/paper_run_v1.json --output outputs/final_clean_train --device cuda`, which writes the checkpoint curve plus `train_manifest.json`. Alternatively, the frozen reference checkpoint `checkpoints/final_clean_epoch_008.pt` is downloadable from the release (its SHA-256 appears in both the config and `DATA_MANIFEST.json`), so downstream phases can run without retraining at all. The end-to-end reproduction procedure, including data verification and environment setup, is documented in [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-contracts).

Sources: [REPRODUCE.md](REPRODUCE.md#L26-L39), [paper_run_v1.json](configs/paper_run_v1.json#L28-L42)

## Where to Go Next

- **Upstream**: how the frozen effect branch that Phase E verifies and Phase G fuses was produced — [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion)
- **Downstream**: what the four-context data packs and role splits (`G_fit` / `G_select` / `G_check`) actually are — [Four-Context Data Packs](13-four-context-data-packs)
- **Deep context**: why the acknowledgement-gated accessor exists and how evaluation firewalls are structured — [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls)