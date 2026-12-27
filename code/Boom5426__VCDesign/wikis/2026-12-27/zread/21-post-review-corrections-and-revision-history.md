

This page documents the two defects that external review surfaced in the submitted VCDesign implementation, the dedicated module that corrects them, and the mechanism that guarantees the corrected code still reproduces the submitted numbers exactly. The corrections are not scattered edits across the tree: they are quarantined in one package, `revision_v1`, wired in as the new default while the submitted behavior remains one keyword away.

## Why Corrections Live in Their Own Module

The repository treats the submitted code as an immutable historical artifact and the revision as a first-class, testable layer. `revision_v1` declares itself as *"Corrections made during revision, kept separate from the submitted modules"*, and its only occupant, `grouped_fit`, replaces the ridge penalty selection of `four_context_v1.predictors` rather than editing it. The integration point is deliberately narrow: `four_context_v1.predictors.fit` uses the corrected selection by default and accepts `selection="frozen"` to reproduce the submitted selection exactly — and on the published pools the selected penalty is unchanged. The project structure map reflects this design, labeling `revision_v1` as the "gene-grouped ridge penalty selection (the default)".

This separation gives advanced developers three guarantees. First, a reviewer can diff corrected behavior against submitted behavior at the module boundary instead of hunting through edits. Second, the frozen reproduction path is a first-class API parameter, not a branch in version control. Third, the correction ships with its own protocol tests, so each defect has a named regression check.

Sources: [revision_v1/__init__.py](/src/gene_open_inverse/revision_v1/__init__.py#L1-L9), [predictors.py](/src/gene_open_inverse/four_context_v1/predictors.py#L129-L135), [PROJECT_STRUCTURE.md](/PROJECT_STRUCTURE.md#L11)

## Correction 1: Gene-Grouped Ridge Penalty Selection

The submitted selection had two structural leaks in multi-context pools. The penalty search cut cross-validation folds with `identity_folds` **over row indices**, but in a pooled atlas a gene owns one row per training context that measured it — so rows of one gene could sit on both sides of a fold, meaning the "held-out" rows were related by identity to rows used for training. Compounding this, the frozen fit built the response basis from **every row before the folds were cut**, so held-out responses shaped the very basis in which their own predictions were reconstructed. The single-context module this reused was written for a regime where each candidate contributes exactly one row — there the row-index fold *is* an identity fold — which is why the defect hid inside otherwise correct code.

`fit_grouped` changes **the selection only**. Folds are cut over gene identities via `grouped_folds`, which sorts identities before permuting so the assignment depends only on the identity set and the seed, never on row order; a hard assertion rejects any fold where an identity appears on both sides. Inside each fold, the basis is rebuilt from that fold's training rows alone via `cross_validate_grouped`. The final predictor is then built *exactly as the frozen path builds it* — basis on every row, the same weighted ridge path — so when the grouped selection lands on the frozen penalty, the two predictors are byte-identical.

```mermaid
flowchart TB
    subgraph FROZEN["Frozen selection — as submitted"]
        direction TB
        A1["Pool rows: gene G measured in contexts A, B, C"] --> B1["Folds cut over row indices<br/>(identity_folds)"]
        B1 --> C1["G's rows can land on both<br/>sides of a fold"]
        D1["One basis fit on EVERY row<br/>before folds are cut"] --> E1["Held-out responses shape the basis<br/>their own predictions reconstruct in"]
        C1 --> E1
    end
    subgraph GROUPED["Grouped selection — revision_v1.grouped_fit"]
        direction TB
        A2["Same pool rows"] --> B2["Folds cut over gene identities<br/>(sorted, then permuted by seed)"]
        B2 --> C2["Every row of G stays on one side"]
        D2["Basis refit from each fold's<br/>training rows only"] --> E2["Held-out rows never influence<br/>the fold's basis"]
        C2 --> D2
    end
    FROZEN -.->|"fit_grouped changes this layer only"| GROUPED
```

Sources: [grouped_fit.py](/src/gene_open_inverse/revision_v1/grouped_fit.py#L1-L19), [grouped_fit.py](/src/gene_open_inverse/revision_v1/grouped_fit.py#L28-L40), [grouped_fit.py](/src/gene_open_inverse/revision_v1/grouped_fit.py#L43-L81), [predictor.py](/src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L63-L70), [README.md](/README.md#L124-L128)

## The Grouped vs. Frozen Selection Contract

The dispatch contract is explicit and auditable at runtime. `fit` validates the `selection` string, forwards the grouped case to `fit_grouped`, and otherwise executes the frozen path — which stamps its cross-validation record with `"selection": "frozen"`, `"fold_unit": "row index (as submitted)"`, and `"basis": "fitted on every row before the folds are cut (as submitted)"`. The grouped record analogously stamps `"gene identity"` and `"refit on each fold's training rows"`, so every serialized selection record self-describes which path produced it. Whenever both paths land on the same penalty, the fitted predictor is identical and the difference lives entirely in the selection record's measured held-out cosine.

| Property | `selection="grouped"` (default, corrected) | `selection="frozen"` (as submitted) |
| :--- | :--- | :--- |
| Fold unit | Gene identity; every row of one gene on one side | Row index; a gene may straddle a fold |
| Basis during selection | Refit per fold from training rows only | Fit on every row before folds are cut |
| Final predictor construction | Identical to frozen: basis on all rows, same weighted ridge path | The reference construction |
| Record stamping | `selection="grouped"`, `fold_unit="gene identity"` | `selection="frozen"`, `fold_unit="row index (as submitted)"` |
| Reproduction role | Corrected selection, new results | Submitted numbers reproduce exactly |
| Selected penalty on published pools | Unchanged versus submitted | Reference value |

```mermaid
flowchart LR
    S["four_context_v1.predictors.fit(...)"] --> V{"selection = ?"}
    V -->|"grouped (default)"| G["revision_v1.grouped_fit.fit_grouped<br/>gene-grouped folds + fold-local basis"]
    V -->|"frozen"| F["row-index folds + whole-pool basis<br/>(submitted path, preserved verbatim)"]
    G --> P["EffectPredictor + cross_validation record<br/>stamped with selection / fold_unit / basis"]
    F --> P
```

> [!TIP]
> When auditing historical records from the frozen data release, read the `cross_validation.selection` field first: it is the definitive marker of which selection path produced any recorded `held_out_cosine`, since the fitted predictor itself may be indistinguishable when both paths agree on the penalty.

Sources: [predictors.py](/src/gene_open_inverse/four_context_v1/predictors.py#L129-L159), [grouped_fit.py](/src/gene_open_inverse/revision_v1/grouped_fit.py#L84-L119)

## Correction 2: Fusion Normalization and the `standardize_over` Option

The second reviewer-reported defect was a documentation defect rather than a code defect. The two fusion branches (base-scorer and predicted-effect) are standardized per query row over **every column they are given** — which, in the published runs, is the whole scored pool, not the evaluated subset of it. The code always did this; the submitted manuscript equation described it imprecisely, and the revision corrects the description. In `fuse`, the default `standardize_over=None` path returns exactly the function this replaced: `row_z(base) + beta * row_z(effect)`.

The revision also makes the normalization *controllable*: passing a boolean mask or integer index array as `standardize_over` standardizes both branches over the selected columns only, and returns `0.0` outside them — a design choice that matters, since zeroed columns must not be graded, and a ranking restricted to a subset therefore cannot depend on what lies outside it. The `_columns` helper enforces the contract: boolean masks must have one entry per column, integer indices must lie in `[0, width)`, and an empty selection is rejected.

| Aspect | Default (`standardize_over=None`) | Subset mode (`standardize_over=mask/indices`) |
| :--- | :--- | :--- |
| Standardization span | Every column given (whole scored pool in published runs) | Selected columns only |
| Columns outside selection | Normalized and scored | Returned as `0.0`; must not be graded |
| Equivalence | Exactly the function this replaced | New capability added during revision |
| Input validation | None needed | Mask width, index range, non-empty selection enforced by `_columns` |

Sources: [README.md](/README.md#L129-L131), [evaluate.py](/src/gene_open_inverse/four_context_v1/evaluate.py#L73-L104), [evaluate.py](/src/gene_open_inverse/four_context_v1/evaluate.py#L60-L71)

## Protocol Tests Hardened to Fail Under pytest

Alongside the two substance corrections, the revision hardened the test infrastructure. The protocol checks in `revision_v1`, `external_baselines_v1`, and `open_vocab_generalization_v1` previously reported failures only from their standalone runners; they now **fail their test under pytest** when the protocol does not hold. The mechanism is visible in `revision_v1.test_grouped_fit`: `check()` appends to a `RESULTS` ledger and raises `CheckFailed` (a subclass of `AssertionError`) on violation — pytest sees the assertion failure, while the standalone `main()` runner catches it, prints a `PASS`/`FAIL` ledger with details, and exits non-zero on any failure. A raised exception in a test is classified as a failure, not a skip.

The release expects the hardened suite to report `169 passed`, and the CPU-only verification environment is pinned via `requirements-cpu.txt` (the CPU build of PyTorch), both part of the revision's reproducibility tightening.

Sources: [README.md](/README.md#L133), [test_grouped_fit.py](/src/gene_open_inverse/revision_v1/test_grouped_fit.py#L23-L31), [test_grouped_fit.py](/src/gene_open_inverse/revision_v1/test_grouped_fit.py#L130-L144), [CODE_PACKAGE_README.md](/CODE_PACKAGE_README.md#L33-L40)

## Test Coverage That Names Each Failure Mode

The revision's test suite is engineered so that each test names a failure that would otherwise *look like a valid selection*. The synthetic pool generator mirrors the real atlas — most genes measured in two or three contexts — which is precisely the regime where the submitted leak manifests.

| Test | Named failure mode | Assertion |
| :--- | :--- | :--- |
| `test_folds_never_split_a_gene` | A fold that still splits one gene across train and held — the "fixed" selection would leak exactly as the submitted one did | Grouped fold overlap `== 0`; full coverage of rows; submitted-style overlap `> 0` on the same pool |
| `test_folds_ignore_row_order` | Assignment depending on row order rather than identity set | Permuting rows leaves every identity's fold assignment unchanged |
| `test_fold_basis_sees_training_rows_only` | A fold basis still fitted on every row — held-out responses would shape the space their own prediction is reconstructed in | Fold basis measurably differs from whole-pool basis; record stamps `fold_unit="gene identity"` and `basis="refit on each fold's training rows"` |
| `test_selection_switch_changes_only_the_search` | A selection switch that changes the fitted predictor rather than only the penalty search — a BU change would be misattributed to the correction | Grouped and frozen bases identical (`max diff == 0.0`), path predictions identical at a probe penalty, records stamped with distinct `selection`/`fold_unit` and matching key sets |

Sources: [test_grouped_fit.py](/src/gene_open_inverse/revision_v1/test_grouped_fit.py#L1-L8), [test_grouped_fit.py](/src/gene_open_inverse/revision_v1/test_grouped_fit.py#L64-L75), [test_grouped_fit.py](/src/gene_open_inverse/revision_v1/test_grouped_fit.py#L87-L102), [test_grouped_fit.py](/src/gene_open_inverse/revision_v1/test_grouped_fit.py#L105-L127)

## Revision History Summary

The README consolidates the revision into an auditable ledger: two reviewer-reported implementation defects, one infrastructure hardening, one environment pin, and one preserved snapshot of the submitted code for side-by-side comparison.

| # | Change | Type | Where it lives |
| :--- | :--- | :--- | :--- |
| 1 | Ridge penalty selection: gene-grouped folds + fold-local basis refit, replacing row-index folds and whole-pool basis | Reviewer-reported defect, corrected; new default | `revision_v1/grouped_fit.py`, wired via `predictors.fit(selection="grouped")` |
| 2 | Fusion normalization: manuscript equation corrected to match the code's whole-pool row-wise standardization; `standardize_over` subset option added | Reviewer-reported imprecision, documented + option added | `four_context_v1/evaluate.fuse` |
| 3 | Protocol checks in `revision_v1`, `external_baselines_v1`, `open_vocab_generalization_v1` now fail under pytest | Test infrastructure hardening | `*/test_protocol.py`, `test_grouped_fit.py` |
| 4 | `requirements-cpu.txt` installs the CPU build of PyTorch | Environment pin | `requirements-cpu.txt` |
| 5 | `release/VCDesign_ICLR2027_code/` preserved as the submitted code, unchanged, for version comparison | Historical snapshot | README statement on the frozen submission copy |

Sources: [README.md](/README.md#L124-L135)

> [!TIP]
> The strongest audit trail is pairwise: run the pipeline once with the default grouped selection and once with `selection="frozen"`, then diff the emitted `cross_validation` records. Identical predictors with differing `held_out_cosine` confirm the correction changed only the search; any divergence in the fitted predictor itself signals an integration regression the fourth test is designed to catch.

## Verification and Further Reading

To verify the revision locally, run `python -m pytest -q` (expect `169 passed`) after the standard install, or execute any protocol module standalone, e.g. `python -m gene_open_inverse.revision_v1.test_grouped_fit`, for the `PASS`/`FAIL` ledger with per-check details. For the mathematical context of what the corrected selection tunes — the response basis and the ridge map it calibrates — continue to [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor), and for how the corrected fusion feeds decisions see [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion). The multi-context pools that exposed the row-splitting defect are described in [Four-Context Data Packs](13-four-context-data-packs); the testing methodology these hardened protocols follow is covered in [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern); and the complete reproduction sequence, including the frozen-selection path for submitted numbers, is in [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-contracts).
