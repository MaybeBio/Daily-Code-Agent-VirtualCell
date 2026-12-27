

PRIMO ships one benchmark protocol as **two independent codebases**: the installable `primomics` package (`src/primomics/`, the `primo` CLI) and the standalone Gradio leaderboard (`space/`). This page explains why they are duplicated rather than shared, exactly which surfaces are mirrored, how a shared test suite verifies cross-boundary contracts, and which differences are deliberate. Parity here does not mean "same code" — it means a score computed locally by the CLI is the score the leaderboard would publish for the same embedding, on the same pinned data.

## One Benchmark, Two Codebases

The duplication is forced by the deployment target, not by accident. A Hugging Face Space installs only what `space/requirements.txt` lists — numpy, pandas, scikit-learn, scipy, pyyaml, huggingface_hub — and it contains **no dependency on `primomics`** at all. The Space's evaluator states the contract explicitly: it "imports only `scoring.py`, `versions.py` and the packages of `requirements.txt`, so it runs unchanged inside a public Hugging Face Space", reading every input at the commit that `versions.py` pins for the current board version.

Sources: [space/requirements.txt](space/requirements.txt#L1-L10), [space/evaluator.py](space/evaluator.py#L19-L23)

The package, by contrast, is a structured library: `evaluate.py` delegates to `metrics.py`, `probe.py`, `submission.py` and `errors.py`, and `cli.py` composes them into `primo download / evaluate / submit`. The Space collapses the same responsibilities into fewer, self-contained files so its runtime footprint stays flat.

```mermaid
flowchart TB
    subgraph PKG["src/primomics — installable package (PyPI: primomics)"]
        CLI[cli.py: primo download / evaluate / submit] --> EVAL[evaluate.py]
        EVAL --> MET[metrics.py]
        EVAL --> PROBE[probe.py]
        EVAL --> SUB[submission.py]
        DATA[data.py<br/>DATA_REVISION pin + primo-lock.json]
    end
    subgraph SPACE["space/ — standalone HF Space (Gradio)"]
        APP[app.py / submit_api.py] --> SEV[evaluator.py<br/>submission + probe + harness inlined]
        SEV --> SSC[scoring.py<br/>= metrics.py + sort_key]
        SEV --> SVER[versions.py + versions.yaml<br/>board version pins]
        SEV --> SBO[boards.py / leaderboard.py / results.py]
    end
    HUB1[(Hub: PRIMOmics/primo<br/>data @ 4b5aaaf9…)] -.same commit.-> DATA
    HUB1 -.same commit.-> SEV
    HUB2[(Hub: primo-labels<br/>private labels @ pin)] -.-> SEV
    HUB3[(Hub: primo-results<br/>reference + ledger @ pin)] -.-> SEV
    TESTS[tests/ — one pytest run<br/>pythonpath = space, scripts] -.importspace modules.-> SPACE
    TESTS -.import package.-> PKG
```

Sources: [src/primomics/evaluate.py](src/primomics/evaluate.py#L24-L39), [src/primomics/cli.py](src/primomics/cli.py#L1-L11), [space/evaluator.py](space/evaluator.py#L45-L55), [pyproject.toml](pyproject.toml#L56-L59)

## The Mirror Surface: What Is Duplicated Deliberately

The two codebases carry a set of **identical copies** of everything that determines a score. The metric layer is the clearest case: `space/scoring.py` reproduces `src/primomics/metrics.py` function-for-function — `compute_auroc` (with its transfer-split column-drop and renormalization), `compute_pearson`, the deterministic `_average_ranks`, both Spearman variants, the `METRICS` registry, the frozen `TaskScore` dataclass, and `category_means` — down to matching docstrings.

Sources: [space/scoring.py](space/scoring.py#L30-L154), [src/primomics/metrics.py](src/primomics/metrics.py#L15-L139)

The same holds for the numeric protocol constants that make a fold reproducible: column names (`SUBJECT_ID`, `TASK_ID`, `FOLD`, `PAIR_ID`, `PERTURBATION`, `RESIDUAL_SPEARMAN`, `CENTERED_SPEARMAN`), the `MODALITIES` slug map, the `EMBEDDING`/`GENE_SPACE` representations, `MIN_CV_SUBJECTS = 30`, the parallelism thresholds, fetch retry policy, the NPZ key aliases, and even the user-facing `NOT_NPZ` error string. The probe hyperparameters — the ridge grid `logspace(-6, 6, 25)`, the logistic `logspace(-6, 6, 13)`, `INNER_CV = 5`, `LOGREG_TOL = 1e-3`, `RANDOM_STATE = 0` — appear identically in `probe.py` and inlined at the top of the Space evaluator, alongside a `CHECKPOINT_PROTOCOL` fingerprint naming the scoring protocol.

Sources: [src/primomics/evaluate.py](src/primomics/evaluate.py#L41-L66), [space/evaluator.py](space/evaluator.py#L57-L110), [src/primomics/probe.py](src/primomics/probe.py#L15-L21), [space/evaluator.py](space/evaluator.py#L87-L98)

Error semantics are mirrored too, because they decide who pays for a failure: both sides raise `SubmissionError` for a bad submission and `EvaluatorError` for a failure "on our side", and both define the same `TaskOutcome` and `PerturbationTargets` dataclasses. Submission parsing (including NPZ handling and `norm_id`-style id normalization) and the board core — a frozen `Board` over a `frozenset` of normalized task ids, modality as the wall, therapeutic area and category slices — are likewise duplicated with the same invariants.

Sources: [space/evaluator.py](space/evaluator.py#L113-L143), [src/primomics/evaluate.py](src/primomics/evaluate.py#L71-L88), [src/primomics/submission.py](src/primomics/submission.py#L14-L42), [space/evaluator.py](space/evaluator.py#L107-L110), [src/primomics/boards.py](src/primomics/boards.py#L39-L68), [space/boards.py](space/boards.py#L184-L199)

| Parity surface | Package | Space | Invariant |
|---|---|---|---|
| Metric functions + `TaskScore` | `metrics.py` | `scoring.py` | Identical implementations |
| Probe hyperparameters | `probe.py` | inlined in `evaluator.py` | Same grids, CV counts, tolerance, seed |
| Protocol constants | `evaluate.py` header | `evaluator.py` header | Same thresholds, column names, representations |
| Error taxonomy | `errors.py` | inlined classes | `SubmissionError` vs `EvaluatorError` split |
| Submission reading | `submission.py` | inlined in `evaluator.py` | Same formats, NPZ keys, `norm_id` |
| Board construction | `boards.py` | `boards.py` | Frozen `Board`, normalized task-id frozensets |

Sources: [space/scoring.py](space/scoring.py#L115-L172), [space/evaluator.py](space/evaluator.py#L87-L123), [src/primomics/probe.py](src/primomics/probe.py#L15-L21)

> [!TIP]
> When editing any of these mirrored surfaces, treat the counterpart file as part of the same change: the mirror has no runtime link, so a one-sided edit compiles, lints, and passes its own test suite — and only surfaces as a score discrepancy at review or release time.

## The Parity Anchor: Pinned Hub Revisions and Version Coupling

Code parity alone would not guarantee equal scores, because both sides read live Hub repositories. The anchor is **commit pinning in both directions**. `space/versions.yaml` defines board version `0.1` (release `v0.1.0`) and pins three commits: `data` for the public data repo, `labels` for the private labels repo, and `reference` for the results repo. The package pins the *same data commit* as the constant `DATA_REVISION = "4b5aaaf9225bfaec61565c8c17232652845bb07f"` in `data.py` — byte-for-byte the `data:` field of version 0.1 — so `primo download` fetches "the commit that the leaderboard scores", and every downloaded file's hash is recorded in `primo-lock.json` for traceability.

Sources: [space/versions.yaml](space/versions.yaml#L1-L10), [src/primomics/data.py](src/primomics/data.py#L4-L9), [src/primomics/data.py](src/primomics/data.py#L46-L54)

Pin updates are coupled to releases: `versions.py` documents that "version `0.1` is scored by the `v0.1.x` releases", and the package currently builds as `0.1.10.dev0`, matching that scheme. `tests/test_package.py` closes the loop by asserting the installed package's `__version__` equals the version in `pyproject.toml`, so a published wheel cannot silently drift from its declared release. For end users, the README turns this into an operating rule: `main` can change scores; stable scores come from checking out a release tag before `uv sync`, because "before version 1.0, scores can change from one minor version to the next".

Sources: [space/versions.py](space/versions.py#L1-L11), [pyproject.toml](pyproject.toml#L3-L8), [tests/test_package.py](tests/test_package.py#L9-L12), [README.md](README.md#L23), [README.md](README.md#L74-L77)

> [!TIP]
> The single most parity-critical edit in the repo is the `data:` commit in `space/versions.yaml` — it must land in the same release as the new `DATA_REVISION` in `src/primomics/data.py`. There is no automated diff between the two; the coupling is enforced by the release discipline, not by tooling.

## Parity Verification Inside One Test Suite

Duplication plus pinning still leaves room for drift, so the repo verifies parity with a **single pytest configuration spanning both codebases**. `pyproject.toml` sets `testpaths = ["tests"]` with `pythonpath = ["space", "scripts"]`, which makes the Space's modules and the baselines script importable by the package's own test suite. The Space additionally keeps a dedicated offline unit suite (`space_tests/`) with fixtures that need "no network, no Gradio", and both trees are linted by the same ruff run (with Space-specific rule exemptions declared centrally).

Sources: [pyproject.toml](pyproject.toml#L56-L59), [pyproject.toml](pyproject.toml#L43-L54), [space_tests/conftest.py](space_tests/conftest.py#L1-L8)

The cross-boundary tests are where parity is actually asserted. `tests/test_quickstart.py` imports `quickstart` and `versions` from the Space alongside `primomics.data` from the package, then checks two contracts: the Space's quickstart embedding builder emits exactly the sample ids `primomics.data.sample_ids` expects, and `quickstart.download` fetches the manifest *and* the files at `CURRENT.data` — the board version's pinned commit — no more, no less.

Sources: [tests/test_quickstart.py](tests/test_quickstart.py#L1-L42)

The baselines script gets the same treatment from the other direction: `tests/test_baselines.py` imports the script and the package's `data` and `errors` modules together, and pins the HVG embedding to golden reference values "from the code that built the published HVG-1200 baseline", so a refactor that changes baseline numerics anywhere fails immediately rather than at the next leaderboard refresh.

Sources: [tests/test_baselines.py](tests/test_baselines.py#L13-L27), [tests/test_baselines.py](tests/test_baselines.py#L79-L98)

```mermaid
flowchart LR
    A[tests/ package suite] -->|imports via pythonpath| B["space/quickstart.py, space/versions.py"]
    A -->|imports| C[scripts/baselines.py]
    A -->|imports| D[primomics.*]
    B --> E{Contract checks}
    C --> E
    D --> E
    E --> F1["quickstart ids == data.sample_ids"]
    E --> F2["download revision == versions.yaml current.data"]
    E --> F3["HVG values == published-baseline reference"]
    F1 & F2 & F3 --> G[Parity holds]
```

## Deliberate Divergence: Where the Two Legitimately Differ

Parity is scoped to *scoring*, not to features. Each side extends the shared core for its own audience, and those extensions never feed back into a score. The Space's `scoring.py` adds `sort_key`, the one sanctioned cross-metric average that gives a board a single order — with nothing finite sorting last (`-inf`) so a constant embedding cannot outrank a merely bad one. The Space's `boards.py` layers visitor-facing concerns onto the shared slicing logic: slugs, short codes, blurbs, cohort/patient/disease counting per cohort, and `OPEN_BOARDS` declaring uncovered slices.

Sources: [space/scoring.py](space/scoring.py#L157-L172), [space/boards.py](space/boards.py#L14-L23), [space/boards.py](space/boards.py#L111-L171)

Conversely, the package owns everything a submitter needs and the Space doesn't: the CLI with exit-code discipline, Hub download with lockfile tracing, and the submit client that talks to the Space's API. The Space owns the server side — versions, results ledger, submission API, rescore tooling — which the package only addresses as a client. Dependency policy diverges on purpose too: the Space pins exact versions (`scikit-learn==1.9.1`, matching the package's `>=1.9,<1.10` range), while the package ranges freely and locks via `uv.lock`; the sdist ships only `src/primomics`, never the Space.

Sources: [src/primomics/cli.py](src/primomics/cli.py#L6-L11), [space/requirements.txt](space/requirements.txt#L5-L8), [pyproject.toml](pyproject.toml#L18-L20), [pyproject.toml](pyproject.toml#L37-L38), [space/rescore.py](space/rescore.py#L43-L82)

| Dimension | Package (`src/primomics`) | Space (`space/`) |
|---|---|---|
| Shared core | Mirrored: metrics, probe, constants, errors, submission reading | Mirrored: identical copies |
| Extensions | CLI, lockfile download, submit client | `sort_key`, board display layer, `versions.py`, results ledger, rescore |
| Dependencies | Ranges + `uv.lock` | Exact pins in `requirements.txt` |
| Tests | `tests/` (also imports Space modules) | `space_tests/` (offline, no Gradio) |
| Distribution | sdist/wheel: `src/primomics` only | Space runtime: local files only |

Sources: [pyproject.toml](pyproject.toml#L9-L20), [space_tests/conftest.py](space_tests/conftest.py#L1-L8)

## The Change Protocol: How Parity Survives a Benchmark Update

When the benchmark itself changes, parity is preserved by moving **both consumers to new pins simultaneously**, then migrating the historical scores. A new board version opens in `versions.yaml` with fresh `data`/`labels`/`reference` commits; a package release `v0.x.y` ships the matching `DATA_REVISION`; the Space's `rescore.py` then re-scores every live entry from the previous version at the current pins — from archived embedding files, keeping the original submission timestamps — so nobody must resubmit, and a failed entry halts the run before anything publishes. Until that migration completes, a version boundary is the one moment where the two codebases deliberately score against *different* commits, and the version numbering on the leaderboard makes that window visible.

```mermaid
flowchart TD
    A[Change benchmark data or protocol] --> B[Open new board version in versions.yaml<br/>pin new data / labels / reference commits]
    B --> C[Release package v0.x.y with matching DATA_REVISION]
    C --> D[Deploy Space: new version board starts empty]
    D --> E[rescore.py: re-score live entries from previous version<br/>at the current pins, from archived submissions]
    E --> F{All held tasks scored?}
    F -->|yes| G[Publish migrated rows under new version]
    F -->|no| H[Stop before publishing<br/>rerun with --models to keep entries]
    G --> I[Package users and Space scores aligned again]
```

Sources: [space/versions.py](space/versions.py#L1-L11), [space/rescore.py](space/rescore.py#L1-L32), [README.md](README.md#L74-L77)

In short: the mirror surface carries the scoring protocol, the pinned commits carry the data identity, one pytest run carries the contracts, and the version/release protocol carries history across boundaries. Verified parity on all four axes is what lets a local `primo evaluate` and a leaderboard row be read as the same number.

## Reading Onward

Continue the Deep Dive with the adjacent pages: the deployment rationale lives in [Package and Space Code Split](7-package-and-space-code-split), the mirrored probe math in [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol), the lockfile and hash machinery in [Lockfiles, Hashes, and Pinned Revisions](16-lockfiles-hashes-and-pinned-revisions), the test layout in [Testing Strategy for Package and Space](24-testing-strategy-for-package-and-space), and the Space-side ledger and version lifecycle in [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning). For the baseline generator whose numerics are parity-pinned, see [HVG and PCA Baselines](18-hvg-and-pca-baselines).