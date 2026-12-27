

This page explains how the `primo-eval` repository verifies two distinct codebases — the installable `primomics` package under `src/primomics/` and the Hugging Face leaderboard under `space/` — with two deliberately separate pytest suites. Because scores must stay comparable over time, the strategy is built around three ideas: **hermetic fixtures** instead of networks, **pinned reference scores** instead of loose tolerances, and **cross-suite contract tests** that hold the two scorers to identical behavior. The material here builds on the [Package and Space Code Split](7-package-and-space-code-split) and prepares you for [Code Parity Between Package and Space](25-code-parity-between-package-and-space).

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L1-L5), [AGENTS.md](AGENTS.md#L1-L4)

## Two Suites, One Benchmark Contract

The repository contains two parallel test suites, and their separation is enforced by configuration rather than convention. `pyproject.toml` sets `testpaths = ["tests"]`, so a bare `pytest` invocation only discovers package tests, while `space_tests/` must be invoked explicitly. The two suites also run under different dependency sets: package tests run inside the project's own environment (`uv sync` then `uv run pytest`), whereas Space tests run with `uv run --isolated --no-project --python 3.13 --with-requirements space/requirements.txt --with "gradio[oauth]==6.30.0"` — an environment that mirrors what the Hugging Face Space actually executes, deliberately excluding the package itself.

Sources: [pyproject.toml](pyproject.toml#L56-L58), [CONTRIBUTING.md](CONTRIBUTING.md#L22-L33), [AGENTS.md](AGENTS.md#L8-L21)

| Dimension | Package suite (`tests/`) | Space suite (`space_tests/`) |
|---|---|---|
| Code under test | `src/primomics/` (13 modules) | `space/` (10 modules) |
| Command | `uv run pytest` | `uv run --isolated --no-project --python 3.13 ... pytest space_tests` |
| Dependencies | Project `dev` group (pytest, ruff) | Space's `requirements.txt` + `gradio[oauth]==6.30.0` |
| Python | Project requirement (≥3.12) | 3.13 (the Space runtime) |
| File-per-module rule | Yes | Yes |
| Network | Never — `FakeHub` / `FakeSpace` fakes | Never — "no network, no Gradio" fixtures |

Sources: [pyproject.toml](pyproject.toml#L56-L58), [CONTRIBUTING.md](CONTRIBUTING.md#L22-L31), [AGENTS.md](AGENTS.md#L29), [AGENTS.md](AGENTS.md#L35), [space_tests/conftest.py](space_tests/conftest.py#L1-L8)

The two suites are not hermetically sealed from each other's *source*, only from each other's *dependencies*. The pytest config adds `pythonpath = ["space", "scripts"]`, which lets package tests import Space modules directly — and, more remarkably, lets the Space suite read package source as text. This bridge is the foundation of every cross-suite pattern described below.

> [!TIP]
> The `--isolated --no-project` flags in the Space test command are load-bearing: they prevent uv from installing `primomics`, guaranteeing the Space suite can never accidentally depend on package code. Combined with `pythonpath = ["space"]`, the Space suite sees only `space/*.py` plus the pinned Gradio stack — a faithful simulation of deployment.

Sources: [pyproject.toml](pyproject.toml#L56-L58), [CONTRIBUTING.md](CONTRIBUTING.md#L22-L31)

```mermaid
flowchart TB
    subgraph pkg["Package suite — tests/ (project env)"]
        PC["tests/conftest.py<br/>FakeHub · FakeSpace · local_data"]
        PT["13 test modules<br/>one per src module"]
    end
    subgraph src["src/primomics/"]
        DATA["data.py · evaluate.py · probe.py<br/>submit.py · cli.py"]
    end
    subgraph sp["space/ leaderboard"]
        APP["app.py · evaluator.py<br/>scoring.py · submit_api.py"]
    end
    subgraph spt["Space suite — space_tests/ (isolated env)"]
        SC["space_tests/conftest.py<br/>REGISTRY · boards · results"]
        ST["10 test modules<br/>one per space module"]
    end
    PC -->|"monkeypatches HfApi / Client"| DATA
    PT --> DATA
    SC --> ST
    ST --> APP
    PT -.->|"pythonpath bridge:<br/>quickstart & versions"| APP
    ST -.->|"AST-parses submit.py source"| DATA
    PT -.->|"same reference scores"| APP
```

The diagram's solid arrows are runtime fixture wiring; the dashed arrows are the three cross-boundary mechanisms — the `pythonpath` bridge, source-level contract parsing, and shared reference-score expectations. All three are examined in detail in later sections.

Sources: [pyproject.toml](pyproject.toml#L56-L58), [space_tests/test_submit_api.py](space_tests/test_submit_api.py#L31-L60), [tests/test_quickstart.py](tests/test_quickstart.py#L1-L7)

## Fixture Foundations: Fakes Instead of Networks

The package suite's `conftest.py` is built around one central object: `FakeHub`, a class that stands in for Hugging Face Hub infrastructure. It serves a synthetic file tree at any requested commit, reports LFS metadata for `.h5ad` files, records every revision it is asked for, and implements `hf_hub_download` and `snapshot_download` by writing bytes to a local directory. The `fake_hub` fixture then routes `primomics.data`'s three Hub entry points (`HfApi`, `hf_hub_download`, `snapshot_download`) to this fake via `monkeypatch` — no test in the suite ever touches the network.

Sources: [tests/conftest.py](tests/conftest.py#L70-L110), [tests/conftest.py](tests/conftest.py#L129-L136)

Around the fake Hub sit data fixtures that reconstruct realistic repository state. `local_data` materializes a data folder exactly as `primo download` would leave it: dataset manifests, small AnnData files (five genes, deterministic Poisson counts), labels for one public task, and a `primo-lock.json` whose entries carry the same revision and hashes `FakeHub` reports — so lock-verification logic runs against internally consistent state. `public_tasks` points the CLI at a made-up task registry, and `write_submission` / `signal_blocks` produce submission parquet files whose embeddings carry recoverable label signal (`matrix[:, 0] += 3.0 * labels`) alongside pure-noise embeddings for a second dataset.

Sources: [tests/conftest.py](tests/conftest.py#L174-L202), [tests/conftest.py](tests/conftest.py#L139-L145), [tests/conftest.py](tests/conftest.py#L205-L224)

The suite also fakes the *other* side of the package: `FakeSpace` simulates the leaderboard endpoint that `primo submit` calls, recording each `predict` invocation (source URL, fields, API name) and replaying a canned `{"status": "published", ...}` reply. The `fake_space` fixture patches `submit.Client` so the full submission path — file construction through response handling — is exercised offline.

Sources: [tests/conftest.py](tests/conftest.py#L227-L254)

The Space suite's conftest takes a different shape: instead of faking infrastructure, it pins a miniature world. A five-task `REGISTRY` stands in for the real task catalog with deliberately meaningful structure — two tasks share a dataset (exercising per-cohort counting), three therapeutic areas and three categories exist, and `t904` is the sole public task. On top of this registry, small fixtures compose: `boards` builds leaderboard boards, `named` looks one up by display name, and `results`/`flagged_results` produce ledger frames in both legacy (no `is_baseline` column) and modern shapes — so historical ledger formats stay covered by every test using them.

Sources: [space_tests/conftest.py](space_tests/conftest.py#L29-L125), [space_tests/conftest.py](space_tests/conftest.py#L128-L169)

| Fixture | Suite | Replaces / provides | Mechanism |
|---|---|---|---|
| `fake_hub` | tests/ | Hugging Face Hub API | `monkeypatch` of `data.HfApi`, download functions |
| `public_tasks` | tests/ | Task registry file | Writes YAML to `tmp_path`, patches `cli.PUBLIC_TASKS` |
| `local_data` | tests/ | `primo download` output + lockfile | Builds AnnData/labels/lock in `tmp_path` |
| `fake_space` | tests/ | Leaderboard Space endpoint | Records calls, patches `submit.Client` |
| `registry` / `boards` / `named` | space_tests/ | Real `tasks.yaml` catalog | In-memory dict → `build_boards` |
| `results` / `flagged_results` | space_tests/ | `task_results.csv` ledger | Frame factories with/without `is_baseline` |
| `family` | space_tests/ | Board families | Patches `results.FAMILIES` |

Sources: [tests/conftest.py](tests/conftest.py#L129-L254), [space_tests/conftest.py](space_tests/conftest.py#L128-L169)

## Made-Up Data by Design

Test data conventions are written policy, not folklore. CONTRIBUTING.md's Tests section mandates "small made-up data" and forbids real labels or patient data outright, and it encodes one particularly clever rule: **every fake task and dataset id starts with 9** (`t901`, `d901`), guaranteeing synthetic fixtures can never collide with real benchmark identifiers. You can see the convention uniformly applied across both suites — `d901`–`d907`, `t901`–`t905`, sample ids like `s0`, subject ids like `p0`, and fake tokens like `hf_alice_secret_901`.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L94-L98), [tests/conftest.py](tests/conftest.py#L17-L67), [space_tests/conftest.py](space_tests/conftest.py#L29-L45)

Determinism goes deeper than fixed ids. Random data is always drawn from seeded generators (`np.random.default_rng(0)`, `seed=42`, `seed=91`), and the most score-sensitive fixtures avoid randomness entirely: `test_probe.py`'s `_fixed_dataset` is "built from formulas, so it is the same on every machine" — a latent `sin(0.9 * subject)` term projected through fixed trigonometric basis functions. This is what makes exact-value score assertions possible at all.

Sources: [tests/test_probe.py](tests/test_probe.py#L122-L137), [tests/test_probe.py](tests/test_probe.py#L166-L175)

A recurring *behavioral* assertion complements determinism: signal must be findable and noise must not be. `test_a_real_signal_is_found_and_noise_is_not` scores seeded-signal and pure-noise embeddings through the full probe and asserts signal AUROC exceeds 0.9 while noise stays within 0.25 of chance — a sanity check that the probe extracts signal rather than exploiting artifacts. The package conftest's `signal_blocks` applies the same idea at the submission level.

Sources: [tests/test_probe.py](tests/test_probe.py#L178-L194), [tests/conftest.py](tests/conftest.py#L217-L224)

## Reference Scores: The Fence Around Scoring

The repository's governance rule is blunt: "A score must never change by accident." CONTRIBUTING.md establishes that some tests check **exact reference scores**, may only be changed on purpose, and require justification in the PR description; AGENTS.md repeats that when such a test fails, you find the cause before changing the test. Three concrete mechanisms in `tests/test_probe.py` implement this fence.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L62-L76), [AGENTS.md](AGENTS.md#L44-L45)

First, the protocol constants themselves are pinned. `test_probe_settings_match_the_live_evaluator` installs a spy around `LogisticRegressionCV`, runs a real `fit_predict`, and asserts the exact hyperparameters the live evaluator must use: `Cs = logspace(-6, 6, 13)`, `RIDGE_ALPHAS = logspace(-6, 6, 25)`, `INNER_CV = 5`, `scoring="roc_auc"`, `solver="lbfgs"`, `tol=1e-3`, `max_iter=5000`, `random_state=0`. Its docstring states the rationale plainly: *"The protocol is these numbers: changing one changes every score."*

Sources: [tests/test_probe.py](tests/test_probe.py#L95-L119)

Second, end-to-end scores are pinned to nine decimal places on the formula-built dataset: binary `0.9791666666666666`, multiclass `0.8922619047619047`, regression `0.9613594026339882`, each asserted with `pytest.approx(expected, abs=1e-9)`. Third, even the *internal cross-validation splits* are pinned — `test_inner_folds_match_the_live_evaluator` hard-codes the exact test-fold index lists the evaluator produces for 12 patients, so any change to fold construction is caught even when resulting scores happen to move.

Sources: [tests/test_probe.py](tests/test_probe.py#L140-L163), [tests/test_probe.py](tests/test_probe.py#L73-L92)

| Reference test | What it pins | Tolerance |
|---|---|---|
| `test_probe_settings_match_the_live_evaluator` | Probe hyperparameters (Cs, alphas, CV count, solver settings) | Exact |
| `test_matches_the_live_evaluator_on_a_fixed_dataset` | Full probe scores on formula data (3 task kinds) | `abs=1e-9` |
| `test_inner_folds_match_the_live_evaluator` | Exact inner CV split indices | Exact lists |

Sources: [tests/test_probe.py](tests/test_probe.py#L95-L163)

Beyond score values, the suites assert *protocol routing* — which evaluation path a task takes. Parametrized tests in `tests/test_evaluate.py` verify the decision boundary precisely: binary tasks with 29 subjects use leave-pair-out, 30 subjects switch to cross-validation, 5 subjects × 8 samples stay on leave-pair-out, paired designs and multiclass/regression tasks always keep CV. Error paths get the same rigor, with `pytest.raises(..., match=...)` asserting specific failure messages for non-finite scores, single-class folds, and subjects with conflicting labels.

Sources: [tests/test_evaluate.py](tests/test_evaluate.py#L1294-L1338), [tests/test_evaluate.py](tests/test_evaluate.py#L1341-L1373)

## Parity and Contract Tests Across the Boundary

Because the scorer exists in two copies — `src/primomics/` for `primo evaluate` and `space/evaluator.py` + `space/scoring.py` for the leaderboard — CONTRIBUTING.md requires scoring changes to land in both within the same PR, and states that `tests/` and `space_tests/` **check the same reference scores**. The suites implement this structurally: `space_tests/test_evaluator.py` (1770 lines) mirrors `tests/test_evaluate.py` (1373 lines) with identical builder functions (`_labels`, `_emb_frame`, `_folds`, `_task`, `_classification`, `_regression`), including the same seeded signal-injection formulas, so the two scorers are fed byte-identical inputs and must produce matching outputs.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L73-L76), [space_tests/test_evaluator.py](space_tests/test_evaluator.py#L26-L101), [tests/test_evaluate.py](tests/test_evaluate.py#L11-L99)

A subtler parity surface is the **data revision handshake**: `space/quickstart.py` must embed the same dataset ids that `primo evaluate` expects, and download the data commit of the current board version. Notably, these checks live in the *package* suite — `tests/test_quickstart.py` imports the Space modules through the `pythonpath` bridge and asserts that the submission `quickstart.build` produces carries exactly the sample ids `data.sample_ids` returns, and that `quickstart.download` requests `CURRENT.data` for both its Hub calls. This is the mechanism behind CONTRIBUTING.md's release instruction that "tests check that both match `space/versions.yaml`."

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L114-L116), [tests/test_quickstart.py](tests/test_quickstart.py#L3-L42)

Version metadata gets its own two-way cross-check. In the Space suite, `test_the_current_version_is_the_minor_version_of_the_package` parses `pyproject.toml` with `tomllib` and asserts the current board version equals the package's first two version components; the Space suite also validates structural invariants of `versions.yaml` — every version pins full 40-character commits, release tags belong to their version number, and unlisted or duplicated current versions are refused. On the package side, `tests/test_package.py` closes the loop by asserting the installed `primomics.__version__` matches `pyproject.toml`.

Sources: [space_tests/test_versions.py](space_tests/test_versions.py#L54-L56), [space_tests/test_versions.py](space_tests/test_versions.py#L35-L51), [tests/test_package.py](tests/test_package.py#L1-L12)

The most unusual cross-suite mechanism is the **AST contract test**. `space_tests/test_submit_api.py` does not import `primomics.submit` — it reads the file's *source text* from `src/primomics/submit.py`, parses it with Python's `ast` module, and extracts (a) the keyword arguments of the `client.predict(...)` call and (b) module-level constants like `REPLY_KEYS`, `PUBLISHED`, and `REFUSED`. The flagship assertion, `test_the_endpoint_takes_exactly_the_fields_of_primo_submit`, then verifies the Space endpoint accepts exactly the fields the package client sends and replies with exactly the keys the client expects. If either side of the API drifts, the contract test fails immediately.

Sources: [space_tests/test_submit_api.py](space_tests/test_submit_api.py#L31-L60), [space_tests/test_submit_api.py](space_tests/test_submit_api.py#L151-L163)

| Parity mechanism | Direction | What it protects |
|---|---|---|
| Mirrored suite structure & builders | tests/ ↔ space_tests/ | Both scorers stay behaviorally identical |
| Shared reference-score pins | tests/ ↔ space_tests/ | No accidental score drift in either copy |
| `test_quickstart.py` id/revision checks | package suite → space code | Submission ids and data commits match |
| `versions.yaml` ↔ `pyproject.toml` checks | space_tests/ ↔ package metadata | Board version stays in lockstep with release version |
| AST contract test | space_tests/ reads `src/primomics/submit.py` | Client/endpoint API fields and status codes |

Sources: [space_tests/test_evaluator.py](space_tests/test_evaluator.py#L1-L16), [tests/test_quickstart.py](tests/test_quickstart.py#L9-L42), [space_tests/test_versions.py](space_tests/test_versions.py#L1-L16), [space_tests/test_submit_api.py](space_tests/test_submit_api.py#L151-L163)

> [!TIP]
> The AST-based contract test is worth studying even outside this codebase: by parsing the client's source instead of importing it, the Space suite verifies the API contract without breaking its dependency isolation (`--no-project`). The trade-off is that only literal, module-level constants and direct `predict(...)` calls are detectable — the pattern depends on the client keeping a simple, flat call shape.

## Testing the App Without Launching It

The Gradio app presents an obvious problem for unit testing: importing `app.py` normally pulls in and configures real Gradio UI machinery. `space_tests/test_app.py` solves this with a stub-swap at import time: it saves any existing `gradio` module, installs a lightweight `ModuleType` stub providing just the attributes the app touches at import (`themes`, `OAuthProfile`, `Blocks`, `Tabs`, `Radio`, `skip`), imports `app` against the stub, then restores the real module. The 996-line app module's logic thus becomes importable and testable without ever constructing a live UI.

Sources: [space_tests/test_app.py](space_tests/test_app.py#L19-L34)

With the app imported, behavior is tested by substitution. Tests monkeypatch the scoring pipeline (`score_all`), the ledger reader (`_results_frame`), the claim checker, the HVG reference fetcher, and the persistence functions, then drive `run_submission` end-to-end and assert on feedback strings and recorded writes. A dedicated `space` fixture in `test_submit_api.py` provides a fake `HfApi` whose `whoami` authenticates known tokens and raises `HfHubHTTPError` for unknown ones, while a `SimpleNamespace` records everything the endpoint would persist — scored files, archived submissions, ledger rows, and metadata.

Sources: [space_tests/test_app.py](space_tests/test_app.py#L100-L120), [space_tests/test_submit_api.py](space_tests/test_submit_api.py#L106-L148)

Security invariants are tested as first-class behavior. `test_the_token_is_never_kept_or_shown` runs submissions with a valid and an invalid token under `caplog`/`capsys`, then asserts the token string appears nowhere in any returned payload, recorded structure, stdout, stderr, or log output. Other tests pin the abuse-prevention rules: a model name held by another account is refused before any scoring occurs (nothing is written), with rate-limit and payload-size constants imported directly from `submit_api.py` for boundary testing.

Sources: [space_tests/test_submit_api.py](space_tests/test_submit_api.py#L177-L190), [space_tests/test_submit_api.py](space_tests/test_submit_api.py#L166-L174)

The endpoint logic itself is reached through a `route(...)` wrapper exported by `submit_api.py`, which adapts the Gradio event-handler signature into a plain callable — which is what makes calling the endpoint with explicit keyword fields possible in a unit test. For the full request/response lifecycle in production, see [Submission API and Rate Limits](20-submission-api-and-rate-limits); the pure scoring policy these tests rely on is covered by `space_tests/test_scoring.py`, which verifies metric behavior (AUROC columns for unseen classes, degenerate Pearson, centered Spearman) with `pytest.approx` assertions and no fixtures at all.

Sources: [space_tests/test_submit_api.py](space_tests/test_submit_api.py#L151-L163), [space_tests/test_scoring.py](space_tests/test_scoring.py#L1-L10), [space_tests/test_scoring.py](space_tests/test_scoring.py#L28-L58)

## Suite Coverage Map

Both suites follow the "one test file per module" rule from AGENTS.md, which makes coverage gaps structurally visible: a new module without a test file is conspicuous. The map below shows the correspondence.

Sources: [AGENTS.md](AGENTS.md#L29), [AGENTS.md](AGENTS.md#L35)

| Package module | Package test | Space module | Space test |
|---|---|---|---|
| `data.py` | `test_data.py` | `app.py` | `test_app.py` |
| `evaluate.py` | `test_evaluate.py` | `evaluator.py` | `test_evaluator.py` |
| `probe.py` | `test_probe.py` | `scoring.py` | `test_scoring.py` |
| `submit.py` | `test_submit.py` | `submit_api.py` | `test_submit_api.py` |
| `boards.py` / `ranking.py` | `test_boards.py` / `test_ranking.py` | `boards.py` / `leaderboard.py` | `test_boards.py` / `test_leaderboard.py` |
| `submission.py` / `tasks.py` / `metrics.py` | `test_submission.py` / `test_tasks.py` / `test_metrics.py` | `results.py` / `versions.py` / `render.py` / `rescore.py` | `test_results.py` / `test_versions.py` / `test_render.py` / `test_rescore.py` |
| `cli.py` / baselines / packaging / parity | `test_cli.py` / `test_baselines.py` / `test_package.py` / `test_quickstart.py` | — (cross-checks via package suite) | — |

Sources: [AGENTS.md](AGENTS.md#L23-L36), [pyproject.toml](pyproject.toml#L1-L35)

The workflow rule "every code change comes with a test" pairs with this layout, and CI enforces both suites plus `ruff check` and `ruff format --check` on every PR. Note the two suite-specific additions to the map: the package suite uniquely owns the *cross-boundary* tests (`test_quickstart.py`, `test_package.py`), while the Space suite uniquely owns the *deployment-faithful* ones (`test_app.py`, `test_submit_api.py` under the pinned Gradio stack).

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L49-L54), [CONTRIBUTING.md](CONTRIBUTING.md#L22-L31)

## Where to Go Next

The testing strategy only makes sense alongside the architecture it protects. To understand why the scorer exists in two copies and how parity is maintained at the code level, read [Code Parity Between Package and Space](25-code-parity-between-package-and-space). For how the probed protocols being pinned (fixed probe, CV folds, leave-pair-out) actually work, start at [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol). To see how errors surfaced by the `pytest.raises(match=...)` tests map onto user-facing exit codes, see [Error Taxonomy and Exit Codes](23-error-taxonomy-and-exit-codes); for the version pinning that `test_versions.py` guards, see [Lockfiles, Hashes, and Pinned Revisions](16-lockfiles-hashes-and-pinned-revisions) and [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning).
