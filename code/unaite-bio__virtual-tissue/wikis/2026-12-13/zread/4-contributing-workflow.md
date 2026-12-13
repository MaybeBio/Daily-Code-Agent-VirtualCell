
![Unaite Fellowship logo](https://github.com/unaite-bio/virtual-tissue/blob/main/assets/readme/unaite-logo.png?raw=true)

# Contributing Workflow

This page documents the complete contribution loop for the **virtual-tissue** repository: the one-time environment bootstrap, the everyday issue → branch → pull request cycle, the checks you run before asking for review, and the ground rules that keep the repository healthy. Everything here is calibrated for a developer who is new to the project; the single source of truth is the repository's `CONTRIBUTING.md`, and this page walks through it step by step. For deeper background on the tooling behind each rule, the companion pages are [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock), [Testing Strategy and Pytest Markers](26-testing-strategy-and-pytest-markers), and [Repository Rules and Review Process](27-repository-rules-and-review-process).

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L1-L6), [README.md](README.md#L1-L8)

## One-Time Prerequisites

Before touching the repository, two things must exist on your machine. First, a Conda installation (Miniforge is the recommended distribution) with the `conda-lock` tool installed **into the base environment** — this is the utility that reads the project's lock file and reconstructs an identical environment from it. Second, GitHub authentication via the `gh` CLI, which streamlines cloning, PR creation, and review interactions. Note that the project itself targets **Python 3.11** — this constraint is declared both in the environment definition and in the packaging metadata, so older interpreters will not work.

| Tool | Where it lives | Role in the workflow | Install command |
|---|---|---|---|
| Conda / Miniforge | system | base platform for the project environment | download Miniforge |
| `conda-lock` | **base** environment (not the project env) | rebuilds the exact environment from `conda-lock.yml` | `conda install -n base -c conda-forge conda-lock` |
| `gh` (GitHub CLI) | system | authenticated access to GitHub | `brew install gh && gh auth login` |

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L3-L6), [environment.yml](environment.yml#L1-L7), [pyproject.toml](pyproject.toml#L1-L5)

## Bootstrapping the Development Environment

The setup is five commands executed once, and each one has a distinct job in the chain. Cloning gets the code; `conda-lock install` materializes the fully pinned environment under the name `virtual-tiche` from the lock file; activating it puts you inside that environment; `pip install -e .` performs an **editable install** of the project package so that `import model` resolves to `src/model/` (this wiring is declared via hatchling in `pyproject.toml`); and `pre-commit install` registers the automatic formatting hooks that will run on every future commit.

```mermaid
flowchart TD
    A["Install conda-lock into base env"] --> B["Authenticate: gh auth login"]
    B --> C["git clone the repository"]
    C --> D["conda-lock install -n virtual-tissue conda-lock.yml"]
    D --> E["conda activate virtual-tissue"]
    E --> F["pip install -e . (editable install)"]
    F --> G["pre-commit install (hooks active)"]
    G --> H["Ready to contribute"]
```

| Command | What it does | Why it matters |
|---|---|---|
| `git clone …/virtual-tissue.git` | fetches the repository | entry point for all work |
| `conda-lock install -n virtual-tissue conda-lock.yml` | builds the pinned `virtual-tissue` environment | guarantees every contributor has identical package versions |
| `conda activate virtual-tissue` | enters that environment | all subsequent commands run against the right interpreter |
| `pip install -e .` | editable install via hatchling | lets `import model` find code in `src/model/` without reinstalling |
| `pre-commit install` | installs commit-time hooks | formatting is auto-enforced before code ever reaches a PR |

The success signal that your bootstrap worked is the repository's smoke test: it does nothing except `import model` and assert the package loaded — which is exactly what the editable install enables. If `pytest` passes from a fresh clone, your environment is correctly assembled.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L8-L16), [pyproject.toml](pyproject.toml#L14-L18), [environment.yml](environment.yml#L1-L12), [tests/test_smoke.py](tests/test_smoke.py#L1-L6)

> [!TIP]
> `conda-lock.yml` is machine-generated — its header explicitly reads "DO NOT EDIT", and it contains thousands of pinned entries across three platforms (`osx-arm64`, `linux-64`, `linux-aarch64`). Never hand-edit it; any change must go through the `conda-lock` regeneration command described in the Ground Rules section below.

## The Contribution Loop: Issue → Branch → Pull Request

Every change to this repository, without exception, travels through the same cycle. **Direct pushes to `main` are blocked** — `main` is the protected integration branch, and all work arrives via pull request. The loop starts by picking (or opening) an issue, so every unit of work has a written rationale. You then synchronize with the latest `main`, carve off a short-lived branch with a convention-prefixed name, commit and push your work, and open a PR that links back to the issue with `Closes #12`-style syntax so merging closes it automatically.

```mermaid
flowchart TD
    A["Pick or open an issue"] --> B["git switch main && git pull"]
    B --> C["Create branch: feat/ fix/ exp/ docs/ + description"]
    C --> D["Commit changes"]
    D --> E{"pre-commit modified your files?"}
    E -- "yes" --> F["git add . then commit again"] --> D
    E -- "no" --> G["git push -u origin branch"]
    G --> H["Open PR to main, link issue: Closes #12"]
    H --> I{"Green CI and one approval?"}
    I -- "no: work in progress" --> J["Keep as draft PR, push more commits"] --> I
    I -- "yes" --> K["Squash-merge"]
    K --> L["Remote branch auto-deleted; git branch -d locally"]
    L --> A
```

The branch naming convention encodes intent in the prefix, which makes repository history and PR listings scannable at a glance:

| Prefix | Signals | Example |
|---|---|---|
| `feat/` | new functionality | `feat/attention-pooling` |
| `fix/` | bug correction | `fix/spot-leakage` |
| `exp/` | experiments / exploration | `exp/encoder-baseline-sweep` |
| `docs/` | documentation only | `docs/contributing-guide` |

Two lifecycle details deserve attention as a beginner. **Draft PRs** are expected for work in progress — open the PR early so reviewers can see direction, then mark it ready when tests pass. The merge itself is a **squash-merge**: all branch commits collapse into one commit on `main`, keeping the history linear and readable. After merging, GitHub deletes the remote branch automatically; your only cleanup task is `git branch -d <branch>` locally.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L18-L28)

## Checking Your Work Before Review

Before requesting review, you are expected to verify your change locally, and the repository's pytest configuration makes the default behavior predictable. The `pyproject.toml` sets `addopts = "-m 'not gpu and not slow'"`, so a plain `pytest` invocation runs only the fast suite — GPU-dependent and long-running tests are **skipped by default**, not failed. Tests opt out of the default suite via two registered markers:

| Marker | Meaning | How to run it |
|---|---|---|
| `@pytest.mark.gpu` | test requires a GPU | `pytest -m gpu` |
| `@pytest.mark.slow` | long-running test | `pytest -m slow` |

The `dev` dependency group also ships **ruff** as the linter/formatter, configured with a `line-length` of 100 — this is the style the pre-commit hooks will enforce on your files. The minimal passing example in the repository today is the smoke test, which doubles as an environment sanity check:

```python
import model

def test_import():
    assert model is not None
```

> [!TIP]
> A green `pytest` run does **not** validate everything: because of the default `-m` filter, your GPU and slow tests never executed locally. The rules explicitly require you to run `pytest -m gpu` / `pytest -m slow` yourself before requesting review, so reviewers never discover a marked-test failure for the first time in CI.

Sources: [pyproject.toml](pyproject.toml#L17-L22), [CONTRIBUTING.md](CONTRIBUTING.md#L37-L38), [tests/test_smoke.py](tests/test_smoke.py#L1-L6)

## Troubleshooting: Day-to-Day Situations

Three situations recur constantly in PR-based workflows, and `CONTRIBUTING.md` prescribes a specific response to each. The pattern behind all of them is the same: the tooling changed something on disk or upstream moved, and the fix is a short, mechanical command rather than a judgment call.

| Situation | What actually happened | Fix |
|---|---|---|
| Pre-commit modified files during commit | the hook auto-fixed formatting (ruff) | `git add .` and commit again |
| `main` moved while your PR is open | new commits landed on `main` after you branched | click **Update branch** on the PR, or locally `git pull origin main` then `git push` |
| Someone changed `conda-lock.yml` | the pinned environment changed upstream | after pulling, resync: `conda-lock install -n virtual-tissue conda-lock.yml` |
| Need to exercise GPU or slow tests | default suite excludes them | `pytest -m gpu` or `pytest -m slow` |

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L30-L38)

## Ground Rules Every PR Must Respect

The rules section is short but strict, and each rule maps to a real failure mode in research codebases. Workflow etiquette: never push to someone else's branch without asking, and keep PRs small — the stated target is **under 400 lines changed**, which keeps reviews fast and reverts cheap. Data hygiene is absolute: **no data, model weights, or credentials may ever enter the repository**. Testing etiquette: any GPU or long-running test must carry the `@pytest.mark.gpu` / `@pytest.mark.slow` marker so it stays out of the default suite.

The most procedure-heavy rule concerns **dependencies**, because this repository pins environments across three platforms (`osx-arm64`, `linux-64`, `linux-aarch64`). You cannot add a package by editing one file — the lock file must be regenerated in the same change, or the team's environments silently diverge:

| Step | Before | After |
|---|---|---|
| 1 | declare the package in `environment.yml` | `conda env update -f environment.yml` refreshes your local env |
| 2 | `conda-lock.yml` is stale | `conda-lock -f environment.yml -p osx-arm64 -p linux-64 -p linux-aarch64` regenerates it |
| 3 | one file in the PR | **both** `environment.yml` and `conda-lock.yml` committed together in the same PR |

Finally, meta-questions have a home too: any confusion about the workflow itself should be raised as an issue with the `documentation` label rather than private channels, so answers become part of the repository's written record.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L40-L52), [conda-lock.yml](conda-lock.yml#L1-L30), [environment.yml](environment.yml#L1-L12)

## The Files a Contributor Actually Touches

The repository surface relevant to this workflow is deliberately small — the project is at the start of its lifecycle, with an empty dependencies list "to be added as we go". Understanding which file plays which role in the contribution loop makes the rules above concrete:

```
virtual-tissue/
├── CONTRIBUTING.md        ← the rules you are reading here, in original form
├── environment.yml        ← human-editable dependency source of truth
├── conda-lock.yml         ← machine-generated pin (never hand-edit)
├── pyproject.toml         ← packaging, ruff (line-length 100), pytest markers
├── src/
│   └── model/             ← the package your editable install exposes as `model`
└── tests/
    └── test_smoke.py      ← first check that env + install work
```

Every command in this page operates on one of these files: the bootstrap reads the lock file, the hooks enforce the ruff config, and pytest discovers the tests directory — the workflow and the repository structure are one system.

Sources: [pyproject.toml](pyproject.toml#L1-L22), [environment.yml](environment.yml#L1-L12), [CONTRIBUTING.md](CONTRIBUTING.md#L1-L6)

## Where to Go Next

You now have the mechanical loop. The natural progression is to understand **why** each mechanism exists, which the Deep Dive section covers in three pages that directly extend this one: [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock) explains the pinning machinery behind `conda-lock.yml`, [Testing Strategy and Pytest Markers](26-testing-strategy-and-pytest-markers) expands the marker conventions into a full testing philosophy, and [Repository Rules and Review Process](27-repository-rules-and-review-process) details the governance behind the squash-merge and protected-branch policies. To see what your first `feat/` branch will actually build toward, continue to [Planned Architecture and Data Flow](5-planned-architecture-and-data-flow); if you arrived here directly, [Overview](1-overview) and [Quick Start](2-quick-start) provide the project context, and [Repository Layout and Current Status](3-repository-layout-and-current-status) maps the current state of the codebase.
