

This page explains how testing works in the virtual-tissue repository today: where pytest is configured, how the two custom markers (`gpu` and `slow`) separate heavy tests from the everyday suite, and what you as a contributor are expected to do with them. The repository is at the start of its life — it contains exactly one test — but the marker system is already wired into the project configuration and the team rules, so it pays to understand it now, before the first GPU-dependent model training test arrives.

Sources: [pyproject.toml](/pyproject.toml#L20-L22), [CONTRIBUTING.md](/CONTRIBUTING.md#L50-L51)

## Why a Marker System Exists From Day One

A research repository like this one will eventually hold two kinds of tests that are uncomfortable to run everywhere: tests that **need a GPU** (model forward passes, training steps) and tests that are simply **long-running** (integration checks over real data pipelines). Neither belongs in the fast loop you run dozens of times a day on a laptop, but deleting them would be wasteful. The strategy here is to *categorize rather than exclude*: any test can carry a label, and the default pytest invocation simply skips labeled tests until you explicitly ask for them. This is why the marker declarations sit in the project configuration file alongside the build settings — they are a first-class part of the project, not an afterthought.

Sources: [pyproject.toml](/pyproject.toml#L20-L22), [CONTRIBUTING.md](/CONTRIBUTING.md#L37-L38)

## Where Pytest Is Configured: pyproject.toml

All pytest behavior in this repository comes from the `[tool.pytest.ini_options]` section of `pyproject.toml`. When pytest starts, it reads this file automatically — no separate `pytest.ini` or command-line flags are needed. Two keys matter here: `markers` declares which custom labels exist (with a short human-readable description each), and `addopts` injects default arguments into **every** pytest run, including the ones teammates run by just typing `pytest`.

| Config key | Value in this repo | What it does for you |
|---|---|---|
| `markers` | `["gpu: needs a GPU", "slow: long-running"]` | Registers the two allowed labels and documents them (visible via `pytest --markers`) |
| `addopts` | `-m 'not gpu and not slow'` | Prepends a marker expression to every run, deselecting labeled tests by default |
| `dev` dependency group | `pytest`, `ruff`, `pre-commit` | Declares the testing toolchain as a development dependency |
| Hatch wheel packages | `["src/model"]` | Packages `src/model`, which is what the smoke test imports |

The pytest executable itself reaches your machine through the conda environment: it is listed in `environment.yml`, locked into `conda-lock.yml`, and installed when you follow the setup steps in [Contributing Workflow](4-contributing-workflow) and [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock).

Sources: [pyproject.toml](/pyproject.toml#L20-L22), [pyproject.toml](/pyproject.toml#L7-L8), [environment.yml](/environment.yml#L9)

## How Test Selection Works: The Two Markers and the Default Expression

The mechanism is worth understanding precisely, because it governs what runs on your machine and what runs in CI. When you type `pytest`, the `addopts` marker expression `-m 'not gpu and not slow'` is applied: pytest walks through every test it collected and runs only those that match the expression. An **unmarked** test matches (it has neither the `gpu` nor the `slow` marker), so it runs. A test decorated with `@pytest.mark.gpu` fails the expression and is *deselected* — it still exists, it is simply not executed this round.

```mermaid
flowchart TD
    A["pytest invoked"] --> B["addopts prepended:<br/>-m 'not gpu and not slow'"]
    B --> C{"Did you pass your own -m flag?"}
    C -->|"No — plain pytest"| D["Fast suite:<br/>all unmarked tests run"]
    C -->|"Yes — e.g. pytest -m gpu"| E["CLI expression wins:<br/>only gpu-marked tests run"]
    C -->|"Yes — e.g. pytest -m slow"| F["CLI expression wins:<br/>only slow-marked tests run"]
    D --> G["Collected tests execute"]
    E --> G
    F --> G
```

The flowchart shows the decision pytest makes on every invocation: the `addopts` expression is the default selection, and a marker expression typed on the command line replaces it (later flags win in pytest's argument handling — that is exactly how `pytest -m gpu` manages to run tests that the default expression excludes).

| Marker | Declared description | Applied with | Runs in the default suite? |
|---|---|---|---|
| `gpu` | "needs a GPU" | `@pytest.mark.gpu` above the test function | No |
| `slow` | "long-running" | `@pytest.mark.slow` above the test function | No |
| *(unmarked)* | — | nothing needed | **Yes — this is the default** |

> [!TIP]
> A passing `-m` flag **replaces** the default selection rather than adding to it. `pytest -m gpu` runs *only* GPU tests — the fast suite does not run alongside it. Conversely, a GPU-marked test silently vanishes from a plain `pytest` run, which is why CONTRIBUTING.md requires you to run your marked tests explicitly before requesting review.

Sources: [pyproject.toml](/pyproject.toml#L20-L22), [CONTRIBUTING.md](/CONTRIBUTING.md#L37-L38), [CONTRIBUTING.md](/CONTRIBUTING.md#L50-L51)

## The Current Suite: One Unmarked Smoke Test

The entire test suite today is a single file, `tests/test_smoke.py`, containing one deliberately minimal test. It imports the `model` package — the code packaged from `src/model` by the Hatch build configuration — and asserts that the import succeeded. This is a **smoke test**: its job is not to verify behavior, but to catch the most catastrophic failure mode of all (the package being broken or unimportable) as early and as cheaply as possible. Because it carries no marker, it runs on every plain `pytest` invocation, on every contributor's machine, regardless of hardware.

```python
# tests/test_smoke.py — the entire current suite
import model

def test_import():
    assert model is not None
```

A useful consequence of the current state: `pytest` today collects and runs exactly one test, while `pytest -m gpu` and `pytest -m slow` each select zero tests — no labeled tests exist yet. The `__init__.py` files in both `tests/` and `src/model/` are empty placeholders whose role is simply to make Python treat those directories as importable packages, which is what allows the bare `import model` in the test to resolve.

Sources: [tests/test_smoke.py](/tests/test_smoke.py#L1-L6), [pyproject.toml](/pyproject.toml#L14-L15)

## How to Mark a Test of Your Own

When you write the first test that needs a GPU or takes minutes to run, marking it is a two-step change: add the decorator, then verify locally with the matching command. The repository's rules make the second step non-negotiable — you must run your marked tests yourself before requesting review, since no one else's default test run will exercise them.

**Before** — an unmarked test that will run (and likely fail) on every machine:

```python
def test_train_one_epoch():
    ...  # requires CUDA; blocks laptops without a GPU
```

**After** — categorized, and invisible to the default suite:

```python
import pytest

@pytest.mark.gpu
def test_train_one_epoch():
    ...
```

| Aspect | Before marking | After marking |
|---|---|---|
| Plain `pytest` (your teammates' default) | Included — fails on machines without a GPU | Automatically deselected |
| `pytest -m gpu` | Not selected | Selected |
| Local verification before a PR | Happens implicitly on every run | You run `pytest -m gpu` explicitly |
| Cost of forgetting the marker | Immediate — CI or a teammate hits the failure | Silent — the test never runs until someone opts in |

Use this decision flow when deciding whether a new test needs a marker:

```mermaid
flowchart TD
    A["New test written"] --> B{"Does it need a GPU?"}
    B -->|"Yes"| C["Add @pytest.mark.gpu"]
    B -->|"No"| D{"Does it take minutes rather than seconds?"}
    D -->|"Yes"| E["Add @pytest.mark.slow"]
    D -->|"No"| F["Leave unmarked —<br/>it belongs in the fast suite"]
    C --> G["Verify locally:<br/>pytest -m gpu"]
    E --> H["Verify locally:<br/>pytest -m slow"]
    F --> I["Covered by any plain pytest run"]
    G --> J["Include in your PR"]
    H --> J
    I --> J
```

> [!TIP]
> Forgetting to mark a GPU test is the most common failure mode of this strategy: the default suite will happily collect it everywhere until a machine without a GPU runs it. The marker system only works if the label is actually applied — when in doubt, mark first and demote later.

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L50-L51), [pyproject.toml](/pyproject.toml#L20-L22)

## Command Cheat Sheet for Every Suite

Because the marker expression on the command line replaces the default one, each command below gives you a clean, predictable slice of the suite. The final row combines both markers so you can run the full set of heavy tests in one go before asking for review.

| Command | Tests selected | Typical moment |
|---|---|---|
| `pytest` | Everything unmarked (the fast suite — today: the smoke test) | Everyday development loop |
| `pytest -m gpu` | Only `@pytest.mark.gpu` tests | You touched GPU-dependent code |
| `pytest -m slow` | Only `@pytest.mark.slow` tests | You touched slow integration paths |
| `pytest -m "gpu or slow"` | Both heavy suites together | Full local validation before requesting review |

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L37-L38), [pyproject.toml](/pyproject.toml#L20-L22)

## The Team Rules That Make the Markers Matter

The markers are not just a personal convenience — they are embedded in the review process. CONTRIBUTING.md's rules state that GPU or long tests **must** carry `@pytest.mark.gpu` / `@pytest.mark.slow` and must be run locally before you request review. This closes the loop opened by the `addopts` default: because labeled tests are invisible to a reviewer's ordinary test run, the author is the only person guaranteed to have executed them. Merging itself is gated on one approval plus **green CI**, and direct pushes to `main` are blocked, so anything that only surfaces in a labeled test has to have been checked by you, the author.

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L50-L51), [CONTRIBUTING.md](/CONTRIBUTING.md#L25-L28)

## Where This Fits in Your Reading Path

Testing sits in the middle of the "Engineering Practices" section, and the pieces around it explain the other halves of the workflow. For the environment that provides pytest in the first place, read [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock); for the branch, PR, and review rules that reference these markers, continue to [Repository Rules and Review Process](27-repository-rules-and-review-process); for the practical setup steps that put `pytest` on your command line, see [Contributing Workflow](4-contributing-workflow).
