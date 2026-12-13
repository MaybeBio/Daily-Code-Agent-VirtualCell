

This page documents how the `virtual-tissue` repository guarantees that every collaborator — on any of three supported platforms — runs a **bit-identical Python environment**. The system is built from three coordinated files: `environment.yml` (the human-authored specification), `conda-lock.yml` (the machine-generated lock), and `pyproject.toml` (the packaging and tooling layer). We cover the architecture of these layers, the exact commands for setup and dependency changes, and the verification loop that proves an environment works.

## Why a Lock File: The Reproducibility Problem

A bare conda environment specification leaves room for divergence. When two collaborators run `conda env create` on the same `environment.yml` months apart, the solver may pick different versions of transitive dependencies — different builds, different patches, subtly different behavior. For a research project whose deliverable is a benchmarked multimodal model, that silent drift is unacceptable: a result that reproduces on one machine must reproduce on all machines, including CI.

This repository solves the problem by separating **intent** from **resolution**. The specification file declares only six top-level dependencies across 13 lines. The lock file expands that intent into a fully resolved graph of over 300 platform-specific package records across 4,595 lines — each pinned to an exact version with a download URL and cryptographic checksums. The result is a "source and binary" pair: the source expresses what the team wants; the lock expresses precisely what the solver produced, so that `conda-lock install` recreates the *identical* artifact set every time, on every machine, indefinitely.

Sources: [environment.yml](environment.yml#L1-L13), [conda-lock.yml](conda-lock.yml#L1-L12), [conda-lock.yml](conda-lock.yml#L30-L43)

## The Two-File Architecture

The system follows a one-way compilation flow: humans author the specification, the `conda-lock` tool compiles it into the lock file, and the lock file — never the specification — is what gets installed. This mirrors the relationship between a `package.json` and a `package-lock.json` in the JavaScript ecosystem, but with cross-platform conda binary resolution included.

```mermaid
flowchart TD
    subgraph SPEC["Layer 1 — Authored by humans"]
        EY["environment.yml<br/>6 top-level dependencies<br/>channels: conda-forge → bioconda → nodefaults"]
    end
    subgraph LOCK["Layer 2 — Generated, never hand-edited"]
        CL["conda-lock.yml<br/>4,595 lines · 3 platforms<br/>md5 + sha256 per artifact"]
    end
    EY -->|"conda-lock -f environment.yml<br/>-p osx-arm64 -p linux-64 -p linux-aarch64"| CL
    CL -->|"conda-lock install -n virtual-tissue<br/>conda-lock.yml"| ENV["Layer 3 — Reproduced environment"]
    ENV --> ACT["conda activate virtual-tissue"]
    ACT --> ED["pip install -e .<br/>(Layer 3b: editable project package)"]
    ED --> T["pytest — smoke test passes"]
```

The lock file's own header documents the three operational commands that move between these states: `conda-lock install` to create an environment, `conda-lock lock --update PACKAGE` to update a single package within existing constraints, and `conda-lock -f environment.yml --lockfile conda-lock.yml` to re-solve everything after the specification changes.

Sources: [conda-lock.yml](conda-lock.yml#L1-L12), [CONTRIBUTING.md](CONTRIBUTING.md#L8-L16)

## Layer 1: The Specification — `environment.yml`

This is the only environment file you ever edit by hand. Its 13 lines define four things: the environment name, the channel strategy, and the dependency list.

| Field | Value | Role |
|---|---|---|
| `name` | `virtual-tissue` | Environment name used by `conda activate` and `conda-lock install -n` |
| `channels[0]` | `conda-forge` | Primary package source — highest resolver priority |
| `channels[1]` | `bioconda` | Bioinformatics packages, expected to grow as the project scales |
| `channels[2]` | `nodefaults` | Exclusion directive — removes Anaconda's `defaults` channel from resolution |
| `dependencies` | `python=3.11`, `pip`, `pytest`, `ruff`, `pre-commit`, `conda-lock` | The complete intentional surface area |

Two design decisions deserve attention. First, the channel ordering — `conda-forge` before `bioconda`, closed with `nodefaults` — is the canonical configuration for bioinformatics stacks: it guarantees the solver never silently falls back to the defaults channel, which is why every package URL in the generated lock file points exclusively at `conda-forge` or `bioconda` artifacts. Second, the dependency list is deliberately minimal: only the sole hard version constraint is `python=3.11`; everything else floats at the specification level and is pinned only in the lock.

Sources: [environment.yml](environment.yml#L1-L13), [conda-lock.yml](conda-lock.yml#L19-L23), [CONTRIBUTING.md](CONTRIBUTING.md#L3-L6)

## Layer 2: The Resolution — `conda-lock.yml`

The lock file is a serialized solver output. Its 4,595 lines divide into two zones: a metadata block and the package record list.

**The metadata block** (lines 13–29) carries a `content_hash` per target platform, the resolved channel list, the platform matrix, and the provenance source. The platform matrix is itself a documented fact about the team's hardware:

| Platform | Content hash (prefix) |
|---|---|
| `osx-arm64` | `548c20d3…` |
| `linux-64` | `16ad5cc7…` |
| `linux-aarch64` | `11076687…` |

Note that Windows is absent — the lock covers Apple Silicon macOS and both x86-64 and ARM64 Linux. This matters because `content_hash` is a **drift detector**: it is computed from the specification's resolution inputs, so if `environment.yml` changes without a matching re-lock, the hashes no longer correspond and stale-lock situations become detectable rather than silent.

**The package records** follow a uniform schema. Every record pins not just a version but the exact downloadable artifact:

| Field | Example (from the first record) | Meaning |
|---|---|---|
| `name` | `_openmp_mutex` | Package name |
| `version` | `'4.5'` | Exact pinned version |
| `manager` | `conda` | Which installer handles it |
| `platform` | `linux-64` | Target platform for this record |
| `dependencies` | `libgomp: '>=7.5.0'` | Resolved constraint graph |
| `url` | `https://conda.anaconda.org/conda-forge/linux-64/...` | Exact artifact location |
| `hash` | `md5` + `sha256` | Integrity verification |
| `category` / `optional` | `main` / `false` | Main vs. extras classification |

A key structural property: **packages are resolved per-platform, not globally**. The same package name can appear multiple times with different builds and even different dependency sets. The final entries in the file illustrate this — `zstd 1.5.7` on `linux-aarch64` requires only `libzlib`, while the `osx-arm64` build additionally constrains `__osx >=11.0`. A single lock file is therefore three locks in one, one per platform.

Sources: [conda-lock.yml](conda-lock.yml#L13-L29), [conda-lock.yml](conda-lock.yml#L30-L43), [conda-lock.yml](conda-lock.yml#L4570-L4594)

> [!TIP]
> Never hand-edit `conda-lock.yml` — its first line says `DO NOT EDIT!`, and the per-platform `content_hash` values make manual edits dangerous: the file is a solver artifact whose internal consistency can only be preserved by regeneration through `conda-lock`.

## Layer 3: Packaging and Tooling — `pyproject.toml` and the Editable Install

The conda environment provides the interpreter and tooling, but the project's own code needs a packaging layer so that `import model` works from anywhere. This is the job of `pyproject.toml`, which sits alongside — not inside — the conda stack.

```mermaid
flowchart TD
    subgraph CONDA["conda env: virtual-tissue (from conda-lock.yml)"]
        PY["python 3.11"]
        TOOLS["pytest · ruff · pre-commit · conda-lock"]
    end
    subgraph PIP["pip layer — editable install"]
        PKG["virtual-tissue v0.1.0<br/>build backend: hatchling<br/>wheel target: src/model"]
    end
    subgraph GIT["git layer"]
        HOOKS["pre-commit hooks<br/>installed into the active env"]
    end
    CONDA -->|"conda activate"| PIP
    PIP --> T1["tests/test_smoke.py<br/>import model ✓"]
    CONDA --> GIT
    HOOKS -.-> CFG["[tool.ruff]<br/>line-length = 100"]
```

Three things in `pyproject.toml` coordinate with the conda layer. The **build system** is `hatchling`, configured to package `src/model` as the wheel contents — this is what makes the package importable as `model` after `pip install -e .`. The **runtime dependency list is empty** (`dependencies = []` with the comment "add as we go"), consistent with a project at the scaffolding stage — today's stack lives entirely in conda. The **dev dependency group** mirrors `pytest`, `ruff`, and `pre-commit`, matching the conda specification exactly. Finally, `pyproject.toml` is also the home of tool configuration that the environment's tools consume: `ruff`'s line length and `pytest`'s marker defaults (`gpu` and `slow` excluded from default runs).

Sources: [pyproject.toml](pyproject.toml#L1-L8), [pyproject.toml](pyproject.toml#L10-L22), [CONTRIBUTING.md](CONTRIBUTING.md#L12-L15)

## Core Workflow 1: Fresh Machine Setup

A new contributor goes from zero to a verified environment in two phases: a one-time tooling prerequisite, then the five-step project setup defined in `CONTRIBUTING.md`.

| Step | Command | What it does |
|---|---|---|
| 0 (one-time) | `conda install -n base -c conda-forge conda-lock` | Puts `conda-lock` in the base env (Miniforge recommended) |
| 1 | `git clone … && cd virtual-tissue` | Obtains repo including both environment files |
| 2 | `conda-lock install -n virtual-tissue conda-lock.yml` | Creates the env from pinned artifacts — no solving occurs |
| 3 | `conda activate virtual-tissue` | Enters the reproduced environment |
| 4 | `pip install -e .` | Installs the project itself, editable, via hatchling |
| 5 | `pre-commit install` | Wires lint/format hooks into the activated env |

```mermaid
flowchart TD
    A["Install conda-lock into base<br/>(one-time prerequisite)"] --> B["Clone repository"]
    B --> C["conda-lock install -n virtual-tissue<br/>conda-lock.yml"]
    C --> D["conda activate virtual-tissue"]
    D --> E["pip install -e ."]
    E --> F["pre-commit install"]
    F --> G["pytest — smoke test green = environment verified"]
```

The critical property of step 2 is that it **does not invoke the solver at all** — it downloads the checksummed artifacts listed in the lock file. That is why it produces identical environments regardless of when or where it runs.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L3-L16)

## Core Workflow 2: Adding a Dependency

Dependencies are the one situation where both files change, and the repository has an explicit, ordered procedure for it. The rule: edit the specification, re-lock across **all three platforms**, and commit **both files in the same PR**.

```mermaid
flowchart TD
    A["Edit environment.yml<br/>add the dependency"] --> B["conda env update -f environment.yml<br/>sync your local env"]
    B --> C["conda-lock -f environment.yml<br/>-p osx-arm64 -p linux-64 -p linux-aarch64"]
    C --> D["Commit BOTH files in the same PR:<br/>environment.yml + conda-lock.yml"]
    D --> E["PR review + green CI → squash-merge"]
    E --> F["Teammates: git pull, then<br/>conda-lock install -n virtual-tissue conda-lock.yml"]
```

Concretely, adding `scanpy` means a one-line edit to the specification — before and after:

| | `environment.yml` dependencies block |
|---|---|
| **Before** | `python=3.11`, `pip`, `pytest`, `ruff`, `pre-commit`, `conda-lock` |
| **After** | `python=3.11`, `pip`, `pytest`, `ruff`, `pre-commit`, `conda-lock`, **`scanpy`** |

The re-lock command then re-runs the solver and rewrites `conda-lock.yml`, expanding the six-declaration world into however many records `scanpy` pulls in — and doing so three times, once per platform.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L44-L49)

> [!TIP]
> The three `-p` flags in the re-lock command (`-p osx-arm64 -p linux-64 -p linux-aarch64`) are load-bearing: they must mirror the platform list in the existing lock file's metadata. Omitting one regenerates the lock file with that platform silently dropped, breaking reproducibility for teammates on that hardware.

## Staying in Sync: Resync and Troubleshooting

Because the lock file is the single source of installed truth, any pull that touches it obligates an environment resync. The day-to-day scenarios are covered by a small set of known procedures:

| Situation | Symptom | Fix |
|---|---|---|
| Pre-commit modified files on commit | Commit rejected / files changed | It auto-fixed formatting — `git add .` and commit again |
| `main` moved while your PR is open | PR shows conflicts or behind | Click **Update branch** on the PR, or `git pull origin main && git push` |
| Someone changed `conda-lock.yml` | Your env no longer matches `main` | Resync: `conda-lock install -n virtual-tissue conda-lock.yml` |
| Tests unexpectedly skipped | GPU/slow tests not running | By design — `pytest` runs the fast suite; opt in with `pytest -m gpu` or `pytest -m slow` |

Note the recurring pattern: the fix for "environment divergence" is always re-running `conda-lock install`, never an ad-hoc `conda install`. Installing packages directly into a reproduced environment breaks the invariant that your env equals the lock file.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L30-L38), [pyproject.toml](pyproject.toml#L20-L22)

## Verifying the Environment: The Smoke Test

The final link in the chain is a test that fails unless **every layer above is correctly assembled**: the conda environment exists, the editable install registered the package, and the interpreter can resolve `import model`.

```python
import model

def test_import():
    assert model is not None
```

This is deliberately minimal — but it is a meaningful integration check for exactly the pieces this page describes. `pip install -e .` must have processed `pyproject.toml`'s hatchling configuration and packaged `src/model` into the environment's import path; if any setup step were skipped, the import fails and the environment is declared broken. Running plain `pytest` executes this test (the `gpu` and `slow` markers are excluded by default via `addopts`), making "green smoke test" the canonical post-setup verification step.

Sources: [tests/test_smoke.py](tests/test_smoke.py#L1-L6), [pyproject.toml](pyproject.toml#L14-L22)

## Design Rationale at a Glance

Pulling the layers together, the repository's reproducibility stack assigns each file a sharply bounded role:

| File | Authored by | Size | Contains | You edit it when |
|---|---|---|---|---|
| `environment.yml` | Humans | 13 lines | Intent: 6 deps, channel order, env name | Adding a dependency |
| `conda-lock.yml` | `conda-lock` tool | 4,595 lines | Resolution: 300+ pinned records × 3 platforms, with checksums | Never |
| `pyproject.toml` | Humans | 23 lines | Packaging (hatchling, `src/model`), dev group, ruff/pytest config | Packaging or tool config changes |

The payoff of this separation is threefold. **Determinism**: installs download checksum-verified artifacts rather than re-solving, so environments are identical across machines and time. **Portability**: one lock file serves `osx-arm64`, `linux-64`, and `linux-aarch64` with per-platform resolution. **Auditability**: the 13-line specification is always legible — anyone can see the project's intentional dependency surface without reading thousands of resolved records, while the lock file preserves the full provenance (source URLs, hashes) needed to reproduce any historical state.

A focused view of the files involved:

```
.
├── environment.yml        # Layer 1: 13-line specification — the only file you edit
├── conda-lock.yml         # Layer 2: 4,595-line generated lock — never edit
├── pyproject.toml         # Layer 3: hatchling packaging + ruff/pytest config
├── src/
│   └── model/             # packaged as importable "model" via pip install -e .
└── tests/
    └── test_smoke.py      # verification: env + editable install assemble correctly
```

Sources: [environment.yml](environment.yml#L1-L13), [conda-lock.yml](conda-lock.yml#L13-L29), [pyproject.toml](pyproject.toml#L1-L22)

## Where to Go Next

The environment is the substrate everything else runs on, so the natural continuation is to see what runs *in* it. Continue with [Testing Strategy and Pytest Markers](26-testing-strategy-and-pytest-markers) to see how the `gpu` and `slow` markers configured in `pyproject.toml` shape the test suites, then [Repository Rules and Review Process](27-repository-rules-and-review-process) for the governance rules — including the both-files-in-one-PR dependency policy covered above. If you are arriving here before setting up, [Contributing Workflow](4-contributing-workflow) and [Quick Start](2-quick-start) provide the on-ramp version of the setup steps.
