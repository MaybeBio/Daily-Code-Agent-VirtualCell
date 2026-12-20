# Contributing Guidelines

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [CONTRIBUTING.md](CONTRIBUTING.md)
- [MANIFEST.in](MANIFEST.in)

</details>



This document provides detailed instructions for contributing code, documentation, and other improvements to scPRINT-2. It covers the complete development workflow from setting up your local environment to submitting pull requests and creating releases. For deployment-related information such as running jobs on SLURM clusters or building Docker containers, see [Deployment](#7). For information about the CI/CD automation that validates contributions, see [CI/CD Pipeline](#8.2).

---

## Purpose and Scope

scPRINT-2 is an open-source foundation model for single-cell biology that welcomes community contributions. This guide establishes the technical requirements, conventions, and workflows that ensure code quality, consistency, and maintainability across the project. All contributions must pass automated linting, testing, and coverage checks before being merged.

**Sources:** [CONTRIBUTING.md:23-30]()

---

## Prerequisites

scPRINT-2 development requires:
- **Python 3.10, 3.11, or 3.12**
- **Linux-based system** (Linux, MacOS, BSD)
- **Git** for version control
- **Make** for build automation

**Sources:** [CONTRIBUTING.md:27-29]()

---

## Repository Setup

### Forking and Cloning

**Fork and Clone Workflow**

```mermaid
graph LR
    Upstream["cantinilab/scPRINT-2<br/>(upstream repository)"]
    Fork["YOUR_USERNAME/scPRINT-2<br/>(your fork)"]
    Local["Local Clone<br/>(development machine)"]
    
    Upstream -->|"1. Click Fork button"| Fork
    Fork -->|"2. git clone"| Local
    Local -->|"3. git remote add upstream"| Upstream
```

**Sources:** [CONTRIBUTING.md:31-38]()

To set up your development environment:

1. **Fork the repository** on GitHub by clicking the Fork button on https://github.com/cantinilab/scPRINT-2

2. **Clone your fork locally**:
   ```bash
   git clone git@github.com:YOUR_GIT_USERNAME/scPRINT-2.git
   cd scPRINT-2
   ```

3. **Add the upstream remote** to keep your fork synchronized:
   ```bash
   git remote add upstream https://github.com/cantinilab/scPRINT-2
   ```

**Sources:** [CONTRIBUTING.md:31-38]()

---

## Development Environment Setup

### Virtual Environment Creation

The project uses the `uv` package manager for dependency management and virtual environment creation. The `Makefile` provides automation for setup tasks.

**Environment Setup Process**

```mermaid
graph TB
    Start["Start Development"]
    MakeVenv["make virtualenv<br/>Creates .venv directory"]
    Activate["source .venv/bin/activate<br/>Activates environment"]
    MakeInstall["make install<br/>Installs project in dev mode"]
    MakeTest["make test<br/>Verifies installation"]
    Ready["Development Environment Ready"]
    
    Start --> MakeVenv
    MakeVenv --> Activate
    Activate --> MakeInstall
    MakeInstall --> MakeTest
    MakeTest --> Ready
```

**Sources:** [CONTRIBUTING.md:40-51]()

**Step-by-step setup:**

1. **Create virtual environment**:
   ```bash
   make virtualenv
   ```

2. **Activate the environment**:
   ```bash
   source .venv/bin/activate
   ```

3. **Install project in development mode**:
   ```bash
   make install
   ```

4. **Verify installation**:
   ```bash
   make test
   ```

**Sources:** [CONTRIBUTING.md:40-51]()

---

## Development Workflow

### Branch Strategy

All contributions must be developed on feature branches, never directly on `main`. The standard workflow follows this pattern:

**Complete Development Workflow**

```mermaid
graph TB
    Main["main branch"]
    Feature["Feature Branch<br/>git checkout -b my_contribution"]
    Edit["Edit Files<br/>Add/modify code"]
    Format["make fmt<br/>Format code with black & isort"]
    Lint["make lint<br/>Run pep8, black, mypy"]
    Test["make test<br/>Run tests with coverage"]
    Coverage{{"Coverage = 100%?"}}
    Docs["make docs<br/>Build documentation"]
    Commit["git commit<br/>Conventional message"]
    Push["git push origin my_contribution"]
    PR["Create Pull Request<br/>on GitHub"]
    CI["CI Workflow Runs<br/>Automated checks"]
    Review["Code Review<br/>by maintainer"]
    Merge["Merge to main"]
    
    Main --> Feature
    Feature --> Edit
    Edit --> Format
    Format --> Lint
    Lint --> Test
    Test --> Coverage
    Coverage -->|"No"| Edit
    Coverage -->|"Yes"| Docs
    Docs --> Commit
    Commit --> Push
    Push --> PR
    PR --> CI
    CI --> Review
    Review --> Merge
```

**Sources:** [CONTRIBUTING.md:54-96]()

### Development Steps

1. **Create a feature branch**:
   ```bash
   git checkout -b my_contribution
   ```

2. **Make your changes** using your preferred editor (VIM or VSCode recommended)

3. **Format the code**:
   ```bash
   make fmt
   ```

4. **Run the linter**:
   ```bash
   make lint
   ```

5. **Test your changes**:
   ```bash
   make test
   ```

6. **Build documentation locally**:
   ```bash
   make docs
   ```

**Sources:** [CONTRIBUTING.md:54-79]()

---

## Code Quality Standards

### Makefile Targets

The project `Makefile` provides standardized commands for all development tasks. All contributors must use these targets to ensure consistency.

| Target | Command | Description |
|--------|---------|-------------|
| `help` | `make` or `make help` | Display available targets |
| `install` | `make install` | Install project in development mode |
| `fmt` | `make fmt` | Format code using `black` and `isort` |
| `lint` | `make lint` | Run `pep8`, `black`, and `mypy` linters |
| `test` | `make test` | Run tests and generate coverage report |
| `watch` | `make watch` | Run tests automatically on file changes |
| `clean` | `make clean` | Remove build artifacts and cache files |
| `virtualenv` | `make virtualenv` | Create virtual environment |
| `release` | `make release` | Create new semantic version tag |
| `docs` | `make docs` | Build documentation |

**Sources:** [CONTRIBUTING.md:98-119]()

### Linting and Formatting Tools

The project enforces strict code quality through automated tools:

**Code Quality Pipeline**

```mermaid
graph LR
    Code["Source Code<br/>*.py files"]
    Black["black<br/>Code formatter"]
    Isort["isort<br/>Import sorter"]
    Pep8["pep8<br/>Style checker"]
    Mypy["mypy<br/>Type checker"]
    Pass{{"All Checks<br/>Pass?"}}
    Accept["Code Accepted"]
    Reject["Must Fix"]
    
    Code --> Black
    Code --> Isort
    Code --> Pep8
    Code --> Mypy
    Black --> Pass
    Isort --> Pass
    Pep8 --> Pass
    Mypy --> Pass
    Pass -->|"Yes"| Accept
    Pass -->|"No"| Reject
    Reject --> Code
```

**Sources:** [CONTRIBUTING.md:62-68]()

- **black**: Automatic code formatter ensuring consistent style
- **isort**: Sorts and organizes import statements
- **pep8**: Validates adherence to Python style guide (PEP 8)
- **mypy**: Static type checker for type hints

All linters are executed by the `make lint` target and must pass before code can be committed.

**Sources:** [CONTRIBUTING.md:109]()

---

## Testing Requirements

### Coverage Standards

All pull requests **must maintain 100% code coverage**. The `make test` target runs the test suite and generates a coverage report.

```bash
make test
```

This command:
1. Executes the linter (`make lint`) first
2. Runs all tests using `pytest`
3. Generates coverage report showing percentage of code covered

**Coverage verification occurs at:**
- Local development: `make test` output
- CI pipeline: Automated coverage upload to Codecov
- Pull request review: Coverage badge in PR

**Sources:** [CONTRIBUTING.md:69-72](), [CONTRIBUTING.md:111]()

### Test File Organization

Tests are located in the `tests/` directory and must be included in distribution packages:

- Test files follow `test_*.py` naming convention
- Tests use `pytest` framework
- Tests are included in source distributions via `MANIFEST.in`

**Sources:** [MANIFEST.in:4](), [.gitignore:40-52]()

### Test Artifacts

The following test-related files are excluded from version control:

| Pattern | Purpose |
|---------|---------|
| `.coverage*` | Coverage data files |
| `.pytest_cache/` | pytest cache directory |
| `htmlcov/` | HTML coverage reports |
| `coverage.xml` | XML coverage reports |
| `*.cover` | Coverage result files |
| `.hypothesis/` | Hypothesis test generation cache |
| `tests/out_*.h5ad` | Test output AnnData files |
| `tests/data/step_0__predict_part_0_0.h5ad` | Generated test predictions |

**Sources:** [.gitignore:40-52](), [.gitignore:171](), [.gitignore:183]()

---

## Commit Conventions

### Conventional Commits

scPRINT-2 follows the [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/) specification for all commit messages. This standardization enables automated changelog generation and semantic versioning.

**Commit Message Structure:**

```
<type>(<scope>): <description> [emoji]

[optional body]

[optional footer]
```

**Commit Message Types**

| Type | Purpose | Example |
|------|---------|---------|
| `feat` | New feature | `feat(embedder): add multi-scale embedding extraction` |
| `fix` | Bug fix | `fix(dataloader): correct gene vocabulary alignment` |
| `docs` | Documentation only | `docs(api): update Denoiser class docstrings` |
| `style` | Code style/formatting | `style(model): format attention mechanism` |
| `refactor` | Code restructuring | `refactor(loss): simplify ZINB calculation` |
| `perf` | Performance improvement | `perf(collator): optimize batch padding` |
| `test` | Test additions/changes | `test(gninfer): add attention extraction tests` |
| `chore` | Build/tooling changes | `chore(deps): update pytorch to 2.1.0` |
| `ci` | CI/CD changes | `ci(actions): add coverage upload step` |

**Sources:** [CONTRIBUTING.md:81-86]()

### Example Commits

```bash
# Feature addition with emoji
git commit -m "feat(gninfer): implement sinkhorn attention preprocessing 🎉"

# Bug fix with scope
git commit -m "fix(preprocessor): handle missing genes in vocabulary"

# Documentation update
git commit -m "docs(contributing): add commit convention table"

# Breaking change (adds BREAKING CHANGE footer)
git commit -m "feat(model)!: change attention head dimension

BREAKING CHANGE: attention_heads parameter now expects dimension per head"
```

**Sources:** [CONTRIBUTING.md:86]()

---

## Pull Request Process

### Creating a Pull Request

**Pull Request Workflow with CI**

```mermaid
graph TB
    Push["git push origin my_contribution"]
    GH["GitHub Interface"]
    CreatePR["Click 'Pull Request' button"]
    PRCreated["Pull Request Created"]
    
    subgraph "Automated CI Checks"
        FreeDisk["Free Disk Space<br/>Remove Android, .NET"]
        InstallDeps["Install Dependencies<br/>make virtualenv"]
        RunLint["make lint<br/>Code quality checks"]
        RunTest["make test<br/>Test suite execution"]
        Coverage["Upload Coverage<br/>to Codecov"]
    end
    
    CIPass{{"CI Checks<br/>Pass?"}}
    Review["Code Review<br/>by Maintainer"]
    Changes["Request Changes"]
    Approved["Approved"]
    Merge["Merge to main"]
    
    Push --> GH
    GH --> CreatePR
    CreatePR --> PRCreated
    PRCreated --> FreeDisk
    FreeDisk --> InstallDeps
    InstallDeps --> RunLint
    RunLint --> RunTest
    RunTest --> Coverage
    Coverage --> CIPass
    CIPass -->|"No"| Changes
    CIPass -->|"Yes"| Review
    Review --> Changes
    Review --> Approved
    Changes --> Push
    Approved --> Merge
```

**Sources:** [CONTRIBUTING.md:92-96]()

### Steps to Submit

1. **Push your branch**:
   ```bash
   git push origin my_contribution
   ```

2. **Create pull request**:
   - Navigate to https://github.com/cantinilab/scPRINT-2
   - Click "Pull Request" button
   - Select your branch as source
   - Fill in PR description explaining changes

3. **Wait for CI execution**:
   - GitHub Actions automatically runs
   - Linting checks execute
   - Test suite runs
   - Coverage report uploads to Codecov

4. **Address review feedback**:
   - Maintainers review code
   - Make requested changes
   - Push additional commits to same branch

**Sources:** [CONTRIBUTING.md:88-96]()

### Pre-submission Checklist

Before submitting a pull request, verify:

- [ ] `make fmt` applied successfully
- [ ] `make lint` passes with no errors
- [ ] `make test` shows 100% coverage
- [ ] `make docs` builds without errors
- [ ] Commit messages follow conventional format
- [ ] New functionality has corresponding tests
- [ ] Documentation updated for API changes
- [ ] No ignored files (from `.gitignore`) committed

**Sources:** [CONTRIBUTING.md:62-79]()

---

## Release Process

### Semantic Versioning

scPRINT-2 uses [semantic versioning](https://semver.org/) with the format `X.Y.Z`:

- **X (Major)**: Breaking changes incompatible with previous versions
- **Y (Minor)**: New features with backward compatibility
- **Z (Patch)**: Bug fixes with backward compatibility

**Sources:** [CONTRIBUTING.md:123-124]()

### Creating a Release

**Release Automation Pipeline**

```mermaid
graph TB
    LocalChanges["Local Changes<br/>committed and tested"]
    MakeRelease["make release<br/>Interactive version prompt"]
    EnterVersion["Enter Version<br/>e.g., 0.1.1"]
    
    subgraph "Automated Steps"
        UpdateChangelog["Update HISTORY.md<br/>Changelog generation"]
        CreateTag["Create Git Tag<br/>X.Y.Z"]
        PushTag["Push Tag to GitHub"]
        GitHubRelease["GitHub Creates Release<br/>release.yml workflow"]
        BuildPackage["uv build<br/>Build distribution"]
        PublishPyPI["uv publish<br/>Upload to PyPI"]
    end
    
    PyPILive["Package Live on PyPI<br/>pip install scprint2"]
    
    LocalChanges --> MakeRelease
    MakeRelease --> EnterVersion
    EnterVersion --> UpdateChangelog
    UpdateChangelog --> CreateTag
    CreateTag --> PushTag
    PushTag --> GitHubRelease
    GitHubRelease --> BuildPackage
    BuildPackage --> PublishPyPI
    PublishPyPI --> PyPILive
```

**Sources:** [CONTRIBUTING.md:121-145]()

### Release Steps

1. **Ensure all changes are committed**:
   - All tests passing
   - Conventional commit messages used
   - Documentation updated

2. **Initiate release**:
   ```bash
   make release
   ```

3. **Specify version number** when prompted:
   ```
   Enter version (e.g., 0.1.1): 0.2.0
   ```

4. **Automated actions occur**:
   - Local `HISTORY.md` updated with changelog
   - All unstaged changes committed
   - Git tag created (`v0.2.0`)
   - Tag pushed to remote
   - GitHub Actions `release.yml` workflow triggered
   - Package built with `uv build`
   - Package published to PyPI with `uv publish`

**Sources:** [CONTRIBUTING.md:133-145]()

### PyPI Token Configuration

For automated PyPI publishing to work, maintainers must configure a `PIPY_API_TOKEN` secret in the repository settings:

1. Generate API token at https://pypi.org/account/
2. Add to repository at Settings > Secrets > Actions
3. Name the secret exactly `PIPY_API_TOKEN`

**Sources:** [CONTRIBUTING.md:127-130]()

---

## Ignored Files and Artifacts

### Distribution and Build Artifacts

The project excludes standard Python build artifacts from version control:

| Category | Patterns |
|----------|----------|
| Compiled Python | `__pycache__/`, `*.py[cod]`, `*$py.class`, `*.so` |
| Distribution | `build/`, `dist/`, `*.egg-info/`, `*.egg`, `wheels/` |
| Package Management | `.installed.cfg`, `MANIFEST` |

**Sources:** [.gitignore:1-28]()

### Development Artifacts

| Category | Patterns |
|----------|----------|
| Virtual Environments | `.venv/`, `venv/`, `env/`, `ENV/` |
| IDE Settings | `.spyderproject/`, `.ropeproject/`, `.vscode/` |
| OS Files | `.DS_Store` |

**Sources:** [.gitignore:104-133]()

### Testing and Coverage

Testing artifacts excluded from version control:

- `.coverage`, `.coverage.*`
- `htmlcov/`
- `.pytest_cache/`
- `.hypothesis/`
- `coverage.xml`
- `*.cover`, `*.py,cover`

**Sources:** [.gitignore:40-52]()

### Project-Specific Exclusions

scPRINT-2 excludes numerous project-specific artifacts:

**Data and Model Files:**
- `*.h5ad` (AnnData files)
- `*.ckpt` (model checkpoints)
- `*.npy`, `*.npz` (NumPy arrays)
- `*.joblib`, `*.pkl` (serialized objects)
- `*.parquet` (except specific kept files)
- `*.dataset`, `*.arrow` (dataset formats)

**Temporary and Log Files:**
- `wandb/*` (Weights & Biases logs)
- `lightning_logs/` (PyTorch Lightning logs)
- `slurm-*.out` (SLURM job outputs)
- `step_*.h5ad` (intermediate outputs)
- `metrics_*.json` (evaluation metrics)

**Database and Cache:**
- `*/.lamindb/`, `*.lndb` (lamindb databases)
- `.lr_find_*` (learning rate finder outputs)

**Sources:** [.gitignore:134-221]()

---

## Current Development Priorities

The following items represent active development goals and areas where contributions are particularly welcome:

### Short-term Priorities

1. **Train scPRINT-large model** with full 1.6B parameters
2. **Debug and re-test attention bias matrices** for spatial relationships
3. **Implement criss-cross attention** for improved gene network extraction
4. **Investigate ESM3 vs ESM2** gene embeddings for models without gene locations
5. **Encode DNA-level information** using DNA-LM for non-coding genes
6. **Predict kinetics** by adding MLP on output gene embeddings

**Sources:** [CONTRIBUTING.md:3-9]()

### Fine-tuning Example Notebooks

1. **Classification from embeddings** for additional labels (DepMap/TCGA diseases)
2. **New classes prediction** including TCGA patient survival curves
3. **Genetic perturbations** prediction fine-tuning
4. **Molecular perturbations** prediction fine-tuning

**Sources:** [CONTRIBUTING.md:11-16]()

### Long-term Goals

1. **Spatial neighbors integration** with spatial information in loss function
2. **Diffusion denoising process** for non-Gaussian distributions

**Sources:** [CONTRIBUTING.md:18-21]()

---

## Summary

Contributing to scPRINT-2 follows a structured workflow designed to maintain code quality and project consistency:

1. Fork and clone the repository
2. Set up virtual environment with `make virtualenv`
3. Create feature branch for changes
4. Format with `make fmt`, lint with `make lint`, test with `make test`
5. Ensure 100% test coverage
6. Use conventional commit messages
7. Submit pull request and address review feedback
8. Releases automated via `make release` and GitHub Actions

For specific development tasks like training models or running benchmarks, refer to the [Training](#6) and [Deployment](#7) sections. For understanding the CI/CD automation, see [CI/CD Pipeline](#8.2).

**Sources:** [CONTRIBUTING.md:1-146]()

---