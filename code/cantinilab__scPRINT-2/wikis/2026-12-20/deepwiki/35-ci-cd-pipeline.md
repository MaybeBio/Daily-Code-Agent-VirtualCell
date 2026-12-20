# CI/CD Pipeline

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/main.yml](.github/workflows/main.yml)
- [.github/workflows/release.yml](.github/workflows/release.yml)
- [CONTRIBUTING.md](CONTRIBUTING.md)
- [MANIFEST.in](MANIFEST.in)
- [scprint2/cli.py](scprint2/cli.py)

</details>



## Purpose and Scope

This document describes the automated Continuous Integration and Continuous Deployment (CI/CD) pipeline for scPRINT-2, implemented using GitHub Actions. The pipeline automates code quality checks, testing, and package distribution to PyPI.

For information about the broader development workflow and local testing, see [Development](#8) and [Testing](#8.3). For contributing guidelines and pull request procedures, see [Contributing Guidelines](#8.1).

## Overview

The scPRINT-2 CI/CD pipeline consists of two primary GitHub Actions workflows that automate quality assurance and release processes:

```mermaid
graph TB
    subgraph "Developer Actions"
        GitPush["Git Push/PR<br/>to main branch"]
        TagPush["Tag Push<br/>v*.*.*"]
    end
    
    subgraph "CI Workflow"
        CITrigger["CI Workflow Trigger<br/>main.yml"]
        FreeDisk["Free Disk Space"]
        SetupEnv["Setup Environment<br/>uv + Python 3.11"]
        MakeVenv["make virtualenv"]
        MakeLint["make lint"]
        MakeTest["make test"]
        CodecovUpload["Upload to Codecov"]
    end
    
    subgraph "CD Workflow"
        CDTrigger["Release Workflow Trigger<br/>release.yml"]
        GenChangelog["Generate Changelog<br/>release_message.sh"]
        CreateRelease["Create GitHub Release"]
        UVBuild["uv build"]
        UVPublish["uv publish<br/>to PyPI"]
    end
    
    subgraph "Outputs"
        CIPass["CI Status:<br/>✓ Lint Pass<br/>✓ Tests Pass<br/>✓ Coverage Report"]
        PyPIPackage["PyPI Package<br/>pip install scprint2"]
        GitHubRelease["GitHub Release<br/>with Changelog"]
    end
    
    GitPush --> CITrigger
    CITrigger --> FreeDisk
    FreeDisk --> SetupEnv
    SetupEnv --> MakeVenv
    MakeVenv --> MakeLint
    MakeLint --> MakeTest
    MakeTest --> CodecovUpload
    CodecovUpload --> CIPass
    
    TagPush --> CDTrigger
    CDTrigger --> GenChangelog
    GenChangelog --> CreateRelease
    CreateRelease --> UVBuild
    UVBuild --> UVPublish
    UVPublish --> PyPIPackage
    CreateRelease --> GitHubRelease
    
    style CITrigger fill:#f9f9f9
    style CDTrigger fill:#f9f9f9
```

**Diagram: Overall CI/CD Pipeline Architecture**

Sources: [.github/workflows/main.yml:1-59](), [.github/workflows/release.yml:1-49]()

## Continuous Integration Workflow

### Workflow Configuration

The CI workflow is defined in `.github/workflows/main.yml` and runs automatically on push or pull request events to the `main` branch. It can also be manually triggered via `workflow_dispatch`.

```mermaid
graph LR
    subgraph "Trigger Events"
        PushMain["push:<br/>branches: [main]"]
        PRMain["pull_request:<br/>branches: [main]"]
        Manual["workflow_dispatch"]
    end
    
    subgraph "Job Matrix"
        Matrix["strategy:<br/>python-version: ['3.11']<br/>os: [ubuntu-latest]<br/>fail-fast: true"]
    end
    
    subgraph "Execution"
        Runner["runs-on:<br/>ubuntu-latest"]
    end
    
    PushMain --> Matrix
    PRMain --> Matrix
    Manual --> Matrix
    Matrix --> Runner
```

**Diagram: CI Workflow Triggers and Configuration**

Sources: [.github/workflows/main.yml:6-23]()

### Build Steps

The CI workflow executes the following steps in sequence:

```mermaid
graph TB
    Step1["actions/checkout@v4<br/>Clone repository"]
    Step2["jlumbroso/free-disk-space@main<br/>Free Disk Space (Ubuntu)"]
    Step3["astral-sh/setup-uv@v3<br/>Install uv package manager"]
    Step4["actions/setup-python@v5<br/>Setup Python 3.11"]
    Step5["make virtualenv<br/>Create virtual environment"]
    Step6["make lint<br/>Run linter"]
    Step7["make test<br/>Run tests"]
    Step8["codecov/codecov-action@v5<br/>Upload coverage"]
    
    Step1 --> Step2
    Step2 --> Step3
    Step3 --> Step4
    Step4 --> Step5
    Step5 --> Step6
    Step6 --> Step7
    Step7 --> Step8
    
    Step2 -.removes.-> Android["Android SDK<br/>~6GB"]
    Step2 -.removes.-> DotNet[".NET Runtime"]
    Step2 -.removes.-> Haskell["Haskell GHC"]
    Step2 -.removes.-> DockerImages["Docker Images"]
```

**Diagram: CI Workflow Sequential Steps**

Sources: [.github/workflows/main.yml:24-58]()

#### Step 1: Repository Checkout

The workflow begins by checking out the repository using `actions/checkout@v4`.

Sources: [.github/workflows/main.yml:25]()

#### Step 2: Disk Space Management

To prevent disk space issues during testing, the workflow uses `jlumbroso/free-disk-space@main` to remove unnecessary tools:

| Component | Removed | Disk Space Freed |
|-----------|---------|------------------|
| Android SDK | ✓ | ~6 GB |
| .NET Runtime | ✓ | Variable |
| Haskell GHC | ✓ | Variable |
| Docker Images | ✓ | Variable |
| Tool Cache | ✗ | N/A |
| Large Packages | ✗ | N/A |
| Swap Storage | ✗ | N/A |

Sources: [.github/workflows/main.yml:26-39]()

#### Step 3: Package Manager Installation

The workflow installs the `uv` package manager, which is used throughout the scPRINT-2 project for dependency management and package building.

Sources: [.github/workflows/main.yml:40-41]()

#### Step 4: Python Environment Setup

Python 3.11 is configured using `actions/setup-python@v5` with the version specified in the matrix strategy.

Sources: [.github/workflows/main.yml:42-44]()

#### Step 5: Virtual Environment Creation

The `make virtualenv` command creates a virtual environment with all necessary dependencies installed.

Sources: [.github/workflows/main.yml:45-47]()

#### Step 6: Linting

The `make lint` command runs code quality checks using the `ruff` linter. The step is configured with `continue-on-error: false`, meaning the workflow will fail if linting issues are detected.

Sources: [.github/workflows/main.yml:48-50]()

#### Step 7: Testing

The `make test` command executes the test suite using `pytest`. This step also fails the workflow if tests do not pass.

Sources: [.github/workflows/main.yml:51-53]()

#### Step 8: Coverage Upload

Test coverage results are uploaded to Codecov using `codecov/codecov-action@v5`. The workflow is configured to fail if coverage upload encounters an error, requiring a `CODECOV_TOKEN` secret.

Sources: [.github/workflows/main.yml:54-58]()

## Continuous Deployment Workflow

### Release Workflow Configuration

The release workflow is defined in `.github/workflows/release.yml` and triggers on tag pushes matching the pattern `v*.*.*` (e.g., `v1.0.0`, `v2.3.1`). It consists of two dependent jobs: `release` and `deploy`.

```mermaid
graph TB
    subgraph "Trigger"
        TagPush["push:<br/>tags: ['*']"]
        Manual["workflow_dispatch"]
    end
    
    subgraph "Job: release"
        ReleaseJob["name: Create Release<br/>runs-on: ubuntu-latest<br/>permissions: contents: write"]
        Checkout1["actions/checkout@v4<br/>fetch-depth: 0"]
        Changelog["Generate Changelog<br/>.github/release_message.sh"]
        GHRelease["softprops/action-gh-release@v1<br/>body_path: release_message.md"]
    end
    
    subgraph "Job: deploy"
        DeployJob["needs: release<br/>runs-on: ubuntu-latest<br/>python-version: ['3.11']"]
        Checkout2["actions/checkout@v4"]
        SetupUV["astral-sh/setup-uv@v3"]
        SetupPy["actions/setup-python@v5"]
        Build["uv build"]
        Publish["uv publish<br/>-u __token__<br/>-p POETRY_TOKEN"]
    end
    
    TagPush --> ReleaseJob
    Manual --> ReleaseJob
    ReleaseJob --> Checkout1
    Checkout1 --> Changelog
    Changelog --> GHRelease
    
    GHRelease --> DeployJob
    DeployJob --> Checkout2
    Checkout2 --> SetupUV
    SetupUV --> SetupPy
    SetupPy --> Build
    Build --> Publish
```

**Diagram: Release Workflow Jobs and Dependencies**

Sources: [.github/workflows/release.yml:1-49]()

### Release Job

The `release` job creates a GitHub release with an automatically generated changelog:

1. **Full History Checkout**: Uses `fetch-depth: 0` to retrieve complete git history for changelog generation
2. **Changelog Generation**: Executes `.github/release_message.sh` script to generate release notes
3. **GitHub Release Creation**: Uses `softprops/action-gh-release@v1` to create a release with the generated changelog

Sources: [.github/workflows/release.yml:13-29]()

### Deploy Job

The `deploy` job depends on successful completion of the `release` job and handles package distribution:

```mermaid
graph LR
    subgraph "Build Process"
        UVBuild["uv build"]
        BuildOutput["Generates:<br/>dist/*.whl<br/>dist/*.tar.gz"]
    end
    
    subgraph "Publish Process"
        UVPublish["uv publish"]
        Credentials["Credentials:<br/>-u __token__<br/>-p POETRY_TOKEN"]
        PyPIUpload["Upload to PyPI"]
    end
    
    UVBuild --> BuildOutput
    BuildOutput --> UVPublish
    Credentials --> UVPublish
    UVPublish --> PyPIUpload
```

**Diagram: Package Build and Publish Process**

The deployment command executes:
```
uv build && uv publish -u __token__ -p ${{ secrets.POETRY_TOKEN }}
```

This creates distribution packages and uploads them to PyPI using the configured authentication token.

Sources: [.github/workflows/release.yml:31-49]()

### Required Secrets

The release workflow requires the following GitHub secrets to be configured:

| Secret Name | Purpose | Usage |
|-------------|---------|-------|
| `CODECOV_TOKEN` | Authenticate with Codecov | CI workflow coverage upload |
| `POETRY_TOKEN` | Authenticate with PyPI | CD workflow package publishing |

Sources: [.github/workflows/main.yml:58](), [.github/workflows/release.yml:48](), [CONTRIBUTING.md:128-130]()

## Integration with Development Workflow

### Local Development Commands

The CI/CD pipeline integrates with the local development workflow through standardized `make` commands:

| Make Command | CI/CD Usage | Local Usage | Purpose |
|--------------|-------------|-------------|---------|
| `make virtualenv` | CI Step 5 | Developer setup | Create virtual environment with dependencies |
| `make lint` | CI Step 6 | Pre-commit check | Run ruff linter for code quality |
| `make test` | CI Step 7 | Pre-commit check | Execute pytest suite with coverage |
| `make fmt` | Not automated | Pre-commit format | Format code using black & isort |

Sources: [.github/workflows/main.yml:46-52](), [CONTRIBUTING.md:98-119]()

### Release Process

The automated release process follows semantic versioning and integrates with the development workflow:

```mermaid
graph TB
    subgraph "Developer Actions"
        Changes["Make changes<br/>following conventional commits"]
        Tests["Run make test<br/>locally"]
        Release["Run make release<br/>prompts for version"]
    end
    
    subgraph "Automated Actions"
        UpdateChangelog["Update HISTORY.md<br/>Commit unstaged changes"]
        CreateTag["Create git tag<br/>X.Y.Z format"]
        PushTag["Push tag to remote"]
    end
    
    subgraph "CI/CD Triggered"
        CIRun["CI workflow validates"]
        ReleaseWorkflow["Release workflow executes"]
        GitHubRelease["GitHub release created"]
        PyPIPublish["Package published to PyPI"]
    end
    
    Changes --> Tests
    Tests --> Release
    Release --> UpdateChangelog
    UpdateChangelog --> CreateTag
    CreateTag --> PushTag
    PushTag --> CIRun
    PushTag --> ReleaseWorkflow
    ReleaseWorkflow --> GitHubRelease
    ReleaseWorkflow --> PyPIPublish
```

**Diagram: Complete Release Process Flow**

Sources: [CONTRIBUTING.md:121-145]()

### Commit Message Conventions

The project uses [conventional commit messages](https://www.conventionalcommits.org/en/v1.0.0/) for changelog generation. Example format:

```
fix(package): update setup.py arguments 🎉
feat(model): add new attention mechanism
docs(api): update embedder documentation
```

Sources: [CONTRIBUTING.md:82-86]()

## Timeout Configurations

The CI/CD pipeline includes timeout configurations for distributed training scenarios, though these primarily affect the training execution rather than CI/CD itself:

```python
TIMEOUT = 3600 * 9  # 9 hours in seconds
```

This timeout is configured for:
- `NCCL_TIMEOUT`
- `TORCH_DISTRIBUTED_TIMEOUT`
- `PL_TRAINER_STRATEGY_TIMEOUT`

Sources: [scprint2/cli.py:25](), [scprint2/cli.py:349-354]()

## Package Manifest

The package distribution includes specific files and directories as defined in `MANIFEST.in`:

```
include LICENSE
include HISTORY.md
include Containerfile
graft tests
graft scprint2
```

This ensures that license information, changelog, container configuration, test suite, and source code are included in the distributed package.

Sources: [MANIFEST.in:1-6]()

## Workflow Permissions

The release workflow requires specific permissions for creating GitHub releases:

```yaml
permissions:
  contents: write
```

This allows the workflow to create releases and upload release assets.

Sources: [.github/workflows/release.yml:16-17]()

## Manual Workflow Triggers

Both CI and CD workflows support manual triggering via `workflow_dispatch`, allowing developers to run workflows on-demand from the GitHub Actions interface.

Sources: [.github/workflows/main.yml:14](), [.github/workflows/release.yml:10]()

---