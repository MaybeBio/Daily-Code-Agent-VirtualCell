

This page documents how the helical repository verifies correctness before code reaches users: the structure of the pytest suite under `ci/tests/`, the recurring testing patterns applied to foundation models, the two GitHub Actions pipelines (`main.yml` for contributions, `release.yml` for publishing), and the environment management decisions that keep a 14-model SDK reproducible. It is the operational counterpart to [Adding a New Model](21-adding-a-new-model) — once you add a model, this is the machinery that proves it works.

## The Quality Pyramid: Four Verification Layers

Helical's testing strategy is a four-layer pyramid, escalating from fast, fully-mocked unit tests to full GPU model execution. Each layer trades speed for realism, and the CI pipeline is structured so cheaper layers gate the expensive ones.

```mermaid
graph TB
    subgraph L1["Layer 1 — Unit (CPU, mocked, seconds)"]
        U["ci/tests/test_utils/<br/>Downloader, mapping, attn backend,<br/>converter, transformer encoder"]
    end
    subgraph L2["Layer 2 — Component (weights loaded, mocked forward)"]
        C["ci/tests/test_* per model<br/>config validation, process_data,<br/>tokenization, embedding math"]
    end
    subgraph L3["Layer 3 — Integration (GPU, real inference)"]
        I["examples/run_models/*.py<br/>examples/fine_tune_models/*.py<br/>every model end-to-end on CUDA"]
    end
    subgraph L4["Layer 4 — Notebook (GPU, executed tutorials)"]
        N["pytest --nbmake examples/notebooks/*.ipynb<br/>datasets reduced via sed"]
    end
    L1 --> L2 --> L3 --> L4
    N --> G{"ci aggregate gate"}
    I --> G
    C --> G
    U --> G
```

The gate semantics are deliberate: the unit layer runs first and everything downstream `needs` it, so a broken utility fails the pipeline in minutes rather than after an hour of GPU inference. A final aggregate job named `ci` runs `if: always()` and exits non-zero if any dependency job failed or was cancelled — this gives branch protection a single, reliable status check regardless of job ordering [main.yml](.github/workflows/main.yml#L215-L264).

Sources: [.github/workflows/main.yml](.github/workflows/main.yml#L17-L264), [ci/tests/test_utils/test_downloader.py](ci/tests/test_utils/test_downloader.py#L1-L217)

## Test Suite Organization: One Directory Per Model

The suite mirrors the `helical/models/` package structure exactly. Every model gets a `ci/tests/test_<model>/` directory, shared utilities get `test_utils/`, and static fixtures live in `data/`. This one-to-one mapping means a contributor adding a model in `helical/models/<name>/` has an unambiguous home for its tests — the same convention documented in [Adding a New Model](21-adding-a-new-model).

| Directory | Scope | Representative coverage |
|---|---|---|
| `test_utils/` | Core infrastructure | HTTP downloader semantics, Ensembl mapping, attention backend selection, AnnData↔HF converters |
| `test_geneformer/` | scRNA foundation model | Config validation, tokenizer, gene-ID mapping, embedding modes, fine-tuning |
| `test_caduceus/` | DNA / state-space | Model-name validation, CUDA-guard errors, tokenization, save/load roundtrip |
| `test_c2s/` | LLM-backed cell model | Init variants (quantization, attention impl), process_data, embedding shape/attn contracts |
| `test_nicheformer/`, `test_tahoe/`, `test_scgpt/`, `test_uce/`, `test_transcriptformer/`, `test_genept/` | Remaining models | Config, tokenizer, model, fine-tuning, and model-specific regression tests |
| `test_evo2/`, `test_helix_mrna/`, `test_hyena_dna/`, `test_mamba2_mrna/` | DNA / mRNA models | Model + fine-tuning suites |
| `data/` | Static fixtures | `cell_type_sample.h5ad`, `geneformer_sample_embeddings.txt`, `prompts.csv` |

A few suites carry local fixtures too — for example, `test_scgpt/` ships its own `vocab.json`, keeping the tokenizer test self-contained rather than dependent on a downloaded checkpoint [ci structure](ci/tests).

Sources: [ci/tests/test_utils](ci/tests/test_utils), [ci/tests/test_scgpt](ci/tests/test_scgpt), [ci/tests](ci/tests/data)

## Recurring Testing Patterns Across Model Suites

Model tests follow a shared playbook. The table below compares the four dominant patterns; every model suite uses some combination of them, and understanding them lets you read any test file in the repo.

| Pattern | Mechanism | What it protects | Where seen |
|---|---|---|---|
| **Optional-import guard** | `try: import ... except: unavailable = True` + `@pytest.mark.skipif` | Suite skips cleanly when an optional extra (e.g. `mamba-ssm` for Caduceus) is not installed | [test_caduceus_model.py](ci/tests/test_caduceus/test_caduceus_model.py#L5-L13) |
| **CUDA simulation** | `mocker.patch.object(torch.cuda, "is_available", return_value=True/False)` | CPU-only environments exercise CUDA-guard code paths; absence of GPU raises `RuntimeError` deterministically | [test_caduceus_model.py](ci/tests/test_caduceus/test_caduceus_model.py#L49-L57) |
| **Mocked forward pass** | `mocker.patch.object(geneformer.model, "forward", return_value=mock_embeddings)` | Embedding aggregation math (`cell`/`gene`/`cls` modes) verified against hand-computed values without GPU inference | [test_geneformer_model.py](ci/tests/test_geneformer/test_geneformer_model.py#L144-L171) |
| **Real-weights smoke** | Module-scope instantiation of actual model + real AnnData slice | Config/weight-loading integration verified on every run | [test_geneformer_model.py](ci/tests/test_geneformer/test_geneformer_model.py#L13-L17) |

Beyond these, three structural conventions recur. First, **error contracts are tested as explicitly as happy paths**: invalid model names must raise `ValueError` from config constructors, missing `ensembl_id` columns raise `KeyError`, and unmappable gene symbols raise `ValueError` [test_geneformer_model.py](ci/tests/test_geneformer/test_geneformer_model.py#L99-L134), [test_caduceus_model.py](ci/tests/test_caduceus/test_caduceus_model.py#L32-L46). Second, **expensive model objects are shared via module-scoped fixtures** — `test_c2s.py` builds the model, the AnnData slice, and processed datasets once per module and reuses them across test classes (`TestInit`, `TestProcessData`, `TestGetEmbeddings`), keeping suite runtime tractable despite LLM-backed inference [test_c2s.py](ci/tests/test_c2s/test_c2s.py#L10-L50). Third, **GPU-only branches are conditionally skipped rather than failed**: C2S attention-implementation tests carry `@pytest.mark.skipif(not torch.cuda.is_available(), reason="CUDA not available")`, so the same suite is green on laptops and exhaustive on CI runners [test_c2s.py](ci/tests/test_c2s/test_c2s.py#L81-L107).

> [!TIP]
> Because tests at module scope (like the Geneformer real-weights instantiation) execute at *collection* time, the CI downloads all weights **before** invoking pytest — test collection itself would otherwise hit the network. Keep module-scope side effects cheap and cache-dependent.

Sources: [ci/tests/test_caduceus/test_caduceus_model.py](ci/tests/test_caduceus/test_caduceus_model.py#L1-L117), [ci/tests/test_geneformer/test_geneformer_model.py](ci/tests/test_geneformer/test_geneformer_model.py#L1-L200), [ci/tests/test_c2s/test_c2s.py](ci/tests/test_c2s/test_c2s.py#L1-L200)

## Infrastructure Unit Testing: The Downloader and Attention Backend

The `test_utils/` suite is where helical's engineering rigor is most visible, because these tests verify *semantic contracts* of components every model depends on. The downloader tests simulate HTTP entirely — `downloader.session` is replaced with `mock.Mock` objects that emit constructed `requests.Response` instances with real `ETag`/`Content-Length` headers [test_downloader.py](ci/tests/test_utils/test_downloader.py#L16-L49) — and then assert properties that would be nearly impossible to test against live network:

- **Atomicity**: during a streaming download the destination file must *not* exist; it appears only after completion, and the partial file is cleaned up [test_downloader.py](ci/tests/test_utils/test_downloader.py#L52-L65).
- **Crash safety**: a mid-stream `ConnectionError` leaves the cache directory empty — no corrupt half-downloads [test_downloader.py](ci/tests/test_utils/test_downloader.py#L68-L80).
- **Offline resilience**: if the remote is unreachable (`ConnectionError`, `Timeout`, or S3 error bodies with no ETag) but a valid cached copy exists, the cache is kept and no re-download is attempted [test_downloader.py](ci/tests/test_utils/test_downloader.py#L115-L133).
- **Single validation per process**: two `Downloader` instances share one HEAD request and one MD5 checksum per file, enforced via `mock.patch.object(Downloader, "_md5_checksum", wraps=...)` call counting [test_downloader.py](ci/tests/test_utils/test_downloader.py#L83-L95).
- **Timeout enforcement**: the HEAD request must carry the module's `HEAD_TIMEOUT_SECONDS` [test_downloader.py](ci/tests/test_utils/test_downloader.py#L193-L197).

The attention backend tests apply the same contract style to `select_attn_backend` — the central router documented in [Attention Backends and GPU Acceleration](20-attention-backends-and-gpu-acceleration). Each test pins one routing rule: `output_attentions=True` forces `eager` + `float32` regardless of FA2 availability; a model that supports FA2 gets `flash_attention_2` + `bfloat16`; a model *without* HF FA2 dispatch (e.g. `BertForMaskedLM`) must get `sdpa` — the test docstring explicitly calls this a "regression guard" against a hard `ValueError` from transformers; and CPU always degrades to `sdpa` [test_attn_backend.py](ci/tests/test_utils/test_attn_backend.py#L13-L48).

```mermaid
graph LR
    T["test_attn_backend.py"] -->|"asserts"| S["select_attn_backend()"]
    S -->|"output_attentions=True"| E["eager / fp32"]
    S -->|"cuda + supports_fa2"| FA["flash_attention_2 / bf16"]
    S -->|"no FA2 dispatch"| SD["sdpa (regression guard)"]
    S -->|"cpu"| SD
    D["test_downloader.py"] -->|"asserts"| DL["Downloader"]
    DL --> A["atomic install"]
    DL --> B["offline keeps cache"]
    DL --> C["1 HEAD + 1 MD5 per file"]
```

Sources: [ci/tests/test_utils/test_downloader.py](ci/tests/test_utils/test_downloader.py#L1-L217), [ci/tests/test_utils/test_attn_backend.py](ci/tests/test_utils/test_attn_backend.py#L1-L49)

## Checkpoint Lifecycle Testing: Save, Load, Verify, Clean Up

Fine-tuning tests verify the checkpoint contract end-to-end on real weights. The Caduceus save/load test instantiates a `CaduceusFineTuningModel` with a `RegressionHead` of output size 10, saves to disk, reloads, and asserts the *semantic* post-conditions: both the backbone and the head are back in eval mode, the head type and output size survive the roundtrip, and state dicts are non-null [test_fine_tuning.py](ci/tests/test_caduceus/test_fine_tuning.py#L13-L27). Critically, the test wraps everything in `try/finally` and deletes the `.pt` artifact regardless of pass/fail — a small discipline that keeps CI runners from accumulating artifacts across runs, and one worth imitating in your own suites for models listed in [Fine-Tuning Heads](11-fine-tuning-heads) and [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading).

Sources: [ci/tests/test_caduceus/test_fine_tuning.py](ci/tests/test_caduceus/test_fine_tuning.py#L1-L28), [ci/tests/test_geneformer/test_fine_tuning.py](ci/tests/test_geneformer/test_fine_tuning.py)

## Test Asset Management: `ci/download_all.py`

CI jobs that touch models are preceded by an explicit warm-cache step. The runner executes `python ci/download_all.py`, which drives the library's own `Downloader` (from [Weight Downloading and Caching](10-weight-downloading-and-caching)) to pre-fetch every artifact the suites need: UCE model + species protein embeddings, scGPT vocabulary + checkpoint, all Geneformer v1/v2 token dictionaries and per-model configs/weights, HyenaDNA checkpoints, all 12 Caduceus safetensors variants, GenePT embeddings, and two datasets pulled via direct link — `yolksac_human.h5ad` from HuggingFace and a small Nicheformer bladder sample from CELLxGENE [download_all.py](ci/download_all.py#L57-L144). The Geneformer downloads are factored into a helper that builds file lists per version, with version-specific weight formats (`pytorch_model.bin` for v1, `model.safetensors` for v2) [download_all.py](ci/download_all.py#L8-L54).

```mermaid
sequenceDiagram
    participant CI as CI Job
    participant DA as ci/download_all.py
    participant DL as helical Downloader
    participant Cache as Local Cache
    CI->>DA: python ci/download_all.py
    DA->>DL: download_via_name(uce/4layer_model.torch, ...)
    DL->>Cache: valid? skip / stale? replace
    DA->>DL: download_geneformer_models() (v1+v2)
    DA->>DL: download_via_link(yolksac_human.h5ad)
    DA-->>CI: return True
    CI->>CI: pytest ci/ (tests hit warm cache)
```

Because the cache validates via ETag/MD5, re-running this script on an already-warm runner is cheap — it degenerates to a handful of HEAD requests — which is exactly the behavior the downloader unit tests guarantee.

Sources: [ci/download_all.py](ci/download_all.py#L1-L149), [.github/workflows/main.yml](.github/workflows/main.yml#L41-L44)

## The Contribution Pipeline: `main.yml`

CI runs on every pull request targeting `main`, with three deliberate hygiene measures up front: a `concurrency` group cancels superseded runs on the same PR ref ("to free the self-hosted runners"), permissions are least-privilege (`contents: read`), and every third-party action is pinned to a full commit SHA — a supply-chain posture that Dependabot then keeps current [main.yml](.github/workflows/main.yml#L3-L30). The pipeline consists of four parallel-capable jobs gated by the unit suite:

```mermaid
graph TD
    PR["PR → main"] --> T["tests<br/>(self-hosted, CPU+mocks)<br/>pytest --cov helical ci/"]
    T --> IT["integration-tests<br/>CUDA_VISIBLE_DEVICES=0<br/>run_*.py + fine_tune_*.py<br/>for all 13 model flows"]
    T --> FA["flash-attn-integration<br/>installs flash_attn wheel<br/>Geneformer FA2 regression guard<br/>HelixmRNA FA2 path"]
    T --> NB["notebooks<br/>sed-reduce datasets<br/>pytest --nbmake *.ipynb"]
    IT --> G["ci gate job (always())"]
    FA --> G
    NB --> G
    G -->|"any failure/cancel"| X["exit 1"]
```

The **tests** job creates an isolated uv virtualenv, installs `.[dev]` plus `requirements_cuda.txt`, runs `ci/download_all.py`, then executes `pytest --cov-report=html:html_cov --cov-branch --cov-report term --cov=helical ci/` and uploads the coverage HTML as a build artifact [main.yml](.github/workflows/main.yml#L32-L54). The **integration-tests** job re-installs from scratch (a documented necessity: "jobs may not be run in the same order") and then runs every `examples/run_models/` and `examples/fine_tune_models/` script sequentially on a single visible CUDA device, using Hydra-style `++` overrides to select model variants and `device="cuda"` [main.yml](.github/workflows/main.yml#L56-L170). This is a meaningful design choice: the *examples are the integration tests*, so the documented user-facing entry points can never silently rot.

The **flash-attn-integration** job exists because flash-attn is deliberately *not* a declared dependency: the FA2 branch in `select_attn_backend` is dormant in a standard install, so this job installs the wheel stack and smoke-tests both directions — Geneformer (a `BertForMaskedLM` without FA2 dispatch) must still load, and HelixmRNA must actually run on the FA2 path [main.yml](.github/workflows/main.yml#L172-L213). The inline comments in the workflow are unusually thorough and double as design documentation. Finally, the **notebooks** job executes every tutorial notebook under `pytest --nbmake`, after applying `sed` transformations that shrink datasets (`train[:65%]` → `train[:5%]`, slicing AnnData to `[:100]`/`[:10]` rows) and removing the two most expensive notebooks (Evo-2, Geneformer-Series-Comparison) from CI scope [main.yml](.github/workflows/main.yml#L242-L255).

> [!TIP]
> When your PR breaks an unrelated-looking test, check whether you changed a shared contract — downloader semantics, `select_attn_backend`, or a `process_data` return schema. The suites are highly cross-linked through these interfaces, so failures upstream of your change usually indicate a contract change, not flakiness.

Sources: [.github/workflows/main.yml](.github/workflows/main.yml#L1-L264), [.github/workflows/main.yml](.github/workflows/main.yml#L215-L255)

## The Release Pipeline: `release.yml`

Releases are triggered by pull requests into `release`, and the pipeline re-runs the same quality gates with two additions and one payoff. The addition at the start is a **fresh-install** job on a clean `ubuntu-24.04` CPU runner that runs bare `pip install .` — no dev extras, and explicitly no `mamba-ssm`, which the comment notes "is not supported for machines without GPUs." This catches packaging regressions (missing declared dependencies, import-time GPU requirements) that the GPU self-hosted runners would mask because of their pre-warmed environments [release.yml](.github/workflows/release.yml#L18-L31). The tests, integration, flash-attn, and notebook jobs mirror `main.yml` exactly [release.yml](.github/workflows/release.yml#L33-L270).

The payoff is the **release** job, which runs only after every gate passes and automates publishing end-to-end:

```mermaid
graph LR
    A["PR → release"] --> B["fresh-install<br/>(clean CPU env)"]
    B --> C["tests"]
    C --> D["integration-tests"]
    C --> E["flash-attn-integration"]
    C --> F["notebooks"]
    D --> R["release job"]
    E --> R
    F --> R
    R --> R1["mint GitHub App token<br/>(GITHUB_TOKEN can't push v* tags)"]
    R1 --> R2["extract version from pyproject.toml"]
    R2 --> R3{"tag v* exists?"}
    R3 -->|yes| R4["exit 1"]
    R3 -->|no| R5["tag + push v{version}"]
    R5 --> R6["python -m build"]
    R6 --> R7["publish to PyPI"]
```

Three details deserve attention. The job authenticates as the `helical-release-bot` GitHub App rather than using the workflow's own token, because checkout stores `GITHUB_TOKEN` and a repository ruleset blocks that token from pushing `v*` tags [release.yml](.github/workflows/release.yml#L272-L288). The version is *extracted from* `pyproject.toml` — meaning the version bump is part of the merged PR, not a release-time edit [release.yml](.github/workflows/release.yml#L299-L304) — and an existing-tag check fails the release rather than silently re-publishing [release.yml](.github/workflows/release.yml#L306-L312). Tagging, `python -m build`, and PyPI publication via `pypa/gh-action-pypi-publish` then follow [release.yml](.github/workflows/release.yml#L314-L328).

Sources: [.github/workflows/release.yml](.github/workflows/release.yml#L1-L337)

## Environment and Dependency Management

Reproducibility in this repo rests on aggressive pinning, justified inline. Python is constrained to `>=3.12,<3.13`; `torch==2.10.0` is pinned *exactly* with a comment explaining that prebuilt flash-attn/mamba/causal-conv1d wheels only reach torch 2.10 as cu13/cp312 builds — upgrades must be deliberate, never incidental; and `transformers` is windowed by both a security floor (CVE fix in 5.3.0) and an upper bound (Gemma2, used by C2S, rejects `sdpa` beyond 5.21) [pyproject.toml](pyproject.toml#L14-L55). The dev tooling lives in the `dev` extra — `pytest`, `pytest-cov`, `pytest-mock`, `nbmake`, and `black` (the code formatter whose style all test files follow) — installed via `pip install .[dev]` [pyproject.toml](pyproject.toml#L62-L70).

| Concern | Mechanism | Rationale (from source comments) |
|---|---|---|
| CUDA accelerator wheels | `requirements_cuda.txt` with direct GitHub-release wheel URLs (mamba-ssm, causal-conv1d, flash-attn) | PyPI rejects direct-reference dependencies in metadata, so they cannot live in `pyproject.toml`; installing on top of a helical install is the no-compile alternative to `.[mamba-ssm]` [requirements_cuda.txt](requirements_cuda.txt#L1-L14) |
| torch CUDA variant | uv index override: torch pulled from `pytorch-cu130` index | Default PyPI torch 2.10 is a cu12 build that collides with the cu13 RAPIDS/cuda-python stack [pyproject.toml](pyproject.toml#L89-L99) |
| Optional heavy extras | `mamba-ssm`, `evo-2` extras | Source-built or niche accelerators kept out of the default install [pyproject.toml](pyproject.toml#L72-L80) |
| CI container | `Dockerfile` on `pytorch/pytorch:2.10.0-cuda13.0-cudnn9-runtime`, installs helical from git `main` | GPU-ready image for users [Dockerfile](Dockerfile#L1-L20) |
| HPC container | `singularity.def` on `python:3.11`, installs helical from PyPI | Cluster environments [singularity.def](singularity.def#L1-L17) |
| Action currency | Dependabot: weekly, `github-actions` ecosystem, PRs to `main`, 7-day cooldown on new versions, semver-major ignored | Lets freshly-published (possibly malicious) versions be vetted; major bumps reviewed manually [dependabot.yml](.github/dependabot.yml#L3-L23) |

> [!TIP]
> The `requirements_cuda.txt` + `pip install .` two-step is not arbitrary: it exists because a package published to PyPI cannot carry direct-URL dependencies in its metadata. If you add a new accelerator-backed model, follow the same pattern — declare the source-build extra in `pyproject.toml` and the prebuilt wheel in `requirements_cuda.txt`.

Sources: [pyproject.toml](pyproject.toml#L1-L106), [requirements_cuda.txt](requirements_cuda.txt#L1-L20), [Dockerfile](Dockerfile#L1-L21), [singularity.def](singularity.def#L1-L17), [.github/dependabot.yml](.github/dependabot.yml#L1-L24)

## Contributor Rules That Feed the Pipeline

The CI design is backed by explicit contribution contracts in `CONTRIBUTING.md`: pull requests must build and pass existing tests before submission, must target `main` (GitHub defaults to `release`, which is team-managed and updated periodically — a trap the document calls out explicitly), and commits should be squashed before merge [CONTRIBUTING.md](CONTRIBUTING.md#L15-L21). This branch model explains the dual-workflow topology you saw above: `main.yml` gates contributions on `main`; `release.yml` is the promotion path from `main`-adjacent work into the `release` branch, where a passing pipeline *is* the publish action.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L1-L31)

## Where to Go Next

To deepen specific areas touched by this page: [Weight Downloading and Caching](10-weight-downloading-and-caching) explains the `Downloader` contracts the unit tests verify; [Attention Backends and GPU Acceleration](20-attention-backends-and-gpu-acceleration) details the `select_attn_backend` routing under regression guard; [Model Configuration System](9-model-configuration-system) covers the config validation patterns tested in every suite; and [Adding a New Model](21-adding-a-new-model) is the practical checklist for extending both `helical/models/` and `ci/tests/` in tandem. For hands-on usage of the same notebooks CI executes, see [Hands-On Tutorial Notebooks](5-hands-on-tutorial-notebooks).