

This page documents how scBridge-FM verifies its own correctness: a two-tier pytest suite that isolates algorithmic contracts from HTTP/CLI integration behavior. The design goal is a test run that is **fully offline, CPU-safe, and deterministic by default**, with heavyweight checkpoints-gated tests degrading gracefully instead of failing. After reading, you will know exactly what `pytest` exercises from the repository root, which guarantees each test encodes, and where the suite's deliberate coverage boundaries lie.

Sources: [tests/test_core.py](tests/test_core.py#L1-L2), [tests/test_api.py](tests/test_api.py#L1-L13), [README.md](README.md#L66)

## Two-Tier Test Topology

The suite is split along a single architectural seam: **algorithmic units** (the `src/scbridge_fm` package) are verified in `tests/test_core.py`, while the **serving layer** (`app/server.py` FastAPI application and the `scbridge_fm.cli` entry point) is verified in `tests/test_api.py`. A Mermaid view of the interaction topology makes the layering explicit — the pytest runner feeds both suites, and both suites converge on the same core package, but only the API suite crosses the HTTP/CLI boundary:

```mermaid
flowchart TB
    pytest["pytest runner<br/>testpaths = tests<br/>pythonpath adds repo root and src"]
    pytest --> core_suite["tests/test_core.py<br/>6 algorithmic tests<br/>synthetic tensors, forced CPU"]
    pytest --> api_suite["tests/test_api.py<br/>6 integration tests<br/>TestClient + subprocess CLI"]
    core_suite --> pkg["src/scbridge_fm<br/>hardware, data, model, losses,<br/>markers, interpret, train"]
    api_suite --> server["app/server.py<br/>FastAPI app via TestClient"]
    api_suite --> cli["scbridge_fm.cli<br/>invoked via python -m subprocess"]
    api_suite --> pkg
```

The glue that makes this work without any installation step lives in three lines of `pyproject.toml`: `testpaths = ["tests"]` scopes discovery, and `pythonpath = [".", "src"]` places **both package roots** on the import path — `.` exposes `app.server` (which lives outside `src`), while `src` exposes the `scbridge_fm` package. This is why the test files can import `from app.server import ...` and `from scbridge_fm.model import ...` side by side, even though the project uses a `src` layout with only a `--no-deps` editable install documented in the README. The pytest dependency itself is pinned in the "Utilities & testing" block of `requirements.txt` (`pytest>=8.1.0`), so the runner ships with the standard environment rather than as a separate dev requirement.

Sources: [pyproject.toml](pyproject.toml#L22-L24), [README.md](README.md#L87-L97), [requirements.txt](requirements.txt#L28-L31), [tests/test_api.py](tests/test_api.py#L11-L13)

The two tiers differ materially in what they demand from the environment, and the comparison table below is the practical decision guide for which suite to run when:

| Dimension | `tests/test_core.py` | `tests/test_api.py` |
| :--- | :--- | :--- |
| Layer under test | Core algorithms (`src/scbridge_fm/*`) | FastAPI HTTP contract + CLI process boundary |
| Access mechanism | Direct function/class imports | `fastapi.testclient.TestClient` + `subprocess.run` |
| External artifacts | None — synthetic NumPy/PyTorch tensors only | Demo datasets (status endpoint), release checkpoints (optional, else skipped) |
| Network dependency | None | None — offline KB path, `use_llm: False` on perturbation |
| Device policy | Forced to CPU | Inherits whatever `detect_hardware` reports |

Sources: [tests/test_core.py](tests/test_core.py#L5-L20), [tests/test_api.py](tests/test_api.py#L5-L13)

> [!TIP]
> The `pythonpath = [".", "src"]` line is the single piece of configuration that lets this repository test a hybrid layout (a top-level `app/` package plus a `src/`-layout library) with zero `pip install -e .` ceremony — if you add a second importable root, extend this list rather than installing the package.

## Core Algorithm Test Suite: Contracts on Synthetic Micro-Data

`test_core.py` encodes six behavioral contracts, each built on deliberately miniature configurations — `d_model=32`, `n_layers=1–2`, `n_genes=32–64`, batch sizes of 8–400 — so the entire suite runs on a forced-CPU device in seconds while still exercising every code path of the real architecture. The table below maps each test to the modules it exercises and the assertion strategy it employs:

| Test | Modules exercised | Assertion strategy |
| :--- | :--- | :--- |
| `test_hardware_detection_and_safe_amp` | `hardware` | Device pinning (`prefer_device="cpu"` → `cpu` + `light` tier); AMP context is a shape-preserving no-op on CPU |
| `test_scbridge_pretrain_and_classify_forward` | `data`, `model`, `losses` | Exact output shapes for both forward modes; finiteness of MGM/InfoNCE/CORAL/RBF-MMD losses |
| `test_lora_injection_and_knockout` | `model`, `interpret` | Trainable-parameter count strictly contracts after LoRA; knockout returns exact gene set, non-negative shift, non-empty affected genes |
| `test_markers_and_open_set_novelty` | `markers`, `interpret` | Exact hit counts, exact top-1 cell-type match, seeded AUROC > 0.85, exact top DEG identity |
| `test_class_weights` | `losses` | Strict monotonicity `w[2] > w[1] > w[0]` for a 100/10/2 imbalanced label set |
| `test_pretrain_epoch_level_resume` | `train` | Checkpoint lifecycle (write, resume-file cleanup) and deterministic skip on completed run |

Sources: [tests/test_core.py](tests/test_core.py#L22-L29), [tests/test_core.py](tests/test_core.py#L32-L72), [tests/test_core.py](tests/test_core.py#L75-L87), [tests/test_core.py](tests/test_core.py#L90-L110), [tests/test_core.py](tests/test_core.py#L113-L116), [tests/test_core.py](tests/test_core.py#L119-L159)

The **forward-contract test** is the suite's widest net: it builds a co-expression prior of exact shape `(n_genes, n_genes)`, runs `forward_pretrain` through the masked-reconstruction path (asserting `pred_expr` at `(8, 64)` and the contrastive `proj` at `(8, 128)`), then runs `forward_classify` asserting five simultaneous outputs — `logits`, `cos_sim`, `cls_attn`, `domain_logits`, `recon_expr` — each at its contractually required shape. Loss functions are then fed these outputs and asserted merely for `torch.isfinite`, a deliberate choice: the suite verifies *plumbing and dimensionality* here, not numerical quality.

Sources: [tests/test_core.py](tests/test_core.py#L32-L72)

By contrast, the **marker and open-set test** asserts *exact behavioral values* where determinism is guaranteed by construction. The marker knowledge-base match must return exactly 3 hits from the beta-canonical gene list (`INS`, `IAPP`, `GCG` hit; `FOO` does not), and the epsilon signature (`GHRL`, `MBOAT4`, `PHGR1`, `ACSL1`) must resolve to `epsilon` as the top match. The open-set detector is fed a synthetically separable problem — one-hot prototype vectors perturbed by a seeded Gaussian (`default_rng(0)`) — and must achieve `auroc_combined > 0.85` with `G0` as the top differentially-expressed gene, which is verifiable ground truth for this constructed geometry.

Sources: [tests/test_core.py](tests/test_core.py#L90-L110)

The **resume test** is the most lifecycle-oriented: it runs `pretrain_foundation_model` for 2 epochs against a `tmp_path` checkpoint, asserting that the final checkpoint exists, that the transient `.resume.pt` state file is *removed* on clean completion, and that the history contains exactly 2 entries. A second identical call must then skip training entirely and reproduce the identical `final_imputation_pcc` — proving the resume logic treats a completed checkpoint as a no-op rather than retraining. This is the executable specification behind [Resumable Budget Training](14-resumable-budget-training).

Sources: [tests/test_core.py](tests/test_core.py#L119-L159)

## API Integration Suite: Endpoint Contracts and Guardrails

`test_api.py` instantiates `TestClient(app)` once at module level and drives the real FastAPI application in-process — no socket, no uvicorn. This means the import of `app.server` executes the module's bootstrap (`configure_local_caches()` and `ScBridgePipeline()` construction), which is why the status contract can assert that exactly 3 demo datasets are registered from the repository's bundled `data/demo/` slices. The endpoints verified and the HTTP guardrails asserted are summarized below:

| Test | Endpoint / CLI | Contract verified |
| :--- | :--- | :--- |
| `test_index_and_status_endpoints` | `GET /`, `GET /api/status` | 200 + branding text; `Cache-Control: no-store`; device ∈ {cuda, mps, cpu}; tier ∈ {light, base, large}; exactly 3 datasets |
| `test_summary_and_figures_endpoint` | `GET /api/summary`, `GET /figures/...` | Summary plus ≥ 7 figures; missing figure → 404 |
| `test_gptcelltype_offline_kb_across_tissues` (×4) | `POST /api/gptcelltype` | `mode == "offline_kb"`, `latency_sec == 0.0`, expected cell-type substring, non-trivial rationale |
| `test_gptcelltype_rejects_empty_genes` | `POST /api/gptcelltype` | Blank/whitespace gene list → 400 |
| `test_annotate_upload_validation_and_size_guard` | `POST /api/annotate` | Non-`.h5ad` → 400; oversized upload → 413 |
| `test_attribute_and_perturb_across_atlases` | `POST /api/attribute`, `POST /api/perturb` | Checkpoint-gated end-to-end inference; unknown cell type → 400 |
| `test_cli_status_and_gptcelltype_smoke` | `python -m scbridge_fm.cli` | Subprocess exit 0 with `hardware` in stdout; offline KB names epsilon cells |

Sources: [tests/test_api.py](tests/test_api.py#L16-L29), [tests/test_api.py](tests/test_api.py#L32-L42), [tests/test_api.py](tests/test_api.py#L45-L66), [tests/test_api.py](tests/test_api.py#L69-L71), [tests/test_api.py](tests/test_api.py#L74-L93), [tests/test_api.py](tests/test_api.py#L96-L124), [tests/test_api.py](tests/test_api.py#L127-L156), [app/server.py](app/server.py#L30-L31), [app/server.py](app/server.py#L103-L111)

The upload-guard test demonstrates the suite's most refined technique. It first verifies input validation the ordinary way (a `bad.txt` upload → 400), then shrinks `MAX_UPLOAD_BYTES` to 16 via `monkeypatch` so that a trivial 32-byte payload triggers the 413 path instantly — no multi-hundred-MB fixture required. Crucially, the same test *also* asserts the real constant: `MAX_UPLOAD_BYTES >= 100 * 1024 * 1024`, guarding the production value of `100 * 1024 * 1024` declared in `app/server.py` against silent regression. The mechanism is verified with the shrunk constant; the configuration is verified with the real one.

Sources: [tests/test_api.py](tests/test_api.py#L74-L93), [app/server.py](app/server.py#L63)

The parametrized GPTCelltype tests turn the offline marker knowledge base into a regression suite across four tissues, each with a hand-picked canonical signature: pancreas epsilon markers (`GHRL`, `MBOAT4`…), plasmacytoid dendritic cell markers (`LILRA4`, `IL3RA`…), CNS myelin markers (`MBP`, `PLP1`…), and lung alveolar type 2 markers (`SFTPC`, `SFTPB`…). Every case additionally asserts `latency_sec == 0.0`, pinning the contract that the offline path performs **no model inference and no network I/O** — the property that makes this entire test tier offline-safe. The negative path is covered symmetrically: an all-blank gene list must fail fast with 400.

Sources: [tests/test_api.py](tests/test_api.py#L45-L71)

The heaviest test, `test_attribute_and_perturb_across_atlases`, applies **graceful degradation**: it queries `/api/status`, checks whether the three release checkpoints (`scbridge_hpancreas_base`, `scbridge_myeloid_base`, `scbridge_ms_base`) are present, and calls `pytest.skip(...)` if not. When checkpoints exist, it exercises real inference across all three atlases — attribution must validate ≥ 2 canonical marker hits, and knockout (with `use_llm: False` to stay network-free) must produce a positive `mean_latent_shift` and non-empty affected genes — closing with the negative contract that an unknown cell type on `/api/attribute` returns 400. The decision flow is:

```mermaid
flowchart TD
    start["test_attribute_and_perturb_across_atlases"] --> status["GET /api/status<br/>collect checkpoint names"]
    status --> gate{"All 3 release checkpoints<br/>present locally?"}
    gate -- "No" --> skip["pytest.skip<br/>Release checkpoints not present locally"]
    gate -- "Yes" --> per_atlas["Loop over hpancreas / myeloid / ms<br/>with per-atlas cell types and KO genes"]
    per_atlas --> attr["POST /api/attribute<br/>assert marker hit_count >= 2"]
    attr --> perturb["POST /api/perturb with use_llm False<br/>assert mean_latent_shift > 0 and affected genes"]
    perturb --> negative["Unknown cell type on /api/attribute<br/>must yield HTTP 400"]
```

Sources: [tests/test_api.py](tests/test_api.py#L96-L124)

Finally, the **CLI smoke test** crosses the process boundary with `subprocess.run([sys.executable, "-m", "scbridge_fm.cli", ...], check=True)`, verifying both the `status` subcommand (JSON with `hardware` on stdout) and the `gptcelltype` subcommand resolving the epsilon signature — proving the console-script wiring (`scbridge = "scbridge_fm.cli:main"` in `pyproject.toml`) works as a real OS process, not just as an importable function.

Sources: [tests/test_api.py](tests/test_api.py#L127-L156), [pyproject.toml](pyproject.toml#L16-L17), [src/scbridge_fm/cli.py](src/scbridge_fm/cli.py#L14-L22)

## Suite Design Principles

Three cross-cutting principles explain nearly every assertion choice in the suite. **Determinism over sampling**: wherever randomness exists (the open-set geometry uses `default_rng(0)`, the pretrain corpus uses `default_rng(7)`), it is seeded, and where an LLM could introduce nondeterminism, the tests pin the deterministic alternative (`offline_kb`, `use_llm: False`) — aligning the tests with the benchmark finding that the offline KB is the reproducible, zero-hallucination baseline. **CPU-forced universality**: `test_core.py` never requests a GPU, and the API tier inherits whatever hardware exists, so the suite is a valid CI primitive on any machine. **Honest boundaries over false greens**: the checkpoint-gated test *skips* rather than fails or fabricates results when weights are absent, which distinguishes "environment incomplete" from "code broken".

Sources: [tests/test_core.py](tests/test_core.py#L96-L108), [tests/test_core.py](tests/test_core.py#L122-L131), [tests/test_api.py](tests/test_api.py#L97-L101), [tests/test_api.py](tests/test_api.py#L114-L117)

A fourth structural principle is worth naming: **shrunk-constant guardrail testing**. Expensive-to-trigger failure paths (a 100 MB upload limit) are exercised by temporarily patching the constant down while simultaneously asserting the production value, giving both fast execution and regression protection. This pattern, combined with the negative-path coverage on every mutating endpoint (400 on bad extension, 400 on empty genes, 400 on unknown cell type, 413 on oversize, 404 on missing figure), means the HTTP contract in [REST API Contract](26-rest-api-contract) has its error semantics pinned by executable tests rather than by documentation alone.

Sources: [tests/test_api.py](tests/test_api.py#L32-L42), [tests/test_api.py](tests/test_api.py#L69-L71), [tests/test_api.py](tests/test_api.py#L74-L93), [tests/test_api.py](tests/test_api.py#L122-L124)

> [!TIP]
> When extending the server with new endpoints, replicate this exact asymmetry: parametrize the happy path over real domain fixtures (like the four tissue signatures), and add a dedicated negative test per failure mode using the monkeypatch-shrunk-constant trick for anything threshold-based. A missing 4xx test is how contract regressions survive review.

## Running the Suite

Because `testpaths` and `pythonpath` are preconfigured, the entire suite runs with a bare `pytest` from the repository root after the standard environment setup in [Quick Start](2-quick-start). The command table below maps common invocation intents to their effect:

| Command | Scope | External artifacts required |
| :--- | :--- | :--- |
| `pytest` | Full suite (both files, via `testpaths`) | Demo data; checkpoints optional (gated tests skip) |
| `pytest tests/test_core.py` | Algorithmic tier only — fastest signal | None (fully synthetic) |
| `pytest tests/test_api.py` | HTTP + CLI tier | Demo data for status/summary; KB tests always run |
| `pytest tests/test_api.py -k "gptcelltype"` | Only the naming-engine contracts | None — offline KB is self-contained |
| `pytest -k "not attribute"` | Everything except the checkpoint-gated test | None |

Sources: [pyproject.toml](pyproject.toml#L22-L24), [README.md](README.md#L80-L97)

To activate the full integration tier including real inference, fetch the release weights first via the procedure in [Dataset and Weight Acquisition](27-dataset-and-weight-acquisition); the three `*_base` checkpoint names checked by the gate match the release manifest exactly, so a completed download flips the gated test from skip to full three-atlas execution.

Sources: [tests/test_api.py](tests/test_api.py#L98-L101)

## Coverage Boundaries

The suite deliberately does **not** cover several subsystems: the Stage-2 finetuning and scIB evaluation machinery beyond the Stage-1 resume test, the baseline implementations in `baselines.py`, the Ollama client in `ollama_bio.py` (network and local-model dependent, correctly excluded from an offline suite), the Ollama 32B benchmark script, and the figure-generation scripts. These belong to the reproduction workflow — covered operationally in [Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline) and measured in [Figures and Measured Results](29-figures-and-measured-results) — rather than to fast correctness verification, and their absence keeps a full `pytest` run achievable without datasets, weights, or a local LLM.

Sources: [README.md](README.md#L45-L65), [tests/test_core.py](tests/test_core.py#L1-L20)

**Suggested next steps**: for the endpoint semantics these tests pin down, read [REST API Contract](26-rest-api-contract); for the training engine whose resume behavior is tested here, see [Resumable Budget Training](14-resumable-budget-training); for acquiring the checkpoints that unlock the gated integration test, follow [Dataset and Weight Acquisition](27-dataset-and-weight-acquisition).