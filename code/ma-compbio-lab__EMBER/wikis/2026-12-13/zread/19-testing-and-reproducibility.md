

This page explains how EMBER protects itself against silent breakage and how it makes results reproducible across machines. The repository ships a deliberately lightweight test suite that runs on CPU in minutes, a dedicated "overfit" smoke configuration for pretraining, exact-pinned dependencies, deterministic seeding at every source of randomness, and resumable evaluation drivers backed by a versioned public data release. By the end, you will know how to run every safety net yourself and understand the mechanisms that make a training or evaluation run repeatable.

Sources: [README.md](README.md#L43-L49), [tests/test_pretrain_smoke.py](tests/test_pretrain_smoke.py#L1-L2), [install.sh](install.sh#L5-L12)

## The Three-Layer Testing Strategy

EMBER follows a simple principle for a beginner to internalize: **tests should be so cheap that nobody has an excuse to skip them**. Instead of requiring GPU hours or multi-gigabyte datasets, the suite builds its own tiny worlds — 10 bundled cells, 40 synthetic genes, 30 fake drugs — and verifies contracts in seconds. The layers build on each other: contract checks validate the data/model interfaces, synthetic end-to-end tests validate the evaluation drivers, and the overfit smoke run validates the actual training loop on real (if minimal) data.

```mermaid
flowchart TB
    subgraph L1["Layer 1 — Contract checks (seconds)"]
        A["test_dataset_shapes_and_graph<br/>SCDataset shapes + edge validity"]
        B["test_model_train_step_and_checkpoint_roundtrip<br/>forward / backward / save / load"]
    end
    subgraph L2["Layer 2 — Synthetic end-to-end evaluation (seconds)"]
        C["test_eval_drug.py<br/>evaluate.py run as a subprocess"]
        D["test_eval_pairs.py<br/>run_pairs.run called directly"]
    end
    subgraph L3["Layer 3 — Training-loop smoke run (minutes, CPU)"]
        E["configs/pretrain/overfit_smoke.yaml<br/>10 bundled cells, loss must fall"]
    end
    L1 --> L2 --> L3
```

Every layer uses fixtures that live inside the repository itself, so a fresh clone is immediately testable — no downloads required for layers 1 and 2.

Sources: [tests/test_pretrain_smoke.py](tests/test_pretrain_smoke.py#L1-L2), [tests/test_eval_drug.py](tests/test_eval_drug.py#L1-L6), [tests/test_eval_pairs.py](tests/test_eval_pairs.py#L1-L6), [configs/pretrain/overfit_smoke.yaml](configs/pretrain/overfit_smoke.yaml#L1-L8)

## Running the Test Suite

The canonical smoke-test ritual documented in the README is two commands: pretrain the 10-cell overfit config, then run `pytest tests/`. Everything runs on CPU; the pretraining smoke takes roughly a minute and the pytest suite seconds. Each evaluation test file is also directly executable without pytest (`python tests/test_eval_drug.py`), which builds its fixture in a temporary directory and prints `ok` — handy for debugging a single test.

```bash
python pretrain.py --config-name overfit_smoke   # ~1 min on CPU
pytest tests/                                     # full suite, seconds
pytest tests/test_eval_pairs.py                   # single file
python tests/test_eval_pairs.py                   # fallback, no pytest needed
```

| Test file | What it exercises | Fixture | Driver invocation |
|---|---|---|---|
| `test_pretrain_smoke.py` | Data pipeline + model + checkpoint I/O | `data/cxg_overfit.h5ad` (10 real cells, in git) | In-process |
| `test_eval_drug.py` | Drug-LFC evaluation stack | Synthetic atlas, split, lookup, pickle in `tmp_path` | `evaluate.py` as subprocess |
| `test_eval_pairs.py` | Gene-pair probes (classification + regression) | Synthetic task CSVs + embedding pickle in `tmp_path` | `ember.eval.run_pairs.run` in-process |

Sources: [README.md](README.md#L43-L49), [tests/test_eval_drug.py](tests/test_eval_drug.py#L73-L77), [tests/test_eval_pairs.py](tests/test_eval_pairs.py#L117-L125)

## Layer 1: The Pretraining Stack Contract Test

`tests/test_pretrain_smoke.py` is the fastest tripwire — it asserts the *shape and behavior contract* between the dataset, the model, and the checkpoint format. The first test loads the bundled 10-cell h5ad and the PPI graph, builds an `SCDataset` with `context_length=256` and `mask_ratio=0.5`, and asserts that every returned item obeys the contract: gene IDs and expression vectors are exactly 256 long, exactly 128 mask positions exist, and every graph edge is a valid *local* position whose both endpoints have nonzero expression (the `graph_on_nonzero` guarantee). If anyone changes context construction or graph subsetting in a way that violates these invariants, this test fails before any GPU time is wasted.

Sources: [tests/test_pretrain_smoke.py](tests/test_pretrain_smoke.py#L25-L31), [tests/test_pretrain_smoke.py](tests/test_pretrain_smoke.py#L17-L23)

The second test exercises a full mini training step and then performs a **checkpoint roundtrip fidelity check**: a tiny 2-layer model is built with `torch.manual_seed(0)`, run forward, its loss is asserted finite (with a `graph_loss` term present), and gradients are propagated backward. The model is then saved exactly as the trainer would save it (`model_state_dict` + `model_config`), reloaded through the production loader `model_kwargs_from_checkpoint`, and both models are run in eval mode — the test requires their embeddings to be *bitwise identical* via `torch.equal`, not merely close.

| Assertion | Contract being protected |
|---|---|
| `item["gene_ids"].shape == (256,)` | Context length is respected |
| `item["mask_positions"].shape == (128,)` | `mask_ratio=0.5` yields half the context |
| `(item["expression"][e] > 0).all()` | Graph edges only connect expressed genes |
| `torch.isfinite(out["loss"])` | Loss computation is numerically sound |
| `torch.equal(a, b)` | Checkpoint save→load is **lossless**, not approximate |

> [!TIP]
> `torch.equal` is a stricter standard than the `torch.allclose` you may see elsewhere: it demands bitwise-identical tensors. This proves the checkpoint roundtrip introduces *zero* drift, which is what makes resuming a run (see [Checkpointing and Resume Workflow](11-checkpointing-and-resume-workflow)) trustworthy.

Sources: [tests/test_pretrain_smoke.py](tests/test_pretrain_smoke.py#L33-L55), [ember/checkpoint.py](ember/checkpoint.py#L29-L64)

## Layer 2: Synthetic End-to-End Evaluation Tests

The two evaluation tests answer a harder question: *does the full benchmark pipeline produce the right files, with the right columns, from the right inputs?* Both construct complete miniature worlds in a pytest-provided temporary directory — no repository state is touched.

> [!TIP]
> pytest's `tmp_path` fixture hands each test a fresh, auto-cleaned temporary directory. Combined with `numpy.random.default_rng(0)` / `np.random.RandomState(0)` fixtures, the eval tests are hermetic: identical inputs on every run, zero pollution of your checkout — a pattern worth copying for any ML pipeline you build.

**`test_eval_drug.py`** builds a fake LINCS atlas of 30 drugs × 40 genes with ~10% NaN cells (simulating untested cell–drug pairs), a deliberately broken drug `D29` whose targets are missing from the embedding vocabulary, and a gene `G39` absent from the embedding pickle. It then launches the *real* entry point as a subprocess: `python evaluate.py --config-name lincs_unseen_drugs ...` with Hydra CLI overrides squeezing the run to `max_epochs=2` and a single-fold hyperparameter sweep. The assertions verify the output contract precisely: the summary CSV has the expected column order and a `['split_1', 'all']` fold structure, no NaN leaks into `y_true`, every test cell appears exactly once in the predictions, and the two engineered failure cases surface as `source='imputed'` rows — proving the imputation fallback works rather than silently crashing.

Sources: [tests/test_eval_drug.py](tests/test_eval_drug.py#L17-L45), [tests/test_eval_drug.py](tests/test_eval_drug.py#L47-L71)

**`test_eval_pairs.py`** covers the gene-pair family (the driver behind the perturbation-response and genetic-interaction benchmarks described in [Gene-Pair MLP Probes](13-gene-pair-mlp-probes)). It calls `ember.eval.run_pairs.run` directly with an `OmegaConf` config, once for classification (AUROC/AUPRC metrics) and once for regression with residual metrics enabled. The classification test asserts the exact 22-column summary schema, that a cell line with two genes deliberately dropped from its embedding still produces `imputed` rows at the base rate, and that prediction counts match the split definitions. The regression test builds qGI/FDR columns mimicking real genetic-interaction data (strong interactions vs. confident zeros) and verifies the residual-metrics CSV aggregates correctly across folds with `mean`/`std` rows.

Sources: [tests/test_eval_pairs.py](tests/test_eval_pairs.py#L18-L25), [tests/test_eval_pairs.py](tests/test_eval_pairs.py#L66-L91), [tests/test_eval_pairs.py](tests/test_eval_pairs.py#L93-L115)

## Layer 3: The Overfit Smoke Run for Pretraining

Unit tests can verify interfaces, but only a real forward/backward/optimizer loop can prove the training stack works. `configs/pretrain/overfit_smoke.yaml` provides this as a Hydra config that inherits everything from `ember_base` and shrinks the job to the 10 CELLxGENE cells in `data/cxg_overfit.h5ad` (tracked in git). It disables dropout everywhere, sets `overfit: true`, and trains 30 epochs with `batch_size=2` — a job that finishes on CPU in a few minutes. The documented success criterion is simple and observable: **the training loss should fall steadily**.

```mermaid
flowchart TD
    A["python pretrain.py --config-name overfit_smoke"] --> B["Hydra merges<br/>ember_base + overfit_smoke"]
    B --> C["Load data/cxg_overfit.h5ad<br/>10 cells, 22k genes"]
    C --> D["overfit=true →<br/>all cells are training cells"]
    D --> E["30 epochs, batch_size=2,<br/>CPU, no validation"]
    E --> F{"Does the loss<br/>fall steadily?"}
    F -->|Yes| G["Environment + data pipeline +<br/>model + optimizer all verified"]
    F -->|No| H["Investigate install, graph file,<br/>or dependency versions"]
```

The `overfit` mode itself is a deliberate branch in `pretrain.py`: instead of splitting cells into train/val with `train_test_split`, it uses *all* cells for training and no validation loader. Overfitting a tiny dataset on purpose is the fastest way to prove the optimizer, scheduler, and gradient flow are healthy — a model that cannot drive loss down on 10 cells will not learn from 250,000.

Sources: [configs/pretrain/overfit_smoke.yaml](configs/pretrain/overfit_smoke.yaml#L1-L32), [pretrain.py](pretrain.py#L86-L90), [data/README.md](data/README.md#L3-L5)

## Seeding: How Determinism Propagates Through a Run

Randomness enters a pretraining run from many doors: weight initialization, dropout masks, train/val splitting, context gene sampling, and token masking. EMBER closes every door from a single config knob, `cfg.seed`. At startup, `set_seed` seeds Python's `random`, NumPy, and PyTorch — including all CUDA devices. The same `cfg.seed` then flows into the train/val split (`random_state=cfg.seed`), the training dataloader, and the validation dataloader (deliberately `seed + 1` so the two loaders don't produce identical masking patterns). Deep in the data pipeline, each `SCDataset` keeps its own `np.random.RandomState(seed)` that governs which genes fill each cell's context and which positions get masked — so the stochastic context construction from [Gene Tokenization and Context Construction](6-gene-tokenization-and-context-construction) is reproducible given the same seed.

```mermaid
flowchart LR
    S["cfg.seed<br/>(Hydra config)"] --> SS["set_seed()<br/>random + numpy + torch + CUDA"]
    S --> SP["train_test_split<br/>random_state=cfg.seed"]
    S --> TL["train dataloader<br/>seed=cfg.seed"]
    S --> VL["val dataloader<br/>seed=cfg.seed + 1"]
    TL --> DS["SCDataset.rng<br/>np.random.RandomState(seed)<br/>→ context sampling + masking"]
    VL --> DS
```

| Seed touchpoint | File | What it stabilizes |
|---|---|---|
| Global seed | `ember/utils.py::set_seed` | Weight init, dropout, torch ops |
| Train/val split | `pretrain.py` | Which cells are held out |
| Train loader | `pretrain.py` (`seed=cfg.seed`) | Batch order, masking stream |
| Val loader | `pretrain.py` (`seed=cfg.seed + 1`) | Independent val masking stream |
| Per-dataset sampler | `ember/data.py` (`np.random.RandomState`) | Context gene selection + mask positions |

Sources: [ember/utils.py](ember/utils.py#L7-L12), [pretrain.py](pretrain.py#L35-L35), [pretrain.py](pretrain.py#L86-L96), [pretrain.py](pretrain.py#L99-L113), [ember/data.py](ember/data.py#L56-L57), [ember/data.py](ember/data.py#L84-L84)

## Pinned Environments with uv

Reproducible code needs a reproducible environment. `pyproject.toml` pins every core dependency to an exact version (`torch==2.9.1`, `numpy==1.26.4`, `anndata==0.12.7`, …) and restricts Python to 3.12 (`>=3.12,<3.13`). The companion `uv.lock` file freezes the full transitive dependency graph, so `install.sh` — which just runs `uv sync --extra dev --extra plot` — reconstructs a byte-identical environment on any machine. It aborts loudly if `uv` is missing rather than proceeding with a half-installed environment, and it installs `ember` itself in editable mode so code changes take effect immediately.

For GPU users, two extra blocks in `pyproject.toml` point the `torch` install at the CUDA 12.6 wheel index; CPU-only users are told exactly which blocks to delete. The `dev` extra brings in `pytest>=8`, which is what makes the test suite part of the default install rather than an afterthought.

| Component | Pin | Why it matters |
|---|---|---|
| Python | `>=3.12,<3.13` | Avoids version-dependent library behavior |
| torch | `==2.9.1` (cu126 index) | Same kernels → same numerics |
| numpy / pandas / anndata | exact versions | Same data-loading behavior |
| `uv.lock` | full transitive freeze | Rebuild identical env anywhere |
| `dev` extra | `pytest>=8` | Test suite installs with the project |

Sources: [pyproject.toml](pyproject.toml#L13-L30), [pyproject.toml](pyproject.toml#L33-L44), [install.sh](install.sh#L5-L13), [README.md](README.md#L26-L36)

## Versioned Data and Resumable Pipelines

Reproducibility fails most often at the data layer, so EMBER splits its data into two trust tiers. Anything needed to *verify the code* — the 10-cell smoke fixture, the PPI graph CSV, all split definitions (`*_split.json`), `genes_eval.txt`, `drug_lookup.csv` — is committed to git, making the test suite self-contained. Anything too large for git lives in a single versioned dataset release on the Hugging Face Hub (`NickDST/EMBER-data`), fetched component-by-component by `scripts/download_data.sh` using the `hf` CLI installed by `install.sh`. Everyone evaluating the paper's baselines pulls the same precomputed embeddings from the same release, eliminating "which checkpoint produced these vectors?" ambiguity.

| Download component | Contents | Purpose |
|---|---|---|
| `checkpoint` | `ember_base.pt` + `config.yaml` + `gene_vocab.tsv` | The released model for extraction |
| `pretrain` | `cxg_250K_{train,val}.h5ad` (~4 GB) | Full pretraining |
| `controls` | Per-benchmark control cells | Embedding extraction |
| `tasks` | Task CSVs / atlases | Evaluation |
| `embeddings` | Ember + baseline pickles (~1 GB), symlinked into `embeddings/` | Evaluation without extraction |

Sources: [data/README.md](data/README.md#L3-L18), [scripts/download_data.sh](scripts/download_data.sh#L1-L32), [README.md](README.md#L50-L67)

Long benchmark campaigns are also **resumable by inspection**. `scripts/run_pert_response.sh` loops over tasks × cell lines × embeddings, but before launching each `evaluate.py` run it checks whether the run's summary CSV already contains the final fold (`grep -q split_10`) and skips it if so. Logs are tee'd per run into `logs/<task>__<cell_line>__<embed>.log`, so an interrupted multi-day sweep can be re-invoked with the same command and only the missing pieces execute. This pairs with the checkpoint resume flag on the pretraining side (`training.load_from_checkpoint=true`), covered in detail in [Checkpointing and Resume Workflow](11-checkpointing-and-resume-workflow).

Sources: [scripts/run_pert_response.sh](scripts/run_pert_response.sh#L1-L29), [README.md](README.md#L67-L67)

## A Beginner's Reproducibility Checklist

Putting it all together, here is the workflow to trust (and reproduce) an EMBER result, from a fresh clone:

```mermaid
flowchart TD
    A["git clone + ./install.sh<br/>(uv.lock pins the environment)"] --> B["pytest tests/<br/>(all 3 layers green?)"]
    B --> C["python pretrain.py --config-name overfit_smoke<br/>(loss falls on 10 cells?)"]
    C --> D["./scripts/download_data.sh checkpoint controls tasks"]
    D --> E["Run evaluate.py or scripts/run_*.sh<br/>with your seed and embed_name"]
    E --> F["Re-run with the same seed →<br/>same splits, same masks, same CSVs"]
```

If any step in this chain fails, you have isolated the problem to a specific layer — environment, training stack, or data — before ever touching GPU-scale experiments. To go deeper on the systems these tests protect, the natural reading order from here is [Hydra Configuration Reference](10-hydra-configuration-reference) for the config mechanics the smoke config exploits, [Alignment Checks and Data Validation](17-alignment-checks-and-data-validation) for the runtime guard that refuses scrambled gene matrices, and [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits) for the split files the eval tests assert against.
