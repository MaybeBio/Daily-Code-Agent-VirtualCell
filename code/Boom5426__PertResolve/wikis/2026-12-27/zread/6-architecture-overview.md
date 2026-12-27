

PertResolve answers one question from two directions: *can the measurement arbitrate a model comparison at all* (the resolution layer), and *given that it can, how good is the prediction* (the evaluation layer). This page maps the repository onto that architectural split, walks through each subsystem's modules and their dependencies, and documents the engineering guarantees that make the results reproducible. All claims here are verified against source; the deep mathematical treatment of each axis is deferred to the Deep Dive pages linked at the end.

## The Two-Layer Design

The repository is organized as **two public layers**: an installable measurement-resolution tool, and the benchmark plus reproducibility materials for the paper "Distinguishing measurement and model limitations in perturbation prediction". The core insight encoded in this split is that a benchmark whose ground truth does not reproducibly separate two perturbations cannot order two models that differ in how well they separate them — so the measurement question must be answered before any leaderboard is interpreted.

![PertResolve framework overview](https://github.com/Boom5426/PertResolve/blob/main/assets/fig1_overview.png?raw=true)

Each layer has its own entry points and its own vocabulary. The measurement layer scores a *dataset* against a **split-half reference** — the same metric and candidate set applied to two disjoint cell halves of one perturbation — while the evaluation layer scores a *prediction* against measured responses. The two never share computational machinery, which is what makes their outputs independent.

Sources: [README.md](README.md#L29), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L3-L9)

The architectural dependency graph below shows how every entry point decomposes into the modules it actually imports. Note that `paths.py` guards the *scripts*, not the installable API — the package itself needs no external data directory, while the paper-reproduction scripts refuse to run without an explicit one.

```mermaid
flowchart TB
    subgraph ENTRY["Entry Points"]
        CLI["pertresolve-resolution<br>resolution/cli.py"]
        API["resolution_report()<br>resolution/report.py"]
        EVAL["evaluate_variant()<br>metrics.py"]
        BENCH["PertResolveBench<br>bench.py"]
    end

    subgraph RES["Measurement layer — resolution/"]
        PROF["profiles.py<br>disjoint cell grouping"]
        WIN["window.py<br>detection axis"]
        SCALE["scaling.py<br>signal &amp; noise estimation"]
        REC["recovery.py<br>model-ranking resolution"]
        REP["report.py<br>ResolutionReport"]
    end

    subgraph EVL["Model layer — evaluation/"]
        PDS["pds.py<br>PDS_cos / L1 / L2"]
        DIR["direction_metrics.py<br>pearson / cosine / MAE"]
        DEM["de_metrics.py<br>DE overlap / LFC spearman"]
    end

    subgraph BLM["Benchmark layer"]
        CSV[("pertresolve_bench.csv<br>+ 6 named splits")]
        FEAT["features.py<br>θ₆ vector"]
    end

    PATHS["paths.py<br>explicit path guards"]

    CLI --> PROF & REP
    CLI -.-> PATHS
    API --> REP
    REP --> PROF & WIN & SCALE & REC
    EVAL --> PDS & DIR & DEM
    BENCH --> CSV
    FEAT --> BENCH
```

The three module families inside `resolution/` (`profiles`, `window`, `scaling`, `recovery`) are usable on their own — the package docstring explicitly advertises them as composable pieces beneath the `resolution_report` orchestrator, and the `__all__` export list confirms each is public API.

Sources: [resolution/__init__.py](pertresolve/resolution/__init__.py#L17-L24), [resolution/__init__.py](pertresolve/resolution/__init__.py#L34-L79)

## Measurement Layer: The Resolution Subsystem

The `pertresolve/resolution/` package computes **four independent axes** for a cell-by-feature matrix: detection (each perturbation against the control), identification (each perturbation against its closest competitor), the split-half reproducibility reference, and model-ranking resolution. The docstring is explicit that these answer *different empirical questions* — detection is not a logical precondition for identification, and the split-half value is never used as a hard ceiling or gate.

Sources: [report.py](pertresolve/resolution/report.py#L3-L12), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L50-L54)

| Module | Responsibility | Key public symbols |
| :--- | :--- | :--- |
| `profiles.py` | Cut cells into disjoint groups; AnnData input handling | `GroupedProfiles`, `group_profiles`, `profiles_from_anndata`, `preprocess_anndata` |
| `window.py` | Detection axis: perturbation vs. control | `WindowResult`, `detection_window`, `energy_distance` |
| `scaling.py` | Sampling noise, between-perturbation signal, their ratio | `signal_noise`, `nearest_neighbour_rho2`, `tie_aware_pds`, `gram_of`, `bootstrap_delta2` |
| `recovery.py` | Whether a known graded predictor ordering survives the benchmark | `RecoveryResult`, `graded_predictor_scores`, `ordering_recovery` |
| `report.py` | Orchestration + the `ResolutionReport` dataclass | `ResolutionReport`, `resolution_report`, `ResolutionProfiles`, `score_profiles` |
| `cli.py` | `pertresolve-resolution` console entry point | `main` |

Sources: [resolution/__init__.py](pertresolve/resolution/__init__.py#L34-L79), [pyproject.toml](pyproject.toml#L50-L52)

The pipeline runs in **two deliberately separated stages**. `resolution_profiles()` performs the expensive step — for each of `n_seeds` splits it cuts *four disjoint groups* of cells per perturbation, forms build/truth/signal profiles, and accumulates within-group scatter and pairwise squared distances to estimate the noise scale `eta2` once on the whole cohort. `score_profiles()` then scores any candidate set against those frozen profiles: split-half discrimination via `tie_aware_pds`, graded-predictor scores, per-split nearest-neighbour separations, and the identification fraction (separation exceeding its own 95% split-to-split spread).

> [!TIP]
> The profile/scoring split is an **anti-contamination guard**, not just caching. Because `eta2` is estimated on the whole cohort rather than per candidate set, "the noise scale a separation is debiased against" cannot move when the candidate set does — and a sweep over candidate sets is structurally incapable of changing the cells, the profiles or the representation by accident.

Sources: [report.py](pertresolve/resolution/report.py#L170-L191), [report.py](pertresolve/resolution/report.py#L206-L248), [report.py](pertresolve/resolution/report.py#L251-L270)

Two implementation details in `score_profiles` carry architectural weight. First, the optional `candidate_mask` is applied **uniformly** to the split-half reference, the nearest-competitor separation and the ordering recovery — the docstring explains that a matched analysis masking only one of the three would silently measure three different candidate sets at once. Second, nearest-competitor separations are formed *per split* against that split's own noise and then averaged, because forming them from averaged profiles would over-subtract noise.

Sources: [report.py](pertresolve/resolution/report.py#L261-L266), [report.py](pertresolve/resolution/report.py#L281-L288), [report.py](pertresolve/resolution/report.py#L290-L308)

One calibration finding is promoted to the module docstring because it governs how the whole subsystem must be read: the **mean squared separation over pairs (`rho2`) does not govern discrimination** — at fixed mean separation the attainable score varies widely with configuration geometry. It is `rho2_nn_median`, the median nearest-competitor separation relative to noise, that most reliably predicts model-ranking resolution. `ResolutionReport` therefore carries both, with `rho2` reported only "because Methods names it".

Sources: [resolution/__init__.py](pertresolve/resolution/__init__.py#L26-L31), [report.py](pertresolve/resolution/report.py#L49-L52)

The CLI wraps this subsystem behind an **explicit AnnData contract**: exactly one of `adata.X`, a named layer, or a named `obsm` representation is selected; normalization, `log1p` and HVG selection are never performed by the entry point. It writes `resolution_report.json` plus a per-perturbation `resolution_window.csv` so numbers can be checked rather than taken on trust, and calls `paths.reject_repo_results` to protect committed outputs.

Sources: [cli.py](pertresolve/resolution/cli.py#L1-L7), [cli.py](pertresolve/resolution/cli.py#L23-L47), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L56-L62)

## Model Layer: The Evaluation Subsystem

The `pertresolve/evaluation/` package is a thin, flat library of pure metric functions with no internal state or pipeline. `metrics.py` sits above it as the **paper-facing single-query adapter**: `evaluate_variant(pred_delta, real_delta, target_variant, all_real_deltas, candidate_variants, ...)` composes the same held-out prediction with direction metrics, full-pool same-gene ranking, and optional differential-expression fidelity, returning a single flat dictionary of ten metric names. The docstring is careful to state that the adapter "does not define a new model or a new benchmark protocol."

| Metric family | Functions | Output keys |
| :--- | :--- | :--- |
| Discrimination ranking | `pds_score` (cos / L1 / L2 distances) | `PDS_cos`, `PDS_L1`, `PDS_L2` |
| Direction | `pearson_delta`, `pearson_delta_top20`, `delta_cosine`, `mae` | `pearson_delta`, `pearson_delta_top20`, `delta_cosine`, `MAE` |
| Differential expression | `de_overlap`, `de_lfc_spearman`, `direction_agreement` | `DE_overlap`, `DE_LFC_spearman`, `direction_agreement` |

Sources: [metrics.py](pertresolve/metrics.py#L1-L7), [metrics.py](pertresolve/metrics.py#L14-L87), [evaluation/__init__.py](pertresolve/evaluation/__init__.py#L1-L5)

A subtle contract lives in `evaluate_variant`'s parameters: `real_t_stats` *select* the top-`de_top_k` genes for the DE metrics but are "not themselves an effect-size target", and `candidate_variants` must be the full same-gene pool including the target — the query may be held out from model fitting while its measured response still serves as the evaluation target. When DE inputs are absent the adapter returns `NaN` for those three keys rather than silently degrading to a weaker variant.

Sources: [metrics.py](pertresolve/metrics.py#L35-L58), [metrics.py](pertresolve/metrics.py#L78-L86)

## Benchmark Layer: Metadata, Splits and Features

`PertResolveBench` is a loader and split manager over `data/pertresolve_bench.csv`. It exposes six named evaluation splits — Random, OOD-Position, OOD-Mechanism, Cross-Gene, Low-N, PerturbNet-Compat — plus the θ feature columns (`d_hydro`, `d_vol`, `d_charge`, `fold_core`, `cat_switch`, `is_hotspot`) and a canonical gene order (TP53, KRAS, GATA1, JAK1). The metadata table carries 472 rows total: 470 non-WT variant conditions plus two WT reference rows, which are metadata references rather than scored variants.

Sources: [bench.py](pertresolve/bench.py#L1-L17), [bench.py](pertresolve/bench.py#L20-L62), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L64-L67)

`features.py` computes the **θ₆ structural-biophysical vector** for a single-residue substitution: three continuous deltas drawn from established physicochemical scales (Kyte-Doolittle hydrophobicity, Zamyatnin side-chain volume, charge at pH 7), and three binary context flags (in-fold-core, catalytic/switch residue, mutation hotspot) derived from supplied domain ranges and residue sets. This vector is the diagnostic predictor family whose ordering-recovery the resolution layer measures.

Sources: [features.py](pertresolve/features.py#L1-L23), [features.py](pertresolve/features.py#L26-L70)

## Engineering Foundations

Three cross-cutting mechanisms make the repository auditable rather than merely runnable.

**Explicit path resolution (`paths.py`)** distinguishes two roots that must never be confused: `resolve_base()` resolves the external compute workspace (per-gene arrays, shared scorer) strictly from `--base` or `PERTRESOLVE_DATA`, with *deliberately no fallback* — "any inferred value would be wrong and would turn a missing dependency into a confusing read error" — while `repo_root()` is inferred from the module's own location and validated against marker files (`pertresolve`, `results`, `setup.py`), failing loudly if the module has been copied out of the repository. Atlas directories get their own `PERTRESOLVE_ATLAS_DIR` variable.

Sources: [paths.py](pertresolve/paths.py#L3-L22), [paths.py](pertresolve/paths.py#L46-L60), [paths.py](pertresolve/paths.py#L63-L100)

**Optional-dependency layering (`pyproject.toml`)** keeps the core diagnostics NumPy + pandas only — the comment explains that everything they compute "is a distance, a mean or a rank", and requiring a scientific stack "would put the answer out of reach of the people who most need it". Heavier stacks live in extras: `io` (anndata + scikit-learn for reading `.h5ad` and PCA), `bench` (scipy, pyyaml, openpyxl for the analysis scripts), `esm` (torch + fair-esm for protein embeddings), and `dev` (pytest).

Sources: [pyproject.toml](pyproject.toml#L28-L36), [pyproject.toml](pyproject.toml#L38-L48)

| Extra | Purpose | Dependencies |
| :--- | :--- | :--- |
| *(core)* | All resolution diagnostics | numpy, pandas |
| `io` | `.h5ad` reading, dimension reduction | anndata, scikit-learn |
| `bench` | Benchmark loader + `scripts/` analysis | scipy, scikit-learn, pyyaml, openpyxl |
| `esm` | ESM2 protein embedding extraction | torch, fair-esm |
| `dev` | Test suite | pytest |

**Tests as repository contracts.** The `tests/` directory contains ten contract-focused suites, including `test_repo_contracts.py`, which mechanically enforces invariants such as version synchronization — `pertresolve/__init__.py` carries a comment recording that `__version__` drifted from `pyproject.toml` once, so the test now compares against installed distribution metadata and fails on disagreement. The pytest configuration also defines a `workspace` marker for tests needing the external compute workspace, which are skipped without `PERTRESOLVE_DATA`.

Sources: [pertresolve/__init__.py](pertresolve/__init__.py#L3-L10), [pyproject.toml](pyproject.toml#L60-L67), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L33)

The paper-reproduction surface is the third mechanism: `scripts/analysis/` holds roughly forty table generators plus a shared `harness.py` evaluation harness, `scripts/run_all_splits.py` drives the six benchmark splits, and `results/` stores the derived canonical tables with per-figure provenance distinguished from visualization/layout sources. Analysis outputs must go to scratch locations, never directly over committed results.

> [!TIP]
> The consistent architectural pattern across all three foundations is **fail-loudly over silently-wrong**: unresolved paths raise `SystemExit` naming the flag and env var; missing DE inputs produce `NaN` instead of surrogate metrics; version drift fails CI rather than `pip show` crediting the wrong author.

Sources: [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L22-L36), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L76-L92), [paths.py](paths.py#L84-L100)

## Where to Go Next

This page established the *shape* of the system; the Deep Dive pages establish the *meaning* of each component. For the measurement layer, continue to [Four Independent Measurement Axes](7-four-independent-measurement-axes), then descend into the Resolution Diagnostics Core starting with [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference) and [Unbiased Signal & Noise Estimation](11-unbiased-signal-and-noise-estimation) — the two modules whose interaction defines `rho2_nn_median`. For the model layer, [Perturbation Discrimination Score](14-perturbation-discrimination-score) and [evaluate_variant Metric Adapter](17-evaluate-variant-metric-adapter) expand the table above. For hands-on usage before deeper theory, [Quick Start](2-quick-start) and [Dataset Resolution Walkthrough](4-dataset-resolution-walkthrough) run the bundled demo end to end; the engineering contracts referenced here are detailed in [CLI & AnnData Contract](21-cli-and-anndata-contract) and [Tests as Repository Contracts](25-tests-as-repository-contracts).