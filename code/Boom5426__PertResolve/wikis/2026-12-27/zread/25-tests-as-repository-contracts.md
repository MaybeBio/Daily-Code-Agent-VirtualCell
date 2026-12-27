

Most repositories treat tests as verification that code *works*. PertResolve treats them as something stronger: an executable specification of what the repository *promises*. The ten files under `tests/` encode structural guarantees that the documentation states in prose — that no script can overwrite cited results, that the version is declared exactly once, that the benchmark contains 470 variants and 2 references — and converts each promise into a failure condition. This page explains that contract architecture: what each test file pins down, the verification patterns used, and why the suite is deliberately designed to run without the compute workspace that produced the paper's numbers.

Sources: [test_repo_contracts.py](/tests/test_repo_contracts.py#L1-L20), [pyproject.toml](/pyproject.toml#L60-L67)

## Design Philosophy: Prose Guarantees, Checked Instead of Trusted

The suite's founding document states its own premise in its first line: *"Contracts the repository states in prose, checked instead of trusted."* Every contract test names a specific past failure it exists to prevent — 26 of 38 output-taking scripts once lacked the results-tree guard, the package version drifted between 0.1.0 and 0.2.0, and a false positive appeared in a headline resolution claim. This is **incident-driven contracting**: a defect that silently corrupted a published number is promoted into a permanent regression test, and the test's docstring records the incident as evidence for why the invariant is load-bearing.

Two design constraints shape the whole suite. First, contracts must hold without the compute workspace (`PERTRESOLVE_DATA`) — the per-gene arrays and atlases behind the manuscript are not redistributed, so tests pin behavior against synthetic data, committed tables, and source text instead. Second, tests protect *interpretability*, not just execution: several assert that a report explains an unusual value rather than printing a misleading naked number.

The contract map below shows how each test file anchors a different layer of the repository — from the packaged library, through the analysis scripts that produced the paper, down to committed data and manuscripts:

```mermaid
flowchart TB
    subgraph SUITE["tests/ — the executable specification"]
        RC["test_repo_contracts.py"]
        ADC["test_anndata_contract.py"]
        EC["test_evaluation_contract.py"]
        PDS["test_pds.py"]
        SCAL["test_resolution_scaling.py"]
        REP["test_resolution_report.py"]
        CAL["test_resolution_calibration.py"]
        PCI["test_resolution_plate_centred_id.py"]
        REFL["test_replicate_reference.py"]
        HC["test_hard_competitor_crossfit.py"]
    end
    subgraph PKG["pertresolve/ — the packaged library"]
        PATHS["paths.py"]
        INIT["__init__.py"]
        RES["resolution/"]
        MET["metrics.py"]
        EPDS["evaluation/pds.py"]
        BENCH["bench.py"]
    end
    subgraph SURFACE["repository surface"]
        SCRIPTS["scripts/ + results/*.py"]
        DEMO["examples/run_resolution_demo.py"]
        DATA["data/pertresolve_bench.csv"]
        MANU["manuscript/"]
    end
    RC --> PATHS
    RC --> INIT
    RC --> SCRIPTS
    RC --> DEMO
    RC --> DATA
    RC --> MANU
    RC --> BENCH
    ADC --> RES
    EC --> MET
    PDS --> EPDS
    SCAL --> RES
    REP --> RES
    CAL --> RES
    CAL --> SCRIPTS
    PCI --> RES
    PCI --> SCRIPTS
    REFL --> SCRIPTS
    HC --> SCRIPTS
```

Sources: [test_repo_contracts.py](/tests/test_repo_contracts.py#L1-L20), [test_resolution_report.py](/tests/test_resolution_report.py#L51-L58), [test_pds.py](/tests/test_pds.py#L1-L25)

## The Meta-Contract Layer: `test_repo_contracts.py`

One file stands apart from the rest. While other tests pin the behavior of *functions*, `test_repo_contracts.py` pins the structural guarantees of the *repository as a delivered artifact*. It checks seven things, each of which the README or project documentation states in prose:

| Contract | Mechanism | Historical defect it prevents |
|---|---|---|
| `--out` never writes into `results/` | AST scan + behavioral call + subprocess | 26 of 38 output-taking scripts lacked the guard |
| Version declared exactly once | `importlib.metadata` vs `__version__` | Package said 0.1.0, metadata said 0.2.0 |
| `manuscript/` holds only 3 final deliverables | Directory listing comparison | Drift toward non-final artifacts |
| Benchmark: 470 variants + 2 WT rows | CSV row/field counting | Leaked legacy hotspot field |
| Loader views agree with CSV counts | API property checks | WT treated as a scored variant |
| README quick-start demo runs | Subprocess with stdout assertions | Hidden-data dependency in the demo |
| Guard actually refuses | Direct invocation + SystemExit check | Guard softened into a no-op |

Sources: [test_repo_contracts.py](/tests/test_repo_contracts.py#L96-L157), [pertresolve/__init__.py](/pertresolve/__init__.py#L3-L6)

The `--out` guard contract is the most interesting because it uses **three escalating layers of verification**. A static check alone could pass if the guard itself stopped refusing; a behavioral check alone misses the wiring in individual scripts; so both are combined, plus one end-to-end run:

```mermaid
flowchart TD
    L1["Layer 1 — static: AST-walk every script declaring --out,<br/>require the text reject_repo_results"] --> L2["Layer 2 — behavioural: invoke reject_repo_results<br/>directly on protected and unprotected paths"]
    L2 --> L3["Layer 3 — end-to-end: subprocess-run the one script<br/>that needs no external workspace"]
    L3 --> P["results/ stays immutable:<br/>tables backing manuscript numbers"]
```

Layer 1 parses every `.py` under `scripts/` and `results/` with Python's `ast` module, finds those declaring a `--out` argument, and asserts each mentions `reject_repo_results` in its source text. Layer 2 calls the guard function from [paths.py](/pertresolve/paths.py#L135-L169) directly, asserting a `SystemExit` for paths inside `results/` and a clean resolved path otherwise. Layer 3 runs `results/pilot_validation/pilot_validate.py` as a subprocess — chosen precisely because it is the one guard-bearing script readable without the external workspace. Note the deliberate scope boundary: `SCRIPT_ROOTS` excludes the `pertresolve/` package itself, because the packaged CLI must keep working from a non-editable install where the repository is not on disk. The guard's implementation details are covered in [Explicit Path & Output Guards](22-explicit-path-and-output-guards); here the point is that the *contract* is verified at three independent altitudes.

> [!TIP]
> The script-discovery helper contains a rare self-protecting assertion: `assert found, "no scripts with --out were discovered; the search is broken, not the repo"`. This converts a silent vacuous pass — where a moved directory makes the scan find nothing and the "contract" trivially holds — into a loud failure of the test infrastructure itself. Any repository-wide static check should adopt this pattern.

Sources: [test_repo_contracts.py](/tests/test_repo_contracts.py#L35-L93), [paths.py](/pertresolve/paths.py#L121-L132)

## A Typology of Contract Patterns

Across the ten files, five distinct verification patterns emerge. Recognizing which pattern a test uses tells you what kind of drift it can and cannot catch:

| Pattern | Mechanism | Example | Catches |
|---|---|---|---|
| **Static** | AST/text analysis of source | Every `--out` script mentions the guard | Wiring drift in scripts that can't be run |
| **Behavioural** | Direct function call | `reject_repo_results` refuses protected paths | Guard logic regression |
| **Bit-identical replay** | Recompute released RNG draws, compare arrays | Calibration replays vs `detection_window` | One-RNG-call drift in study replays |
| **Statistical invariance** | Monte-Carlo property, tolerance in standard errors | PDS chance = 0.5 at every pool size | Subtle normalization drift |
| **Known-truth simulation** | Data fixed by construction, estimate must recover it | δ² unbiasedness across signal regimes | Biased estimator logic |
| **Refusal contract** | Assert the invalid input raises | Non-finite prediction raises `ValueError` | Silent scoring of garbage |

The three patterns that most distinguish this suite from a conventional test base are worth examining individually.

Sources: [test_repo_contracts.py](/tests/test_repo_contracts.py#L41-L83), [test_pds.py](/tests/test_pds.py#L97-L104)

### Bit-identical replay contracts

Several analysis arms are *replays*: reimplementations of the released criterion that a paper's calibration numbers depend on. The contract is not "close enough" — it is exact array equality (`np.array_equal`) between the replay and the packaged function, because a null applied to a drifted replay describes some other rule, and every false-positive rate built on it would be wrong. The same exactness standard applies across the cross-fit arm (split halves must match the released construction bit for bit), the plate-centred identification arm, and the replicate-reference study (the mean of per-row PDS scores must equal the packaged mean to 1e-12, since "the study must score through the manuscript's harness, not a lookalike").

Sources: [test_resolution_calibration.py](/tests/test_resolution_calibration.py#L1-L12), [test_hard_competitor_crossfit.py](/tests/test_hard_competitor_crossfit.py#L46-L54), [test_replicate_reference.py](/tests/test_replicate_reference.py#L31-L44)

### Statistical invariance contracts

The PDS suite pins three properties that the entire study *assumes* but had never checked. Chance is 0.5 at every candidate-set size (verified with 3,000 Monte-Carlo trials per pool size, tolerance ±0.02); uniform candidate subsampling leaves the expected score unchanged — a preregistered property (P1) separating "the pool is smaller" from "the pool is easier"; and variance falls as the pool grows. Critically, the subsampling test guards its own validity: it first asserts the test geometry sits in the 0.60–0.85 band, because a saturated geometry at PDS ≈ 1.0 would pass the invariance check while testing nothing. The metric's mathematical definition is covered in [Perturbation Discrimination Score](14-perturbation-discrimination-score) and its residual axis in [Residual PDS for Allele Specificity](15-residual-pds-for-allele-specificity).

> [!TIP]
> Tolerances in the estimator suite are stated in *standard errors of the simulation*, not round numbers (`assert abs(np.mean(vals) - true) < 4 * se`). This means tightening the estimator — reducing its variance — automatically tightens the test. A fixed tolerance would silently weaken as the code improved; an SE-scaled tolerance keeps the stringency constant.

Sources: [test_pds.py](/tests/test_pds.py#L97-L150), [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L1-L16)

### Known-truth simulation contracts

The resolution estimator claims to measure quantities that cannot be observed directly, so the only test that can establish correctness builds data where the answer is fixed by construction: perturbation means drawn with a known between-perturbation separation, plus noise of known magnitude. Tests then assert the estimate recovers the truth — δ² centered across four signal regimes including zero, η² not absorbing signal, permutation-null P-values uniform under the null yet powered against real signal, and 95% bootstrap intervals covering the truth at the right rate. One test even *reproduces a historical defect* on purpose: it demonstrates that independent reference means bias the signal downward by a predicted `2 * eta2_ref / H`, encoding the failure that once put 13 of 16 real points at exactly zero.

Sources: [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L41-L121), [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L124-L151)

## Refusal Contracts: The Negative Surface

A recurring theme is that invalid inputs must *fail loudly*, not produce plausible-looking numbers. The suite catalogs refusals systematically across modules:

| Module | Refused input | Expected behavior |
|---|---|---|
| `evaluation/pds.py` | Non-finite prediction (NaN/±inf) | `ValueError` — pins the incident where scVIDR scored 1.020 |
| `evaluation/pds.py` | Zero prediction / single candidate | Chance (0.5), not arbitrary rank or `ZeroDivisionError` |
| `resolution/` | One measurement per perturbation | `ValueError` — h=1 cannot separate noise from signal |
| `resolution/` | Mismatched stacked statistics | `ValueError` — caller error, not a silent default |
| `resolution/report.py` | Unrecognised interpolation target | `ValueError` — "silently picking a construction would change what the number means" |
| `resolution/report.py` | Fewer than three cell splits | `NaN` + explanatory note, not a weaker silent fallback |
| `resolution/` (AnnData) | `layer` + `use_rep` together | `ValueError` — mutually exclusive |
| `resolution/` (grouping) | Perturbation with too few cells | Named exclusion, never silent dropping |

The last two rows illustrate an interpretability principle beyond simple exception-raising: silent exclusion is how "a benchmark quietly changes what it measured", so excluded perturbations must be *named* with their reason, and a zero ordering probability must always come with an explanation of which of two legitimate causes produced it.

Sources: [test_pds.py](/tests/test_pds.py#L156-L172), [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L229-L253), [test_resolution_report.py](/tests/test_resolution_report.py#L130-L135), [test_resolution_report.py](/tests/test_resolution_report.py#L201-L209), [test_anndata_contract.py](/tests/test_anndata_contract.py#L63-L68)

## Interface Contracts at Module Boundaries

Between the repository-level and estimator-level contracts sit boundary contracts for the public API surfaces. `test_anndata_contract.py` pins the preprocessing contract using a duck-typed `SimpleNamespace` stand-in for AnnData — no real `.h5ad` file or anndata install is needed. It asserts that every preprocessing decision is *recorded in metadata* (which representation was used, whether reduction/normalization/log1p/HVG were applied, the sampling seed), that sparse-to-dense materialization emits a memory warning with a byte estimate, and that conflicting representation requests raise. This metadata-recording pattern is what makes the contract verifiable: the test reads the *effective* configuration back out rather than trusting the call succeeded. The user-facing side of this boundary is documented in [CLI & AnnData Contract](21-cli-and-anndata-contract).

At the metrics boundary, `test_evaluation_contract.py` is the shortest file in the suite but pins the most consequential identity: feeding a variant's true delta as its own prediction, in a same-gene candidate pool, must yield exactly `PDS_cos == 1.0` and `pearson_delta == 1.0` through the `evaluate_variant` adapter. Combined with the PDS invariance suite, this establishes a continuous chain of trust from raw scorer to adapter — the adapter cannot dilute what the scorer guarantees. The adapter's full behavior lives in [evaluate_variant Metric Adapter](17-evaluate_variant-metric-adapter).

Sources: [test_anndata_contract.py](/tests/test_anndata_contract.py#L12-L60), [test_evaluation_contract.py](/tests/test_evaluation_contract.py#L1-L24)

## Toolchain and Execution Model

The suite's execution model is deliberately dual-mode. The `dev` extra installs only `pytest>=7.0` — no heavyweight test stack — and `pyproject.toml` configures pytest minimally:

| Setting | Value | Rationale |
|---|---|---|
| `testpaths` | `["tests"]` | Single discovery root |
| `addopts` | `-q --durations=5` | Quiet output; surface the ~25 s simulation tests |
| `markers` | `workspace` | Tests needing `PERTRESOLVE_DATA` are skipped without it |
| `dev` extra | `pytest>=7.0` | NumPy-only core keeps the barrier low |

Five test modules carry an `if __name__ == "__main__"` runner that executes every `test_` function and exits non-zero on failure, so the contracts run under CI *or* as bare `python tests/test_file.py` invocations on machines without pytest installed — a residue of the era when the repository had no test runner configured at all, retained intentionally. The `workspace` marker formalizes the one place where the no-workspace rule bends: anything requiring the unredistributed compute workspace is marked and skipped rather than silently passing or failing. Estimator simulations with hundreds of replicates are the slowest members of the suite (roughly 25 seconds total), which is exactly what makes them capable of detecting a *bias* rather than only a crash.

Sources: [pyproject.toml](/pyproject.toml#L38-L67), [test_repo_contracts.py](/tests/test_repo_contracts.py#L160-L165), [test_resolution_scaling.py](/tests/test_resolution_scaling.py#L8-L15)

## How the Contracts Fit the Reproducibility Architecture

Viewed end-to-end, the test suite closes the loop of the repository's provenance chain. [Canonical Results & Provenance](24-canonical-results-and-provenance) explains how cited tables are promoted deliberately into `results/`; the contract suite is the enforcement mechanism that keeps that promotion meaningful — the guard tests make accidental overwrite impossible, the replay tests make replay drift impossible, and the frozen decision-table tests (five verdict cases from `NOT_INFORMATIVE` through `UNDERSTATING` to `INCONCLUSIVE`) make it impossible to quietly reinterpret what a verdict means. Similarly, the split-half and window contracts pin the estimators documented in [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference) and [Detection & Identification Windows](9-detection-and-identification-windows), while the unbiasedness suite anchors [Unbiased Signal & Noise Estimation](11-unbiased-signal-and-noise-estimation). The end-to-end demo contract additionally guarantees the path walked in [Dataset Resolution Walkthrough](4-dataset-resolution-walkthrough) always executes from a fresh clone.

For a practical reading order: if you came here from [Paper Reproduction Pipeline](23-paper-reproduction-pipeline), start with `test_repo_contracts.py` since it validates the reproduction entry points; if you are extending the metrics, read `test_pds.py` first — its docstring is effectively the specification for any new scorer you add; and if you are adding a new `--out` script, the static contract will fail your PR until the guard is wired in, by design.
