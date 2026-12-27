

This page documents the two interfaces through which PertResolve meets your data: the `pertresolve-resolution` command-line tool and the explicit AnnData preprocessing contract that governs how an `.h5ad` file becomes the matrix the diagnostics actually measure. The design thesis is uniform across both: **nothing happens to your representation implicitly**. The CLI does not normalize, log-transform, or select genes; instead, every choice — requested and effective — is recorded in a versioned, JSON-serializable metadata dict that travels with the result. If you need the hands-on usage first, start with [Dataset Resolution Walkthrough](4-dataset-resolution-walkthrough); the semantics of the four measured axes live in the Resolution Diagnostics Core pages.

Sources: [pyproject.toml](pyproject.toml#L50-L52), [cli.py](pertresolve/resolution/cli.py#L1-L7), [profiles.py](pertresolve/resolution/profiles.py#L171-L184), [README.md](README.md#L140-L154)

## The Public Surface: One Entry Point, Three Ways In

The package exposes a single console script, registered in `pyproject.toml` under `[project.scripts]` as `pertresolve-resolution`, bound to `pertresolve.resolution.cli:main`. The Python API is deliberately broader than the CLI: `resolution_report` accepts a plain NumPy matrix and label array with no AnnData dependency at all, while `profiles_from_anndata` and `preprocess_anndata` provide the AnnData-facing path as standalone, importable functions. The demo script `examples/run_resolution_demo.py` exercises the third route — a bundled `.npz` file — proving the core diagnostics run on nothing more than NumPy and pandas.

```mermaid
flowchart TD
    A["data.h5ad"] --> B["cli.main()<br/>argparse contract"]
    B --> K["SystemExit with diagnostics<br/>on any contract violation"]
    B --> C{"input source<br/>(mutually exclusive)"}
    C -->|"default / --layer"| D["preprocess_anndata<br/>densify + memory estimate<br/>+ optional PCA"]
    C -->|"--use-rep"| E["obsm representation<br/>PCA bypassed"]
    D --> F["dense NumPy matrix<br/>+ preprocessing metadata"]
    E --> F
    F --> G["group_profiles<br/>one shuffle → disjoint groups"]
    G --> H["resolution_report<br/>four independent axes"]
    H --> I["stdout: report.summary()"]
    H --> J["--out: resolution_report.json<br/>+ resolution_window.csv"]
```

Sources: [pyproject.toml](pyproject.toml#L50-L52), [pyproject.toml](pyproject.toml#L28-L41), [resolution/\_\_init\_\_.py](pertresolve/resolution/__init__.py#L9-L25), [run_resolution_demo.py](examples/run_resolution_demo.py#L12-L16)

| Entry point | Dependency floor | Input format | Best for |
| :--- | :--- | :--- | :--- |
| `pertresolve-resolution` (CLI) | core + `io` extra (`anndata`, `scikit-learn`) | `.h5ad` | One-shot dataset reports with auditable JSON output |
| `resolution_report(X, labels, ...)` | NumPy + pandas only | dense matrix + labels | Pipelines that already hold a representation |
| `profiles_from_anndata(...)` | core + `io` extra | AnnData object | Programmatic use of the same contract as the CLI |
| `examples/run_resolution_demo.py` | NumPy only | `.npz` | Smoke-testing the interface without any data download |

Sources: [pyproject.toml](pyproject.toml#L33-L41), [cli.py](pertresolve/resolution/cli.py#L23-L47), [report.py](pertresolve/resolution/report.py#L125-L157), [run_resolution_demo.py](examples/run_resolution_demo.py#L19-L47)

## The CLI Parameter Contract

`main()` builds an `argparse` parser whose parameters map one-to-one onto the `resolution_report` library signature — the CLI is a thin, type-checked adapter, not a second code path. Two arguments are required (`--perturbation-key`, `--control`) because guessing either would silently score the wrong contrast. The `--depth` default of 50 combines with the fixed four-group design: a perturbation needs `4 × depth` cells (200 at the default) to enter the report at all, and this arithmetic is stated in the `--help` text rather than discovered at runtime.

Sources: [cli.py](pertresolve/resolution/cli.py#L50-L88), [cli.py](pertresolve/resolution/cli.py#L63-L66), [report.py](pertresolve/resolution/report.py#L139-L140)

| Argument | Type | Default | Contract semantics |
| :--- | :--- | :--- | :--- |
| `h5ad` (positional) | `Path` | required | AnnData file; existence checked before any parsing |
| `--perturbation-key` | str | required | Column of `obs` naming each cell's perturbation |
| `--control` | str | required | Value of that column marking control cells |
| `--depth` | int | 50 | Cells per group; four disjoint groups are cut, so `4 × depth` cells per perturbation are required |
| `--n-seeds` | int | 8 | Independent cell splits averaged over |
| `--n-boot` | int | 1000 | Bootstrap resamples for recovery probabilities |
| `--seed` | int | 0 | Base seed (shuffle + PCA random state) |
| `--n-components` | int | 50 | PCA dimensions before measuring; `0` keeps the full space |
| `--use-rep` | str | None | Read `obsm[USE_REP]` instead of the expression matrix; PCA bypassed |
| `--layer` | str | None | Read `layers[LAYER]` instead of `X` |
| `--no-window` | flag | off | Skip the per-perturbation detection window (the slowest stage); detection fraction becomes unavailable rather than guessed |
| `--no-cross-seed` | flag | off | Skip the optional cross-seed identification reference; primary axes unchanged |
| `--out` | `Path` | None | Directory receiving `resolution_report.json` and, when computed, `resolution_window.csv` |

Sources: [cli.py](pertresolve/resolution/cli.py#L58-L88)

Note the asymmetry built into `--n-components`: the CLI parses it as an int with `0` meaning "keep full space", then translates to `None` before calling the library (`n_components=(None if n_components == 0 else n_components)`). The raw CLI value is preserved in metadata as `requested_n_components_cli`, so the provenance record reflects what the user typed, not the adapter's translation.

Sources: [cli.py](pertresolve/resolution/cli.py#L40-L46), [cli.py](pertresolve/resolution/cli.py#L73-L75)

## The Error Contract: Failures as Diagnostics

The CLI converts every anticipated failure into `SystemExit` carrying a message that names the fix, reserving tracebacks for genuine bugs. This is an explicit design decision recorded in the code: `ValueError` exceptions from the library are "the caller's problem to fix, not a crash to debug". The most elaborate diagnostic is the missing-control case: rather than a bare assertion, the CLI counts every value of the perturbation column, prints the ten most frequent with cell counts, and explains that a control is usually the largest group or a non-targeting label.

Sources: [cli.py](pertresolve/resolution/cli.py#L110-L118), [cli.py](pertresolve/resolution/cli.py#L98-L108)

| Failure mode | Trigger | Diagnostic emitted |
| :--- | :--- | :--- |
| Missing `anndata` | `.h5ad` input without the `io` extra | Names the missing package and offers the direct library call as an alternative ([cli.py](pertresolve/resolution/cli.py#L25-L32)) |
| File not found | positional path does not exist | `no such file: <path>` before any load work ([cli.py](pertresolve/resolution/cli.py#L90-L91)) |
| Unknown perturbation key | key absent from `obs.columns` | Quotes the key and lists up to 30 available columns ([cli.py](pertresolve/resolution/cli.py#L34-L37)) |
| Unknown control value | no cell carries the control label | Ten most frequent `obs` values with counts, plus control-selection guidance ([cli.py](pertresolve/resolution/cli.py#L98-L108)) |
| `layer` + `use_rep` together | mutually exclusive source selection | `ValueError` → `SystemExit`: "choose one input" ([profiles.py](pertresolve/resolution/profiles.py#L204-L205)) |
| Dataset untenable | `ValueError` from `resolution_report` | `cannot measure this dataset: <reason>` ([cli.py](pertresolve/resolution/cli.py#L115-L118)) |
| Protected output path | `--out` resolves inside the repository's `results/` | Refusal explaining that those tables back manuscript numbers ([paths.py](pertresolve/paths.py#L164-L168)) |

The protected-output refusal is handled by `reject_repo_results`, imported from `pertresolve.paths` and applied before the output directory is created. Its internal mechanics — repository detection via marker files, deliberate one-at-a-time promotion of canonical tables — are the subject of [Explicit Path & Output Guards](22-explicit-path-and-output-guards); here it matters only as the final clause of the CLI's failure contract.

Sources: [cli.py](pertresolve/resolution/cli.py#L18-L20), [cli.py](pertresolve/resolution/cli.py#L121-L123), [paths.py](pertresolve/paths.py#L135-L143)

## The AnnData Preprocessing Contract

`preprocess_anndata` is the single function through which any AnnData object becomes a measurement matrix, and its docstring states the contract's core clause: it *intentionally* does not normalize counts, apply `log1p`, or select highly variable genes. The selected value — `X`, `layers[layer]`, or `obsm[use_rep]` — is assumed to already be the representation the caller wants to measure. This inverts the typical single-cell tool convention, where a CLI quietly applies a standard scanpy-style recipe; here the recipe would falsify the measurement, because resolution diagnostics score the geometry you supply, not the geometry a default pipeline produces.

Sources: [profiles.py](pertresolve/resolution/profiles.py#L174-L184), [README.md](README.md#L153-L154)

Source selection follows a strict precedence with one hard constraint: `use_rep` wins over `layer`, which wins over `X`, and `layer` together with `use_rep` raises `ValueError` immediately. Supplying `use_rep` also disables PCA entirely — an embedding is already an explicit representation, so reducing it again would silently redefine the measured space. PCA applies only when a matrix source was selected *and* `n_components` is strictly less than the input width; requesting at least the full width is not an error but a no-op, recorded as `reduction: "none"`.

Sources: [profiles.py](pertresolve/resolution/profiles.py#L213-L224), [profiles.py](pertresolve/resolution/profiles.py#L238-L252)

```mermaid
flowchart TD
    S["preprocess_anndata(adata)"] --> V{"layer AND use_rep<br/>both set?"}
    V -->|yes| X1["ValueError: mutually exclusive"]
    V -->|no| P{"use_rep set?"}
    P -->|yes| O["read obsm[use_rep]<br/>source_kind = obsm"]
    P -->|no| L{"layer set?"}
    L -->|yes| LY["read layers[layer]<br/>source_kind = layer"]
    L -->|no| M["read X<br/>source_kind = X"]
    O --> D["estimate dense footprint<br/>warn at ≥ 2 GB"]
    LY --> D
    M --> D
    D --> DEN["materialise dense NumPy array<br/>(.todense() if sparse)"]
    DEN --> PCA{"use_rep is None AND<br/>n_components < width?"}
    PCA -->|yes| R["PCA(n_components,<br/>random_state=seed) on float32"]
    PCA -->|no| N["reduction = none"]
    R --> META["JSON-serialisable<br/>preprocessing dict"]
    N --> META
```

Sources: [profiles.py](pertresolve/resolution/profiles.py#L204-L252)

Because a dense matrix is the easiest thing to create accidentally from a sparse AnnData input, the contract treats memory as a first-class quantity. Before materialising anything, the function computes the dense footprint in bytes from shape and dtype, emits a `UserWarning` when it reaches the `dense_warning_gb` threshold (default 2.0 GB), and records the estimate — including the warning text itself — in metadata. The warning is advisory, not a limit: callers with the memory can opt in, and the output then documents exactly how much was assumed.

Sources: [profiles.py](pertresolve/resolution/profiles.py#L38-L42), [profiles.py](pertresolve/resolution/profiles.py#L226-L236)

> [!TIP]
> The contract's defining commitment is "measured as supplied": the metadata dict hard-codes `normalization: "none"`, `log1p: False`, `hvg_selection: False` — not as absent keys but as explicit `False` values. Any downstream analysis can therefore verify from the JSON alone that no hidden preprocessing occurred, without inspecting the code that produced it.

## Preprocessing Metadata: The Auditable Record

Every contract invocation returns `(X, preprocessing)`, and the second element is a flat, JSON-serializable dict stamped with `contract_version: 1`. It records both sides of every decision: what was requested and what was applied. This requested-versus-effective split is the contract's provenance mechanism — a report can be re-derived or audited years later purely from its metadata.

Sources: [profiles.py](pertresolve/resolution/profiles.py#L254-L276), [profiles.py](pertresolve/resolution/profiles.py#L182-L184)

| Metadata key | Example / type | Meaning |
| :--- | :--- | :--- |
| `contract_version` | `1` | Schema version of the metadata dict |
| `source` | `"X"`, `"layers['counts']"`, `"obsm['latent']"` | Exact origin of the measured matrix |
| `source_kind` | `"X"` / `"layer"` / `"obsm"` | Coarse source class |
| `layer`, `use_rep` | str or `null` | The arguments as passed |
| `normalization`, `log1p`, `hvg_selection` | `"none"`, `False`, `False` | Invariant: no implicit preprocessing |
| `input_shape` / `output_shape` | `[n_cells, K]` | Shape before and after densify + PCA |
| `input_dtype` / `output_dtype` | `"float32"` | Dtype provenance through the pipeline |
| `sparse_input` | bool | Whether `.todense()` was required |
| `dense_memory_estimate_bytes` / `_gb` | int / float | Dense working-set estimate |
| `dense_memory_warning` | str or `null` | Warning text if over threshold, else null |
| `requested_n_components` | int or `null` | What PCA reduction was asked for |
| `n_components_applied` | int or `null` | What PCA actually applied (null if skipped) |
| `reduction` | `"none"` / `"pca"` | Whether reduction ran |
| `pca_random_state` | int or `null` | PCA seed, recorded only when PCA ran |
| `perturbation_key` | str | Added by `profiles_from_anndata` / CLI `_load` |
| `control` | str | Added by `profiles_from_anndata` |
| `depth`, `n_groups`, `sampling_seed` | int | Sampling provenance for regrouping |
| `requested_n_components_cli` | int | Raw `--n-components` value (`0` = full space) |

Sources: [profiles.py](pertresolve/resolution/profiles.py#L254-L275), [profiles.py](pertresolve/resolution/profiles.py#L319-L324), [cli.py](pertresolve/resolution/cli.py#L45-L46)

> [!TIP]
> Requested and effective are tracked separately because they legitimately diverge without error: `n_components=50` against a 40-column embedding is a no-op recorded as `reduction: "none"`, and the CLI's `cross_seed_computed` field similarly diverges from `cross_seed_requested` when fewer than four seeds are available. Treat any metadata pair like this as an intended, documented divergence — not a bug to "fix".

The metadata does not evaporate after preprocessing: `profiles_from_anndata` attaches it to the returned `GroupedProfiles` object via its `preprocessing` attribute, extends it with sampling provenance, and the CLI forwards the same dict into the JSON report payload. One object carries the entire audit trail from `.h5ad` to published number.

Sources: [profiles.py](pertresolve/resolution/profiles.py#L314-L325), [profiles.py](pertresolve/resolution/profiles.py#L59-L61), [cli.py](pertresolve/resolution/cli.py#L128)

## Grouping Rules Enforced at the Boundary

Below the representation contract sits the grouping contract: `group_profiles` cuts each perturbation's cells into the disjoint groups every resolution estimate needs, and three rules are enforced here rather than delegated to the caller. First, **groups come from one shuffle** — each perturbation's groups are cut from a single permutation, making disjointness a property of the construction rather than a post-hoc check. Second, **every profile in one comparison subtracts the same control reference** — mixing shared and per-group references biases the noise/signal difference by twice the control noise. Third, **perturbations that cannot supply the groups are named, not dropped** — exclusions land in the `excluded` dict with a per-perturbation reason string such as `"{count} cells, needs {needed} for {n_groups} groups of {depth}"`.

Sources: [profiles.py](pertresolve/resolution/profiles.py#L8-L26), [profiles.py](pertresolve/resolution/profiles.py#L128-L136), [profiles.py](pertresolve/resolution/profiles.py#L150-L164)

| Validation | Error raised | Why it exists |
| :--- | :--- | :--- |
| `n_groups ≥ 2` | `ValueError` | A single group leaves sampling noise and between-perturbation signal indistinguishable ([profiles.py](pertresolve/resolution/profiles.py#L111-L113)) |
| `depth ≥ 1` | `ValueError` | Depth is a cell count ([profiles.py](pertresolve/resolution/profiles.py#L114-L115)) |
| `len(labels) == X.shape[0]` | `ValueError` | Labels and matrix rows must correspond ([profiles.py](pertresolve/resolution/profiles.py#L118-L119)) |
| control present in labels | `ValueError` | Otherwise the reference is undefined ([profiles.py](pertresolve/resolution/profiles.py#L120-L121)) |
| ≥ 2 perturbations survive filtering | `ValueError` with remedy ("lower depth or n_groups") | Nothing to compare otherwise ([profiles.py](pertresolve/resolution/profiles.py#L137-L140)) |

The resulting `GroupedProfiles` dataclass makes these decisions inspectable rather than implicit: `shared_reference` records which reference convention ran, `control_cells_per_reference` reports how many cells backed each control mean (which can fall below `depth` when the control is small), and `excluded` carries the named exclusions. The sampling design guarantees one shuffle per perturbation seed, so rerunning with the same `seed` reproduces the exact same groups — reproducibility by construction, not by convention.

Sources: [profiles.py](pertresolve/resolution/profiles.py#L45-L78), [profiles.py](pertresolve/resolution/profiles.py#L123-L148), [profiles.py](pertresolve/resolution/profiles.py#L158-L168)

## The Output Contract: What `--out` Produces

With `--out` supplied, the CLI writes two artifacts into the (guard-checked) directory: `resolution_report.json` and — only when the detection window was computed — `resolution_window.csv`. The JSON is not the raw dataclass dump; it is an explicit payload assembled by the CLI from four parts: `report.to_dict()` (the scalar axes, minus array-valued members), dataset identity (`dataset`, `perturbation_key`, `control`), the full `preprocessing` contract dict, and a `sampling` block. The `sampling` block deliberately separates intent from reality via `cross_seed_requested` versus `cross_seed_computed`, the latter requiring at least four seeds.

Sources: [cli.py](pertresolve/resolution/cli.py#L121-L144), [report.py](pertresolve/resolution/report.py#L99-L122)

```json
{
  "...": "scalar axes from report.to_dict()",
  "dataset": "<path to the .h5ad>",
  "perturbation_key": "perturbation",
  "control": "non-targeting",
  "preprocessing": { "contract_version": 1, "source": "X", "...": "full contract dict" },
  "sampling": {
    "depth": 50, "n_groups": 4, "n_seeds": 8, "seed": 0, "n_boot": 1000,
    "with_window": true,
    "cross_seed_requested": true,
    "cross_seed_computed": true
  }
}
```

Sources: [cli.py](pertresolve/resolution/cli.py#L124-L141)

The design intent behind this payload is stated in the module docstring: the numbers are written "so they can be checked rather than taken on trust". Because `preprocessing` and `sampling` are embedded, a single JSON file answers both "what was measured" and "under what contract" — which is precisely what a reviewer or a future re-run needs to reproduce the run without access to the original command line.

Sources: [cli.py](pertresolve/resolution/cli.py#L1-L7), [cli.py](pertresolve/resolution/cli.py#L126-L139)

## Contract Enforcement in Tests

The contract is not documentation-only; `tests/test_anndata_contract.py` pins each clause with regression tests that run against a duck-typed AnnData stand-in (`SimpleNamespace` with `X`, `layers`, `obsm`, `obs`), proving the functions touch only those attributes. The three tests map directly onto contract clauses: the representation metadata records effective choices exactly, the sparse-to-dense path emits the memory warning and quantifies the footprint, and the `layer`/`use_rep` mutual exclusion raises as specified.

Sources: [test_anndata_contract.py](tests/test_anndata_contract.py#L1-L18), [test_anndata_contract.py](tests/test_anndata_contract.py#L21-L67)

| Test | Contract clause pinned | Assertion of record |
| :--- | :--- | :--- |
| `test_profiles_from_anndata_records_effective_representation` | Metadata completeness | `source == "obsm['latent']"`, `source_kind`, `reduction == "none"`, `requested_n_components` vs `n_components_applied`, plus `normalization`, `log1p`, `hvg_selection`, `sampling_seed` ([test_anndata_contract.py](tests/test_anndata_contract.py#L21-L45)) |
| `test_sparse_dense_materialisation_emits_memory_warning` | Memory guard | `pytest.warns(UserWarning, match="dense")`; `sparse_input is True`; exact `dense_memory_estimate_bytes == 6 * 3 * 4` ([test_anndata_contract.py](tests/test_anndata_contract.py#L48-L60)) |
| `test_layer_and_representation_are_mutually_exclusive` | Source exclusivity | `pytest.raises(ValueError, match="mutually exclusive")` ([test_anndata_contract.py](tests/test_anndata_contract.py#L63-L68)) |

This test design reflects a broader repository stance: contracts live in the `tests/` tree so that any change to the CLI surface or metadata schema fails CI before it fails an audit. The full inventory of such contract tests is catalogued in [Tests as Repository Contracts](25-tests-as-repository-contracts).

Sources: [test_anndata_contract.py](tests/test_anndata_contract.py#L1-L9), [pyproject.toml](pyproject.toml#L60-L67)

## Where to Go Next

The natural continuation of this page follows the data outward. [Explicit Path & Output Guards](22-explicit-path-and-output-guards) dissects `reject_repo_results` and the workspace-resolution machinery the CLI imports; [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference) and [Detection & Identification Windows](9-detection-and-identification-windows) explain what the axes written into `resolution_report.json` actually measure; and [Paper Reproduction Pipeline](23-paper-reproduction-pipeline) shows the same contract applied at script scale. For a hands-on tour before diving deeper, return to [Dataset Resolution Walkthrough](4-dataset-resolution-walkthrough).
