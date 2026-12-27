

PertResolve ships analysis scripts whose inputs and scoring targets do not live inside the repository, and whose `results/` tree backs published manuscript numbers. This page explains the small module that keeps both facts safe at runtime: `pertresolve/paths.py`, which resolves **external input roots explicitly or fails loudly**, and **refuses to write outputs into the protected results tree**. It covers the five public guards, the two environment variables, the standard script preamble that wires them, and the contract tests that stop the guards from silently rotting. For how the CLI surfaces these contracts to users, see [CLI & AnnData Contract](21-cli-and-anndata-contract); for how guarded runs feed the paper, see [Paper Reproduction Pipeline](23-paper-reproduction-pipeline).

## The Problem the Guards Solve

The analysis scripts in `scripts/` and `results/` were originally run inside a compute workspace holding per-gene expression arrays, protein embeddings, and a shared evaluation harness — none of which is redistributed with the repository. The module's stated design rule is that the location of that workspace is resolved *explicitly* and the code "fails loudly when it cannot, instead of silently reading from a path that only existed on the original machine." Two distinct roots are involved and must not be confused: `resolve_base` (the external workspace, never inferred) and `repo_root` (this repository, inferred from the module's own location and validated) ([paths.py](pertresolve/paths.py#L1-L22)).

The second problem is one-sided writes. The tables under `results/` are promoted there deliberately, one at a time, after being checked, because they back manuscript numbers. A re-run that writes straight back into that tree could silently replace a cited value with the output of a changed script — the exact failure `reject_repo_results` exists to make impossible ([paths.py](pertresolve/paths.py#L135-L143)).

Notably, `configs/default.yaml` contains only evaluation parameters (`n_sub`, seeds, split and gene lists) and no filesystem locations at all — path policy is deliberately CLI-and-environment-driven rather than hidden in config files, so a run's data provenance is visible on its command line ([default.yaml](configs/default.yaml#L1-L22)).

## Guard API at a Glance

The module exports exactly five functions plus two environment-variable constants; everything else is private ([paths.py](pertresolve/paths.py#L29-L43)).

| Guard | Signature focus | Failure mode | Purpose |
|---|---|---|---|
| `repo_root()` | no arguments | `RuntimeError` | Infer the repository root and validate it against markers |
| `resolve_base(cli, *, what, env_var, flag)` | CLI value → env var, **no fallback** | `SystemExit` naming flag + env var | Resolve a non-redistributed input directory |
| `require_inputs(*paths)` | any number of paths | `SystemExit` listing full paths | Fail with the exact missing files before any work starts |
| `reject_repo_results(out, *, flag)` | output dir, may not exist yet | `SystemExit` if inside `<repo>/results` | Protect committed canonical tables |
| `add_harness_to_path(base)` | resolved workspace | `SystemExit` if no harness found | Import the committed scorer, not a stale local copy |

Sources: [paths.py](pertresolve/paths.py#L29-L43), [paths.py](pertresolve/paths.py#L46-L205)

Two environment variables name the two external dependencies. Both directories are public-or-procured but too large to redistribute, so the repository refuses to guess them ([paths.py](pertresolve/paths.py#L35-L43)):

| Variable | Names | Consumed by |
|---|---|---|
| `PERTRESOLVE_DATA` | compute workspace: per-gene arrays, shared scorer | every `--base` script; exported for the harness |
| `PERTRESOLVE_ATLAS_DIR` | external `.h5ad` atlases (Replogle, Norman, Adamson, sci-Plex, VCC) | atlas-reading scripts via `resolve_base` parameterization |

## Input Resolution: `resolve_base` and `require_inputs`

`resolve_base` implements a strict two-source resolution order — the CLI value first, then the environment variable — and then validates existence, expanding `~` and resolving to an absolute path on success ([paths.py](pertresolve/paths.py#L63-L102)). The docstring is explicit that there is *deliberately no fallback*: any inferred value would be wrong and would turn a missing dependency into a confusing read error further down the pipeline. The function is parameterized with `what`, `env_var`, and `flag` so the same code serves different roots with correct error messages — the atlas directory is resolved with `what="the perturbation atlas directory"`, `env_var=ATLAS_ENV_VAR`, `flag="--atlas-dir"` in one call site ([replicate_reference.py](scripts/analysis/replicate_reference.py#L418-L425)).

```mermaid
flowchart TB
    CLI["--base / --atlas-dir value"] --> RB["resolve_base()"]
    ENV["PERTRESOLVE_DATA / PERTRESOLVE_ATLAS_DIR"] --> RB
    RB -- "no value from either source" --> X1["SystemExit: 'Could not locate ...<br/>Pass --flag /path or set ENV_VAR'"]
    RB -- "value given, not a directory" --> X2["SystemExit: 'does not exist ...<br/>(resolved from flag/env)'"]
    RB -- "valid" --> BASE["absolute existing workspace path"]
    BASE --> RI["require_inputs(*expected files)"]
    RI -- "any missing" --> X3["SystemExit: full paths of every<br/>missing input, no partial work"]
    RI -- "all present" --> OK["run proceeds"]
```

`require_inputs` is the second line of defense: even with a valid `--base`, a script pointed at the *wrong* directory would otherwise crash deep inside a loader with an opaque `FileNotFoundError`. The guard instead lists every missing path at once, with the resolved absolute paths, before any seeded computation begins ([paths.py](pertresolve/paths.py#L105-L118)). A typical allele script checks its raw reconstruction files this way immediately after resolving the workspace ([replicate_reference.py](scripts/analysis/replicate_reference.py#L78-L80)).

> [!TIP]
> The no-fallback rule is a *diagnosability* trade, not a convenience trade. Because `resolve_base` quotes back the exact flag or environment variable that produced a bad value (`(resolved from ...)`), a misconfiguration is reported in one line at startup rather than as a stack trace from inside `np.load` minutes later.

## The Canonical Scorer Cannot Be Shadowed: `add_harness_to_path`

`add_harness_to_path(base)` closes a subtler input-side hole: which *scorer* a run imports. The shared evaluation harness is committed at `scripts/analysis/harness.py` and is the canonical definition of the pseudobulk target, the tie-aware PDS and the held-out design; it is preferred over any copy left in a compute workspace "so that a run cannot silently score against a stale local variant of the scorer." A workspace copy at `<base>/unified` remains a fallback for machines predating the change, and the workspace path is exported via `os.environ.setdefault(ENV_VAR, ...)` so the harness can resolve its arrays on first use ([paths.py](pertresolve/paths.py#L172-L204)).

On the harness side, the workspace is pinned **lazily**: `_BASE` starts as `None` and is resolved from `PERTRESOLVE_DATA` on first use, so importing the module never depends on a path that only existed on the original machine. By contrast, the committed benchmark table is read eagerly from `repo_root() / "data" / "pertresolve_bench.csv"` at import time — committed inputs are resolved from the repository, external ones from the explicit workspace ([harness.py](scripts/analysis/harness.py#L25-L54), [harness.py](scripts/analysis/harness.py#L57-L76)). Analysis scripts then wire the two together in one idiom: `add_harness_to_path(base)`, `import harness as H`, `H.set_base(base)` ([replicate_reference.py](scripts/analysis/replicate_reference.py#L72-L75)).

`repo_root()` itself is a validated inference, not a guess. It takes `Path(__file__).resolve().parents[1]` and checks the three markers `pertresolve`, `results`, and `setup.py`; if any is missing — i.e., the module was copied out of the package — it raises `RuntimeError` telling you `paths.py must stay inside the repository` ([paths.py](pertresolve/paths.py#L32-L60)).

## Output Guards: `reject_repo_results`

The output guard is the inverse of the input guards: rather than refusing to read from a guessed path, it refuses to *write* into one specific protected region. Its decision logic has three branches ([paths.py](pertresolve/paths.py#L135-L169)):

```mermaid
flowchart TB
    A["--out value<br/>(may not exist yet)"] --> B["expanduser().resolve()"]
    B --> C{"Does any ancestor (or the path itself)<br/>contain all repo markers?"}
    C -- "No checkout found" --> D["return resolved path<br/>(no-op: ordinary scratch workspace)"]
    C -- "Checkout found" --> E{"Is path == repo/results<br/>or results an ancestor?"}
    E -- "Yes" --> F["SystemExit: 'may not point inside ...<br/>Write to a scratch directory ...<br/>promote the file deliberately'"]
    E -- "No (e.g. repo/build/scratch)" --> G["return resolved path"]
    D --> H["caller: out.mkdir(parents=True, exist_ok=True)"]
    G --> H
    F --> I["process exits before any write"]
```

Two implementation details carry the design weight. First, the repository is located from the *output* directory, not from where the module sits — the `_repository_containing` helper walks the path's parents looking for the markers, because resolving from the module "breaks the moment the package is copied to a compute box, and, worse, it would then stop protecting a repository checkout that the copied code was pointed at" ([paths.py](pertresolve/paths.py#L121-L132)). Second, "no checkout found" is the *ordinary* success case on a compute box, where the package is deployed outside the repository; refusing there would protect nothing, so the guard returns the resolved path unchanged ([paths.py](pertresolve/paths.py#L156-L168)).

> [!TIP]
> Because `reject_repo_results` is a deliberate no-op outside any checkout, callers can invoke it *unconditionally* — including the packaged CLI, which runs from a pip install where the repository does not exist on disk. That is what lets one guard serve both the analysis scripts and `pertresolve-resolution` without an install-mode flag.

Callers consistently pair the guard with directory creation *after* it passes: the packaged CLI routes `--out` through `reject_repo_results(args.out)` before `mkdir(parents=True, exist_ok=True)` and writes `resolution_report.json` / `resolution_window.csv` only then ([cli.py](pertresolve/resolution/cli.py#L121-L143)), and the batch-reproducibility script does the same at the top of `main()` before any output files are named ([replicate_reference.py](scripts/analysis/replicate_reference.py#L414-L415)).

## The Standard Script Preamble

Scripts follow a shared preamble whose *ordering* is itself a guarantee. `run_all_splits.py` resolves `--base` and `--out` immediately after argument parsing and comments that "Arguments are resolved before the numeric stack is imported and before any data is touched, so the order of every seeded operation below is unchanged" — guard failures surface as clean `SystemExit` messages, never after minutes of seeded compute ([run_all_splits.py](scripts/run_all_splits.py#L23-L43)). Its `--out` is `required=True` "on purpose, so a re-run cannot overwrite the committed canonical table under the repository's results/ directory" — an unset `--out` cannot silently default to the repo ([run_all_splits.py](scripts/run_all_splits.py#L35-L43)).

| Script | Input resolution | Extra input checks | Output guard |
|---|---|---|---|
| `scripts/run_all_splits.py` | `resolve_base(args.base)` | `require_inputs(bench csv)` | `reject_repo_results(args.out)` |
| `scripts/analysis/replicate_reference.py` | `resolve_base(a.base)` or atlas-parameterized variant | `require_inputs` per allele raw files and per atlas `.h5ad` | `reject_repo_results(a.out)` then `mkdir` |
| `scripts/analysis/harness.py` (library) | lazy `set_base` → `resolve_base` | per-gene file checks in loaders | n/a (reads only) |
| `scripts/build_bench_features.py` | `repo_root()` for committed inputs | `require_inputs` | imports `reject_repo_results` for `--out` |
| `pertresolve/resolution/cli.py` (packaged CLI) | user-supplied `.h5ad`, checked with `exists()` | `--control` value verified in labels | `reject_repo_results(args.out)` then `mkdir` |

Sources: [run_all_splits.py](scripts/run_all_splits.py#L42-L56), [replicate_reference.py](scripts/analysis/replicate_reference.py#L72-L113), [harness.py](scripts/analysis/harness.py#L57-L76), [build_bench_features.py](scripts/build_bench_features.py#L43-L46), [cli.py](pertresolve/resolution/cli.py#L85-L123)

## Enforcement: Tests as Repository Contracts

The guards are checked instead of trusted, by three tests in `tests/test_repo_contracts.py`. Their docstring records the audit that motivated them: "Twenty-six of the thirty-eight scripts taking `--out` never called `reject_repo_results`, including `scripts/run_all_splits.py`, the one the README names one line above the sentence" — the tests exist because the gap was real ([test_repo_contracts.py](tests/test_repo_contracts.py#L1-L20)).

| Test | Kind | What it proves |
|---|---|---|
| `test_every_out_taking_script_guards_the_results_tree` | Static AST scan | Every script under `scripts/` and `results/` declaring `--out` mentions `reject_repo_results`; new unguarded scripts fail CI |
| `test_the_guard_actually_refuses` | Behavioural | The guard rejects `results/` and `results/canonical/x.csv` with "may not point inside", and passes through `build/scratch` |
| `test_a_real_script_refuses_a_results_path` | End-to-end subprocess | `results/pilot_validation/pilot_validate.py --out results/pilot_validation` exits non-zero with the refusal message |

Sources: [test_repo_contracts.py](tests/test_repo_contracts.py#L36-L83), [test_repo_contracts.py](tests/test_repo_contracts.py#L86-L93)

The static scan is chosen deliberately over behavioural testing of all scripts: most cannot start without the non-redistributed compute workspace, so "closes that gap" falls to the end-to-end test on the one script that runs from committed tables alone ([test_repo_contracts.py](tests/test_repo_contracts.py#L59-L70)). One scope decision matters for maintainers: `SCRIPT_ROOTS = ("scripts", "results")` excludes `pertresolve/` on purpose, because the packaged CLI must keep working from a non-editable install where the repository — and therefore `results/` — is not on disk at all and `repo_root()` cannot resolve. Excluding it keeps the contract test itself runnable everywhere ([test_repo_contracts.py](tests/test_repo_contracts.py#L35-L38)).

## Scope Boundaries: What Is — and Is Not — Guarded

The guard system has a two-tier scope. Analysis scripts (the repo tier) get the full treatment: explicit workspace resolution, file-existence checks, output-tree protection. The packaged library (the install tier) gets a lighter, self-contained pattern: `PertResolveBench.load()` looks for `data/pertresolve_bench.csv` under the package root by default, accepts an explicit `data_dir`, and raises a plain `FileNotFoundError` naming the checked path if absent — explicit enough for a library whose only input is committed data ([bench.py](pertresolve/bench.py#L40-L62)).

Three things are explicitly *not* protected, and each is a reasoned omission rather than an oversight: paths outside any repository checkout are returned unchanged because there is nothing protected to refuse ([paths.py](pertresolve/paths.py#L156-L161)); sibling directories of `results/` are writable by design, since the guard checks only `results` and its descendants — verified by the `build/scratch` pass-through test ([test_repo_contracts.py](tests/test_repo_contracts.py#L82-L83)); and configuration files carry no paths at all, so no config edit can redirect reads or writes ([default.yaml](configs/default.yaml#L1-L22)).

## Troubleshooting

All guard failures are `SystemExit` (or one `RuntimeError`) with actionable text; none produce tracebacks. The messages are quoted verbatim from the source so searches match exactly.

| Message fragment | Trigger | Fix |
|---|---|---|
| `Could not locate ... Pass --base /path/to/dir or set PERTRESOLVE_DATA` | Neither flag nor env var supplied for the workspace | Export the variable or pass the flag; the directory is not redistributed |
| `... does not exist: ... (resolved from --base)` / `(resolved from PERTRESOLVE_DATA)` | Value supplied but not an existing directory | Check spelling of the path; the suffix tells you which source produced it |
| `Missing required input(s): ...` | Workspace resolved but expected files absent | Point `--base` at the workspace containing those files |
| `--out may not point inside <repo>/results` | Output path resolves into the protected tree | Write to a scratch directory, compare against the committed table, then promote deliberately |
| `Inferred repository root ... is missing ...` | `paths.py` copied out of the package | Keep the module inside a real repository checkout |

Sources: [paths.py](pertresolve/paths.py#L91-L118), [paths.py](pertresolve/paths.py#L164-L168), [paths.py](pertresolve/paths.py#L54-L59)

## Where to Go Next

The guards are one layer of the reproducibility stack. To see how the guarded scripts' committed outputs are audited, continue to [Canonical Results & Provenance](24-canonical-results-and-provenance); for the full reproduction workflow that starts from a resolved workspace, see [Paper Reproduction Pipeline](23-paper-reproduction-pipeline); and for the wider contract-test suite these guards belong to, see [Tests as Repository Contracts](25-tests-as-repository-contracts). If you are arriving from the user-facing side, [CLI & AnnData Contract](21-cli-and-anndata-contract) documents the `pertresolve-resolution` entry point whose `--out` behavior is defined here.