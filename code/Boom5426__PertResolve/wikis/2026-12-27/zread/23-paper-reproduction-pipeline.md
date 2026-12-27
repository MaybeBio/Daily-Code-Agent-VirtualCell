

This page documents how the quantitative results behind the PertResolve manuscript can be traced and rerun from this repository. It covers the three reproduction entry tiers, the explicit external-input contract, the canonical analysis generators, the scratch-first output workflow, and the provenance index that maps each figure and supplementary table to its artifact and generator. It is an *Engineering & Reproducibility* page: it describes the operational pipeline, not the mathematics of the diagnostic axes or the evaluation metrics themselves. For the deep-dive on the measurement concepts, start with [Four Independent Measurement Axes](7-four-independent-measurement-axes).

The pipeline rests on a deliberate separation: the repository ships **analysis code and frozen derived tables**, while the heavy processed inputs (per-gene expression arrays, protein embeddings, prediction archives, public atlas `.h5ad` files) live in an external compute workspace that is never redistributed or guessed. Every rerun therefore follows the same shape — declare inputs explicitly, write to scratch, compare against committed canonical tables, promote only after checking.

Sources: [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L69-L92), [results/README.md](results/README.md#L1-L16)

## Three Entry Tiers of Reproduction

The README's "Reproduce the paper" section (`#reproduce`) organizes reproduction by goal rather than by script list, defining exactly three levels of engagement. This lets an intermediate developer start where their actual need is — verifying an install, auditing a reported number, or regenerating a table from raw processed data — without committing to the full external-data setup.

| Goal | Entry point | Required inputs |
| :--- | :--- | :--- |
| **Try the software** | `examples/run_resolution_demo.py` | Repository only |
| **Inspect paper results** | `results/canonical/README.md` index | Committed derived tables |
| **Rerun analyses** | Generators under `scripts/analysis/` | Processed matrices and predictions (external) |

The demo tier is an interface check: it uses 160 derived profiles with 939 bundled features and explicitly does not reproduce the TP53 benchmark's biological numbers. The inspect tier reads frozen CSV/JSON artifacts that back the manuscript's figures. Only the rerun tier requires the external workspace.

Sources: [README.md](README.md#L271-L288), [README.md](README.md#L83-L84)

## Pipeline Architecture

The following diagram shows how data, guards, and generators connect. Prerequisites for reading it: `PERTRESOLVE_DATA` names the external compute workspace holding processed per-gene arrays and the shared scorer; `PERTRESOLVE_ATLAS_DIR` names the directory of public perturbation atlases; `harness.py` is the shared module defining pseudobulk targets, splits and scoring conventions used by every generator.

```mermaid
flowchart TD
    subgraph IN["External inputs - not redistributed"]
        BASE["PERTRESOLVE_DATA<br/>processed gene arrays + scorer + preds5"]
        ATLAS["PERTRESOLVE_ATLAS_DIR<br/>public h5ad atlases"]
    end
    subgraph G["pertresolve.paths guards"]
        RB["resolve_base - --base or env, no fallback"]
        RI["require_inputs"]
        RR["reject_repo_results"]
    end
    subgraph GEN["scripts/analysis generators"]
        H["harness.py<br/>shared splits and scoring"]
        G1["oracle_ceiling.py"]
        G2["score_definitive.py"]
        G3["split_half_topk.py"]
        G4["resolution_panel_v2.py"]
    end
    SCRATCH["Scratch dir via --out"]
    CANON["results/canonical<br/>frozen committed tables"]
    CMP{"Rerun matches<br/>committed values?"}
    P["Promote deliberately, one table at a time"]

    BASE --> RB --> H
    H --> G1
    H --> G2
    H --> G3
    ATLAS --> G4
    G1 --> RR
    G2 --> RR
    G3 --> RR
    G4 --> RR
    RR --> SCRATCH
    SCRATCH --> CMP
    CANON --> CMP
    CMP -->|yes| P
```

Two structural facts anchor this architecture. First, the path layer distinguishes two roots that must never be confused: `resolve_base` for the external workspace (CLI `--base`, then the `PERTRESOLVE_DATA` environment variable, with *deliberately no fallback*), and `repo_root()` inferred from the module's location and validated against repository markers (`pertresolve`, `results`, `setup.py`). Second, every generator's output path passes through `reject_repo_results`, which refuses any `--out` that resolves inside the repository's protected `results/` tree — the mechanism detailed in [Explicit Path & Output Guards](22-explicit-path-and-output-guards).

Sources: [pertresolve/paths.py](pertresolve/paths.py#L1-L22), [pertresolve/paths.py](pertresolve/paths.py#L29-L43), [scripts/analysis/README.md](scripts/analysis/README.md#L44-L57), [pertresolve/paths.py](pertresolve/paths.py#L135-L160)

## Step 1 — Prepare the Environment and Inputs

Install the package with the extras the analysis scripts need, then verify with the repository contract tests before touching external data:

```bash
python -m pip install -e ".[dev,bench]"
pytest
```

The two environment variables below are the pipeline's only connection to non-redistributed data. Neither is optional and neither has an inferred default; `paths.resolve_base` raises `SystemExit` naming the flag and the variable when both are absent.

| Variable | Supplied via | Holds | Why external |
| :--- | :--- | :--- | :--- |
| `PERTRESOLVE_DATA` | `--base` or env var | Per-gene expression arrays, shared scorer, `unified/preds5` prediction archive | Compute workspace from the manuscript's Data availability, not redistributed |
| `PERTRESOLVE_ATLAS_DIR` | `--atlas-dir` or env var | Public `.h5ad` atlases (Replogle, Norman, Adamson, sci-Plex, VCC) | Public but too large to redistribute |

Atlas-based analyses additionally need the `io` extra for AnnData support; benchmark assets themselves are downloaded from Hugging Face as described in [Hugging Face Benchmark Assets](20-hugging-face-benchmark-assets).

Sources: [README.md](README.md#L283-L296), [pertresolve/paths.py](pertresolve/paths.py#L35-L43), [pertresolve/paths.py](pertresolve/paths.py#L63-L102), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L87-L91)

## Step 2 — Run the Canonical Generators

The generators in `scripts/analysis/` are **paper-specific**, not alternate defaults for the generic `pertresolve.resolution` API: they preserve the paper's six model heads across three input representations, train-only standardization, same-gene candidate pools and the disjoint sampling protocol. The commands below are the README's paper-level entry points; all write to scratch directories.

| Command | Role | Key output |
| :--- | :--- | :--- |
| `scripts/analysis/oracle_ceiling.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-reference` | Split-half reproducibility reference | `oracle_ceiling.csv` |
| `scripts/analysis/score_definitive.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-scores` | Canonical multi-seed prediction evaluation | `definitive_summary.csv`, per-seed/per-variant scores |
| `scripts/analysis/split_half_topk.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-topk` | Split-half top-k recovery | `split_half_topk.csv` |
| `scripts/analysis/resolution_panel_v2.py --h5ad /path/to/resource.h5ad --name resource_name --perturbation-key perturbation --control non-targeting --out /tmp/pertresolve-panel` | Broader-panel analysis for one AnnData resource | panel JSON runs |
| `scripts/make_dataset_table.py --out /tmp/supplementary_data_1_datasets.xlsx` | Supplementary Data 1 workbook | `.xlsx` (needs no external data) |

The split-half reference generator (`oracle_ceiling.py`, historical output name `PDS_oracle`) is built for direct comparability with model scores: for each held-out variant its "prediction" is a second, disjoint measurement of the same variant — an independent split-half pseudobulk delta with an independent WT half. It locks `NSUB=300`, `NSEED=15`, `NBOOT=2000`, splits 1/2/3/5/6, tie-aware mid-rank `PDS_cos`, and a candidate set equal to each split's train+test variants — the same constants and conventions `score_definitive.py` uses, where each variant's PDS is averaged over 15 independent pseudobulk subsamples before pooling, and bootstrap intervals are computed over distinct `(gene, variant)` pairs (primary unit) as well as per split-gene cell (secondary unit).

> [!TIP]
> Because `oracle_ceiling.py` mirrors `score_definitive.py` exactly by design, any edit to one script's sampling or scoring conventions silently breaks comparability with the frozen `definitive_summary.csv`. When modifying one, re-verify the mirrored constants in the other before trusting a rerun comparison.

Sources: [README.md](README.md#L295-L320), [scripts/analysis/README.md](scripts/analysis/README.md#L1-L15), [scripts/analysis/oracle_ceiling.py](scripts/analysis/oracle_ceiling.py#L1-L17), [scripts/analysis/oracle_ceiling.py](scripts/analysis/oracle_ceiling.py#L42-L56), [scripts/analysis/score_definitive.py](scripts/analysis/score_definitive.py#L1-L29), [scripts/analysis/score_definitive.py](scripts/analysis/score_definitive.py#L72-L76)

## Step 3 — Respect the Scratch-First Output Workflow

The committed `results/` tree backs manuscript numbers, so reruns never write into it. `reject_repo_results` locates the repository from the *output* path itself (not from the module's location, so copied deployments still protect a checkout they are pointed at) and aborts with `SystemExit` if the destination resolves inside `<repo>/results`. The intended loop is: write to a scratch directory, compare against committed tables, then promote deliberately.

The invocation-level difference between a rejected and accepted run:

| | Rejected (before) | Accepted (after) |
| :--- | :--- | :--- |
| Output flag | `--out results/canonical` | `--out /tmp/pertresolve-scores` |
| Behavior | `SystemExit` before any computation | Tables written to scratch |
| Effect on repo | Would overwrite cited values — impossible by construction | Committed tree untouched; diff scratch vs committed manually |

The guard sequence every generator executes, in order, is worth internalizing because each failure mode names its own fix:

```mermaid
flowchart TD
    A["Run generator with --base / --out"] --> B{"--base given or<br/>PERTRESOLVE_DATA set?"}
    B -->|no| F1["SystemExit: Could not locate the compute workspace"]
    B -->|yes| C{"Directory exists?"}
    C -->|no| F2["SystemExit: workspace does not exist"]
    C -->|yes| D{"All required inputs present?"}
    D -->|no| F3["SystemExit: Missing required input s with full paths"]
    D -->|yes| E{"--out resolves inside repo results/?"}
    E -->|yes| F4["SystemExit: output path refused"]
    E -->|no| OK["Run proceeds, writes to scratch"]
```

Sources: [pertresolve/paths.py](pertresolve/paths.py#L121-L160), [pertresolve/paths.py](pertresolve/paths.py#L89-L118), [results/README.md](results/README.md#L8-L12), [scripts/analysis/README.md](scripts/analysis/README.md#L54-L57)

## Step 4 — Compare Against the Provenance Index

`results/canonical/README.md` is the reproduction index: a provenance map from each final manuscript item — main-text Figures 1–6, Supplementary Figures 1–3, Supplementary Tables 1–7 — through its artifact table, generator, required input, and reproduction command. Crucially, it assigns an explicit **status label** to every row and refuses to infer provenance from suggestive filenames:

| Status | Meaning |
| :--- | :--- |
| **confirmed** | Artifact and generator are explicitly tied by script contract or a committed provenance check |
| **static** | A final PDF asset exists, but its rendering source is not part of the public repository |
| **mapping unconfirmed** | No public generator-to-panel provenance established; intentionally not inferred |

This taxonomy produces honest reproduction boundaries rather than a uniform claim. For example, Fig. 2f and Supplementary Table 2 are **confirmed** via `released_model_table3_summary.py --check`, which validates against committed tables; Fig. 5's panel tables are confirmed aggregations via `build_resolution_panel_table.py`; but several panels (e.g. Fig. 6b's `prospective_auc.csv`, Fig. 6e's depth-match tables) are marked as tables without a public generator mapping. Rows are also retained for items no longer reported (such as scVIDR) for provenance.

> [!TIP]
> Frozen artifacts deliberately preserve historical column names — `detectable_fraction`, `identifiable_fraction`, `replicate_ceiling` map to the now-independent detection, identification and split-half axes, and a legacy `verdict` column must not be used to reconstruct a forced ladder. For new work, treat the current generators and the public resolution API as the semantic authority.

Sources: [results/canonical/README.md](results/canonical/README.md#L1-L18), [results/canonical/README.md](results/canonical/README.md#L20-L44), [results/canonical/README.md](results/canonical/README.md#L62-L108), [results/canonical/README.md](results/canonical/README.md#L128-L135)

## Troubleshooting

All pipeline failures fail loudly at startup with actionable messages, by design — the alternative ("silently reading from a path that only existed on the original machine") is what `paths.py` exists to prevent.

| Symptom (error prefix) | Cause | Fix |
| :--- | :--- | :--- |
| `Could not locate the compute workspace` | Neither `--base` nor `PERTRESOLVE_DATA` provided | `export PERTRESOLVE_DATA=/absolute/path/to/workspace` or pass `--base` |
| `... does not exist: <path>` | Env var or flag points at a non-directory | Verify the resolved path shown in the error |
| `Missing required input(s): ...` | `--base` points at a wrong workspace; full expected paths are listed | Point `--base` at the directory containing the listed files |
| Output path refused by `reject_repo_results` | `--out` resolves inside the repository's `results/` | Write to a scratch location (e.g. `/tmp/...`) |
| Script cannot import `harness` | `harness.py` must be on the path from the workspace or script directory | Use the generator scripts as-is; they wire paths themselves (`add_harness_to_path`) |

Sources: [pertresolve/paths.py](pertresolve/paths.py#L89-L118), [pertresolve/paths.py](pertresolve/paths.py#L135-L160), [scripts/analysis/oracle_ceiling.py](scripts/analysis/oracle_ceiling.py#L22-L30)

## Scope Limits of the Public Pipeline

The repository intentionally does not claim to regenerate everything in the final paper. Final journal figure-layout and LaTeX sources are excluded; only `assets/fig1.pdf` ships as the static overview used by the README. Where a numeric artifact is traceable but its plotting source is absent, the index records "panel rendering pending" rather than implying the plot itself can be regenerated. The public goal is narrower and precise: **reproduce the numerical analyses and expose their provenance**.

Sources: [README.md](README.md#L326-L327), [results/canonical/README.md](results/canonical/README.md#L109-L112), [results/canonical/README.md](results/canonical/README.md#L137-L140)

## Where to Go Next

Three sibling pages complete this engineering arc: [Explicit Path & Output Guards](22-explicit-path-and-output-guards) dissects the `resolve_base`/`reject_repo_results` mechanics summarized here; [Canonical Results & Provenance](24-canonical-results-and-provenance) expands the artifact-level reading of the frozen tables; and [Tests as Repository Contracts](25-tests-as-repository-contracts) explains how the `pytest` gate in Step 1 enforces the contracts the generators rely on. To acquire the externally hosted benchmark inputs before running the rerun tier, see [Hugging Face Benchmark Assets](20-hugging-face-benchmark-assets), and for a guided, repository-only first run, follow [Dataset Resolution Walkthrough](4-dataset-resolution-walkthrough).
