

PertResolve ships its paper's numbers as committed data, and this page explains how those numbers stay auditable. The repository separates two things that most projects conflate: a **frozen numerical layer** (CSV/JSON tables that back manuscript figures and are never overwritten in place) and a **provenance index** (a figure-by-figure map from panel → table → generator → input → command, with an explicit trust status on every row). Around both sits enforcement machinery: an output-path guard that makes silent overwrites impossible, invariant-checked regeneration scripts, and SHA-256 records on promoted artifacts. This page covers that system end to end; the command sequences for rerunning analyses live in [Paper Reproduction Pipeline](23-paper-reproduction-pipeline), and the guard implementation details in [Explicit Path & Output Guards](22-explicit-path-and-output-guards).

Sources: [results/README.md](results/README.md#L1-L16), [results/canonical/README.md](results/canonical/README.md#L1-L7)

## Two layers: frozen numbers and a provenance index

The `results/` tree is organized by trust role, not by topic. `results/README.md` states that the `canonical/` tables are "the primary provenance layer for the figures and reported numbers," while the other subdirectories hold supporting analyses for the benchmark and the measurement-resolution panel. The canonical index itself (`results/canonical/README.md`) is explicit about its contract: the CSV/JSON files are committed, frozen numerical outputs, and the index "does not recompute, overwrite or hand-edit their numeric values." When manuscript numbering changed between versions (panels dropped, figures renumbered), file and script names kept their original numbers — e.g. `released_model_table3_summary.csv` still backs what is now Supplementary Table 2 — and rows for items no longer reported are retained for provenance rather than deleted.

Sources: [results/README.md](results/README.md#L3-L6), [results/canonical/README.md](results/canonical/README.md#L3-L18)

The subdirectory layout reflects this split:

| Directory | Documented role |
|---|---|
| `canonical/` | Primary figure and manuscript inputs; frozen tables + the provenance index |
| `benchmark_resolution/` | Per-resource resolution summaries (Adamson, Norman, Replogle, VCC, sciPlex, alleles) |
| `candidate_and_power/` | Candidate-pool and benchmark-size analyses |
| `pilot_validation/` | Pilot-to-evaluation validation |
| `resolution_panel_v2/` | Broader PertResolve-Bench panel runs |
| `hard_competitor_crossfit_v1/` | Promoted cross-fit run with code hashes (see below) |
| `resolution_calibration_v1/`, `fig6_derived/`, `reviewer_controls/`, `replicate_reference/` | Calibration arms, Fig. 6 derived tables, reviewer-driven controls, per-resource replicate references |

Sources: [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L23-L28), [results/canonical/README.md](results/canonical/README.md#L70-L96)

The provenance chain works like this: generators under `scripts/analysis/` read an external compute workspace (never redistributed, resolved via `--base` or `PERTRESOLVE_DATA`), write to a scratch directory, and only after comparison are outputs promoted into the frozen canonical tree. The index then binds each manuscript panel to its artifact and records the trust status. Note the guard in the middle of the chain — generators *reject* output paths inside the committed `results/` tree, which is what makes "promotion" a deliberate act rather than a side effect of rerunning a script.

```mermaid
flowchart LR
    subgraph ext["External compute workspace (not redistributed)"]
        A["Processed per-gene arrays<br/>--base / PERTRESOLVE_DATA"]
    end
    subgraph repo["Public checkout"]
        G["Generator scripts<br/>scripts/analysis/*.py"]
        S["Scratch output<br/>/tmp/pertresolve-*"]
        C["Frozen canonical tables<br/>results/canonical/"]
        I["Provenance index<br/>results/canonical/README.md"]
        M["Manuscript PDFs<br/>manuscript/"]
    end
    A --> G
    G -->|"reject_repo_results<br/>refuses paths inside results/"| S
    S -->|"compare, then promote<br/>deliberately"| C
    C --> I --> M
```

Sources: [results/canonical/README.md](results/canonical/README.md#L46-L60), [scripts/analysis/README.md](scripts/analysis/README.md#L44-L57), [pertresolve/paths.py](pertresolve/paths.py#L135-L169)

## The status taxonomy: confirmed, static, mapping unconfirmed

Every row of the index's central table — *Figure/panel → Table or artifact → Generator → Required input → Reproduction command → Status* — carries one of three status labels, and the labels are epistemically strict:

| Status | Meaning | Example row |
|---|---|---|
| **confirmed** | Artifact and generator are explicitly tied by the script contract or a committed provenance check | Fig. 2f → `released_model_table3_summary.csv`, verified via `--check`; Supplementary Data 1 workbook via `make_dataset_table.py` |
| **static** | A final PDF asset exists, but its rendering source is not part of the public repository | Fig. 1a–g → `assets/fig1.pdf`, "No public rendering command" |
| **mapping unconfirmed** | No public generator-to-panel provenance has been confirmed; the mapping is "intentionally not inferred from a suggestive filename" | Fig. 4c–d → `canonical_numbers.json`, `unrankable_canonical.json` |

Sources: [results/canonical/README.md](results/canonical/README.md#L37-L44), [results/canonical/README.md](results/canonical/README.md#L66-L107)

The third status is the one worth internalizing: a filename like `canonical_numbers.json` sitting next to a Fig. 4 panel is *not* treated as proof of provenance. Where the mapping cannot be established from the public checkout, the index says so rather than guessing — and rows where the numeric artifact is traceable but the plotting source is not are marked "Panel rendering pending," meaning the public checkout "intentionally does not claim that the plot itself can be regenerated until that source bundle is released." The same discipline applies to reading legacy artifacts: some frozen files keep historical column names (`detectable_fraction`, `identifiable_fraction`, `replicate_ceiling`) that map onto the independently reported detection, identification and split-half axes, and a historical `verdict` column "is not the public resolution API and must not be used to reconstruct a forced ladder." A split-half value above 0.65 alone does not establish benchmarkability — that interpretation boundary is developed in [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference) and [Saturation, Ties & Interpretation Pitfalls](13-saturation-ties-and-interpretation-pitfalls).

Sources: [results/canonical/README.md](results/canonical/README.md#L20-L36), [results/canonical/README.md](results/canonical/README.md#L109-L112)

> [!TIP]
> The single most dangerous legacy name is `oracle_ceiling.csv`: it is a *historical filename for the split-half empirical reproducibility reference*, not a perfect-score target, and the index explicitly forbids interpreting it as a universal upper limit. If you are wiring anything downstream to that file, read the primary-artifact notes in `results/canonical/README.md` first.

## Self-describing canonical numbers

The frozen JSON artifacts carry their own epistemology inline. `canonical_numbers.json` opens with a `definition` string — "native max-depth (deepest available split-half) + all perturbations + direct split-half energy distance, PCA-50 space" — before any number, so a reader can never quote a value without also inheriting the estimator that produced it. `unrankable_canonical.json` follows the same pattern and additionally reports, per dataset, the unrankable fraction with bootstrap intervals and sample size under the native-depth setting, plus a depth-matched `matched_n50` block. Both files back Fig. 4c–d, whose panel mapping the index honestly marks as unconfirmed — the *numbers* are frozen and defined, while the *panel binding* is left unclaimed.

| Field | Content |
|---|---|
| `definition` | Exact estimator definition embedded beside the values |
| `dself_dnull_mean_native` / `effect_size_median` | Per-dataset self/null distance and effect-size summaries |
| `unrankable_native_pct` / `canonical_native` | Unrankable percentages; the latter with `ci_lo`, `ci_hi`, `n` |
| `unrankable_matched50_pct` / `matched_n50` | Depth-matched-50 variants (intervals only in the native block) |

Sources: [results/canonical/canonical_numbers.json](results/canonical/canonical_numbers.json#L1-L29), [results/canonical/unrankable_canonical.json](results/canonical/unrankable_canonical.json#L1-L77), [results/canonical/README.md](results/canonical/README.md#L84)

## Regeneration with enforced invariants

The most instructive provenance artifact is `scripts/analysis/regenerate_canonical_pds.py`. Its docstring opens with "**Not applied.** The committed tables are unchanged; this exists so the regeneration can be run and audited, and so the invariants below travel with the repository." The script documents what an audit of the committed tables did and did not find: `definitive_summary.csv` and `per_seed_variant_pds.csv.gz` **are** mutually consistent — the summary's two aggregations (`PDS` over distinct (gene, variant) pairs, the manuscript's estimator, and `PDS_cell` over (gene, split) cell means) each reproduce from the per-variant table to within rounding. What does *not* reproduce is the per-variant table row by row: a fresh run of the committed generator on byte-identical inputs agrees on cell means to 0.0075 and on the summary to 0.0046 while differing on 1,009 of 12,814 individual rows — and "the provenance of the committed draw was not recovered."

Sources: [scripts/analysis/regenerate_canonical_pds.py](scripts/analysis/regenerate_canonical_pds.py#L2-L18)

Rather than silently replacing the tables, the script converts its trust claims into runtime assertions — "what is enforced, not assumed":

| Invariant | Mechanism | Threshold | On failure |
|---|---|---|---|
| Summary aggregates its own table | Summary re-derived independently from the per-variant table and compared | max \|diff\| ≤ 5e-5 | `SystemExit` |
| One canonical scorer | Vectorised scorer asserted equal to packaged `pertresolve.evaluation.pds.pds_score` | ≤ 1e-9 | `SystemExit` |
| Tables agree with their distances | 60 sampled stored rows re-scored from a freshly built distance matrix | ≤ 1e-9 | `SystemExit` |
| Nothing overwritten silently | Superseded files copied to an archive directory with SHA-256 digests and a `MANIFEST.csv` | — | archive precedes any write |

Sources: [scripts/analysis/regenerate_canonical_pds.py](scripts/analysis/regenerate_canonical_pds.py#L20-L31), [scripts/analysis/regenerate_canonical_pds.py](scripts/analysis/regenerate_canonical_pds.py#L203-L277)

The scorer check is particularly notable because it turns a convention into a verified claim: `pds_from_row` (tie-aware mid-rank PDS, with non-finite distances taking the chance value 0.5 and the count reported) is asserted equal to the packaged `pds_score` on real rows, at tolerance 1e-9. The whole pipeline, including its abort points, looks like this:

```mermaid
flowchart TD
    A["Load prediction .npz + gene cells<br/>from --base workspace"] --> B["Archive committed tables:<br/>copy + SHA-256 + MANIFEST.csv"]
    B --> C["Check: vectorised scorer ==<br/>pertresolve.evaluation.pds"]
    C -->|"diff > 1e-9"| X1["SystemExit"]
    C --> D["Score every (method, gene,<br/>split, variant, seed) row"]
    D --> E["Aggregate per-variant → summary<br/>(PDS + PDS_cell, both kept)"]
    E --> F["Check: summary ==<br/>aggregate(per-variant table)"]
    F -->|"diff > 5e-5"| X2["SystemExit"]
    D --> G["Check: 60 sampled rows re-scored<br/>from fresh distance matrix"]
    G -->|"diff > 1e-9"| X3["SystemExit"]
    F --> H["Write to --out<br/>(refused if inside results/)"]
    G --> H
    H --> I["repair_diff_summary.csv:<br/>per-method old→new deltas,<br/>verdict flips"]
```

Sources: [scripts/analysis/regenerate_canonical_pds.py](scripts/analysis/regenerate_canonical_pds.py#L296-L349), [scripts/analysis/regenerate_canonical_pds.py](scripts/analysis/regenerate_canonical_pds.py#L87-L107)

> [!TIP]
> When consuming the canonical PDS artifacts, trust granularity matters: the *summary layer* is machine-verified against the per-variant table and the packaged scorer, while the *row-level draws* of the committed per-variant table do not reproduce byte-for-byte and their provenance is documented as unrecovered. Build aggregations on `definitive_summary.csv` / `per_seed_variant_pds.csv.gz` consistency (which is checked), and treat individual row values as frozen historical output, not as recomputable ground truth.

## Provenance on promoted artifacts: hard_competitor_crossfit_v1

Some canonical artifacts were produced outside the public checkout and promoted in, and `results/hard_competitor_crossfit_v1/` shows how that is done without overclaiming. Its README states the outputs were "promoted from the compute workspace … Nothing here is recomputed locally," and that they back Supplementary Table 5 and the cross-fitted values in the manuscript. The provenance evidence is concrete: `code_sha256.txt` records SHA-256 digests of the pre-registration, the generator, the reused modules (`harness.py`, `candidate_matched_pds.py`), the path module and the test at launch time; and `summary.json` is the "result of record" whose own digest is quoted in the README (with the pre-replacement and post-redaction values given separately, since one code-hash key carried a server data root that was replaced by `<external-data-root>` — "that is the only difference from the result of record").

Sources: [results/hard_competitor_crossfit_v1/README.md](results/hard_competitor_crossfit_v1/README.md#L1-L24), [results/hard_competitor_crossfit_v1/code_sha256.txt](results/hard_competitor_crossfit_v1/code_sha256.txt#L1-L7)

Two details in this directory reward close reading. First, the hashes refer to the *development repository before the package was renamed* from `alleleperturb` to `pertresolve` — `code_sha256.txt` line 5 literally lists `alleleperturb/paths.py` — and the README says so plainly rather than letting readers assume the hashes match this checkout's scripts. Second, the run's validity is itself embedded in the result: `summary.json` carries a `gate` block (3,508 rows compared, zero unmatched, `max_abs_diff` ≈ 5e-7, halves bit-identical, blocks disjoint, full-pool difference zero, `passed: true`) asserting that the cross-fit run's `rule = released` rows reproduce the committed nearest-competitor rows of `results/candidate_and_power/candidate_matched_pds.csv.gz` "to file precision (the gate)," plus a prespecified `verdict` of `MATERIAL` and per-gene/K primary cells with paired differences and 95% variant bootstrap intervals.

Sources: [results/hard_competitor_crossfit_v1/README.md](results/hard_competitor_crossfit_v1/README.md#L11-L28), [results/hard_competitor_crossfit_v1/code_sha256.txt](results/hard_competitor_crossfit_v1/code_sha256.txt#L1-L7), [results/hard_competitor_crossfit_v1/summary.json](results/hard_competitor_crossfit_v1/summary.json#L16-L26)

## Keeping the frozen layer frozen: guards, harness, contracts

The freeze is enforced at three depths. At the guard level, `reject_repo_results` exists because "the tables under `results/` back manuscript numbers and are promoted there deliberately, one at a time, after being checked. A re-run that wrote straight back into that tree could silently replace a cited value with the output of a changed script" — its error message tells the caller to "write to a scratch directory, compare against the committed table, then promote the file deliberately." At the scorer level, `add_harness_to_path` prefers the *committed* `scripts/analysis/harness.py` over any copy left in a compute workspace, so that "a run cannot silently score against a stale local variant of the scorer" — the committed harness is the canonical definition of the pseudobulk target, the tie-aware PDS and the held-out design. At the test level, `tests/test_repo_contracts.py` converts the repository's prose guarantees into checks: a static AST sweep asserts that every `--out`-taking script under `scripts/` and `results/` routes through the guard (a check introduced after 26 of 38 such scripts were found unguarded), a behavioural test runs a real script end-to-end and confirms it refuses a `results/` path, and a contract keeps `manuscript/` limited to exactly the three public deliverables.

Sources: [pertresolve/paths.py](pertresolve/paths.py#L135-L169), [pertresolve/paths.py](pertresolve/paths.py#L172-L199), [tests/test_repo_contracts.py](tests/test_repo_contracts.py#L1-L20), [tests/test_repo_contracts.py](tests/test_repo_contracts.py#L59-L117)

The workflow that emerges is a deliberate two-phase protocol, uniform across all 38+ generators: run against explicit external inputs, write to scratch, compare against the committed table, then promote by hand. This is why every reproduction command in the index writes to `/tmp/pertresolve-*` and why `scripts/analysis/README.md` ends its "Running analyses" section with "Compare scratch outputs with the committed tables before promoting anything into the public results tree."

Sources: [scripts/analysis/README.md](scripts/analysis/README.md#L44-L58), [results/canonical/README.md](results/canonical/README.md#L46-L53)

## What the provenance layer deliberately does not claim

The system's credibility rests as much on its refusals as on its confirmations. The index records only "the public numerical artifacts and confirmed generator mappings" behind the manuscript's six main figures and three supplementary figures; final journal figure-layout sources are not included, static assets are labeled as such, suggestive filenames are not treated as provenance, and the public repository's stated purpose is to "reproduce the numerical analyses and expose their provenance" — nothing more. Gaps are documented, not papered over: the row-level drift in the PDS tables is stated with exact magnitudes, the cross-fit hashes are declared pre-rename, and the referenced `docs/` pre-registration files are flagged as belonging to the pre-release repository rather than shipped. For intermediate developers, the transferable pattern is this architecture — freeze values, index them with explicit trust statuses, enforce invariants at regeneration time, and hash what was produced outside the checkout — which complements the broader guarantees covered in [Tests as Repository Contracts](25-tests-as-repository-contracts).

Sources: [results/canonical/README.md](results/canonical/README.md#L55-L60), [results/canonical/README.md](results/canonical/README.md#L137-L140), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L82-L91)

## Where to go next

- [Paper Reproduction Pipeline](23-paper-reproduction-pipeline) — the end-to-end command sequences that produce these artifacts.
- [Explicit Path & Output Guards](22-explicit-path-and-output-guards) — implementation details of `resolve_base`, `require_inputs` and `reject_repo_results`.
- [Tests as Repository Contracts](25-tests-as-repository-contracts) — the full contract-test suite beyond the provenance-related checks covered here.
- [Perturbation Discrimination Score](14-perturbation-discrimination-score) — the metric semantics behind `definitive_summary.csv` and the tie-aware scorer referenced by the regeneration invariants.
- [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference) — correct interpretation of `oracle_ceiling.csv` and the split-half axis.