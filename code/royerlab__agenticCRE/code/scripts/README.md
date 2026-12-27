# scripts/ — Active Scripts

Active script subdirectories, grouped by sub-agent role from the role-based agent refactor (PR-C). Dormant work is in [`_archive/scripts-2026-05/`](https://github.com/royerlab/agenticCRE/blob/HEAD/_archive/scripts-2026-05/README.md).

**Categorization principle:** scripts are bucketed by what they *encode* (intent), not what they *call* (mechanism). A script that pins down "MHB @ 16hpf, 3 wet-lab picks" is biologist work even though it internally calls Decima. A script that's a generic "give me any tissue and I'll run ISM" is ai-ml-scientist work.

## biologist (encodes a specific experimental design decision)

Scripts where the script itself is the artifact of a biologist's decision about *what experiment to design* — target cell type, insertion site, seed strategy choice — even when they call ML tools internally.

| Dir | Purpose |
|---|---|
| [`pareto_master_mhb/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/pareto_master_mhb) | Master Pareto + TF-motif analysis for MHB @ 16hpf (PR #110); 3 wet-lab picks. |
| [`peaks_parts_list/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/peaks_parts_list) | Peaks-parts-list pipeline + 7-tissue Decima validation (PR #102); motif-centered ATAC seed strategy. |
| [`m6_canonical/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/m6_canonical) | Canonical M6 smoke-test bundle (job 32573335; PR #133) — the reference end-to-end demo run. |

## ai-ml-scientist (generic ML tool execution)

Parameterized pipelines for prediction and sequence optimization. The biologist sets parameters; these scripts run the model at scale.

| Dir | Purpose |
|---|---|
| [`design/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/design) | General sequence-design entry points (multi-tissue, MHB, hematopoietic, etc.) and SLURM submission templates under `design/slurm/`. |
| [`run-ISM/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/run-ISM) | ISM optimization runs — Zebrahub + DanioCell. Bulk of active SLURM scripts for the paper pipeline. |

## comp-biologist (motif analysis + sequence interpretation)

Scripts that handle motif scanning, TF cross-referencing, and biological interpretation of designed sequences.

| Dir | Purpose |
|---|---|
| [`motif_scan/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/motif_scan) | Reusable motif scanner with named DB resolution (JASPAR/CisBP/HOCOMOCO) and TF cross-reference. |
| [`genome-wide/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/genome-wide) | Genome-wide motif/expression analysis utilities. |
| [`analysis/`](https://github.com/royerlab/agenticCRE/blob/HEAD/_archive/scripts-2026-06/analysis) | Archived. Cross-experiment analysis (cluster comparison, aggregation methods, simple-vs-weighted, muscle-promoter profile). |

## Infrastructure (cross-cutting tooling)

Not role-specific — shared helpers, evaluation framework, and execution glue.

| Dir | Purpose |
|---|---|
| [`e2e-tests/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/e2e-tests) | End-to-end smoke tests (e.g., `mammalian_resolution_eval.py`). |
| [`evaluation/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/evaluation) | Evaluation framework — batch design evaluation, eval metrics, MPRA bench. Includes `evaluation/slurm/`. |
| [`inspection/`](https://github.com/royerlab/agenticCRE/blob/HEAD/_archive/scripts-2026-06/inspection) | Archived. Debug/diagnose scripts for the agent + MCP servers. |
| [`slurm/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/slurm) | Shared SLURM wrappers and submission helpers (post-`module load data.science` retirement). |
| [`biologist_eval/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/biologist_eval) | Retrieval and assessment panel for the Biologist agent on Zebrahub RNA data. |
| [`biologist_peaks_distal/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/biologist_peaks_distal) | Validation script for distal-peak candidates (MHB, pax2a). |
| [`census_seeds/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/census_seeds) | Census differential-expression seed pipeline for promoter seeds. |
| [`constructs/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/constructs) | Checks for the reporter construct maps. |
| [`cre-designbench/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/cre-designbench) | Headless batch runner, scoring and cost reports for the CRE-DesignBench task set. |
| [`eval/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/eval) | Scoring for the mammalian cell-type resolution evaluation. |
| [`envs/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/envs) | Conda environment setup scripts. |
| [`harness-comparison/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/harness-comparison) | Harness comparison study: staging, audit and report scripts. |
| [`maintenance/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/maintenance) | Repository audit and citation-check helpers. |
| [`no-harness-benchmark/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/no-harness-benchmark) | Runner and scoring for the harness on/off baseline matrix. |
| [`reproducibility/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/reproducibility) | Scripts for the bounded-evidence replay studies. |
| [`tool-access-evaluation/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/tool-access-evaluation) | Historical audit and access-layer comparison of tool access. |
| [`validation/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/validation) | Cassette replay and LLM provider checks. |
| [`wetlab_validation/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/wetlab_validation) | Numbered pipeline for wet-lab imaging data (curate, convert, QC, quantify). |
| [`utils/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/utils) | Shared helpers used across pipelines. |
| [`verify/`](https://github.com/royerlab/agenticCRE/blob/HEAD/_archive/scripts-2026-06/verify) | Archived. Verification scripts (e.g., for the M3 synthesis server, PR #107). |
| [`visualization/`](https://github.com/royerlab/agenticCRE/blob/HEAD/scripts/visualization) | Plotting helpers (lightsheet objective comparisons, etc.). |
