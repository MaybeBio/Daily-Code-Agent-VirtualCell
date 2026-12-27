# Changelog & AI Contribution / Human Verification Log

All notable changes to `sud-fm-benchmark` are documented here alongside human approval gate sign-offs.

## [Unreleased]

### Gate Sign-Offs
- **Gate 1 (Scientific Design):** Closed 2026-12-23 by Kwasi Osae-Kwapong. Locked Option 2 DLPFC/PFC cohorts (`GSE247416`, `GSE141552`, NeMO `U01DA053630_rana` HIV-negative OUD, `U01DA053631_kellis` BA9-FC with ADR-001 contingency, PsychAD HBCC controls) and 2×2 FM matrix (`Geneformer-V1-10M`, `Geneformer-V2-104M`, `scGPT_human`, `scGPT_brain`).
- **Gate 2 (Implementation Spec):** Signed off 2026-12-26 by Kwasi Osae-Kwapong with three PubMed-backed refinements (`min_genes=300`/`min_counts=500` + per-donor `3 MAD` audit; `M=5` quantile ECE + Brier/NLL/slope primary; exact Phipson & Smyth `(b+1)/(B+1)` permutation p-values with `B=200` CI / `B=1000` real-cohort runs) and PubMed citations archived in `docs/methods/parameter_justifications.md`.

### Ticket T1 (`feat/t1-repo-scaffold`)
- Initialized Python 3.12 `uv` project, strict Pydantic v2 config schemas, `configs/`, `manifests/`, `docs/decisions/ADR-001`–`003`, `docs/methods/parameter_justifications.md`, `workflows/Snakefile`, package skeleton, and GitHub Actions CI.

### Ticket T2 (`feat/t2-red-test-suite`)
- Added 13 typed pipeline module stubs (`provenance`, `gene_mapping`, `data_ingest`, `qc_harmonize`, `splits`, `baselines/*`, `foundation/*`, `evaluation/*`) raising `NotImplementedError`.
- Built deterministic 12-donor × 2-substance × 3-cell-class synthetic DLPFC fixtures (`tests/conftest.py`) including duplicate-HGNC collision, HIV-positive exclusion, null donor-random-effect, and positive glial `NFKB1`/`STAT3` fixtures.
- Authored all 6 Stage 04 ("Red") specification-derived test layers (`5 passed`, `16 xfailed` on `NotImplementedError`, `1 deselected` slow).

