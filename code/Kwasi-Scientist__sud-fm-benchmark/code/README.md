# sud-fm-benchmark

**Critical Benchmarking of Single-Cell Foundation Models vs. Probabilistic & Pseudobulk Models on Cross-Substance Human Brain snRNA-seq**

[![CI](https://github.com/Kwasi-Scientist/sud-fm-benchmark/actions/workflows/ci.yml/badge.svg)](https://github.com/Kwasi-Scientist/sud-fm-benchmark/actions/workflows/ci.yml)

## Scientific Objective
On multi-donor human post-mortem dorsolateral prefrontal cortex (DLPFC, BA9/BA46) and PFC snRNA-seq across substance use disorders (AUD, OUD, CUD), this repository evaluates whether zero-shot single-cell foundation models — spanning a **2×2 matrix** of `Geneformer-V1-10M` (`i2048`), `Geneformer-V2-104M` (`i4096`), `scGPT_human` (33M pan-human), and `scGPT_brain` (13.2M brain) — outperform probabilistic (`scVI` + scArches), donor-pseudobulk (`PyDESeq2` + `decoupler` CollecTRI), and linear (`HVG + PCA`) baselines under strict **donor-level (`donor_id`)** cross-validation.

## Repository Structure
- `AGENTS.md`: Persistent agent guardrails and Gates 1–3 approval boundaries.
- `configs/`: Frozen Gate 2 study parameters (`study.yaml`), canonical cortical cell-class map (`celltype_harmonization.yaml`), and synthetic smoke config (`smoke_synthetic.yaml`).
- `docs/decisions/`: Architectural Decision Records (`ADR-001`, `ADR-002`, `ADR-003`).
- `docs/methods/parameter_justifications.md`: PubMed-indexed meta-analyses and 1–2 sentence parameter rationales embedded into Colab notebooks and reports.
- `manifests/`: Open-access dataset accessions/SHA256 tracking (`input_datasets.yaml`) and FAIR4RS provenance schema (`provenance_schema.json`).
- `src/sud_fm_bench/`: Modular Python 3.12 package and CLI (`sud-fm-bench`).
- `workflows/Snakefile`: End-to-end reproducible DAG.
- `notebooks/`: Thin Colab T4 (`sm_75`) orchestrators for Geneformer (`01_colab_t4_geneformer.ipynb`) and scGPT (`02_colab_t4_scgpt.ipynb`).
- `tests/`: Six-layer test suite (unit, Hypothesis property, synthetic integration, golden regression, scientific controls, and memory/GPU profiling).

## Quickstart (Local CPU & CI)
```bash
uv sync --frozen --dev
uv run ruff check .
uv run ruff format --check .
uv run pytest
```

## Governance & Data Privacy
Only open-access, de-identified human post-mortem snRNA-seq count matrices are ingested (GEO, NeMO Archive open HTTP, CELLxGENE). Controlled-access dbGaP genotypes and raw FASTQs with identifiable variants are strictly out of scope.
