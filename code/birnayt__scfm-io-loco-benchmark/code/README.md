# Single-Cell Foundation Models vs Single-Gene CXCL13 (`scfm-io-loco-benchmark`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25661831.svg)](https://doi.org/10.5281/zenodo.25661831)

**Strict inductive Leave-One-Cohort-Out (LOCO) benchmark of four open-weight single-cell foundation models (`51M` to `368M` parameters) across `1.25M` harmonized clinical immunotherapy single cells, paired with a four-regime evaluation leakage ablation.**

- **Author:** Lucas Farias Rodrigues (`birnayt`), ORCID [0009-0006-5816-4771](https://orcid.org/0009-0006-5816-4771)
- **Zenodo Archive (Permanent DOI):** [10.5281/zenodo.25661831](https://doi.org/10.5281/zenodo.25661831)
- **Version:** `v1.0.0`
- **Manuscript:** [MANUSCRIPT.md](https://github.com/birnayt/scfm-io-loco-benchmark/blob/HEAD/MANUSCRIPT.md) | [MANUSCRIPT.pdf](https://github.com/birnayt/scfm-io-loco-benchmark/blob/HEAD/MANUSCRIPT.pdf)
- **Builds on:** [`birnayt/io-sc-loco-benchmark`](https://github.com/birnayt/io-sc-loco-benchmark) (Zenodo DOI: [10.5281/zenodo.25548308](https://doi.org/10.5281/zenodo.25548308))

## Key Measured Findings

1. **Single-gene `CXCL13` beats every frozen single-cell foundation model under strict donor-level LOCO (`DL9 AllCells`, `w = n`, `k = 9`, `177` donors; `*k = 8, n = 145` for `TranscriptFormer`):**
   - **`CXCL13` (1 gene, `0` GPU-h):** **`0.7058`** (`95% CI 0.6231` to `0.7886`; DerSimonian-Laird `0.7301`; `0.7131` on the exact `k = 8` `TranscriptFormer` subset).
   - **Classical inductive pseudobulk `HVG+PCA` (`0` GPU-h):** `0.6281` (`delta = -0.0777`, `p = 0.0929`).
   - **`scGPT (whole-human)` (`51.3M`, `0.50` GPU-h):** `LP_Mean_L2 = 0.5841` (`delta = -0.1218`, `p = 0.0169`), `Gated ABMIL = 0.6133`, `Anchor (+CXCL13) = 0.6966` (`p = 0.378`).
   - **`scGPT (pan-cancer)` (`51.3M`, `0.49` GPU-h):** `LP_Mean_L2 = 0.5576` (`delta = -0.1483`, `p = 0.0027`), `Gated ABMIL = 0.6175`, `Anchor (+CXCL13) = 0.6988` (`p = 0.675`).
   - **`Geneformer V2-104M-CLcancer` (`104.0M`, `1.64` GPU-h):** `LP_Mean_L2 = 0.5730` (`delta = -0.1329`, `p = 0.0048`), `Anchor (+CXCL13) = 0.6992` (`p = 0.585`).
   - **`TranscriptFormer (tf_sapiens)`* (`368.0M`, `4.27` GPU-h, `796,543` cells):** `LP_Mean_L2 = 0.5733` (`delta = -0.1398` vs matched `0.7131`, `p = 0.0056`), `Anchor (+CXCL13) = 0.7075` (`p = 0.349`).
   - Across all **`348` non-`CXCL13` evaluations** (6 cohort pools, 4 compartments, 6 models, up to 7 probes), **zero (`0/348`)** outperformed `CXCL13` with statistical significance.

2. **Four-regime evaluation leakage ablation on identical embeddings proves why prior studies report `0.90+` AUROCs:**
   - **Cell-random 80/20 splitting (`Regime A1`, donor-aggregated leaked score):** inflates `scGPT (whole-human)` from `0.5841` to **`0.9605` (`+0.3764`)**, `scGPT (pan-cancer)` from `0.5576` to **`0.9587` (`+0.4011`)**, and `Classical Cell PCA` from `0.5336` to **`0.9720` (`+0.4384`)**.
   - **Pooled mixed-cohort 5-fold donor CV (`Regime C`, global AUROC):** adds `+0.0497` to `+0.0745` (`Geneformer V2`: `0.6475`) via cross-cohort base-rate/batch shortcuts, while within-cohort AUROC of the same predictions collapses to `0.504` to `0.559`.
   - **Intra-cohort 5-fold donor CV (`Regime B`):** achieves `0.960` to `1.000` across all four scFMs in biopsy-site-confounded `GSE169246_IO`, despite collapsing under cross-cohort LOCO.

3. **Explicit scope and audit rigor:**
   - `CXCL13` was verified present inside the active vocabulary of every model, and BF16 vs FP32 embedding cosine similarity exceeded `0.99999` across `scGPT` and `Geneformer V2`.
   - Scope is explicitly bounded to frozen-embedding zero-shot, linear-probe, `Gated ABMIL`, and anchor-stacking regimes; full end-to-end weight fine-tuning was not performed.

## Repository Structure

```
data/
  study5_loco_leaderboard.csv       Full 372-row leaderboard across 6 pools, 4 compartments, and all probes
  study5_loco_full.json             Full per-cohort donor AUROC and bootstrap delta records
  study5_leakage_ablation.csv       Four-regime leakage ablation summary (Regimes A1, A2, C, B, D)
  study5_leakage_ablation.json      Per-cohort breakdown of Regimes B, C, and D
  study5_efficiency.csv             Parameter counts, vocab coverage, throughput, GPU hours, BF16 fidelity
  study5_matched_controls.csv       Zero-shot transfer to matched chemotherapy and sequential controls
  cohorts_manifest.json             Public GEO URLs and cohort metadata manifest
figures/
  fig1_loco_leaderboard.{png,pdf}
  fig2_leakage_ablation.{png,pdf}
  fig3_compartment_and_controls.{png,pdf}
  fig4_efficiency_and_heatmap.{png,pdf}
scripts/
  make_figures.py                   Regenerates Figures 1 to 4 (300 DPI PNG + PDF)
  build_pdf.py                      Builds MANUSCRIPT.pdf via pandoc + weasyprint
  verify_numbers.py                 Programmatically verifies all metrics, figures, and typography
src/
  harmonize_common.py               Shared harmonization and lineage marker utilities
  harmonize_all.py                  End-to-end GEO cohort download and harmonization pipeline
  extract_classical_pca.py          Classical cell-level HVG+PCA baseline extractor
  extract_scfm.py                   BF16+SDPA full-cell scFM embedding extraction pipeline
  eval_study5.py                    Inductive LOCO probes, anchor-stacking, bootstrap, and leakage engine
  run_gpu_abmil_and_regA.py         GPU Gated ABMIL and Regime A cell-level ablation runner
  export_rds.R                      R helper for Seurat/RDS count matrix extraction
MANUSCRIPT.md / MANUSCRIPT.pdf      Full technical manuscript (v1.0.0)
```

## Quick Verification

```bash
python3 scripts/make_figures.py
python3 scripts/verify_numbers.py
```

## License

Code is licensed under the **MIT License**; manuscript, figures, and derived evaluation tables are licensed under **CC BY 4.0**. Underlying public GEO datasets and pretrained scFM weights remain under their respective upstream terms.
