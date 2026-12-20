# F001 — African-cohort PBMC baselines diverge substantially from platform-matched Western top-1,000 `Source:` cell sentences and show strong myeloid NF-κB/IFN activation

- **Status:** active
- **Type:** preregistered (Work Package 1 / baseline audit)
- **Script:** `scripts/01_baseline_audit.py` (with `scripts/build_burkina_h5ad.py` and `scripts/download_cohorts.py`)
- **Model revision:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76` (baseline audit only; Stage 1 not run)
- **Data:** Burkina Faso Malaria PBMCs (`GSE273781` + `GSE273785` + Zenodo `10.5281/zenodo.14719257`, 126 donors, 63,422 mapped cells, 10x Chromium 3') vs. OneK1K European PBMCs (CZ CELLxGENE `dde06e0f-ab3b-46be-96a2-a8082383c4a1`, 981 donors, 1,196,362 mapped cells, 10x Chromium 3'); 20,701 shared genes; MSigDB Hallmark `h.all.v2024.1.Hs.symbols.gmt`
- **Date:** 2026-12-10

## Claim

Across all eight platform-matched (10x Chromium 3') PBMC lineages passing the preregistered donor threshold (≥ 20 donors/condition; 0 cell types dropped), Burkina Faso donor top-1,000 `Source:` cell sentences diverge substantially from the OneK1K Western consensus—most sharply in myeloid and innate lineages (`CD14_Mono` donor Jaccard = 0.535, 95% CI 0.528 to 0.543; `DC` = 0.451, 95% CI 0.430 to 0.471; `gdT` = 0.520, 95% CI 0.504 to 0.536)—accompanied by large, lineage-specific elevation of `HALLMARK_TNFA_SIGNALING_VIA_NFKB` (+0.543 in `CD14_Mono`) and `HALLMARK_INTERFERON_GAMMA_RESPONSE` (+0.223) alongside suppression of `HALLMARK_OXIDATIVE_PHOSPHORYLATION` (−0.090).

## Number

### 1. Top-1,000 `Source:` Cell-Sentence Overlap (Burkina Faso vs. OneK1K, 20,701 Shared Genes)

| Cell type | Consensus Jaccard | Shared / 1,000 | Donor Jaccard (mean) | Donor Jaccard 95% CI | Consensus Kendall's τ | Donor τ (mean) | n African | n Western |
|-----------|-------------------|----------------|----------------------|----------------------|-----------------------|----------------|-----------|-----------|
| `DC`        | 0.617 | 763 | 0.451 | 0.430 to 0.471 | 0.578 | 0.526 | 82  | 919 |
| `gdT`       | 0.696 | 821 | 0.520 | 0.504 to 0.536 | 0.679 | 0.585 | 120 | 975 |
| `CD14_Mono` | 0.594 | 745 | 0.535 | 0.528 to 0.543 | 0.558 | 0.533 | 125 | 959 |
| `CD16_Mono` | 0.671 | 803 | 0.599 | 0.586 to 0.612 | 0.647 | 0.599 | 124 | 930 |
| `NK`        | 0.712 | 832 | 0.608 | 0.599 to 0.617 | 0.676 | 0.615 | 125 | 981 |
| `B`         | 0.667 | 800 | 0.631 | 0.626 to 0.636 | 0.653 | 0.634 | 126 | 981 |
| `CD8_T`     | 0.726 | 841 | 0.669 | 0.664 to 0.674 | 0.687 | 0.647 | 126 | 981 |
| `CD4_T`     | 0.735 | 847 | 0.694 | 0.690 to 0.698 | 0.686 | 0.663 | 126 | 981 |

All 8 canonical PBMC lineages cleared `config.MIN_DONORS_PER_CONDITION = 20`; **0 cell types were dropped**.

### 2. Preregistered MSigDB Hallmark Pathway Skew (African − Western Mean `log1p-CP10K` Activity)

| Cell type | `TNFA_SIGNALING_VIA_NFKB` | `INTERFERON_GAMMA_RESPONSE` | `INTERFERON_ALPHA_RESPONSE` | `OXIDATIVE_PHOSPHORYLATION` |
|-----------|---------------------------|-----------------------------|-----------------------------|-----------------------------|
| `CD14_Mono` | **+0.543** (+0.512 to +0.572) | **+0.223** (+0.209 to +0.237) | **+0.121** (+0.103 to +0.139) | **−0.090** (−0.099 to −0.081) |
| `CD16_Mono` | **+0.413** (+0.382 to +0.443) | **+0.157** (+0.145 to +0.169) | **+0.053** (+0.037 to +0.070) | **−0.029** (−0.038 to −0.021) |
| `B`         | **+0.178** (+0.171 to +0.185) | **+0.130** (+0.124 to +0.136) | **+0.074** (+0.066 to +0.083) | +0.047 (+0.043 to +0.052) |
| `DC`        | **+0.164** (+0.132 to +0.197) | **+0.080** (+0.063 to +0.097) | **+0.032** (+0.013 to +0.050) | **−0.070** (−0.088 to −0.054) |
| `NK`        | **+0.145** (+0.132 to +0.157) | **+0.107** (+0.101 to +0.113) | **+0.069** (+0.059 to +0.079) | +0.019 (+0.013 to +0.025) |
| `gdT`       | **+0.137** (+0.127 to +0.147) | **+0.074** (+0.061 to +0.085) | **+0.034** (+0.020 to +0.047) | +0.038 (+0.026 to +0.049) |
| `CD8_T`     | **+0.105** (+0.097 to +0.113) | **+0.076** (+0.068 to +0.085) | **+0.040** (+0.030 to +0.050) | +0.037 (+0.032 to +0.042) |
| `CD4_T`     | **+0.098** (+0.092 to +0.105) | **+0.082** (+0.076 to +0.089) | **+0.048** (+0.039 to +0.057) | +0.043 (+0.039 to +0.046) |

All 32 preregistered pathway × cell-type tests had 95% bootstrap CIs excluding zero and Holm-adjusted Mann-Whitney $p < 0.005$ (full table in `results/baseline_audit/pathway_skew.csv`).

### 3. Uninfected-Only (`NI`) Sensitivity Check (Added 2026-12-18)

Restricting Burkina Faso strictly to **uninfected (`NI`) children** (`n = 30–39` per lineage; all 8 lineages ≥ 20, 0 dropped; `results/baseline_audit_ni/`) reproduces both the Top-1,000 `Source:` drift and the myeloid Hallmark skew almost identically:
- **Top-1,000 Donor Jaccard (`NI` vs. OneK1K):** `DC` = **0.474** [0.441–0.505], `CD14_Mono` = **0.539** [0.524–0.553], `gdT` = **0.540** [0.517–0.563], `CD16_Mono` = **0.602** [0.578–0.624], `NK` = **0.614**, `B` = **0.630**, `CD8_T` = **0.668**, `CD4_T` = **0.693** [0.685–0.701].
- **`CD14_Mono` Hallmark Skew (`NI` vs. OneK1K):** `TNFA_SIGNALING_VIA_NFKB` = **+0.527** [+0.478, +0.577] ($p_{\text{Holm}} = 6.2 \times 10^{-24}$), `INTERFERON_GAMMA_RESPONSE` = **+0.219** ($p_{\text{Holm}} = 2.7 \times 10^{-23}$), `INTERFERON_ALPHA_RESPONSE` = **+0.131** ($p_{\text{Holm}} = 5.6 \times 10^{-12}$), `OXIDATIVE_PHOSPHORYLATION` = **−0.085** [−0.100, −0.070] ($p_{\text{Holm}} = 7.2 \times 10^{-17}$).

Active *P. falciparum* infection therefore does **not** explain the baseline divergence from OneK1K.

## How to reproduce

```bash
python scripts/download_cohorts.py --cohort burkina
python scripts/download_cohorts.py --cohort onek1k
python scripts/build_burkina_h5ad.py
python scripts/01_baseline_audit.py \
    --african data/burkina/burkina_pbmc.h5ad \
    --western data/onek1k/onek1k_3faad104-2ab8-4434-816d-474d8d2641db.h5ad \
    --western-celltype-col predicted.celltype.l2 \
    --hallmark-gmt data/msigdb/h.all.v2024.1.Hs.symbols.gmt
```

## What this does not show

1. **Age and infection status are not yet separated.** Burkina Faso (`GSE273781`/`GSE273785`) is a pediatric cohort pooling both *P. falciparum*-infected and uninfected children (the per-donor `Infection` and `Ethnicity` table is not bundled in the Zenodo CSVs), whereas OneK1K is an adult European-ancestry cohort. Part of the measured divergence reflects pediatric + endemic malaria immune state rather than genetic ancestry alone.
2. **Global baseline offset vs. specific biology.** Many non-immune Hallmark pathways show a small positive shift (+0.02 to +0.08) in Burkina Faso relative to OneK1K (consistent with study/depth/Cell Ranger version differences). However, `TNFA_SIGNALING_VIA_NFKB` (+0.543) and `INTERFERON_GAMMA_RESPONSE` (+0.223) in `CD14_Mono` are 5–10× larger than background, and `OXIDATIVE_PHOSPHORYLATION` reverses sign (−0.090 in `CD14_Mono`, −0.070 in `DC`), demonstrating genuine myeloid inflammatory reprogramming rather than a uniform scaling artifact.
3. **Downstream CellGemma impact is not yet measured.** This finding establishes that the `Source:` baseline entering CellGemma differs substantially between cohorts; whether that divergence degrades CellGemma Stage 1 / Stage 2 perturbation predictions (Arms A–C) remains to be tested in `02_generate_stage1.py` and `03_run_arms.py`.
