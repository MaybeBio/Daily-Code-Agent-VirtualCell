# F002 — Prior-only bars (A0 vs B0): the shipped Western `dong` prior has zero correlation with Burkina Faso malaria shifts, while a fold-isolated African prior yields a +0.0925 Pearson Δ and 3.5× Top-50 DEG gain

- **Status:** active
- **Type:** preregistered (prior-only bars A0 and B0, CPU only)
- **Script:** `scripts/prepare_wp2_inputs.py`
- **Model revision:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76` (`dong` decoder `mean_delta_global.json`; Stage 1 not run)
- **Data:** Burkina Faso Malaria PBMCs (`GSE273781` + `GSE273785` + Zenodo `10.5281/zenodo.14719257` + `MoFu_unfiltered.RDS` donor metadata; 39 uninfected `NI` and 87 infected `Inf` donors; 302 `(NI donor, cell_type)` runs across 8 canonical PBMC lineages; 14,458 genes shared with `dong`)
- **Date:** 2026-12-10

## Claim

Without running CellGemma Stage 1 at all, the shipped Western `dong` mean-shift prior (`A0`) achieves no predictive signal on Burkina Faso *P. falciparum* malaria transcriptional shifts (Pearson Δ = −0.0108, 95% CI −0.0245 to +0.0025), whereas a fold-isolated African mean-shift prior (`B0`, estimated strictly from training donors inside each 5-fold CV split) improves Pearson Δ by **+0.0925** (95% CI +0.0617 to +0.1223) and raises Top-50 DEG Precision@50 **3.5-fold** from 0.0599 to 0.2084 (+0.1485, 95% CI +0.1333 to +0.1643).

## Number

### Overall Prior-Only Performance Across 302 Runs (Donor-Grouped 5-Fold CV)

| Metric | Arm A0 (Western `dong` prior) | Arm B0 (Fold-isolated African prior) | Contrast B0 − A0 (95% CI) | Paired Bootstrap p |
|--------|-------------------------------|--------------------------------------|---------------------------|--------------------|
| `pearson_delta`   | −0.0108 (−0.0245 to +0.0025) | **+0.0817** (+0.0576 to +0.1051) | **+0.0925** (+0.0617 to +0.1223) | < 0.0001 |
| `precision_at_50` | 0.0599 (0.0528 to 0.0674)    | **0.2084** (0.1944 to 0.2226)    | **+0.1485** (+0.1333 to +0.1643) | < 0.0001 |
| `sign_accuracy`   | 0.5142 (0.5108 to 0.5176)    | 0.4982 (0.4949 to 0.5015)        | −0.0159 (−0.0220 to −0.0099)     | < 0.0001 |

### By Canonical Cell Type (`pearson_delta`)

| Cell type | n runs | Arm A0 | Arm B0 | B0 − A0 (95% CI) | Resolution |
|-----------|--------|--------|--------|------------------|------------|
| `gdT`       | 39 | −0.0248 | **+0.1630** | **+0.1878** (+0.1503 to +0.2234) | resolved |
| `DC`        | 30 | +0.0080 | **+0.1306** | **+0.1226** (+0.1003 to +0.1448) | resolved |
| `CD16_Mono` | 39 | −0.0007 | +0.1087     | +0.1095 (−0.0089 to +0.2230)     | no resolution |
| `CD14_Mono` | 38 | −0.0041 | +0.0784     | +0.0825 (−0.0764 to +0.2352)     | no resolution |
| `CD4_T`     | 39 | −0.0237 | **+0.0585** | **+0.0822** (+0.0105 to +0.1568) | resolved |
| `NK`        | 39 | −0.0064 | **+0.0645** | **+0.0708** (+0.0365 to +0.1052) | resolved |
| `CD8_T`     | 39 | −0.0187 | +0.0363     | +0.0551 (−0.0318 to +0.1426)     | no resolution |
| `B`         | 39 | −0.0117 | +0.0248     | +0.0364 (−0.0057 to +0.0787)     | no resolution |

## How to reproduce

```bash
python scripts/prepare_wp2_inputs.py
```

Outputs are saved in `results/arms/prior_only_metrics.csv` and `results/arms/prior_only_summary.json`.

## What this does not show

1. **Stage 1 and Stage 2 are not yet evaluated.** `A0` and `B0` establish the zero-GPU bars to beat. Whether frozen CellGemma Stage 1 (`A` vs `A0`, `B` vs `A`) or retrained Stage 2 decoders (`C` vs `B`) beat these bars requires running `scripts/02_generate_stage1.py` on GPU and `scripts/03_run_arms.py` on CPU.
2. **Cross-sectional perturbation pairing.** Burkina Faso `NI` (39 donors) and `Inf` (87 donors) are distinct children rather than longitudinal pre-/post-infection pairs from the same child; test targets are therefore held-out fold `Inf` consensus pseudobulks.
3. **Perturbation domain shift.** The shipped `dong` prior was fitted on ex vivo Western cytokine stimulations (`IFNa2`, `IFNb`, `IFNg`, `IL-6`, `TNFa`), whereas Burkina Faso reflects in vivo *P. falciparum* malaria infection. The Western `dong` paired cohort (`results/pairs/dong_pairs.npz`, 53 runs) is queued for Stage 1 generation alongside Burkina Faso to separate ancestry/domain effects (`H4`).
