# F004 — Five-arm audit across 5-fold `CD14_Mono`, 3-fold `CD4_T`, and Western `Dong` probe: Stage 1 adds Pearson Δ signal (H1), prior-only swapping fails without decoder retraining (H2), and Arm C (`AfriDecoder`) rescues NSR, Precision@50, and rank stability (H3)

- **Status:** active
- **Type:** preregistered (H1, H2, H3 across `CD14_Mono` + `CD4_T`, n = 14 paired runs) + exploratory (`H4` single-run Western `Dong` probe)
- **Script:** `scripts/run_full_five_arms.py` and `scripts/04_report.py`
- **Model revision:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76` (`dong` decoder `[32, 32, 32]`)
- **Data:** Burkina Faso Malaria PBMCs (`GSE273781` + `GSE273785` + Zenodo `10.5281/zenodo.14719257` + `MoFu_unfiltered.RDS`), 14 paired `NI → Inf` runs (`CD14_Mono`: all 5 folds, 11 runs; `CD4_T`: 3 folds, 3 runs; 140 Stage 1 samples at `temperature = 0.7`, `N = 5` samples/prompt) + Western `Dong` PBMC `IFNg` probe (`10.5061/dryad.4xgxd25g1`, 5 samples); 0 prompts excluded
- **Date:** 2026-12-18

## Claim

Across all 14 paired African PBMC runs (`CD14_Mono` Folds 0–4 and `CD4_T` Folds 0–2), frozen CellGemma Stage 1 significantly outperforms its Western `dong` prior in Pearson Δ (**H1 supported:** `A − A0 = +0.0788`, Holm $p = 0.0216$) and Precision@50 (`+0.0754`, Holm $p = 0.0016$), yet catastrophically degrades squared error (`NSR = −2.2739`, Holm $p < 0.0001$) compared to a platform-matched Western `Dong` probe (`A − A0 = +0.2474`, `NSR = +0.3572`, `Precision@50 = 0.600`). Swapping `mean_delta_global.json` alone (**H2**, Arm B) fails to fix magnitude blowup (`NSR = −2.4234`) and degrades Precision@50 (`−0.0289`, Holm $p = 0.0190$). Retraining the `[32, 32, 32]` Stage 2 `ExpressionDecoder` out-of-fold (**H3**, Arm C `AfriDecoder`) decisively rescues NSR (**+2.4397**, Holm $p < 0.0001$, flipping to `+0.0162 > 0`), more than doubles Precision@50 (**+0.1446**, Holm $p < 0.0001$), improves sign accuracy (`+0.0075`, Holm $p = 0.0018$), and boosts 5-seed rank stability 4.5-fold (`0.1686 → 0.7658`).

## Number

### 1. Per-Arm Summary Across All 14 Paired African Runs (Bootstrap 95% CI over Runs)

| Arm | Pearson Δ (95% CI) | Sign Accuracy (95% CI) | Precision@50 (95% CI) | Normalised Signal Recovery (95% CI) | Rank Stability (95% CI) |
|-----|--------------------|------------------------|-----------------------|-------------------------------------|-------------------------|
| `A0` (Western prior only) | +0.0220 (−0.0599 to +0.0925) | 0.5227 (0.5066 to 0.5376) | 0.0771 (0.0514 to 0.1114) | 0.0000 | — |
| `A` (Stage 1 + Western prior + Western decoder) | **+0.1008** (+0.0778 to +0.1234) | 0.5218 (0.5087 to 0.5341) | 0.1526 (0.1306 to 0.1754) | **−2.2739** (−3.9007 to −1.0712) | 0.2108 (0.1720 to 0.2492) |
| `B0` (African prior only) | −0.1147 (−0.2577 to +0.0506) | 0.4817 (0.4559 to 0.5088) | **0.2843** (0.2429 to 0.3271) | 0.0000 | — |
| `B` (Stage 1 + African prior + Western decoder) | +0.0382 (−0.0013 to +0.0835) | 0.4858 (0.4631 to 0.5093) | 0.1237 (0.1129 to 0.1363) | **−2.4234** (−4.1677 to −1.1265) | 0.1686 (0.1333 to 0.2066) |
| `C` (Stage 1 + African prior + **Retrained `AfriDecoder`**) | −0.0721 (−0.2077 to +0.0824) | 0.4934 (0.4690 to 0.5185) | **0.2683** (0.2297 to 0.3126) | **+0.0162** (+0.0089 to +0.0243) | **0.7658** (0.7112 to 0.8239) |

### 2. Preregistered Contrasts (Paired Bootstrap + Holm Correction, n = 14)

| Metric | Contrast | Diff (95% CI) | Raw p | Holm p | Verdict |
|--------|----------|---------------|-------|--------|---------|
| `pearson_delta` (primary) | `A − A0` (H1) | **+0.0788** (+0.0159 to +0.1560) | 0.0072 | **0.0216** | **supported** |
| `pearson_delta` (primary) | `B − A` (H2)  | −0.0626 (−0.1166 to −0.0080) | 0.0280 | 0.0560 | **no resolution** |
| `pearson_delta` (primary) | `C − B` (H3)  | −0.1103 (−0.2123 to +0.0031) | 0.0564 | 0.0564 | **no resolution** |
| `normalised_signal_recovery` | `A − A0` (H1) | **−2.2739** (−3.7917 to −1.0712) | < 0.0001 | **< 0.0001** | **supported (worse than prior)** |
| `normalised_signal_recovery` | `B − A` (H2)  | −0.1495 (−1.1838 to +1.0319) | 0.7424 | 0.7424 | **no resolution** |
| `normalised_signal_recovery` | `C − B` (H3)  | **+2.4397** (+1.1453 to +4.1071) | < 0.0001 | **< 0.0001** | **supported** |
| `precision_at_50` | `A − A0` (H1) | **+0.0754** (+0.0320 to +0.1169) | 0.0008 | **0.0016** | **supported** |
| `precision_at_50` | `B − A` (H2)  | **−0.0289** (−0.0540 to −0.0043) | 0.0190 | **0.0190** | **supported (worse)** |
| `precision_at_50` | `C − B` (H3)  | **+0.1446** (+0.1006 to +0.1940) | < 0.0001 | **< 0.0001** | **supported** |
| `sign_accuracy` | `A − A0` (H1) | −0.0009 (−0.0050 to +0.0031) | 0.6808 | 0.6808 | **no resolution** |
| `sign_accuracy` | `B − A` (H2)  | −0.0360 (−0.0705 to −0.0016) | 0.0396 | 0.0792 | **no resolution** |
| `sign_accuracy` | `C − B` (H3)  | **+0.0075** (+0.0029 to +0.0121) | 0.0006 | **0.0018** | **supported** |

### 3. Cross-Lineage & Exploratory Western `Dong` Comparison (`H4`)

| Cohort & Lineage | Arm | Pearson Δ | Precision@50 | NSR | Rank Stability |
|------------------|-----|-----------|--------------|-----|----------------|
| **Western `Dong` PBMC (`IFNg`, n = 1 probe)** | `A0` → `A` | +0.4118 → **+0.6592** (`+0.2474`) | 0.120 → **0.600** | 0.000 → **+0.357** | **0.632** |
| **African `CD14_Mono` (5 folds, n = 11)** | `A0` → `A` → `C` | +0.0194 → +0.1136 → −0.0635 | 0.084 → 0.158 → **0.276** | 0.000 → **−2.526** → **+0.020** | 0.190 → **0.742** |
| **African `CD4_T` (3 folds, n = 3)** | `A0` → `A` → `C` | +0.0318 → +0.0541 → −0.1034 | 0.053 → 0.132 → **0.239** | 0.000 → **−1.351** → **+0.002** | 0.288 → **0.855** |

### Exported Artifact
- Trained `AfriDecoder` checkpoint saved in DeepMind's `load_decoder()` layout at `results/decoders/afri_pbmc_malaria/` (`config.json`, `model.safetensors`, `mean_delta_global.json`).

## How to reproduce

```bash
python scripts/run_full_five_arms.py
python scripts/04_report.py --metrics results/arms/full_african_five_arms.parquet --out-dir results/tables
```

## What this does not show

1. **Token-cap amendment for Folds 2–4 & `CD4_T`.** Folds 0–1 of `CD14_Mono` (80 samples) used `MAX_NEW_TOKENS = 8192`, while the final fast Kaggle run (65 samples: `CD14_Mono` Folds 2–4, `CD4_T` Folds 0–2, and the `Dong` probe) used `--max-new-tokens 2048` (~1,024 genes) with `--max-hours 4.5` to fit within Kaggle GPU quota.
2. **`H4` Western sample size.** Only 1 Western `Dong` prompt (`Donor 2 acute IFNg`, 5 samples) completed before the 4.5-hour cutoff; the `H4` cross-ancestry gap (`+0.247` Western vs. `+0.079` African) is therefore labelled **exploratory** pending additional `Dong` cytokine runs.
3. **Cross-sectional perturbation pairing & Pearson Δ trade-off.** Arm C strongly fixes MSE (`NSR`), `Precision@50`, `sign_accuracy`, and `rank_stability` by damping noisy Stage 1 magnitudes, but does not beat Arm A in raw Pearson Δ on this cross-sectional `NI → Inf` cohort.
