# POMA Empirical Dataset Curation, Zero-Leakage & Gaussianity Audit

## 1. Small-Molecule Property Prediction (`TDC ADMET`, 22 Endpoints)
- **Unique canonicalized molecules across ADMET**: `46,200`
- **Molecules measured on >=2 ADMET endpoints**: `20,035` (`>=3 endpoints`: `10,358`)

| Endpoint | Category | Type | Metric | Curated N | Train/Val/Test | Raw Skew | Raw Kurt | Selected Transform | Trans. Skew | Trans. Kurt | Heavy/Multi Flag |
|---|---|---|---|---:|---|---:|---:|---|---:|---:|---|
| `caco2_wang` | Absorption | regression | mae | 910 | 637/91/182 | -0.73 | 0.10 | `yeo_johnson` | -0.31 | -0.44 | No |
| `hia_hou` | Absorption | binary (pos=0.88) | roc-auc | 578 | 403/58/117 | -- | -- | `bernoulli` | -- | -- | No |
| `pgp_broccatelli` | Absorption | binary (pos=0.52) | roc-auc | 1,218 | 851/122/245 | -- | -- | `bernoulli` | -- | -- | No |
| `bioavailability_ma` | Absorption | binary (pos=0.76) | roc-auc | 640 | 448/64/128 | -- | -- | `bernoulli` | -- | -- | No |
| `lipophilicity_astrazeneca` | Absorption | regression | mae | 4,200 | 2940/420/840 | -0.59 | -0.14 | `yeo_johnson` | -0.18 | -0.68 | No |
| `solubility_aqsoldb` | Absorption | regression | mae | 9,980 | 6987/998/1995 | -0.61 | 0.11 | `yeo_johnson` | 0.02 | -0.31 | No |
| `bbb_martins` | Distribution | binary (pos=0.77) | roc-auc | 2,030 | 1421/203/406 | -- | -- | `bernoulli` | -- | -- | No |
| `ppbr_az` | Distribution | regression | mae | 2,790 | 1952/279/559 | -1.96 | 3.33 | `logit` | 0.02 | -0.28 | No |
| `vdss_lombardo` | Distribution | regression | spearman | 1,130 | 791/113/226 | 24.00 | 629.45 | `log10` | 0.38 | -0.20 | No |
| `cyp2c9_veith` | Metabolism | binary (pos=0.34) | pr-auc | 12,092 | 8464/1209/2419 | -- | -- | `bernoulli` | -- | -- | No |
| `cyp2d6_veith` | Metabolism | binary (pos=0.20) | pr-auc | 13,130 | 9191/1313/2626 | -- | -- | `bernoulli` | -- | -- | No |
| `cyp3a4_veith` | Metabolism | binary (pos=0.42) | pr-auc | 12,328 | 8628/1233/2467 | -- | -- | `bernoulli` | -- | -- | No |
| `cyp2c9_substrate_carbonmangels` | Metabolism | binary (pos=0.20) | pr-auc | 669 | 467/67/135 | -- | -- | `bernoulli` | -- | -- | No |
| `cyp2d6_substrate_carbonmangels` | Metabolism | binary (pos=0.27) | pr-auc | 667 | 466/66/135 | -- | -- | `bernoulli` | -- | -- | No |
| `cyp3a4_substrate_carbonmangels` | Metabolism | binary (pos=0.52) | roc-auc | 670 | 468/67/135 | -- | -- | `bernoulli` | -- | -- | No |
| `half_life_obach` | Excretion | regression | spearman | 667 | 466/66/135 | 11.93 | 157.41 | `log10` | 0.13 | -0.87 | No |
| `clearance_hepatocyte_az` | Excretion | regression | spearman | 1,213 | 849/121/243 | 1.24 | 0.07 | `log10` | 0.05 | -1.23 | No |
| `clearance_microsome_az` | Excretion | regression | spearman | 1,102 | 771/110/221 | 1.56 | 1.19 | `log10` | 0.10 | -1.32 | Yes |
| `ld50_zhu` | Toxicity | regression | mae | 7,385 | 5169/738/1478 | 0.94 | 0.94 | `yeo_johnson` | -0.01 | 0.44 | No |
| `herg` | Toxicity | binary (pos=0.67) | roc-auc | 655 | 458/65/132 | -- | -- | `bernoulli` | -- | -- | No |
| `ames` | Toxicity | binary (pos=0.52) | roc-auc | 7,278 | 5093/728/1457 | -- | -- | `bernoulli` | -- | -- | No |
| `dili` | Toxicity | binary (pos=0.48) | roc-auc | 475 | 332/47/96 | -- | -- | `bernoulli` | -- | -- | No |

## 2. Antibody Pretraining & Clinical Few-Shot Panels (`Bashour 2024`, `GDPa1`, `Jain 2017`)
- **Bashour 2024 full native repertoire archive**: `2,036,789` chains
- **Curated pretraining set after `<85%` identity decontamination against `GDPa1` + `Jain 2017`**: `141,916` sequences (`18,099` homologs removed)
- **Total computed pretraining properties**: `95` (`35` sequence DPs + `48` 3D structure DPs + `11` liability/biophysical + `1` humanness)
- **Measured therapeutic panels**: `GDPa1` (`246` clinical mAbs x `13` assays) and `Jain 2017` (`137` clinical mAbs x `12` assays)

### Clinical Antibody Assay Gaussianity Audit
| Dataset | Assay | Valid N | Raw Skew | Raw Kurt | Best Transform | Trans. Skew | Trans. Kurt | Heavy/Multi Flag |
|---|---|---:|---:|---:|---|---:|---:|---|
| GDPa1 | `Titer` | 239 | 1.20 | 2.66 | `yeo_johnson` | 0.01 | 0.23 | No |
| GDPa1 | `Purity` | 242 | -4.78 | 26.62 | `yeo_johnson` | -4.11 | 19.30 | Yes |
| GDPa1 | `SEC %Monomer` | 242 | -1.73 | 3.13 | `yeo_johnson` | -1.55 | 2.03 | Yes |
| GDPa1 | `SMAC` | 242 | 5.73 | 35.42 | `yeo_johnson` | 3.02 | 9.58 | Yes |
| GDPa1 | `HIC` | 242 | 2.01 | 6.40 | `yeo_johnson` | 0.76 | 0.41 | No |
| GDPa1 | `HAC` | 94 | -0.74 | -0.16 | `yeo_johnson` | -0.10 | 0.72 | Yes |
| GDPa1 | `PR_CHO` | 197 | 0.42 | -1.17 | `yeo_johnson` | 0.11 | -1.43 | Yes |
| GDPa1 | `PR_Ova` | 197 | 1.40 | 1.22 | `yeo_johnson` | 0.75 | -0.42 | Yes |
| GDPa1 | `AC-SINS_pH6.0` | 242 | 3.52 | 12.67 | `yeo_johnson` | 0.06 | 0.12 | No |
| GDPa1 | `AC-SINS_pH7.4` | 242 | 1.11 | -0.10 | `yeo_johnson` | -0.02 | -1.00 | No |
| GDPa1 | `Tonset` | 234 | 0.39 | 2.83 | `yeo_johnson` | -0.01 | 1.81 | No |
| GDPa1 | `Tm1` | 234 | 0.35 | 2.56 | `yeo_johnson` | -0.02 | 1.90 | No |
| GDPa1 | `Tm2` | 193 | -0.62 | -0.36 | `yeo_johnson` | -0.52 | -0.46 | No |
| Jain2017 | `jain_HICRT` | 137 | 5.10 | 32.70 | `yeo_johnson` | 0.74 | 0.93 | No |
| Jain2017 | `jain_ACSINS` | 137 | 1.42 | 0.42 | `yeo_johnson` | 0.06 | -0.95 | No |
| Jain2017 | `jain_CSIBLI` | 137 | 4.13 | 17.85 | `yeo_johnson` | 2.93 | 9.30 | Yes |
| Jain2017 | `jain_SAS` | 137 | 8.19 | 80.08 | `yeo_johnson` | 2.77 | 12.38 | Yes |
| Jain2017 | `jain_SGACSINS` | 137 | -1.07 | -0.10 | `identity` | -1.07 | -0.10 | Yes |
| Jain2017 | `jain_HEK` | 137 | -0.14 | -0.48 | `identity` | -0.14 | -0.48 | No |
| Jain2017 | `jain_BVPELISA` | 137 | 2.35 | 5.28 | `yeo_johnson` | 0.27 | -1.08 | Yes |
| Jain2017 | `jain_CICRT` | 137 | 2.10 | 5.55 | `yeo_johnson` | 1.22 | 1.03 | Yes |
| Jain2017 | `jain_ELISA` | 137 | 3.13 | 9.56 | `yeo_johnson` | 0.98 | -0.39 | Yes |
| Jain2017 | `jain_PSR` | 137 | 1.45 | 1.31 | `yeo_johnson` | 0.73 | -0.90 | Yes |
| Jain2017 | `jain_SMACRT` | 137 | 3.43 | 12.27 | `yeo_johnson` | 1.80 | 2.12 | Yes |
| Jain2017 | `jain_Tm` | 137 | 0.38 | 0.14 | `yeo_johnson` | 0.00 | -0.27 | No |

## 3. Empirical Multi-Property Covariance Highlights (Motivating Coupled MVN Head)
### Clinical Antibody Inter-Assay Spearman Correlations (`GDPa1`)
- `SMAC` vs `HIC`: Spearman rho = `+0.785` (`N=242`)
- `AC-SINS_pH6.0` vs `AC-SINS_pH7.4`: Spearman rho = `+0.771` (`N=242`)
- `PR_CHO` vs `PR_Ova`: Spearman rho = `+0.771` (`N=197`)
- `PR_Ova` vs `AC-SINS_pH7.4`: Spearman rho = `+0.567` (`N=197`)
- `Tonset` vs `Tm1`: Spearman rho = `+0.545` (`N=234`)
- `HAC` vs `PR_Ova`: Spearman rho = `+0.493` (`N=82`)

### Small-Molecule Inter-Property Spearman Correlations (`TDC ADMET`)
- `solubility_aqsoldb` vs `physchem_clogp`: Spearman rho = `-0.740` (`N=9980`)
- `solubility_aqsoldb` vs `ppbr_az`: Spearman rho = `-0.689` (`N=89`)
- `caco2_wang` vs `physchem_tpsa`: Spearman rho = `-0.629` (`N=906`)
- `clearance_hepatocyte_az` vs `clearance_microsome_az`: Spearman rho = `+0.617` (`N=682`)
- `solubility_aqsoldb` vs `clearance_microsome_az`: Spearman rho = `-0.585` (`N=45`)
- `lipophilicity_astrazeneca` vs `solubility_aqsoldb`: Spearman rho = `-0.551` (`N=204`)
