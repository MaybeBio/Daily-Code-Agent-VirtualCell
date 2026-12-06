# Reproduction & Evaluation Guide

This directory contains self-contained inference, evaluation, and benchmark reproduction scripts for **RELAY (`Cyto.Perturbation`)**.

## 1. Manuscript Table-to-Script Map

| Manuscript Target | Description | Script | Runtime (8 CPU threads) |
| :--- | :--- | :--- | :---: |
| **Table 1, A1, A2** | PerturbQA 4-cell same-cell main results (116,041 DE / 16,208 DIR) + Gene Prior + 2,000-rep paired bootstrap CIs | `06_reproduce_from_hf.sh` / `02_eval_perturbqa.py` | ~10 s |
| **Table 4 & Table 5** | Continuous response-profile prediction & exact Eq. 3 orthogonal MSE decomposition | `05_eval_profile_decomposition.py` | ~5 s |
| **Table 6 & Table A4** | GeneTAK 5-cell unseen compounds (284 train / 95 held-out; 166,202 DE / 85,832 DIR) + shared-compound paired bootstrap | `03_eval_genetak.py` | ~12 s |
| **Section 3.1 / Any Baseline** | Model-agnostic multi-cell scoring & paired bootstrap comparison between any two methods | `04_eval_predictions.py` | ~2 s |

---

## 2. External User Quick Reproduction (No Internal Files Required)

### Step A: Check Environment

```bash
bash scripts/00_env_check.sh
```

### Step B: Reproduce Table 1 & Table A2 in One Command

```bash
bash scripts/06_reproduce_from_hf.sh
```

This script:
1. Clones the official PerturbQA test/train splits from `https://github.com/Genentech/PerturbQA`.
2. Downloads `perturbqa-samecell-v1` (~633 MB, `float32`) from Hugging Face (`KassdinZheng/Cyto.Perturbation`) and verifies every SHA-256 hash in `manifest.json`.
3. Runs CPU inference on all 116,041 DE and 16,208 DIR queries across K562, HepG2, Jurkat, and RPE1.
4. Evaluates `Macro-F1`, `WG-BAcc`, `pgBAcc`, `pgAUROC`, 3-class `Macro-F1`, the empirical training-only Gene Prior, and 2,000-replicate paired bootstrap 95% CIs, asserting parity with Table 1:
   - **DE**: Macro-F1 `0.8941`, WG-BAcc `0.6574`, pgBAcc `0.6475`, pgAUROC `0.7732`
   - **DIR**: Macro-F1 `0.8722`, WG-BAcc `0.7672`, pgBAcc `0.7159`, pgAUROC `0.8611`

### Step C: Evaluate GeneTAK Unseen Compounds (Table 6 & Table A4)

Once you have the GeneTAK 5-cell 284/95 split CSVs under `${GENETAK_DIR}` (`<cell>/{de_train,dir_train}.csv` and `<cell>/evaluation_only/{de_gold,dir_gold}.csv` or `<cell>/{de_test,dir_test}.csv`):

```bash
python scripts/03_eval_genetak.py \
  --model-root genetak-compounds-v1 \
  --dataset-dir "${GENETAK_DIR}" \
  --threads 8 \
  --bootstrap 2000 \
  --check-manuscript-targets \
  --report-out repro_outputs/genetak_table6_report.json
```

Expected equal-cell mean across C32, HepG2/C3A, HOP62, Hs 766T, and PANC-1:
- **DE**: Macro-F1 `0.9179`, WG-BAcc `0.5463`, pgBAcc `0.5571`, pgAUROC `0.6138`
- **DIR**: Macro-F1 `0.7828`, WG-BAcc `0.5574`, pgBAcc `0.5637`, pgAUROC `0.6284`

### Step D: Compare Any External Predictor (GEARS / STATE / PerturbDiff / PertOmni / AROMA / SUMMER / Custom)

```bash
python scripts/04_eval_predictions.py \
  --task de \
  --protocol perturbqa \
  --cells k562 hepg2 jurkat rpe1 \
  --gold-pattern "data/PerturbQA/official_{cell}_de_test.csv" \
  --train-pattern "data/PerturbQA/official_{cell}_de_train.csv" \
  --pred-pattern "repro_outputs/perturbqa_hf/predictions/{cell}_de_predictions.csv" \
  --baseline-pattern "path/to/baseline/{cell}_de_predictions.csv" \
  --bootstrap 2000 \
  --report-out repro_outputs/compare_vs_baseline.json
```

### Step E: Continuous Response-Profile MSE Decomposition (Equation 3, Tables 4 & 5)

Evaluate RELAY's continuous profile predictions ($\widehat{r} = \mu + \widehat{d}$) against observed held-out test response matrices (`.npz` with `profiles`, `perturbations`, `genes`, optional `train_gene_means`):

```bash
python scripts/05_eval_profile_decomposition.py relay-checkpoint \
  --model-root perturbqa-samecell-v1 \
  --cells k562 hepg2 jurkat rpe1 \
  --observed-pattern "data/test_profiles/{cell}_test_profiles.npz" \
  --report-out repro_outputs/profile_mse_decomposition.json
```

Or evaluate any external predictor's continuous `.npz` predictions:

```bash
python scripts/05_eval_profile_decomposition.py predicted-npz \
  --cells k562 hepg2 jurkat rpe1 \
  --observed-pattern "data/test_profiles/{cell}_test_profiles.npz" \
  --predicted-pattern "outputs/my_model/{cell}_pred_profiles.npz" \
  --report-out repro_outputs/my_model_mse_decomposition.json
```
