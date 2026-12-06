#!/usr/bin/env bash
# End-to-end reproduction runner for POMA & LogiCA-POMA.
#
# Usage:
#   bash scripts/reproduce_all.sh                 # Run every stage from tests -> figures
#   bash scripts/reproduce_all.sh --stage fetch   # Fetch & verify all public datasets only
#   bash scripts/reproduce_all.sh --stage core    # Core ADMET, PMO, GDPa1/Jain, FLAb & robustness
#   bash scripts/reproduce_all.sh --stage bayesian # Bayesian Laplace, VOI/EVSI, MH, 27-protein & audits
#   bash scripts/reproduce_all.sh --stage figures # Regenerate all 17 publication figures (PDF/SVG/PNG)
#
# Environment overrides:
#   PYTHON_BIN=python3          Python executable (defaults to active python3 / python)
#   SKIP_NATIVE_2M=1            Skip the 578 MB Bashour 2024 native 2M-chain zip during download
#   ABRANK_DIR=/path/to/Abrank  Optional path to local AbRank checkout (for AbRank 3-state splits)

set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${REPO_DIR}"

PYTHON_BIN="${PYTHON_BIN:-$(command -v python3 || command -v python)}"
STAGE="all"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --stage)
      STAGE="${2:?Missing argument for --stage}"
      shift 2
      ;;
    -h|--help)
      sed -n '2,15p' "$0"
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 1
      ;;
  esac
done

export PYTHONPATH="${REPO_DIR}/src${PYTHONPATH:+:${PYTHONPATH}}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"

run_py() {
  echo ""
  echo ">>> Running: $*"
  "${PYTHON_BIN}" "$@"
}

run_tests() {
  echo "=== [Stage: tests] Running unit tests ==="
  "${PYTHON_BIN}" -m pytest tests/ -v
}

run_fetch() {
  echo "=== [Stage: fetch] Downloading all public benchmark datasets into data/raw/ ==="
  if [[ "${SKIP_NATIVE_2M:-0}" == "1" ]]; then
    run_py scripts/01_download_datasets.py --skip-native-2m
  else
    run_py scripts/01_download_datasets.py
  fi
}

run_curate_and_embed() {
  echo "=== [Stage: prep] Curating zero-leakage splits & extracting embeddings ==="
  run_py scripts/02_curate_and_audit_distributions.py
  run_py scripts/03_extract_bio_and_prompt_embeddings.py
}

run_core() {
  echo "=== [Stage: core] Running small-molecule & clinical antibody benchmarks ==="
  run_py scripts/04_run_admet_benchmark.py
  run_py scripts/05_run_pmo_optimization.py
  run_py scripts/06_pretrain_and_finetune_antibodies.py
  run_py scripts/07_run_antibody_guided_generation.py
  run_py scripts/08_run_robustness_and_covariance_ablations.py
}

run_scaleup() {
  echo "=== [Stage: scaleup] Running LogiCA-POMA, extended heads, RT & scaled pretraining ==="
  run_py scripts/10_run_logica_poma_aintibody_abrank.py
  run_py scripts/11_run_icml_distributions_active_pmo_zinb.py
  run_py scripts/12_run_mse_nll_and_gibbs_experiments.py
  run_py scripts/13_run_regression_transformer_all_tasks.py
  run_py scripts/14a_scaleup_admet_pretraining.py
  run_py scripts/14b_scaleup_pmo_optimization.py
  run_py scripts/14c_scaleup_antibodies_clinical_and_flab.py
  run_py scripts/14d_scaleup_abrank_and_aintibody.py
}

run_bayesian() {
  echo "=== [Stage: bayesian] Running Bayesian Laplace, EVSI/VOI, coherent MH & stress tests ==="
  run_py scripts/16_run_joint_gibbs_and_dependency_maps.py
  run_py scripts/17_run_reviewer_ablations.py
  run_py scripts/18_run_bayesian_laplace_epistemic.py
  run_py scripts/19_run_rigorous_bayesian_decisions.py
  run_py scripts/20_run_decision_evsi_mh_and_multiprotein.py
  run_py scripts/21_run_v43_voi_cov_sampling_camap.py
  run_py scripts/22_run_scaling_sensitivity_and_lora_audit.py
  run_py scripts/23_run_missingness_bll_shrinkage_v6_audit.py
}

run_spectroscopy() {
  echo "=== [Stage: spectroscopy] Running 3-track Spectroscopy Suite (IR/Raman, MassSpecGym, ProteomeTools) ==="
  run_py scripts/28_run_vibrational_ir_raman_and_mixtures.py
  run_py scripts/29_run_massspecgym_small_molecule_msms.py
  run_py scripts/30_run_proteometools_peptide_msms.py
}

run_multiomics() {
  echo "=== [Stage: multiomics] Running 3-track Multi-Omics Suite & Tier-1 Baselines ==="
  run_py scripts/31_run_singlecell_cite_multiome.py
  run_py scripts/32_run_cptac_proteogenomics.py
  run_py scripts/33_run_lentimpra_regulatory_genomics.py
  run_py scripts/34_run_tier1_upgrades_and_baselines.py
}

run_figures() {
  echo "=== [Stage: figures] Regenerating all publication figures (PDF/SVG/PNG) ==="
  run_py scripts/09_generate_figures_and_tables.py
}

case "${STAGE}" in
  tests)        run_tests ;;
  fetch)        run_fetch ;;
  prep)         run_curate_and_embed ;;
  core)         run_core ;;
  scaleup)      run_scaleup ;;
  bayesian)     run_bayesian ;;
  spectroscopy) run_spectroscopy ;;
  multiomics)   run_multiomics ;;
  figures)      run_figures ;;
  all)
    run_tests
    run_fetch
    run_curate_and_embed
    run_core
    run_scaleup
    run_bayesian
    run_spectroscopy
    run_multiomics
    run_figures
    ;;
  *)
    echo "Unknown stage '${STAGE}'. Valid: tests, fetch, prep, core, scaleup, bayesian, spectroscopy, multiomics, figures, all." >&2
    exit 1
    ;;
esac

echo ""
echo "=== POMA reproduction stage '${STAGE}' complete ==="
