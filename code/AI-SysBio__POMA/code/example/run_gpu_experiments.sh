#!/usr/bin/env bash
# Standalone GPU Experiment Suite Launcher for POMA & LogiCA-POMA
#
# Designed for anyone cloning directly from GitHub onto a GPU workstation or cluster
# (1x-8x A100/H100/L4/RTX 4090) with zero access to the original authoring machine.
#
# Usage:
#   bash scripts/run_gpu_experiments.sh                   # Run all 4 GPU experiments (Exps 1-4)
#   bash scripts/run_gpu_experiments.sh --exp smoke       # Fast <30s smoke test across all 4 scripts
#   bash scripts/run_gpu_experiments.sh --exp 1           # Exp 1: E2E LoRA + Joint LoRA-Laplace & LLM scaling
#   bash scripts/run_gpu_experiments.sh --exp 2           # Exp 2: Live 20-AA neural MH + out-of-loop oracles + Thm 2.5 certs
#   bash scripts/run_gpu_experiments.sh --exp 3           # Exp 3: Uncapped 38k-variant 27-protein MTLMPO-2026 w/ ESM-2-650M
#   bash scripts/run_gpu_experiments.sh --exp 4           # Exp 4: 3D Conformer POMA on ADMET + GPU LoRA-DPO vs MH on FLAb
#   bash scripts/run_gpu_experiments.sh --exp scaleup     # Multi-GPU DDP 250k ZINC + 142k Antibody scale-up (script 15)
#   sbatch scripts/run_gpu_experiments.sh                 # Submit directly on SLURM clusters
#
#SBATCH --job-name=poma-gpu-suite
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/poma_gpu_suite_%j.out

set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${REPO_DIR}"
mkdir -p logs results/gpu_suite checkpoints/gpu_suite

PYTHON_BIN="${PYTHON_BIN:-$(command -v python3 || command -v python)}"
EXP="all"
DEVICE="${DEVICE:-}"
EXTRA_FLAGS=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --exp)
      EXP="${2:?Missing argument for --exp}"
      shift 2
      ;;
    --device)
      DEVICE="${2:?Missing argument for --device}"
      shift 2
      ;;
    --no-bf16)
      EXTRA_FLAGS="nobf16"
      shift
      ;;
    -h|--help)
      sed -n '2,18p' "$0"
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 1
      ;;
  esac
done

export PYTHONPATH="${REPO_DIR}/src${PYTHONPATH:+:${PYTHONPATH}}"
export TOKENIZERS_PARALLELISM=false

NGPUS="$( (nvidia-smi -L 2>/dev/null || true) | wc -l | tr -d '[:space:]' )"
if [[ -z "${DEVICE}" ]]; then
  if [[ "${NGPUS}" -ge 1 ]]; then
    DEVICE="cuda:0"
  else
    DEVICE="cpu"
  fi
fi

BF16_FLAG=""
if [[ "${DEVICE}" == cuda* && "${EXTRA_FLAGS}" != "nobf16" ]]; then
  BF16_FLAG="--bf16"
fi

echo "============================================================"
echo "  POMA & LogiCA-POMA Standalone GPU Experiment Suite"
echo "============================================================"
echo "  Repository : ${REPO_DIR}"
echo "  Python     : ${PYTHON_BIN}"
echo "  GPUs found : ${NGPUS}"
echo "  Device     : ${DEVICE} ${BF16_FLAG}"
echo "  Target Exp : ${EXP}"
echo "============================================================"

# Step 0: Ensure all public raw datasets are downloaded (idempotent, skips existing)
if [[ "${EXP}" != "smoke" ]]; then
  echo ""
  echo ">>> [Setup] Verifying / fetching all public datasets..."
  "${PYTHON_BIN}" scripts/01_download_datasets.py --only tdc_admet,gdpa1,flab,aintibody,mtlmpo_2026
fi

run_smoke() {
  echo ""
  echo ">>> [Smoke] Running unit tests + fast smoke tests across all GPU scripts..."
  "${PYTHON_BIN}" -m pytest tests/test_gpu_extensions.py tests/test_training_audit.py -v
  "${PYTHON_BIN}" scripts/15_gpu_cluster_scaleup.py --smoke-test
  "${PYTHON_BIN}" scripts/24_gpu_e2e_lora_laplace_and_llm_scaling.py --smoke-test --device "${DEVICE}"
  "${PYTHON_BIN}" scripts/25_gpu_live_20aa_mh_and_structural_oracle.py --smoke-test --device "${DEVICE}"
  "${PYTHON_BIN}" scripts/26_gpu_mtlmpo_full_38k_esm2_650m.py --smoke-test --device "${DEVICE}"
  "${PYTHON_BIN}" scripts/27_gpu_3d_encoders_and_dpo_baselines.py --smoke-test --device "${DEVICE}"
  "${PYTHON_BIN}" scripts/35_gpu_tier2_fm_spectroscopy_and_calibrated_scaleup.py --smoke-test --device "${DEVICE}"
  "${PYTHON_BIN}" scripts/36_run_two_biofm_scgpt_esm2_and_chemberta_ms.py --smoke-test --device "${DEVICE}"
}

run_exp1() {
  echo ""
  echo ">>> [Exp 1] True E2E Backbone LoRA + Joint LoRA-Subspace Laplace & LLM/PLM Scaling..."
  "${PYTHON_BIN}" scripts/24_gpu_e2e_lora_laplace_and_llm_scaling.py --device "${DEVICE}" ${BF16_FLAG}
}

run_exp2() {
  echo ""
  echo ">>> [Exp 2] Live 20-AA Neural CDR-H3 MH + Out-of-Loop Verification + Theorem 2.5 Certs..."
  "${PYTHON_BIN}" scripts/25_gpu_live_20aa_mh_and_structural_oracle.py --device "${DEVICE}" ${BF16_FLAG}
}

run_exp3() {
  echo ""
  echo ">>> [Exp 3] Full Uncapped 38,322-Variant 27-Protein MTLMPO-2026 w/ ESM-2-650M..."
  "${PYTHON_BIN}" scripts/26_gpu_mtlmpo_full_38k_esm2_650m.py --device "${DEVICE}" ${BF16_FLAG}
}

run_exp4() {
  echo ""
  echo ">>> [Exp 4] SE(3)-Invariant 3D Conformer POMA (ADMET) + GPU LoRA-DPO vs. MH (5 FLAb Panels)..."
  "${PYTHON_BIN}" scripts/27_gpu_3d_encoders_and_dpo_baselines.py --device "${DEVICE}" ${BF16_FLAG}
}

run_scaleup() {
  echo ""
  echo ">>> [Scale-Up] Multi-GPU DDP Pretraining & LoRA Backbone Scale-Up (Script 15)..."
  bash scripts/run_gpu_cluster.sh
}

run_spectroscopy() {
  echo ""
  echo ">>> [Spectroscopy] 3-Track Bidirectional Spectroscopy Suite (QM9S/RamanBench, MassSpecGym, ProteomeTools)..."
  "${PYTHON_BIN}" scripts/01_download_datasets.py --only spectroscopy
  "${PYTHON_BIN}" scripts/28_run_vibrational_ir_raman_and_mixtures.py --device "${DEVICE}"
  "${PYTHON_BIN}" scripts/29_run_massspecgym_small_molecule_msms.py --device "${DEVICE}"
  "${PYTHON_BIN}" scripts/30_run_proteometools_peptide_msms.py --device "${DEVICE}"
}

run_multiomics() {
  echo ""
  echo ">>> [Multi-Omics] 3-Track Multi-Omics Suite (CITE-seq/Multiome, CPTAC Proteogenomics, lentiMPRA)..."
  "${PYTHON_BIN}" scripts/01_download_datasets.py --only multiomics
  "${PYTHON_BIN}" scripts/31_run_singlecell_cite_multiome.py --device "${DEVICE}"
  "${PYTHON_BIN}" scripts/32_run_cptac_proteogenomics.py --device "${DEVICE}"
  "${PYTHON_BIN}" scripts/33_run_lentimpra_regulatory_genomics.py --device "${DEVICE}"
}

run_tier2() {
  echo ""
  echo ">>> [Tier 2 GPU] E2E LoRA-ChemBERTa+GIN (MassSpecGym), E2E LoRA-NT-v2 (lentiMPRA) & Calibrated MTLMPO/3D-ADMET..."
  "${PYTHON_BIN}" scripts/01_download_datasets.py --only spectroscopy,multiomics,tdc_admet,mtlmpo_2026
  "${PYTHON_BIN}" scripts/35_gpu_tier2_fm_spectroscopy_and_calibrated_scaleup.py --device "${DEVICE}" ${BF16_FLAG}
  "${PYTHON_BIN}" scripts/26_gpu_mtlmpo_full_38k_esm2_650m.py --device "${DEVICE}" ${BF16_FLAG}
  "${PYTHON_BIN}" scripts/27_gpu_3d_encoders_and_dpo_baselines.py --device "${DEVICE}" ${BF16_FLAG}
}

run_biofm() {
  echo ""
  echo ">>> [Two-BioFM] Pretrained scGPT Native Head + Bidirectional scGPT<->ESM-2 & ChemBERTa-MLM<->MS/MS FM..."
  "${PYTHON_BIN}" scripts/01_download_datasets.py --only multiomics,spectroscopy
  "${PYTHON_BIN}" scripts/36_run_two_biofm_scgpt_esm2_and_chemberta_ms.py --device "${DEVICE}"
}

case "${EXP}" in
  smoke)        run_smoke ;;
  1)            run_exp1 ;;
  2)            run_exp2 ;;
  3)            run_exp3 ;;
  4)            run_exp4 ;;
  spectroscopy) run_spectroscopy ;;
  multiomics)   run_multiomics ;;
  tier2)        run_tier2 ;;
  biofm)        run_biofm ;;
  scaleup)      run_scaleup ;;
  all)
    run_smoke
    run_exp1
    run_exp2
    run_exp3
    run_exp4
    run_spectroscopy
    run_multiomics
    run_tier2
    run_biofm
    ;;
  *)
    echo "Unknown --exp '${EXP}'. Valid: smoke, 1, 2, 3, 4, spectroscopy, multiomics, tier2, biofm, scaleup, all." >&2
    exit 1
    ;;
esac

echo ""
echo "============================================================"
echo "  GPU Suite '${EXP}' complete! Outputs in: results/gpu_suite/"
echo "============================================================"
