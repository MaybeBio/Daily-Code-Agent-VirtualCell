#!/usr/bin/env bash
# Continued training of TabICLv2 and Kumo-Tabular on the cellular prior: the paper's runs (configs/train/tabular).
# TabICL runs use the scpfn-tabicl environment (environment-tabicl.yml), Kumo runs scpfn-kumo (environment-kumo.yml);
# both need pyscprior and scpfn installed (pip install -e pyscprior -e scpfn). One run at a time on one GPU; each run
# is 2,500 updates and resumes from its runs/tabular/<run>/recovery.pt when that exists.
#
# Checkpoints of the paper (runs/tabular/<run>/checkpoints/):
#   c2b40k        tabiclv2_c2b      tabicl_cpt_ep040000.ckpt
#   k2b_l40k      kumo_large_k2b    kumo_cpt_ep040000.pt
#   S42 / K2bS    kumo_small_k2b    kumo_cpt_ep010000.pt (625 updates) / kumo_cpt_ep040000.pt (2,500 updates)
#   <ARM>, <ARM>_u625 / <ARM>_u2500 (S43 S44 L D G A43 A44 DB43 DB44 NL43 NL44)
#                 kumo_small_<arm>  kumo_cpt_ep010000.pt / kumo_cpt_ep040000.pt
#
# usage: bash scripts/reproduce_tabular.sh [--max-updates N] [run ...]    (default: every run, in the order below)
set -euo pipefail
cd "$(dirname "$0")/.."
TABICL_ENV=${TABICL_ENV:-scpfn-tabicl}
KUMO_ENV=${KUMO_ENV:-scpfn-kumo}
EXTRA=()
if [[ ${1:-} == --max-updates ]]; then EXTRA=(--max-updates "$2"); shift 2; fi
RUNS=("$@")
if (( ${#RUNS[@]} == 0 )); then
  RUNS=(tabiclv2_c2b kumo_large_k2b kumo_small_k2b kumo_small_s43 kumo_small_s44 kumo_small_l kumo_small_d
        kumo_small_g kumo_small_a43 kumo_small_a44 kumo_small_db43 kumo_small_db44 kumo_small_nl43 kumo_small_nl44)
fi
for run in "${RUNS[@]}"; do
  config=configs/train/tabular/$run.yaml
  [[ -f $config ]] || { echo "no config $config" >&2; exit 2; }
  env=$KUMO_ENV
  [[ $run == tabicl* ]] && env=$TABICL_ENV
  resume=()
  [[ -f runs/tabular/$run/recovery.pt ]] && resume=(--resume "runs/tabular/$run/recovery.pt")
  echo "== $run ($env) $(date -u +%FT%TZ)"
  conda run --no-capture-output -n "$env" scpfn train --config "$config" "${resume[@]}" "${EXTRA[@]}"
done
