#!/usr/bin/env bash
# Train every CellPFN model of the paper: stage 01 (updates 1-40,000, baseline prior), stage 02 (40,001-64,000), stage
# 03 = R10K (64,001-80,000), the four 96k models forked from R10K (C0, C1v2p, G1v2p, D1v2p) and the eight 100k continuations
# (GS1, GL1 and the four prior ablations of G1v2p; C1v2pT and C1v2pS of C1v2p). One GPU; see README, Training.
#
#   bash scripts/reproduce_cellpfn.sh [first stage]        e.g.  bash scripts/reproduce_cellpfn.sh 04_G1v2p
#
# Each stage starts from its parent stage's final training state (init.state of its config, under runs/cellpfn/). To
# start at the 96k or 100k stages without the earlier ones, put the released training states there first:
#   weights/state_R10K_080000.pt  -> runs/cellpfn/03_baseline_64k-80k_R10K/states/state_080000.pt
#   weights/state_G1v2p_096000.pt -> runs/cellpfn/04_G1v2p/states/state_096000.pt
#   weights/state_C1v2p_096000.pt -> runs/cellpfn/04_C1v2p/states/state_096000.pt
# A stage whose final state exists is skipped; an interrupted stage resumes from its newest state.
set -euo pipefail
cd "$(dirname "$0")/../configs/train/cellpfn"  # config paths are relative to the config files
stages=(01_baseline_0-40k 02_baseline_40k-64k 03_baseline_64k-80k_R10K 04_C0 04_C1v2p 04_G1v2p 04_D1v2p 05_GS1 05_GL1
        05_ablation_study_observation 05_ablation_large_studies 05_ablation_wide_panels 05_ablation_combined
        05_C1v2pT 05_C1v2pS)
finals=(040000 064000 080000 096000 096000 096000 096000 100000 100000 100000 100000 100000 100000 100000 100000)
first=${1:-${stages[0]}}
[[ " ${stages[*]} " == *" $first "* ]] || { echo "unknown stage $first; stages: ${stages[*]}" >&2; exit 2; }
started=0
for i in "${!stages[@]}"; do
  stage=${stages[$i]}
  [[ $stage == "$first" ]] && started=1
  (( started )) || continue
  states=../../../runs/cellpfn/$stage/states
  if [[ -f $states/state_${finals[$i]}.pt ]]; then
    echo "== $stage: done ($states/state_${finals[$i]}.pt)"
    continue
  fi
  newest=$(ls -t "$states"/*.pt 2>/dev/null | head -n 1 || true)
  echo "== $stage${newest:+ (resuming from $newest)}"
  scpfn train --config "$stage.yaml" ${newest:+--resume "$newest"}
done
