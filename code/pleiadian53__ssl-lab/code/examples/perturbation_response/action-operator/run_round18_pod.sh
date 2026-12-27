#!/usr/bin/env bash
# Round 18 — does letting a cell's outcome vary generate better populations, and which kind of variation?
# The protocol is the docstring of action-operator/10_score_round18.py; this script produces everything
# that scorer reads.
#
# Four arms (09_train_stochastic.py), each on four encoders, three seeds: 48 trainings.
#   det   z -> A_p z + b_p                     the affine map, round 16's aff, the control
#   blur  + a draw from N(0, L_p L_p^T + diag) a convolution: it can widen a population, never split one
#   coef  each cell draws its own matrix       a continuum of response strengths
#   mix   responds with probability pi_p       the responder and non-responder split, by construction
# Encoders: jepa (frozen norman_stage_a), joint (round 12), random (round 13, encoder rate 1e-3),
# v2p (Geneformer V2-104M gene mean projected to 256, a precomputed store).
#
# Per run, read through the encoder's own decoder (copied into the run):
#   06_eval_effect_size.py   Δr                                     effect_size.json (as round 16)
#   19_score_interaction.py  profiles, e_p, own-control prediction  interaction_/profiles_transition
#   10_eval_calibration.py   population quality and calibration     calibration_transition.json
# The primary endpoint is the joint energy distance from the last of these, minus each pair's real-cell
# floor from output/population_references.json. That file is the round's floor, so the preflight checks it
# exists and was computed at 200 cells and the top 20 genes (gate c); 28_population_references.py writes it.
# Gate (d) needs round 16's norman_r16_aff_{encoder}_s{seed} runs, which det must reproduce.
#
# No arm here is a field, so there is no Euler-step check and no second readout pass. Round 16's affine
# breakdown is reused as published (norman_r16_affine_breakdown), not recomputed.
#
# One pod job, in order:
#   preflight  every input on the volume, md5s, the store, the floor's settings, CUDA
#   0. smoke   the whole round at tiny settings (seed 0, 2,000 cells, 1 epoch of 5 steps) in a separate
#              output directory whose inputs are symlinks to the real ones, then the scorer with --smoke;
#              any failure stops the job
#   1. full    48 trainings and their readouts
#   2. score   10_score_round18.py -> $OUT/round18_compare.json
#
# Usage (on the pod, from the repo root):
#   bash examples/perturbation_response/action-operator/run_round18_pod.sh
#   ONLY_SMOKE=1 bash ...          stop after the smoke
# Local test of the smoke on the encoders present locally (bash 3.2 works):
#   LOCAL=1 ONLY_SMOKE=1 ENCODERS=jepa VOL=<scratch> OUT=output DATA=data DEV=cpu bash ...

set -uo pipefail

VOL="${VOL:-/runpod-volume/ssl-lab}"
DATA="${DATA:-$VOL/data}"
OUT="${OUT:-$VOL/output}"
LOCAL="${LOCAL:-0}"
DEV="${DEV:-cuda}"
EP=examples/perturbation_response
AO=$EP/action-operator
DE_MD5="${DE_MD5:-9844c2c25d2903872e1c0a92c722f105}"
STAGE_A_MD5_PREFIX=38f51067
SMOKE_ROOT="${SMOKE_ROOT:-$VOL/smoke_r18}"
SMOKE="$SMOKE_ROOT/output"
ONLY_SMOKE="${ONLY_SMOKE:-0}"
ARMS="det blur coef mix"
ENCODERS="${ENCODERS:-jepa joint random v2p}"     # local tests only; the protocol uses all four
STORE=geneformer_full/stores_p256/V2-104M_cell
REFERENCES=population_references.json
FLOOR_N=200
FLOOR_TOP_K=20

md5of() { if command -v md5sum >/dev/null 2>&1; then md5sum "$1" 2>/dev/null | cut -d' ' -f1; else md5 -q "$1" 2>/dev/null; fi; }

# Functions rather than associative arrays, so the script also runs under the bash 3.2 macOS ships.
latents_of() {   # $1 = encoder, $2 = seed, $3 = output root -> the trainer's latent flag
  case "$1" in
    jepa) echo "--encoder $3/norman_stage_a/checkpoints/encoder.pt" ;;
    joint) echo "--encoder $3/norman_r12_joint_s$2/checkpoints/encoder.pt" ;;
    random) echo "--encoder $3/norman_r13_random_lr3_s$2/checkpoints/encoder.pt" ;;
    v2p) echo "--latents $3/$STORE" ;;
  esac
}
decoder_of() {   # $1 = encoder, $2 = seed -> the run holding the encoder's decoder
  case "$1" in
    jepa) echo "norman_r11_dec_hvg_s$2" ;; joint) echo "norman_r12_joint_s$2" ;;
    random) echo "norman_r13_random_lr3_s$2" ;; v2p) echo "norman_gf_dec_v2_cell_p_s$2" ;;
  esac
}
inputs_of() {    # $1 = seed -> every input run this round reads for that seed (directories)
  local s=$1 e dirs=""
  for e in $ENCODERS; do
    dirs="$dirs $(decoder_of $e $s) norman_r16_aff_${e}_s$s"
    case "$e" in joint) dirs="$dirs norman_r12_joint_s$s" ;; random) dirs="$dirs norman_r13_random_lr3_s$s" ;; esac
  done
  echo "$dirs norman_r11_vae_hvg_s$s"
}

# ---- preflight ------------------------------------------------------------------------------ #
fail=0
if [ "$LOCAL" != "1" ]; then
  python -c "import torch; assert torch.cuda.is_available(); print('cuda:', torch.cuda.get_device_name(0))" || { echo "FATAL: no CUDA"; fail=1; }
fi
[ "$(md5of "$DATA/norman2019/de_genes.json")" = "$DE_MD5" ] || { echo "FATAL: de_genes md5"; fail=1; }
m=$(md5of "$OUT/norman_stage_a/checkpoints/encoder.pt"); [ "${m:0:8}" = "$STAGE_A_MD5_PREFIX" ] || { echo "FATAL: norman_stage_a encoder md5 ${m:0:8}"; fail=1; }

# The round's floor. Without it the primary endpoint cannot be computed at all, so this is checked before
# anything is trained rather than discovered by the scorer two GPU-hours later.
if [ ! -f "$OUT/$REFERENCES" ]; then
  # Build it rather than stop. It costs a couple of minutes, it needs nothing but the data cache, and it
  # is deterministic at a fixed seed, so a volume that has never held it is not a reason to abandon the
  # round. The settings are written out rather than left to the script's defaults, because the check
  # below compares against them and a default that moved would make the primary endpoint incomparable.
  echo "building the real-cell floor: $OUT/$REFERENCES"
  python $EP/28_population_references.py --data-dir "$DATA" --n "$FLOOR_N" --top-k "$FLOOR_TOP_K" \
    --seed 0 --out "$OUT/$REFERENCES" || { echo "FATAL: could not build $OUT/$REFERENCES"; fail=1; }
fi
if [ ! -f "$OUT/$REFERENCES" ]; then
  fail=1
else
  python - "$OUT/$REFERENCES" "$FLOOR_N" "$FLOOR_TOP_K" <<'PY' || fail=1
import json, sys
s = json.loads(open(sys.argv[1]).read())["settings"]
if (s["n"], s["top_k"]) != (int(sys.argv[2]), int(sys.argv[3])):
    sys.exit(f"FATAL: the floor used n={s['n']}, top_k={s['top_k']}, not {sys.argv[2]}/{sys.argv[3]}; "
             "the primary endpoint subtracts it from the generated populations, so they must match")
print(f"floor OK: n={s['n']}, top_k={s['top_k']}")
PY
fi

need=(norman_additive/reports/effect_size_additive.json)
for s in 0 1 2; do
  for e in $ENCODERS; do
    d=$(decoder_of $e $s)
    # Round 16's aff run is gate (d): det has to reproduce it, so a missing one is fatal.
    need+=("$d/checkpoints/count_decoder.pt" "norman_r16_aff_${e}_s$s/reports/effect_size.json")
    case "$e" in joint|random) need+=("$d/checkpoints/encoder.pt") ;; esac
  done
done
# The conditioned NB-VAE is context for the write-up, not a gate, and its calibration report is named
# after the sampling depth it was scored at. A warning rather than a stop: 48 trainings should not be
# blocked by a reference that is only re-read.
for s in 0 1 2; do
  ls "$OUT/norman_r11_vae_hvg_s$s"/reports/calibration_vae_*.json >/dev/null 2>&1 \
    || echo "WARNING: no calibration report for the cVAE reference norman_r11_vae_hvg_s$s"
done
for f in "${need[@]}"; do [ -f "$OUT/$f" ] || { echo "FATAL: missing $OUT/$f"; fail=1; }; done
in_v2p=0; case " $ENCODERS " in *" v2p "*) in_v2p=1 ;; esac
if [ "$in_v2p" = 1 ]; then
  [ -f "$OUT/$STORE/manifest.json" ] || { echo "FATAL: missing store $OUT/$STORE"; fail=1; }
fi
[ "$fail" -eq 1 ] && { echo "PREFLIGHT FAILED; nothing was run."; exit 1; }
if [ "$in_v2p" = 1 ]; then
  python - "$DATA/norman2019" "$OUT/$STORE" <<'PY' || { echo "PREFLIGHT FAILED: the store does not load or match its manifest"; exit 1; }
import sys
from ssllab.data.perturbseq import cache_fingerprint_from_dir
from ssllab.embeddings import load_store
s = load_store(sys.argv[2], expect_fingerprint=cache_fingerprint_from_dir(sys.argv[1]), verify_content=True)
print("store ok", sys.argv[2], s.n, s.width)
PY
fi
# Every arm must be loadable by the shared checkpoint path before any training is paid for: a readout
# script that cannot rebuild an arm fails only after its run has finished.
python - <<'PY' || { echo "PREFLIGHT FAILED: an arm does not round-trip through load_transition"; exit 1; }
import tempfile, torch
from pathlib import Path
from ssllab.generative.perturb import load_transition
from ssllab.generative.stochastic_transition import STOCHASTIC_ARMS, build_stochastic_transition
pg = torch.zeros(6, 10); pg[torch.arange(6), torch.arange(6) % 10] = 1.0
with tempfile.TemporaryDirectory() as d:
    for arm in STOCHASTIC_ARMS:
        m = build_stochastic_transition(arm, pg, dim=16)
        p = Path(d) / "transition.pt"
        torch.save({"model": m.state_dict(), "arm": arm, "dim": 16, "n_perts": 6, "pert_gene": pg,
                    "mean": torch.zeros(16), "std": torch.ones(16), "ctrl_pool": torch.randn(32, 16),
                    "latent_source": {"kind": "preflight"},
                    "recipe": {"arm": arm, "num_generators": 16, "gene_dim": 64, "cond_dim": 128,
                               "compose": "additive", "hidden": 256, "rank": 8}}, p)
        load_transition(p, "cpu")["model"].pushforward(torch.randn(8, 16), torch.tensor([1]))
print("all four arms load through load_transition")
PY
echo "preflight OK"

run_parallel() {   # runs the given commands, at most PARALLEL at a time
  # Counts the jobs still running instead of trusting `wait -n`; `jobs -rp` and `sleep` work in bash 3.2.
  for job in "$@"; do
    while [ "$(jobs -rp | wc -l)" -ge "$PARALLEL" ]; do sleep 2; done
    eval "$job" &
  done
  wait
}

arm_run() {   # $1 = arm, $2 = encoder, $3 = seed: train, then the three readouts
  local exp="norman_r18_$1_$2_s$3"
  python $AO/09_train_stochastic.py --arm "$1" --experiment "$exp" $(latents_of $2 $3 "$O") --output-root "$O" \
    --data-dir "$DATA" --seed "$3" --epochs "$EPOCHS" --steps-per-epoch "$STEPS" ${limit_flag[@]+"${limit_flag[@]}"} --device "$DEV" \
    > "$LOGS/train_$exp.log" 2>&1 || { echo "TRAIN FAILED: $exp"; return; }
  cp "$O/$(decoder_of $2 $3)/checkpoints/count_decoder.pt" "$O/$exp/checkpoints/count_decoder.pt"
  python $EP/06_eval_effect_size.py --experiment "$exp" --split combo --stage-b transition \
    --report-name effect_size --output-root "$O" --data-dir "$DATA" --device "$DEV" \
    > "$LOGS/eff_$exp.log" 2>&1 || { echo "EFFECT FAILED: $exp"; return; }
  python $EP/19_score_interaction.py --experiment "$exp" --kind transition \
    --output-root "$O" --data-dir "$DATA" --device "$DEV" > "$LOGS/int_$exp.log" 2>&1 || echo "19 FAILED: $exp"
  python $EP/10_eval_calibration.py --experiment "$exp" --split combo --stage-b transition \
    --report-name calibration_transition --output-root "$O" --data-dir "$DATA" --device "$DEV" \
    > "$LOGS/pop_$exp.log" 2>&1 || echo "POP FAILED: $exp"
  echo "done $exp"
}

round18() {   # everything under the current O, SEEDS, EPOCHS, STEPS, LIMIT, PARALLEL
  LOGS="$O/round18_logs"; mkdir -p "$LOGS"
  limit_flag=(); [ -n "$LIMIT" ] && limit_flag=(--limit "$LIMIT")
  local jobs=() s a e
  for s in $SEEDS; do
    for e in $ENCODERS; do for a in $ARMS; do jobs+=("arm_run $a $e $s"); done; done
  done
  run_parallel "${jobs[@]}"
}

# ---- 0. smoke ------------------------------------------------------------------------------ #
echo "==== 0. smoke ===="
rm -rf "$SMOKE_ROOT"; mkdir -p "$SMOKE"
links="norman_stage_a norman_additive geneformer_full norman_r16_affine_breakdown $(inputs_of 0)"
for d in $links; do
  [ -e "$SMOKE/$d" ] || { [ -e "$OUT/$d" ] && ln -s "$(cd "$OUT/$d" && pwd)" "$SMOKE/$d"; }
done
[ -e "$SMOKE/$REFERENCES" ] || ln -s "$(cd "$(dirname "$OUT/$REFERENCES")" && pwd)/$REFERENCES" "$SMOKE/$REFERENCES"
O="$SMOKE" SEEDS=0 EPOCHS=1 STEPS=5 LIMIT=2000 PARALLEL="${SMOKE_PARALLEL:-4}"
round18 > "$SMOKE_ROOT/round18.out" 2>&1
enc_flags=(--encoders $ENCODERS)
python $AO/10_score_round18.py --output-root "$SMOKE" --seeds 0 "${enc_flags[@]}" --smoke --n-boot 500 \
  --out "$SMOKE_ROOT/round18_smoke.json" > "$SMOKE_ROOT/score.out" 2>&1 || echo "SMOKE: scorer FAILED"
bad=$(grep -lE "FAILED|Traceback" "$SMOKE_ROOT"/*.out "$SMOKE"/round18_logs/*.log 2>/dev/null)
if [ -n "$bad" ] || [ ! -f "$SMOKE_ROOT/round18_smoke.json" ]; then
  echo "SMOKE FAILED; nothing full was run. Problem files:"; echo "$bad"; exit 1
fi
echo "smoke passed"
[ "$ONLY_SMOKE" = "1" ] && { echo "ONLY_SMOKE=1: stopping after the smoke"; exit 0; }

# ---- 1. full ------------------------------------------------------------------------------- #
echo "==== 1. round 18 ===="
O="$OUT" SEEDS="0 1 2" EPOCHS=60 STEPS=100 LIMIT="" PARALLEL="${PARALLEL:-4}"
round18

# ---- 2. score ------------------------------------------------------------------------------ #
echo "==== 2. scoring ===="
python $AO/10_score_round18.py --output-root "$OUT" --out "$OUT/round18_compare.json" \
  > "$OUT/round18_logs/score.log" 2>&1 || echo "SCORER FAILED"
head -40 "$OUT/round18_logs/score.log"
echo "done. fetch: $OUT/round18_compare.json, $OUT/round18_logs, and the reports/ of norman_r18_*"
