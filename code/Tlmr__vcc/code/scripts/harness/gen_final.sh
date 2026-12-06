#!/usr/bin/env bash
# gen_final.sh NAME PROFILES SCALE [extra stage11 flags...] -> data/proc/submission/final_NAME.vcc  (contexts D,E,F)
cd /home/redman/laba/vcc
NAME=$1; PROF=$2; SC=$3; shift 3
L=logs/genf_$NAME.log
VCC_RAW=data/raw/final ~/mambaforge/envs/vcc/bin/python -m src.stage11_challenge --contexts D,E,F --cells 400 \
    --profiles $PROF --profile-scale $SC --dispersion 0.0 "$@" --out data/proc/submission/f_$NAME > $L 2>&1 \
  && ~/mambaforge/envs/vcc/bin/vcc prep -i data/proc/submission/f_$NAME/vcc_pred_val.h5ad -g data/raw/final/gene_names.csv \
       --perts data/raw/final/pert_counts.csv --contexts D,E,F -o data/proc/submission/final_$NAME.vcc >> $L 2>&1 \
  && { [ -n "$KEEP" ] || rm -rf data/proc/submission/f_$NAME; } && echo "GENDONE $NAME" || echo "GENFAIL $NAME"
