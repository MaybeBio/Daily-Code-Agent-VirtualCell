#!/usr/bin/env bash
# gen.sh NAME PROFILES SCALE [extra stage11 flags...]  -> data/proc/submission/val_NAME.vcc
cd /home/redman/laba/vcc
NAME=$1; PROF=$2; SC=$3; shift 3
L=logs/gen_$NAME.log
~/mambaforge/envs/vcc/bin/python -m src.stage11_challenge --contexts A,B,C --cells 400 \
    --profiles $PROF --profile-scale $SC --dispersion 0.0 "$@" --out data/proc/submission/$NAME > $L 2>&1 \
  && ~/mambaforge/envs/vcc/bin/vcc prep -i data/proc/submission/$NAME/vcc_pred_val.h5ad -g data/raw/gene_names.csv \
       --perts data/raw/pert_counts.csv -o data/proc/submission/val_$NAME.vcc >> $L 2>&1 \
  && rm -rf data/proc/submission/$NAME && echo "GENDONE $NAME" || echo "GENFAIL $NAME"
