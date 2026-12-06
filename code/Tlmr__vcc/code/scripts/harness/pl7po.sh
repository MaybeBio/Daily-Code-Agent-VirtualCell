#!/usr/bin/env bash
cd /home/redman/laba/vcc
P=~/mambaforge/envs/vcc/bin/python
for t in "h1 e7khsh32 e7kpo1 data/proc/submission/real_h1_k100_h1ref.h5ad" "jurkat e10Jsh32 e10Jpo1 data/proc/submission/real_jurkat_k100_le30_s1.0.h5ad" "hepg2 e10Hsh32 e10Hpo1 data/proc/submission/real_hepg2_k100_h2base_e11.h5ad"; do
  set -- $t
  $P -m src.stage83_pds_levers pl7_$1 $2 $1 10 0.7 0 0.2 none 2>&1 | grep -v -i warn
  $P -m src.stage83_pds_levers plpo7_$1 $3 $1 10 0.7 0 0.2 none 2>&1 | grep -v -i warn
  $P -m src.stage78_scorer_bench $4 0.30 $2 pl7_$1 plpo7_$1 2>&1 | grep pds
done
echo PL7PODONE
