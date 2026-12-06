#!/usr/bin/env bash
# lineage-near donor weighting: duplicate the nearest-lineage screen(s) in the k32 shrink
cd /home/redman/laba/vcc
P=~/mambaforge/envs/vcc/bin/python
J="gwps:c+hct116:c+hek293t:c+hepg2:c+rpe1:c+cd4:c+h1:c+hipsci:c+kolf_hipsci:c"
H="gwps:c+hct116:c+hek293t:c+hepg2:c+jurkat:c+rpe1:c+cd4:c+hipsci:c+kolf_hipsci:c"
$P -m src.stage65_agree_shrink lwJ0 "$J" 32 --match-norm gwps_plus2 | tail -1
$P -m src.stage65_agree_shrink lwJ2 "$J+cd4:c" 32 --match-norm gwps_plus2 | tail -1
$P -m src.stage65_agree_shrink lwJ3 "$J+cd4:c+cd4:c" 32 --match-norm gwps_plus2 | tail -1
$P -m src.stage78_scorer_bench data/proc/submission/real_jurkat_k100_le30_s1.0.h5ad 0.30 lwJ0 lwJ2 lwJ3
$P -m src.stage65_agree_shrink lwH0 "$H" 32 --match-norm gwps_plus2 | tail -1
$P -m src.stage65_agree_shrink lwH2 "$H+hipsci:c+kolf_hipsci:c" 32 --match-norm gwps_plus2 | tail -1
$P -m src.stage78_scorer_bench data/proc/submission/real_h1_k100_h1ref.h5ad 0.30 lwH0 lwH2
echo LWDONE
