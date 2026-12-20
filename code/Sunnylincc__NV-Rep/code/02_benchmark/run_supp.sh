#!/bin/bash
cd "$(dirname "$0")"
jobs="RGC_42 RGC_123 RGC_456 RGC_789 RGC_1024 RGC_LOSO_42 RGC_LOSO_123 RGC_LOSO_456 RGC_LOSO_789 RGC_LOSO_1024 MN_42 MN_123 MN_456 MN_789 MN_1024"
echo $jobs | tr ' ' '\n' | xargs -P ${NJOBS:-3} -I{} bash -c 'j={}; ds=${j%%_*}; a=${j#*_}; [ -f supp/${ds}_${a}_metrics.csv ] || ${PYTHON:-python} supp_benchmark.py $ds $a > supp/log_${j}.txt 2>&1'
echo DONE > supp/ALLDONE
