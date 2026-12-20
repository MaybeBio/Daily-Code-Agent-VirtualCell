for j in RGC_42 RGC_123 RGC_456 RGC_789 RGC_1024 RGC_LOSO_42 RGC_LOSO_123 RGC_LOSO_456 RGC_LOSO_789 RGC_LOSO_1024 MN_42 MN_123 MN_456 MN_789 MN_1024; do
  ds=${j%%_*}; a=${j#*_}; [ -f fmplus2/${ds}_${a}.csv ] && continue
  ${PYTHON:-python} fm_plus_nvrep.py $ds $a > fmplus2_log_${j}.txt 2>&1
done; echo done > fmplus2/ALLDONE
