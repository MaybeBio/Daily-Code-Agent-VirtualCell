#!/bin/bash
export PATH=/root/miniconda3/bin:$PATH
cd /root/autodl-tmp/gb || exit 1
for pat in gb_subset_tissue gb_eval_ext uce_eval2 "bash ./gb_tissue_batch2" "bash ./gb_ext_batch" "bash gb_tissue_one"; do
  pkill -9 -f "$pat" 2>/dev/null
done
sleep 2
echo "== survivors:"
pgrep -a python3 | head -5
