#!/bin/bash
export PATH=/root/miniconda3/bin:$PATH
cd /root/autodl-tmp/gb || exit 1
for tag in ts_fat ts_lung ts_muscle tms_all tms_lung tms_spleen; do
  [ -f "work/e1_${tag}_pred.npz" ] && { echo "have $tag"; continue; }
  echo "== eval $tag $(date +%H:%M:%S)"
  python3 uce_eval2.py "work/uce_$tag/${tag}_uce_adata.h5ad" "data/prep/$tag.h5ad" "work/e1_$tag.json" > "logs/${tag}.eval3.log" 2>&1 \
    && echo "   ok" || echo "   !! failed"
done
echo "== evalloop done"
