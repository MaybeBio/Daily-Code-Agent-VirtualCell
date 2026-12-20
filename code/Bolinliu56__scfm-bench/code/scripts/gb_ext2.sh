#!/bin/bash
export PATH=/root/miniconda3/bin:$PATH
cd /root/autodl-tmp/gb || exit 1
for tag in tms_heart tms_kidney tms_liver tms_muscle2; do
  [ -f "work/ext_$tag.json" ] && { echo "have $tag"; continue; }
  echo "== ext2 $tag $(date +%H:%M:%S)"
  python3 gb_eval_ext.py "work/uce_$tag/${tag}_uce_adata.h5ad" "data/prep/$tag.h5ad" "work/ext_$tag.json" > "logs/$tag.ext.log" 2>&1 \
    && echo "   ok" || echo "   !! failed"
done
echo "== ext2 done"
