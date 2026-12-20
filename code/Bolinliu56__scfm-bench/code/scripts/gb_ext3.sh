#!/bin/bash
export PATH=/root/miniconda3/bin:$PATH
cd /root/autodl-tmp/gb || exit 1
for tag in tms_spleen; do
  [ -f "work/ext_$tag.json" ] && continue
  python3 gb_eval_ext.py "work/uce_$tag/${tag}_uce_adata.h5ad" "data/prep/$tag.h5ad" "work/ext_$tag.json" > "logs/$tag.ext.log" 2>&1 \
    && echo "ok $tag" || echo "!! $tag"
done
python3 gb_ext_ci.py work/ext_tms_spleen.json data/prep/tms_spleen.h5ad 2>/dev/null
