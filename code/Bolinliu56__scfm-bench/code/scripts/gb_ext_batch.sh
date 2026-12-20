#!/bin/bash
# Score every finished dataset against curated cell_type labels (independent of PCA).
set -u
export PATH=/root/miniconda3/bin:$PATH
cd /root/autodl-tmp/gb || exit 1
TAGS=${*:-ts_spleen ts_fat ts_lung ts_muscle tms_marrow tms_lung tms_all tms_spleen}
for TAG in $TAGS; do
  UCE=work/uce_$TAG/${TAG}_uce_adata.h5ad
  PREP=data/prep/$TAG.h5ad
  [ -f "$UCE" ] && [ -f "$PREP" ] || { echo "skip $TAG"; continue; }
  [ -f "work/ext_$TAG.json" ] && { echo "have $TAG"; continue; }
  echo "== ext $TAG $(date +%H:%M:%S)"
  python3 gb_eval_ext.py "$UCE" "$PREP" "work/ext_$TAG.json" > "logs/${TAG}.ext.log" 2>&1 \
    && echo "   ok $TAG $(tail -3 logs/${TAG}.ext.log | head -1)" || echo "!! ext failed $TAG"
done
echo "== ext batch done"
