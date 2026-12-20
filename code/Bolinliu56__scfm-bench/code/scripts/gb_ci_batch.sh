#!/bin/bash
# Bootstrap CIs (donor-clustered) for every dataset that has per-cell predictions.
export PATH=/root/miniconda3/bin:$PATH
cd /root/autodl-tmp/gb || exit 1
for npz in work/e1_*_pred.npz; do
  [ -f "$npz" ] || continue
  tag=$(basename "$npz" | sed 's/^e1_//; s/_pred.npz$//')
  case "$tag" in *_pred*) continue;; esac
  [ -f "work/e1_${tag}_pred.ci.json" ] && continue
  prep=data/prep/$tag.h5ad
  [ -f "$prep" ] || prep=""
  echo "== ci $tag $(date +%H:%M:%S)"
  python3 gb_ci.py "$npz" $prep 300 > "logs/${tag}.ci2.log" 2>&1 && echo "   ok" || echo "   !! failed"
done
echo "== ci batch done"
