#!/bin/bash
export PATH=/root/miniconda3/bin:$PATH
cd /root/autodl-tmp/gb || exit 1
for f in work/ext_*.json; do
  tag=$(basename "$f" | sed 's/^ext_//; s/\.json$//')
  case "$tag" in *_ci) continue;; esac
  python3 gb_ext_ci.py "$f" "data/prep/$tag.h5ad" || echo "!! $tag"
done
