#!/bin/bash
export PATH=/root/miniconda3/bin:$PATH
cd /root/autodl-tmp/gb || exit 1
SRC=data/cxg/All_-_A_single-cell_transcriptomic_atlas_characterizes_agein.h5ad
bash gb_tissue_one.sh "$SRC" heart tms_heart 15000
bash gb_tissue_one.sh "$SRC" liver tms_liver 15000
echo "== batch3 done"
