#!/bin/bash
export PATH=/root/miniconda3/bin:$PATH
cd /root/autodl-tmp/gb || exit 1
SRC=data/cxg/All_-_A_single-cell_transcriptomic_atlas_characterizes_agein.h5ad
bash gb_tissue_one.sh "$SRC" "limb muscle" tms_muscle2 15000
bash gb_tissue_one.sh "$SRC" kidney tms_kidney 15000
bash gb_tissue_one.sh "$SRC" brain tms_brain 15000
bash gb_tissue_one.sh "$SRC" heart tms_heart 15000
bash gb_tissue_one.sh "$SRC" liver tms_liver 15000
bash gb_tissue_one.sh "$SRC" lung tms_lung2 15000
echo "== tissue batch2 done"
