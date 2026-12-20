#!/usr/bin/env bash
# Downloads the public raw data and builds the four .h5ad files the experiments read.
# Run from code/:   bash data/download_data.sh [merfish] [mouse3] [xenium] [cosmx]   (no argument = all)
#
#   data/merfish_Zhuang-ABCA-4.h5ad            MERFISH mouse brain, 162,578 cells x 1,122 genes, 3 slices   (main dataset)
#   data/merfish_Zhuang-ABCA-3_matched.h5ad    second mouse, 3 slices matched to the ABCA-4 slices           (Q8 only)
#   data/Xenium_BreastCancer_Rep1_processed.h5ad  Xenium human breast cancer, 164,075 cells x 313 genes
#   data/CosMx_Lung9Rep1_rawfix.h5ad           CosMx human lung cancer, 90,299 cells x 980 genes
#
# Sizes of the raw downloads: MERFISH ~0.1 GB, second mouse ~1.1 GB, Xenium ~0.2 GB, CosMx ~1.1 GB.
set -euo pipefail
cd "$(dirname "$0")/.."            # code/
mkdir -p data/raw
WANT=${*:-merfish mouse3 xenium cosmx}
ALLEN=https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com

for d in $WANT; do case $d in
merfish)
  # Allen Brain Cell Atlas, Zhuang-ABCA-4 (Yao et al. 2023 / Zhuang lab). prep_merfish.py downloads the raw
  # counts + cell metadata from the public Allen S3 bucket and keeps raw counts, labels and x/y in micrometres.
  [ -f data/merfish_Zhuang-ABCA-4.h5ad ] || python data/prep_merfish.py --dataset Zhuang-ABCA-4
  ;;
mouse3)
  # Second mouse (Zhuang-ABCA-3): the three slices whose cell-class mix best matches the three ABCA-4 slices
  curl -sSL -C - -o data/raw/Zhuang-ABCA-3-raw.h5ad  $ALLEN/expression_matrices/Zhuang-ABCA-3/20230830/Zhuang-ABCA-3-raw.h5ad
  curl -sSL -C - -o data/raw/Zhuang-ABCA-3-meta.csv  $ALLEN/metadata/Zhuang-ABCA-3/20241115/views/cell_metadata_with_cluster_annotation.csv
  python data/prep_mouse2.py --raw data/raw/Zhuang-ABCA-3-raw.h5ad --meta data/raw/Zhuang-ABCA-3-meta.csv \
      --ref data/merfish_Zhuang-ABCA-4.h5ad --out data/merfish_Zhuang-ABCA-3_matched.h5ad
  ;;
xenium)
  # 10x Genomics "FFPE Human Breast using the Entire Sample Area" Rep1 (Janesick et al. 2023), public on
  # https://www.10xgenomics.com/datasets . Only two files of the output bundle are needed.
  X=https://cf.10xgenomics.com/samples/xenium/1.0.1/Xenium_FFPE_Human_Breast_Cancer_Rep1
  curl -sSL -C - -o data/raw/cell_feature_matrix.h5 $X/Xenium_FFPE_Human_Breast_Cancer_Rep1_cell_feature_matrix.h5
  curl -sSL -C - -o data/raw/cells.csv.gz          $X/Xenium_FFPE_Human_Breast_Cancer_Rep1_cells.csv.gz
  gunzip -kf data/raw/cells.csv.gz
  echo "Xenium raw files in data/raw/. Now run data/preprocess_xenium.ipynb (upload these two files when it asks)"
  echo "and put its output Xenium_BreastCancer_Rep1_processed.h5ad into data/."
  ;;
cosmx)
  # NanoString CosMx SMI NSCLC, Lung9_Rep1 (He et al. 2022), public "flat files" bundle
  curl -sSL -C - -o data/raw/Lung9_Rep1.tar.gz \
      "https://nanostring-public-share.s3.us-west-2.amazonaws.com/SMI-Compressed/Lung9_Rep1/Lung9_Rep1+SMI+Flat+data.tar.gz"
  tar -xzf data/raw/Lung9_Rep1.tar.gz -C data/raw
  echo "CosMx raw files in data/raw/. Now run data/preprocess_cosmx.ipynb, which writes data/CosMx_Lung9Rep1_processed.h5ad,"
  echo "then:  python data/fix_cosmx_counts.py --h5ad data/CosMx_Lung9Rep1_processed.h5ad --out data/CosMx_Lung9Rep1_rawfix.h5ad"
  ;;
*) echo "unknown dataset: $d"; exit 1;;
esac; done
