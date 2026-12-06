#!/bin/sh
# Downloads everything the scripts need (about 16 GB) next to this repo's scripts folder. Run from the repo root.
set -e
hf download google/cellgemma-e4b --revision 6212145e0131d3744171739ea5232afc6aaa7c76 --local-dir model-original
python -m mlx_lm convert --hf-path model-original --mlx-path model-8bit -q --q-bits 8
mkdir -p data
curl -L https://ndownloader.figshare.com/files/35773070 -o data/K562_essential_raw_bulk_01.h5ad
echo "80de95e54fcbca0e0537d569b43ec92fde6bd0482801505504baebe3118dcadf  data/K562_essential_raw_bulk_01.h5ad" | shasum -a 256 -c -
B=https://storage.googleapis.com/arc-institute-virtual-cell-atlas/virtual-cell-challenge/2025
for f in train/pert_counts_Training validation/pert_counts_Validation test/pert_counts_Test; do curl -L "$B/$f.csv" -o "data/$(basename $f).csv"; done
