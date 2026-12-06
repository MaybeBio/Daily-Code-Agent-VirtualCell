#!/usr/bin/env bash
# Worked example on real data: download two public CELLxGENE datasets of the human ovary (about 360 MB), then let
# CellPFN label the query cells of one study from 1, 10 or 100 labelled cells per class of another study.
# Run from the repository root after downloading the CellPFN weights to weights/cellpfn.safetensors.
set -euo pipefail
mkdir -p data
for version in f97b9d99-ca1c-4016-be0d-8d7b948c52fa 3c4f2588-d668-46ae-b813-40e446ec23fd; do
  [ -s "data/${version}.h5ad" ] || curl -L --fail -o "data/${version}.h5ad" \
    "https://datasets.cellxgene.cziscience.com/${version}.h5ad"
done
scpfn evaluate --config configs/eval/example_ovary.yaml
