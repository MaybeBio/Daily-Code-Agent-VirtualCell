#!/bin/bash
# Run UCE on one h5ad and then score the embedding against PCA / random projection.
# usage: gb_run_uce.sh <input.h5ad> <species: human|mouse|pig> <tag> [sample_size]
set -eu
export PATH=/root/miniconda3/bin:$PATH
IN=$(readlink -f "$1"); SP=${2:-mouse}; TAG=${3:-test}; SS=${4:-1024}
ROOT=/root/autodl-tmp/gb
MODEL=$ROOT/models/UCE
CODE=$ROOT/models/UCE-main
OUT=$ROOT/work/uce_$TAG
mkdir -p "$OUT" "$ROOT/work"
export PYTHONPATH=$CODE

echo "== input: $IN ($(stat -c %s "$IN") bytes) species=$SP tag=$TAG"
python3 -u "$CODE/eval_single_anndata.py" \
  --adata_path "$IN" --dir "$OUT/" --species "$SP" \
  --model_loc "$MODEL/4layer_model.torch" --batch_size 8 \
  --pad_length 1536 --sample_size "$SS" \
  --spec_chrom_csv_path "$MODEL/species_chrom.csv" \
  --token_file "$MODEL/all_tokens.torch" \
  --protein_embeddings_dir "$MODEL/protein_embeddings/" \
  --offset_pkl_path "$MODEL/species_offsets.pkl"
echo "== outputs:"
ls -lh "$OUT" | tail -5
