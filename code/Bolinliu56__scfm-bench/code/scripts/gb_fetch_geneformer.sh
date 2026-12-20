#!/bin/bash
# Fetch Geneformer V2-316M files with plain curl (hf_hub crashed on a decompression bug).
set -u
BASE="https://hf-mirror.com/ctheodoris/Geneformer/resolve/main"
OUT=/root/autodl-tmp/gb/models/geneformer
mkdir -p "$OUT"
files=(
  "Geneformer-V2-316M/config.json"
  "Geneformer-V2-316M/model.safetensors"
  "Geneformer-V2-316M/tokenizer.json"
  "Geneformer-V2-316M/tokenizer_config.json"
  "Geneformer-V2-316M/special_tokens_map.json"
  "geneformer/token_dictionary_gc104M.pkl"
  "geneformer/gene_median_dictionary_gc104M.pkl"
  "geneformer/gene_name_id_dict_gc104M.pkl"
  "geneformer/ensembl_mapping_dict_gc104M.pkl"
)
for f in "${files[@]}"; do
  mkdir -p "$OUT/$(dirname "$f")"
  want=$(curl -sI -L --max-time 40 "$BASE/$f" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v}')
  have=$(stat -c %s "$OUT/$f" 2>/dev/null || echo 0)
  echo "$f want=$want have=$have"
  if [ -n "${want:-}" ] && [ "$want" = "$have" ]; then echo "  ok"; continue; fi
  curl -sL --retry 5 --retry-delay 3 --max-time 3600 -C - -o "$OUT/$f" "$BASE/$f"
  now=$(stat -c %s "$OUT/$f" 2>/dev/null || echo 0)
  echo "  -> $now"
done
echo "== listing"
find "$OUT" -type f -printf "%10s  %p\n" | sort -k2
