#!/bin/bash
# Fetch the geneformer python package + V2-104M weights from the HF mirror (curl, resumable).
set -u
cd /root/autodl-tmp/gb/models || exit 1
mkdir -p geneformer_pkg Geneformer-V2-104M
B=https://hf-mirror.com/ctheodoris/Geneformer/resolve/main
for f in geneformer/__init__.py geneformer/emb_extractor.py geneformer/tokenizer.py geneformer/in_silico_perturber.py \
         geneformer/perturber_utils.py geneformer/collator_for_classification.py geneformer/classifier.py \
         geneformer/classifier_utils.py geneformer/mtl_classifier.py geneformer/ensembl_mapping_dict_gc104M.pkl; do
  out="geneformer_pkg/$(basename "$f")"
  [ -s "$out" ] && continue
  curl -sL --max-time 300 -o "$out" "$B/$f" && echo "ok $(stat -c %s "$out") $f"
done
for f in model.safetensors config.json; do
  out="Geneformer-V2-104M/$f"
  [ -s "$out" ] && continue
  curl -sL --max-time 1800 -o "$out" "$B/Geneformer-V2-104M/$f" && echo "ok $(stat -c %s "$out") $f"
done
echo "== geneformer assets done"; ls -l geneformer_pkg Geneformer-V2-104M | awk '{print $5, $9}'
