ROOT=path/to/EPPT
LOG1P=$ROOT/datasets/bulk_models/bulkformer_weights/ds-spin/cell_data/log1_tpms

for f in "$LOG1P"/bulkformer_ready_log1p_tpm_*.csv; do
  group=$(basename "$f" .csv | sed 's/bulkformer_ready_log1p_tpm_//')
  .venv/bin/python scripts/bulkformer_etl/extract_bulkformer_features.py \
    --expression "$f" \
    --gene-info datasets/bulk_models/bulkformer_files/bulkformer_gene_info.csv \
    --graph datasets/bulk_models/bulkformer_files/G_tcga.pt \
    --graph-weights datasets/bulk_models/bulkformer_files/G_tcga_weight.pt \
    --gene-emb datasets/bulk_models/bulkformer_files/esm2_feature_concat.pt \
    --checkpoint datasets/bulk_models/bulkformer_files/BulkFormer_147M.pt \
    --bulkformer-dir path/to/BulkFormer \
    --output-dir "datasets/bulk_models/bulkformer_cell_line_features_dspin/$group" \
    --save-gene-embeddings --device auto || exit 1
done