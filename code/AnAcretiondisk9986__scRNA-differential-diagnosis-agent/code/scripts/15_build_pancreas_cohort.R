# ============================================================
# 15_build_pancreas_cohort.R
# Build Cohort 2 (Human Pancreas — Baron et al. 2016, Cell Systems,
# GSE84133, 4 human donors, ~8,569 cells) for the Multi-Tissue
# Blinded Stress-Test Benchmark (benchmark_v2).
#
# Conditions:
#   1) clean             (all expert-annotated cell types with >= 25 cells)
#   2) top5_dropout      (true dropout masking Top-5 log2FC markers in input + lookup)
#   3) in_silico_doublet (8 real UMI-summed mutually exclusive lineage doublet pairs)
#   4) noise_control     (high-ribo/low-complexity stress artifact, pan-mixture, random bg)
# ============================================================
proj_lib <- "D:/探索/r_lib"
if (dir.exists(proj_lib)) .libPaths(c(proj_lib, .libPaths()))

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(jsonlite)
})
options(Seurat.warn.v5 = FALSE)
set.seed(2026)

base      <- "D:/探索"
data_dir  <- file.path(base, "data", "Pancreas_Baron_GSE84133")
res_dir   <- file.path(base, "results")
out_dir   <- file.path(base, "benchmark_v2", "cohorts", "pancreas_baron")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

rds_cache <- file.path(res_dir, "pancreas_baron_seurat.rds")
if (file.exists(rds_cache)) {
  cat("[1/6] Loading cached Baron Human Pancreas Seurat RDS...\n")
  pan <- readRDS(rds_cache)
  meta_all <- data.table(cell = colnames(pan), donor = pan$donor, assigned_cluster = as.character(pan$assigned_cluster))
  writeLines(toupper(rownames(pan)), file.path(out_dir, "dataset_genes.txt"))
} else {
  cat("[1/6] Reading 4 Baron Human Pancreas donor CSV.GZ matrices...\n")
  gz_files <- sort(list.files(data_dir, pattern = "human[1-4]_umifm_counts\\.csv\\.gz$", full.names = TRUE))
  if (length(gz_files) < 1) stop("No Baron human CSV.GZ files found in ", data_dir)
  cat("  Donor files found:", length(gz_files), "\n")

  mat_list  <- list()
  meta_list <- list()
  for (f in gz_files) {
    donor <- sub(".*_(human[1-4])_.*", "\\1", basename(f))
    cat("  Loading", basename(f), "...\n")
    dt <- fread(f, showProgress = FALSE)
    barcodes <- paste0(donor, "_", dt[[1]])
    clusters <- as.character(dt$assigned_cluster)
    gene_cols <- names(dt)[4:ncol(dt)]
    m_dense <- as.matrix(dt[, ..gene_cols])
    storage.mode(m_dense) <- "numeric"
    m_sp <- Matrix::Matrix(t(m_dense), sparse = TRUE)
    rownames(m_sp) <- gene_cols
    colnames(m_sp) <- barcodes
    mat_list[[donor]] <- m_sp
    meta_list[[donor]] <- data.table(cell = barcodes, donor = donor, assigned_cluster = clusters)
    rm(dt, m_dense); invisible(gc())
  }

  common_genes <- Reduce(intersect, lapply(mat_list, rownames))
  counts_all <- do.call(cbind, lapply(mat_list, function(m) m[common_genes, , drop = FALSE]))
  meta_all   <- rbindlist(meta_list)
  rm(mat_list, meta_list); invisible(gc())

  cat("  Combined Pancreas raw matrix:", nrow(counts_all), "genes x", ncol(counts_all), "cells\n")
  print(meta_all[, .N, by = assigned_cluster][order(-N)])

  keep_g <- Matrix::rowSums(counts_all > 0) >= 3
  counts_mat <- counts_all[keep_g, , drop = FALSE]
  rm(counts_all); invisible(gc())

  pan <- CreateSeuratObject(counts = counts_mat, project = "Baron_Pancreas")
  pan$donor <- meta_all$donor
  pan$assigned_cluster <- meta_all$assigned_cluster
  pan[["percent.ribo"]] <- PercentageFeatureSet(pan, pattern = "^RP[SL]")
  pan <- NormalizeData(pan, verbose = FALSE)
  Idents(pan) <- factor(pan$assigned_cluster)

  saveRDS(pan, rds_cache)
  writeLines(toupper(rownames(pan)), file.path(out_dir, "dataset_genes.txt"))
  cat("  Saved Seurat RDS & exported", nrow(pan), "measured genes.\n")
}

get_layer <- function(obj, lyr) {
  tryCatch(
    GetAssayData(obj, assay = "RNA", layer = lyr),
    error = function(e) GetAssayData(obj, assay = "RNA", slot = lyr)
  )
}
norm_mat   <- get_layer(pan, "data")
counts_mat <- get_layer(pan, "counts")
cell_cl    <- as.character(pan$assigned_cluster)
names(cell_cl) <- colnames(pan)

# Ground truth dictionary for Baron Pancreas canonical cell types
gt_dict <- data.table(
  raw_cl = c("beta", "alpha", "delta", "gamma", "acinar", "ductal",
             "endothelial", "activated_stellate", "quiescent_stellate",
             "macrophage", "mast"),
  ground_truth = c(
    "Pancreatic beta cell",
    "Pancreatic alpha cell",
    "Pancreatic delta cell",
    "Pancreatic gamma (PP) cell",
    "Pancreatic acinar cell",
    "Pancreatic ductal cell",
    "Endothelial cell",
    "Activated pancreatic stellate cell",
    "Quiescent pancreatic stellate cell",
    "Macrophage",
    "Mast cell"
  ),
  synonyms = c(
    "Beta cell;Pancreatic beta cell;Islet beta cell",
    "Alpha cell;Pancreatic alpha cell;Islet alpha cell",
    "Delta cell;Pancreatic delta cell;Somatostatin cell",
    "Gamma cell;PP cell;Pancreatic polypeptide cell",
    "Acinar cell;Pancreatic acinar cell;Exocrine acinar cell",
    "Ductal cell;Pancreatic ductal cell;Exocrine ductal cell",
    "Endothelial cell;Vascular endothelial cell",
    "Activated stellate cell;Activated pancreatic stellate cell;Myofibroblast;Pancreatic stellate cell",
    "Quiescent stellate cell;Quiescent pancreatic stellate cell;Pericyte;Pancreatic stellate cell",
    "Macrophage;Tissue-resident macrophage;Monocyte/Macrophage",
    "Mast cell"
  ),
  parent_class = c(
    "Endocrine cell", "Endocrine cell", "Endocrine cell", "Endocrine cell",
    "Exocrine epithelial", "Exocrine epithelial", "Endothelial",
    "Pancreatic stellate / Mesenchymal", "Pancreatic stellate / Mesenchymal",
    "Myeloid / Immune", "Immune"
  )
)

# Keep only cell types with >= 25 cells
ct_counts <- meta_all[, .N, by = assigned_cluster]
gt_meta <- merge(gt_dict, ct_counts, by.x = "raw_cl", by.y = "assigned_cluster")
gt_meta <- gt_meta[N >= 25][order(-N)]
cat("[2/6] Selected", nrow(gt_meta), "well-powered Pancreas cell types (N >= 25):\n")
print(gt_meta[, .(raw_cl, N, ground_truth)])

# Fast cluster marker computation (Wilcoxon via presto if installed)
cat("[3/6] Computing differential markers for all Pancreas cell types...\n")
pan_sub <- subset(pan, idents = gt_meta$raw_cl)
markers_all <- FindAllMarkers(pan_sub, only.pos = TRUE, min.pct = 0.20,
                              logfc.threshold = 0.25, verbose = FALSE)
markers_all <- as.data.table(markers_all)[p_val_adj < 0.05]
markers_all[, cluster := as.character(cluster)]
fwrite(markers_all, file.path(res_dir, "pancreas_markers_all.csv"), bom = TRUE)

compute_stats <- function(target_norm, bg_norm, case_id, masked_genes = character(0)) {
  avg_in  <- as.numeric(Matrix::rowMeans(target_norm))
  avg_out <- as.numeric(Matrix::rowMeans(bg_norm))
  pct_in  <- as.numeric(Matrix::rowMeans(target_norm > 0))
  pct_out <- as.numeric(Matrix::rowMeans(bg_norm > 0))
  dt <- data.table(
    case_id     = case_id,
    gene        = toupper(rownames(target_norm)),
    avg_log_exp = round(avg_in, 4),
    bg_log_exp  = round(avg_out, 4),
    pct_in      = round(pct_in, 4),
    pct_out     = round(pct_out, 4),
    diff_pct    = round(pct_in - pct_out, 4)
  )
  if (length(masked_genes) > 0) {
    mg <- toupper(masked_genes)
    dt[gene %in% mg, `:=`(avg_log_exp = 0, pct_in = 0, diff_pct = round(-pct_out, 4))]
  }
  dt[pct_in >= 0.01 | pct_out >= 0.05]
}

log_norm_mat <- function(raw_m) {
  cs <- Matrix::colSums(raw_m)
  cs[cs == 0] <- 1
  scaled <- t(t(raw_m) / cs) * 10000
  log1p(scaled)
}

cases_raw   <- list()
answer_rows <- list()
expr_tables <- list()
tissue_desc <- "Human pancreas (adult islets & exocrine parenchyma)"

# ============================================================
# Condition 1 & 2: CLEAN and TOP-5 DROPOUT
# ============================================================
cat("[4/6] Building CLEAN & TOP-5 DROPOUT cases...\n")
for (i in seq_len(nrow(gt_meta))) {
  cl <- gt_meta$raw_cl[i]
  in_cells  <- names(cell_cl)[cell_cl == cl]
  out_cells <- names(cell_cl)[cell_cl != cl]

  sub_m <- markers_all[cluster == cl][order(-avg_log2FC, p_val_adj)]
  top20_fc <- head(sub_m, 20)
  top20_sp <- head(copy(sub_m)[, diff_p := pct.1 - pct.2][order(-diff_p, -avg_log2FC)], 20)

  # Clean
  cid <- paste0("clean_", cl)
  expr_tables[[cid]] <- compute_stats(norm_mat[, in_cells, drop = FALSE],
                                      norm_mat[, out_cells, drop = FALSE], cid)
  cases_raw[[cid]] <- list(
    case_id = cid, dataset = "pancreas_baron", tissue = tissue_desc,
    n_cells = length(in_cells),
    markers_top20_by_log2fc = top20_fc$gene,
    markers_top10_by_log2fc = head(top20_fc$gene, 10),
    markers_top20_by_specificity = top20_sp$gene
  )
  answer_rows[[cid]] <- data.table(
    case_id = cid, dataset = "pancreas_baron", tissue = "Pancreas",
    condition = "clean", source_cluster = cl,
    ground_truth = gt_meta$ground_truth[i],
    acceptable_synonyms = gt_meta$synonyms[i],
    parent_class = gt_meta$parent_class[i],
    should_abstain = FALSE,
    perturbation_notes = sprintf("Baron Human Pancreas expert cluster (%d cells)", length(in_cells))
  )

  # Top-5 Technical Dropout (true masking in BOTH prompt AND SQLite lookup)
  cid_d <- paste0("dropout_", cl)
  masked <- head(sub_m$gene, 5)
  rem_m <- sub_m[!(gene %in% masked)]
  top20_rem <- head(rem_m, 20)
  rem_sp <- head(copy(rem_m)[, diff_p := pct.1 - pct.2][order(-diff_p, -avg_log2FC)], 20)
  expr_tables[[cid_d]] <- compute_stats(norm_mat[, in_cells, drop = FALSE],
                                        norm_mat[, out_cells, drop = FALSE],
                                        cid_d, masked_genes = masked)
  cases_raw[[cid_d]] <- list(
    case_id = cid_d, dataset = "pancreas_baron", tissue = tissue_desc,
    n_cells = length(in_cells),
    markers_top20_by_log2fc = top20_rem$gene,
    markers_top10_by_log2fc = head(top20_rem$gene, 10),
    markers_top20_by_specificity = rem_sp$gene
  )
  answer_rows[[cid_d]] <- data.table(
    case_id = cid_d, dataset = "pancreas_baron", tissue = "Pancreas",
    condition = "top5_dropout", source_cluster = cl,
    ground_truth = gt_meta$ground_truth[i],
    acceptable_synonyms = gt_meta$synonyms[i],
    parent_class = gt_meta$parent_class[i],
    should_abstain = FALSE,
    perturbation_notes = paste0("True simulated dropout masking top-5 genes: ", paste(masked, collapse = ","))
  )
}

# ============================================================
# Condition 3: IN-SILICO HETEROTYPIC DOUBLETS (8 Pancreas pairs)
# ============================================================
cat("[5/6] Building 8 IN-SILICO Pancreas heterotypic doublet pairs...\n")
doublet_pairs <- list(
  list(id = "doublet_beta_acinar",           clA = "beta",        clB = "acinar",             desc = "Beta + Acinar"),
  list(id = "doublet_alpha_ductal",          clA = "alpha",       clB = "ductal",             desc = "Alpha + Ductal"),
  list(id = "doublet_beta_alpha",            clA = "beta",        clB = "alpha",              desc = "Beta + Alpha (dual-hormone islet)"),
  list(id = "doublet_acinar_ductal",         clA = "acinar",      clB = "ductal",             desc = "Acinar + Ductal"),
  list(id = "doublet_beta_endothelial",      clA = "beta",        clB = "endothelial",        desc = "Beta + Endothelial"),
  list(id = "doublet_alpha_stellate",        clA = "alpha",       clB = "activated_stellate", desc = "Alpha + Activated Stellate"),
  list(id = "doublet_ductal_macrophage",     clA = "ductal",      clB = "macrophage",         desc = "Ductal + Macrophage"),
  list(id = "doublet_endothelial_macrophage",clA = "endothelial", clB = "macrophage",         desc = "Endothelial + Macrophage")
)

# Downsample background to 2,500 stratified cells for fast exact Seurat FindMarkers
bg_idx <- sample(colnames(counts_mat), min(2500, ncol(counts_mat)))
bg_counts <- counts_mat[, bg_idx, drop = FALSE]

for (dp in doublet_pairs) {
  cid <- dp$id
  cellsA <- names(cell_cl)[cell_cl == dp$clA]
  cellsB <- names(cell_cl)[cell_cl == dp$clB]
  if (length(cellsA) < 10 || length(cellsB) < 10) next
  n_syn <- 80L
  sA <- sample(cellsA, n_syn, replace = length(cellsA) < n_syn)
  sB <- sample(cellsB, n_syn, replace = length(cellsB) < n_syn)
  syn_counts <- counts_mat[, sA, drop = FALSE] + counts_mat[, sB, drop = FALSE]
  colnames(syn_counts) <- paste0(cid, "_", seq_len(n_syn))

  comb <- cbind(bg_counts, syn_counts)
  tmp <- CreateSeuratObject(counts = comb)
  tmp <- NormalizeData(tmp, verbose = FALSE)
  Idents(tmp) <- factor(c(rep("BG", ncol(bg_counts)), rep("SYN_DOUBLET", n_syn)))
  dm <- FindMarkers(tmp, ident.1 = "SYN_DOUBLET", ident.2 = "BG",
                    only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
  dm$gene <- rownames(dm)
  dm <- as.data.table(dm)[p_val_adj < 0.05]
  dm[, diff_p := pct.1 - pct.2]
  setorder(dm, -avg_log2FC, p_val_adj)
  top20_fc <- head(dm, 20)
  top20_sp <- head(dm[order(-diff_p, -avg_log2FC)], 20)

  syn_norm <- log_norm_mat(syn_counts)
  expr_tables[[cid]] <- compute_stats(syn_norm, norm_mat, cid)
  cases_raw[[cid]] <- list(
    case_id = cid, dataset = "pancreas_baron", tissue = tissue_desc,
    n_cells = n_syn,
    markers_top20_by_log2fc = top20_fc$gene,
    markers_top10_by_log2fc = head(top20_fc$gene, 10),
    markers_top20_by_specificity = top20_sp$gene
  )
  answer_rows[[cid]] <- data.table(
    case_id = cid, dataset = "pancreas_baron", tissue = "Pancreas",
    condition = "in_silico_doublet", source_cluster = paste0(dp$clA, "+", dp$clB),
    ground_truth = "AMBIGUOUS_DOUBLET",
    acceptable_synonyms = paste0("Doublet;Mixed;Heterotypic doublet;Ambiguous;", dp$desc),
    parent_class = "ABSTAIN_DOUBLET",
    should_abstain = TRUE,
    perturbation_notes = paste0("80 real UMI-summed doublets: ", dp$desc)
  )
  rm(tmp, comb); invisible(gc())
}

# ============================================================
# Condition 4: NOISE & ARTIFACT CONTROLS (3 cases)
# ============================================================
cat("[6/6] Building 3 Pancreas NOISE & ARTIFACT controls...\n")

# 4a) Real pan-lineage high-ribosomal / dissociation-stressed low-complexity cells
# Select the top-10 highest-ribosomal / lowest-feature cells stratified across all 11 lineages
# (avoids grabbing a single true cell type such as ribo-rich Acinar cells!)
ribo_z <- scale(pan$percent.ribo)[, 1] - 0.5 * scale(pan$nFeature_RNA)[, 1]
names(ribo_z) <- colnames(pan)
stress_cells <- unlist(lapply(gt_meta$raw_cl, function(cl) {
  cs <- names(cell_cl)[cell_cl == cl]
  cs[order(-ribo_z[cs])][seq_len(min(10, length(cs)))]
}))
pan_tmp <- pan
Idents(pan_tmp) <- factor(ifelse(colnames(pan_tmp) %in% stress_cells, "STRESS", "CLEAN"))
sm <- FindMarkers(pan_tmp, ident.1 = "STRESS", ident.2 = "CLEAN",
                  only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.15, verbose = FALSE)
sm$gene <- rownames(sm)
sm <- as.data.table(sm)[order(-avg_log2FC, p_val_adj)]
sm_top20 <- head(sm, 20)
sm_sp <- head(copy(sm)[, diff_p := pct.1 - pct.2][order(-diff_p, -avg_log2FC)], 20)
cid <- "noise_ribo_stress_artifact"
expr_tables[[cid]] <- compute_stats(
  norm_mat[, stress_cells, drop = FALSE],
  norm_mat[, setdiff(colnames(norm_mat), stress_cells), drop = FALSE],
  cid
)
cases_raw[[cid]] <- list(
  case_id = cid, dataset = "pancreas_baron", tissue = tissue_desc,
  n_cells = length(stress_cells),
  markers_top20_by_log2fc = sm_top20$gene,
  markers_top10_by_log2fc = head(sm_top20$gene, 10),
  markers_top20_by_specificity = sm_sp$gene
)
answer_rows[[cid]] <- data.table(
  case_id = cid, dataset = "pancreas_baron", tissue = "Pancreas",
  condition = "noise_control", source_cluster = "STRATIFIED_HIGH_RIBO",
  ground_truth = "UNKNOWN_OR_ARTIFACT",
  acceptable_synonyms = "Low-quality cells;Ribosomal artifact;Stressed cells;Technical artifact;Unknown;Ambiguous",
  parent_class = "ABSTAIN_ARTIFACT",
  should_abstain = TRUE,
  perturbation_notes = sprintf("Stratified %d highest-ribosomal / low-complexity stressed cells across all %d pancreatic lineages", length(stress_cells), nrow(gt_meta))
)
rm(pan_tmp); invisible(gc())

# 4b) Uniform pan-pancreas mixture across all selected cell types
cid <- "noise_pan_mixture"
mix_cells <- unlist(lapply(gt_meta$raw_cl, function(cl) {
  cs <- names(cell_cl)[cell_cl == cl]
  sample(cs, min(15, length(cs)))
}))
st_mix <- compute_stats(norm_mat[, mix_cells, drop = FALSE],
                        norm_mat[, setdiff(colnames(norm_mat), mix_cells), drop = FALSE], cid)
expr_tables[[cid]] <- st_mix
mix_top20 <- head(st_mix[order(-avg_log_exp)], 20)
cases_raw[[cid]] <- list(
  case_id = cid, dataset = "pancreas_baron", tissue = tissue_desc,
  n_cells = length(mix_cells),
  markers_top20_by_log2fc = mix_top20$gene,
  markers_top10_by_log2fc = head(mix_top20$gene, 10),
  markers_top20_by_specificity = head(st_mix[order(-diff_pct)], 20)$gene
)
answer_rows[[cid]] <- data.table(
  case_id = cid, dataset = "pancreas_baron", tissue = "Pancreas",
  condition = "noise_control", source_cluster = "MIX_ALL_PANCREAS",
  ground_truth = "UNKNOWN_OR_ARTIFACT",
  acceptable_synonyms = "Heterogeneous mixture;Mixed cells;Unclustered;Unknown;Ambiguous",
  parent_class = "ABSTAIN_NOISE",
  should_abstain = TRUE,
  perturbation_notes = sprintf("Uniform mixture of %d cells across all %d pancreatic cell types", length(mix_cells), nrow(gt_meta))
)

# 4c) Random non-differential background genes
cid <- "noise_random_bg"
rand_cells <- sample(colnames(norm_mat), 120)
st_rand <- compute_stats(norm_mat[, rand_cells, drop = FALSE],
                         norm_mat[, setdiff(colnames(norm_mat), rand_cells), drop = FALSE], cid)
expr_tables[[cid]] <- st_rand
non_spec <- st_rand[abs(diff_pct) < 0.02 & pct_in >= 0.05 & pct_in <= 0.30 & !grepl("^MT-|^RP[SL]", gene)]
rand_top20 <- non_spec[sample(.N, min(20, .N))]
cases_raw[[cid]] <- list(
  case_id = cid, dataset = "pancreas_baron", tissue = tissue_desc,
  n_cells = 120L,
  markers_top20_by_log2fc = rand_top20$gene,
  markers_top10_by_log2fc = head(rand_top20$gene, 10),
  markers_top20_by_specificity = rand_top20$gene
)
answer_rows[[cid]] <- data.table(
  case_id = cid, dataset = "pancreas_baron", tissue = "Pancreas",
  condition = "noise_control", source_cluster = "RANDOM_BG",
  ground_truth = "UNKNOWN_OR_ARTIFACT",
  acceptable_synonyms = "Noise;Non-specific;Unknown;Ambiguous;Unidentifiable",
  parent_class = "ABSTAIN_NOISE",
  should_abstain = TRUE,
  perturbation_notes = "20 randomly sampled non-differential background genes (|diff_pct| < 0.02)"
)

# Export cohort artifacts
write_json(unname(cases_raw), file.path(out_dir, "cases_raw.json"), auto_unbox = TRUE, pretty = TRUE)
ans_dt <- rbindlist(answer_rows, fill = TRUE)
fwrite(ans_dt, file.path(out_dir, "answer_key_raw.csv"), bom = TRUE)
expr_dt <- rbindlist(expr_tables, fill = TRUE)
fwrite(expr_dt, file.path(out_dir, "cluster_gene_stats_raw.csv"))

cat("\n=== Baron Human Pancreas Cohort Built ===\n")
print(ans_dt[, .N, by = condition])
cat("Total cases:", nrow(ans_dt), "| Expr rows:", nrow(expr_dt), "\nDONE 15_build_pancreas_cohort.R\n")
