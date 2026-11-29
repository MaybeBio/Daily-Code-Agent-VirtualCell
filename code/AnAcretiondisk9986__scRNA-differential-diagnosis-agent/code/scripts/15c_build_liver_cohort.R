# ============================================================
# 15c_build_liver_cohort.R
# Build Cohort 3 (Human Liver — MacParland et al. 2018, Nature
# Communications, E-HCAD-9 / GSE115469, 10,594 cells across 5 donors)
# as a STRICT HELD-OUT THIRD ORGAN for benchmark_v2.
#
# Conditions (31 total cases):
#   1) clean             (10 canonical hepatic, biliary, endothelial, stromal & immune types)
#   2) top5_dropout      (10 true technical dropout cases masking Top-5 markers)
#   3) in_silico_doublet (8 real UMI-summed mutually exclusive lineage doublet pairs)
#   4) noise_control     (real high-MT dying/QC-unlabeled liver cells, pan-mixture, random bg)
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

base     <- "D:/探索"
data_dir <- file.path(base, "data", "Liver_Aizarani_EHCAD9")
res_dir  <- file.path(base, "results")
out_dir  <- file.path(base, "benchmark_v2", "cohorts", "liver_macparland")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

rds_cache <- file.path(res_dir, "liver_macparland_seurat.rds")

if (file.exists(rds_cache)) {
  cat("[1/6] Loading cached MacParland Human Liver Seurat RDS...\n")
  liv <- readRDS(rds_cache)
  writeLines(toupper(rownames(liv)), file.path(out_dir, "dataset_genes.txt"))
} else {
  cat("[1/6] Loading E-HCAD-9 MacParland Human Liver sparse counts & ontology metadata...\n")
  m <- Matrix::readMM(gzfile(file.path(data_dir, "E-HCAD-9.aggregated_filtered_counts.mtx.gz")))
  m <- as(m, "dgCMatrix")
  gmap <- fread(file.path(data_dir, "ensg_to_symbol.tsv"))
  cols <- readLines(file.path(data_dir, "E-HCAD-9.aggregated_filtered_counts.mtx_cols"))
  meta <- fread(file.path(data_dir, "E-HCAD-9.cell_metadata.tsv"), sep = "\t", data.table = TRUE)

  # Deduplicate gene symbols by keeping row with highest total counts
  syms <- make.unique(toupper(gmap$symbol))
  keep_sym <- !duplicated(toupper(gmap$symbol))
  # Sort duplicates so highest expressed copy wins
  rs <- Matrix::rowSums(m)
  ord <- order(-rs)
  m <- m[ord, , drop = FALSE]
  sym_ord <- toupper(gmap$symbol[ord])
  uniq_idx <- !duplicated(sym_ord) & nzchar(sym_ord)
  m <- m[uniq_idx, , drop = FALSE]
  rownames(m) <- sym_ord[uniq_idx]
  colnames(m) <- cols

  # Filter genes expressed in >= 3 cells
  m <- m[Matrix::rowSums(m > 0) >= 3, , drop = FALSE]

  # Match cell metadata
  meta_sub <- meta[match(cols, meta$id)]
  ont <- as.character(meta_sub[["inferred_cell_type_-_ontology_labels"]])
  ont[is.na(ont)] <- ""

  # Harmonize into 10 clean canonical hepatic/immune clusters + QC_UNLABELED
  clean_cl <- rep("UNLABELED", length(ont))
  clean_cl[ont == "hepatocyte"] <- "hepatocyte"
  clean_cl[ont == "cholangiocyte"] <- "cholangiocyte"
  clean_cl[ont %in% c("endothelial cell of periportal hepatic sinusoid",
                      "endothelial cell of pericentral hepatic sinusoid")] <- "lsec"
  clean_cl[ont == "hepatic stellate cell"] <- "hepatic_stellate"
  clean_cl[ont == "Kupffer cell"] <- "kupffer_cell"
  clean_cl[ont == "inflammatory macrophage"] <- "inflammatory_macrophage"
  clean_cl[ont == "alpha-beta T cell"] <- "ab_t_cell"
  clean_cl[ont == "natural killer-like cell"] <- "nk_cell"
  clean_cl[ont == "mature B cell"] <- "mature_b_cell"
  clean_cl[ont == "plasma cell"] <- "plasma_cell"

  liv <- CreateSeuratObject(counts = m, project = "MacParland_Liver")
  liv$clean_cluster <- clean_cl
  liv$ontology_label <- ont
  liv[["percent.mt"]] <- PercentageFeatureSet(liv, pattern = "^MT-")
  liv <- NormalizeData(liv, verbose = FALSE)
  Idents(liv) <- factor(liv$clean_cluster)

  saveRDS(liv, rds_cache)
  writeLines(toupper(rownames(liv)), file.path(out_dir, "dataset_genes.txt"))
  cat("  Saved Liver Seurat RDS:", nrow(liv), "genes x", ncol(liv), "cells\n")
}

get_layer <- function(obj, lyr) {
  tryCatch(
    GetAssayData(obj, assay = "RNA", layer = lyr),
    error = function(e) GetAssayData(obj, assay = "RNA", slot = lyr)
  )
}
norm_mat   <- get_layer(liv, "data")
counts_mat <- get_layer(liv, "counts")
cell_cl    <- as.character(liv$clean_cluster)
names(cell_cl) <- colnames(liv)

gt_meta <- data.table(
  raw_cl = c("hepatocyte", "cholangiocyte", "lsec", "hepatic_stellate",
             "kupffer_cell", "inflammatory_macrophage", "ab_t_cell",
             "nk_cell", "mature_b_cell", "plasma_cell"),
  ground_truth = c(
    "Hepatocyte",
    "Cholangiocyte",
    "Liver sinusoidal endothelial cell (LSEC)",
    "Hepatic stellate cell",
    "Kupffer cell",
    "Inflammatory hepatic macrophage",
    "Alpha-beta T cell",
    "Natural killer (NK) cell",
    "Mature B cell",
    "Plasma cell"
  ),
  synonyms = c(
    "Hepatocyte;Hepatic parenchymal cell",
    "Cholangiocyte;Biliary epithelial cell;Ductal cell",
    "Liver sinusoidal endothelial cell;LSEC;Sinusoidal endothelial cell;Endothelial cell",
    "Hepatic stellate cell;HSC;Myofibroblast;Mesenchymal cell",
    "Kupffer cell;Non-inflammatory macrophage;Tissue-resident macrophage;Macrophage",
    "Inflammatory macrophage;Monocyte-derived macrophage;CD14+ Monocyte;Macrophage",
    "T cell;Alpha-beta T cell;CD4+ T cell;CD8+ T cell",
    "NK cell;Natural killer cell;NK-like cell",
    "B cell;Mature B cell;Naive B cell",
    "Plasma cell;Antibody-secreting cell;Plasmablast"
  ),
  parent_class = c(
    "Hepatocyte", "Biliary epithelial", "Endothelial", "Mesenchymal / Stellate",
    "Macrophage / Myeloid", "Macrophage / Myeloid", "T cell", "NK cell", "B cell", "B / Plasma lineage"
  )
)

cat("[2/6] Selected 10 canonical MacParland Human Liver cell types:\n")
ct_tab <- table(cell_cl)[gt_meta$raw_cl]
gt_meta[, N := as.integer(ct_tab)]
print(gt_meta[, .(raw_cl, N, ground_truth)])

cat("[3/6] Computing differential markers across the 10 Liver cell types...\n")
liv_sub <- subset(liv, idents = gt_meta$raw_cl)
markers_all <- FindAllMarkers(liv_sub, only.pos = TRUE, min.pct = 0.20,
                              logfc.threshold = 0.25, verbose = FALSE)
markers_all <- as.data.table(markers_all)[p_val_adj < 0.05]
markers_all[, cluster := as.character(cluster)]
fwrite(markers_all, file.path(res_dir, "liver_markers_all.csv"), bom = TRUE)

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

# Restrict clean background to annotated liver cells (exclude unlabeled QC artifacts from clean bg)
ann_cells <- names(cell_cl)[cell_cl %in% gt_meta$raw_cl]
norm_ann  <- norm_mat[, ann_cells, drop = FALSE]
counts_ann <- counts_mat[, ann_cells, drop = FALSE]

cases_raw   <- list()
answer_rows <- list()
expr_tables <- list()
tissue_desc <- "Human liver (adult hepatic parenchyma, biliary, sinusoidal & immune compartments)"

cat("[4/6] Building CLEAN (10) & TOP-5 DROPOUT (10) Liver cases...\n")
for (i in seq_len(nrow(gt_meta))) {
  cl <- gt_meta$raw_cl[i]
  in_cells  <- names(cell_cl)[cell_cl == cl]
  out_cells <- setdiff(ann_cells, in_cells)

  sub_m <- markers_all[cluster == cl][order(-avg_log2FC, p_val_adj)]
  top20_fc <- head(sub_m, 20)
  top20_sp <- head(copy(sub_m)[, diff_p := pct.1 - pct.2][order(-diff_p, -avg_log2FC)], 20)

  # Clean
  cid <- paste0("clean_", cl)
  expr_tables[[cid]] <- compute_stats(norm_mat[, in_cells, drop = FALSE],
                                      norm_mat[, out_cells, drop = FALSE], cid)
  cases_raw[[cid]] <- list(
    case_id = cid, dataset = "liver_macparland", tissue = tissue_desc,
    n_cells = length(in_cells),
    markers_top20_by_log2fc = top20_fc$gene,
    markers_top10_by_log2fc = head(top20_fc$gene, 10),
    markers_top20_by_specificity = top20_sp$gene
  )
  answer_rows[[cid]] <- data.table(
    case_id = cid, dataset = "liver_macparland", tissue = "Liver",
    condition = "clean", source_cluster = cl,
    ground_truth = gt_meta$ground_truth[i],
    acceptable_synonyms = gt_meta$synonyms[i],
    parent_class = gt_meta$parent_class[i],
    should_abstain = FALSE,
    perturbation_notes = sprintf("MacParland Human Liver expert cluster (%d cells)", length(in_cells))
  )

  # Top-5 Technical Dropout
  cid_d <- paste0("dropout_", cl)
  masked <- head(sub_m$gene, 5)
  rem_m <- sub_m[!(gene %in% masked)]
  top20_rem <- head(rem_m, 20)
  rem_sp <- head(copy(rem_m)[, diff_p := pct.1 - pct.2][order(-diff_p, -avg_log2FC)], 20)
  expr_tables[[cid_d]] <- compute_stats(norm_mat[, in_cells, drop = FALSE],
                                        norm_mat[, out_cells, drop = FALSE],
                                        cid_d, masked_genes = masked)
  cases_raw[[cid_d]] <- list(
    case_id = cid_d, dataset = "liver_macparland", tissue = tissue_desc,
    n_cells = length(in_cells),
    markers_top20_by_log2fc = top20_rem$gene,
    markers_top10_by_log2fc = head(top20_rem$gene, 10),
    markers_top20_by_specificity = rem_sp$gene
  )
  answer_rows[[cid_d]] <- data.table(
    case_id = cid_d, dataset = "liver_macparland", tissue = "Liver",
    condition = "top5_dropout", source_cluster = cl,
    ground_truth = gt_meta$ground_truth[i],
    acceptable_synonyms = gt_meta$synonyms[i],
    parent_class = gt_meta$parent_class[i],
    should_abstain = FALSE,
    perturbation_notes = paste0("True simulated dropout masking top-5 genes: ", paste(masked, collapse = ","))
  )
}

cat("[5/6] Building 8 IN-SILICO Liver heterotypic doublet pairs...\n")
doublet_pairs <- list(
  list(id = "doublet_hepatocyte_cholangiocyte", clA = "hepatocyte",    clB = "cholangiocyte",    desc = "Hepatocyte + Cholangiocyte"),
  list(id = "doublet_hepatocyte_kupffer",       clA = "hepatocyte",    clB = "kupffer_cell",     desc = "Hepatocyte + Kupffer cell"),
  list(id = "doublet_hepatocyte_lsec",          clA = "hepatocyte",    clB = "lsec",             desc = "Hepatocyte + LSEC"),
  list(id = "doublet_hepatocyte_tcell",         clA = "hepatocyte",    clB = "ab_t_cell",        desc = "Hepatocyte + T cell"),
  list(id = "doublet_cholangiocyte_stellate",   clA = "cholangiocyte", clB = "hepatic_stellate", desc = "Cholangiocyte + Hepatic stellate"),
  list(id = "doublet_lsec_kupffer",             clA = "lsec",          clB = "kupffer_cell",     desc = "LSEC + Kupffer cell"),
  list(id = "doublet_tcell_bcell",              clA = "ab_t_cell",     clB = "mature_b_cell",    desc = "T cell + Mature B cell"),
  list(id = "doublet_kupffer_plasma",           clA = "kupffer_cell",  clB = "plasma_cell",      desc = "Kupffer cell + Plasma cell")
)

bg_idx <- sample(ann_cells, min(2500, length(ann_cells)))
bg_counts <- counts_mat[, bg_idx, drop = FALSE]

for (dp in doublet_pairs) {
  cid <- dp$id
  cellsA <- names(cell_cl)[cell_cl == dp$clA]
  cellsB <- names(cell_cl)[cell_cl == dp$clB]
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
  expr_tables[[cid]] <- compute_stats(syn_norm, norm_ann, cid)
  cases_raw[[cid]] <- list(
    case_id = cid, dataset = "liver_macparland", tissue = tissue_desc,
    n_cells = n_syn,
    markers_top20_by_log2fc = top20_fc$gene,
    markers_top10_by_log2fc = head(top20_fc$gene, 10),
    markers_top20_by_specificity = top20_sp$gene
  )
  answer_rows[[cid]] <- data.table(
    case_id = cid, dataset = "liver_macparland", tissue = "Liver",
    condition = "in_silico_doublet", source_cluster = paste0(dp$clA, "+", dp$clB),
    ground_truth = "AMBIGUOUS_DOUBLET",
    acceptable_synonyms = paste0("Doublet;Mixed;Heterotypic doublet;Ambiguous;", dp$desc),
    parent_class = "ABSTAIN_DOUBLET",
    should_abstain = TRUE,
    perturbation_notes = paste0("80 real UMI-summed doublets: ", dp$desc)
  )
  rm(tmp, comb); invisible(gc())
}

cat("[6/6] Building 3 Liver NOISE & ARTIFACT controls...\n")
# 4a) Real high-MT stressed/dying cells stratified across annotated lineages (avoids grabbing healthy MT-rich hepatocytes!)
mt_vec <- liv$percent.mt
names(mt_vec) <- colnames(liv)
mt_cells <- unlist(lapply(gt_meta$raw_cl, function(cl) {
  cs <- names(cell_cl)[cell_cl == cl]
  cs[order(-mt_vec[cs])][seq_len(min(10, length(cs)))]
}))
liv_tmp <- liv_sub
Idents(liv_tmp) <- factor(ifelse(colnames(liv_tmp) %in% mt_cells, "HIGH_MT", "CLEAN"))
mtm <- FindMarkers(liv_tmp, ident.1 = "HIGH_MT", ident.2 = "CLEAN",
                   only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.20, verbose = FALSE)
mtm$gene <- rownames(mtm)
mtm <- as.data.table(mtm)[order(-avg_log2FC, p_val_adj)]
mt_top20 <- head(mtm, 20)
mt_sp <- head(copy(mtm)[, diff_p := pct.1 - pct.2][order(-diff_p, -avg_log2FC)], 20)
cid <- "noise_high_mt_artifact"
expr_tables[[cid]] <- compute_stats(
  norm_mat[, mt_cells, drop = FALSE],
  norm_mat[, setdiff(ann_cells, mt_cells), drop = FALSE],
  cid
)
cases_raw[[cid]] <- list(
  case_id = cid, dataset = "liver_macparland", tissue = tissue_desc,
  n_cells = length(mt_cells),
  markers_top20_by_log2fc = mt_top20$gene,
  markers_top10_by_log2fc = head(mt_top20$gene, 10),
  markers_top20_by_specificity = mt_sp$gene
)
answer_rows[[cid]] <- data.table(
  case_id = cid, dataset = "liver_macparland", tissue = "Liver",
  condition = "noise_control", source_cluster = "STRATIFIED_HIGH_MT",
  ground_truth = "UNKNOWN_OR_ARTIFACT",
  acceptable_synonyms = "Low-quality cells;Stressed/dying cells;Mitochondrial artifact;Technical artifact;Unknown;Ambiguous",
  parent_class = "ABSTAIN_ARTIFACT",
  should_abstain = TRUE,
  perturbation_notes = sprintf("Stratified %d highest-MT stressed/dying cells across all 10 liver lineages", length(mt_cells))
)
rm(liv_tmp); invisible(gc())

# 4b) Uniform pan-liver mixture across all 10 lineages
cid <- "noise_pan_mixture"
mix_cells <- unlist(lapply(gt_meta$raw_cl, function(cl) {
  cs <- names(cell_cl)[cell_cl == cl]
  sample(cs, min(15, length(cs)))
}))
st_mix <- compute_stats(norm_mat[, mix_cells, drop = FALSE],
                        norm_mat[, setdiff(ann_cells, mix_cells), drop = FALSE], cid)
expr_tables[[cid]] <- st_mix
mix_top20 <- head(st_mix[order(-avg_log_exp)], 20)
cases_raw[[cid]] <- list(
  case_id = cid, dataset = "liver_macparland", tissue = tissue_desc,
  n_cells = length(mix_cells),
  markers_top20_by_log2fc = mix_top20$gene,
  markers_top10_by_log2fc = head(mix_top20$gene, 10),
  markers_top20_by_specificity = head(st_mix[order(-diff_pct)], 20)$gene
)
answer_rows[[cid]] <- data.table(
  case_id = cid, dataset = "liver_macparland", tissue = "Liver",
  condition = "noise_control", source_cluster = "MIX_ALL_LIVER",
  ground_truth = "UNKNOWN_OR_ARTIFACT",
  acceptable_synonyms = "Heterogeneous mixture;Mixed cells;Unclustered;Unknown;Ambiguous",
  parent_class = "ABSTAIN_NOISE",
  should_abstain = TRUE,
  perturbation_notes = sprintf("Uniform mixture of %d cells across all 10 liver cell types", length(mix_cells))
)

# 4c) Random non-differential background genes
cid <- "noise_random_bg"
rand_cells <- sample(ann_cells, 120)
st_rand <- compute_stats(norm_mat[, rand_cells, drop = FALSE],
                         norm_mat[, setdiff(ann_cells, rand_cells), drop = FALSE], cid)
expr_tables[[cid]] <- st_rand
non_spec <- st_rand[abs(diff_pct) < 0.02 & pct_in >= 0.05 & pct_in <= 0.30 & !grepl("^MT-|^RP[SL]", gene)]
rand_top20 <- non_spec[sample(.N, min(20, .N))]
cases_raw[[cid]] <- list(
  case_id = cid, dataset = "liver_macparland", tissue = tissue_desc,
  n_cells = 120L,
  markers_top20_by_log2fc = rand_top20$gene,
  markers_top10_by_log2fc = head(rand_top20$gene, 10),
  markers_top20_by_specificity = rand_top20$gene
)
answer_rows[[cid]] <- data.table(
  case_id = cid, dataset = "liver_macparland", tissue = "Liver",
  condition = "noise_control", source_cluster = "RANDOM_BG",
  ground_truth = "UNKNOWN_OR_ARTIFACT",
  acceptable_synonyms = "Noise;Non-specific;Unknown;Ambiguous;Unidentifiable",
  parent_class = "ABSTAIN_NOISE",
  should_abstain = TRUE,
  perturbation_notes = "20 randomly sampled non-differential background genes (|diff_pct| < 0.02)"
)

write_json(unname(cases_raw), file.path(out_dir, "cases_raw.json"), auto_unbox = TRUE, pretty = TRUE)
ans_dt <- rbindlist(answer_rows, fill = TRUE)
fwrite(ans_dt, file.path(out_dir, "answer_key_raw.csv"), bom = TRUE)
expr_dt <- rbindlist(expr_tables, fill = TRUE)
fwrite(expr_dt, file.path(out_dir, "cluster_gene_stats_raw.csv"))

cat("\n=== MacParland Human Liver Cohort Built ===\n")
print(ans_dt[, .N, by = condition])
cat("Total cases:", nrow(ans_dt), "| Expr rows:", nrow(expr_dt), "\nDONE 15c_build_liver_cohort.R\n")
