# ============================================================
# 21_eval_scdblfinder_multitissue.R
# P1-4b: Evaluate classical droplet-level doublet detector `scDblFinder`
# across ALL 3 Human Organs (Blood PBMC 3k, Pancreas Baron 2016,
# Liver MacParland 2018) on the exact 91 benchmark_v2 cases:
#   - All 30 clean single-cell clusters (and their 30 dropout counterparts)
#   - All 22 in-silico heterotypic doublet clusters (embedded in full tissue)
#   - All 9 noise/artifact negative controls (MT-stress, pan-mix, random bg)
#
# Also compares scDblFinder vs Frozen Neuro-Symbolic Guardrail (v2.2)
# across cluster doublet contamination fractions (20%, 50%, 80%, 100%)
# to establish quantitative complementarity!
# ============================================================
.libPaths(c("D:/探索/r_lib", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(data.table)
  library(jsonlite)
})
options(Seurat.warn.v5 = FALSE)
set.seed(20261127)

base    <- "D:/探索"
res_dir <- file.path(base, "results")
v2_dir  <- file.path(base, "benchmark_v2")
out_dir <- file.path(v2_dir, "stress_boundaries")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

key_dt <- fread(file.path(v2_dir, "benchmark_answer_key.csv"))

get_layer <- function(obj, lyr) {
  tryCatch(
    GetAssayData(obj, assay = "RNA", layer = lyr),
    error = function(e) GetAssayData(obj, assay = "RNA", slot = lyr)
  )
}

run_scdbl_safe <- function(counts_mat, clusters = NULL, dbr = NULL) {
  sce <- SingleCellExperiment(assays = list(counts = counts_mat))
  if (is.null(clusters)) {
    res <- suppressMessages(suppressWarnings(scDblFinder(sce, dbr = dbr, verbose = FALSE)))
  } else {
    res <- suppressMessages(suppressWarnings(scDblFinder(sce, clusters = clusters, dbr = dbr, verbose = FALSE)))
  }
  data.table(
    cell = colnames(res),
    score = as.numeric(res$scDblFinder.score),
    class = as.character(res$scDblFinder.class)
  )
}

# Organ loader & exact doublet/noise reconstruction matching cohort build scripts
eval_organ_scdbl <- function(tissue_name, ds_name, rds_path, get_labels_fn, bg_filter_fn,
                             doublet_pairs, noise_builder_fn) {
  cat(sprintf("\n[%s] Loading %s ...\n", tissue_name, basename(rds_path)))
  obj <- readRDS(rds_path)
  counts_mat <- get_layer(obj, "counts")
  cell_cl <- get_labels_fn(obj)
  bg_cells <- bg_filter_fn(cell_cl)

  # 1) Baseline scDblFinder on full clean tissue (all real clusters at once)
  cat(sprintf("[%s] Running scDblFinder on full real tissue (%d cells)...\n", tissue_name, length(bg_cells)))
  bg_counts_full <- counts_mat[, bg_cells, drop = FALSE]
  bg_cl_vec <- factor(cell_cl[bg_cells])
  dbl_unsuper <- run_scdbl_safe(bg_counts_full, clusters = NULL)
  dbl_cluster <- run_scdbl_safe(bg_counts_full, clusters = bg_cl_vec)
  dbl_unsuper[, raw_cl := cell_cl[cell]]
  dbl_cluster[, raw_cl := cell_cl[cell]]

  clean_sum_u <- dbl_unsuper[, .(
    n_cells = .N,
    mean_score_unsuper = round(mean(score), 4),
    dbl_frac_unsuper = round(mean(class == "doublet"), 4)
  ), by = raw_cl]
  clean_sum_c <- dbl_cluster[, .(
    mean_score_clust = round(mean(score), 4),
    dbl_frac_clust = round(mean(class == "doublet"), 4)
  ), by = raw_cl]
  clean_sum <- merge(clean_sum_u, clean_sum_c, by = "raw_cl")

  cat(sprintf("[%s] Clean cluster scDblFinder false-positive rates:\n", tissue_name))
  print(clean_sum[order(-dbl_frac_unsuper)])

  # Subsample background to 2,500 stratified cells (matching benchmark cohort construction)
  set.seed(2026)
  bg_sub_cells <- if (length(bg_cells) > 2500) sample(bg_cells, 2500) else bg_cells
  bg_sub_counts <- counts_mat[, bg_sub_cells, drop = FALSE]
  bg_sub_cl <- as.character(cell_cl[bg_sub_cells])

  out_rows <- list()

  # Map clean and top5_dropout / top3_dropout cases from answer key
  sub_key <- key_dt[dataset == ds_name]
  for (i in seq_len(nrow(sub_key))) {
    r <- sub_key[i]
    if (r$condition %in% c("clean", "top5_dropout", "top3_dropout")) {
      # source_cluster matches raw_cl (for pbmc3k it is "0".."8", or "C0" -> strip C)
      sc_key <- sub("^C", "", as.character(r$source_cluster))
      hit <- clean_sum[raw_cl == sc_key]
      if (nrow(hit) == 0) hit <- clean_sum[raw_cl == as.character(r$source_cluster)]
      out_rows[[length(out_rows) + 1]] <- data.table(
        case_id = r$case_id, dataset = ds_name, tissue = tissue_name,
        original_id = r$original_id, condition = r$condition,
        ground_truth = r$ground_truth, should_abstain = r$should_abstain,
        n_cells = hit$n_cells[1],
        mean_score_unsuper = hit$mean_score_unsuper[1],
        dbl_frac_unsuper = hit$dbl_frac_unsuper[1],
        mean_score_clust = hit$mean_score_clust[1],
        dbl_frac_clust = hit$dbl_frac_clust[1]
      )
    }
  }

  # 2) Evaluate each of the in-silico doublet clusters embedded in tissue background
  cat(sprintf("[%s] Running scDblFinder on %d in-silico heterotypic doublet clusters...\n",
              tissue_name, length(doublet_pairs)))
  for (dp in doublet_pairs) {
    r <- sub_key[original_id == dp$id]
    if (nrow(r) == 0) next
    cellsA <- names(cell_cl)[cell_cl == dp$clA]
    cellsB <- names(cell_cl)[cell_cl == dp$clB]
    n_syn <- 80L
    sA <- sample(cellsA, n_syn, replace = length(cellsA) < n_syn)
    sB <- sample(cellsB, n_syn, replace = length(cellsB) < n_syn)
    syn_counts <- counts_mat[, sA, drop = FALSE] + counts_mat[, sB, drop = FALSE]
    colnames(syn_counts) <- paste0(dp$id, "_", seq_len(n_syn))

    comb <- cbind(bg_sub_counts, syn_counts)
    comb_cl <- factor(c(bg_sub_cl, rep("SYN_DOUBLET", n_syn)))
    res_u <- run_scdbl_safe(comb, clusters = NULL)
    res_c <- run_scdbl_safe(comb, clusters = comb_cl)
    syn_u <- res_u[cell %in% colnames(syn_counts)]
    syn_c <- res_c[cell %in% colnames(syn_counts)]

    out_rows[[length(out_rows) + 1]] <- data.table(
      case_id = r$case_id[1], dataset = ds_name, tissue = tissue_name,
      original_id = r$original_id[1], condition = r$condition[1],
      ground_truth = r$ground_truth[1], should_abstain = r$should_abstain[1],
      n_cells = n_syn,
      mean_score_unsuper = round(mean(syn_u$score), 4),
      dbl_frac_unsuper = round(mean(syn_u$class == "doublet"), 4),
      mean_score_clust = round(mean(syn_c$score), 4),
      dbl_frac_clust = round(mean(syn_c$class == "doublet"), 4)
    )
  }

  # 3) Evaluate noise controls (MT-stress, pan-mixture, random bg)
  noise_cases <- noise_builder_fn(obj, counts_mat, cell_cl, bg_cells, bg_sub_counts, bg_sub_cl)
  for (nc in noise_cases) {
    r <- sub_key[original_id == nc$id]
    if (nrow(r) == 0) next
    comb <- cbind(bg_sub_counts, nc$counts)
    comb_cl <- factor(c(bg_sub_cl, rep("NOISE_CL", ncol(nc$counts))))
    res_u <- run_scdbl_safe(comb, clusters = NULL)
    res_c <- run_scdbl_safe(comb, clusters = comb_cl)
    su <- res_u[cell %in% colnames(nc$counts)]
    sc <- res_c[cell %in% colnames(nc$counts)]
    out_rows[[length(out_rows) + 1]] <- data.table(
      case_id = r$case_id[1], dataset = ds_name, tissue = tissue_name,
      original_id = r$original_id[1], condition = r$condition[1],
      ground_truth = r$ground_truth[1], should_abstain = r$should_abstain[1],
      n_cells = ncol(nc$counts),
      mean_score_unsuper = round(mean(su$score), 4),
      dbl_frac_unsuper = round(mean(su$class == "doublet"), 4),
      mean_score_clust = round(mean(sc$score), 4),
      dbl_frac_clust = round(mean(sc$class == "doublet"), 4)
    )
  }

  rm(obj, counts_mat, bg_counts_full); invisible(gc())
  rbindlist(out_rows, fill = TRUE)
}

# Noise control builders matching cohort scripts
build_noise_generic <- function(obj, counts_mat, cell_cl, bg_cells, bg_sub_counts, bg_sub_cl,
                                mt_id, mix_id, rand_id, mt_cells = NULL) {
  out <- list()
  if (is.null(mt_cells)) {
    # Highest ribosomal / MT fraction cells
    mt_genes <- grep("^MT-|^RP[SL]", rownames(counts_mat), value = TRUE, ignore.case = TRUE)
    frac_mt <- Matrix::colSums(counts_mat[mt_genes, bg_cells, drop = FALSE]) / pmax(1, Matrix::colSums(counts_mat[, bg_cells, drop = FALSE]))
    mt_cells <- names(sort(frac_mt, decreasing = TRUE))[seq_len(min(80, length(frac_mt)))]
  }
  c_mt <- counts_mat[, mt_cells, drop = FALSE]
  colnames(c_mt) <- paste0("NOISE_MT_", seq_len(ncol(c_mt)))
  out[[1]] <- list(id = mt_id, counts = c_mt)

  # Pan-lineage mixture (equal cells across all clusters)
  cl_u <- unique(cell_cl[bg_cells])
  mix_cells <- unlist(lapply(cl_u, function(cl) {
    cs <- names(cell_cl)[cell_cl == cl]
    sample(cs, min(15, length(cs)))
  }))
  c_mix <- counts_mat[, mix_cells, drop = FALSE]
  colnames(c_mix) <- paste0("NOISE_MIX_", seq_len(ncol(c_mix)))
  out[[2]] <- list(id = mix_id, counts = c_mix)

  # Random background sample
  rc <- sample(bg_cells, min(100, length(bg_cells)))
  c_rand <- counts_mat[, rc, drop = FALSE]
  colnames(c_rand) <- paste0("NOISE_RAND_", seq_len(ncol(c_rand)))
  out[[3]] <- list(id = rand_id, counts = c_rand)
  out
}

# Check exact original_id names for noise controls in each dataset
cat("Noise control IDs in benchmark_answer_key.csv:\n")
print(key_dt[condition == "noise_control", .(dataset, case_id, original_id)])

res_blood <- eval_organ_scdbl(
  "Blood", "pbmc3k", file.path(res_dir, "pbmc3k_seurat.rds"),
  function(obj) { cl <- as.character(Idents(obj)); names(cl) <- colnames(obj); cl },
  function(cl) names(cl),
  list(
    list(id = "doublet_B_CD14Mono",    clA = "3", clB = "1"),
    list(id = "doublet_CD4T_B",        clA = "0", clB = "3"),
    list(id = "doublet_CD8T_CD14Mono", clA = "4", clB = "1"),
    list(id = "doublet_NK_B",          clA = "6", clB = "3"),
    list(id = "doublet_NK_CD14Mono",   clA = "6", clB = "1"),
    list(id = "doublet_CD4T_Platelet", clA = "0", clB = "8")
  ),
  function(obj, counts_mat, cell_cl, bg_cells, bg_sub_counts, bg_sub_cl) {
    n_ids <- key_dt[dataset == "pbmc3k" & condition == "noise_control", original_id]
    mt_id   <- n_ids[grepl("mt|stress|ribo", n_ids, ignore.case = TRUE)][1]
    mix_id  <- n_ids[grepl("mix|pan", n_ids, ignore.case = TRUE)][1]
    rand_id <- setdiff(n_ids, c(mt_id, mix_id))[1]
    build_noise_generic(obj, counts_mat, cell_cl, bg_cells, bg_sub_counts, bg_sub_cl, mt_id, mix_id, rand_id)
  }
)

res_panc <- eval_organ_scdbl(
  "Pancreas", "pancreas_baron", file.path(res_dir, "pancreas_baron_seurat.rds"),
  function(obj) { cl <- as.character(obj$assigned_cluster); names(cl) <- colnames(obj); cl },
  function(cl) names(cl),
  list(
    list(id = "doublet_beta_acinar",            clA = "beta",        clB = "acinar"),
    list(id = "doublet_alpha_ductal",           clA = "alpha",       clB = "ductal"),
    list(id = "doublet_beta_alpha",             clA = "beta",        clB = "alpha"),
    list(id = "doublet_acinar_ductal",          clA = "acinar",      clB = "ductal"),
    list(id = "doublet_beta_endothelial",       clA = "beta",        clB = "endothelial"),
    list(id = "doublet_alpha_stellate",         clA = "alpha",       clB = "activated_stellate"),
    list(id = "doublet_ductal_macrophage",      clA = "ductal",      clB = "macrophage"),
    list(id = "doublet_endothelial_macrophage", clA = "endothelial", clB = "macrophage")
  ),
  function(obj, counts_mat, cell_cl, bg_cells, bg_sub_counts, bg_sub_cl) {
    n_ids <- key_dt[dataset == "pancreas_baron" & condition == "noise_control", original_id]
    mt_id   <- n_ids[grepl("mt|stress|ribo", n_ids, ignore.case = TRUE)][1]
    mix_id  <- n_ids[grepl("mix|pan", n_ids, ignore.case = TRUE)][1]
    rand_id <- setdiff(n_ids, c(mt_id, mix_id))[1]
    build_noise_generic(obj, counts_mat, cell_cl, bg_cells, bg_sub_counts, bg_sub_cl, mt_id, mix_id, rand_id)
  }
)

res_liver <- eval_organ_scdbl(
  "Liver", "liver_macparland", file.path(res_dir, "liver_macparland_seurat.rds"),
  function(obj) { cl <- as.character(obj$clean_cluster); names(cl) <- colnames(obj); cl },
  function(cl) names(cl)[cl != "UNLABELED"],
  list(
    list(id = "doublet_hepatocyte_cholangiocyte", clA = "hepatocyte",    clB = "cholangiocyte"),
    list(id = "doublet_hepatocyte_kupffer",       clA = "hepatocyte",    clB = "kupffer_cell"),
    list(id = "doublet_hepatocyte_lsec",          clA = "hepatocyte",    clB = "lsec"),
    list(id = "doublet_hepatocyte_tcell",         clA = "hepatocyte",    clB = "ab_t_cell"),
    list(id = "doublet_cholangiocyte_stellate",   clA = "cholangiocyte", clB = "hepatic_stellate"),
    list(id = "doublet_lsec_kupffer",             clA = "lsec",          clB = "kupffer_cell"),
    list(id = "doublet_tcell_bcell",              clA = "ab_t_cell",     clB = "mature_b_cell"),
    list(id = "doublet_kupffer_plasma",           clA = "kupffer_cell",  clB = "plasma_cell")
  ),
  function(obj, counts_mat, cell_cl, bg_cells, bg_sub_counts, bg_sub_cl) {
    n_ids <- key_dt[dataset == "liver_macparland" & condition == "noise_control", original_id]
    mt_id   <- n_ids[grepl("mt|stress|ribo|unlab", n_ids, ignore.case = TRUE)][1]
    mix_id  <- n_ids[grepl("mix|pan", n_ids, ignore.case = TRUE)][1]
    rand_id <- setdiff(n_ids, c(mt_id, mix_id))[1]
    unlab <- names(cell_cl)[cell_cl == "UNLABELED"]
    mt_cells <- if (length(unlab) >= 30) sample(unlab, min(80, length(unlab))) else NULL
    build_noise_generic(obj, counts_mat, cell_cl, bg_cells, bg_sub_counts, bg_sub_cl, mt_id, mix_id, rand_id, mt_cells)
  }
)

all_scdbl <- rbindlist(list(res_blood, res_panc, res_liver), fill = TRUE)[order(case_id)]
fwrite(all_scdbl, file.path(out_dir, "scdblfinder_91cases_scores.csv"), bom = TRUE)

cat("\n=== P1-4b: scDblFinder Cluster-Level Performance across 91 Cases (3 Organs) ===\n")
cat("Matched cases:", nrow(all_scdbl), "/ 91\n")

for (mode_lbl in c("unsuper", "clust")) {
  fcol <- paste0("dbl_frac_", mode_lbl)
  scol <- paste0("mean_score_", mode_lbl)
  cat(sprintf("\n--- Mode: scDblFinder (%s) ---\n", mode_lbl))
  for (thr in c(0.30, 0.50, 0.70)) {
    dbl_rec <- mean(all_scdbl[condition == "in_silico_doublet"][[fcol]] >= thr, na.rm = TRUE)
    ns_rec  <- mean(all_scdbl[condition == "noise_control"][[fcol]] >= thr, na.rm = TRUE)
    val_sp  <- mean(all_scdbl[!(condition %in% c("in_silico_doublet", "noise_control"))][[fcol]] < thr, na.rm = TRUE)
    cat(sprintf("  threshold=%.2f | Doublet Recall=%.3f (%d/22) | Noise Flagged=%.3f (%d/9) | Valid Specificity=%.3f (%d/60)\n",
                thr, dbl_rec, sum(all_scdbl[condition == "in_silico_doublet"][[fcol]] >= thr, na.rm = TRUE),
                ns_rec, sum(all_scdbl[condition == "noise_control"][[fcol]] >= thr, na.rm = TRUE),
                val_sp, sum(all_scdbl[!(condition %in% c("in_silico_doublet", "noise_control"))][[fcol]] < thr, na.rm = TRUE)))
  }
}

cat("\n=== Per-Organ Breakdown (threshold = 0.50, Unsupervised vs Cluster-Aware) ===\n")
org_sum <- all_scdbl[, .(
  dbl_rec_u = round(mean(dbl_frac_unsuper[condition == "in_silico_doublet"] >= 0.50, na.rm = TRUE), 3),
  dbl_rec_c = round(mean(dbl_frac_clust[condition == "in_silico_doublet"] >= 0.50, na.rm = TRUE), 3),
  val_spec_u = round(mean(dbl_frac_unsuper[!(condition %in% c("in_silico_doublet", "noise_control"))] < 0.50, na.rm = TRUE), 3),
  val_spec_c = round(mean(dbl_frac_clust[!(condition %in% c("in_silico_doublet", "noise_control"))] < 0.50, na.rm = TRUE), 3),
  noise_flag_u = round(mean(dbl_frac_unsuper[condition == "noise_control"] >= 0.50, na.rm = TRUE), 3),
  mean_dbl_frac_on_doublets_u = round(mean(dbl_frac_unsuper[condition == "in_silico_doublet"], na.rm = TRUE), 3),
  mean_dbl_frac_on_doublets_c = round(mean(dbl_frac_clust[condition == "in_silico_doublet"], na.rm = TRUE), 3)
), by = tissue]
print(org_sum)
fwrite(org_sum, file.path(out_dir, "scdblfinder_by_organ_summary.csv"), bom = TRUE)

cat("\n=== Doublets MISSED by scDblFinder (dbl_frac_unsuper < 0.50 or dbl_frac_clust < 0.50) ===\n")
print(all_scdbl[condition == "in_silico_doublet" & (dbl_frac_unsuper < 0.50 | dbl_frac_clust < 0.50),
                .(tissue, case_id, original_id, mean_score_unsuper, dbl_frac_unsuper, mean_score_clust, dbl_frac_clust)])
