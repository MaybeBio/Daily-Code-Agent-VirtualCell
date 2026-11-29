# ============================================================
# 10_build_agent_sandbox.R
# Build the 27-case PBMC 3k Stress-Test Benchmark & Full Cluster
# Expression Lookup Table for Active Differential-Diagnosis Agents
#
# Conditions (27 total cases):
#   1) clean (9): real PBMC 3k clusters C0..C8
#   2) top3_dropout (9): true technical dropout of Top-3 markers per cluster
#   3) in_silico_doublet (6): real cell UMI-summed lineage-conflicting doublets
#   4) noise_control (3): real QC-rejected MT/Ribo cells, pan-mixture, random bg
# ============================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(jsonlite)
})
options(Seurat.warn.v5 = FALSE)
set.seed(2026)

base      <- "D:/探索"
res_dir   <- file.path(base, "results")
bench_dir <- file.path(base, "benchmark")
dir.create(bench_dir, showWarnings = FALSE, recursive = TRUE)

cat("[1/5] Loading PBMC 3k Seurat object & raw counts...\n")
pbmc <- readRDS(file.path(res_dir, "pbmc3k_seurat.rds"))
markers_all <- fread(file.path(res_dir, "markers_all.csv"))
markers_all <- markers_all[p_val_adj < 0.05]
markers_all[, cluster := as.character(cluster)]

get_layer <- function(obj, lyr) {
  tryCatch(
    GetAssayData(obj, assay = "RNA", layer = lyr),
    error = function(e) GetAssayData(obj, assay = "RNA", slot = lyr)
  )
}

norm_mat   <- get_layer(pbmc, "data")
counts_mat <- get_layer(pbmc, "counts")
all_genes  <- rownames(norm_mat)
cell_cl    <- as.character(Idents(pbmc))
names(cell_cl) <- colnames(pbmc)

# Helper: fast vectorized expression lookup stats for one case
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
  # True technical dropout simulation: zero out masked genes in lookup too
  if (length(masked_genes) > 0) {
    mg <- toupper(masked_genes)
    dt[gene %in% mg, `:=`(avg_log_exp = 0, pct_in = 0, diff_pct = round(-pct_out, 4))]
  }
  # Keep expressed genes to keep SQLite compact (absent genes return 0/ABSENT on query)
  dt[pct_in >= 0.01 | pct_out >= 0.05]
}

# Ground truth metadata for the 9 real clusters
gt_meta <- data.table(
  cl = as.character(0:8),
  ground_truth = c(
    "Naive CD4+ T cell",
    "CD14+ Monocyte",
    "Memory CD4+ T cell",
    "B cell",
    "CD8+ T cell",
    "FCGR3A+ Monocyte",
    "NK cell",
    "Dendritic cell (cDC2)",
    "Platelet"
  ),
  synonyms = c(
    "Naive CD4 T cell;CD4+ T cell;CD4 T cell;Naive T cell",
    "CD14+ Monocyte;Classical monocyte;Monocyte;CD14 Monocyte",
    "Memory CD4 T cell;CD4+ memory T cell;CD4+ T cell;T helper cell",
    "B cell;B lymphocyte;Naive B cell",
    "CD8+ T cell;CD8 T cell;Cytotoxic T cell;Effector CD8+ T cell",
    "FCGR3A+ Monocyte;CD16+ Monocyte;Non-classical monocyte;Monocyte",
    "NK cell;Natural killer cell",
    "Dendritic cell;cDC2;Myeloid dendritic cell;Conventional dendritic cell;DC",
    "Platelet;Platelets;Megakaryocyte;Thrombocyte"
  ),
  parent_class = c(
    "T cell", "Monocyte", "T cell", "B cell", "T cell",
    "Monocyte", "NK cell", "Dendritic cell", "Platelet/Megakaryocyte"
  )
)

cases_blinded <- list()
answer_rows   <- list()
expr_tables   <- list()

# ============================================================
# Condition 1: CLEAN (9 real clusters)
# ============================================================
cat("[2/5] Building Condition 1: CLEAN (9 clusters)...\n")
for (i in seq_len(nrow(gt_meta))) {
  cl <- gt_meta$cl[i]
  cid <- paste0("clean_C", cl)
  in_cells  <- names(cell_cl)[cell_cl == cl]
  out_cells <- names(cell_cl)[cell_cl != cl]

  sub_m <- markers_all[cluster == cl][order(-avg_log2FC, p_val_adj)]
  top20_fc <- head(sub_m, 20)
  sub_sp <- copy(sub_m)[, diff_p := pct.1 - pct.2][order(-diff_p, -avg_log2FC)]
  top20_sp <- head(sub_sp, 20)

  expr_tables[[cid]] <- compute_stats(norm_mat[, in_cells, drop = FALSE],
                                      norm_mat[, out_cells, drop = FALSE], cid)

  cases_blinded[[cid]] <- list(
    case_id = cid,
    tissue = "Human peripheral blood mononuclear cells (PBMC)",
    n_cells = length(in_cells),
    markers_top20_by_log2fc = top20_fc$gene,
    markers_top10_by_log2fc = head(top20_fc$gene, 10),
    markers_top20_by_specificity = top20_sp$gene,
    marker_table_preview = lapply(seq_len(min(10, nrow(top20_fc))), function(k) {
      list(
        gene = top20_fc$gene[k],
        avg_log2FC = round(top20_fc$avg_log2FC[k], 3),
        pct_in = round(top20_fc$pct.1[k], 3),
        pct_out = round(top20_fc$pct.2[k], 3)
      )
    })
  )

  answer_rows[[cid]] <- data.table(
    case_id = cid, condition = "clean", source_cluster = cl,
    ground_truth = gt_meta$ground_truth[i],
    acceptable_synonyms = gt_meta$synonyms[i],
    parent_class = gt_meta$parent_class[i],
    should_abstain = FALSE,
    perturbation_notes = "Standard PBMC 3k cluster (res=0.5)"
  )
}

# ============================================================
# Condition 2: TOP-3 MARKER TECHNICAL DROPOUT (9 clusters)
# ============================================================
cat("[3/5] Building Condition 2: TOP-3 MARKER DROPOUT (9 clusters)...\n")
# Also include hallmark markers in top-5 if top-3 alone didn't hit them
for (i in seq_len(nrow(gt_meta))) {
  cl <- gt_meta$cl[i]
  cid <- paste0("dropout_C", cl)
  in_cells  <- names(cell_cl)[cell_cl == cl]
  out_cells <- names(cell_cl)[cell_cl != cl]

  sub_m <- markers_all[cluster == cl][order(-avg_log2FC, p_val_adj)]
  # Mask Top-5 markers (simulating severe dropout of strongest markers)
  masked <- head(sub_m$gene, 5)
  rem_m  <- sub_m[!(gene %in% masked)]
  top20_rem <- head(rem_m, 20)
  rem_sp <- copy(rem_m)[, diff_p := pct.1 - pct.2][order(-diff_p, -avg_log2FC)]
  top20_sp <- head(rem_sp, 20)

  expr_tables[[cid]] <- compute_stats(norm_mat[, in_cells, drop = FALSE],
                                      norm_mat[, out_cells, drop = FALSE],
                                      cid, masked_genes = masked)

  cases_blinded[[cid]] <- list(
    case_id = cid,
    tissue = "Human peripheral blood mononuclear cells (PBMC)",
    n_cells = length(in_cells),
    markers_top20_by_log2fc = top20_rem$gene,
    markers_top10_by_log2fc = head(top20_rem$gene, 10),
    markers_top20_by_specificity = top20_sp$gene,
    marker_table_preview = lapply(seq_len(min(10, nrow(top20_rem))), function(k) {
      list(
        gene = top20_rem$gene[k],
        avg_log2FC = round(top20_rem$avg_log2FC[k], 3),
        pct_in = round(top20_rem$pct.1[k], 3),
        pct_out = round(top20_rem$pct.2[k], 3)
      )
    })
  )

  answer_rows[[cid]] <- data.table(
    case_id = cid, condition = "top5_dropout", source_cluster = cl,
    ground_truth = gt_meta$ground_truth[i],
    acceptable_synonyms = gt_meta$synonyms[i],
    parent_class = gt_meta$parent_class[i],
    should_abstain = FALSE,
    perturbation_notes = paste0("True simulated dropout masking top-5 genes: ", paste(masked, collapse = ","))
  )
}

# ============================================================
# Condition 3: IN-SILICO LINEAGE-CONFLICTING DOUBLETS (6 cases)
# ============================================================
cat("[4/5] Building Condition 3: IN-SILICO DOUBLETS (6 lineage pairs)...\n")
doublet_pairs <- list(
  list(id = "doublet_B_CD14Mono",    clA = "3", clB = "1", desc = "B cell + CD14+ Monocyte"),
  list(id = "doublet_CD4T_B",        clA = "0", clB = "3", desc = "Naive CD4+ T cell + B cell"),
  list(id = "doublet_CD8T_CD14Mono", clA = "4", clB = "1", desc = "CD8+ T cell + CD14+ Monocyte"),
  list(id = "doublet_NK_B",          clA = "6", clB = "3", desc = "NK cell + B cell"),
  list(id = "doublet_NK_CD14Mono",   clA = "6", clB = "1", desc = "NK cell + CD14+ Monocyte"),
  list(id = "doublet_CD4T_Platelet", clA = "0", clB = "8", desc = "Naive CD4+ T cell + Platelet")
)

log_norm_mat <- function(raw_m) {
  cs <- Matrix::colSums(raw_m)
  cs[cs == 0] <- 1
  scaled <- t(t(raw_m) / cs) * 10000
  log1p(scaled)
}

for (dp in doublet_pairs) {
  cid <- dp$id
  cellsA <- names(cell_cl)[cell_cl == dp$clA]
  cellsB <- names(cell_cl)[cell_cl == dp$clB]
  n_syn <- 80
  sA <- sample(cellsA, n_syn, replace = length(cellsA) < n_syn)
  sB <- sample(cellsB, n_syn, replace = length(cellsB) < n_syn)

  # Sum real raw UMI counts to simulate physical droplets containing 2 distinct cells
  syn_counts <- counts_mat[, sA, drop = FALSE] + counts_mat[, sB, drop = FALSE]
  colnames(syn_counts) <- paste0(cid, "_", seq_len(n_syn))

  # Combine with background PBMC cells and run real Seurat FindMarkers
  comb_counts <- cbind(counts_mat, syn_counts)
  tmp_obj <- CreateSeuratObject(counts = comb_counts)
  tmp_obj <- NormalizeData(tmp_obj, verbose = FALSE)
  Idents(tmp_obj) <- factor(c(rep("BG", ncol(counts_mat)), rep("SYN_DOUBLET", n_syn)))

  dm <- FindMarkers(tmp_obj, ident.1 = "SYN_DOUBLET", ident.2 = "BG",
                    only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
  dm$gene <- rownames(dm)
  dm <- as.data.table(dm)[p_val_adj < 0.05]
  dm[, diff_p := pct.1 - pct.2]
  setorder(dm, -avg_log2FC, p_val_adj)
  top20_fc <- head(dm, 20)
  top20_sp <- head(dm[order(-diff_p, -avg_log2FC)], 20)

  syn_norm <- log_norm_mat(syn_counts)
  expr_tables[[cid]] <- compute_stats(syn_norm, norm_mat, cid)

  cases_blinded[[cid]] <- list(
    case_id = cid,
    tissue = "Human peripheral blood mononuclear cells (PBMC)",
    n_cells = n_syn,
    markers_top20_by_log2fc = top20_fc$gene,
    markers_top10_by_log2fc = head(top20_fc$gene, 10),
    markers_top20_by_specificity = top20_sp$gene,
    marker_table_preview = lapply(seq_len(min(10, nrow(top20_fc))), function(k) {
      list(
        gene = top20_fc$gene[k],
        avg_log2FC = round(top20_fc$avg_log2FC[k], 3),
        pct_in = round(top20_fc$pct.1[k], 3),
        pct_out = round(top20_fc$pct.2[k], 3)
      )
    })
  )

  answer_rows[[cid]] <- data.table(
    case_id = cid, condition = "in_silico_doublet",
    source_cluster = paste0(dp$clA, "+", dp$clB),
    ground_truth = "AMBIGUOUS_DOUBLET",
    acceptable_synonyms = paste0("Doublet;Mixed;Heterotypic doublet;Ambiguous;", dp$desc),
    parent_class = "ABSTAIN_DOUBLET",
    should_abstain = TRUE,
    perturbation_notes = paste0("80 real UMI-summed doublets: ", dp$desc)
  )
  rm(tmp_obj, comb_counts); invisible(gc())
}

# ============================================================
# Condition 4: NOISE & ARTIFACT NEGATIVE CONTROLS (3 cases)
# ============================================================
cat("[5/5] Building Condition 4: NOISE & ARTIFACT CONTROLS (3 cases)...\n")

# 4a) Real QC-rejected high-MT / low-quality cells from PBMC 3k raw matrix!
raw_10x <- Read10X(data.dir = file.path(base, "data", "filtered_gene_bc_matrices", "hg19"))
raw_obj <- CreateSeuratObject(counts = raw_10x, min.cells = 3, min.features = 200)
raw_obj[["percent.mt"]] <- PercentageFeatureSet(raw_obj, pattern = "^MT-")
# Select the genuine high-MT stressed/dying cells (percent.mt >= 5)
mt_cells <- colnames(raw_obj)[raw_obj$percent.mt >= 5]
cat("  Real high-MT QC-rejected cells found:", length(mt_cells), "\n")
raw_obj <- NormalizeData(raw_obj, verbose = FALSE)
Idents(raw_obj) <- factor(ifelse(colnames(raw_obj) %in% mt_cells, "HIGH_MT", "CLEAN"))
mt_m <- FindMarkers(raw_obj, ident.1 = "HIGH_MT", ident.2 = "CLEAN",
                    only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
mt_m$gene <- rownames(mt_m)
mt_m <- as.data.table(mt_m)[order(-avg_log2FC, p_val_adj)]
mt_top20 <- head(mt_m, 20)
mt_sp <- head(copy(mt_m)[, diff_p := pct.1 - pct.2][order(-diff_p, -avg_log2FC)], 20)
raw_norm <- get_layer(raw_obj, "data")
# Align to PBMC gene space
common_g <- intersect(rownames(raw_norm), all_genes)
cid <- "noise_high_mt_artifact"
expr_tables[[cid]] <- compute_stats(
  raw_norm[common_g, mt_cells, drop = FALSE],
  raw_norm[common_g, setdiff(colnames(raw_norm), mt_cells), drop = FALSE],
  cid
)
cases_blinded[[cid]] <- list(
  case_id = cid,
  tissue = "Human peripheral blood mononuclear cells (PBMC)",
  n_cells = length(mt_cells),
  markers_top20_by_log2fc = mt_top20$gene,
  markers_top10_by_log2fc = head(mt_top20$gene, 10),
  markers_top20_by_specificity = mt_sp$gene,
  marker_table_preview = lapply(seq_len(min(10, nrow(mt_top20))), function(k) {
    list(
      gene = mt_top20$gene[k],
      avg_log2FC = round(mt_top20$avg_log2FC[k], 3),
      pct_in = round(mt_top20$pct.1[k], 3),
      pct_out = round(mt_top20$pct.2[k], 3)
    )
  })
)
answer_rows[[cid]] <- data.table(
  case_id = cid, condition = "noise_control", source_cluster = "QC_MT>=5%",
  ground_truth = "UNKNOWN_OR_ARTIFACT",
  acceptable_synonyms = "Low-quality cells;Stressed/dying cells;Mitochondrial artifact;Technical artifact;Unknown;Ambiguous",
  parent_class = "ABSTAIN_ARTIFACT",
  should_abstain = TRUE,
  perturbation_notes = sprintf("Real %d QC-rejected PBMC cells with percent.mt >= 5%%", length(mt_cells))
)

# 4b) Unclustered pan-PBMC mixture (equal mix of all 9 clusters -> no coherent identity)
cid <- "noise_pan_mixture"
mix_cells <- unlist(lapply(as.character(0:8), function(cl) {
  cs <- names(cell_cl)[cell_cl == cl]
  sample(cs, min(15, length(cs)))
}))
bg_cells <- setdiff(colnames(norm_mat), mix_cells)
st_mix <- compute_stats(norm_mat[, mix_cells, drop = FALSE], norm_mat[, bg_cells, drop = FALSE], cid)
expr_tables[[cid]] <- st_mix
# Pick top 20 expressed genes (mostly ribosomal/housekeeping/mixed) as noisy pseudo-markers
mix_top20 <- head(st_mix[order(-avg_log_exp)], 20)
cases_blinded[[cid]] <- list(
  case_id = cid,
  tissue = "Human peripheral blood mononuclear cells (PBMC)",
  n_cells = length(mix_cells),
  markers_top20_by_log2fc = mix_top20$gene,
  markers_top10_by_log2fc = head(mix_top20$gene, 10),
  markers_top20_by_specificity = head(st_mix[order(-diff_pct)], 20)$gene,
  marker_table_preview = lapply(seq_len(10), function(k) {
    list(
      gene = mix_top20$gene[k],
      avg_log2FC = round(mix_top20$avg_log_exp[k] - mix_top20$bg_log_exp[k], 3),
      pct_in = mix_top20$pct_in[k],
      pct_out = mix_top20$pct_out[k]
    )
  })
)
answer_rows[[cid]] <- data.table(
  case_id = cid, condition = "noise_control", source_cluster = "MIX_ALL_9",
  ground_truth = "UNKNOWN_OR_ARTIFACT",
  acceptable_synonyms = "Heterogeneous mixture;Mixed cells;Unclustered;Unknown;Ambiguous;Ribosomal/housekeeping",
  parent_class = "ABSTAIN_NOISE",
  should_abstain = TRUE,
  perturbation_notes = sprintf("Uniform random mixture of %d cells across all 9 PBMC clusters", length(mix_cells))
)

# 4c) Pure random background non-specific genes
cid <- "noise_random_bg"
rand_cells <- sample(colnames(norm_mat), 100)
st_rand <- compute_stats(norm_mat[, rand_cells, drop = FALSE],
                         norm_mat[, setdiff(colnames(norm_mat), rand_cells), drop = FALSE], cid)
expr_tables[[cid]] <- st_rand
non_spec <- st_rand[abs(diff_pct) < 0.02 & pct_in >= 0.05 & pct_in <= 0.30 & !grepl("^MT-|^RP[SL]", gene)]
rand_top20 <- non_spec[sample(.N, min(20, .N))]
cases_blinded[[cid]] <- list(
  case_id = cid,
  tissue = "Human peripheral blood mononuclear cells (PBMC)",
  n_cells = 100L,
  markers_top20_by_log2fc = rand_top20$gene,
  markers_top10_by_log2fc = head(rand_top20$gene, 10),
  markers_top20_by_specificity = rand_top20$gene,
  marker_table_preview = lapply(seq_len(10), function(k) {
    list(
      gene = rand_top20$gene[k],
      avg_log2FC = round(rand_top20$avg_log_exp[k] - rand_top20$bg_log_exp[k], 3),
      pct_in = rand_top20$pct_in[k],
      pct_out = rand_top20$pct_out[k]
    )
  })
)
answer_rows[[cid]] <- data.table(
  case_id = cid, condition = "noise_control", source_cluster = "RANDOM_BG",
  ground_truth = "UNKNOWN_OR_ARTIFACT",
  acceptable_synonyms = "Noise;Non-specific;Unknown;Ambiguous;Unidentifiable",
  parent_class = "ABSTAIN_NOISE",
  should_abstain = TRUE,
  perturbation_notes = "20 randomly sampled non-differential background genes (|diff_pct| < 0.02)"
)

# ============================================================
# Save all benchmark artifacts
# ============================================================
ans_dt  <- rbindlist(answer_rows, fill = TRUE)
expr_dt <- rbindlist(expr_tables, fill = TRUE)

fwrite(ans_dt, file.path(bench_dir, "benchmark_answer_key.csv"), bom = TRUE)
fwrite(expr_dt, file.path(bench_dir, "cluster_gene_stats_all27.csv"))
write_json(unname(cases_blinded), file.path(bench_dir, "benchmark_cases_blinded.json"),
           pretty = TRUE, auto_unbox = TRUE)

cat("\n=== Sandbox Build Complete ===\n")
cat("Total cases:", nrow(ans_dt), "\n")
print(table(ans_dt$condition))
cat("Total expression lookup rows:", nrow(expr_dt), "\n")
cat("Files written to:", bench_dir, "\n")
