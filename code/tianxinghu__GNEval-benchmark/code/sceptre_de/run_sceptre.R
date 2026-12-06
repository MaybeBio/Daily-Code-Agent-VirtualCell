#!/usr/bin/env Rscript
# Run sceptre on one dataset's exported inputs and write the discovery DE table.

suppressMessages({
  library(sceptre)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: run_sceptre.R <input_dir> <output_csv>")
indir <- args[[1]]
outcsv <- args[[2]]

do_parallel <- toupper(Sys.getenv("SCEPTRE_PARALLEL", "FALSE")) %in% c("TRUE", "1", "YES")
nproc_env <- Sys.getenv("SCEPTRE_NPROC", "")
nproc <- if (nzchar(nproc_env)) as.integer(nproc_env) else "auto"
cat(sprintf("[sceptre] parallel=%s n_processors=%s\n", do_parallel, as.character(nproc)))

read_mtx <- function(stem, ids_file) {
  m <- as(readMM(file.path(indir, stem)), "CsparseMatrix")
  ids <- readLines(file.path(indir, ids_file))
  rownames(m) <- ids
  m
}

response_matrix <- read_mtx("response_matrix.mtx", "response_ids.txt")
grna_matrix     <- read_mtx("grna_matrix.mtx", "grna_ids.txt")
grna_tdf        <- read.csv(file.path(indir, "grna_target_data_frame.csv"),
                            stringsAsFactors = FALSE)
discovery_pairs <- read.csv(file.path(indir, "discovery_pairs.csv"),
                            stringsAsFactors = FALSE)

meta_raw <- readLines(file.path(indir, "metadata.json"))
moi    <- if (any(grepl('"moi"\\s*:\\s*"high"', meta_raw))) "high" else "low"
has_nt <- any(grepl('"has_nt"\\s*:\\s*true', meta_raw))

cov_path <- file.path(indir, "cell_covariates.csv")
extra_cov <- NULL
if (file.exists(cov_path)) {
  extra_cov <- read.csv(cov_path, stringsAsFactors = TRUE)
  cat(sprintf("[sceptre] extra covariates: %s\n",
              paste(colnames(extra_cov), collapse = ", ")))
  if ("batch" %in% colnames(extra_cov)) {
    cat(sprintf("[sceptre] batch covariate: %d batches\n",
                length(unique(extra_cov$batch))))
  }
}

cat(sprintf("[sceptre] responses=%d cells=%d grnas=%d pairs=%d moi=%s has_nt=%s\n",
            nrow(response_matrix), ncol(response_matrix), nrow(grna_matrix),
            nrow(discovery_pairs), moi, has_nt))

# control group: use non-targeting cells when available + low MOI, else complement
control_group <- if (has_nt && moi == "low") "nt_cells" else "complement"

import_args <- list(
  response_matrix = response_matrix,
  grna_matrix     = grna_matrix,
  grna_target_data_frame = grna_tdf,
  moi             = moi
)
if (!is.null(extra_cov)) import_args$extra_covariates <- extra_cov
sceptre_object <- do.call(import_data, import_args)

form <- NULL
if (!is.null(extra_cov)) {
  num_terms <- c("log(response_depth_user)", "log(detected_genes_user)")
  if (moi == "high") {
    # avoid logging the binary grna_n_umis covariate, which would be a constant column
    num_terms <- c(num_terms, "log(grna_n_nonzero)", "log(grna_n_umis)")
  }
  terms <- if ("batch" %in% colnames(extra_cov)) c(num_terms, "batch") else num_terms
  form <- as.formula(paste("~", paste(terms, collapse = " + ")))
  cat("[sceptre] formula:", deparse(form), "\n")
}

sap_args <- list(
  sceptre_object  = sceptre_object,
  discovery_pairs = discovery_pairs,
  side            = "both",
  control_group   = control_group
)
if (!is.null(form)) sap_args$formula_object <- form
sceptre_object <- do.call(set_analysis_parameters, sap_args)

# deterministic assignment from our (near-binary) gRNA counts
sceptre_object <- assign_grnas(sceptre_object, method = "thresholding", threshold = 1)

sceptre_object <- run_qc(
  sceptre_object,
  response_n_umis_range    = c(0, 1),
  response_n_nonzero_range = c(0, 1),
  p_mito_threshold         = 1
)

tryCatch({
  funnel_in <- file.path(indir, "qc_funnel.csv")
  if (file.exists(funnel_in)) {
    fn <- read.csv(funnel_in, stringsAsFactors = FALSE)
    fn <- rbind(fn, data.frame(stage = "sceptre_run_qc",
                               n_cells = length(sceptre_object@cells_in_use)))
    raw <- fn$n_cells[[1]]
    fn$pct_of_raw  <- round(100 * fn$n_cells / raw, 2)
    fn$dropped     <- c(0L, diff(fn$n_cells) * -1L)
    fn$pct_of_prev <- round(100 * fn$n_cells / c(NA, head(fn$n_cells, -1)), 2)
    summary_csv <- file.path(dirname(outcsv), "qc_summary.csv")
    write.csv(fn, summary_csv, row.names = FALSE)
    cat(sprintf("[sceptre][qc] cell-retention funnel -> %s\n", summary_csv))
    for (i in seq_len(nrow(fn))) {
      cat(sprintf("[sceptre][qc]   %-28s %7d  (%.1f%% of raw)\n",
                  fn$stage[i], fn$n_cells[i], fn$pct_of_raw[i]))
    }
  } else {
    cat("[sceptre][qc] no qc_funnel.csv in input dir; re-export to get the funnel\n")
  }
}, error = function(e) cat("[sceptre][qc] funnel dump failed:", conditionMessage(e), "\n"))

qc_ok <- tryCatch({
  qc_csv <- file.path(dirname(outcsv), "sceptre_qc_details.csv")
  dpi <- sceptre_object@discovery_pairs_with_info
  write.csv(dpi, qc_csv, row.names = FALSE)
  cat(sprintf("[sceptre][qc] wrote per-pair QC table (%d rows, cols: %s) -> %s\n",
              nrow(dpi), paste(colnames(dpi), collapse = ", "), qc_csv))
  cat(sprintf("[sceptre][qc] thresholds: n_nonzero_trt>=%d, n_nonzero_cntrl>=%d\n",
              sceptre_object@n_nonzero_trt_thresh, sceptre_object@n_nonzero_cntrl_thresh))
  cat(sprintf("[sceptre][qc] discovery pairs: total=%d, pass_qc(n_ok)=%d (%.1f%%)\n",
              sceptre_object@n_discovery_pairs, sceptre_object@n_ok_discovery_pairs,
              100 * sceptre_object@n_ok_discovery_pairs / max(1L, sceptre_object@n_discovery_pairs)))
  cat(sprintf("[sceptre][qc] cells: in_use=%d of %d (removed by cellwise QC=%d)\n",
              length(sceptre_object@cells_in_use), ncol(sceptre_object@response_matrix),
              ncol(sceptre_object@response_matrix) - length(sceptre_object@cells_in_use)))
  if ("pass_qc" %in% colnames(dpi)) {
    # per-regulator pass rate: how many regulators are fully filtered out
    pr <- tapply(dpi$pass_qc, dpi$grna_target, function(x) mean(as.logical(x)))
    cat(sprintf("[sceptre][qc] regulators: total=%d, fully filtered (0%% pass)=%d\n",
                length(pr), sum(pr == 0)))
    # reasons among failing pairs
    fail <- dpi[!as.logical(dpi$pass_qc), , drop = FALSE]
    if (nrow(fail) > 0 && all(c("n_nonzero_trt", "n_nonzero_cntrl") %in% colnames(fail))) {
      lo_trt   <- sum(fail$n_nonzero_trt   < sceptre_object@n_nonzero_trt_thresh)
      lo_cntrl <- sum(fail$n_nonzero_cntrl < sceptre_object@n_nonzero_cntrl_thresh)
      cat(sprintf("[sceptre][qc] failing pairs=%d | trt below thresh=%d | cntrl below thresh=%d\n",
                  nrow(fail), lo_trt, lo_cntrl))
    }
  }
  TRUE
}, error = function(e) {
  cat("[sceptre][qc] diagnostics dump failed:", conditionMessage(e), "\n"); FALSE
})
if (toupper(Sys.getenv("SCEPTRE_QC_ONLY", "FALSE")) %in% c("TRUE", "1", "YES")) {
  cat("[sceptre][qc] SCEPTRE_QC_ONLY set — stopping after QC dump.\n")
  quit(save = "no", status = 0)
}
# -------------------------------------------------------------------------

# calibration check (negative-control NT pairs) — informative, non-fatal
cal_ok <- FALSE
if (has_nt) {
  cal_ok <- tryCatch({
    sceptre_object <- run_calibration_check(sceptre_object, parallel = do_parallel, n_processors = nproc)
    TRUE
  }, error = function(e) { cat("[sceptre] calibration check skipped:", conditionMessage(e), "\n"); FALSE })
}

sceptre_object <- run_discovery_analysis(sceptre_object, parallel = do_parallel, n_processors = nproc)

res <- get_result(sceptre_object, analysis = "run_discovery_analysis")
out <- data.frame(
  regulator         = res$grna_target,
  gene              = res$response_id,
  p_value           = res$p_value,
  log_2_fold_change = res$log_2_fold_change,
  stringsAsFactors  = FALSE
)
write.csv(out, outcsv, row.names = FALSE)
cat(sprintf("[sceptre] wrote %d rows -> %s\n", nrow(out), outcsv))

if (cal_ok) {
  cal <- get_result(sceptre_object, analysis = "run_calibration_check")
  cat(sprintf("[sceptre] calibration: %d NT pairs, median p=%.3f (want ~0.5)\n",
              nrow(cal), median(cal$p_value, na.rm = TRUE)))
}
