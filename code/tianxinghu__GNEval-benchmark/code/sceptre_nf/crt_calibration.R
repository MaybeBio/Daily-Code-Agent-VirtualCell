#!/usr/bin/env Rscript
# In-memory CRT calibration check (the ondisc path does not allow CRT).

suppressMessages({ library(sceptre); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE)
indir <- args[[1]]
resamp <- if (length(args) >= 2) args[[2]] else "crt"

do_parallel <- toupper(Sys.getenv("SCEPTRE_PARALLEL", "TRUE")) %in% c("TRUE","1","YES")
nproc <- { e <- Sys.getenv("SCEPTRE_NPROC",""); if (nzchar(e)) as.integer(e) else "auto" }
cat(sprintf("[crt] resampling=%s parallel=%s nproc=%s\n", resamp, do_parallel, as.character(nproc)))

read_mtx <- function(stem, ids) {
  m <- as(readMM(file.path(indir, stem)), "CsparseMatrix")
  rownames(m) <- readLines(file.path(indir, ids)); m
}
response_matrix <- read_mtx("response_matrix.mtx", "response_ids.txt")
grna_matrix     <- read_mtx("grna_matrix.mtx", "grna_ids.txt")
grna_tdf        <- read.csv(file.path(indir, "grna_target_data_frame.csv"), stringsAsFactors = FALSE)
discovery_pairs <- read.csv(file.path(indir, "discovery_pairs.csv"), stringsAsFactors = FALSE)
extra_cov       <- read.csv(file.path(indir, "cell_covariates.csv"), stringsAsFactors = TRUE)
meta            <- readLines(file.path(indir, "metadata.json"), warn = FALSE)
moi    <- if (any(grepl('"moi"\\s*:\\s*"high"', meta))) "high" else "low"
has_nt <- any(grepl('"has_nt"\\s*:\\s*true', meta))
cat(sprintf("[crt] responses=%d cells=%d grnas=%d moi=%s has_nt=%s\n",
            nrow(response_matrix), ncol(response_matrix), nrow(grna_matrix), moi, has_nt))

# custom full-transcriptome depth formula (same as build_inputs.R / run_sceptre.R)
num_terms <- c("log(response_depth_user)", "log(detected_genes_user)")
if (moi == "high") num_terms <- c(num_terms, "log(grna_n_nonzero)", "log(grna_n_umis)")
terms <- if ("batch" %in% colnames(extra_cov)) c(num_terms, "batch") else num_terms
form <- as.formula(paste("~", paste(terms, collapse = " + ")))
cat("[crt] formula:", deparse(form), "\n")
control_group <- if (has_nt && moi == "low") "nt_cells" else "complement"

so <- import_data(response_matrix = response_matrix, grna_matrix = grna_matrix,
                  grna_target_data_frame = grna_tdf, moi = moi, extra_covariates = extra_cov)
so <- set_analysis_parameters(so, discovery_pairs = discovery_pairs, side = "both",
                              control_group = control_group, formula_object = form,
                              resampling_mechanism = resamp)
so <- assign_grnas(so, method = "thresholding", threshold = 1)
so <- run_qc(so, response_n_umis_range = c(0,1), response_n_nonzero_range = c(0,1),
             p_mito_threshold = 1)
so <- run_calibration_check(so, n_calibration_pairs = 5000,
                            parallel = do_parallel, n_processors = nproc)
cal <- get_result(so, analysis = "run_calibration_check")
cat(sprintf("\n[crt] RESULT resampling=%s: NT pairs=%d  median p=%.3f  frac p<0.05=%.3f  (want 0.5/0.05)\n",
            resamp, nrow(cal), median(cal$p_value, na.rm = TRUE), mean(cal$p_value < 0.05, na.rm = TRUE)))
