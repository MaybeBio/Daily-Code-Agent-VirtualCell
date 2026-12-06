#!/usr/bin/env Rscript
# Build ondisc inputs for the sceptre Nextflow pipeline from sceptre_input/.

suppressMessages({
  library(sceptre)
  library(Matrix)
  library(ondisc)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: build_inputs.R <sceptre_input_dir> <nf_input_dir>")
indir  <- args[[1]]
outdir <- args[[2]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

read_mtx <- function(stem, ids_file) {
  m <- as(readMM(file.path(indir, stem)), "CsparseMatrix")
  rownames(m) <- readLines(file.path(indir, ids_file))
  m
}

response_matrix <- read_mtx("response_matrix.mtx", "response_ids.txt")
grna_matrix     <- read_mtx("grna_matrix.mtx", "grna_ids.txt")
grna_tdf        <- read.csv(file.path(indir, "grna_target_data_frame.csv"),
                            stringsAsFactors = FALSE)
discovery_pairs <- read.csv(file.path(indir, "discovery_pairs.csv"),
                            stringsAsFactors = FALSE)

meta_raw <- readLines(file.path(indir, "metadata.json"), warn = FALSE)
moi    <- if (any(grepl('"moi"\\s*:\\s*"high"', meta_raw))) "high" else "low"
has_nt <- any(grepl('"has_nt"\\s*:\\s*true', meta_raw))

# ── (1) extra covariates: full-transcriptome depth (+ batch) ────────────────
cov_path  <- file.path(indir, "cell_covariates.csv")
extra_cov <- NULL
if (file.exists(cov_path)) {
  extra_cov <- read.csv(cov_path, stringsAsFactors = TRUE)
  cat(sprintf("[build] extra covariates: %s\n", paste(colnames(extra_cov), collapse = ", ")))
}

cat(sprintf("[build] responses=%d cells=%d grnas=%d pairs=%d moi=%s has_nt=%s\n",
            nrow(response_matrix), ncol(response_matrix), nrow(grna_matrix),
            nrow(discovery_pairs), moi, has_nt))

# ── (3) control group ───────────────────────────────────────────────────────
control_group <- if (has_nt && moi == "low") "nt_cells" else "complement"
cat(sprintf("[build] control_group=%s\n", control_group))

# ── import, ondisc-backed (pipeline requires .odm) ──────────────────────────
import_args <- list(
  response_matrix = response_matrix,
  grna_matrix     = grna_matrix,
  grna_target_data_frame = grna_tdf,
  moi                = moi,
  use_ondisc         = TRUE,
  directory_to_write = outdir
)
if (!is.null(extra_cov)) import_args$extra_covariates <- extra_cov
sceptre_object <- do.call(import_data, import_args)

form <- NULL
if (!is.null(extra_cov)) {
  num_terms <- c("log(response_depth_user)", "log(detected_genes_user)")
  if (moi == "high") {
    num_terms <- c(num_terms, "log(grna_n_nonzero)", "log(grna_n_umis)")
  }
  terms <- if ("batch" %in% colnames(extra_cov)) c(num_terms, "batch") else num_terms
  form  <- as.formula(paste("~", paste(terms, collapse = " + ")))
  cat("[build] formula:", deparse(form), "\n")
}

sap_args <- list(
  sceptre_object  = sceptre_object,
  discovery_pairs = discovery_pairs,
  side            = "both",
  control_group   = control_group
)
if (!is.null(form)) sap_args$formula_object <- form
sceptre_object <- do.call(set_analysis_parameters, sap_args)

saveRDS(sceptre_object, file.path(outdir, "sceptre_object.rds"))
saveRDS(discovery_pairs, file.path(outdir, "discovery_pairs.rds"))
if (!is.null(form)) saveRDS(form, file.path(outdir, "formula.rds"))

odm_files <- list.files(outdir, pattern = "\\.odm$", full.names = TRUE)
resp_odm  <- grep("grna", odm_files, invert = TRUE, value = TRUE)[1]
grna_odm  <- grep("grna", odm_files, value = TRUE)[1]
writeLines(c(
  sprintf("CONTROL_GROUP=%s", control_group),
  sprintf("MOI=%s", moi),
  sprintf("N_PAIRS=%d", nrow(discovery_pairs)),
  sprintf("N_CELLS=%d", ncol(response_matrix)),
  sprintf("RESPONSE_ODM=%s", if (is.na(resp_odm)) "" else normalizePath(resp_odm)),
  sprintf("GRNA_ODM=%s", if (is.na(grna_odm)) "" else normalizePath(grna_odm)),
  sprintf("FORMULA_RDS=%s", if (is.null(form)) "" else normalizePath(file.path(outdir, "formula.rds")))
), file.path(outdir, "nf_params.sh"))

cat("[build] wrote ->", outdir, "\n")
cat("[build] files:", paste(list.files(outdir), collapse = ", "), "\n")
