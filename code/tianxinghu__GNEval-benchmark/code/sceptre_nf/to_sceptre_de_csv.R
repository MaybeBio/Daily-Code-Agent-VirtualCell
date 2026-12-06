#!/usr/bin/env Rscript
# Convert Nextflow sceptre results into the sceptre_de.csv read by pert_val.py.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: to_sceptre_de_csv.R <nf_output_dir> <out_csv>")
nfdir <- args[[1]]
outcsv <- args[[2]]

res_fp <- file.path(nfdir, "results_run_discovery_analysis.rds")
if (!file.exists(res_fp)) stop("missing ", res_fp)
res <- readRDS(res_fp)

out <- data.frame(
  regulator         = res$grna_target,
  gene              = res$response_id,
  p_value           = res$p_value,
  log_2_fold_change = res$log_2_fold_change,
  stringsAsFactors  = FALSE
)
write.csv(out, outcsv, row.names = FALSE)
cat(sprintf("[to_csv] wrote %d rows (%d regulators, %d non-NA p) -> %s\n",
            nrow(out), length(unique(out$regulator)),
            sum(!is.na(out$p_value)), outcsv))

# calibration summary, mirroring run_sceptre.R's final log line
cal_fp <- file.path(nfdir, "results_run_calibration_check.rds")
if (file.exists(cal_fp)) {
  cal <- readRDS(cal_fp)
  cat(sprintf("[to_csv] calibration: %d NT pairs, median p=%.3f (want ~0.5)\n",
              nrow(cal), median(cal$p_value, na.rm = TRUE)))
}
