#!/usr/bin/env Rscript
# Run a handful of v1qs questions through cbb_run_question() against a
# locally-served model (e.g. gpt-oss-20b via llama-server + Pi on the A100),
# and record each answer/usage/timing. Not a scored benchmark run -- v1qs
# carries no ground-truth answer column -- just a way to exercise CBBBioc
# end to end against a real backend and inspect what comes back.
#
# Usage:
#   Rscript run-v1qs-examples.R [out_dir]
#
# Env vars (all optional):
#   CBB_MODEL         Pi model string, default "llama-cpp/gpt-oss-20b"
#                      (matches the "llama-cpp" provider + alias that
#                      t4-coder.sh install writes into ~/.pi/agent/models.json)
#   CBB_QUESTION_IDS   space-separated question_ids, default a small
#                      3-question sample spanning Epigenomics/Single-cell/
#                      Transcriptomics, all with files staged locally (no
#                      internet_required) so the only network use is the
#                      one-time BiocFileCache download of each file
#   CBB_TIMEOUT_MIN    per-question timeout_minutes, default 30
#   CBB_PI_PATH        path to the pi executable, default "pi" (via PATH)

suppressMessages(library(CBBBioc))

args = commandArgs(trailingOnly = TRUE)
out_dir = if (length(args) >= 1) args[[1]] else file.path(tempdir(), "v1qs-run")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

model = Sys.getenv("CBB_MODEL", "llama-cpp/gpt-oss-20b")
question_ids = strsplit(
  Sys.getenv("CBB_QUESTION_IDS",
             "bedtools-ops-q1 covid-patient-q1 gtf-5-utr-median-len-q1"),
  "\\s+")[[1]]
timeout_minutes = as.numeric(Sys.getenv("CBB_TIMEOUT_MIN", "30"))
pi_path = Sys.getenv("CBB_PI_PATH", "pi")

cat(sprintf("CBBBioc %s | model=%s | timeout=%g min | out_dir=%s\n",
            as.character(packageVersion("CBBBioc")), model, timeout_minutes, out_dir))
cat(sprintf("questions: %s\n\n", paste(question_ids, collapse = ", ")))

bfc = cbb_filecache()
rows = list()

for (qid in question_ids) {
  cat(sprintf("=== %s ===\n", qid))
  trace_file = file.path(out_dir, sprintf("%s.trace.jsonl", qid))
  t0 = Sys.time()
  res = tryCatch(
    cbb_run_question(qid, model = model, base_dir = out_dir,
                      timeout_minutes = timeout_minutes, overwrite = TRUE,
                      bfc = bfc, pi_path = pi_path, trace_file = trace_file),
    error = function(e) {
      cat(sprintf("  FAILED: %s\n", conditionMessage(e)))
      NULL
    })

  if (is.null(res)) {
    rows[[qid]] = data.frame(question_id = qid, model = model, answer = NA,
                              input_tokens = NA, output_tokens = NA,
                              elapsed_secs = as.numeric(difftime(Sys.time(), t0, units = "secs")),
                              error = TRUE)
    next
  }

  cat(sprintf("  answer: %s\n", res$answer))
  cat(sprintf("  tokens: in=%d out=%d  elapsed=%.1fs\n",
              res$usage$input_tokens, res$usage$output_tokens, res$elapsed_secs))
  cat(sprintf("  trace:  %s\n\n", trace_file))

  rows[[qid]] = data.frame(question_id = qid, model = model, answer = res$answer,
                            input_tokens = res$usage$input_tokens,
                            output_tokens = res$usage$output_tokens,
                            elapsed_secs = res$elapsed_secs, error = FALSE)
}

summary_df = do.call(rbind, rows)
csv_path = file.path(out_dir, "summary.csv")
write.csv(summary_df, csv_path, row.names = FALSE)
cat(sprintf("Wrote summary: %s\n", csv_path))
print(summary_df)
