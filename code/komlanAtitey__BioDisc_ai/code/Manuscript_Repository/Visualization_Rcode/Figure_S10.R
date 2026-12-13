setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

res <- read.csv("data/sensitivity_data/d0_sensitivity_results.csv", stringsAsFactors = FALSE)
d0  <- res$d0
default_d0 <- 4

BLUE   <- "#1F77B4"   # recovery AUC
ORANGE <- "#D55E00"   # ranking stability
GREEN  <- "#2E7D32"   # shrinkage regime
GREY   <- "#8a8f98"

draw <- function() {
  layout(matrix(1:2, 1, 2))
  par(oma = c(1, 1, 3.2, 1))
  
  ## ---- Panel a: recovery AUC (left) + top-50 Jaccard (right) vs d0 ----
  par(mar = c(5, 5, 4, 5))
  plot(d0, res$recovery_auc, log = "x", type = "b", pch = 19, col = BLUE,
       cex = 1.4, lwd = 2, xlab = "", ylab = "", axes = FALSE,
       ylim = range(pretty(res$recovery_auc)))
  axis(1, at = c(0.1, 0.5, 5, 50), labels = c("0.1","0.5","5.0","50.0"))
  axis(2, col = BLUE, col.axis = BLUE, las = 1)
  mtext("recovery AUC", side = 2, line = 3.2, col = BLUE, cex = 1.05)
  box()
  abline(v = default_d0, lty = 2, col = GREY)
  text(default_d0, min(res$recovery_auc), "default  d0 = 4",
       pos = 4, cex = 0.85, col = GREY)
  # overlay ranking stability on the right axis
  par(new = TRUE)
  plot(d0, res$top50_jaccard, log = "x", type = "b", pch = 15, col = ORANGE,
       cex = 1.3, lwd = 2, lty = 2, axes = FALSE, xlab = "", ylab = "",
       ylim = c(0, 1))
  axis(4, col = ORANGE, col.axis = ORANGE, las = 1)
  mtext("top-50 ranking stability (Jaccard)", side = 4, line = 3.2,
        col = ORANGE, cex = 1.05)
  mtext(expression("prior degrees of freedom  " * d[0] * "  (log scale)"),
        side = 1, line = 3, col = BLUE, cex = 1.05)
  title(main = expression(bold("a") * "  eBayes moderation " * d[0] *
                            ": recovery & stability"), adj = 0, cex.main = 1.15)
  
  ## ---- Panel b: mean |moderated T| (shrinkage regime) vs d0 ----
  par(mar = c(5, 5, 4, 2))
  plot(d0, res$mean_absT, log = "x", type = "b", pch = 19, col = GREEN,
       cex = 1.5, lwd = 2, xlab = "", ylab = "", axes = FALSE)
  axis(1, at = c(0.1, 0.5, 5, 50), labels = c("0.1","0.5","5.0","50.0"))
  axis(2, las = 1); box()
  mtext("mean |moderated T|", side = 2, line = 3.2, cex = 1.05)
  mtext(expression("prior degrees of freedom  " * d[0] * "  (log scale)"),
        side = 1, line = 3, cex = 1.05)
  abline(v = default_d0, lty = 2, col = GREY)
  text(min(d0), res$mean_absT[1], "under-moderated\n(\u2248 raw variance)",
       pos = 4, cex = 0.8, col = GREY)
  text(max(d0), res$mean_absT[length(d0)], "(\u2248 pooled variance)",
       pos = 2, cex = 0.8, col = GREY)
  title(main = expression(bold("b") * "  Shrinkage regime across " * d[0]),
        adj = 0, cex.main = 1.15)
  
  ## ---- overall title + honest footnote ----
  mtext(expression(bold("Sensitivity of the BYOD empirical-Bayes moderation to the prior degrees of freedom " * d[0])),
        outer = TRUE, cex = 1.25, line = 0.6)
  mtext("Synthetic benchmark with known ground truth (n = 6 + 6, 2000 features, 200 true DE); deterministic. Recovery AUC is stable across a 1000\u00d7 d0 range; ranking is most stable near the default.",
        outer = TRUE, side = 1, cex = 0.72, font = 3, col = "#666666", line = -0.4)
}

png("d0_sensitivity.png", width = 12, height = 5, units = "in", res = 200, bg = "white")
draw(); dev.off()
pdf("d0_sensitivity.pdf", width = 12, height = 5); draw(); dev.off()
cat("Wrote d0_sensitivity.png and d0_sensitivity.pdf\n")
