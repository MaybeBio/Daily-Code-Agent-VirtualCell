setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()


suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

## ---- input ----
scores_path <- "data/sensitivity_data/alg2_hypothesis_scores.csv"          # edit path if needed
stopifnot(file.exists(scores_path))
X   <- read.csv(scores_path, stringsAsFactors = FALSE, check.names = FALSE)
mat <- as.matrix(X[, c("P","E","T","Nterm")])

w0   <- c(P = 0.40, E = 0.25, T = 0.20, Nterm = 0.15)  # default confidence weights
dims <- names(w0)
pct  <- 0.30                                            # +/-30% perturbation
K    <- 10                                              # top-K for Jaccard

## ---- helpers ----
spearman <- function(a, b) suppressWarnings(cor(rank(a), rank(b)))
topK_jac <- function(oa, ob, K = 10) {
  A <- oa[seq_len(K)]; B <- ob[seq_len(K)]
  length(intersect(A, B)) / length(union(A, B))
}

## ---- default ranking ----
score0 <- as.numeric(mat %*% w0)
ord0   <- order(-score0)

## ---- one-at-a-time weight perturbation ----
res <- data.frame(dimension = dims, default_weight = as.numeric(w0),
                  spearman_plus30 = NA, spearman_minus30 = NA,
                  top10_jaccard_plus30 = NA, top10_jaccard_minus30 = NA)
for (i in seq_along(dims)) {
  for (sgn in c(+1, -1)) {
    w <- w0; w[i] <- w[i] * (1 + sgn * pct); w <- w / sum(w)   # renormalize to simplex
    s <- as.numeric(mat %*% w); ord <- order(-s)
    if (sgn > 0) {
      res$spearman_plus30[i]      <- spearman(score0, s)
      res$top10_jaccard_plus30[i] <- topK_jac(ord0, ord, K)
    } else {
      res$spearman_minus30[i]      <- spearman(score0, s)
      res$top10_jaccard_minus30[i] <- topK_jac(ord0, ord, K)
    }
  }
}
cat("=== Algorithm 2 dimension-weight sensitivity (+/-30%) ===\n")
print(res, row.names = FALSE, digits = 4)
rho_floor <- min(res$spearman_plus30, res$spearman_minus30)
cat(sprintf("\nMinimum Spearman across all perturbations: %.4f  (reported floor: rho >= %.3f)\n",
            rho_floor, floor(rho_floor * 1000) / 1000))
write.csv(res, "alg2_weight_sensitivity.csv", row.names = FALSE)

## ---- figure: Spearman concordance per perturbed dimension (+30% and -30%) ----
plt <- data.frame(
  dimension = factor(rep(dims, 2), levels = rev(dims)),
  direction = rep(c("+30% weight","-30% weight"), each = length(dims)),
  spearman  = c(res$spearman_plus30, res$spearman_minus30))

p <- ggplot(plt, aes(spearman, dimension, fill = direction)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_vline(xintercept = 0.99, linetype = "dashed", colour = "grey60") +
  scale_fill_manual(values = c("+30% weight" = "#0072B2", "-30% weight" = "#D55E00"), name = NULL) +
  coord_cartesian(xlim = c(0.95, 1.0)) +
  labs(title = "Algorithm 2 confidence-weight sensitivity",
       subtitle = "one-at-a-time +/-30% perturbation, simplex-renormalized",
       x = expression("Spearman " * rho * " (perturbed vs default ranking)"),
       y = "perturbed confidence dimension") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "top",
        panel.grid.major.x = element_line(colour = "grey92"))
p
ggsave("alg2_weight_sensitivity.png", p, width = 6.5, height = 4.2, dpi = 300, bg = "white")
ggsave("alg2_weight_sensitivity.pdf", p, width = 6.5, height = 4.2)
cat("Wrote alg2_weight_sensitivity.csv, alg2_weight_sensitivity.png and .pdf\n")
