setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })

## ---- input ----
path <- "data/sensitivity_data/byod_descriptors.csv"                       # edit if needed
stopifnot(file.exists(path))
D  <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
zt <- D$z_tmod; zd <- D$z_degree; zs <- D$z_stability
truth <- as.logical(D$true_DE)

a_deg0  <- 0.5     # default coefficient on z(degree)
a_stab0 <- 0.6     # default coefficient on z(stability)
pct <- 0.30; K <- 50

## ---- helpers ----
score      <- function(a_deg, a_stab) zt + a_deg * zd + a_stab * zs
spearman   <- function(a, b) suppressWarnings(cor(rank(a), rank(b)))
topK_jac   <- function(oa, ob, K = 50) { A <- oa[seq_len(K)]; B <- ob[seq_len(K)]
length(intersect(A, B)) / length(union(A, B)) }
auc_recovery <- function(sc, truth) {           # rank-based AUC of score vs truth
  r <- rank(sc); rp <- r[truth]
  (sum(rp) - length(rp) * (length(rp) + 1) / 2) / (length(rp) * sum(!truth))
}

## ---- default ----
S0   <- score(a_deg0, a_stab0); ord0 <- order(-S0); auc0 <- auc_recovery(S0, truth)

## ---- perturb each fusion coefficient by +/-30% ----
res <- data.frame()
for (co in c("degree","stability")) {
  d0 <- if (co == "degree") a_deg0 else a_stab0
  for (sgn in c(+1, -1)) {
    v <- d0 * (1 + sgn * pct)
    S <- if (co == "degree") score(v, a_stab0) else score(a_deg0, v)
    res <- rbind(res, data.frame(
      coefficient  = paste0(co, " (", d0, ")"),
      perturbation = ifelse(sgn > 0, "+30%", "-30%"),
      value        = round(v, 4),
      spearman     = round(spearman(S0, S), 4),
      top50_jaccard= round(topK_jac(ord0, order(-S), K), 4),
      recovery_auc = round(auc_recovery(S, truth), 4)))
  }
}
cat(sprintf("Default discrimination score: recovery AUC = %.4f\n", auc0))
cat("=== BYOD fusion-coefficient sensitivity (+/-30%) ===\n")
print(res, row.names = FALSE, digits = 4)
cat(sprintf("\nMinimum Spearman = %.4f ; minimum top-50 Jaccard = %.3f ; recovery AUC range = [%.4f, %.4f]\n",
            min(res$spearman), min(res$top50_jaccard), min(res$recovery_auc), max(res$recovery_auc)))
write.csv(res, "byod_fusion_sensitivity.csv", row.names = FALSE)

## ---- figure: recovery AUC (points) + Spearman concordance, per perturbation ----
plt <- res |>
  mutate(row = paste0(coefficient, "  ", perturbation),
         row = factor(row, levels = rev(row)))
p <- ggplot(plt, aes(spearman, row, fill = perturbation)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept = 0.99, linetype = "dashed", colour = "grey60") +
  geom_text(aes(label = sprintf("AUC %.3f", recovery_auc)), hjust = 1.08, colour = "white", size = 3) +
  scale_fill_manual(values = c("+30%" = "#0072B2", "-30%" = "#D55E00"), name = NULL) +
  coord_cartesian(xlim = c(0.95, 1.0)) +
  labs(title = "BYOD discrimination-score fusion-coefficient sensitivity",
       subtitle = "one-at-a-time +/-30% perturbation of the (0.5, 0.6) coefficients",
       x = expression("Spearman " * rho * " (perturbed vs default ranking)"),
       y = "perturbed fusion coefficient") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top",
        panel.grid.major.x = element_line(colour = "grey92"))
p
ggsave("byod_fusion_sensitivity.png", p, width = 7, height = 4, dpi = 300, bg = "white")
ggsave("byod_fusion_sensitivity.pdf", p, width = 7, height = 4)
cat("Wrote byod_fusion_sensitivity.csv, byod_fusion_sensitivity.png and .pdf\n")
