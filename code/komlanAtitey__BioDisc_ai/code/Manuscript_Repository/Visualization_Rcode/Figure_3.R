
setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
  library(scales); library(forcats)
})
METRICS <- Sys.getenv("METRICS", "data/results_baseline/baseline_comparison_moderated.csv")
OUT <- "figures_baseline"; dir.create(OUT, showWarnings = FALSE)
TAB <- "tables_baseline";  dir.create(TAB, showWarnings = FALSE)
message("Using metrics file: ", METRICS)

## biodisc_mod now included; cairo_pdf handles Unicode (Δ, −)
DEV <- if (capabilities("cairo")) cairo_pdf else pdf
MCOL <- c(lfc = "#8A8F98", welch_t = "#4C72B0", limma = "#55A868",
          biodisc = "#E8853A", biodisc_mod = "#C44E9C")
MLAB <- c(lfc = "LFC", welch_t = "Welch t", limma = "limma",
          biodisc = "BioDisc", biodisc_mod = "BioDisc+eBayes")
theme_set(theme_minimal(base_size = 12) +
            theme(panel.grid.minor = element_blank(),
                  plot.title = element_text(face = "bold", size = 13),
                  plot.subtitle = element_text(color = "grey35", size = 10),
                  strip.text = element_text(face = "bold"), legend.position = "bottom"))
cp_ci <- function(x) { x <- x[!is.na(x)]; n <- length(x)
if (n == 0) return(c(acc = NA, lo = NA, hi = NA, n = 0))
bt <- binom.test(sum(x), n); c(acc = sum(x)/n, lo = bt$conf.int[1], hi = bt$conf.int[2], n = n) }
save_pdf <- function(path, plot, w, h) ggsave(path, plot, width = w, height = h, device = DEV)

d <- read.csv(METRICS, stringsAsFactors = FALSE)
d <- d[d$status == "ok" & d$method %in% names(MLAB) & d$basis %in% c("effect","significance"), ]
tb <- function(v) tolower(as.character(v)) %in% c("true","1","yes")
d$direction_correct <- ifelse(is.na(d$direction_correct) | d$direction_correct=="", NA, tb(d$direction_correct))
d$in_top10 <- tb(d$in_top10)
for (c_ in c("perturbed_mrr","target_recovery_auc")) d[[c_]] <- suppressWarnings(as.numeric(d[[c_]]))
d$method <- factor(d$method, levels = names(MLAB))
d$basis_lab <- factor(d$basis, levels = c("effect","significance"),
                      labels = c("effect-size basis","significance basis"))
mp <- levels(droplevels(d$method))

#===============================================================================
# Figure 3a: per-method top-10 + MRR, faceted by basis
#===============================================================================
t10 <- d %>% group_by(method, basis_lab) %>%
  summarise(t = list(cp_ci(in_top10)), .groups="drop") %>%
  mutate(acc=sapply(t,`[[`,"acc"), lo=sapply(t,`[[`,"lo"), hi=sapply(t,`[[`,"hi")) %>% select(-t)

# Split data
t10_effect <- t10[t10$basis_lab == levels(t10$basis_lab)[1], ]
t10_sig    <- t10[t10$basis_lab == levels(t10$basis_lab)[2], ]
fig_effect <- ggplot(t10_effect,
                     aes(method, acc, fill = method)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2) +
  geom_text(aes(label = sprintf("%.2f", acc)),
            vjust = -0.4,
            size = 5) +
  scale_fill_manual(values = MCOL, guide = "none") +
  scale_x_discrete(labels = MLAB) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(
    title = "Top-10 Recovery of the Perturbed Gene (Effect-Size Basis)",
    x = NULL,
    y = "Fraction"
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    axis.title = element_text(size = 18),
    axis.text.x = element_text(size = 14, angle = 20, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8)
  )

fig_effect 

#===============================================================================
# Figure 3b: THE moderation result (significance-basis MRR)
#===============================================================================
sig <- d %>% filter(basis=="significance") %>% group_by(method) %>%
  summarise(mrr=mean(perturbed_mrr,na.rm=TRUE), top10=mean(in_top10,na.rm=TRUE), .groups="drop")
sig$method <- factor(sig$method, levels=c("welch_t","biodisc","biodisc_mod","limma"))
sig <- sig[!is.na(sig$method),]
limma_mrr <- sig$mrr[sig$method=="limma"]

b2 <- ggplot(sig, aes(method, mrr, fill = method)) +
  geom_col(width = 0.62) +
  geom_hline(
    yintercept = limma_mrr,
    linetype = "dashed",
    color = "#55A868",
    linewidth = 1
  ) +
  geom_text(
    aes(label = sprintf("%.3f", mrr)),
    vjust = -0.4,
    size = 5
  ) +
  annotate(
    "segment",
    x = "biodisc",
    xend = "biodisc_mod",
    y = 0.30,
    yend = 0.30,
    arrow = arrow(length = unit(0.22, "cm")),
    color = "#C44E9C",
    linewidth = 0.8
  ) +
  annotate(
    "text",
    x = 2.5,
    y = 0.33,
    label = "+ eBayes moderation",
    size = 5,
    color = "#C44E9C"
  ) +
  scale_fill_manual(values = MCOL, guide = "none") +
  scale_x_discrete(labels = MLAB) +
  coord_cartesian(ylim = c(0, 0.62)) +
  labs(
    title = "Figure B2 | Empirical-Bayes moderation brings BioDisc to parity with limma",
    subtitle = "Significance-basis MRR (n = 1,791); dashed line = limma. BioDisc 0.254 → BioDisc+eBayes 0.519 = limma",
    x = "Method",
    y = "Mean Reciprocal Rank (significance basis)"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    plot.subtitle = element_text(size = 15),
    axis.title = element_text(size = 17, face = "bold"),
    axis.text = element_text(size = 15),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8)
  )
b2    


#===============================================================================
# Figure 3c
#===============================================================================
paired <- list()
for (bas in unique(d$basis)) for (m in c("biodisc","biodisc_mod","welch_t")) {
  w <- d %>% filter(basis==bas) %>% select(perturbation, method, perturbed_mrr) %>%
    pivot_wider(names_from=method, values_from=perturbed_mrr)
  if (!all(c("limma",m) %in% names(w))) next
  keep <- is.finite(w[["limma"]]) & is.finite(w[[m]]); if (sum(keep)<5) next
  diff <- w[[m]][keep]-w[["limma"]][keep]
  p <- tryCatch(suppressWarnings(wilcox.test(w[[m]][keep], w[["limma"]][keep], paired=TRUE)$p.value),
                error=function(e) NA)
  paired[[paste(bas,m)]] <- data.frame(basis=bas, method=m, delta=mean(diff),
                                       p=ifelse(all(diff==0), NA, p), n=sum(keep))
}
paired <- do.call(rbind, paired); paired$q <- p.adjust(paired$p,"BH")
paired$method <- factor(paired$method, levels=names(MLAB))
write.csv(paired, file.path(TAB,"paired_vs_limma.csv"), row.names=FALSE)


b4_effect <- ggplot(
  subset(paired, basis == "effect"),
  aes(method, delta, fill = abs(delta) < 1e-9)
) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = 0, linewidth = 0.8, color = "black") +
  geom_text(
    aes(
      label = ifelse(
        abs(delta) < 1e-9,
        "d = 0 (identical)",
        sprintf("d = %.3f\nq = %.0e", delta, q)
      )
    ),
    vjust = ifelse(subset(paired, basis == "effect")$delta >= 0, -0.3, 1.15),
    size = 4.5
  ) +
  scale_fill_manual(
    values = c(`TRUE` = "#55A868", `FALSE` = "#C44E9C"),
    guide = "none"
  ) +
  scale_x_discrete(labels = MLAB) +
  coord_flip() +
  labs(
    title = "Figure B4A | Paired Difference vs Limma (Effect-Size Ranking)",
    subtitle = "Comparison based on recovery using effect-size ranking",
    x = "Method",
    y = "Mean Per-Perturbation MRR Difference (Method − Limma)"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    plot.subtitle = element_text(size = 16),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 15),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.line = element_line(color = "black")
  )
b4_effect

b4_significance <- ggplot(
  subset(paired, basis == "significance"),
  aes(method, delta, fill = abs(delta) < 1e-9)
) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = 0, linewidth = 0.8, color = "black") +
  geom_text(
    aes(
      label = ifelse(
        abs(delta) < 1e-9,
        "d = 0 (identical)",
        sprintf("d = %.3f\nq = %.0e", delta, q)
      )
    ),
    vjust = ifelse(subset(paired, basis == "significance")$delta >= 0, -0.3, 1.15),
    size = 4.5
  ) +
  scale_fill_manual(
    values = c(`TRUE` = "#55A868", `FALSE` = "#C44E9C"),
    guide = "none"
  ) +
  scale_x_discrete(labels = MLAB) +
  coord_flip() +
  labs(
    title = "Figure B4B | Paired Difference vs Limma (Significance Ranking)",
    subtitle = "Comparison based on statistical-significance ranking",
    x = "Method",
    y = "Mean Per-Perturbation MRR Difference (Method − Limma)"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    plot.subtitle = element_text(size = 16),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 15),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.line = element_line(color = "black")
  )
b4_significance



