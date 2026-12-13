setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(patchwork) })

d <- read.csv("data/sensitivity_data/weight_sensitivity_results.csv", stringsAsFactors = FALSE)

BLUE <- "#0072B2"; ORANGE <- "#D55E00"; GREEN <- "#1A7F37"

## ---- Panel a: Algorithm-1 tornado (top-10 ranking disruption = 1 - Jaccard) ----
a1 <- d |>
  filter(alg == "A1") |>
  transmute(component,
            `+30% weight` = 1 - jac_plus,
            `-30% weight` = 1 - jac_minus) |>
  pivot_longer(-component, names_to = "direction", values_to = "disruption") |>
  mutate(component = factor(component, levels = rev(c("L","P","C","R","Re","S"))))

pA <- ggplot(a1, aes(disruption, component, fill = direction)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62) +
  scale_fill_manual(values = c("+30% weight" = BLUE, "-30% weight" = ORANGE), name = NULL) +
  coord_cartesian(xlim = c(0, 0.35)) +
  labs(title = "a  Mechanism-weight rank sensitivity (Alg 1)",
       x = "top-10 ranking disruption  (1 - Jaccard vs default)",
       y = "perturbed evidence weight") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12),
        axis.title = element_text(size = 11),
        legend.position = "top", panel.grid.major.x = element_line(colour = "grey92"))

## ---- Panel b: full-ranking concordance (Spearman under +30%), both algorithms ----
b <- d |>
  transmute(label = paste0(alg, ":", component), spearman_plus) |>
  mutate(label = factor(label, levels = rev(label)))

pB <- ggplot(b, aes(spearman_plus, label)) +
  geom_col(fill = GREEN, width = 0.68, alpha = 0.85) +
  geom_vline(xintercept = 0.99, linetype = "dashed", colour = "grey60") +
  coord_cartesian(xlim = c(0.95, 1.0)) +
  labs(title = "b  Full-ranking concordance (+30% perturbation)",
       x = expression("Spearman " * rho * " (perturbed vs default ranking)"),
       y = "algorithm : evidence weight") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12),
        axis.title = element_text(size = 11),
        axis.text.y = element_text(size = 8),
        panel.grid.major.x = element_line(colour = "grey92"))

p <- pA + pB + plot_layout(widths = c(1, 1))
p <- p + plot_annotation(
  title = "Evidence-weight sensitivity of Algorithms 1 & 2 (one-at-a-time +/-30%, simplex-renormalized)",
  caption = "Deterministic on the published scoring formulas; ranking is highly stable (Spearman rho >= 0.99) - no single weight dominates prioritization.",
  theme = theme(plot.title = element_text(face = "bold", size = 13),
                plot.caption = element_text(size = 8, colour = "#666666")))
print(p)
pA
pB

