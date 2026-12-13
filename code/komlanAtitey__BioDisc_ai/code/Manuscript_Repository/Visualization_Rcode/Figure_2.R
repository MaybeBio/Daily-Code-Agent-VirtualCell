setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()


suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
  library(scales); library(forcats)
})

## ---- parameters (edit here; the plotting workflow never changes) -----------
## auto-select the most complete metrics file (BYOD run > pseudobulk-only > smoke)
.pick_metrics <- function() {
  env <- Sys.getenv("METRICS", "")
  if (nzchar(env) && file.exists(env)) return(env)
  for (f in c("data/results_pertubation/metrics_byod.csv", "results_pertubation/tf_smoke.csv",
              "data/results_pertubation/perturbation_metrics.csv")) {
    if (file.exists(f)) return(f)
  }
  stop("no metrics CSV found in results_pertubation/")
}
METRICS <- .pick_metrics()
message("Using metrics file: ", METRICS)
OUT           <- "data/figures_validation"; dir.create(OUT, showWarnings = FALSE)
TAB           <- "data/tables_validation";  dir.create(TAB, showWarnings = FALSE)
BASELINE_FLOOR<- as.numeric(Sys.getenv("BASELINE_FLOOR", "0.2"))   # underpowered below this
MIN_TARGET_N  <- as.integer(Sys.getenv("MIN_TARGET_N", "20"))      # min TFs to de-stamp FigD
TOPK          <- c(1, 5, 10, 30)
set.seed(7)

`%||%` <- function(a, b) if (is.null(a)) b else a

theme_bd <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(color = "grey35", size = 10),
        legend.position = "bottom")
theme_set(theme_bd)
C_ALL <- "#4C72B0"; C_POW <- "#55A868"; C_UND <- "#C44E9C"; C_NULL <- "#8A8F98"; C_TR <- "#E8853A"

stamp <- function(g, on, label = "PRELIMINARY - n too small; re-run after re-split") {
  if (!on) return(g)
  g + annotate("text", x = Inf, y = Inf, hjust = 1.04, vjust = 1.5, label = label,
               color = "red", alpha = .55, size = 3.6, fontface = "bold") +
    theme(plot.background = element_rect(fill = NA, color = "red", linewidth = 1))
}
## Clopper-Pearson exact CI for a set of 0/1 outcomes
cp_ci <- function(x) {
  x <- x[!is.na(x)]; n <- length(x); k <- sum(x)
  if (n == 0) return(c(acc = NA, lo = NA, hi = NA, n = 0))
  bt <- binom.test(k, n)
  c(acc = k / n, lo = unname(bt$conf.int[1]), hi = unname(bt$conf.int[2]), n = n)
}

## ---- load + derive strata --------------------------------------------------
d <- read.csv(METRICS, stringsAsFactors = FALSE)
d <- d[d$status == "ok", , drop = FALSE]
to_bool <- function(v) tolower(as.character(v)) %in% c("true", "1", "yes")
d$direction_correct <- suppressWarnings({
  v <- d$direction_correct; ifelse(is.na(v) | v == "", NA, to_bool(v))
})
d$underpowered <- to_bool(d$underpowered)
d$is_TF        <- to_bool(d$is_TF)
d$powered      <- !d$underpowered
d$baseline_expression <- suppressWarnings(as.numeric(d$baseline_expression))
d$perturbed_mrr       <- suppressWarnings(as.numeric(d$perturbed_mrr))
d$perturbed_rank      <- suppressWarnings(as.numeric(d$perturbed_rank))
d$target_recovery_auc <- suppressWarnings(as.numeric(d$target_recovery_auc))

# baseline strata (quantile bins among powered genes; underpowered as its own class)
qs <- quantile(d$baseline_expression[d$powered], c(0, .33, .66, 1), na.rm = TRUE)
d$stratum <- ifelse(d$underpowered, "floor (underpowered)",
                    ifelse(d$baseline_expression < qs[2], "low",
                           ifelse(d$baseline_expression < qs[3], "medium", "high")))
d$stratum <- factor(d$stratum, levels = c("floor (underpowered)", "low", "medium", "high"))

has_byod <- "byod_top_genes" %in% names(d) && any(nzchar(d$byod_top_genes %||% ""), na.rm = TRUE)

grp_acc <- function(df, by) {
  df %>% group_by(.data[[by]]) %>%
    summarise(t = list(cp_ci(direction_correct)), .groups = "drop") %>%
    mutate(acc = sapply(t, `[[`, "acc"), lo = sapply(t, `[[`, "lo"),
           hi = sapply(t, `[[`, "hi"), n = sapply(t, `[[`, "n")) %>% select(-t)
}
ov <- bind_rows(
  data.frame(grp = "all", t(cp_ci(d$direction_correct))),
  data.frame(grp = "powered", t(cp_ci(d$direction_correct[d$powered])))
)

#===============================================================================
# Figure 2a: directional recovery
#===============================================================================
fa1 <- ggplot(ov, aes(grp, acc, fill = grp)) +
  geom_col(width = 0.55) +
  geom_errorbar(
    aes(ymin = lo, ymax = hi),
    width = 0.18,
    linewidth = 0.8
  ) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    color = C_NULL,
    linewidth = 0.8
  ) +
  geom_text(
    aes(label = sprintf("%.1f%%\n(n=%d)", 100 * acc, n)),
    vjust = -0.3,
    size = 5
  ) +
  scale_fill_manual(
    values = c(all = C_ALL, powered = C_POW),
    guide = "none"
  ) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(
    title = "a  Directional Accuracy",
    x = "Perturbation Group",
    y = "Perturbed Gene Called 'Down' (CRISPRi Truth)"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(
      size = 18,
      face = "bold",
      hjust = 0.5
    ),
    axis.title.x = element_text(
      size = 16,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 16,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 14
    ),
    axis.text.y = element_text(
      size = 14
    ),
    axis.line = element_line(
      linewidth = 0.8,
      color = "black"
    ),
    panel.background = element_blank(),
    plot.background = element_blank()
  )

sa <- grp_acc(d, "stratum")

fa1

#===============================================================================
# Figure 2b: baseline-expression stratum
#===============================================================================
fa2 <- ggplot(sa, aes(stratum, acc)) +
  geom_col(fill = "#0000FF", width = 0.6) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.18, linewidth = 0.8) +
  geom_text(
    aes(label = sprintf("%.0f%%\n(n=%d)", 100 * acc, n)),
    vjust = -0.3,
    size = 5
  ) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    color = C_NULL,
    linewidth = 0.8
  ) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(
    title = "b  By baseline-expression stratum",
    x = "Expression Stratum",
    y = "Accuracy"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    axis.title.x = element_text(size = 18),
    axis.title.y = element_text(size = 18),
    axis.text.x = element_text(size = 16, angle = 15, hjust = 1),
    axis.text.y = element_text(size = 16)
  )

fa2

figA <- (fa1 | fa2) +
  plot_annotation(title = "Figure A | Directional recovery across the perturbation library",
                  subtitle = "signal recoverability (pseudobulk) - perturbed-gene fold-change sign vs CRISPRi ground truth")
figA 

ggsave(file.path(OUT, "FigureA_directional_recovery.pdf"), figA, width = 11, height = 5)

#===============================================================================
# Figure 2c: Perturbed-Gene Recovery (MRR)
#===============================================================================
fb1 <- ggplot(d, aes(perturbed_mrr)) +
  geom_histogram(bins = 30, fill = C_ALL, color = "black") +
  geom_vline(
    xintercept = mean(d$perturbed_mrr, na.rm = TRUE),
    color = C_TR,
    linewidth = 1.2
  ) +
  annotate(
    "text",
    x = mean(d$perturbed_mrr, na.rm = TRUE),
    y = Inf,
    vjust = 1.5,
    hjust = -0.05,
    label = sprintf(
      "Mean MRR = %.3f",
      mean(d$perturbed_mrr, na.rm = TRUE)
    ),
    size = 6
  ) +
  labs(
    title = "a  Perturbed-Gene Recovery (MRR)",
    x = "Reciprocal Rank",
    y = "Perturbations"
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 22, face = "bold"),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 18)
  )

topk <- data.frame(
  k = TOPK,
  frac = sapply(
    TOPK,
    function(k) mean(d$perturbed_rank <= k, na.rm = TRUE)
  )
)
fb1

#===============================================================================
# Figure 2d: Top-k recovery
#===============================================================================
fb2 <- ggplot(topk, aes(factor(k), frac)) +
  geom_col(fill = C_POW, width = 0.6) +
  geom_text(
    aes(label = sprintf("%.0f%%", 100 * frac)),
    vjust = -0.3,
    size = 6
  ) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(
    title = "b  Top-k recovery",
    x = "Perturbed gene ranked within top-k",
    y = "Fraction"
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 22, face = "bold"),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 18)
  )

fb2

#===============================================================================
# Figure 2e: MRR by stratum
#===============================================================================
fb3 <- ggplot(d, aes(stratum, perturbed_mrr, fill = stratum)) +
  geom_violin(
    alpha = 0.5,
    trim = FALSE,
    na.rm = TRUE,
    scale = "width",
    position = position_dodge(preserve = "single")
  ) +
  geom_boxplot(
    width = 0.15,
    outlier.size = 0.5,
    na.rm = TRUE
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_fill_manual(
    values = c(C_UND, C_NULL, C_ALL, C_POW),
    guide = "none",
    drop = FALSE
  ) +
  labs(
    title = "c  MRR by stratum",
    x = "Stratum",
    y = "Reciprocal Rank"
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 22, face = "bold"),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 16, angle = 15, hjust = 1),
    axis.text.y = element_text(size = 16),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8)
  )

fb3

figB <- (fb1 | fb2 | fb3) +
  plot_annotation(title = "Figure B | Positive-control recovery of the perturbed gene",
                  subtitle = "signal recoverability (pseudobulk)")
figB
ggsave(file.path(OUT, "FigureB_recovery_mrr.pdf"), figB, width = 13, height = 5)

#===============================================================================
# Figure 2f-g: BYOD-mode recovery - only if --run-byod columns are populated
#===============================================================================
if (has_byod) {
  in_top <- mapply(function(g, s) grepl(paste0("(^|;)", toupper(g), "(;|$)"),
                                        toupper(s %||% "")), d$perturbation, d$byod_top_genes)
  d$byod_recovered <- in_top
  be <- bind_rows(
    data.frame(grp = "all", t(cp_ci(d$byod_recovered))),
    data.frame(grp = "powered", t(cp_ci(d$byod_recovered[d$powered])))
  )
  fe1 <- ggplot(be, aes(grp, acc, fill = grp)) +
    geom_col(width = .55) + geom_errorbar(aes(ymin = lo, ymax = hi), width = .18) +
    geom_text(aes(label = sprintf("%.0f%%\n(n=%d)", 100 * acc, n)), vjust = -.3, size = 3) +
    scale_fill_manual(values = c(all = C_ALL, powered = C_POW), guide = "none") +
    coord_cartesian(ylim = c(0, 1.05)) +
    labs(title = "a  BYOD top-10 recovery", x = NULL, y = "perturbed gene in BioDisc top-10")
  tier <- d %>% filter(!is.na(byod_tier), nzchar(as.character(byod_tier))) %>%
    mutate(byod_tier = as.character(byod_tier)) %>% count(byod_tier)
  if (nrow(tier) > 0) {
    fe2 <- ggplot(tier, aes(fct_reorder(byod_tier, n), n, fill = byod_tier)) +
      geom_col(width = .6) + coord_flip() +
      scale_fill_brewer(palette = "Blues", guide = "none") +
      labs(title = "b  BioDisc quality tier", x = NULL, y = "perturbations")
  } else {
    fe2 <- ggplot() + theme_void() +
      annotate("text", x = 0, y = 0, size = 3.5, color = "grey40",
               label = "BioDisc quality tier not recorded\n(byod_tier column empty)")
    message("[FigE] byod_tier is empty - tier panel shown as placeholder.")
  }
  figE <- (fe1 | fe2) +
    plot_annotation(title = "Figure E | BioDisc BYOD mode: recovery & self-reported quality",
                    subtitle = "BioDisc BYOD (--run-byod) - whether BioDisc surfaces the recoverable signal")
  ggsave(file.path(OUT, "FigureE_byod_recovery.pdf"), figE, width = 11, height = 5)
} else {
  message("[FigE] byod_* columns not populated - re-run batch with --run-byod to generate BioDisc BYOD figures.")
}
fe1
fe2
figE
#==========
if (has_byod) {
  
  in_top <- mapply(
    function(g, s)
      grepl(
        paste0("(^|;)", toupper(g), "(;|$)"),
        toupper(s %||% "")
      ),
    d$perturbation,
    d$byod_top_genes
  )
  
  d$byod_recovered <- in_top
  
  be <- bind_rows(
    data.frame(grp = "all", t(cp_ci(d$byod_recovered))),
    data.frame(grp = "powered", t(cp_ci(d$byod_recovered[d$powered])))
  )
  
  # ==========================================================
  # Panel A
  # ==========================================================
  
  fe1 <- ggplot(be, aes(grp, acc, fill = grp)) +
    geom_col(width = 0.55) +
    geom_errorbar(
      aes(ymin = lo, ymax = hi),
      width = 0.18,
      linewidth = 0.8
    ) +
    geom_text(
      aes(label = sprintf("%.0f%%\n(n=%d)", 100 * acc, n)),
      vjust = -0.3,
      size = 5
    ) +
    scale_fill_manual(
      values = c(
        all = C_ALL,
        powered = C_POW
      ),
      guide = "none"
    ) +
    coord_cartesian(ylim = c(0, 1.05)) +
    labs(
      title = "a  BYOD Top-10 Recovery",
      x = "Dataset",
      y = "Perturbed Gene Recovered in BioDisc Top-10"
    ) +
    theme_classic(base_size = 16) +
    theme(
      plot.title = element_text(
        size = 18,
        face = "bold"
      ),
      axis.title = element_text(
        size = 16,
        face = "bold"
      ),
      axis.text = element_text(
        size = 14
      )
    )
  
  # ==========================================================
  # Panel B
  # ==========================================================
  
  tier <- d %>%
    filter(
      !is.na(byod_tier),
      nzchar(as.character(byod_tier))
    ) %>%
    mutate(
      byod_tier = as.character(byod_tier)
    ) %>%
    count(byod_tier)
  
  if (nrow(tier) > 0) {
    
    fe2 <- ggplot(
      tier,
      aes(
        fct_reorder(byod_tier, n),
        n,
        fill = byod_tier
      )
    ) +
      geom_col(width = 0.6) +
      coord_flip() +
      scale_fill_brewer(
        palette = "Blues",
        guide = "none"
      ) +
      labs(
        title = "b  BioDisc Quality Tier",
        x = "Quality Tier",
        y = "Number of Perturbations"
      ) +
      theme_classic(base_size = 16) +
      theme(
        plot.title = element_text(
          size = 18,
          face = "bold"
        ),
        axis.title = element_text(
          size = 16,
          face = "bold"
        ),
        axis.text = element_text(
          size = 14
        )
      )
    
  } else {
    
    fe2 <- ggplot() +
      theme_classic(base_size = 16) +
      annotate(
        "text",
        x = 0,
        y = 0,
        size = 6,
        color = "grey40",
        label = "BioDisc quality tier not recorded\n(byod_tier column empty)"
      ) +
      labs(
        title = "b  BioDisc Quality Tier"
      )
    
    message(
      "[FigE] byod_tier is empty - tier panel shown as placeholder."
    )
  }
  
  # ==========================================================
  # Combined Figure
  # ==========================================================
  
  figE <- (fe1 | fe2) +
    plot_annotation(
      title = "Figure E | BioDisc BYOD Mode: Recovery and Self-Reported Quality",
      subtitle = "BioDisc BYOD (--run-byod): evaluation of whether BioDisc surfaces biologically recoverable perturbation signals",
      theme = theme(
        plot.title = element_text(
          size = 20,
          face = "bold"
        ),
        plot.subtitle = element_text(
          size = 16
        )
      )
    )
  
  ggsave(
    file.path(OUT, "FigureE_byod_recovery.pdf"),
    figE,
    width = 11,
    height = 5
  )
  
} else {
  
  message(
    "[FigE] byod_* columns not populated - re-run batch with --run-byod to generate BioDisc BYOD figures."
  )
}

fe1
fe2

message("Figures -> ./", OUT, "   |   Summary -> ", file.path(TAB, "summary_metrics.csv"))
if (preliminary) message(sprintf("[FigD] target recovery is PRELIMINARY (n=%d < %d) - re-run after re-split with --gt-targets.", n_tr, MIN_TARGET_N))
###############################################################################
## END
###############################################################################
