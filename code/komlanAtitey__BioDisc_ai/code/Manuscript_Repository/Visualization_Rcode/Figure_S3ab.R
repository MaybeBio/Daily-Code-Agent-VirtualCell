setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })

## ---- file paths (matched to your uploaded filenames) ----
roc_path <- "data/synthetic_data/fig3_roc.csv"
pr_path  <- "data/synthetic_data/fig3_pr.csv"

OI <- c(orange="#E69F00", sky="#56B4E9", green="#009E73", yellow="#F0E442",
        blue="#0072B2", vermilion="#D55E00", purple="#CC79A7", grey="#999999")
method_levels <- c("BioDisc","moderated-t","Welch t","fold-change",
                   "network degree","L1-logistic","random forest","random")
method_cols <- c("BioDisc"=unname(OI["vermilion"]), "moderated-t"=unname(OI["blue"]),
                 "Welch t"=unname(OI["sky"]), "fold-change"=unname(OI["green"]),
                 "network degree"=unname(OI["purple"]), "L1-logistic"=unname(OI["orange"]),
                 "random forest"="#4D4D4D", "random"=unname(OI["grey"]))
regime_levels <- c("module_network","uninformative_network","mixed")
regime_labs <- c(module_network="Module network", uninformative_network="Uninformative network", mixed="Mixed")
theme_pub <- function(base=11) theme_classic(base_size=base) +
  theme(plot.title=element_text(face="bold", size=base+1),
        plot.subtitle=element_text(size=base-2),
        legend.title=element_blank(), legend.key.height=grid::unit(9,"pt"),
        legend.text=element_text(size=base-1), strip.background=element_blank(),
        strip.text=element_text(face="bold", size=base))

## ---- data (read from CSV) ----
stopifnot(file.exists(roc_path), file.exists(pr_path))
roc <- read.csv(roc_path, stringsAsFactors = FALSE, check.names = FALSE)
pr  <- read.csv(pr_path,  stringsAsFactors = FALSE, check.names = FALSE)
## sanity check: both must be non-empty and carry all methods (guards against blank plots)
stopifnot(nrow(roc) > 0, nrow(pr) > 0)

## ---- plotting ----
mk_curve <- function(df, xcol, ycol, xlab, ylab, title, diag="roc") {
  df <- df |> rename(x=all_of(xcol), ymean=all_of(paste0(ycol,"_mean")),
                     ylo=all_of(paste0(ycol,"_lo")), yhi=all_of(paste0(ycol,"_hi"))) |>
    mutate(method=factor(method, levels=method_levels))
  main <- df |> filter(method != "random")
  ggplot(main, aes(x, ymean, color=method, fill=method)) +
    { if (diag=="roc") geom_abline(slope=1, intercept=0, linetype="dashed", color="grey70") } +
    geom_ribbon(aes(ymin=ylo, ymax=yhi), alpha=0.13, color=NA) +
    geom_line(aes(linewidth=method=="BioDisc")) +
    scale_linewidth_manual(values=c(`TRUE`=1.3,`FALSE`=0.95), guide="none") +
    scale_color_manual(values=method_cols, breaks=method_levels) +
    scale_fill_manual(values=method_cols, guide="none") +
    coord_cartesian(xlim=c(0,1), ylim=c(0,1)) + labs(title=title, x=xlab, y=ylab) + theme_pub()
}
p4a <- mk_curve(roc, "fpr", "tpr", "false positive rate", "true positive rate", expression(bold("a")*"  ROC"), "roc")
p4b <- mk_curve(pr, "recall", "precision", "recall", "precision", expression(bold("b")*"  Precision-recall"), "pr")
p <- (p4a + p4b) + plot_layout(guides="collect") & theme(legend.position="right")
print(p)

p4a
p4b

