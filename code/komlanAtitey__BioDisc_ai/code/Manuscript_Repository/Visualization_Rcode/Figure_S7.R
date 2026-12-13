setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

## ---- file path (matched to your uploaded filename) ----
f8_path <- "data/synthetic_data/fig7_stability.csv"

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
stopifnot(file.exists(f8_path))
f8 <- read.csv(f8_path, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(nrow(f8) > 0)

p <- ggplot(f8, aes(subsample_pct, jaccard_mean)) +
  geom_ribbon(aes(ymin=jaccard_mean-jaccard_sd, ymax=jaccard_mean+jaccard_sd), fill=unname(OI["vermilion"]), alpha=0.15) +
  geom_line(color=unname(OI["vermilion"]), linewidth=1) +
  geom_point(color=unname(OI["vermilion"]), size=2.4) +
  geom_errorbar(aes(ymin=jaccard_mean-jaccard_sd, ymax=jaccard_mean+jaccard_sd), width=1.6, color=unname(OI["vermilion"])) +
  coord_cartesian(ylim=c(0,1)) +
  labs(title="Selection stability under subsampling (deterministic re-runs: bit-identical)",
       x="subsample size (% of samples)", y="top-30 Jaccard vs full data") + theme_pub()
print(p)






