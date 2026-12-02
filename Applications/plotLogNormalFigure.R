# Assemble Figure "lognormal" in R, so it no longer has to be composed by hand in Affinity.
#
# The figure is the MPXV rate tree (A) beside the burn-in reductions under a relaxed clock (B).
# Both panels already exist as their own figures, so rather than redrawing them here, each of
# the two scripts that makes one saves its ggplot object and this script only places them side
# by side. The panels are therefore identical to Figures/ccd_tree_rates.pdf and
# Figures/burnin_lognormal.pdf, and stay in step with them automatically.
#
#   panel A   plotCCDTree.R            -> cache_ccd_tree_plot.rds
#   panel B   plotConvergence_lognormal.R -> cache_burnin_lognormal_plot.rds
#
# Run those two first if the caches are missing. Output matches the page size of the Affinity
# version (872.9 x 293.5 pt).

rm(list = ls())

library(ggplot2)
library(patchwork)

this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir) && is.character(this.dir)) setwd(this.dir)

need <- c(A = "cache_ccd_tree_plot.rds", B = "cache_burnin_lognormal_plot.rds")
missing <- need[!file.exists(need)]
if (length(missing)) {
  stop("missing panel cache: ", paste(missing, collapse = ", "),
       ". Run plotCCDTree.R and plotConvergence_lognormal.R first.")
}

tree_panel   <- readRDS(need[["A"]])
burnin_panel <- readRDS(need[["B"]])

# the tree carries the year axis and its own inset rate legend; the title belongs to the
# figure as a whole rather than to panel B, so it is dropped here
burnin_panel <- burnin_panel + labs(title = NULL)

# panel A is a quarter of the page here rather than a figure of its own, so the year ticks
# need a smaller face to stay apart, and the inset rate legend has to move out from under
# the panel tag. Done here rather than in plotCCDTree.R so the standalone tree is unchanged.
tree_panel <- tree_panel +
  theme(axis.text.x = element_text(size = 7),
        legend.position.inside = c(0.27, 0.72),
        plot.margin = margin(t = 12, r = 4, b = 2, l = 2))

p <- tree_panel + burnin_panel +
  plot_layout(widths = c(1, 2.6)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14))

# 872.9 x 293.5 pt, the page size of the hand-composed version
ggsave("../Figures/lognormal_composite.pdf", p, width = 872.851 / 72, height = 293.493 / 72)
cat("wrote ../Figures/lognormal_composite.pdf\n")
