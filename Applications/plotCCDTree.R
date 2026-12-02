library(ggplot2)
library(ggtree)
library(treeio)

# Clear workspace
rm(list=ls())

# Set the directory to the directory of the file
this.dir <- dirname(parent.frame(2)$ofile)
setwd(this.dir)

burnin = 10 # percent
treeannotator = "/Applications/BEAST\\ 2.7.7/bin/treeannotator"

# lab palette (lab_defaults/scripts/lab_palette.py)
KYBURG_GOLD = "#D4A020"
UCSF_TEAL   = "#18A3AC"
RAIN        = "#888886"
NAVY        = "#052049"

trees_file = "out_long/tree.trees"
ccd_file = gsub("\\.trees$", ".ccd0.tree", trees_file)

# build the CCD0 point estimate (requires the CCD package), using median node heights.
# TreeAnnotator over the full posterior takes a while, so an existing summary is reused;
# delete the .ccd0.tree file to force it to be rebuilt.
if (!file.exists(ccd_file)) {
  system(paste(treeannotator, "-burnin", burnin, "-topology CCD0 -height median",
               trees_file, ccd_file))
}

# median heights can put a child above its parent; draw those branches as they are
options(ignore.negative.edge = TRUE)
tree <- read.beast(ccd_file)
tree@data$rate <- as.numeric(tree@data$rate)
# the root has no branch, its rate of 1 is just a placeholder
root <- as.character(length(tree@phylo$tip.label) + 1)
tree@data$rate[tree@data$node == root] <- NA

# tip dates are the last field of the tip names
tip_dates <- as.Date(sapply(strsplit(tree@phylo$tip.label, "\\|"), tail, 1))
mrsd <- max(tip_dates, na.rm = TRUE)

p <- ggtree(tree, aes(color = rate), mrsd = mrsd, linewidth = 0.3, lineend = "round") +
  geom_tippoint(color = "black", size = 0.8) +
  geom_tippoint(color = RAIN, size = 0.45) +
  # spans the palette's lightness range (L*11 -> L*61 -> L*69) so rate differences stay visible
  scale_color_gradientn(name = "Rate", trans = "log10",
                        colours = c(NAVY, UCSF_TEAL, KYBURG_GOLD),
                        na.value = RAIN) +
  theme_tree2() +
  theme(text = element_text(family = "Helvetica", size = 12),
        axis.text.x = element_text(size = 10),
        axis.line.x = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.1, 0.8),
        legend.background = element_blank())

# alternating half-year background bands, drawn underneath the tree
x_range <- range(p$data$x, na.rm = TRUE)
from <- floor(x_range[1])
to <- ceiling(x_range[2])
bands <- data.frame(xmin = seq(from, to, by = 1))
bands$xmax <- bands$xmin + 0.5
p <- p + geom_rect(data = bands, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
                   inherit.aes = FALSE, fill = "#F2F2F2", color = NA)
p$layers <- c(p$layers[length(p$layers)], p$layers[-length(p$layers)])
p <- p + scale_x_continuous(breaks = seq(from, to, by = 1), expand = c(0.01, 0)) +
  xlab("Year")

plot(p)
ggsave(plot = p, file = "../Figures/ccd_tree_rates.pdf", width = 8, height = 10)

# kept so plotLogNormalFigure.R can place this exact panel beside the burn-in panel
saveRDS(p, "cache_ccd_tree_plot.rds")
