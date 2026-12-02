library(stringr)
library(ggplot2)
library("coda")

rm(list=ls())

# Tree length ESS straight from the per-replicate .log files in out_long.
#
# Uses the logs rather than the combined .trees because those were resampled by
# logcombiner, which caps ESS at the retained sample count. The logs keep the original
# sampling density, and they also carry Intervals at full density -- its combined tree file
# is still the sparse 543-tree version, so it could not be included in the tree-based
# comparison at all.

this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir) && is.character(this.dir)) setwd(this.dir)

colors = c("Targeted"="#e41a1c", Default="#377eb8", Intervals="#984ea3")
totOffset = 0.35
offsets = c("Default" = -totOffset, "Intervals" = 0, "Targeted" = totOffset)
dataset_order = c("h3n2_HA","h3n2_recent","infB_PB1","mpxv_all","wnv_all")
x_axis_labels = c("H3N2\nlong term","H3N2\nshort term","Influenza B\nlong term",
                  "MPXV\n USA","WNV\nUSA")
burnin = 0.2
ref_method = "Default"

logFiles <- list.files("out_long", pattern = "\\.log$", full.names = TRUE)
logFiles <- logFiles[!grepl("LogNormal", logFiles)]       # separate experiment
logFiles <- logFiles[!grepl("sars", logFiles, ignore.case = TRUE)]

d = data.frame()
for (lf in logFiles) {
  nm <- str_match(basename(lf), "^(.*)_(Default|Intervals|Targeted)_([0-9]+)_rep([0-9]+)\\.log$")
  if (is.na(nm[1,1])) next
  log <- read.table(lf, header = TRUE, sep = "\t", fill = TRUE)
  if (any(is.na(log))) log <- log[!apply(log, 1, function(x) any(is.na(x))), ]
  sub <- log[round(nrow(log)*burnin):nrow(log), ]
  if (nrow(sub) < 100) next
  d = rbind(d, data.frame(dataset = nm[1,2], method = nm[1,3], rep = nm[1,5],
    n = nrow(sub), states = max(sub$Sample) - min(sub$Sample),
    treeLength = mean(sub$Tree.treeLength),
    ESS = as.numeric(effectiveSize(sub$Tree.treeLength)),
    stringsAsFactors = FALSE))
  print(paste0(basename(lf), ": ESS ", round(tail(d$ESS,1), 1)))
}
d <- d[d$dataset %in% dataset_order, ]
dir.create("clade_out", showWarnings = FALSE)
write.csv(d, "clade_out/treelength_ess_logs.csv", row.names = FALSE)

# ESS per replicate is summed across replicates, as in plotConvergence_long.R: the three
# chains are independent samples of the same posterior, so their ESS adds.
tot = aggregate(cbind(ESS, states) ~ dataset + method, d, sum)
print(tot[order(match(tot$dataset, dataset_order), tot$method), ], row.names = FALSE, digits = 5)

fold = do.call(rbind, lapply(split(tot, tot$dataset, drop = TRUE), function(x) {
  base <- x$ESS[x$method == ref_method]
  if (!length(base)) return(NULL)
  alt <- x[x$method != ref_method, ]
  data.frame(dataset = x$dataset[1], method = alt$method, fold = alt$ESS / base)
}))
print(fold, row.names = FALSE, digits = 3)
write.csv(fold, "clade_out/treelength_ess_logs_fold.csv", row.names = FALSE)

# ---------------------------------------------------------------------- plot ----
d$x   <- match(d$dataset, dataset_order) + offsets[d$method]
tot$x <- match(tot$dataset, dataset_order) + offsets[tot$method]
present <- dataset_order[dataset_order %in% d$dataset]

# label midway between each method and the reference, joined by a segment
lab = do.call(rbind, lapply(split(tot, tot$dataset, drop = TRUE), function(x) {
  base <- x[x$method == ref_method, ]
  if (!nrow(base)) return(NULL)
  alt <- x[x$method != ref_method, ]
  data.frame(dataset = x$dataset[1], method = alt$method,
             xfrom = base$x, yfrom = base$ESS, xto = alt$x, yto = alt$ESS,
             x = (base$x + alt$x)/2, y = sqrt(base$ESS * alt$ESS),
             fold = alt$ESS / base$ESS)
}))

p = ggplot() +
  geom_segment(data = lab, aes(x = xfrom, y = yfrom, xend = xto, yend = yto),
               color = "black", linewidth = 0.05) +
  geom_point(data = d, aes(x = x, y = ESS, fill = method), color = "black",
             shape = 21, size = 1.2, alpha = 0.7) +
  geom_point(data = tot, aes(x = x, y = ESS, fill = method), color = "black",
             shape = 21, size = 3) +
  geom_label(data = lab, aes(x = x, y = y, label = paste0(signif(fold, 2), "x")),
             size = 3, fontface = "bold", color = "black", fill = NA, label.size = NA,
             label.padding = unit(0, "lines")) +
  labs(x = "", y = "ESS of tree length") +
  scale_y_log10() +
  theme_minimal() +
  scale_fill_manual(name = "operator setup", values = colors) +
  scale_x_continuous(breaks = match(present, dataset_order),
                     labels = x_axis_labels[match(present, dataset_order)]) +
  theme(panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank())
plot(p)
ggsave("../Figures/treelength_ess_longerruns.pdf", p, width = 8, height = 4)
