library(ggplot2)
library("coda")
rm(list=ls())

# Clade height ESS against the clade's mean MRCA age, to see whether mixing depends on how
# deep in the tree the node sits. Mean heights are recomputed from the height matrices
# because the ESS table carries only frequency and ESS.
# Heights are time before the most recent tip (see extract_clades.py).

this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir) && is.character(this.dir)) setwd(this.dir)

colors = c("Targeted"="#e41a1c", Default="#377eb8", Intervals="#984ea3")
dataset_order = c("h3n2_HA","h3n2_recent","infB_PB1","mpxv_all","wnv_all")
x_axis_labels = c("H3N2\nlong term","H3N2\nshort term","Influenza B\nlong term",
                  "MPXV\n USA","WNV\nUSA")

ess <- read.csv("clade_out/clade_ess_dense.csv")
ess <- ess[ess$metric == "height", ]

hm = data.frame()
for (f in list.files("clade_series", pattern = "_heights\\.tsv\\.gz$", full.names = TRUE)) {
  nm <- regmatches(basename(f), regexec("^(.*)_(Default|Intervals|Targeted)_heights", basename(f)))[[1]]
  if (length(nm) != 3) next
  H <- as.matrix(read.table(gzfile(f), header = TRUE, sep = "\t", check.names = FALSE))
  hm = rbind(hm, data.frame(dataset = nm[2], method = nm[3], clade = colnames(H),
                            height_mean = colMeans(H, na.rm = TRUE),
                            stringsAsFactors = FALSE))
  print(paste0(basename(f), ": ", ncol(H), " clades"))
  rm(H); gc(verbose = FALSE)
}

d <- merge(ess, hm, by = c("dataset","method","clade"))
d <- d[is.finite(d$height_mean) & is.finite(d$ESS), ]
write.csv(d, "clade_out/clade_ess_vs_height.csv", row.names = FALSE)
print(aggregate(cbind(height_mean, ESS) ~ dataset + method, d, median), digits = 4, row.names = FALSE)

# Spearman, because the relationship need not be linear
cc <- do.call(rbind, lapply(split(d, list(d$dataset, d$method), drop = TRUE), function(x)
  data.frame(dataset = x$dataset[1], method = x$method[1], n = nrow(x),
             rho = cor(x$height_mean, x$ESS, method = "spearman"))))
print(cc, row.names = FALSE, digits = 3)

d$label <- factor(x_axis_labels[match(d$dataset, dataset_order)], levels = x_axis_labels)
p = ggplot(d, aes(x = height_mean, y = ESS, color = method)) +
  geom_point(size = 0.7, alpha = 0.35) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 0.6, formula = y ~ x) +
  labs(x = "mean clade height (time before most recent tip)", y = "clade height ESS") +
  scale_y_log10() +
  theme_minimal() +
  scale_color_manual(name = "operator setup", values = colors) +
  facet_wrap(~label, nrow = 2, scales = "free_x") +
  theme(panel.grid.minor = element_blank())
plot(p)
ggsave("../Figures/clade_ess_vs_height.pdf", p, width = 9, height = 5.5)
