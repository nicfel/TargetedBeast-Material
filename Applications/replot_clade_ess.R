library(ggplot2)
# Re-subset and replot the clade ESS comparison from the cached table written by
# clade_ess_compare.R -- no re-reading of the series matrices.
#   Rscript replot_clade_ess.R [metric] [freq_lo] [freq_hi] [log] [fold|freq]
# Clade heights only exist while the clade is in the tree, so for heights the sensible
# subset is high-frequency clades, where the height series is nearly complete.
a <- commandArgs(trailingOnly = TRUE)
metric <- if (length(a) > 0) a[1] else "presence"
flo    <- if (length(a) > 1) as.numeric(a[2]) else 0.05
fhi    <- if (length(a) > 2) as.numeric(a[3]) else 0.95
uselog <- length(a) > 3 && tolower(a[4]) %in% c("log","true","1")
colby  <- if (length(a) > 4) tolower(a[5]) else "fold"   # what the point fill encodes

dataset_order = c("h3n2_HA","h3n2_recent","infB_PB1","mpxv_all","wnv_all")
x_axis_labels = c("H3N2\nlong term","H3N2\nshort term","Influenza B\nlong term",
                  "MPXV\n USA","WNV\nUSA")

# Merge from the UNFILTERED per-method ESS table, not the comparison file: that one was
# already filtered when it was written, so any wider subset asked for here would silently
# be capped by the earlier cut.
ess <- read.csv("clade_out/clade_ess_dense.csv")
ref_method <- "Default"
cmp <- do.call(rbind, lapply(split(ess, ess$dataset, drop = TRUE), function(e) {
  if (!(ref_method %in% e$method)) return(NULL)
  do.call(rbind, lapply(setdiff(unique(e$method), ref_method), function(m) {
    w <- merge(e[e$method == m,          c("metric","clade","ESS","freq")],
               e[e$method == ref_method, c("metric","clade","ESS","freq")],
               by = c("metric","clade"), suffixes = c(".alt", ".ref"))
    if (!nrow(w)) return(NULL)
    w$dataset <- e$dataset[1]; w$method <- m; w
  }))
}))
cmp$fold <- cmp$ESS.alt / cmp$ESS.ref
# keep a clade if EITHER setup puts it in the frequency window -- averaging the two first
# would drop clades that one setup finds variable and the other has pushed to near 0 or 1,
# which are exactly the clades where the two disagree most
d <- cmp[cmp$metric == metric &
         ((cmp$freq.alt >= flo & cmp$freq.alt <= fhi) |
          (cmp$freq.ref >= flo & cmp$freq.ref <= fhi)), ]
cat(sprintf("%s, freq %.2f-%.2f: %d clades\n\n", metric, flo, fhi, nrow(d)))
s <- do.call(rbind, lapply(split(d, d$dataset, drop = TRUE), function(x)
  data.frame(dataset = x$dataset[1], n = nrow(x),
             med_Targeted = median(x$ESS.alt), med_Default = median(x$ESS.ref),
             med_fold = median(x$fold), Targeted_better = sum(x$fold > 1),
             gt2 = sum(x$fold > 2), gt5 = sum(x$fold > 5), gt10 = sum(x$fold > 10))))
print(s, row.names = FALSE, digits = 4)
cat(sprintf("\noverall: Targeted better in %d of %d (%.0f%%)\n",
            sum(d$fold > 1), nrow(d), 100*mean(d$fold > 1)))

d$label <- factor(x_axis_labels[match(d$dataset, dataset_order)], levels = x_axis_labels)
d$freqmean <- (d$freq.alt + d$freq.ref) / 2
folds <- data.frame(k = if (uselog) c(0.1, 10, 100) else c(2, 5, 10))
# colour breaks match the guide lines, so a point's shade and the line it sits on carry
# the same reading
fold_breaks <- if (uselog) c(0.01, 0.1, 1, 10, 100) else c(0.5, 1, 2, 5, 10)
# log axes cannot include 0, so the lower bound becomes the smallest observed ESS
esslim <- if (uselog) range(c(d$ESS.alt, d$ESS.ref)) else c(0, max(d$ESS.alt, d$ESS.ref))
p <- ggplot(d, aes(x = ESS.alt, y = ESS.ref)) +
  # geom_abline draws in the panel's TRANSFORMED space, so on log-log a k-fold line
  # y = x/k is slope 1 with intercept -log10(k), not slope 1/k
  (if (uselog)
     geom_abline(data = folds, aes(slope = 1, intercept = -log10(k)),
                 color = "grey55", linetype = "dashed", linewidth = 0.35)
   else
     geom_abline(data = folds, aes(slope = 1/k, intercept = 0),
                 color = "grey55", linetype = "dashed", linewidth = 0.35)) +
  geom_abline(slope = 1, intercept = 0, color = "black", linewidth = 0.35) +
  (if (colby == "freq")
     geom_point(aes(fill = freqmean), shape = 21, color = "grey20", size = 1.8, stroke = 0.12)
   else
     geom_point(aes(fill = fold), shape = 21, color = "grey20", size = 1.8, stroke = 0.12)) +
  (if (colby == "freq")
     scale_fill_viridis_c(name = "clade posterior\nfrequency", option = "viridis",
                          limits = range(d$freqmean))
   else
     scale_fill_gradient2(name = "ESS fold improvement", trans = "log10",
                          low = "#377eb8", mid = "grey92", high = "#e41a1c", midpoint = 0,
                          breaks = fold_breaks, labels = paste0(fold_breaks, "x"))) +
  geom_label(data = folds, aes(x = esslim[2]*0.98, y = esslim[2]*0.98/k, label = paste0(k,"x")),
             size = 2.6, color = "grey25", fill = "white", alpha = 0.85, label.size = 0,
             label.padding = unit(0.08, "lines"), hjust = 1, vjust = 0.5,
             inherit.aes = FALSE) +
  labs(x = "clade ESS (Targeted)", y = "clade ESS (Default)") +
  (if (uselog) scale_x_log10(limits = esslim) else scale_x_continuous(limits = esslim)) +
  (if (uselog) scale_y_log10(limits = esslim) else scale_y_continuous(limits = esslim)) +
  coord_equal() + theme_minimal() + facet_wrap(~label, nrow = 2) +
  theme(panel.grid.minor = element_blank(), legend.key.width = unit(0.3, "cm"))
suffix <- if (colby == "freq") "_byfreq" else ""
ggsave(sprintf("../Figures/clade_ess_%s_targeted_vs_default%s.pdf", metric, suffix), p,
       width = 9, height = 5.5)
cat(sprintf("wrote ../Figures/clade_ess_%s_targeted_vs_default%s.pdf\n", metric, suffix))
