library(stringr)
library(ggplot2)
library("coda")

rm(list=ls())

# ESS comparison of clade presence/absence, clade MRCA height, and tree length between
# operator setups, from the series written by extract_clades.py.
#
# The extraction is done in Python because it is ~1.3e7 per-node operations per file; the
# key point is that extract_clades.py processes all methods of a dataset in ONE run with a
# shared clade dictionary, so a clade column means the same clade in every method. Keying
# clades per file and merging on the resulting ids silently compares unrelated clades.
#
# Only densely-sampled files are included. An ESS from 543 samples cannot be compared with
# one from 13503: the first saturates at its sample count long before the second does.

this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir) && is.character(this.dir)) setwd(this.dir)

colors = c("Targeted"="#e41a1c", Default="#377eb8", Intervals="#984ea3")
totOffset = 0.35
dataset_order = c("h3n2_HA", "h3n2_recent", "infB_PB1", "mpxv_all", "wnv_all")
x_axis_labels = c("H3N2\nlong term", "H3N2\nshort term", "Influenza B\nlong term",
                  "MPXV\n USA", "WNV\nUSA")
offsets = c("Default" = -totOffset, "Intervals" = 0, "Targeted" = totOffset)
ref_method = "Default"
series_dir = "clade_series"

readMat <- function(path) {
  if (!file.exists(path)) return(NULL)
  as.matrix(read.table(gzfile(path), header = TRUE, sep = "\t", check.names = FALSE,
                       comment.char = "", na.strings = "NA"))
}

essOf <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 50 || sd(x) == 0) return(NA_real_)
  as.numeric(effectiveSize(as.mcmc(x)))
}

ess_all = data.frame(); tl_all = data.frame()
for (ds in dataset_order) {
  files <- list.files(series_dir, pattern = paste0("^", ds, "_.*_presence\\.tsv\\.gz$"))
  if (!length(files)) { print(paste0("skipping ", ds, " (not extracted)")); next }
  meths <- str_match(files, paste0("^", ds, "_(.*)_presence\\.tsv\\.gz$"))[,2]
  print(paste0("=== ", ds, ": ", paste(meths, collapse = ", ")))

  for (m in meths) {
    P <- readMat(file.path(series_dir, paste0(ds, "_", m, "_presence.tsv.gz")))
    H <- readMat(file.path(series_dir, paste0(ds, "_", m, "_heights.tsv.gz")))
    tl <- read.table(file.path(series_dir, paste0(ds, "_", m, "_treelength.tsv")),
                     header = TRUE)$treeLength

    tl_all = rbind(tl_all, data.frame(dataset = ds, method = m, n = length(tl),
                                      treeLength_mean = mean(tl),
                                      treeLength_se = sd(tl)/sqrt(length(tl)),
                                      ESS = essOf(tl)))
    print(paste0("  ", m, ": ", nrow(P), " samples, ", ncol(P), " variable clades"))

    ess_all = rbind(ess_all,
      data.frame(dataset = ds, method = m, metric = "presence", clade = colnames(P),
                 freq = colMeans(P), ESS = apply(P, 2, essOf)),
      data.frame(dataset = ds, method = m, metric = "height", clade = colnames(H),
                 freq = colMeans(!is.na(H)), ESS = apply(H, 2, essOf)))
    rm(P, H); gc(verbose = FALSE)
  }
}
ess_all <- ess_all[!is.na(ess_all$ESS), ]

dir.create("clade_out", showWarnings = FALSE)
write.csv(ess_all, "clade_out/clade_ess_dense.csv", row.names = FALSE)
write.csv(tl_all, "clade_out/treelength_ess_dense.csv", row.names = FALSE)
print(tl_all, row.names = FALSE, digits = 6)

# ---------------------------------------------------------------- comparison ----
cmp = data.frame()
for (ds in unique(ess_all$dataset)) {
  e <- ess_all[ess_all$dataset == ds, ]
  if (!(ref_method %in% e$method)) next
  for (m in setdiff(unique(e$method), ref_method)) {
    w <- merge(e[e$method == m,        c("metric","clade","ESS","freq")],
               e[e$method == ref_method, c("metric","clade","ESS","freq")],
               by = c("metric","clade"), suffixes = c(".alt", ".ref"))
    if (!nrow(w)) next
    w$dataset <- ds; w$method <- m
    cmp = rbind(cmp, w)
  }
}
cmp$fold <- cmp$ESS.alt / cmp$ESS.ref
cmp$freq <- (cmp$freq.alt + cmp$freq.ref) / 2
# an indicator that is almost always 0 or 1 has no estimable ESS. Keep a clade if EITHER
# setup puts it in the window: averaging first would drop clades one setup finds variable
# while the other has pushed them to near 0 or 1, which is where they disagree most.
cmp <- cmp[(cmp$freq.alt > 0.05 & cmp$freq.alt < 0.95) |
           (cmp$freq.ref > 0.05 & cmp$freq.ref < 0.95), ]
write.csv(cmp, "clade_out/clade_ess_comparison_dense.csv", row.names = FALSE)

summ = do.call(rbind, lapply(split(cmp, list(cmp$dataset, cmp$metric, cmp$method), drop = TRUE),
  function(d) data.frame(dataset = d$dataset[1], method = d$method[1], metric = d$metric[1],
    n = nrow(d), med_alt = median(d$ESS.alt), med_ref = median(d$ESS.ref),
    med_fold = median(d$fold), alt_better = sum(d$fold > 1),
    gt2 = sum(d$fold > 2), gt5 = sum(d$fold > 5), gt10 = sum(d$fold > 10))))
print(summ, row.names = FALSE, digits = 4)
write.csv(summ, "clade_out/clade_ess_summary_dense.csv", row.names = FALSE)

# -------------------------------------------------------------------- plots ----
dir.create("../Figures", showWarnings = FALSE)
cmp$label <- factor(x_axis_labels[match(cmp$dataset, dataset_order)], levels = x_axis_labels)
folds <- data.frame(k = c(2, 5, 10))
for (mt in unique(cmp$metric)) {
  d <- cmp[cmp$metric == mt, ]
  if (!nrow(d)) next
  esslim <- c(0, max(d$ESS.alt, d$ESS.ref))
  p = ggplot(d, aes(x = ESS.alt, y = ESS.ref)) +
    geom_abline(data = folds, aes(slope = 1/k, intercept = 0),
                color = "grey55", linetype = "dashed", linewidth = 0.35) +
    geom_abline(slope = 1, intercept = 0, color = "black", linewidth = 0.35) +
    geom_point(aes(fill = fold), shape = 21, color = "grey20", size = 1.6, stroke = 0.1) +
    scale_fill_gradient2(name = "ESS fold improvement", trans = "log10",
                         low = "#377eb8", mid = "grey92", high = "#e41a1c", midpoint = 0,
                         breaks = c(0.2,0.5,1,2,5,10,20),
                         labels = c("0.2x","0.5x","1x","2x","5x","10x","20x")) +
    geom_text(data = folds, aes(x = esslim[2]*0.98, y = esslim[2]*0.98/k, label = paste0(k,"x")),
              size = 2.4, color = "grey35", hjust = 1, vjust = -0.35, inherit.aes = FALSE) +
    labs(x = "clade ESS (Targeted)", y = "clade ESS (Default)",
         title = paste0(mt, ": clades with posterior frequency between 5% and 95%")) +
    scale_x_continuous(limits = esslim) + scale_y_continuous(limits = esslim) +
    coord_equal() + theme_minimal() + facet_wrap(~label, nrow = 2) +
    theme(panel.grid.minor = element_blank(), legend.key.width = unit(0.3, "cm"))
  plot(p)
  ggsave(paste0("../Figures/clade_ess_", mt, "_targeted_vs_default.pdf"), p, width = 9, height = 5.5)
}

tl_all$x <- match(tl_all$dataset, dataset_order) + offsets[tl_all$method]
present <- dataset_order[dataset_order %in% tl_all$dataset]

# fold improvement over the reference setup, placed midway between the two points and
# joined by a segment, as in plotConvergence_long.R. The y midpoint is the geometric mean
# because the axis is log10, so that is what sits visually halfway.
tl_fold = do.call(rbind, lapply(split(tl_all, tl_all$dataset, drop = TRUE), function(d) {
  base <- d[d$method == ref_method, ]
  alt  <- d[d$method != ref_method, ]
  if (!nrow(base) || !nrow(alt)) return(NULL)
  data.frame(dataset = d$dataset[1], method = alt$method,
             xfrom = base$x, yfrom = base$ESS, xto = alt$x, yto = alt$ESS,
             x = (base$x + alt$x)/2, y = sqrt(base$ESS * alt$ESS),
             fold = alt$ESS / base$ESS)
}))

p = ggplot(tl_all) +
  geom_segment(data = tl_fold, aes(x = xfrom, y = yfrom, xend = xto, yend = yto),
               color = "black", linewidth = 0.05) +
  geom_point(aes(x = x, y = ESS, fill = method), color = "black", shape = 21, size = 3) +
  geom_label(data = tl_fold, aes(x = x, y = y, label = paste0(signif(fold, 2), "x")),
             size = 3, fontface = "bold", color = "black", fill = NA, label.size = NA,
             label.padding = unit(0, "lines")) +
  labs(x = "", y = "ESS of tree length") +
  scale_y_log10() + theme_minimal() +
  scale_fill_manual(name = "operator setup", values = colors) +
  scale_x_continuous(breaks = match(present, dataset_order),
                     labels = x_axis_labels[match(present, dataset_order)]) +
  theme(panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank())
plot(p)
ggsave("../Figures/treelength_ess_longerruns.pdf", p, width = 8, height = 4)
