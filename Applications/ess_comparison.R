library(stringr)
library(ggplot2)
library("coda")

rm(list=ls())

# Two convergence comparisons, one figure each.
#
#   codon    out_codon   - ESS per hour of Targeted over Default under the codon-partitioned
#                          GTR model, for the individual chains and for the combined chain
#                          (the three replicates concatenated, as logcombiner would).
#   weights  out_weights - ESS per hour across the ConsensusWeights min/max sweep,
#                          maxWeight on x, minWeight by colour.
#
# Time is the post-burnin fraction of the summed "Total calculation time" lines, as in
# plotConvergence_long.R; a run can contribute several such lines.

this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir) && is.character(this.dir)) setwd(this.dir)

colors = c("Targeted"="#e41a1c", Default="#377eb8", Intervals="#984ea3")
totOffset = 0.18
offsets = c("Default" = -totOffset, "Targeted" = totOffset)
burnin = 0.2
ref_method = "Default"
params = c("posterior", "likelihood", "prior")
param_labels = c(posterior = "posterior", likelihood = "likelihood", prior = "prior")

dir.create("../Figures", showWarnings = FALSE)

# summed wall clock of a run; several "<n> seconds" lines can accumulate in one .out
runtime_seconds <- function(outFile) {
  if (!file.exists(outFile)) return(NA_real_)
  ln <- grep("seconds", readLines(outFile, warn = FALSE), value = TRUE)
  if (!length(ln)) return(NA_real_)
  sum(as.numeric(str_match(ln, "([0-9.]+)\\s+seconds")[,2]), na.rm = TRUE)
}

# post-burnin rows of a .log, NA rows dropped
read_trace <- function(f) {
  lg <- read.table(f, header = TRUE, sep = "\t", fill = TRUE)
  lg <- lg[!apply(lg, 1, function(x) any(is.na(x))), ]
  if (nrow(lg) < 100) return(NULL)
  lg[round(nrow(lg)*burnin):nrow(lg), ]
}

# ============================================================== codon ==========

dataset_order = c("h3n2_HA", "h3n2_recent")
x_axis_labels = c("H3N2\nlong term", "H3N2\nshort term")

ind = data.frame()     # per-replicate
pool = list()          # concatenated traces, for the combined chain

for (ds in dataset_order) for (m in c("Default", "Targeted")) {
  key <- paste(ds, m)
  pool[[key]] <- list(trace = NULL, hours = 0)
  for (rp in 0:2) {
    f <- sprintf("out_codon/%s_%s_CodonGTR_1000_rep%d.log", ds, m, rp)
    if (!file.exists(f)) next
    sub <- read_trace(f); if (is.null(sub)) next
    hrs <- runtime_seconds(sub("\\.log$", ".out", f)) * (1 - burnin) / 3600
    for (p in params) {
      ind <- rbind(ind, data.frame(dataset = ds, method = m, rep = rp, param = p,
                                   ESS = as.numeric(effectiveSize(sub[[p]])),
                                   hours = hrs, states = max(sub$Sample) - min(sub$Sample),
                                   stringsAsFactors = FALSE))
    }
    pool[[key]]$trace <- rbind(pool[[key]]$trace, sub[, params, drop = FALSE])
    pool[[key]]$hours <- pool[[key]]$hours + hrs
  }
}
ind$eph <- ind$ESS / ind$hours

comb = data.frame()
for (key in names(pool)) {
  pr <- pool[[key]]
  if (is.null(pr$trace)) next
  kv <- strsplit(key, " ")[[1]]
  for (p in params) {
    comb <- rbind(comb, data.frame(dataset = kv[1], method = kv[2], param = p,
                                   ESS = as.numeric(effectiveSize(pr$trace[[p]])),
                                   hours = pr$hours, stringsAsFactors = FALSE))
  }
}
comb$eph <- comb$ESS / comb$hours

ind$x  <- match(ind$dataset,  dataset_order) + offsets[ind$method]
comb$x <- match(comb$dataset, dataset_order) + offsets[comb$method]
ind$param  <- factor(ind$param,  levels = params, labels = param_labels[params])
comb$param <- factor(comb$param, levels = params, labels = param_labels[params])

# fold label on the combined chains, drawn midway between the two methods
lab = do.call(rbind, lapply(split(comb, list(comb$dataset, comb$param), drop = TRUE), function(x) {
  base <- x[x$method == ref_method, ]; alt <- x[x$method != ref_method, ]
  if (!nrow(base) || !nrow(alt)) return(NULL)
  data.frame(dataset = x$dataset[1], param = x$param[1],
             xfrom = base$x, yfrom = base$eph, xto = alt$x, yto = alt$eph,
             x = (base$x + alt$x)/2, y = sqrt(base$eph * alt$eph),
             fold = alt$eph / base$eph)
}))
print(lab[, c("dataset","param","fold")], row.names = FALSE, digits = 3)

present <- dataset_order[dataset_order %in% ind$dataset]
p1 = ggplot() +
  geom_segment(data = lab, aes(x = xfrom, y = yfrom, xend = xto, yend = yto),
               color = "black", linewidth = 0.05) +
  geom_point(data = ind, aes(x = x, y = eph, fill = method), color = "black",
             shape = 21, size = 1.2, alpha = 0.7) +
  geom_point(data = comb, aes(x = x, y = eph, fill = method), color = "black",
             shape = 21, size = 3) +
  geom_label(data = lab, aes(x = x, y = y, label = paste0(signif(fold, 2), "x")),
             size = 3, fontface = "bold", color = "black", fill = NA, label.size = NA,
             label.padding = unit(0, "lines")) +
  facet_wrap(~param, nrow = 1, scales = "free_y") +
  labs(x = "", y = "ESS per hour") +
  scale_y_log10() +
  theme_minimal() +
  scale_fill_manual(name = "operator setup", values = colors) +
  scale_x_continuous(breaks = match(present, dataset_order),
                     labels = x_axis_labels[match(present, dataset_order)]) +
  theme(panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank())
plot(p1)
ggsave("../Figures/codon_ess_per_hour.pdf", p1, width = 9, height = 3.6)

# ============================================================= weights =========

w_datasets = c("h3n2_recent", "wnv_all")
w_labels   = c(h3n2_recent = "H3N2 short term", wnv_all = "WNV USA")

w = data.frame()
for (f in list.files("out_weights", pattern = "\\.log$", full.names = TRUE)) {
  nm <- str_match(basename(f), "^(.*)_Targeted_min([0-9.e+]+)_max([0-9.e+]+)_[0-9]+\\.log$")
  if (is.na(nm[1,1])) next
  sub <- read_trace(f); if (is.null(sub)) next
  hrs <- runtime_seconds(sub("\\.log$", ".out", f)) * (1 - burnin) / 3600
  for (p in params) {
    w <- rbind(w, data.frame(dataset = nm[1,2],
                             minWeight = as.numeric(nm[1,3]), maxWeight = as.numeric(nm[1,4]),
                             param = p, ESS = as.numeric(effectiveSize(sub[[p]])),
                             hours = hrs, states = max(sub$Sample) - min(sub$Sample),
                             stringsAsFactors = FALSE))
  }
}
w$eph <- w$ESS / w$hours
w$param <- factor(w$param, levels = params, labels = param_labels[params])
w$dataset <- factor(w$dataset, levels = w_datasets, labels = w_labels[w_datasets])
w$minWeight <- factor(w$minWeight, levels = sort(unique(w$minWeight)))

# maxWeight is treated as a discrete axis: on a log scale the uncapped case (1e6) would
# push 1..20 into an unreadable cluster at the left.
max_levels <- sort(unique(w$maxWeight))
w$maxF <- factor(w$maxWeight, levels = max_levels,
                 labels = ifelse(max_levels >= 1e6, "uncapped",
                                 format(max_levels, scientific = FALSE, trim = TRUE)))

# the sweep is one-at-a-time: the maxWeight arm is the minWeight = 0.1 series, so join
# only those points, leaving the other minWeight settings as free points at maxWeight = 10.
# Both layers share one dodge, so the 0.1 series stays on a single sub-position and the
# five minWeight settings fan out where they overlap at maxWeight = 10.
arm <- w[w$minWeight == "0.1", ]
pd <- position_dodge(width = 0.7)

p2 = ggplot(w, aes(x = maxF, y = eph, color = minWeight)) +
  geom_vline(xintercept = which(levels(w$maxF) == "10"), color = "grey80",
             linetype = "dashed", linewidth = 0.3) +
  geom_line(data = arm, aes(group = 1), color = "grey60", linewidth = 0.3, position = pd) +
  geom_point(size = 2.4, position = pd) +
  facet_grid(dataset ~ param, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = 0.12)) +
  scale_color_viridis_d(name = "minWeight", end = 0.9) +
  labs(x = "maxWeight", y = "ESS per hour") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())
plot(p2)
ggsave("../Figures/weights_ess_per_hour.pdf", p2, width = 10, height = 5)
