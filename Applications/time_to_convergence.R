library(stringr)
library(ggplot2)
rm(list=ls())

# Wall-clock time to reach stationarity, using the burn-in criterion in burnin_utils.R:
# the first sample followed by 10 consecutive samples inside the reference interval whose
# next 1000 samples also average within 1 reference SD of the reference mean. The reference
# is the pooled second half of the Targeted replicates -- Targeted converges in every
# scenario, so its stationary distribution defines the target the other setups must reach.
#
# Time is burn-in states x wall clock per state. Several "Total calculation time" lines can
# appear in one .out (resumed runs), so they are summed, as in plotConvergence_long.R.

this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir) && is.character(this.dir)) setwd(this.dir)
source("burnin_utils.R")

colors = c("Targeted"="#e41a1c", Default="#377eb8", Intervals="#984ea3")
totOffset = 0.35
offsets = c("Default" = -totOffset, "Intervals" = 0, "Targeted" = totOffset)
dataset_order = c("h3n2_HA","h3n2_recent","infB_PB1","mpxv_all","wnv_all")
x_axis_labels = c("H3N2\nlong term","H3N2\nshort term","Influenza B\nlong term",
                  "MPXV\n USA","WNV\nUSA")
ntax = c("h3n2_HA"="1000","h3n2_recent"="1000","infB_PB1"="1000",
         "mpxv_all"="733","wnv_all"="1000")
method_order = c("Targeted","Intervals","Default")
header  = "posterior"
ref_method = "Default"      # fold labels are relative to this

runtime_seconds <- function(outFile) {
  if (!file.exists(outFile)) return(NA_real_)
  ln <- grep("seconds", readLines(outFile, warn = FALSE), value = TRUE)
  if (!length(ln)) return(NA_real_)
  sum(as.numeric(str_match(ln, "([0-9.]+)\\s+seconds")[,2]), na.rm = TRUE)
}

d = data.frame()
for (ds in dataset_order) for (m in method_order) for (rp in 0:2) {
  f <- sprintf("out_long/%s_%s_%s_rep%d.log", ds, m, ntax[[ds]], rp)
  if (!file.exists(f)) next
  lg <- read.table(f, header = TRUE, sep = "\t", fill = TRUE)
  lg <- lg[!apply(lg, 1, function(x) any(is.na(x))), ]
  ri <- reference_interval(f, header, m)
  i  <- combined_arrival_index(lg[[header]], ri)
  secs <- runtime_seconds(sub("\\.log$", ".out", f))
  tot  <- max(lg$Sample)
  d = rbind(d, data.frame(dataset = ds, method = m, rep = rp,
                          burnin_states = if (is.na(i)) NA_real_ else lg$Sample[i],
                          total_states = tot, seconds = secs,
                          hours = if (is.na(i)) NA_real_ else
                                  secs * (lg$Sample[i] / tot) / 3600))
  print(sprintf("%-12s %-10s rep%d  burnin %12s states  %7.2f h",
                ds, m, rp, format(d$burnin_states[nrow(d)], big.mark = ","),
                d$hours[nrow(d)]))
}
dir.create("clade_out", showWarnings = FALSE)
write.csv(d, "clade_out/time_to_convergence.csv", row.names = FALSE)

med <- aggregate(cbind(hours, burnin_states) ~ dataset + method, d, median)
med$x <- match(med$dataset, dataset_order) + offsets[med$method]
d$x   <- match(d$dataset, dataset_order) + offsets[d$method]
present <- dataset_order[dataset_order %in% d$dataset]

# fold vs the reference method, drawn between the two points as in plotConvergence_long.R
lab = do.call(rbind, lapply(split(med, med$dataset, drop = TRUE), function(x) {
  base <- x[x$method == ref_method, ]
  if (!nrow(base)) return(NULL)
  alt <- x[x$method != ref_method, ]
  data.frame(dataset = x$dataset[1], method = alt$method,
             xfrom = base$x, yfrom = base$hours, xto = alt$x, yto = alt$hours,
             x = (base$x + alt$x)/2, y = sqrt(base$hours * alt$hours),
             fold = base$hours / alt$hours)
}))
print(med[order(match(med$dataset, dataset_order), med$method), ], row.names = FALSE, digits = 4)
print(lab[, c("dataset","method","fold")], row.names = FALSE, digits = 3)

p = ggplot() +
  geom_segment(data = lab, aes(x = xfrom, y = yfrom, xend = xto, yend = yto),
               color = "black", linewidth = 0.05) +
  geom_point(data = d, aes(x = x, y = hours, fill = method), color = "black",
             shape = 21, size = 1.2, alpha = 0.7) +
  geom_point(data = med, aes(x = x, y = hours, fill = method), color = "black",
             shape = 21, size = 3) +
  geom_label(data = lab, aes(x = x, y = y, label = paste0(signif(fold, 2), "x")),
             size = 3, fontface = "bold", color = "black", fill = NA, label.size = NA,
             label.padding = unit(0, "lines")) +
  labs(x = "", y = "hours to stationarity") +
  scale_y_log10() +
  theme_minimal() +
  scale_fill_manual(name = "operator setup", values = colors) +
  scale_x_continuous(breaks = match(present, dataset_order),
                     labels = x_axis_labels[match(present, dataset_order)]) +
  theme(panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank())
plot(p)
ggsave("../Figures/time_to_convergence_longerruns.pdf", p, width = 8, height = 4)
