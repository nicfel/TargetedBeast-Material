library(stringr)
library(ggplot2)
rm(list=ls())

# Shows, for every chain, where the burn-in rule says stationarity was reached: the trace,
# the reference interval it is matched against, and a vertical line at the declared
# arrival. This is the check that the rule fires somewhere sensible rather than on a
# transient pass or at the very end of the chain.

this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir) && is.character(this.dir)) setwd(this.dir)
source("burnin_utils.R")

rep_colors = c("0"="#1b9e77", "1"="#d95f02", "2"="#7570b3")
method_order  = c("Targeted","Intervals","Default")
dataset_order = c("h3n2_HA","h3n2_recent","infB_PB1","mpxv_all","wnv_all")
dataset_lab   = c("H3N2 long term","H3N2 short term","Influenza B long term",
                  "MPXV USA","WNV USA")
header = "posterior"
# how far either side of the reference distribution to show, in reference SDs: the start of
# a burn-in is orders of magnitude away, so the full range flattens the band to a line
y_sd_range = 10

logFiles <- list.files("out_long", pattern = "\\.log$", full.names = TRUE)
logFiles <- logFiles[!grepl("LogNormal|sars", logFiles, ignore.case = TRUE)]

tr = data.frame(); bands = data.frame(); arr = data.frame()
for (lf in logFiles) {
  nm <- str_match(basename(lf), "^(.*)_(Default|Intervals|Targeted)_([0-9]+)_rep([0-9]+)\\.log$")
  if (is.na(nm[1,1]) || !(nm[1,2] %in% dataset_order)) next
  ds <- nm[1,2]; m <- nm[1,3]; rp <- nm[1,5]
  lg <- read.table(lf, header = TRUE, sep = "\t", fill = TRUE)
  lg <- lg[!apply(lg, 1, function(x) any(is.na(x))), ]
  r    <- reference_band(lf, header, m)          # band, for drawing only
  rsrt <- reference_sample(lf, header, m)        # pooled draws, for the KS criterion
  st   <- arrival_state_ks(lg, header, rsrt, window = 100)
  # raw trace, so the declared arrival can be checked against what the chain actually did
  tr  = rbind(tr,  data.frame(dataset = ds, method = m, rep = rp,
                              Sample = lg$Sample, value = lg[[header]]))
  arr = rbind(arr, data.frame(dataset = ds, method = m, rep = rp, state = st))
  if (!is.null(r) && !nrow(bands[bands$dataset == ds, ]))
    bands = rbind(bands, data.frame(dataset = ds,
                                    lo = unname(quantile(rsrt, 0.025)),
                                    hi = unname(quantile(rsrt, 0.975)),
                                    ymin = r$mu - y_sd_range * r$sd,
                                    ymax = r$mu + y_sd_range * r$sd))
  print(paste0(basename(lf), ": ", ifelse(is.na(st), "NEVER", format(st, big.mark = ","))))
}

tr  <- tr[tr$Sample > 0, ]                       # log x axis
tr  <- merge(tr, bands[, c("dataset","ymin","ymax")], by = "dataset")
tr  <- tr[tr$value >= tr$ymin & tr$value <= tr$ymax, ]

fac <- function(x) {
  x$method  <- factor(x$method, levels = method_order)
  x$label   <- factor(dataset_lab[match(x$dataset, dataset_order)], levels = dataset_lab)
  x
}
tr <- fac(tr); arr <- fac(arr)
# the reference band is drawn as the central 95% of reference DRAWS, which is what the KS
# criterion compares against; it depends only on the dataset, so it is replicated into every panel
bands <- merge(bands, expand.grid(dataset = dataset_order, method = method_order,
                                  stringsAsFactors = FALSE), by = "dataset")
bands <- fac(bands)
bands$xlo <- min(tr$Sample); bands$xhi <- max(tr$Sample)

p = ggplot() +
  geom_rect(data = bands, aes(xmin = xlo, xmax = xhi, ymin = lo, ymax = hi),
            fill = "grey75", alpha = 0.55, inherit.aes = FALSE) +
  geom_line(data = tr, aes(x = Sample, y = value, color = rep), linewidth = 0.15, alpha = 0.7) +
  geom_vline(data = arr[!is.na(arr$state), ],
             aes(xintercept = state, color = rep), linetype = "dashed", linewidth = 0.4) +
  labs(x = "state", y = header) +
  scale_x_log10() +
  scale_color_manual(name = "replicate", values = rep_colors) +
  theme_minimal() +
  facet_grid(label ~ method, scales = "free_y") +
  theme(panel.grid.minor = element_blank(), legend.position = "top",
        strip.text.y = element_text(size = 7))
plot(p)
ggsave("../Figures/burnin_diagnostic_longerruns.pdf", p, width = 10, height = 9)
dir.create("clade_out", showWarnings = FALSE)
write.csv(arr, "clade_out/burnin_arrival.csv", row.names = FALSE)
