library(ggplot2)
rm(list=ls())

# WNV only, replicate 0, three methods: raw trace plus a forward moving average.
#
# The moving average is plotted AT THE FIRST SAMPLE of its window and averages the next
# `ma_states` states, i.e. "if burn-in ended here, this is the mean of what follows".
# That is the quantity a burn-in rule should be testing, and plotting it this way makes
# the rule visually checkable: the curve should meet the reference band exactly where
# stationarity begins.

this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir) && is.character(this.dir)) setwd(this.dir)
source("burnin_utils.R")

method_order = c("Targeted","Intervals","Default")
datasets = c("h3n2_HA"="H3N2 long term", "h3n2_recent"="H3N2 short term",
             "infB_PB1"="Influenza B long term", "mpxv_all"="MPXV USA",
             "wnv_all"="WNV USA")
ntax = c("h3n2_HA"="1000","h3n2_recent"="1000","infB_PB1"="1000",
         "mpxv_all"="733","wnv_all"="1000")
headers   = c("posterior","likelihood","prior")
# forward means over several horizons, in SAMPLES. Burn-in here spans three orders of
# magnitude (the Targeted prior settles in ~8 samples, the Default posterior takes
# thousands), so no single averaging length resolves all of them: a long window smooths a
# short burn-in away, a short one has no power on a long one.
ma_samples = c(1000)   # the horizon the burn-in criterion uses
trend_window = 400      # samples used for the local trend test (2e6 states)
reps      = 0:2     # all three; the raw trace is drawn for trace_rep only, to limit clutter
trace_rep = 0
y_sd_range = 10

allarr = data.frame()
for (ds in names(datasets)) {
dat = data.frame(); bands = data.frame(); arr = data.frame()
for (m in method_order) for (rp in reps) {
  f <- sprintf("out_long/%s_%s_%s_rep%d.log", ds, m, ntax[[ds]], rp)
  if (!file.exists(f)) next
  lg <- read.table(f, header = TRUE, sep = "\t", fill = TRUE)
  lg <- lg[!apply(lg, 1, function(x) any(is.na(x))), ]
  sp <- median(diff(lg$Sample))
  for (header in headers) {
    v <- lg[[header]]
    cs <- cumsum(c(0, v))
    if (rp == trace_rep)
      dat = rbind(dat, data.frame(method = m, header = header, rep = rp, kind = "trace",
                                  Sample = lg$Sample, value = v))
    for (w in ma_samples) {
      if (length(v) <= w) next
      fwd <- (cs[(w+1):(length(v)+1)] - cs[1:(length(v)-w+1)]) / w   # mean of the NEXT w
      dat = rbind(dat, data.frame(method = m, header = header, rep = rp,
                                  kind = paste0("next ", w),
                                  Sample = lg$Sample[1:(length(v)-w+1)], value = fwd))
    }
    # burn-in: first sample followed by 10 consecutive samples inside the reference
    # interval AND whose next 1000 samples average within 1 reference SD of the reference
    # mean. The first condition gives resolution on short burn-ins, the second stops a
    # chain being credited while it is still drifting through the interval.
    ri <- reference_interval(f, header, m)
    ia <- first_stationary_index(v, ri)
    ib <- combined_arrival_index(v, ri)
    arr = rbind(arr, data.frame(method = m, header = header, rep = rp,
                                consec = if (is.na(ia)) NA_real_ else lg$Sample[ia],
                                state  = if (is.na(ib)) NA_real_ else lg$Sample[ib]))
    if (rp == trace_rep && !nrow(bands[bands$header == header, ])) {
      rs <- reference_sample(f, header, m)
      bands = rbind(bands, data.frame(header = header,
                     lo = unname(quantile(rs, 0.025)), hi = unname(quantile(rs, 0.975)),
                     mu = mean(rs), sd = sd(rs)))
    }
    # combined criterion: no local trend AND the forward mean at the right level. Either
    # alone fires early -- the level test on a chain passing through, the trend test on a
    # chain that has stopped drifting but stalled off-target.

  }

}
dat$method <- factor(dat$method, levels = method_order)
dat$header <- factor(dat$header, levels = headers)
dat$kind   <- factor(dat$kind, levels = c("trace", paste0("next ", ma_samples)))
arr$method <- factor(arr$method, levels = method_order)
arr$header <- factor(arr$header, levels = headers)


bands$header <- factor(bands$header, levels = headers)
dat <- dat[dat$Sample > 0, ]
# clip per statistic: they are on different scales
dat <- merge(dat, bands[, c("header","mu","sd")], by = "header")
dat <- dat[dat$value >= dat$mu - y_sd_range*dat$sd &
           dat$value <= dat$mu + y_sd_range*dat$sd, ]
bands$xlo <- min(dat$Sample); bands$xhi <- max(dat$Sample)

p = ggplot() +
  geom_rect(data = bands, aes(xmin = xlo, xmax = xhi, ymin = lo, ymax = hi),
            fill = "grey75", alpha = 0.55, inherit.aes = FALSE) +
  geom_line(data = dat[dat$kind == "trace", ],
            aes(x = Sample, y = value), color = "grey60", linewidth = 0.1, alpha = 0.5) +
  geom_line(data = dat[dat$kind != "trace", ],
            aes(x = Sample, y = value, color = factor(rep), group = interaction(rep, kind)),
            linewidth = 0.5) +
  geom_vline(data = arr[!is.na(arr$state), ],
             aes(xintercept = state, color = factor(rep)),
             linetype = "dashed", linewidth = 0.45) +
  scale_color_manual(name = "replicate",
                     values = c("0"="#1b9e77", "1"="#d95f02", "2"="#7570b3")) +
  labs(x = "state", y = "",
       title = datasets[[ds]]) +
  scale_x_log10() +
  theme_minimal() +
  facet_grid(header ~ method, scales = "free_y") +
  theme(panel.grid.minor = element_blank())
plot(p)
ggsave(sprintf("../Figures/burnin_%s.pdf", ds), p, width = 10, height = 8)
arr$dataset <- ds
allarr <- rbind(allarr, arr)
}
dir.create("clade_out", showWarnings = FALSE)
write.csv(allarr, "clade_out/burnin_combined.csv", row.names = FALSE)
cat("\n=== burn-in (median over replicates), in states ===\n")
med <- aggregate(state ~ dataset + method + header, allarr, median)
w <- reshape(med, idvar = c("dataset","header"), timevar = "method", direction = "wide")
names(w) <- sub("state\\.", "", names(w))
w <- w[order(match(w$dataset, names(datasets)), w$header), ]
w$fold_Default <- round(w$Default / w$Targeted, 1)
print(w, row.names = FALSE)
