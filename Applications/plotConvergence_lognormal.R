library("coda")
library(stringr)
library(ggplot2)

# Convergence figures for the LogNormal-clock experiment.
# This compares the Default and Targeted operator setups, both run under a
# LogNormal relaxed clock (files named *_Default_LogNormal_* / *_Targeted_LogNormal_*).
# It is the LogNormal counterpart of plotConvergence_long.R (which handles the
# Default / Intervals / Targeted comparison under the strict clock).

rm(list=ls())

source("burnin_utils.R")   # must come AFTER rm(list=ls()), or it wipes the functions

burnin = 0.2
totOffset = 0.2

# Set the directory to the directory of the file when sourced; fall back to the
# Applications directory otherwise so it also runs via Rscript.
this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (is.null(this.dir)) this.dir <- getwd()
setwd(this.dir)

colors = c("Targeted"="#e41a1c", "Default"="#377eb8")

ESS_Target = 100

# ESS via coda::effectiveSize (coda's AR-based spectral estimator). Replaces the
# hand-rolled initial-positive-sequence estimator used previously, so every figure
# in the paper uses one definition. NOTE: coda reports higher ESS than Tracer on
# slowly drifting traces -- on WNV Default's posterior it gives ~237 against Tracer's
# ~26, and stays near 237 at every burn-in from 0.1 to 0.9.
effectiveSize <- function(x, max_lag = NULL) {
  as.numeric(coda::effectiveSize(as.mcmc(as.numeric(x))))
}

# total wall-clock seconds from a .out file (0 / NA if the run has not finished)
total_seconds_from_out <- function(logFile) {
  outFile <- gsub("\\.log$", ".out", logFile)
  if (!file.exists(outFile)) return(NA)
  outLine <- readLines(outFile)
  outLine <- outLine[grepl("seconds", outLine)]
  if (length(outLine) == 0) return(NA)
  tmp <- str_split(outLine, "\\s+")
  total <- 0
  for (i in seq_along(tmp)) {
    if (length(tmp[[i]]) > 4) total <- total + as.numeric(tmp[[i]][4])
  }
  total
}

# read a log, dropping any rows that contain NA
read_log <- function(logFile) {
  log <- read.table(logFile, header = TRUE, sep = "\t", fill = TRUE)
  if (any(is.na(log))) {
    ind <- which(apply(log, 1, function(x) any(is.na(x))))
    log <- log[-ind, ]
  }
  log
}

# first sample index from which the chain stays inside the reference HPD band
# for 10 consecutive samples (an estimate of the burn-in end point)
first_in_band <- function(vals, lower, upper) {
  ind <- which(vals > lower & vals < upper)
  if (length(ind) < 11) return(length(vals))
  for (i in seq(1, length(ind) - 10)) {
    if (all(ind[i] + seq(1, 10) == ind[(i + 1):(i + 10)])) return(ind[i])
  }
  length(vals)
}

# number of samples needed to reach ESS > ESS_Target, searching over burn-in
samples_to_ess <- function(log, header, first_sample) {
  vals <- log[, header]
  for (j in seq(first_sample, length(vals) - ESS_Target)) {
    if (effectiveSize(vals[j:length(vals)]) > ESS_Target) {
      k <- length(vals)
      ess_val <- effectiveSize(vals[j:k])
      while (ess_val > ESS_Target) {
        momentum <- as.numeric(ceiling((k - k * ESS_Target / ess_val) / 4))
        k <- round(k - momentum)
        ess_val <- effectiveSize(vals[j:k])
      }
      for (i in seq(k, length(vals) - ESS_Target)) {
        if (effectiveSize(vals[j:i]) > ESS_Target) return(log[i, "Sample"])
      }
    }
  }
  NA
}

# ---- gather the LogNormal log files -----------------------------------------
logFiles <- list.files(path = "out_long", pattern = "LogNormal.*\\.log$", full.names = TRUE)
# remove sars from the log files
logFiles <- logFiles[!grepl("sars", logFiles, ignore.case = TRUE)]

# parse file names: <a>_<b>_<method>_LogNormal_<samples>_<rep>
meta <- data.frame()
for (logFile in logFiles) {
  name <- str_split(str_replace(str_replace(logFile, "out_long/", ""), "\\.log", ""), "_")[[1]]
  meta <- rbind(meta, data.frame(
    logFile = logFile,
    key = paste(name[1], name[2], sep = "_"),
    method = name[3],
    samples = name[5],
    rep = name[6],
    seconds = total_seconds_from_out(logFile),
    stringsAsFactors = FALSE))
}

# keep only datasets where both methods have all reps finished
complete_keys <- c()
for (k in unique(meta$key)) {
  sub <- meta[meta$key == k, ]
  ok <- all(c("Default", "Targeted") %in% sub$method) && !any(is.na(sub$seconds))
  if (ok) complete_keys <- c(complete_keys, k) else
    message("skipping incomplete/partial dataset: ", k)
}
meta <- meta[meta$key %in% complete_keys, ]

# dataset ordering + pretty x-axis labels
key_labels <- c(h3n2_HA = "H3N2\nlong term", h3n2_recent = "H3N2\nshort term",
                infB_PB1 = "Influenza B\nlong term", mpxv_all = "MPXV\nUSA",
                wnv_all = "WNV\nUSA")
dataset_keys <- intersect(names(key_labels), unique(meta$key))
x_axis_labels <- key_labels[dataset_keys]

headers <- c("posterior", "likelihood", "prior")

# ---- per-run quantities ------------------------------------------------------
data_convergence <- data.frame()
posterior_combined <- data.frame()
time_to_convergence <- data.frame()

for (i in seq_len(nrow(meta))) {
  logFile <- meta$logFile[i]
  key <- meta$key[i]; method <- meta$method[i]; rep <- meta$rep[i]
  x_val <- which(dataset_keys == key)
  offset <- if (method == "Targeted") totOffset else -totOffset
  message(logFile)

  log <- read_log(logFile)
  # reference HPD band from the Targeted run of the same dataset/rep
  ref_file <- str_replace(logFile, paste0("_", method, "_"), "_Targeted_")
  ref <- read_log(ref_file)
  total_seconds <- meta$seconds[i]

  for (header in headers) {
    # Burn-in: the first logged iteration followed by 10 consecutive iterations inside the
    # 95% HPD of the stationary phase, AND whose next 1000 iterations average within one
    # standard deviation of the stationary mean. The first condition is local, so it
    # resolves short burn-ins; the second stops a chain being credited while it is still
    # drifting through the HPD. See burnin_utils.R.
    #
    # The stationary phase is pooled over ALL Targeted replicates of the dataset rather
    # than read from the single matching replicate, so the target is not itself noisy.
    ref_int <- reference_interval(logFile, header, method)
    if (is.null(ref_int)) {                       # fall back to the matching replicate
      ref_tail <- ref[round(nrow(ref) / 2):nrow(ref), header]
      ref_int <- list(mu = mean(ref_tail), sd = sd(ref_tail),
                      lo = unname(quantile(ref_tail, 0.025)),
                      hi = unname(quantile(ref_tail, 0.975)))
    }

    subset_log <- log[round(nrow(log) * burnin):nrow(log), ]
    ess <- effectiveSize(subset_log[, header])
    low_ESS <- ess < ESS_Target
    # NA means the chain never reached stationarity; first_in_band() returned the chain
    # length there, which turns a failure to converge into a finite burn-in
    i_first <- combined_arrival_index(log[, header], ref_int)
    first_sample <- if (is.na(i_first)) NA else i_first

    stc <- if (!low_ESS && !is.na(first_sample)) samples_to_ess(log, header, first_sample) else NA
    ratio <- if (is.na(stc)) 1 else stc / max(log[, "Sample"])

    time_to_convergence <- rbind(time_to_convergence, data.frame(
      x = x_val + offset, key = key, rep = rep, header = header,
      low_ESS = low_ESS || is.na(stc), method = method,
      time = total_seconds * ratio))

    data_convergence <- rbind(data_convergence, data.frame(
      x = x_val + offset, key = key, rep = rep, name = "individual",
      header = header, method = method, ess = ess,
      time = total_seconds * (1 - burnin),
      burnin = if (is.na(first_sample)) NA else log[first_sample, "Sample"]))

    posterior_combined <- rbind(posterior_combined, data.frame(
      key = key, rep = rep, header = header, method = method,
      samples = subset_log[, "Sample"], time = total_seconds * (1 - burnin),
      value = subset_log[, header]))
  }
}

# ---- combined (across reps) ESS ---------------------------------------------
methods <- c("Default", "Targeted")
offset <- c(-totOffset, totOffset)
for (key in dataset_keys) {
  for (header in headers) {
    for (m in seq_along(methods)) {
      c <- methods[m]
      sel <- posterior_combined$key == key & posterior_combined$method == c &
             posterior_combined$header == header
      total_time <- 0
      for (r in unique(posterior_combined$rep[sel])) {
        v <- posterior_combined[sel & posterior_combined$rep == r, "time"]
        total_time <- total_time + v[1]
      }
      ess <- effectiveSize(posterior_combined[sel, "value"])
      data_convergence <- rbind(data_convergence, data.frame(
        x = which(dataset_keys == key) + offset[m], key = key, rep = "combined",
        name = "combined", header = header, method = c, ess = ess,
        time = total_time, burnin = NA))
    }
  }
}

# ---- Targeted-vs-Default improvement factor (combined ESS per hour) ---------
improvement <- data.frame()
lines <- data.frame()
for (key in dataset_keys) {
  for (header in headers) {
    from <- data_convergence[data_convergence$key == key & data_convergence$header == header &
                             data_convergence$name == "combined" & data_convergence$method == "Default", ]
    to   <- data_convergence[data_convergence$key == key & data_convergence$header == header &
                             data_convergence$name == "combined" & data_convergence$method == "Targeted", ]
    ess_from <- from$ess / from$time * 3600
    ess_to   <- to$ess / to$time * 3600
    x_val <- which(dataset_keys == key)
    lines <- rbind(lines, data.frame(xfrom = x_val - totOffset, yfrom = ess_from,
                                      xto = x_val + totOffset, yto = ess_to, header = header))
    improvement <- rbind(improvement, data.frame(
      x = x_val, y = mean(c(ess_to, ess_from)) * 0.8, header = header,
      improvement = ess_to / ess_from))
  }
}

# ---- Targeted-vs-Default improvement factor (time to ESS > 100) -------------
time_improvement <- data.frame()
for (key in dataset_keys) {
  for (header in headers) {
    from <- time_to_convergence[time_to_convergence$key == key &
                                time_to_convergence$header == header &
                                time_to_convergence$method == "Default", ]
    to   <- time_to_convergence[time_to_convergence$key == key &
                                time_to_convergence$header == header &
                                time_to_convergence$method == "Targeted", ]
    avg <- c()
    for (f in from$time) for (t in to$time) avg <- c(avg, log(f / t))
    uncertain <- if (any(from$low_ESS) || any(to$low_ESS)) "+" else ""
    time_improvement <- rbind(time_improvement, data.frame(
      x = which(dataset_keys == key),
      y = mean(c(from$time, to$time)) * 0.8, header = header,
      improvement = exp(mean(avg)), uncertain = uncertain))
  }
}

# ---- Targeted-vs-Default improvement factor (burn-in length) ----------------
burnin_improvement <- data.frame()
for (key in dataset_keys) {
  for (header in headers) {
    sel <- data_convergence$key == key & data_convergence$header == header &
           data_convergence$name == "individual"
    from <- data_convergence[sel & data_convergence$method == "Default", "burnin"]
    to   <- data_convergence[sel & data_convergence$method == "Targeted", "burnin"]
    from <- from[!is.na(from)]; to <- to[!is.na(to)]
    if (length(from) == 0 || length(to) == 0) next
    avg <- c()
    for (f in from) for (t in to) avg <- c(avg, log(f / t))
    burnin_improvement <- rbind(burnin_improvement, data.frame(
      x = which(dataset_keys == key),
      y = mean(c(from, to)) * 0.8, header = header,
      improvement = exp(mean(avg))))
  }
}

# ---- factor ordering for facets ---------------------------------------------
for (df in c("data_convergence", "improvement", "lines", "time_to_convergence", "time_improvement", "burnin_improvement")) {
  d <- get(df); d$header <- factor(d$header, levels = headers); assign(df, d)
}
data_convergence$name <- factor(paste(data_convergence$name, "runs"),
                                levels = c("combined runs", "individual runs"))

shade <- function() list(
  annotate("rect", xmin = 0.5, xmax = 1.5, ymin = 0, ymax = Inf, fill = "grey70", alpha = .3),
  annotate("rect", xmin = 2.5, xmax = 3.5, ymin = 0, ymax = Inf, fill = "grey70", alpha = .3),
  annotate("rect", xmin = 4.5, xmax = 5.5, ymin = 0, ymax = Inf, fill = "grey70", alpha = .3))

# ---- figure 1: ESS per hour --------------------------------------------------
p <- ggplot() + shade() +
  geom_segment(data = lines, aes(x = xfrom, y = yfrom, xend = xto, yend = yto), size = 0.05) +
  geom_point(data = data_convergence, aes(x = x, y = ess / time * 3600, fill = method, size = name),
             color = "black", shape = 21) +
  geom_label(data = improvement, aes(x = x, y = y, label = round(improvement, 1)),
             size = 3, fontface = "bold", fill = NA, label.size = NA,
             label.padding = unit(0, "lines"), vjust = 0) +
  labs(x = "", y = "ESS per hour", title = "LogNormal clock") +
  facet_grid(header ~ .) + scale_y_log10() + theme_minimal() +
  scale_fill_manual(name = "operator setup", values = colors) +
  scale_size_manual(name = "", values = c(3, 1)) +
  scale_x_continuous(breaks = seq_along(dataset_keys), labels = x_axis_labels) +
  theme(panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank())
ggsave("../Figures/convergence_lognormal.pdf", p, width = 8, height = 4)

# ---- figure 2: number of samples in the burn-in phase -----------------------
p <- ggplot(data_convergence[data_convergence$name == "individual runs", ],
            aes(x = x, y = burnin, fill = method)) + shade() +
  geom_point(shape = 21) +
  geom_label(data = burnin_improvement, aes(x = x, y = y, label = signif(round(improvement, 1), 2)),
             inherit.aes = FALSE, size = 3, fontface = "bold", fill = NA, label.size = NA,
             label.padding = unit(0, "lines"), vjust = 0) +
  labs(x = "", y = "Number of samples for burnin phase", title = "LogNormal clock") +
  facet_grid(header ~ .) + scale_y_log10() + theme_minimal() +
  scale_fill_manual(name = "operator setup", values = colors) +
  scale_x_continuous(breaks = seq_along(dataset_keys), labels = x_axis_labels) +
  theme(panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank())
ggsave("../Figures/burnin_lognormal.pdf", p, width = 8, height = 4)
# kept so plotLogNormalFigure.R can place this exact panel beside the rate tree
saveRDS(p, "cache_burnin_lognormal_plot.rds")

# ---- figure 3: hours to ESS > 100 -------------------------------------------
p <- ggplot(time_to_convergence, aes(x = x, y = time / 3600, fill = method, shape = low_ESS)) +
  shade() + geom_point(color = "black") +
  scale_shape_manual(values = c(21, 24), name = "ESS below threshold") +
  geom_label(data = time_improvement,
             aes(x = x, y = y / 3600, label = paste0(signif(round(improvement, 1), 2), uncertain)),
             inherit.aes = FALSE, size = 3, fontface = "bold", fill = NA, label.size = NA,
             label.padding = unit(0, "lines"), vjust = 0) +
  labs(x = "", y = "Hours to ESS > 100", title = "LogNormal clock") +
  facet_grid(header ~ .) + scale_y_log10() + theme_minimal() +
  scale_fill_manual(name = "operator setup", values = colors) +
  scale_x_continuous(breaks = seq_along(dataset_keys), labels = x_axis_labels) +
  theme(panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank())
ggsave("../Figures/time_to_convergence_lognormal.pdf", p, width = 8, height = 4)

message("done: convergence_lognormal.pdf, burnin_lognormal.pdf, time_to_convergence_lognormal.pdf")
