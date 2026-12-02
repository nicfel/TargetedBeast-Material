library(stringr)
library(seqinr)
library(ggplot2)
library(gridExtra)
library("colorblindr")
library("coda")

# Clear workspace
rm(list=ls())

burnin = 0.2
# Set the directory to the directory of the file (works when sourced in RStudio;
# falls back to the current working directory under Rscript)
this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir)) setwd(this.dir)

colors = c("Targeted"="#e41a1c", Default="#377eb8")

ESS_Target = 100

# ESS via coda::effectiveSize (coda's AR-based spectral estimator). Replaces the
# hand-rolled initial-positive-sequence estimator used previously, so every figure
# in the paper uses one definition. NOTE: coda reports higher ESS than Tracer on
# slowly drifting traces -- on WNV Default's posterior it gives ~237 against Tracer's
# ~26, and stays near 237 at every burn-in from 0.1 to 0.9.
effectiveSize <- function(x, max_lag = NULL) {
  as.numeric(coda::effectiveSize(as.mcmc(as.numeric(x))))
}

# helper: total wall-clock seconds from the matching .out file
read_total_seconds <- function(logFile) {
  outLine = readLines(gsub(".log", ".out", logFile))
  outLine = outLine[grepl("seconds", outLine)]
  tmp = str_split(outLine, "\\s+")
  total_seconds = 0
  for (i in seq_along(tmp)) {
    if (length(tmp[[i]]) > 4) {
      total_seconds = total_seconds + as.numeric(tmp[[i]][4])
    }
  }
  total_seconds
}

# helper: find the first sample at which 10 consecutive samples fall inside the
# reference 95% HPD (i.e. the chain has reached the stationary region)
first_stationary_sample <- function(values, lower, upper) {
  ind = which(values > lower & values < upper)
  first_sample = NA
  if (length(ind) > 10) {
    for (i in seq(1, length(ind) - 10)) {
      is_first = TRUE
      for (j in seq(1, 10)) {
        if (ind[i] + j != ind[i + j]) {
          is_first = FALSE
          break
        }
      }
      if (is_first) {
        first_sample = ind[i]
        break
      }
    }
  }
  if (is.na(first_sample)) first_sample = length(values)
  first_sample
}


# get all Targeted log files in out_short; each is paired with its Default twin.
# Filenames are: {organism}_{gene}_{method}_LogNormal_{size}.log
logFiles <- list.files(path = "out_short", pattern = "\\.log", full.names = TRUE)
logFiles <- logFiles[grepl("Targeted", logFiles)]
# remove sars from the log files (mirrors plotConvergence_long.R)
logFiles <- logFiles[!grepl("sars", logFiles, ignore.case = TRUE)]

data_convergence = data.frame()

for (logFile in logFiles) {
  print(logFile)
  tmp <- str_replace(logFile, "out_short/", "")
  tmp <- str_replace(tmp, "\\.log", "")
  name = str_split(tmp, "_")[[1]]

  organism = paste(name[[1]], name[[2]])   # e.g. "h3n2 HA"
  size = as.numeric(name[[5]])             # dataset size: 50 / 71 / 100 / 141 / 200

  defaultFile = str_replace(logFile, name[[3]], "Default")

  # read Targeted and Default logs, drop rows containing NA
  log <- read.table(logFile, header = TRUE, sep = "\t", fill = TRUE)
  if (any(is.na(log))) log = log[-which(apply(log, 1, function(x) any(is.na(x)))), ]
  log.default <- read.table(defaultFile, header = TRUE, sep = "\t", fill = TRUE)
  if (any(is.na(log.default))) log.default = log.default[-which(apply(log.default, 1, function(x) any(is.na(x)))), ]

  total_seconds = read_total_seconds(logFile)
  total_seconds.default = read_total_seconds(defaultFile)

  for (header in c("posterior", "likelihood", "prior")) {
    subset_log = log[round(nrow(log) * burnin):nrow(log), ]
    subset_log_default = log.default[round(nrow(log.default) * burnin):nrow(log.default), ]

    ess <- effectiveSize(subset_log[, header])
    ess.default <- effectiveSize(subset_log_default[, header])

    # use the Targeted run as the reference distribution for burnin detection
    limits_upper <- quantile(log[round(nrow(log) / 2):nrow(log), header], 0.975)
    limits_lower <- quantile(log[round(nrow(log) / 2):nrow(log), header], 0.025)

    first_sample = first_stationary_sample(log[, header], limits_lower, limits_upper)
    first_sample_default = first_stationary_sample(log.default[, header], limits_lower, limits_upper)

    # ESS per hour and burnin length for each method
    data_convergence <- rbind(data_convergence,
      data.frame(organism = organism, size = size, header = header,
                 method = "Targeted", ess = ess,
                 time = total_seconds * (1 - burnin),
                 burnin = log[first_sample, "Sample"]))
    data_convergence <- rbind(data_convergence,
      data.frame(organism = organism, size = size, header = header,
                 method = "Default", ess = ess.default,
                 time = total_seconds.default * (1 - burnin),
                 burnin = log.default[first_sample_default, "Sample"]))
  }
}

# order facets consistently
data_convergence$header <- factor(data_convergence$header,
                                  levels = c("posterior", "likelihood", "prior"))

data_convergence$ess_per_hour = data_convergence$ess / data_convergence$time * 60 * 60

x_breaks = sort(unique(data_convergence$size))

# fold-improvement in ESS per hour of Targeted over Default, per organism/size/header,
# placed (on the log scale) at the geometric mean of the two points it compares
improvement = data.frame()
for (org in unique(data_convergence$organism)) {
  for (sz in unique(data_convergence$size)) {
    for (h in levels(data_convergence$header)) {
      sub = data_convergence[data_convergence$organism == org &
                             data_convergence$size == sz &
                             data_convergence$header == h, ]
      t = sub$ess_per_hour[sub$method == "Targeted"]
      d = sub$ess_per_hour[sub$method == "Default"]
      if (length(t) == 1 && length(d) == 1) {
        improvement = rbind(improvement,
          data.frame(organism = org, size = sz, header = h,
                     ratio = t / d, y = max(t, d)))
      }
    }
  }
}
improvement$header <- factor(improvement$header, levels = levels(data_convergence$header))


# ESS per hour vs dataset size, one panel per organism
p = ggplot(data_convergence, aes(x = size, y = ess_per_hour, color = method, fill = method)) +
  geom_line() +
  geom_point(shape = 21, color = "black", size = 2) +
  geom_label(data = improvement, inherit.aes = FALSE,
             aes(x = size, y = y, label = paste0(round(ratio, 1), "x")),
             size = 2.5, fontface = "bold", color = "black",
             fill = NA, label.size = NA,
             label.padding = unit(0., "lines"), vjust = -0.6) +
  labs(x = "Number of sequences", y = "ESS per hour") +
  facet_grid(header ~ organism) +
  scale_x_log10(breaks = x_breaks, expand = expansion(mult = 0.12)) +
  scale_y_log10(expand = expansion(mult = c(0.05, 0.18))) +
  theme_minimal() +
  scale_fill_manual(name = "operator setup", values = colors) +
  scale_color_manual(name = "operator setup", values = colors) +
  theme(panel.grid.minor = element_blank())
plot(p)
ggsave("../Figures/convergence_shortruns.pdf", p, width = 10, height = 4)


# burnin length vs dataset size, one panel per organism
p = ggplot(data_convergence, aes(x = size, y = burnin, color = method, fill = method)) +
  geom_line() +
  geom_point(shape = 21, color = "black", size = 2) +
  labs(x = "Number of sequences", y = "Number of samples for burnin phase") +
  facet_grid(header ~ organism) +
  scale_x_log10(breaks = x_breaks) +
  scale_y_log10() +
  theme_minimal() +
  scale_fill_manual(name = "operator setup", values = colors) +
  scale_color_manual(name = "operator setup", values = colors) +
  theme(panel.grid.minor = element_blank())
plot(p)
ggsave("../Figures/burnin_shortruns.pdf", p, width = 10, height = 4)
