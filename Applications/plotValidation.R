library("coda")
library(stringr)
library(ggplot2)
library(patchwork)

# Validation figure: do the Default and Targeted operator setups sample from the
# same posterior? Overlays the post-burn-in marginal densities (all reps pooled)
# of posterior, likelihood and tree length for the strict-clock runs, and
# additionally ucldStdev for the LogNormal relaxed-clock runs.
# sars is left out.

rm(list=ls())

burnin = 0.2

# Set the directory to the directory of the file when sourced; fall back to the
# Applications directory otherwise so it also runs via Rscript.
this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (is.null(this.dir)) this.dir <- getwd()
setwd(this.dir)

colors = c("Targeted"="#e41a1c", "Default"="#377eb8")

ESS_Target = 200

# read a log, dropping any rows that contain NA
read_log <- function(logFile) {
  log <- read.table(logFile, header = TRUE, sep = "\t", fill = TRUE)
  if (any(is.na(log))) {
    ind <- which(apply(log, 1, function(x) any(is.na(x))))
    log <- log[-ind, ]
  }
  log
}

logFiles <- list.files(path = "out_long", pattern = "\\.log$", full.names = TRUE)
logFiles <- logFiles[grepl("_(Default|Targeted)_", logFiles)]
logFiles <- logFiles[!grepl("sars", logFiles, ignore.case = TRUE)]
# WNV is excluded: its Targeted replicates stopped at 92-98% of the 1e8 chain rather than
# running to completion, so the Default/Targeted comparison is not like-for-like.
logFiles <- logFiles[!grepl("wnv", logFiles, ignore.case = TRUE)]
# h3n2_recent is excluded as well. Matched on the full "h3n2_recent" so h3n2_HA is kept.
logFiles <- logFiles[!grepl("h3n2_recent", logFiles, ignore.case = TRUE)]

key_labels <- c(h3n2_HA = "H3N2 long term",
                infB_PB1 = "Influenza B long term", mpxv_all = "MPXV USA")

header_labels <- c(posterior = "posterior", likelihood = "likelihood",
                   Tree.treeLength = "tree length", ucldStdev = "ucldStdev")

# post-burn-in logs, all reps of a dataset/method/clock concatenated
logs <- list()
for (logFile in logFiles) {
  # <a>_<b>_<method>[_LogNormal]_<samples>_<rep>.log
  name <- str_split(str_replace(basename(logFile), "\\.log$", ""), "_")[[1]]
  clock <- if ("LogNormal" %in% name) "LogNormal" else "Strict"
  id <- paste(paste(name[1], name[2], sep = "_"), name[3], clock, sep = "|")

  log <- read_log(logFile)
  log <- log[-seq_len(ceiling(nrow(log) * burnin)), names(log) != "Sample"]
  logs[[id]] <- rbind(logs[[id]], log)
}

# ESS via coda::effectiveSize, matching every other script in this directory.
ess_of <- function(x, max_lag = NULL) {
  as.numeric(coda::effectiveSize(coda::as.mcmc(as.numeric(x))))
}

# combined ESS (all reps concatenated, as in the convergence figures) of every
# non-constant log column, per dataset/method/clock
ess <- data.frame()
for (id in names(logs)) {
  parts <- str_split(id, "\\|")[[1]]
  log <- logs[[id]]
  cols <- names(log)[sapply(log, function(x) sd(x) > 0)]
  ess <- rbind(ess, data.frame(key = parts[1], method = parts[2], clock = parts[3],
                               column = cols,
                               ess = sapply(cols, function(h) ess_of(log[, h])),
                               stringsAsFactors = FALSE))
}

# keep a dataset/clock combination (strict and LogNormal are judged
# independently) only if both methods are present and both have combined ESS
# above ESS_Target on every column
keep <- c()
for (k in unique(ess$key)) {
  for (cl in unique(ess$clock[ess$key == k])) {
    sub <- ess[ess$key == k & ess$clock == cl, ]
    if (!all(c("Default", "Targeted") %in% sub$method)) {
      message("skipping ", k, " (", cl, "): only ", unique(sub$method))
    } else if (any(sub$ess < ESS_Target)) {
      low <- sub[sub$ess < ESS_Target, ]
      message("skipping ", k, " (", cl, "): ESS < ", ESS_Target, " for ",
              paste0(low$method, ":", low$column, "=", round(low$ess), collapse = ", "))
    } else {
      keep <- c(keep, paste(k, cl, sep = "|"))
    }
  }
}

dat <- data.frame()
for (id in names(logs)) {
  parts <- str_split(id, "\\|")[[1]]
  if (!(paste(parts[1], parts[3], sep = "|") %in% keep)) next
  headers <- c("posterior", "likelihood", "Tree.treeLength")
  if (parts[3] == "LogNormal") headers <- c(headers, "ucldStdev")
  for (h in headers) {
    dat <- rbind(dat, data.frame(key = parts[1], method = parts[2], clock = parts[3],
                                 header = h, value = logs[[id]][, h],
                                 stringsAsFactors = FALSE))
  }
}

dat$dataset <- factor(key_labels[dat$key], levels = key_labels)
dat$method <- factor(dat$method, levels = c("Default", "Targeted"))

clock_titles <- c(Strict = "Strict clock", LogNormal = "Relaxed clock (LogNormal)")
all_headers <- names(header_labels)

# one density panel per dataset/clock/parameter, with the combined ESS of each
# method as an integer (Default top left, Targeted top right)
cell_plot <- function(sub, header, dataset, first_row, first_col) {
  ess <- sapply(levels(sub$method), function(m) round(ess_of(sub$value[sub$method == m])))
  # for display only: restrict the x-axis to the central 98% (pooled over
  # methods), since rare prior spikes otherwise stretch it until the densities
  # are unreadable
  lim <- quantile(sub$value, c(0.01, 0.99))
  sub <- sub[sub$value >= lim[1] & sub$value <= lim[2], ]
  ggplot(sub, aes(x = value, color = method, fill = method)) +
    geom_density(alpha = 0.2, linewidth = 0.4) +
    annotate("text", x = -Inf, y = Inf, label = ess[["Default"]], hjust = -0.1,
             vjust = 1.3, size = 2, color = colors[["Default"]]) +
    annotate("text", x = Inf, y = Inf, label = ess[["Targeted"]], hjust = 1.1,
             vjust = 1.3, size = 2, color = colors[["Targeted"]]) +
    scale_color_manual(values = colors, drop = FALSE) +
    scale_fill_manual(values = colors, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = if (first_row) header_labels[[header]] else NULL,
         y = if (first_col) dataset else NULL, x = NULL) +
    theme_minimal() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.title.y = element_text(size = 8, face = "bold"),
          axis.text.x = element_text(size = 6),
          plot.title = element_text(size = 8, hjust = 0.5),
          panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          legend.title = element_blank())
}

# grid: a title row per clock, then one row per dataset that passed the ESS
# filter for that clock; columns are the parameters (strict rows have no
# ucldStdev and leave that column empty)
plots <- list()
areas <- list()
heights <- c()
row <- 0
for (cl in c("Strict", "LogNormal")) {
  datasets <- levels(droplevels(dat$dataset[dat$clock == cl]))
  if (length(datasets) == 0) next
  row <- row + 1
  plots[[length(plots) + 1]] <- ggplot() + theme_void() +
    annotate("text", x = 0, y = 0, label = clock_titles[[cl]], hjust = 0,
             fontface = "bold", size = 3.5) + xlim(0, 1)
  areas[[length(areas) + 1]] <- area(row, 1, row, length(all_headers))
  heights <- c(heights, 0.15)
  for (d in datasets) {
    row <- row + 1
    headers <- unique(dat$header[dat$clock == cl & dat$dataset == d])
    for (h in headers) {
      sub <- dat[dat$clock == cl & dat$dataset == d & dat$header == h, ]
      plots[[length(plots) + 1]] <- cell_plot(sub, h, d, first_row = d == datasets[1],
                                              first_col = h == all_headers[1])
      col <- which(all_headers == h)
      areas[[length(areas) + 1]] <- area(row, col, row, col)
    }
    heights <- c(heights, 1)
  }
}
design <- do.call(c, areas)

p <- wrap_plots(plots, design = design, heights = heights, guides = "collect") &
  theme(legend.position = "top")
ggsave("../Figures/validation_default_targeted.pdf", p, width = 9,
       height = 0.5 + 1.6 * sum(heights == 1) + 0.3 * sum(heights < 1))
