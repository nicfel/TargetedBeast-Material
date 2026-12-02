library(stringr)
library(ggplot2)

# Operator table figure: final acceptance rate and step size of Targeted's
# ScaleAll operator (tree intervals scaled up, popSize up, clock down) and
# Default's up/down operator (tree vs clock), strict-clock runs in out_long/
# (3 reps x 100M states), sars left out. The operator tables in the .out files
# are cumulative over the resume segments, so the last table covers the whole run.
#
# The two operators use different tuning parameters, so the table also shows the
# step size as the SD of the log scale factor of one proposal:
#   ScaleAll, uniform scale factor on [s, 1/s]:   |log s| / sqrt(3)
#   BactrianUpDownOperator (unit-variance Bactrian kernel): the scale factor

rm(list=ls())

# Set the directory to the directory of the file when sourced; fall back to the
# Applications directory otherwise so it also runs via Rscript.
this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (is.null(this.dir)) this.dir <- getwd()
setwd(this.dir)

colors = c("Targeted"="#e41a1c", "Default"="#377eb8")

key_labels <- c(h3n2_HA = "H3N2 long term", h3n2_recent = "H3N2 short term",
                infB_PB1 = "Influenza B long term", mpxv_all = "MPXV USA",
                wnv_all = "WNV USA")

# operator id in the .out tables and how its tuning parameter maps to a step size
operators <- data.frame(method = c("Default", "Targeted"),
                        pattern = c("(strictClockUpDownOperatorX.c:infB_HA)",
                                    "IntervalScaleOperator(ScaleAll)"),
                        kernel = c("bactrian", "uniform"),
                        stringsAsFactors = FALSE)

# last operator-table row of an operator in one .out file
read_operator <- function(file, pattern) {
  lines <- readLines(file, warn = FALSE)
  rows <- lines[str_detect(lines, fixed(pattern))]
  if (length(rows) == 0) return(NULL)
  f <- str_split(str_squish(rows[length(rows)]), " ")[[1]]
  data.frame(tuning = as.numeric(f[2]), accept = as.numeric(f[3]), reject = as.numeric(f[4]))
}

ops <- data.frame()
for (key in names(key_labels)) {
  for (i in seq_len(nrow(operators))) {
    op <- operators[i, ]
    # <a>_<b>_<method>_<samples>_<rep>.out (strict clock only)
    files <- list.files("out_long", pattern = paste0("^", key, "_", op$method, "_[0-9]+_rep[0-9]\\.out$"),
                        full.names = TRUE)
    if (length(files) == 0) message("no ", op$method, " runs for ", key)
    for (f in files) {
      r <- read_operator(f, op$pattern)
      if (is.null(r)) {
        message("no ", op$pattern, " in ", f)
        next
      }
      ops <- rbind(ops, data.frame(key = key, method = op$method, kernel = op$kernel, r))
    }
  }
}
ops$step <- ifelse(ops$kernel == "uniform", abs(log(ops$tuning)) / sqrt(3), ops$tuning)

# per dataset and method: acceptance pooled over the reps, tuning and step size
# as the mean over the reps
tab <- do.call(rbind, lapply(split(ops, list(ops$key, ops$method), drop = TRUE), function(d) {
  data.frame(key = d$key[1], method = d$method[1],
             acceptance = sum(d$accept) / sum(d$accept + d$reject),
             tuning = mean(d$tuning), step = mean(d$step))
}))

# table layout (x positions): dataset names, then Default/Targeted sub-columns
# under each spanning header, then the improvement column
x_pos <- c(acceptance.Default = 1.45, acceptance.Targeted = 2.25,
           step.Default = 3.35, step.Targeted = 4.15, ratio = 5.35)
spans <- data.frame(label = c("acceptance probability", "step size\n(SD of log scale factor)",
                              "improvement\n(Targeted / Default,\nacceptance x step size)"),
                    x = c(mean(x_pos[1:2]), mean(x_pos[3:4]), x_pos[["ratio"]]),
                    from = c(x_pos[[1]] - 0.35, x_pos[[3]] - 0.35, NA),
                    to = c(x_pos[[2]] + 0.35, x_pos[[4]] + 0.35, NA))

cells <- do.call(rbind, lapply(c("acceptance", "step"), function(cl) {
  data.frame(key = tab$key, method = tab$method,
             x = x_pos[paste(cl, tab$method, sep = ".")],
             label = formatC(tab[[cl]], format = "g", digits = 2, flag = "#"))
}))

# improvement: (acceptance x step size) of Targeted relative to Default
ratio <- do.call(rbind, lapply(split(tab, tab$key), function(d) {
  move <- setNames(d$acceptance * d$step, d$method)
  data.frame(key = d$key[1], value = move[["Targeted"]] / move[["Default"]])
}))
ratio$label <- paste0(formatC(round(ratio$value), format = "d", big.mark = ","), "x")

datasets <- key_labels[key_labels %in% key_labels[unique(tab$key)]]
n_rows <- length(datasets)
row_y <- setNames(rev(seq_len(n_rows)), names(datasets))   # first dataset on top
cells$y <- row_y[cells$key]
ratio$y <- row_y[ratio$key]

y_sub <- n_rows + 0.85      # sub-column headers (Default / Targeted)
y_span <- n_rows + 1.75     # spanning headers
rules <- data.frame(y = c(n_rows + 2.45, n_rows + 0.5, 0.5), width = c(0.6, 0.4, 0.6))
x_min <- -0.15
x_max <- x_pos[["ratio"]] + 0.65

shaded <- data.frame(y = row_y[seq(1, n_rows, by = 2)])   # every other row, starting with the first

p <- ggplot() +
  # light grey shading behind alternate body rows
  geom_rect(data = shaded, aes(xmin = x_min, xmax = x_max, ymin = y - 0.5, ymax = y + 0.5),
            fill = "grey92") +
  # booktabs-style rules
  geom_segment(data = rules, aes(x = x_min, xend = x_max, y = y, yend = y, linewidth = width)) +
  geom_segment(data = spans[!is.na(spans$from), ], aes(x = from, xend = to, y = y_span - 0.45,
                                                       yend = y_span - 0.45), linewidth = 0.3) +
  scale_linewidth_identity() +
  # headers
  geom_text(data = spans, aes(x = x, y = y_span, label = label), size = 8 / .pt, lineheight = 0.9) +
  annotate("text", x = x_pos[c(1, 3)], y = y_sub, label = "Default", size = 7 / .pt,
           color = colors[["Default"]], fontface = "bold") +
  annotate("text", x = x_pos[c(2, 4)], y = y_sub, label = "Targeted", size = 7 / .pt,
           color = colors[["Targeted"]], fontface = "bold") +
  # body
  annotate("text", x = x_min, y = row_y, label = datasets, hjust = 0, size = 8 / .pt,
           fontface = "bold") +
  geom_text(data = cells, aes(x = x, y = y, label = label, color = method), size = 8 / .pt,
            show.legend = FALSE) +
  geom_text(data = ratio, aes(x = x_pos[["ratio"]], y = y, label = label), size = 8 / .pt,
            fontface = "bold") +
  scale_color_manual(values = colors) +
  scale_x_continuous(limits = c(x_min - 0.05, x_max + 0.05), expand = expansion(0)) +
  scale_y_continuous(limits = c(0.3, n_rows + 2.6), expand = expansion(0)) +
  theme_void() +
  theme(plot.margin = margin(6, 6, 6, 6))

ggsave("../Figures/operator_scaleall_updown.pdf", p, width = 7, height = 0.35 * (n_rows + 2.6) + 0.4)
