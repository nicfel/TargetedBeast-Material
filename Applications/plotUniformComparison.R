# Targeted vs Targeted with uniform edge selection.
#
# Both arms use the targeted regraft weights; they differ only in how the edge whose subtree is
# moved is drawn. Targeted picks it in proportion to its parsimony weight, Targeted_Uniform draws
# it uniformly (uniform="true" on RangeSlide / WeightedWideOperator / TargetedWilsonBalding).
# The comparison therefore isolates the targeting of the source edge from the targeting of the
# destination, which is the part of the method a reader is most likely to question.
#
# First pass reports raw ESS after a fixed 20% burn-in, with no time component, so the numbers can
# be checked directly against Tracer. ESS is reported for the COMBINED trace -- the post-burn-in
# samples of all replicates concatenated, which is what Tracer shows when several logs are loaded
# together -- with the per-replicate values kept alongside in the CSV. Wall-clock is still read and kept in the CSV, so dividing by
# it later is a one-line change. The second metric is the number of states needed to reach
# stationarity.
#
# NOTE on the estimator: ESS here is coda::effectiveSize, an autoregressive spectral estimator.
# Tracer uses a different one (summed autocovariances up to the first negative pair), and the two
# disagree -- sometimes by a lot -- on slowly mixing traces. Numbers below will not match Tracer.

library(coda)
library(ggplot2)
library(stringr)

source("burnin_utils.R")

run_dir  <- "out_long"
methods  <- c("Targeted", "Targeted_Uniform")
ref_arm  <- "Targeted"            # defines the stationary distribution the burn-in is measured against
fold_ref <- "Targeted_Uniform"    # denominator of the fold labels: targeted relative to uniform
headers  <- c("posterior", "likelihood", "prior")
burnin   <- 0.2              # for ESS, matching the other convergence figures

# same order and display names as the other dataset-level figures (see clade_ess_compare.R)
dataset_order = c("h3n2_HA", "h3n2_recent", "infB_PB1", "mpxv_all", "wnv_all")
x_axis_labels = c("H3N2\nlong term", "H3N2\nshort term", "Influenza B\nlong term",
                  "MPXV\n USA", "WNV\nUSA")
# uniform is plotted first, so it is the left-hand point of each pair
method_order  = c("Targeted_Uniform", "Targeted")
method_labels = c("Targeted_Uniform" = "uniform", "Targeted" = "weighted")
colors = c("Targeted_Uniform" = "#4DAF4A", "Targeted" = "#E41A1C")

ess_of <- function(x) as.numeric(effectiveSize(as.mcmc(as.numeric(x))))

# wall-clock seconds from the BEAST screen log, summed over resumed segments
runtime_seconds <- function(logFile) {
  outFile <- gsub("\\.log$", ".out", logFile)
  if (!file.exists(outFile)) return(NA_real_)
  lines <- readLines(outFile, warn = FALSE)
  lines <- lines[grepl("seconds", lines)]
  if (!length(lines)) return(NA_real_)
  tmp <- str_split(lines, "\\s+")
  sum(vapply(tmp, function(x) if (length(x) > 4) as.numeric(x[4]) else 0, numeric(1)), na.rm = TRUE)
}

res <- do.call(rbind, lapply(dataset_order, function(ds) {
  do.call(rbind, lapply(methods, function(m) {
    pat <- paste0("^", ds, "_", m, "_[0-9]+_rep[0-9]+\\.log$")
    files <- list.files(run_dir, pattern = pat, full.names = TRUE)
    # Targeted's pattern also matches Targeted_Uniform and Targeted_LogNormal files
    if (m == ref_arm) files <- files[!grepl("_Targeted_(Uniform|LogNormal)_", files)]
    if (!length(files)) return(NULL)

    # read every replicate once, keeping the post-burn-in samples so they can be pooled
    reps <- lapply(files, function(f) {
      lg <- read.table(f, header = TRUE, sep = "\t", fill = TRUE)
      lg <- lg[apply(lg, 1, function(r) all(is.finite(r))), ]
      if (!nrow(lg)) return(NULL)
      list(file = f, log = lg, secs = runtime_seconds(f),
           post = lg[round(nrow(lg) * burnin):nrow(lg), ])
    })
    reps <- reps[!vapply(reps, is.null, logical(1))]
    if (!length(reps)) return(NULL)

    do.call(rbind, lapply(headers, function(h) {
      if (!(h %in% names(reps[[1]]$log))) return(NULL)
      # combined trace: the replicates' post-burn-in samples concatenated, as Tracer pools them
      pooled <- unlist(lapply(reps, function(r) r$post[[h]]), use.names = FALSE)
      per_rep <- do.call(rbind, lapply(reps, function(r) {
        ref <- reference_interval(r$file, h, m, ref_method = ref_arm)
        data.frame(rep = str_match(r$file, "_rep([0-9]+)\\.log$")[, 2],
                   ess_rep = ess_of(r$post[[h]]), hours = r$secs / 3600,
                   burnin_states = combined_arrival_state(r$log, h, ref))
      }))
      # combined time and sample span are the sums over replicates, as in plotConvergence_long.R
      data.frame(dataset = ds, method = m, header = h,
                 ess = ess_of(pooled), n_pooled = length(pooled),
                 hours_total = sum(vapply(reps, function(r) r$secs, numeric(1)), na.rm = TRUE) / 3600,
                 states_total = sum(vapply(reps, function(r) max(r$log$Sample) - min(r$log$Sample),
                                           numeric(1)), na.rm = TRUE),
                 per_rep, row.names = NULL)
    }))
  }))
}))

if (is.null(res)) stop("no logs found in ", run_dir)
res$ess_per_hour <- res$ess / res$hours
res$label  <- factor(x_axis_labels[match(res$dataset, dataset_order)], levels = x_axis_labels)
res$method <- factor(res$method, levels = method_order)
res$header <- factor(res$header, levels = headers)   # posterior, likelihood, prior -- not alphabetical
# per replicate, divide by that run's wall-clock; for the combined trace, by the summed wall-clock
res$ess_rep_per_hour <- res$ess_rep / res$hours
res$ess_per_hour     <- res$ess / res$hours_total
write.csv(res, "../Figures/uniform_comparison.csv", row.names = FALSE)

# Styled like plotConvergence_long.R: continuous x with one offset per operator setup, alternating
# grey bands behind every other dataset, individual runs as small points and the combined trace as
# a large one, a segment joining the two setups and the fold change labelled on it.
totOffset = 0.15
offsets = c("Targeted_Uniform" = -totOffset, "Targeted" = totOffset)

res$x <- match(res$dataset, dataset_order) + offsets[as.character(res$method)]

# individual runs and, where it exists, the combined trace
pts <- function(value_rep, value_comb) {
  ind <- data.frame(x = res$x, y = res[[value_rep]], method = res$method, header = res$header,
                    name = "individual runs")
  if (is.null(value_comb)) return(ind[is.finite(ind$y), ])
  cmb <- unique(res[, c("x", value_comb, "method", "header")])
  names(cmb) <- c("x", "y", "method", "header")
  cmb$name <- "combined runs"
  rbind(ind, cmb)[is.finite(rbind(ind, cmb)$y), ]
}

# segment between the two setups, and the fold change placed at its midpoint on the log axis
links <- function(d) {
  do.call(rbind, lapply(split(d, list(d$dataset, d$header), drop = TRUE), function(x) {
    a <- x$y[x$method == fold_ref]; b <- x$y[x$method != fold_ref]
    if (!length(a) || !length(b)) return(NULL)
    a <- median(a, na.rm = TRUE); b <- median(b, na.rm = TRUE)
    if (!is.finite(a) || !is.finite(b) || a <= 0 || b <= 0) return(NULL)
    data.frame(header = x$header[1],
               xfrom = median(x$x[x$method == fold_ref]), yfrom = a,
               xto   = median(x$x[x$method != fold_ref]), yto   = b,
               # sqrt(a*b) is the midpoint of the segment on a log axis, so the label
               # would sit exactly on the line joining the two points; lift it clear
               x = median(x$x), y = sqrt(a * b) * 1.18, fold = b / a)
  }))
}

plot_pair <- function(value_rep, value_comb, ylab, file) {
  d <- pts(value_rep, value_comb)
  d$dataset <- dataset_order[round(d$x)]
  lin <- links(if (is.null(value_comb)) d else d[d$name == "combined runs", ])
  bands <- seq(1, length(dataset_order), by = 2)

  p = ggplot() +
    annotate("rect", xmin = bands - 0.5, xmax = bands + 0.5, ymin = 0, ymax = Inf,
             fill = "grey70", alpha = .3) +
    geom_segment(data = lin, aes(x = xfrom, y = yfrom, xend = xto, yend = yto),
                 color = "black", linewidth = 0.05) +
    geom_point(data = d[d$name == "combined runs", ],
               aes(x = x, y = y, fill = method, size = name), color = "black", shape = 21) +
    geom_point(data = d[d$name == "individual runs", ],
               aes(x = x, y = y, fill = method, size = name), color = "black", shape = 21) +
    labs(x = "", y = ylab) +
    facet_grid(header ~ .) +
    scale_y_log10(expand = expansion(mult = c(0.05, 0.10))) +   # headroom for the fold labels
    theme_minimal() +
    scale_fill_manual(name = "edge selection", breaks = method_order,
                      labels = method_labels, values = colors) +
    scale_x_continuous(breaks = seq(1, length(dataset_order)), labels = x_axis_labels) +
    scale_size_manual(name = "", values = c("combined runs" = 3, "individual runs" = 1)) +
    geom_label(data = lin, aes(x = x, y = y, label = paste0(signif(fold, 2), "x")),
               size = 3, fontface = "bold", color = "black", fill = NA, label.size = NA,
               label.padding = unit(0., "lines"), vjust = 0)
  plot(p)
  ggsave(file, p, width = 7, height = 6)
}

plot_pair("ess_rep_per_hour", "ess_per_hour", "ESS per hour", "../Figures/uniform_ess_per_hour.pdf")
# Burn-in follows the style of burnin_longerruns.pdf: plain points, no combined value and no
# connecting segment. There is no combined burn-in to show -- pooling chains would interleave
# pre- and post-stationary samples, and burn-in is a property of an individual chain.
db <- res[is.finite(res$burnin_states), ]
bands <- seq(1, length(dataset_order), by = 2)

# Reduction in burn-in, computed as in plotConvergence_long.R: the geometric mean of the ratio
# over EVERY pair of individual runs, exp(mean(log(f/t))), rather than a ratio of medians. The
# label sits centred between the two setups, lifted clear of the points by v_off.
v_off = 2.2
burnin_improvement <- do.call(rbind, lapply(split(db, list(db$dataset, db$header), drop = TRUE),
  function(x) {
    from <- x$burnin_states[x$method == "Targeted_Uniform"]   # uniform
    to   <- x$burnin_states[x$method == "Targeted"]           # weighted
    if (!length(from) || !length(to)) return(NULL)
    avg <- as.vector(outer(log(from), log(to), "-"))          # log(f/t) for every pair
    data.frame(dataset = x$dataset[1], header = x$header[1],
               x = match(x$dataset[1], dataset_order) + mean(offsets),
               y = mean(c(from, to)) * v_off,
               improvement = exp(mean(avg)))
  }))

p = ggplot(db, aes(x = x, y = burnin_states, fill = method)) +
  annotate("rect", xmin = bands - 0.5, xmax = bands + 0.5, ymin = 0, ymax = Inf,
           fill = "grey70", alpha = .3) +
  geom_point(color = "black", shape = 21) +
  labs(x = "", y = "Number of samples for burnin phase") +
  facet_grid(header ~ .) +
  scale_y_log10() +
  theme_minimal() +
  scale_fill_manual(values = colors, name = "edge selection",
                    breaks = method_order, labels = method_labels) +
  scale_x_continuous(breaks = seq(1, length(dataset_order)), labels = x_axis_labels) +
  geom_label(data = burnin_improvement, aes(x = x, y = y, label = signif(improvement, 2)),
             size = 3, fontface = "bold", color = "black", fill = NA, label.size = NA,
             label.padding = unit(0., "lines"), vjust = 0, inherit.aes = FALSE) +
  coord_cartesian(ylim = c(min(db$burnin_states) * 0.6,
                           max(burnin_improvement$y) * 2.5)) +
  theme(panel.grid.minor.x = element_blank()) +
  theme(panel.grid.major.x = element_blank())

plot(p)
ggsave("../Figures/uniform_burnin.pdf", p, width = 8, height = 4)

for (h in headers) for (ds in dataset_order) {
  d <- res[res$header == h & res$dataset == ds, ]
  if (!nrow(d)) next
  for (m in methods) {
    x <- d[d$method == m, ]
    if (!nrow(x)) next
    cat(sprintf("%-11s %-13s %-17s combinedESS/h=%6.1f  perRep=%s  burn-in=%s\n", ds, h, m,
                x$ess_per_hour[1], paste(round(x$ess_rep_per_hour), collapse = "/"),
                format(median(x$burnin_states, na.rm = TRUE), big.mark = ",")))
  }
}
