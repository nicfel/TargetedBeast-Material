# Builds a min/max edge-weight sweep from the long-run Targeted XMLs for h3n2_recent and
# wnv_all, to measure how the ConsensusWeights settings change sampling efficiency.
#
# The two inputs are not symmetric, which is why this is a one-at-a-time sweep rather than
# a factorial:
#
#   node selection   w(v) = minWeight + min(maxWeight, m_v)
#   target selection d(i,c) = 1 / (minWeight + D(i,c)),  squared in TargetedWilsonBalding
#
# maxWeight enters only node selection, so its arm is a clean read of how much a
# mutation-rich edge may dominate the draw. minWeight enters both, and quadratically in
# the second, so its arm measures the combined effect against a fixed cap. Crossing them
# would mostly re-measure the same contrast ratio 1 + maxWeight/minWeight.
#
# 0.25 is included in the minWeight arm because that is the diff[] quantum in
# ConsensusWeights (an ambiguous site contributes 0.25), so it is the scale at which the
# offset stops being negligible against a single site difference.
#
# Chains are shortened to 4e6 steps and logEvery is raised from 5000 to 1000, so each run
# yields 4000 samples rather than 800. The ESS ceiling is the sample count, and with a
# single replicate per setting a 800-sample ceiling would make every well-mixing setting
# look identical. Set log_every <- 5000 below to keep the long-run cadence instead.
#
# Writes xmls_weights/<dataset>_Targeted_min<min>_max<max>_1000.xml

rm(list=ls())

this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (is.null(this.dir)) this.dir <- getwd()
setwd(this.dir)

in_dir <- "xmls_long/"
xml_dir <- "xmls_weights/"
datasets <- c("h3n2_recent", "wnv_all")

chain_length <- "4e+06"
log_every <- 1000

default_min <- 0.1
default_max <- 10

# one-at-a-time arms around the default; 1e6 is the effectively-uncapped case
max_arm <- c(1, 2, 5, 10, 20, 1e6)
min_arm <- c(0.01, 0.05, 0.1, 0.25, 1.0)

dir.create(xml_dir, showWarnings = FALSE)

# replace exactly one occurrence of a fixed string
replace_once <- function(x, old, new) {
  n <- lengths(regmatches(x, gregexpr(old, x, fixed = TRUE)))
  if (n != 1) stop("expected exactly one match (found ", n, ") for: ", substr(old, 1, 80))
  sub(old, new, x, fixed = TRUE)
}

# replace every occurrence of a fixed string, asserting how many there should be
replace_n <- function(x, old, new, n_expected) {
  n <- lengths(regmatches(x, gregexpr(old, x, fixed = TRUE)))
  if (n != n_expected) stop("expected ", n_expected, " matches (found ", n, ") for: ", old)
  gsub(old, new, x, fixed = TRUE)
}

# compact, filesystem-safe label for a weight value
tag <- function(v) if (v >= 1e6) "1e6" else sub("\\.?0+$", "", formatC(v, format = "f", digits = 2))

# the sweep: default once, then each arm with the other input pinned at its default
settings <- unique(rbind(
  data.frame(minWeight = default_min, maxWeight = max_arm),
  data.frame(minWeight = min_arm,     maxWeight = default_max)
))

for (ds in datasets) {
  in_file <- file.path(in_dir, paste0(ds, "_Targeted_1000_rep0.xml"))
  if (!file.exists(in_file)) stop("missing source XML: ", in_file)
  base <- paste(readLines(in_file), collapse = "\n")

  # the weights element must be the current class with explicit defaults, or the
  # substitutions below would silently miss
  w_old <- regmatches(base, regexpr(
    '<distribution id="consensusWeights" spec="targetedbeast.edgeweights.ConsensusWeights"[^>]*>', base))
  if (length(w_old) != 1) stop("expected exactly one ConsensusWeights element in ", in_file)
  if (!grepl('maxWeight="', w_old, fixed = TRUE) || !grepl('minWeight="', w_old, fixed = TRUE))
    stop("ConsensusWeights element has no explicit minWeight/maxWeight in ", in_file)

  # shorter chain, denser logging (screenlog is left alone)
  chain_old <- regmatches(base, regexpr('<run id="mcmc" spec="MCMC" chainLength="[^"]*"', base))
  if (length(chain_old) != 1) stop("expected exactly one mcmc chainLength in ", in_file)
  base <- replace_once(base, chain_old,
                       sprintf('<run id="mcmc" spec="MCMC" chainLength="%s"', chain_length))
  base <- replace_n(base, 'logEvery="5000"', sprintf('logEvery="%d"', log_every), 2)

  for (i in seq_len(nrow(settings))) {
    mn <- settings$minWeight[i]
    mx <- settings$maxWeight[i]
    w_new <- sub('minWeight="[^"]*"', sprintf('minWeight="%s"', format(mn, scientific = FALSE)),
             sub('maxWeight="[^"]*"', sprintf('maxWeight="%s"', format(mx, scientific = FALSE)), w_old))
    x <- replace_once(base, w_old, w_new)

    out_file <- file.path(xml_dir, sprintf("%s_Targeted_min%s_max%s_1000.xml", ds, tag(mn), tag(mx)))
    writeLines(x, out_file)
  }
}

cat(sprintf("wrote %d XMLs (%d settings x %d datasets) to %s\n",
            nrow(settings) * length(datasets), nrow(settings), length(datasets), xml_dir))
print(settings)
