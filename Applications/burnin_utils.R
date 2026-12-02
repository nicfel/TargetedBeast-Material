# Shared burn-in definition for the plotConvergence_* scripts.
#
# The question these figures answer is "how many states does a chain need before it is
# sampling the target distribution", with Targeted as the trusted reference: it converges
# in every scenario, so its stationary distribution defines where a chain has to get to.
#
# Arrival rule: the first point at which a ROLLING WINDOW MEAN of the trace falls inside a
# band derived from the reference. Two details matter:
#
#  * the window mean is attributed to the END of its window, not its start. Attributing it
#    to the start reports arrival up to a whole window early -- on these logs a 100-sample
#    window is 500,000 states, which made Targeted appear to converge by state 25,000 while
#    its posterior was still far from stationarity.
#
#  * the band is calibrated from the spread of the REFERENCE's own rolling means rather
#    than a fixed multiple of the reference SD. A window mean of an autocorrelated chain
#    wanders much more than sd/sqrt(window), by an amount that differs per dataset and
#    statistic, so a fixed tolerance (e.g. 0.2 SD) rejects chains that have plainly
#    converged. Set `tol` to use a fixed +/- tol*SD band instead.
#
# The reference is pooled over ALL Targeted replicates of the dataset, so the target is not
# itself noisy.

#' Reference band for a statistic, pooled over every replicate of `ref_method`.
#'
#' @param logFile    any log file of the dataset in question
#' @param header     column name, e.g. "posterior"
#' @param method     the method in logFile's name (substituted to find the reference files)
#' @param ref_method method defining the target distribution
#' @param frac       fraction of each reference chain discarded before pooling
#' @param window     rolling window length, in samples
#' @param prob       central probability of the band of reference window means
#' @param tol        if given, use mean +/- tol*SD instead of the calibrated band
reference_band <- function(logFile, header, method, ref_method = "Targeted",
                           frac = 0.5, window = 20, prob = 0.95, tol = NULL) {
  pat <- sub(paste0("_", method, "_"), paste0("_", ref_method, "_"), basename(logFile))
  pat <- sub("_rep[0-9]+\\.log$", "_rep[0-9]+\\\\.log$", pat)
  files <- list.files(dirname(logFile), pattern = paste0("^", pat), full.names = TRUE)
  if (!length(files)) return(NULL)
  draws <- c(); wmeans <- c()
  for (f in files) {
    lg <- read.table(f, header = TRUE, sep = "\t", fill = TRUE)
    if (!(header %in% names(lg))) next
    v <- lg[[header]]; v <- v[is.finite(v)]
    if (length(v) < 10) next
    v <- v[round(length(v) * frac):length(v)]
    draws <- c(draws, v)
    if (length(v) >= window) {
      cs <- cumsum(c(0, v))
      wmeans <- c(wmeans, (cs[(window+1):(length(v)+1)] - cs[1:(length(v)-window+1)]) / window)
    }
  }
  if (!length(draws)) return(NULL)
  mu <- mean(draws); s <- stats::sd(draws)
  if (!is.null(tol)) return(list(mu = mu, sd = s, window = window,
                                 lo = mu - tol * s, hi = mu + tol * s))
  if (!length(wmeans)) return(NULL)
  a <- (1 - prob) / 2
  list(mu = mu, sd = s, window = window,
       lo = unname(stats::quantile(wmeans, a)), hi = unname(stats::quantile(wmeans, 1 - a)))
}

#' First index at which the window ENDING there looks stationary: its mean lies inside the
#' band AND the window shows no internal trend.
#'
#' The trend test is what stops a coincidental crossing being read as arrival. A chain
#' descending towards stationarity passes THROUGH the band, so for one window position its
#' mean matches by accident while the chain is still travelling. Such a window has its
#' first half on one side and its second half on the other; at stationarity the two halves
#' agree. Requiring both half-means to be in the band as well removes the coincidence
#' without lengthening the window (which only raises the resolution floor).
#'
#' `n_consec` additionally requires the condition to hold for that many consecutive window
#' positions, so a single coincidental match cannot end the burn-in. This costs
#' n_consec * (sampling interval) of resolution, rather than multiplying the floor the way
#' a longer window does: the floor is window * interval, and lengthening the window pins
#' the fastest chains to it (at window 100 every Targeted chain reported exactly the floor,
#' so it was no longer being measured at all).
#' Returns NA when that never happens, which must stay distinguishable from "converged at
#' the last sample" -- substituting the chain length there turns a failure to converge into
#' a finite burn-in.
arrival_index <- function(values, band, window = NULL, halves = TRUE, n_consec = 5) {
  values <- as.numeric(values)
  if (is.null(band)) return(NA_integer_)
  n <- length(values)
  w <- if (is.null(window)) band$window else window
  w <- min(w, max(10, floor(n / 10)))
  if (n < w) return(NA_integer_)
  cs <- cumsum(c(0, values))
  rm <- (cs[(w+1):(n+1)] - cs[1:(n-w+1)]) / w      # rm[i] covers samples i .. i+w-1
  inside <- rm >= band$lo & rm <= band$hi

  if (halves) {
    h <- floor(w / 2)
    m1 <- (cs[(h+1):(n-w+h+1)] - cs[1:(n-w+1)]) / h                 # first half of window
    m2 <- (cs[(w+1):(n+1)] - cs[(w-h+1):(n-w+h+1)]) / h             # second half
    inside <- inside & m1 >= band$lo & m1 <= band$hi &
                       m2 >= band$lo & m2 <= band$hi
  }
  if (!any(inside)) return(NA_integer_)
  if (n_consec > 1) {
    # first position from which `n_consec` consecutive windows all qualify
    run <- stats::filter(as.numeric(inside), rep(1, n_consec), sides = 1)
    ok <- which(run == n_consec)
    if (!length(ok)) return(NA_integer_)
    return(as.integer(min(ok) - n_consec + 1L + w - 1L))
  }
  as.integer(min(which(inside)) + w - 1L)           # index of the window's LAST sample
}

#' Burn-in in STATES, so chains logged at different frequencies stay comparable.
arrival_state <- function(log, header, band, window = NULL, halves = TRUE, n_consec = 5) {
  i <- arrival_index(log[[header]], band, window, halves, n_consec)
  if (is.na(i)) return(NA_real_)
  log[["Sample"]][i]
}

# ---------------------------------------------------------------- KS variant ----
# Instead of asking whether the window MEAN is in a band, ask whether the window's whole
# DISTRIBUTION is compatible with the reference. A chain passing through the band on its
# way down matches in location for a moment but not in shape, so this is harder to satisfy
# by coincidence than any criterion based on the mean alone.
#
# ks.test() at every window position would be far too slow (tens of thousands of positions
# per chain), so the statistic is computed directly: D = max |ECDF_window - F_reference|,
# with F_reference evaluated by binary search into the sorted reference draws. The
# reference is large enough (tens of thousands of draws) that the one-sample critical
# value applies: D_crit = c(alpha) / sqrt(window), c(0.05) = 1.358.
#
# Caveat worth remembering: MCMC draws are autocorrelated, so the nominal alpha is not the
# true false-positive rate -- the test is more permissive than it looks. It is used here as
# a calibrated distance, not as a hypothesis test.

#' Empirical critical value for D, calibrated on the reference chains themselves.
#'
#' 1.358/sqrt(w) is the critical value for INDEPENDENT draws. MCMC samples inside a window
#' are strongly autocorrelated, so the real null distribution of D is far wider -- using
#' the independence value makes the test much too permissive, which is how a window
#' containing 15% pre-convergence samples passes and start-attribution then credits the
#' whole window. Taking windows from the reference's own stationary portion gives the null
#' directly, autocorrelation included.
ks_crit_empirical <- function(ref_chains, window = 100, prob = 0.95, max_windows = 2000) {
  ds <- c()
  pooled <- sort(unlist(ref_chains, use.names = FALSE))
  nref <- length(pooled); k <- seq_len(window)
  for (v in ref_chains) {
    if (length(v) < window) next
    starts <- seq(1, length(v) - window + 1)
    if (length(starts) > max_windows)
      starts <- round(seq(1, length(v) - window + 1, length.out = max_windows))
    for (i in starts) {
      x <- sort(v[i:(i + window - 1)])
      Fr <- findInterval(x, pooled) / nref
      ds <- c(ds, max(max(k / window - Fr), max(Fr - (k - 1) / window)))
    }
  }
  if (!length(ds)) return(NA_real_)
  unname(stats::quantile(ds, prob))
}

#' Stationary portion of each reference replicate, as a list (for calibration).
reference_chains <- function(logFile, header, method, ref_method = "Targeted", frac = 0.5) {
  pat <- sub(paste0("_", method, "_"), paste0("_", ref_method, "_"), basename(logFile))
  pat <- sub("_rep[0-9]+\\.log$", "_rep[0-9]+\\\\.log$", pat)
  files <- list.files(dirname(logFile), pattern = paste0("^", pat), full.names = TRUE)
  out <- list()
  for (f in files) {
    lg <- read.table(f, header = TRUE, sep = "\t", fill = TRUE)
    if (!(header %in% names(lg))) next
    v <- lg[[header]]; v <- v[is.finite(v)]
    if (length(v) < 10) next
    out[[length(out) + 1]] <- v[round(length(v) * frac):length(v)]
  }
  out
}

#' Pooled reference draws (sorted) from every replicate of `ref_method`.
reference_sample <- function(logFile, header, method, ref_method = "Targeted", frac = 0.5,
                             max_n = 20000) {
  pat <- sub(paste0("_", method, "_"), paste0("_", ref_method, "_"), basename(logFile))
  pat <- sub("_rep[0-9]+\\.log$", "_rep[0-9]+\\\\.log$", pat)
  files <- list.files(dirname(logFile), pattern = paste0("^", pat), full.names = TRUE)
  if (!length(files)) return(NULL)
  draws <- c()
  for (f in files) {
    lg <- read.table(f, header = TRUE, sep = "\t", fill = TRUE)
    if (!(header %in% names(lg))) next
    v <- lg[[header]]; v <- v[is.finite(v)]
    if (length(v) < 10) next
    draws <- c(draws, v[round(length(v) * frac):length(v)])
  }
  if (!length(draws)) return(NULL)
  if (length(draws) > max_n) draws <- draws[round(seq(1, length(draws), length.out = max_n))]
  sort(draws)
}

#' First index from which the window STARTING there is distributionally compatible with
#' the reference, for `n_consec` consecutive positions. NA if it never happens.
#'
#' Attribution is to the window's FIRST sample, unlike the rolling-mean rule. A window mean
#' can sit in the band while the chain is mid-traverse, so there the start is far too
#' early; a window whose whole distribution is indistinguishable from the reference is
#' evidence the chain was already stationary across that window, so burn-in ended at its
#' start. This also removes the resolution floor: with window-end attribution no chain can
#' be reported as arriving before `window * sampling interval`, which pinned every Targeted
#' chain to exactly 500,000 states.
arrival_index_ks <- function(values, ref_sorted, window = 100, alpha = 0.05, n_consec = 1,
                             crit = NULL) {
  if (is.null(ref_sorted)) return(NA_integer_)
  values <- as.numeric(values); n <- length(values)
  w <- min(window, max(10, floor(n / 10)))
  if (n < w) return(NA_integer_)
  nref <- length(ref_sorted)
  dcrit <- if (!is.null(crit)) crit else {
    d <- 1.358 / sqrt(w)
    if (!isTRUE(all.equal(alpha, 0.05))) d <- sqrt(-0.5 * log(alpha / 2)) / sqrt(w)
    d
  }
  k <- seq_len(w)
  ok <- logical(n - w + 1)
  for (i in seq_len(n - w + 1)) {
    x <- sort(values[i:(i + w - 1)])
    Fr <- findInterval(x, ref_sorted) / nref     # reference CDF at the window's points
    ok[i] <- max(max(k / w - Fr), max(Fr - (k - 1) / w)) < dcrit
  }
  if (!any(ok)) return(NA_integer_)
  if (n_consec > 1) {
    run <- stats::filter(as.numeric(ok), rep(1, n_consec), sides = 1)
    hit <- which(run == n_consec)
    if (!length(hit)) return(NA_integer_)
    return(as.integer(min(hit) - n_consec + 1L))
  }
  as.integer(min(which(ok)))
}

#' Burn-in in STATES using the KS criterion.
arrival_state_ks <- function(log, header, ref_sorted, window = 100, alpha = 0.05,
                             n_consec = 1, crit = NULL) {
  i <- arrival_index_ks(log[[header]], ref_sorted, window, alpha, n_consec, crit)
  if (is.na(i)) return(NA_real_)
  log[["Sample"]][i]
}

# -------------------------------------------------------------- trend variant ----
# What the eye does when it reads a trace is not "is it inside the band" but "is it still
# going somewhere". Burn-in is a directional drift; stationary wandering, however wavy, has
# no net direction. So the criterion is: the smallest b such that values[b:n] shows no
# monotone trend against index.
#
# Spearman's rho is used rather than a regression slope because it is scale-free and
# insensitive to the shape of the approach. Waves contribute ~0 to rho over whole periods,
# which is why this works on a statistic (like the prior here) whose autocorrelation time
# is comparable to the burn-in being measured -- a level-based rule cannot resolve that,
# but a trend-based one can.
#
# The null |rho| is calibrated on the reference chains' own stationary suffixes: at
# stationarity rho is not exactly 0, and its spread depends on autocorrelation, so a
# nominal p-value would be wrong for the same reason it was wrong for KS.

#' Null distribution of |Spearman rho| over a FORWARD WINDOW of stationary chains.
#'
#' The trend must be measured locally. Over the whole remainder the drift is swamped: a
#' 0.7M-state burn-in is 0.3% of a 240M-state chain, so rho over the tail is ~0 whether or
#' not the start is still drifting, and every chain reports burn-in 0.
trend_crit_empirical <- function(ref_chains, window = 400, prob = 0.95, n_pos = 200) {
  rs <- c()
  for (v in ref_chains) {
    n <- length(v)
    if (n < window) next
    for (b in round(seq(1, n - window + 1, length.out = min(n_pos, n - window + 1))))
      rs <- c(rs, abs(suppressWarnings(
        stats::cor(v[b:(b + window - 1)], seq_len(window), method = "spearman"))))
  }
  if (!length(rs)) return(NA_real_)
  unname(stats::quantile(rs, prob, na.rm = TRUE))
}

#' Smallest index from which a forward window of `window` samples has no monotone trend,
#' for `n_consec` consecutive positions. NA if never.
trend_arrival_index <- function(values, crit, window = 400, step = NULL, n_consec = 3) {
  n <- length(values)
  if (n < window || is.na(crit)) return(NA_integer_)
  if (is.null(step)) step <- max(1, floor(window / 10))
  grid <- seq(1, n - window + 1, by = step)
  k <- seq_len(window)
  ok <- vapply(grid, function(b) {
    r <- abs(suppressWarnings(stats::cor(values[b:(b + window - 1)], k, method = "spearman")))
    !is.na(r) && r < crit
  }, logical(1))
  if (!any(ok)) return(NA_integer_)
  if (n_consec > 1) {
    run <- stats::filter(as.numeric(ok), rep(1, n_consec), sides = 1)
    hit <- which(run == n_consec)
    if (!length(hit)) return(NA_integer_)
    return(as.integer(grid[min(hit) - n_consec + 1L]))
  }
  as.integer(grid[min(which(ok))])
}

#' Burn-in in STATES from the trend criterion.
trend_arrival_state <- function(log, header, crit, window = 400, step = NULL, n_consec = 3) {
  i <- trend_arrival_index(log[[header]], crit, window, step, n_consec)
  if (is.na(i)) return(NA_real_)
  log[["Sample"]][i]
}

# ------------------------------------------------- combined criterion (in use) ----
# Burn-in ends at the first sample that satisfies BOTH:
#
#   (a) it is followed by `n_consec` consecutive samples inside the reference interval
#       (the original rule), and
#   (b) the mean of the next `fwd_n` samples is within `fwd_tol` reference SDs of the
#       reference mean.
#
# (a) is local and has no length scale, so it resolves a short burn-in; but on its own it
# can fire while the chain is passing through the interval on its way somewhere else.
# (b) is a long-horizon level check that rules that out: a chain that has merely crossed
# the interval, or has stalled off-target, fails it. Neither alone was sufficient -- (a)
# fired early on chains still drifting, (b) alone cannot see a burn-in shorter than its own
# horizon.

#' @param ref      reference_interval() output (lo/hi/mu/sd)
#' @param n_consec consecutive in-interval samples required
#' @param fwd_n    samples averaged forward for the level check
#' @param fwd_tol  tolerance of that mean, in reference SDs
combined_arrival_index <- function(values, ref, n_consec = 10, fwd_n = 1000, fwd_tol = 1) {
  if (is.null(ref)) return(NA_integer_)
  v <- as.numeric(values); n <- length(v)
  if (n < n_consec + 1) return(NA_integer_)

  # the sample itself PLUS n_consec more, matching first_stationary_index(): that rule
  # tests ind[i] followed by n_consec consecutive neighbours, i.e. a run of n_consec + 1
  L <- n_consec + 1L
  inside <- v > ref$lo & v < ref$hi
  run <- stats::filter(as.numeric(inside), rep(1, L), sides = 1)   # run ENDING at i
  okA <- rep(FALSE, n)
  endok <- which(!is.na(run) & run == L)
  okA[pmax(1L, endok - L + 1L)] <- TRUE                            # mark the run's START

  w <- min(fwd_n, n)
  cs <- cumsum(c(0, v))
  fwd <- rep(NA_real_, n)
  fwd[1:(n - w + 1)] <- (cs[(w + 1):(n + 1)] - cs[1:(n - w + 1)]) / w
  okB <- !is.na(fwd) & abs(fwd - ref$mu) <= fwd_tol * ref$sd

  ok <- okA & okB
  if (!any(ok)) return(NA_integer_)
  as.integer(min(which(ok)))
}

combined_arrival_state <- function(log, header, ref, n_consec = 10, fwd_n = 1000, fwd_tol = 1) {
  i <- combined_arrival_index(log[[header]], ref, n_consec, fwd_n, fwd_tol)
  if (is.na(i)) return(NA_real_)
  log[["Sample"]][i]
}

#' Reference interval (central `prob` of the pooled reference DRAWS) plus its mean and SD.
reference_interval <- function(logFile, header, method, ref_method = "Targeted",
                               frac = 0.5, prob = 0.95) {
  draws <- reference_sample(logFile, header, method, ref_method, frac, max_n = Inf)
  if (is.null(draws)) return(NULL)
  a <- (1 - prob) / 2
  list(mu = mean(draws), sd = stats::sd(draws),
       lo = unname(stats::quantile(draws, a)), hi = unname(stats::quantile(draws, 1 - a)))
}

#' Original rule on its own: first index followed by `n_consec` consecutive samples inside
#' the reference interval. NA when it never happens (NOT the chain length -- substituting
#' that turns a failure to converge into a finite burn-in).
first_stationary_index <- function(values, ref, n_consec = 10) {
  if (is.null(ref)) return(NA_integer_)
  ind <- which(values > ref$lo & values < ref$hi)
  if (length(ind) <= n_consec) return(NA_integer_)
  for (i in seq_len(length(ind) - n_consec)) {
    if (all(ind[i] + seq_len(n_consec) == ind[i + seq_len(n_consec)])) return(as.integer(ind[i]))
  }
  NA_integer_
}
