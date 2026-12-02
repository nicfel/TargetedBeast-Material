library(stringr)
library(ggplot2)
library(gridExtra)
library("coda")

# Clear workspace
rm(list=ls())

# Clade presence/absence across the MCMC for the combined .trees files in trees_long,
# together with clade heights and tree length, and the comparison of those three between
# methods (Default / Intervals / Targeted) within each dataset.
#
# Files are found by name:  <dataset>_<Method>_<ntaxa>_combined.trees
# Only the methods actually present are used, so this can be run with Default + Intervals
# now and re-run unchanged once Targeted has been downloaded.
#
# clade frequency  -- posterior probability of each split; the sharpest bias probe, because
#                     it says WHICH splits a sampler over- or under-visits, where tree
#                     length is a single scalar summary of the whole topology.
# clade height     -- age of each clade's MRCA given the clade is present; a sampler can get
#                     the topology right and the timing wrong.
# tree length      -- the scalar directly comparable to the other convergence figures.

# Set the directory to the directory of the file
# (works when the file is sourced in RStudio; falls through under Rscript, where the
#  working directory is already Applications/)
this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir) && is.character(this.dir)) setwd(this.dir)

colors = c("Targeted"="#e41a1c", Default="#377eb8", Intervals="#984ea3")

burnin = 0
# Each file is thinned to about this many samples. Frequencies, heights and tree length are
# expectations, so thinning costs only precision -- and it is what keeps the densely
# re-sampled Default/Targeted files (13503 trees) comparable with Intervals (543) and
# keeps memory sane: an unthinned dense file would need a 13503 x 739188 presence matrix.
# ESS is the one quantity that DOES need the full chain; that lives in clade_ess_compare.R.
target_samples = 1000
min_freq = 0.01
ref_method = "Default"
# clade-height ESS is only computed for clades present in at least this fraction of
# samples: the height series only exists while the clade is in the tree, so for a rare
# clade there are too few values (and too many gaps) for an autocorrelation estimate
height_ess_min_freq = 0.5
# the combined files are resampled to near-independent draws, so most clades hit ESS = n
# and sit on the diagonal. Restrict the Targeted-vs-Default scatter to clades that are
# actually struggling -- below this ESS in at least one of the two setups.
ess_focus = 200

totOffset = 0.35
dataset_order  = c("h3n2_HA", "h3n2_recent", "infB_PB1", "mpxv_all", "wnv_all")
x_axis_labels  = c("H3N2\nlong term", "H3N2\nshort term", "Influenza B\nlong term",
                   "MPXV\n USA", "WNV\nUSA")
methods = c("Default", "Intervals", "Targeted")
offsets = c("Default" = -totOffset, "Intervals" = 0, "Targeted" = totOffset)

treeFiles <- list.files(path = "trees_long", pattern = "_combined\\.trees$", full.names = TRUE)
# remove sars, as in the other scripts
treeFiles <- treeFiles[!grepl("sars", treeFiles, ignore.case = TRUE)]

meta = data.frame()
for (treeFile in treeFiles) {
  tmp <- str_replace(basename(treeFile), "_combined\\.trees", "")
  parts <- str_match(tmp, "^(.*)_(Default|Intervals|Targeted)_([0-9]+)$")
  if (is.na(parts[1,1])) next
  meta = rbind(meta, data.frame(file = treeFile, dataset = parts[1,2],
                                method = parts[1,3], ntax = as.numeric(parts[1,4]),
                                stringsAsFactors = FALSE))
}
if (nrow(meta) == 0) stop("no files matched <dataset>_<Method>_<n>_combined.trees in trees_long")

for (ds in unique(meta$dataset))
  print(paste0(ds, ": ", paste(meta$method[meta$dataset == ds], collapse = ", ")))


# Clades are identified by a pair of 64-bit fingerprints: every tip gets two random values
# and a clade's key is the pair of sums over its tips. Building a pasted string of up to
# 1000 tip indices per clade (there are ntip-1 clades in every one of ~500 trees) is what
# makes the naive approach blow up on these trees. Tips are mapped onto one reference
# labelling first, so keys are comparable across files even if tip order differs.
scanTrees <- function(path, ref_labels, fp, burnin, target_samples, height_min_freq = 0.5) {
  ntree <- length(grep("^tree ", readLines(path, warn = FALSE), value = FALSE))
  thin <- max(1, floor(ntree / target_samples))
  trees <- ape::read.nexus(path)
  if (inherits(trees, "phylo")) trees <- structure(list(trees), class = "multiPhylo")
  n <- length(trees)
  trees <- trees[seq(floor(n * burnin) + 1, n, by = thin)]
  print(paste0("    ", n, " trees, thin ", thin, " -> ", length(trees), " samples"))
  ns <- length(trees)
  ntip <- length(ref_labels)

  keys_per_tree <- vector("list", ns)
  hts_per_tree  <- vector("list", ns)
  tree_len      <- numeric(ns)
  members <- new.env(hash = TRUE, parent = emptyenv())

  for (i in seq_len(ns)) {
    tr <- trees[[i]]
    tree_len[i] <- sum(tr$edge.length)

    pp  <- ape::prop.part(tr)
    idx <- match(attr(pp, "labels"), ref_labels)
    if (anyNA(idx)) stop("tip labels in ", basename(path), " do not match the reference set")

    # node height = time before the most recent tip, as BEAST reports it
    depth <- ape::node.depth.edgelength(tr)
    hts   <- max(depth[seq_len(ntip)]) - depth

    sizes <- lengths(pp)
    ok <- which(sizes > 1 & sizes < ntip)   # drop singletons and the root clade
    k1 <- numeric(length(ok)); k2 <- numeric(length(ok)); hh <- numeric(length(ok))
    for (q in seq_along(ok)) {
      ix <- idx[pp[[ok[q]]]]
      k1[q] <- sum(fp$r1[ix]); k2[q] <- sum(fp$r2[ix])
      hh[q] <- hts[ntip + ok[q]]            # prop.part[[k]] is node ntip+k
    }
    kk <- sprintf("%.10f_%.10f", k1, k2)
    keys_per_tree[[i]] <- kk
    hts_per_tree[[i]]  <- hh
    for (q in seq_along(kk))
      if (!exists(kk[q], envir = members, inherits = FALSE))
        assign(kk[q], sort(idx[pp[[ok[q]]]]), envir = members)
  }

  all_keys <- unique(unlist(keys_per_tree, use.names = FALSE))
  present  <- matrix(0L, ns, length(all_keys), dimnames = list(NULL, all_keys))
  hsum <- setNames(numeric(length(all_keys)), all_keys)
  hsq  <- setNames(numeric(length(all_keys)), all_keys)
  for (i in seq_len(ns)) {
    kk <- keys_per_tree[[i]]
    present[i, kk] <- 1L
    hsum[kk] <- hsum[kk] + hts_per_tree[[i]]
    hsq[kk]  <- hsq[kk]  + hts_per_tree[[i]]^2
  }
  cnt <- colSums(present)
  hmean <- hsum / cnt
  hsd <- sqrt(pmax(0, hsq / cnt - hmean^2))

  # height series for the common clades, NA in samples where the clade is absent
  hi <- all_keys[cnt / ns >= height_min_freq]
  hmat <- matrix(NA_real_, ns, length(hi), dimnames = list(NULL, hi))
  if (length(hi) > 0) {
    hset <- new.env(hash = TRUE, parent = emptyenv())
    for (k in hi) assign(k, TRUE, envir = hset)
    for (i in seq_len(ns)) {
      kk <- keys_per_tree[[i]]
      sel <- vapply(kk, function(k) exists(k, envir = hset, inherits = FALSE), logical(1))
      if (any(sel)) hmat[i, kk[sel]] <- hts_per_tree[[i]][sel]
    }
  }

  list(n = ns, present = present, heights = hmat, tree_len = tree_len, members = members,
       tab = data.frame(clade = all_keys,
                        size = vapply(all_keys, function(k) length(get(k, envir = members)), integer(1)),
                        count = cnt, freq = cnt / ns, height_mean = hmean, height_sd = hsd,
                        stringsAsFactors = FALSE))
}


clades_all = data.frame()      # per clade, per method
treelength_all = data.frame()  # per sample, per method
ess_all = data.frame()
compare_all = data.frame()     # per clade, alt vs ref

for (ds in unique(meta$dataset)) {
  sub <- meta[meta$dataset == ds, ]
  print(paste0("=== ", ds, " ==="))

  first <- ape::read.nexus(sub$file[1])
  if (inherits(first, "phylo")) first <- structure(list(first), class = "multiPhylo")
  ref_labels <- first[[1]]$tip.label
  rm(first)
  set.seed(1)
  fp <- list(r1 = runif(length(ref_labels)), r2 = runif(length(ref_labels)))

  res <- list()
  for (j in seq_len(nrow(sub))) {
    print(paste0("  ", sub$method[j]))
    res[[sub$method[j]]] <- scanTrees(sub$file[j], ref_labels, fp, burnin, target_samples,
                                      height_ess_min_freq)
  }

  for (m in names(res)) {
    tb <- res[[m]]$tab
    tb$dataset <- ds; tb$method <- m
    clades_all = rbind(clades_all, tb)
    treelength_all = rbind(treelength_all,
      data.frame(dataset = ds, method = m, treeLength = res[[m]]$tree_len,
                 stringsAsFactors = FALSE))

    # per-clade ESS: the presence/absence indicator IS a univariate binary chain, so coda
    # applies directly. Restricted to clades that actually vary -- the ESS of an indicator
    # that is almost always 0 or 1 is not estimable.
    P <- res[[m]]$present
    f <- colMeans(P)
    v <- which(f > 0.05 & f < 0.95)
    if (length(v) > 0)
      ess_all = rbind(ess_all, data.frame(dataset = ds, method = m, metric = "presence",
        clade = colnames(P)[v], freq = f[v],
        ESS = vapply(v, function(k) effectiveSize(as.mcmc(P[, k])), numeric(1)),
        stringsAsFactors = FALSE))

    # ESS of the clade's MRCA age. The series only exists while the clade is present, so
    # the ESS is computed on that subsequence -- it therefore measures mixing of the height
    # GIVEN the clade, and is only reported for clades present in most samples.
    H <- res[[m]]$heights
    if (ncol(H) > 0) {
      hv <- vapply(seq_len(ncol(H)), function(k) {
        x <- H[, k]; x <- x[!is.na(x)]
        if (length(x) < 20 || sd(x) == 0) return(NA_real_)
        as.numeric(effectiveSize(as.mcmc(x)))
      }, numeric(1))
      ok <- !is.na(hv)
      if (any(ok))
        ess_all = rbind(ess_all, data.frame(dataset = ds, method = m, metric = "height",
          clade = colnames(H)[ok], freq = colMeans(!is.na(H))[ok], ESS = hv[ok],
          stringsAsFactors = FALSE))
    }
  }

  # fingerprint -> taxa, only for clades above min_freq (there are tens of thousands of
  # clades seen once, and naming them all would dwarf the tables)
  named <- unique(unlist(lapply(res, function(r) r$tab$clade[r$tab$freq >= min_freq])))
  if (length(named) > 0) {
    key = data.frame()
    for (k in named) for (m in names(res)) if (exists(k, envir = res[[m]]$members, inherits = FALSE)) {
      e <- get(k, envir = res[[m]]$members)
      key = rbind(key, data.frame(clade = k, size = length(e),
                                  tips = paste(ref_labels[e], collapse = "|"),
                                  stringsAsFactors = FALSE))
      break
    }
    write.csv(key, paste0("clade_out/", ds, "_clade_key.csv"), row.names = FALSE)
  }

  if (length(res) < 2) {
    print(paste0("  only ", names(res), " present -- re-run once the others are downloaded"))
    next
  }
  ref <- if (ref_method %in% names(res)) ref_method else names(res)[1]
  for (m in setdiff(names(res), ref)) {
    A <- res[[ref]]$tab; B <- res[[m]]$tab
    all_k <- union(A$clade, B$clade)
    fa <- setNames(rep(0, length(all_k)), all_k); fa[A$clade] <- A$freq
    fb <- setNames(rep(0, length(all_k)), all_k); fb[B$clade] <- B$freq
    ha <- setNames(rep(NA, length(all_k)), all_k); ha[A$clade] <- A$height_mean
    hb <- setNames(rep(NA, length(all_k)), all_k); hb[B$clade] <- B$height_mean
    keep <- pmax(fa, fb) > min_freq
    compare_all = rbind(compare_all, data.frame(dataset = ds, ref = ref, method = m,
      clade = all_k[keep], freq_ref = fa[keep], freq_alt = fb[keep],
      freq_diff = (fb - fa)[keep], height_ref = ha[keep], height_alt = hb[keep],
      height_diff = (hb - ha)[keep], stringsAsFactors = FALSE))
  }
}

dir.create("clade_out", showWarnings = FALSE)
write.csv(clades_all, "clade_out/clades_all.csv", row.names = FALSE)
write.csv(ess_all, "clade_out/clade_ess.csv", row.names = FALSE)
write.csv(compare_all, "clade_out/clade_comparison.csv", row.names = FALSE)

# ---------------------------------------------------------------- summaries ----
tl_ess = aggregate(treeLength ~ dataset + method, treelength_all,
                   function(x) as.numeric(effectiveSize(as.mcmc(x))))
names(tl_ess)[3] = "ESS"
print(tl_ess)
write.csv(tl_ess, "clade_out/treelength_ess.csv", row.names = FALSE)

tl_summary = aggregate(treeLength ~ dataset + method, treelength_all,
                       function(x) c(mean = mean(x), se = sd(x)/sqrt(length(x))))
tl_summary = do.call(data.frame, tl_summary)
names(tl_summary) = c("dataset", "method", "treeLength_mean", "treeLength_se")
print(tl_summary)
write.csv(tl_summary, "clade_out/treelength_summary.csv", row.names = FALSE)

if (nrow(compare_all) > 0) {
  # A genuine sampler bias is a SYSTEMATIC shift: a mean signed difference away from zero.
  # With thousands of clades, a few large individual differences are expected by chance.
  bias_summary = data.frame()
  for (ds in unique(compare_all$dataset)) for (m in unique(compare_all$method)) {
    d <- compare_all[compare_all$dataset == ds & compare_all$method == m, ]
    if (nrow(d) == 0) next
    hok <- is.finite(d$height_diff)
    bias_summary = rbind(bias_summary, data.frame(dataset = ds, method = m, n_clades = nrow(d),
      freq_mean_signed = mean(d$freq_diff), freq_mean_abs = mean(abs(d$freq_diff)),
      freq_max_abs = max(abs(d$freq_diff)), ASDSF = mean(abs(d$freq_diff))/2,
      height_mean_signed = mean(d$height_diff[hok]),
      height_mean_abs = mean(abs(d$height_diff[hok]))))
  }
  print(bias_summary)
  write.csv(bias_summary, "clade_out/bias_summary.csv", row.names = FALSE)
}

# ------------------------------------------------------------------- plots ----
dir.create("../Figures", showWarnings = FALSE)

# dataset position on the x axis, method as a small offset, as in plotConvergence_long.R
xpos <- function(dataset, method) match(dataset, dataset_order) + offsets[method]
present_ds <- dataset_order[dataset_order %in% unique(treelength_all$dataset)]
breaks_ds  <- match(present_ds, dataset_order)
labels_ds  <- x_axis_labels[breaks_ds]

# -- tree length, relative to Default so all datasets share one axis --------------
tl_rel = data.frame()
for (ds in unique(tl_summary$dataset)) {
  d <- tl_summary[tl_summary$dataset == ds, ]
  base <- d$treeLength_mean[d$method == "Default"]
  if (!length(base)) next
  d$rel <- d$treeLength_mean / base
  d$rel_se <- d$treeLength_se / base
  d$x <- xpos(d$dataset, d$method)
  tl_rel = rbind(tl_rel, d)
}
p = ggplot(tl_rel) +
  geom_hline(yintercept = 1, color = "black", size = 0.05) +
  geom_errorbar(aes(x = x, ymin = rel - 2*rel_se, ymax = rel + 2*rel_se, color = method),
                width = 0.15) +
  geom_point(aes(x = x, y = rel, fill = method), color = "black", shape = 21, size = 3) +
  labs(x = "", y = "tree length relative to Default") +
  theme_minimal() +
  scale_fill_manual(name = "operator setup", values = colors) +
  scale_color_manual(name = "operator setup", values = colors) +
  scale_x_continuous(breaks = breaks_ds, labels = labels_ds) +
  theme(panel.grid.minor.x = element_blank()) +
  theme(panel.grid.major.x = element_blank())
plot(p)
ggsave("../Figures/clade_treelength_longerruns.pdf", p, width = 8, height = 4)

# -- ESS of clade presence/absence -----------------------------------------------
if (nrow(ess_all) > 0) {
  ess_all$x = xpos(ess_all$dataset, ess_all$method)
  p = ggplot(ess_all) +
    geom_boxplot(aes(x = x, y = ESS, fill = method, group = interaction(dataset, method)),
                 width = 0.3, outlier.size = 0.2, size = 0.2) +
    labs(x = "", y = "ESS of clade presence/absence") +
    scale_y_log10() +
    theme_minimal() +
    scale_fill_manual(name = "operator setup", values = colors) +
    scale_x_continuous(breaks = breaks_ds, labels = labels_ds) +
    facet_wrap(~metric, nrow = 1, scales = "free_y") +
    theme(panel.grid.minor.x = element_blank()) +
    theme(panel.grid.major.x = element_blank())
  plot(p)
  ggsave("../Figures/clade_ess_longerruns.pdf", p, width = 8, height = 4)

  # per-clade ESS, Targeted against Default: points above the diagonal are clades the
  # Default setup mixes better, below are clades Targeted mixes better
  if (all(c("Targeted", "Default") %in% ess_all$method)) {
    w = merge(ess_all[ess_all$method == "Targeted", c("dataset","metric","clade","ESS")],
              ess_all[ess_all$method == "Default",  c("dataset","metric","clade","ESS")],
              by = c("dataset","metric","clade"), suffixes = c(".targeted", ".default"))
    w$label = factor(x_axis_labels[match(w$dataset, dataset_order)], levels = x_axis_labels)
    w = w[pmin(w$ESS.targeted, w$ESS.default) < ess_focus, ]
    for (mt in unique(w$metric)) {
      d <- w[w$metric == mt, ]
      if (nrow(d) == 0) next
      esslim <- c(0, max(d$ESS.targeted, d$ESS.default))
      # fold-change guides: a point on the 1/k line means Targeted reached k times the
      # ESS of Default for that clade
      folds <- data.frame(k = c(2, 5, 10))
      p = ggplot(d, aes(x = ESS.targeted, y = ESS.default)) +
        geom_abline(data = folds, aes(slope = 1/k, intercept = 0),
                    color = "grey70", linetype = "dotted", size = 0.2) +
        geom_abline(slope = 1, intercept = 0, color = "black", size = 0.05) +
        geom_density_2d(color = "grey45", size = 0.15, bins = 6) +
        geom_point(fill = colors[["Targeted"]], color = "black", shape = 21,
                   size = 1.2, alpha = 0.5, stroke = 0.1) +
        geom_text(data = folds, aes(x = esslim[2]*0.97, y = esslim[2]*0.97/k,
                                    label = paste0(k, "x")),
                  size = 2, color = "grey45", hjust = 1, vjust = -0.3,
                  inherit.aes = FALSE) +
        labs(x = "clade ESS (Targeted)", y = "clade ESS (Default)",
             title = paste0("clades with ESS < ", ess_focus, " in at least one setup")) +
        # identical linear axes anchored at 0, so the diagonal is a true 45 degree line
        # and distance from it reads directly as the ESS difference
        scale_x_continuous(limits = esslim) + scale_y_continuous(limits = esslim) +
        coord_equal() +
        theme_minimal() +
        facet_wrap(~label, nrow = 2) +
        theme(panel.grid.minor = element_blank())
      plot(p)
      ggsave(paste0("../Figures/clade_ess_", mt, "_targeted_vs_default.pdf"),
             p, width = 8, height = 5)
    }
    ratio = aggregate(cbind(ESS.targeted, ESS.default) ~ dataset + metric, w, median)
    ratio$ratio = ratio$ESS.targeted / ratio$ESS.default
    print(ratio)
    write.csv(ratio, "clade_out/clade_ess_ratio.csv", row.names = FALSE)
  }
}

# -- tree length ESS --------------------------------------------------------------
tl_ess$x = xpos(tl_ess$dataset, tl_ess$method)
p = ggplot(tl_ess) +
  geom_point(aes(x = x, y = ESS, fill = method), color = "black", shape = 21, size = 3) +
  labs(x = "", y = "ESS of tree length") +
  scale_y_log10() +
  theme_minimal() +
  scale_fill_manual(name = "operator setup", values = colors) +
  scale_x_continuous(breaks = breaks_ds, labels = labels_ds) +
  theme(panel.grid.minor.x = element_blank()) +
  theme(panel.grid.major.x = element_blank())
plot(p)
ggsave("../Figures/treelength_ess_longerruns.pdf", p, width = 8, height = 4)

# -- clade frequency and height against the reference method ---------------------
# These are genuinely two-dimensional (one point per clade), so they stay as scatters
# rather than the x-offset layout used for the one-number-per-run figures.
if (nrow(compare_all) > 0) {
  compare_all$label = factor(x_axis_labels[match(compare_all$dataset, dataset_order)],
                             levels = x_axis_labels)

  p = ggplot(compare_all, aes(x = freq_ref, y = freq_alt, color = method)) +
    geom_abline(slope = 1, intercept = 0, color = "black", size = 0.05) +
    geom_point(size = 0.4, alpha = 0.25) +
    labs(x = "clade posterior probability (Default)", y = "clade posterior probability") +
    theme_minimal() +
    scale_color_manual(name = "operator setup", values = colors) +
    facet_grid(method ~ label) +
    theme(panel.grid.minor = element_blank())
  plot(p)
  ggsave("../Figures/clade_frequencies_longerruns.pdf", p, width = 10, height = 5)

  p = ggplot(compare_all[is.finite(compare_all$height_diff), ],
             aes(x = height_ref, y = height_alt, color = method)) +
    geom_abline(slope = 1, intercept = 0, color = "black", size = 0.05) +
    geom_point(size = 0.4, alpha = 0.25) +
    labs(x = "clade height (Default)", y = "clade height") +
    theme_minimal() +
    scale_color_manual(name = "operator setup", values = colors) +
    facet_grid(method ~ label, scales = "free") +
    theme(panel.grid.minor = element_blank())
  plot(p)
  ggsave("../Figures/clade_heights_longerruns.pdf", p, width = 10, height = 5)
}
