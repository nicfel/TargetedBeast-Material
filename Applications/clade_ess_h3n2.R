library(stringr)
library(ggplot2)
library("coda")

rm(list=ls())

# Clade ESS comparison for the densely-sampled h3n2 runs (13503 trees rather than the 543
# of the earlier combined files, which capped every ESS at the sample count).
#
# Differences from clade_compare.R, both forced by the sample count:
#  - trees are read in chunks, because 13503 trees x 1000 tips will not fit in memory
#    at once via read.nexus
#  - clades are held as integer ids and the dense presence matrix is built ONLY for the
#    clades that vary; a full samples x clades matrix would need >10 GB here
# Intervals is excluded: it is still the 543-tree file, and an ESS from 543 samples is not
# comparable with one from 13503.

this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir) && is.character(this.dir)) setwd(this.dir)

colors = c("Targeted"="#e41a1c", Default="#377eb8", Intervals="#984ea3")
datasets = c("h3n2_HA", "h3n2_recent")
methods  = c("Default", "Targeted")
chunk_size = 500
ess_focus = 1000
height_min_freq = 0.5

nexusHeader <- function(path) {
  out <- c(); con <- file(path, "r")
  repeat {
    l <- readLines(con, n = 1, warn = FALSE)
    if (!length(l)) break
    if (startsWith(trimws(l), "tree ")) break
    out <- c(out, l)
  }
  close(con); out
}

# Streams the file in chunks of `chunk_size` trees. For every tree it records the clades
# (as integer ids into a growing dictionary), the height of each clade's MRCA, and the
# tree length.
scanTreesChunked <- function(path, ref_labels, fp, chunk_size) {
  header <- nexusHeader(path)
  ntip <- length(ref_labels)
  dict <- new.env(hash = TRUE, parent = emptyenv())   # key -> integer id (file-local!)
  nkey <- 0L
  keyvec <- character(1e6)                            # id -> key, grown as needed
  ids_per_tree <- list(); hts_per_tree <- list(); tree_len <- c()

  con <- file(path, "r"); on.exit(close(con), add = TRUE)
  buf <- character(0); done <- FALSE; ntree <- 0L
  repeat {
    l <- readLines(con, n = 1, warn = FALSE)
    if (!length(l)) { done <- TRUE } else if (startsWith(trimws(l), "tree ")) {
      buf <- c(buf, l)
    }
    if (length(buf) >= chunk_size || (done && length(buf) > 0)) {
      tmp <- tempfile(fileext = ".trees")
      writeLines(c(header, buf, "End;"), tmp)
      trees <- ape::read.nexus(tmp)
      if (inherits(trees, "phylo")) trees <- structure(list(trees), class = "multiPhylo")
      unlink(tmp)
      for (i in seq_along(trees)) {
        tr <- trees[[i]]
        ntree <- ntree + 1L
        tree_len[ntree] <- sum(tr$edge.length)
        pp  <- ape::prop.part(tr)
        idx <- match(attr(pp, "labels"), ref_labels)
        depth <- ape::node.depth.edgelength(tr)
        hts <- max(depth[seq_len(ntip)]) - depth
        sizes <- lengths(pp)
        ok <- which(sizes > 1 & sizes < ntip)
        kk <- character(length(ok)); hh <- numeric(length(ok))
        for (q in seq_along(ok)) {
          ix <- idx[pp[[ok[q]]]]
          kk[q] <- sprintf("%.10f_%.10f", sum(fp$r1[ix]), sum(fp$r2[ix]))
          hh[q] <- hts[ntip + ok[q]]
        }
        ids <- integer(length(kk))
        for (q in seq_along(kk)) {
          v <- dict[[kk[q]]]
          if (is.null(v)) {
            nkey <- nkey + 1L
            if (nkey > length(keyvec)) keyvec <- c(keyvec, character(1e6))
            assign(kk[q], nkey, envir = dict); keyvec[nkey] <- kk[q]; v <- nkey
          }
          ids[q] <- v
        }
        ids_per_tree[[ntree]] <- ids
        hts_per_tree[[ntree]] <- hh
      }
      rm(trees); gc(verbose = FALSE)
      print(paste0("    ", ntree, " trees"))
      buf <- character(0)
    }
    if (done) break
  }

  ns <- ntree
  counts <- tabulate(unlist(ids_per_tree, use.names = FALSE), nbins = nkey)
  freq <- counts / ns

  # dense indicators only for the clades that actually vary
  vary <- which(freq > 0.05 & freq < 0.95)
  P <- matrix(0L, ns, length(vary))
  pos <- integer(nkey); pos[vary] <- seq_along(vary)
  for (i in seq_len(ns)) {
    p <- pos[ids_per_tree[[i]]]
    P[i, p[p > 0]] <- 1L
  }
  # height series for the common clades
  hi <- which(freq >= height_min_freq)
  H <- matrix(NA_real_, ns, length(hi))
  posh <- integer(nkey); posh[hi] <- seq_along(hi)
  for (i in seq_len(ns)) {
    p <- posh[ids_per_tree[[i]]]
    sel <- p > 0
    if (any(sel)) H[i, p[sel]] <- hts_per_tree[[i]][sel]
  }
  list(n = ns, tree_len = tree_len, freq = freq, keys = keyvec[seq_len(nkey)],
       vary = vary, P = P, hi = hi, H = H)
}

ess_all = data.frame(); tl_ess = data.frame()
for (ds in datasets) {
  print(paste0("=== ", ds, " ==="))
  f1 <- file.path("trees_long", paste0(ds, "_", methods[1], "_1000_combined.trees"))
  first <- ape::read.nexus(textConnection(c(nexusHeader(f1),
             system(paste("grep -m1 '^tree'", shQuote(f1)), intern = TRUE), "End;")))
  ref_labels <- first$tip.label
  rm(first)
  set.seed(1)
  fp <- list(r1 = runif(length(ref_labels)), r2 = runif(length(ref_labels)))

  for (m in methods) {
    path <- file.path("trees_long", paste0(ds, "_", m, "_1000_combined.trees"))
    print(paste0("  ", m))
    r <- scanTreesChunked(path, ref_labels, fp, chunk_size)

    tl_ess = rbind(tl_ess, data.frame(dataset = ds, method = m, n = r$n,
      treeLength_mean = mean(r$tree_len),
      ESS = as.numeric(effectiveSize(as.mcmc(r$tree_len)))))

    if (length(r$vary) > 0)
      ess_all = rbind(ess_all, data.frame(dataset = ds, method = m, metric = "presence",
        clade = r$keys[r$vary], freq = r$freq[r$vary],
        ESS = apply(r$P, 2, function(x) as.numeric(effectiveSize(as.mcmc(x))))))

    if (length(r$hi) > 0) {
      hv <- apply(r$H, 2, function(x) { x <- x[!is.na(x)]
        if (length(x) < 50 || sd(x) == 0) NA_real_ else as.numeric(effectiveSize(as.mcmc(x))) })
      ok <- !is.na(hv)
      if (any(ok))
        ess_all = rbind(ess_all, data.frame(dataset = ds, method = m, metric = "height",
          clade = r$keys[r$hi][ok], freq = r$freq[r$hi][ok], ESS = hv[ok]))
    }
    rm(r); gc(verbose = FALSE)
  }
}

dir.create("clade_out", showWarnings = FALSE)
write.csv(ess_all, "clade_out/clade_ess_h3n2_dense.csv", row.names = FALSE)
write.csv(tl_ess, "clade_out/treelength_ess_h3n2_dense.csv", row.names = FALSE)
print(tl_ess)

w <- merge(ess_all[ess_all$method == "Targeted", c("dataset","metric","clade","ESS","freq")],
           ess_all[ess_all$method == "Default",  c("dataset","metric","clade","ESS","freq")],
           by = c("dataset","metric","clade"), suffixes = c(".targeted",".default"))
w$fold <- w$ESS.targeted / w$ESS.default
w$freq <- (w$freq.targeted + w$freq.default)/2
# keep only clades that actually vary; an indicator that is almost always 0 or 1 has no
# estimable ESS. No ESS cut -- every such clade is plotted.
w <- w[w$freq > 0.05 & w$freq < 0.95, ]
write.csv(w, "clade_out/clade_ess_focus_h3n2_dense.csv", row.names = FALSE)
print(paste0("Targeted better in ", sum(w$fold > 1), " of ", nrow(w), " clades"))

w$label <- factor(ifelse(w$dataset == "h3n2_HA", "H3N2\nlong term", "H3N2\nshort term"),
                  levels = c("H3N2\nlong term", "H3N2\nshort term"))
w$variable <- w$freq > 0.05 & w$freq < 0.95
folds <- data.frame(k = c(2, 5, 10))
for (mt in unique(w$metric)) {
  d <- w[w$metric == mt, ]
  if (nrow(d) == 0) next
  esslim <- c(0, max(d$ESS.targeted, d$ESS.default))
  p = ggplot(d, aes(x = ESS.targeted, y = ESS.default)) +
    geom_abline(data = folds, aes(slope = 1/k, intercept = 0),
                color = "grey55", linetype = "dashed", linewidth = 0.35) +
    geom_abline(slope = 1, intercept = 0, color = "black", linewidth = 0.35) +
    geom_point(aes(fill = fold, shape = variable), color = "grey20", size = 2.4, stroke = 0.15) +
    scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 24), name = "5-95% frequency") +
    scale_fill_gradient2(name = "ESS fold improvement", trans = "log10",
                         low = "#377eb8", mid = "grey92", high = "#e41a1c", midpoint = 0,
                         breaks = c(0.5,1,2,5,10,20), labels = c("0.5x","1x","2x","5x","10x","20x")) +
    geom_text(data = folds, aes(x = esslim[2]*0.98, y = esslim[2]*0.98/k, label = paste0(k,"x")),
              size = 2.6, color = "grey35", hjust = 1, vjust = -0.35, inherit.aes = FALSE) +
    labs(x = "clade ESS (Targeted)", y = "clade ESS (Default)",
         title = paste0(mt, ": clades with posterior frequency between 5% and 95%")) +
    scale_x_continuous(limits = esslim) + scale_y_continuous(limits = esslim) +
    coord_equal() + theme_minimal() + facet_wrap(~label, nrow = 1) +
    theme(panel.grid.minor = element_blank(), legend.key.width = unit(0.3, "cm"))
  plot(p)
  ggsave(paste0("../Figures/clade_ess_", mt, "_targeted_vs_default_h3n2.pdf"),
         p, width = 7.5, height = 3.6)
}
