# Log the parsimony edge weights of the last sampled tree of each dataset.
#
# The AE asked how the weights actually look, and whether the differences are typically close
# to the minimum weight. Nothing in the normal output reports them, so for each dataset we take
# the last tree of the combined Targeted runs, fix the tree to it, run the chain for a single
# step, and log every branch with FitchMutationTreeLogger, which annotates each edge with
# [&edgeweight=...]. The logger fires at sample 0, before any operator is called, so what is
# written are the weights of that tree itself. The last sampled tree is used rather than an MCC
# summary because a summary tree is not a draw from the posterior, and the question is what the
# weights look like on the trees the operators actually see.
#
# Two ConsensusWeights instances are in play. The one the operators use reports
# minWeight + min(maxWeight, Delta_i), i.e. 0.1 + min(10, Delta_i) at the defaults, which both
# floors and censors the quantity of interest. We therefore add a second instance with
# minWeight=0 and no effective cap, and log that one, so the values written are Delta_i itself.

library(ape)
library(ggplot2)

beast  <- "/Applications/BEAST 2.7.7/bin/beast"
outdir        <- "weightlog"

# same order and display names as the other dataset-level figures (see clade_ess_compare.R)
dataset_order = c("h3n2_HA", "h3n2_recent", "infB_PB1", "mpxv_all", "sars_all", "wnv_all")
x_axis_labels = c("H3N2\nlong term", "H3N2\nshort term", "Influenza B\nlong term",
                  "MPXV\n USA", "SARS-CoV-2", "WNV\nUSA")

datasets <- c("h3n2_HA_Targeted_1000",
              "h3n2_recent_Targeted_1000",
              "infB_PB1_Targeted_1000",
              "mpxv_all_Targeted_733",
              "sars_all_Targeted_1000",
              "wnv_all_Targeted_1000")

dir.create(outdir, showWarnings = FALSE)

# literal (non-regex) single replacement -- the Newick strings contain characters that would
# otherwise be read as backreferences or escapes by sub()
replace_once <- function(s, find, repl) {
  i <- regexpr(find, s, fixed = TRUE)
  if (i < 0) stop("not found: ", substr(find, 1, 60))
  paste0(substr(s, 1, i - 1), repl, substr(s, i + attr(i, "match.length"), nchar(s)))
}

# first id="..." of the element matching `pat`. Matching is done with regexpr rather than a
# greedy sub() because the XMLs are tens of MB and "^.*?" over that exceeds PCRE's match limit,
# which silently returns the whole file as the "id".
attr_id <- function(x, pat) {
  m <- regmatches(x, regexpr(pat, x, perl = TRUE))
  if (!length(m)) stop("no match for ", pat)
  sub('.*id="([^"]+)"', "\\1", m)
}

# last tree of a BEAST NEXUS tree file, with taxon names filled in from the translate block.
# Only the translate block and that one tree are handed to read.nexus, so the other ~13500
# trees in the file are never parsed.
last_tree <- function(treesFile) {
  lines <- readLines(treesFile, warn = FALSE)
  isTree <- grepl("^\\s*tree ", lines)
  if (!any(isTree)) stop("no trees in ", treesFile)
  tmp <- tempfile(fileext = ".trees")
  writeLines(c(lines[seq_len(which(isTree)[1] - 1)],
               lines[max(which(isTree))],
               "End;"), tmp)
  tr <- read.nexus(tmp)
  unlink(tmp)
  tr
}

# the ensureNoZeroEdgeLength init spans two lines, so match it with a regex and cut it out
drop_init <- function(s) {
  i <- regexpr("(?s)<init spec='targetedbeast\\.init\\.ensureNoZeroEdgeLength'.*?/>", s, perl = TRUE)
  if (i < 0) stop("UPGMA init not found")
  list(pre = substr(s, 1, i - 1), post = substr(s, i + attr(i, "match.length"), nchar(s)))
}

for (ds in datasets) {
  treesFile <- file.path("trees_long", paste0(ds, "_combined.trees"))
  xmlFile   <- file.path("xmls_long",  paste0(ds, "_rep0.xml"))
  if (!file.exists(treesFile) || !file.exists(xmlFile)) {
    warning("skipping ", ds, ": missing ", if (!file.exists(treesFile)) treesFile else xmlFile)
    next
  }

  # 1. last sampled tree of the combined Targeted runs
  tr  <- last_tree(treesFile)

  # 2. rewrite the Targeted XML into a single-step run on that tree
  xml <- readChar(xmlFile, file.info(xmlFile)$size, useBytes = TRUE)

  # the tree and the XML have to describe the same sequences. They disagree when the subsample
  # was redrawn after the runs were started, and TreeParser then fails with an unhelpful
  # "label could not be identified" deep inside the parse.
  taxa <- unique(unlist(regmatches(xml, gregexpr('(?<=taxon=")[^"]+', xml, perl = TRUE))))
  miss <- setdiff(tr$tip.label, taxa)
  if (length(miss)) {
    warning("skipping ", ds, ": ", length(miss), " of ", length(tr$tip.label),
            " taxa in the tree file are not in the XML -- different subsamples")
    next
  }
  newick <- write.tree(tr)

  # the WNV XMLs predate the edge-weight consolidation and still name ParsimonyWeights2, which
  # no longer exists. It was folded into ConsensusWeights, so the name is all that changed. This
  # does not affect what is logged: the values come from the rawWeights instance added below,
  # not from the operators' instance.
  xml <- gsub("targetedbeast.edgeweights.ParsimonyWeights2",
              "targetedbeast.edgeweights.ConsensusWeights", xml, fixed = TRUE)
  treeId <- attr_id(xml, '<tree id="[^"]+"')
  dataId <- attr_id(xml, '<data\\s+id="[^"]+"')

  xml <- replace_once(xml,
                      regmatches(xml, regexpr('chainLength="[^"]*"', xml)),
                      'chainLength="1"')

  parts <- drop_init(xml)
  xml <- paste0(parts$pre,
                sprintf('<init id="FixedTree" spec="beast.base.evolution.tree.TreeParser" initial="@%s" taxa="@%s" IsLabelledNewick="true" adjustTipHeights="false" newick="%s"/>',
                        treeId, dataId, newick),
                parts$post)

  # raw weights: no offset, no cap, so the logged value is Delta_i
  xml <- replace_once(xml, '<distribution id="consensusWeights"',
    paste0(sprintf('<distribution id="rawWeights" spec="targetedbeast.edgeweights.ConsensusWeights" tree="@%s" maxWeight="1e9" minWeight="0"><data spec="targetedbeast.alignment.ConsensusAlignment" data="@%s"/></distribution>\n                ',
                   treeId, dataId),
           '<distribution id="consensusWeights"'))

  xml <- replace_once(xml, "</run>",
    sprintf('<logger id="weightlog" spec="Logger" fileName="$(filebase).weights.trees" logEvery="1" mode="tree">\n            <log id="weightLoggerItem" spec="targetedbeast.logger.FitchMutationTreeLogger" tree="@%s" data="@%s" edgeWeights="@rawWeights"/>\n        </logger>\n    </run>',
            treeId, dataId))

  outXml <- file.path(outdir, paste0(ds, "_weights.xml"))
  writeChar(xml, outXml, eos = NULL)

  # 3. run it
  # -working: BEAST resolves $(filebase) against the working directory, not the XML's directory
  system(paste(shQuote(beast), "-overwrite -working -seed 1", shQuote(outXml)))
}

# 4. collect every logged edge weight into one long table
weights <- do.call(rbind, lapply(datasets, function(ds) {
  f <- file.path(outdir, paste0(ds, "_weights.weights.trees"))
  if (!file.exists(f)) return(NULL)
  txt <- readLines(f, warn = FALSE)
  v <- as.numeric(unlist(regmatches(txt, gregexpr("(?<=edgeweight=)[0-9.eE+-]+", txt, perl = TRUE))))
  if (!length(v)) return(NULL)
  data.frame(dataset = sub("_Targeted.*", "", ds), delta = v)
}))

if (is.null(weights)) stop("no edge weights logged -- check the BEAST output above")
weights$label <- factor(x_axis_labels[match(weights$dataset, dataset_order)],
                        levels = x_axis_labels)
write.csv(weights, file.path(outdir, "edge_weights.csv"), row.names = FALSE)

for (d in unique(weights$dataset)) {
  v <- weights$delta[weights$dataset == d]
  cat(sprintf("%-14s n=%5d  median=%.2f  mean=%.2f  %%zero=%.1f  %%>maxWeight=%.1f\n",
              d, length(v), median(v), mean(v),
              100 * mean(v == 0), 100 * mean(v > 10)))
}

# 5. distribution of the weights. Delta is a count of differing consensus positions, so the
# bins are integers. The two dashed lines are where the defaults act on it: minWeight is the
# offset that keeps Delta = 0 edges reachable, maxWeight is where the weight stops growing.
xmax <- 25
frac_above <- do.call(rbind, lapply(split(weights, weights$label, drop = TRUE), function(d)
  data.frame(label = d$label[1],
             txt = sprintf("%.1f%% > %d", 100 * mean(d$delta > xmax), xmax))))

p = ggplot(weights[weights$delta <= xmax, ]) +
  geom_histogram(aes(x = delta, y = after_stat(density)), binwidth = 1,
                 fill = "grey35", color = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0.1, linetype = "dashed", color = "red") +
  geom_vline(xintercept = 10,  linetype = "dashed", color = "blue") +
  geom_text(data = frac_above, aes(label = txt), x = xmax, y = Inf,
            hjust = 1, vjust = 1.5, size = 2.5) +
  facet_wrap(~label, scales = "free_y") +
  labs(x = expression(Delta[i]), y = "density") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank())
plot(p)
ggsave("../Figures/edge_weight_distribution.pdf", p, width = 8, height = 5)
