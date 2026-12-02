# Builds codon-partitioned versions of the long-run Default and Targeted strict-clock
# XMLs for H3N2 long term (h3n2_HA) and short term (h3n2_recent).
#
# Starts from xmls_long/<dataset>_<method>_1000_rep0.xml (same 1000 sequences as the
# long runs) and splits the alignment into the three codon positions of the HA coding
# region (sites 1-1701 = 566 codons + stop; h3n2_HA has 33 trailing non-coding sites
# after the stop codon, which are left out). Each partition gets its own GTR model
# (rates AC, AG, AT, CG, GT estimated, CT fixed at 1, BEAUti's default Gamma(0.05, 10)
# priors and Gamma(0.05, 20) for AG; replaces HKY), base frequencies and gamma shape
# (same priors as before) and relative rate; the relative rates are kept at mean 1 by
# a weighted delta-exchange operator. Tree, strict
# clock, coalescent and all tree operators are unchanged. Targeted's consensus edge
# weights still use the full alignment.
#
# The chain is shortened to 4e6 steps (the source long runs use 1e7). Logging frequency is
# left untouched, so each run yields 800 logged samples instead of 2000.
#
# Writes xmls_codon/<dataset>_<method>_CodonGTR_1000_rep{0,1,2}.xml

rm(list=ls())

this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (is.null(this.dir)) this.dir <- getwd()
setwd(this.dir)

in_dir <- "xmls_long/"
xml_dir <- "xmls_codon/"
datasets <- c("h3n2_HA", "h3n2_recent")
methods <- c("Default", "Targeted")
coding_end <- 1701
parts <- 1:3
chain_length <- "4e+06"
gtr_rates <- c("AC", "AG", "AT", "CG", "GT")             # rateCT fixed at 1 (GTR's default)
gtr_beta <- c(AC = 10, AG = 20, AT = 10, CG = 10, GT = 10) # BEAUti's Gamma(0.05, beta) priors

dir.create(xml_dir, showWarnings = FALSE)

# replace exactly one occurrence of a fixed string
replace_once <- function(x, old, new) {
  n <- lengths(regmatches(x, gregexpr(old, x, fixed = TRUE)))
  if (n != 1) stop("expected exactly one match (found ", n, ") for: ", substr(old, 1, 80))
  sub(old, new, x, fixed = TRUE)
}

# the line(s) of an element: from the line containing `start` up to the first line
# (at or after it) equal to `end_line`; a single self-closing line if end_line is NULL
block <- function(lines, start, end_line = NULL) {
  i <- grep(start, lines, fixed = TRUE)
  if (length(i) != 1) stop("expected exactly one line containing: ", start)
  j <- if (is.null(end_line)) i else i - 1 + which(lines[i:length(lines)] == end_line)[1]
  paste(lines[i:j], collapse = "\n")
}

# per-partition copy of a block: substitution-model ids get a _codon<k> suffix,
# and the auto-numbered prior helper ids are made unique
partition_copy <- function(b, k) {
  b <- gsub(".s:infB_HA", paste0(".s:infB_HA_codon", k), b, fixed = TRUE)
  gsub('id="((Dirichlet|RealParameter|Exponential|LogNormalDistributionModel)\\.[0-9]+)"',
       paste0('id="\\1_codon', k, '"'), b)
}
copies <- function(b) paste(sapply(parts, function(k) partition_copy(b, k)), collapse = "\n")

# GTR rate copies of a kappa block (state node, operator sampler) for all partitions and rates
rate_copies <- function(b) paste(sapply(parts, function(k) sapply(gtr_rates, function(r) {
  b <- partition_copy(b, k)
  b <- gsub("KappaScaler", paste0("Rate", r, "Scaler"), b, fixed = TRUE)
  b <- gsub("kappa", paste0("rate", r), b, fixed = TRUE)
  gsub('scaleFactor="0.1"', 'scaleFactor="0.5"', b, fixed = TRUE)   # BEAUti's GTR rate scaler
})), collapse = "\n")

for (ds in datasets) {
  for (m in methods) {
    in_file <- file.path(in_dir, paste0(ds, "_", m, "_1000_rep0.xml"))
    lines <- readLines(in_file)
    x <- paste(lines, collapse = "\n")

    # shorter chain; logEvery deliberately unchanged
    old_chain <- regmatches(x, regexpr('<run id="mcmc" spec="MCMC" chainLength="[^"]*"', x))
    if (length(old_chain) != 1) stop("expected exactly one mcmc chainLength in ", in_file)
    x <- replace_once(x, old_chain,
                      sprintf('<run id="mcmc" spec="MCMC" chainLength="%s"', chain_length))

    # the three codon-position partitions
    x <- replace_once(x, "</data>", paste0("</data>\n\n", paste(sapply(parts, function(k)
      sprintf('    <data id="infB_HA_codon%d" spec="FilteredAlignment" data="@infB_HA" filter="%d:%d:3"/>',
              k, k, coding_end)), collapse = "\n")))

    # state: per-partition substitution parameters and relative rates
    for (p in c("gammaShape", "freqParameter")) {
      b <- block(lines, paste0('<parameter id="', p, '.s:infB_HA"'))
      x <- replace_once(x, b, copies(b))
    }
    b <- block(lines, '<parameter id="kappa.s:infB_HA"')
    x <- replace_once(x, b, gsub('>2.0</parameter>', '>1.0</parameter>', rate_copies(b), fixed = TRUE))
    pop <- block(lines, '<parameter id="popSize.t:infB_HA"')
    x <- replace_once(x, pop, paste0(pop, "\n", paste(sprintf(
      '            <parameter id="mutationRate.s:infB_HA_codon%d" spec="parameter.RealParameter" lower="0.0" name="stateNode">1.0</parameter>',
      parts), collapse = "\n")))

    # priors
    for (p in c("FrequenciesPrior", "GammaShapePrior")) {
      b <- block(lines, paste0('<prior id="', p, '.s:infB_HA"'), "                </prior>")
      x <- replace_once(x, b, copies(b))
    }
    b <- block(lines, '<prior id="KappaPrior.s:infB_HA"', "                </prior>")
    x <- replace_once(x, b, paste(sapply(parts, function(k) sapply(gtr_rates, function(r) sprintf(paste0(
      '                <prior id="Rate%sPrior.s:infB_HA_codon%d" name="distribution" x="@rate%s.s:infB_HA_codon%d">\n',
      '                    <Gamma id="Gamma.Rate%s.codon%d" name="distr">\n',
      '                        <parameter id="RealParameter.alpha.Rate%s.codon%d" spec="parameter.RealParameter" estimate="false" name="alpha">0.05</parameter>\n',
      '                        <parameter id="RealParameter.beta.Rate%s.codon%d" spec="parameter.RealParameter" estimate="false" name="beta">%s</parameter>\n',
      '                    </Gamma>\n                </prior>'),
      r, k, r, k, r, k, r, k, r, k, formatC(gtr_beta[[r]], format = "f", digits = 1)))), collapse = "\n"))

    # likelihood: one tree likelihood per partition, the strict clock defined once
    tl <- block(lines, '<distribution id="treeLikelihood.infB_HA"', "                </distribution>")
    tl_parts <- sapply(parts, function(k) {
      b <- partition_copy(tl, k)
      b <- replace_once(b, 'id="treeLikelihood.infB_HA"', sprintf('id="treeLikelihood.infB_HA_codon%d"', k))
      b <- replace_once(b, 'data="@infB_HA"', sprintf('data="@infB_HA_codon%d"', k))
      # estimated relative rate instead of the fixed mutationRate = 1
      b <- sub('\\n *<parameter id="mutationRate[^\\n]*', "", b, perl = TRUE)
      b <- replace_once(b, sprintf('shape="@gammaShape.s:infB_HA_codon%d">', k),
                        sprintf('shape="@gammaShape.s:infB_HA_codon%d" mutationRate="@mutationRate.s:infB_HA_codon%d">', k, k))
      if (k > 1) b <- sub('<branchRateModel id="StrictClock.c:infB_HA"[^\\n]*', '<branchRateModel idref="StrictClock.c:infB_HA"/>', b, perl = TRUE)
      b <- replace_once(b, sprintf('<substModel id="hky.s:infB_HA_codon%d" spec="HKY" kappa="@kappa.s:infB_HA_codon%d">', k, k),
                        sprintf('<substModel id="gtr.s:infB_HA_codon%d" spec="GTR" %s>', k,
                                paste(sprintf('rate%s="@rate%s.s:infB_HA_codon%d"', gtr_rates, gtr_rates, k), collapse = " ")))
      b
    })
    x <- replace_once(x, tl, paste(tl_parts, collapse = "\n"))

    # operators: per-partition copies of the substitution-parameter samplers
    for (op in c("gammaShapeScaler", "FrequenciesExchanger")) {
      b <- block(lines, paste0('<operator id="', op, '.s:infB_HA"'), "        </operator>")
      x <- replace_once(x, b, copies(b))
    }
    b <- block(lines, '<operator id="KappaScaler.s:infB_HA"', "        </operator>")
    x <- replace_once(x, b, rate_copies(b))
    # AVMN: one constrained-sum transformation per frequency vector, all partitions'
    # gamma shapes and kappas in the log transformation
    x <- replace_once(x, '                    <f idref="freqParameter.s:infB_HA"/>\n                </transformations>',
                      paste0('                    <f idref="freqParameter.s:infB_HA_codon1"/>\n                </transformations>\n',
                             paste(sprintf(paste0('                <transformations id="AVMNSumTransform.infB_HA_codon%d" spec="operator.kernel.Transform$LogConstrainedSumTransform">\n',
                                                  '                    <f idref="freqParameter.s:infB_HA_codon%d"/>\n                </transformations>'), 2:3, 2:3),
                                   collapse = "\n")))
    x <- replace_once(x, '                    <f idref="gammaShape.s:infB_HA"/>',
                      paste(sprintf('                    <f idref="gammaShape.s:infB_HA_codon%d"/>', parts), collapse = "\n"))
    x <- replace_once(x, '                    <f idref="kappa.s:infB_HA"/>',
                      paste(sapply(parts, function(k) sprintf('                    <f idref="rate%s.s:infB_HA_codon%d"/>', gtr_rates, k)), collapse = "\n"))
    # relative rates: weighted delta exchange keeping their (site-weighted) mean at 1
    n_sites <- sapply(parts, function(k) length(seq(k, coding_end, by = 3)))
    pop_op <- block(lines, '<operator id="PopSizeScaler.t:infB_HA"')
    x <- replace_once(x, pop_op, paste0(pop_op, "\n",
      '        <operator id="FixMeanMutationRatesOperator" spec="operator.kernel.BactrianDeltaExchangeOperator" delta="0.75" weight="2.0">\n',
      paste(sprintf('            <parameter idref="mutationRate.s:infB_HA_codon%d"/>', parts), collapse = "\n"), "\n",
      sprintf('            <weightvector id="weightparameter" spec="parameter.IntegerParameter" dimension="3" estimate="false" lower="0" upper="0">%s</weightvector>\n',
              paste(n_sites, collapse = " ")),
      "        </operator>"))

    # loggers
    x <- replace_once(x, '            <log idref="treeLikelihood.infB_HA"/>',
                      paste(sprintf('            <log idref="treeLikelihood.infB_HA_codon%d"/>', parts), collapse = "\n"))
    x <- replace_once(x, '            <log idref="kappa.s:infB_HA"/>',
                      paste(sapply(parts, function(k) sprintf('            <log idref="rate%s.s:infB_HA_codon%d"/>', gtr_rates, k)), collapse = "\n"))
    for (p in c("gammaShape", "freqParameter")) {
      x <- replace_once(x, sprintf('            <log idref="%s.s:infB_HA"/>', p),
                        paste(sprintf('            <log idref="%s.s:infB_HA_codon%d"/>', p, parts), collapse = "\n"))
    }
    x <- replace_once(x, '            <log idref="popSize.t:infB_HA"/>',
                      paste0('            <log idref="popSize.t:infB_HA"/>\n',
                             paste(sprintf('            <log idref="mutationRate.s:infB_HA_codon%d"/>', parts), collapse = "\n")))

    # nothing of the unpartitioned substitution model may be left
    if (grepl('(gammaShape|kappa|freqParameter|mutationRate)\\.s:infB_HA[^_]', x) || grepl('kappa|hky|HKY', x) ||
        grepl('treeLikelihood\\.infB_HA[^_]', x) || grepl('/>(?!\\s*-->)[ \\t]*[^\\s<]', x, perl = TRUE))
      stop("unpartitioned, HKY or broken reference left in ", in_file)

    out_file <- file.path(xml_dir, paste0(ds, "_", m, "_CodonGTR_1000_rep0.xml"))
    writeLines(x, out_file)
    for (r in 1:2) file.copy(out_file, sub("_rep0.xml", paste0("_rep", r, ".xml"), out_file), overwrite = TRUE)
  }
}
