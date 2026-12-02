# Builds BEAST X (HMC on node heights + clock rate) counterparts of the BEAST2
# Intervals XMLs. Sequences, chain length and logging interval are copied from
# each xmls/*_Intervals_*.xml so both analyses run on the identical subsample.

# Clear workspace
rm(list=ls())

# Set the directory to the directory of the file
this.dir <- dirname(parent.frame(2)$ofile)
setwd(this.dir)

in_dir <- "xmls/"
xml_dir <- "xmls_beastx/"
templates <- c(HMC = "Template/HMC_beastx.xml", HMCcosc = "Template/HMCcosc_beastx.xml")

# node-height HMC operator weight (Ji et al. 2023 use 1); each call runs nSteps=4 leapfrog steps
hmc_weight <- 1

dir.create(xml_dir, showWarnings = FALSE)

# yyyy-mm-dd to decimal year
decimal_date <- function(d) {
  d <- as.Date(d)
  y <- as.numeric(format(d, "%Y"))
  days_in_year <- as.numeric(as.Date(paste0(y + 1, "-01-01")) - as.Date(paste0(y, "-01-01")))
  y + (as.numeric(format(d, "%j")) - 1) / days_in_year
}


intervals_files <- list.files(in_dir, pattern = "_Intervals_[0-9]+\\.xml$", full.names = TRUE)

for (in_file in intervals_files) {
  print(in_file)
  lines <- readLines(in_file)

  seq_lines <- lines[grepl("<sequence ", lines)]
  taxa <- sub('.*taxon="([^"]*)".*', "\\1", seq_lines)
  seqs <- sub('.*value="([^"]*)".*', "\\1", seq_lines)
  chain_length <- format(as.numeric(sub('.*chainLength="([^"]+)".*', "\\1", lines[grepl("chainLength=", lines)][1])),
                         scientific = FALSE)
  log_every <- sub('.*logEvery="([0-9]+)".*', "\\1", lines[grepl('id="tracelog"', lines)][1])

  dates <- decimal_date(sub(".*\\|", "", taxa))

  taxa_xml <- paste0("\t\t<taxon id=\"", taxa, "\">\n\t\t\t<date value=\"", sprintf("%.8f", dates),
                     "\" direction=\"forwards\" units=\"years\"/>\n\t\t</taxon>")
  aln_xml <- paste0("\t\t<sequence>\n\t\t\t<taxon idref=\"", taxa, "\"/>\n\t\t\t", seqs, "\n\t\t</sequence>")

  # one reference to clockRate per branch (2n - 2 branches), used by the co-scaler template
  rate_xml <- rep("\t\t\t\t<parameter idref=\"clockRate\"/>", 2 * length(taxa) - 2)

  for (tmpl in names(templates)) {
    template_lines <- readLines(templates[[tmpl]])
    fname <- sub("_Intervals_", paste0("_", tmpl, "_"), tools::file_path_sans_ext(basename(in_file)))
    output_file <- file.path(xml_dir, paste0(fname, ".xml"))

    output_lines <- character(0)
    for (line in template_lines) {
      if (grepl("insert_taxa", line)) {
        output_lines <- c(output_lines, taxa_xml)
      } else if (grepl("insert_alignment", line)) {
        output_lines <- c(output_lines, aln_xml)
      } else if (grepl("insert_rate_refs", line)) {
        output_lines <- c(output_lines, rate_xml)
      } else {
        line <- sub("insert_chain_length", chain_length, line)
        line <- sub("insert_logEvery", log_every, line)
        line <- sub("insert_hmcWeight", hmc_weight, line)
        line <- sub("insert_filebase", fname, line)
        output_lines <- c(output_lines, line)
      }
    }

    writeLines(output_lines, output_file)
  }

  # Intervals copy for the comparison: identical except it starts from a random coalescent
  # tree (popSize 0.3, as the BEAST X starting tree) instead of UPGMA
  init_start <- grep("<init spec='targetedbeast.init.ensureNoZeroEdgeLength'", lines, fixed = TRUE)
  random_init <- c("\t\t<init id=\"RandomTree.t:infB_HA\" spec=\"RandomTree\" estimate=\"false\" initial=\"@Tree.t:infB_HA\" taxa=\"@infB_HA\">",
                   "\t\t\t<populationModel id=\"ConstantPopulation0.t:infB_HA\" spec=\"ConstantPopulation\">",
                   "\t\t\t\t<parameter id=\"randomPopSize.t:infB_HA\" spec=\"parameter.RealParameter\" name=\"popSize\">0.3</parameter>",
                   "\t\t\t</populationModel>",
                   "\t\t</init>")
  intervals_lines <- c(lines[seq_len(init_start - 1)], random_init, lines[(init_start + 2):length(lines)])
  writeLines(intervals_lines, file.path(xml_dir, basename(in_file)))

  # same random start for the Targeted XML built from the same subsample
  targeted_file <- sub("_Intervals_", "_Targeted_", in_file)
  if (file.exists(targeted_file)) {
    t_lines <- readLines(targeted_file)
    t_start <- grep("<init spec='targetedbeast.init.ensureNoZeroEdgeLength'", t_lines, fixed = TRUE)
    t_lines <- c(t_lines[seq_len(t_start - 1)], random_init, t_lines[(t_start + 2):length(t_lines)])
    writeLines(t_lines, file.path(xml_dir, basename(targeted_file)))
  }
}
