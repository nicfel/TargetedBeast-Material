# Rebuild the WNV long-run XMLs on the subsample the existing WNV results were run with.
#
# buildXmls_all_seqs.R draws its subsample from a single seeded stream, with one sample() call
# per FASTA in list.files() order. sars_all.fasta used to sort between mpxv_all and wnv_all and
# consumed a draw; once it was removed from fasta/, WNV started receiving the draw that SARS
# used to get, so the regenerated wnv_all_*_1000_*.xml no longer match trees_long/wnv_all_*.trees
# (340 of 1000 taxa differ). The four datasets that sort before sars_all are unaffected.
#
# Rather than restore sars_all.fasta to reproduce the stream, we take the taxon set straight
# from the translate block of the combined Targeted tree file, which is the definitive record of
# what was actually run, and refill the templates with it. Sequences come from fasta/wnv_all.fasta,
# which still contains all 1000.

rm(list = ls())

this.dir <- dirname(parent.frame(2)$ofile)
setwd(this.dir)

library(Biostrings)

fasta_dir    <- "fasta/"
xml_dir      <- "xmls_long/"
template_dir <- "Template/"
trees_file   <- "trees_long/wnv_all_Targeted_1000_combined.trees"

template <- c('Default', 'Targeted', 'Intervals', 'Default_LogNormal', 'Targeted_LogNormal', 'Targeted_Uniform')

# same chain length and logging frequency buildXmls_all_seqs.R uses for the 1000-taxon runs
cl <- 10 * 10^5 * 10
ll <- 1 * 10^3 * 5

# taxon names from the NEXUS translate block
taxa_from_trees <- function(f) {
  lines <- readLines(f, warn = FALSE)
  start <- grep("^\\s*translate", lines, ignore.case = TRUE)[1]
  if (is.na(start)) stop("no translate block in ", f)
  end <- start + which(grepl(";\\s*$", lines[(start + 1):length(lines)]))[1]
  tok <- trimws(lines[(start + 1):end])
  tok <- sub("[,;]\\s*$", "", tok)
  tok <- sub("^[0-9]+\\s+", "", tok)
  tok[nzchar(tok)]   # the ";" closing the block sits on its own line
}

taxa  <- taxa_from_trees(trees_file)
fasta <- readDNAStringSet(file.path(fasta_dir, "wnv_all.fasta"))

missing <- setdiff(taxa, names(fasta))
if (length(missing)) stop(length(missing), " taxa not in the alignment, e.g. ", missing[1])
cat("rebuilding wnv_all on", length(taxa), "taxa from", trees_file, "\n")

indices <- match(taxa, names(fasta))

for (tmpl in template) {
  template_lines <- readLines(file.path(template_dir, paste0(tmpl, ".xml")))
  output_file <- file.path(xml_dir, paste0("wnv_all_", tmpl, "_", length(indices), "_rep0.xml"))
  output_lines <- character(0)

  for (line in template_lines) {
    if (grepl("insert_sequences", line)) {
      for (idx in indices) {
        seq <- fasta[idx]
        output_lines <- c(output_lines, paste0("\t<sequence id=\"seq_", names(seq), "\" spec=\"Sequence\" taxon=\"", names(seq), "\" totalcount=\"4\" value=\"", as.character(seq), "\"/>\n"))
      }
    } else if (grepl("insert_chain_length", line)) {
      output_lines <- c(output_lines, sub("insert_chain_length", as.character(cl), line))
    } else if (grepl("insert_logEvery", line)) {
      output_lines <- c(output_lines, sub("insert_logEvery", as.character(ll), line))
    } else {
      output_lines <- c(output_lines, line)
    }
  }

  writeLines(output_lines, output_file)
  file.copy(output_file, sub("_rep0.xml", "_rep1.xml", output_file), overwrite = TRUE)
  file.copy(output_file, sub("_rep0.xml", "_rep2.xml", output_file), overwrite = TRUE)
  cat("  wrote", output_file, "and reps 1-2\n")
}
