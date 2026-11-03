#!/usr/bin/env Rscript
# Build the regression test data of gensel from tidygensel's example data
# (the first 2000 loci of the two-population example of selscan, 62
# individuals per population; GPL-3), split into two chromosomes:
#   example.vcf.gz   phased genotypes
#   example.map.gz   genetic map (selscan format)
#   example.pops     populations (pop1, pop2)
#   expected/*.tsv.gz  results of tidygensel for all loci, in gensel's format
# The tests in ../CMakeLists.txt run gensel with --all-loci on these files
# and compare its outputs with expected/ (tests/compare_tsv.cpp).
#
# Usage (from this directory): Rscript make_expected.R
# Needs the R packages tidygensel and tidypopgen.
suppressPackageStartupMessages(library(tidygensel))

ex <- readRDS(system.file("extdata", "example_phased.rds",
  package = "tidygensel"
))
h <- matrix(as.integer(ex$haplotypes), nrow = nrow(ex$haplotypes))
n_loci <- ncol(h)
loci <- data.frame(
  name = ex$loci$name,
  chromosome = rep(c("1", "2"), c(n_loci %/% 2, n_loci - n_loci %/% 2)),
  position = ex$loci$position,
  genetic_dist = ex$loci$genetic_dist,
  allele_ref = "A", allele_alt = "T"
)
indiv <- data.frame(id = ex$indiv_meta$id, population = ex$indiv_meta$population)

# VCF
n_ind <- nrow(h) / 2
h1 <- h[seq(1, by = 2, length.out = n_ind), ]
h2 <- h[seq(2, by = 2, length.out = n_ind), ]
gt <- matrix(paste0(h1, "|", h2), nrow = n_ind)
fixed <- paste(loci$chromosome, loci$position, loci$name, "A", "T", ".",
  "PASS", ".", "GT",
  sep = "\t"
)
con <- gzfile("example.vcf.gz", "w")
writeLines(c(
  "##fileformat=VCFv4.2",
  "##source=tidygensel example data (selscan example, GPL-3)",
  paste(c(
    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
    "FORMAT", indiv$id
  ), collapse = "\t"),
  paste(fixed, apply(gt, 2, paste, collapse = "\t"), sep = "\t")
), con)
close(con)
con <- gzfile("example.map.gz", "w")
write.table(
  data.frame(loci$chromosome, loci$name, loci$genetic_dist, loci$position),
  con,
  sep = " ", quote = FALSE, row.names = FALSE, col.names = FALSE
)
close(con)
write.table(indiv, "example.pops",
  sep = "\t", quote = FALSE, row.names = FALSE,
  col.names = FALSE
)

# tidygensel results
x <- gen_tibble_phased(h, indiv_meta = indiv, loci = loci, quiet = TRUE)
xg <- dplyr::group_by(x, population)
dir.create("expected", showWarnings = FALSE)
write_result <- function(tg, file) {
  tg <- as.data.frame(tg)
  tg$group <- NULL
  first <- c("chromosome", "name", "position")
  tg <- tg[, c(first, setdiff(names(tg), c(first, "status")), "status")]
  for (j in seq_along(tg)) {
    if (is.double(tg[[j]])) {
      v <- sprintf("%.15g", tg[[j]])
      v[is.na(tg[[j]])] <- "NA"
      tg[[j]] <- v
    }
  }
  con <- gzfile(file.path("expected", paste0(file, ".gz")), "w")
  write.table(tg, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)
}
by_pop <- function(tg, stat) {
  for (p in unique(tg$group)) {
    write_result(tg[tg$group == p, ], paste0(p, ".", stat, ".tsv"))
  }
}
by_pop(loci_ihs(xg), "ihs")
# physical map (selscan --pmap: positions in Mb), with other parameters
by_pop(
  loci_ihs(xg, map = "physical", maf = 0.1, trunc_ok = TRUE, alt = TRUE,
    n_bins = 20),
  "ihs_pmap"
)
by_pop(loci_nsl(xg, phased = FALSE), "nsl_unphased")
by_pop(loci_ihh12(xg), "ihh12")
write_result(loci_xpehh(xg, pop_a = "pop1", pop_b = "pop2"), "xpehh.tsv")
write_result(
  loci_xpnsl(xg, pop_a = "pop1", pop_b = "pop2", phased = FALSE),
  "xpnsl_unphased.tsv"
)
cat("tidygensel", as.character(utils::packageVersion("tidygensel")), "\n")
