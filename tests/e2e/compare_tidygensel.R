#!/usr/bin/env Rscript
# End-to-end comparison of gensel with tidygensel on the same data.
#
# The haplotypes are written as VCF files (phased with '|', and unphased
# with '/'), with a genetic map in selscan's format and a populations file;
# gensel is run on them and tidygensel (loci_ihs(), loci_nsl(),
# loci_ihh12(), loci_xpehh(), loci_xpnsl()) on a phased gen_tibble built
# from the same haplotypes with gen_tibble(phased = TRUE). Every locus is compared
# (gensel --all-loci): statuses, frequencies, integrals, scores and
# standardised scores; then the default output (scored loci only).
#
# Usage:
#   Rscript compare_tidygensel.R <gensel binary> <work dir> [<inputs.rds>]
#
# Datasets: tidygensel's example data (2 populations x 62 individuals, 2000
# loci) and, if <inputs.rds> is given, selscan's example data as prepared by
# tidygensel's data-raw/selscan/prepare_inputs.R (one population of 25
# individuals x 8324 loci; two populations of 62 individuals x 12920 loci).
# Each dataset is split into two chromosomes, so that the standardisation
# over several chromosomes is tested too.
#
# Needs the R packages tidygensel and tidypopgen (set R_LIBS if they are in
# a private library). Exits with status 1 if any comparison fails.

suppressPackageStartupMessages({
  library(tidygensel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("usage: compare_tidygensel.R <gensel> <work dir> [<inputs.rds>]")
}
gensel <- normalizePath(args[1])
work <- args[2]
inputs <- if (length(args) >= 3 && nzchar(args[3])) args[3] else NA
dir.create(work, recursive = TRUE, showWarnings = FALSE)
work <- normalizePath(work)

tol <- 1e-8 # relative tolerance (gensel writes 10 significant digits)
n_fail <- 0
n_ok <- 0
report <- function(ok, label, detail = "") {
  if (ok) {
    n_ok <<- n_ok + 1
    cat("[ ok ] ", label, "\n", sep = "")
  } else {
    n_fail <<- n_fail + 1
    cat("[FAIL] ", label, ": ", detail, "\n", sep = "")
  }
}

## data sets ----------------------------------------------------------------

# a dataset: haplotypes (two rows per individual), individuals (id,
# population) and loci (chromosome, name, position, gpos)
split_chromosomes <- function(loci) {
  n <- nrow(loci)
  half <- n %/% 2
  loci$chromosome <- rep(c("1", "2"), c(half, n - half))
  loci
}

datasets <- list()
ex <- readRDS(system.file("extdata", "example_phased.rds",
  package = "tidygensel"
))
h <- matrix(as.integer(ex$haplotypes), nrow = nrow(ex$haplotypes))
datasets$example <- list(
  h = h,
  indiv = data.frame(
    id = ex$indiv_meta$id,
    population = ex$indiv_meta$population
  ),
  loci = split_chromosomes(data.frame(
    name = ex$loci$name, position = ex$loci$position,
    gpos = ex$loci$genetic_dist
  ))
)
if (!is.na(inputs)) {
  inp <- readRDS(inputs)
  n1 <- nrow(inp$pop$h) / 2
  datasets$selscan_pop <- list(
    h = unname(inp$pop$h),
    indiv = data.frame(id = paste0("i", seq_len(n1)), population = "pop"),
    loci = split_chromosomes(data.frame(
      name = inp$pop$map$id, position = inp$pop$map$pos,
      gpos = inp$pop$map$gpos
    ))
  )
  na <- nrow(inp$xp$h1) / 2
  nb <- nrow(inp$xp$h2) / 2
  datasets$selscan_xp <- list(
    h = unname(rbind(inp$xp$h1, inp$xp$h2)),
    indiv = data.frame(
      id = c(paste0("a", seq_len(na)), paste0("b", seq_len(nb))),
      population = rep(c("p1", "p2"), c(na, nb))
    ),
    loci = split_chromosomes(data.frame(
      name = inp$xp$map$id, position = inp$xp$map$pos,
      gpos = inp$xp$map$gpos
    ))
  )
}

## input files ----------------------------------------------------------------

write_vcf <- function(h, ids, loci, file, sep) {
  n_ind <- nrow(h) / 2
  h1 <- h[seq(1, by = 2, length.out = n_ind), , drop = FALSE]
  h2 <- h[seq(2, by = 2, length.out = n_ind), , drop = FALSE]
  gt <- matrix(paste0(h1, sep, h2), nrow = n_ind)
  fixed <- paste(loci$chromosome, loci$position, loci$name, "A", "T", ".",
    "PASS", ".", "GT",
    sep = "\t"
  )
  body <- paste(fixed, apply(gt, 2, paste, collapse = "\t"), sep = "\t")
  con <- if (grepl("\\.gz$", file)) gzfile(file, "w") else file(file, "w")
  writeLines(c(
    "##fileformat=VCFv4.2",
    paste(c(
      "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
      "FORMAT", ids
    ), collapse = "\t"),
    body
  ), con)
  close(con)
}

prepare <- function(name, ds) {
  dir <- file.path(work, name)
  dir.create(dir, showWarnings = FALSE)
  f <- list(
    dir = dir,
    phased = file.path(dir, "phased.vcf.gz"),
    unphased = file.path(dir, "unphased.vcf"),
    map = file.path(dir, "genetic.map"),
    pops = file.path(dir, "pops.txt")
  )
  write_vcf(ds$h, ds$indiv$id, ds$loci, f$phased, "|")
  write_vcf(ds$h, ds$indiv$id, ds$loci, f$unphased, "/")
  write.table(
    data.frame(ds$loci$chromosome, ds$loci$name, ds$loci$gpos,
      ds$loci$position),
    f$map,
    sep = " ", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
  write.table(ds$indiv[, c("id", "population")], f$pops,
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
  pops <- unique(ds$indiv$population)
  if (length(pops) == 2) {
    # one VCF file per population, for --vcf-ref
    for (k in 1:2) {
      ind <- which(ds$indiv$population == pops[k])
      rows <- as.vector(rbind(2 * ind - 1, 2 * ind))
      f[[paste0("pop", k)]] <- file.path(dir, paste0("pop", k, ".vcf"))
      write_vcf(ds$h[rows, , drop = FALSE], ds$indiv$id[ind], ds$loci,
        f[[paste0("pop", k)]], "|"
      )
    }
  }
  # the gen_tibble for tidygensel
  loci <- data.frame(
    name = ds$loci$name, chromosome = ds$loci$chromosome,
    position = ds$loci$position, genetic_dist = ds$loci$gpos,
    allele_ref = "A", allele_alt = "T"
  )
  f$x <- tidypopgen::gen_tibble(ds$h,
    indiv_meta = ds$indiv, loci = loci, phased = TRUE, quiet = TRUE
  )
  f$pops_names <- pops
  f
}

## comparison -------------------------------------------------------------------

run_gensel <- function(args, out) {
  res <- system2(gensel, c(args, "--out", out, "--quiet"),
    stdout = TRUE, stderr = TRUE
  )
  status <- attr(res, "status")
  if (!is.null(status) && status != 0) {
    stop("gensel failed: ", paste(args, collapse = " "), "\n",
      paste(res, collapse = "\n"),
      call. = FALSE
    )
  }
}

read_gensel <- function(file) {
  g <- utils::read.delim(file,
    colClasses = c(chromosome = "character", name = "character"),
    na.strings = "NA"
  )
  g
}

same_num <- function(a, b) {
  na_a <- is.na(a)
  na_b <- is.na(b)
  if (!identical(na_a, na_b)) {
    return(sprintf("NA patterns differ (%d vs %d NA)", sum(na_a), sum(na_b)))
  }
  a <- a[!na_a]
  b <- b[!na_b]
  bad <- abs(a - b) > tol * pmax(1, abs(b))
  if (any(bad)) {
    i <- which(bad)[1]
    return(sprintf(
      "%d values differ (max abs diff %.3g; first: %.12g vs %.12g)",
      sum(bad), max(abs(a - b)), a[i], b[i]
    ))
  }
  ""
}

# compare a gensel output (all loci) with a tidygensel tibble
compare_all <- function(file, tg, label) {
  g <- read_gensel(file)
  tg <- as.data.frame(tg)
  if (nrow(g) != nrow(tg)) {
    return(report(FALSE, label, sprintf("%d rows vs %d", nrow(g), nrow(tg))))
  }
  msg <- character(0)
  if (!identical(g$name, as.character(tg$name)) ||
    !identical(g$chromosome, as.character(tg$chromosome)) ||
    !all(g$position == tg$position)) {
    msg <- c(msg, "loci differ")
  }
  if (!identical(g$status, as.character(tg$status))) {
    tab <- table(gensel = g$status, tidygensel = tg$status)
    msg <- c(msg, paste0(
      "statuses differ: ",
      paste(capture.output(print(tab)), collapse = " | ")
    ))
  }
  cols <- setdiff(names(g), c("chromosome", "name", "position", "status"))
  missing_cols <- setdiff(cols, names(tg))
  if (length(missing_cols) > 0) {
    msg <- c(msg, paste("columns not in tidygensel:", paste(missing_cols,
      collapse = ", "
    )))
  }
  # the same columns, in the same order (tidygensel's)
  if (!identical(names(g), setdiff(names(tg), "group"))) {
    msg <- c(msg, paste(
      "different columns:", paste(names(g), collapse = ","), "vs",
      paste(setdiff(names(tg), "group"), collapse = ",")
    ))
  }
  for (col in intersect(cols, names(tg))) {
    d <- same_num(g[[col]], tg[[col]])
    if (nzchar(d)) msg <- c(msg, paste0(col, ": ", d))
  }
  n_scored <- sum(tg$status == "ok")
  report(length(msg) == 0, sprintf("%s (%d loci, %d scored)", label,
    nrow(tg), n_scored), paste(msg, collapse = "; "))
}

# compare the default output (scored loci only) with the scored loci of
# tidygensel
compare_scored <- function(file, tg, label) {
  g <- read_gensel(file)
  tg <- as.data.frame(tg)
  tg <- tg[tg$status == "ok", , drop = FALSE]
  ok <- nrow(g) == nrow(tg) && identical(g$name, as.character(tg$name)) &&
    all(g$status == "ok")
  d <- ""
  if (ok) {
    std <- grep("_std$", names(g), value = TRUE)
    d <- same_num(g[[std]], tg[[std]])
    ok <- !nzchar(d)
  } else {
    d <- sprintf("%d scored rows vs %d", nrow(g), nrow(tg))
  }
  report(ok, paste(label, "[scored loci only]"), d)
}

# run a case: gensel with `args` (on input `vcf`), tidygensel with `tg_fun`
# (a function of the gen_tibble, grouped if `grouped`); `stat` is the
# subcommand; `pops` the populations of the outputs of single-population
# statistics with --pops (NULL otherwise)
run_case <- function(f, label, stat, args, tg_fun, pops = NULL) {
  out <- file.path(f$dir, gsub("[^A-Za-z0-9]+", "_", label))
  t0 <- Sys.time()
  run_gensel(c(stat, args, "--all-loci"), out)
  run_gensel(c(stat, args), paste0(out, "_scored"))
  tg <- tg_fun(f$x)
  if (is.null(pops)) {
    compare_all(paste0(out, ".", stat, ".tsv"), tg, label)
    compare_scored(paste0(out, "_scored.", stat, ".tsv"), tg, label)
  } else {
    for (p in pops) {
      tgp <- tg[tg$group == p, , drop = FALSE]
      compare_all(paste0(out, ".", p, ".", stat, ".tsv"), tgp,
        paste0(label, " [", p, "]"))
      compare_scored(paste0(out, "_scored.", p, ".", stat, ".tsv"), tgp,
        paste0(label, " [", p, "]"))
    }
  }
  invisible(out)
}

## cases ------------------------------------------------------------------------

grouped <- function(x) dplyr::group_by(x, population)

for (dname in names(datasets)) {
  cat("== dataset", dname, "\n")
  f <- prepare(dname, datasets[[dname]])
  two_pops <- length(f$pops_names) == 2
  # single-population statistics: per population (with --pops) if there are
  # several, otherwise on all samples
  if (two_pops) {
    sp_args <- c("--pops", f$pops)
    tg_x <- grouped
    pops <- f$pops_names
  } else {
    sp_args <- character(0)
    tg_x <- identity
    pops <- NULL
  }
  vcf <- c("--vcf", f$phased)
  map <- c("--map", f$map)
  run_case(f, paste(dname, "ihs"), "ihs", c(vcf, map, sp_args),
    function(x) loci_ihs(tg_x(x)), pops)
  run_case(f, paste(dname, "nsl"), "nsl", c(vcf, sp_args),
    function(x) loci_nsl(tg_x(x)), pops)
  run_case(f, paste(dname, "ihh12"), "ihh12", c(vcf, map, sp_args),
    function(x) loci_ihh12(tg_x(x)), pops)
  # unphased statistics: from a VCF with '/' and with --unphased
  run_case(f, paste(dname, "ihs unphased"), "ihs",
    c("--vcf", f$unphased, map, sp_args),
    function(x) loci_ihs(tg_x(x), phased = FALSE), pops)
  run_case(f, paste(dname, "nsl --unphased"), "nsl",
    c(vcf, "--unphased", sp_args),
    function(x) loci_nsl(tg_x(x), phased = FALSE), pops)
  # other parameters
  run_case(f, paste(dname, "ihs pmap trunc-ok alt maf"), "ihs",
    c(vcf, "--pmap", "--trunc-ok", "--alt", "--maf", "0.1", "--bins", "20",
      sp_args),
    function(x) {
      loci_ihs(tg_x(x),
        map = "physical", trunc_ok = TRUE, alt = TRUE,
        maf = 0.1, n_bins = 20
      )
    }, pops)
  run_case(f, paste(dname, "nsl keep-low-freq max-extend"), "nsl",
    c(vcf, "--keep-low-freq", "--max-extend", "30", "--max-gap", "5000",
      sp_args),
    function(x) {
      loci_nsl(tg_x(x), keep_low_freq = TRUE, max_extend = 30,
        max_gap = 5000)
    }, pops)
  run_case(f, paste(dname, "ihs unphased cutoff gap-scale"), "ihs",
    c("--vcf", f$unphased, map, "--cutoff", "0.1", "--gap-scale", "500",
      "--max-extend", "50000", sp_args),
    function(x) {
      loci_ihs(tg_x(x), phased = FALSE, cutoff = 0.1, gap_scale = 500,
        max_extend = 50000)
    }, pops)
  if (two_pops) {
    pa <- f$pops_names[1]
    pb <- f$pops_names[2]
    xp_args <- c("--pops", f$pops, "--pop-a", pa, "--pop-b", pb)
    run_case(f, paste(dname, "xpehh"), "xpehh", c(vcf, map, xp_args),
      function(x) loci_xpehh(grouped(x), pop_a = pa, pop_b = pb))
    run_case(f, paste(dname, "xpnsl"), "xpnsl", c(vcf, xp_args),
      function(x) loci_xpnsl(grouped(x), pop_a = pa, pop_b = pb))
    # B against A, from two files
    run_case(f, paste(dname, "xpehh two files"), "xpehh",
      c("--vcf", f$pop2, "--vcf-ref", f$pop1, map),
      function(x) loci_xpehh(grouped(x), pop_a = pb, pop_b = pa))
    run_case(f, paste(dname, "xpehh unphased"), "xpehh",
      c("--vcf", f$unphased, map, xp_args),
      function(x) loci_xpehh(grouped(x), pop_a = pa, pop_b = pb,
        phased = FALSE))
    run_case(f, paste(dname, "xpnsl --unphased trunc-ok alt"), "xpnsl",
      c(vcf, "--unphased", "--trunc-ok", "--alt", xp_args),
      function(x) loci_xpnsl(grouped(x), pop_a = pa, pop_b = pb,
        phased = FALSE, trunc_ok = TRUE, alt = TRUE))
    run_case(f, paste(dname, "xpehh pmap cutoff max-extend"), "xpehh",
      c(vcf, "--pmap", "--cutoff", "0.2", "--max-extend", "20000", xp_args),
      function(x) loci_xpehh(grouped(x), pop_a = pa, pop_b = pb,
        map = "physical", cutoff = 0.2, max_extend = 20000))
  }
  # threads: the same output with one thread and with several threads and
  # small chunks
  out1 <- file.path(f$dir, "threads1")
  out2 <- file.path(f$dir, "threads3")
  stat <- if (two_pops) "xpnsl" else "ihs"
  a <- if (two_pops) c(vcf, "--pops", f$pops) else c(vcf, map)
  run_gensel(c(stat, a, "--all-loci"), out1)
  run_gensel(c(stat, a, "--all-loci", "--threads", "3", "--min-chunk",
    "100"), out2)
  same <- identical(
    readLines(paste0(out1, ".", stat, ".tsv")),
    readLines(paste0(out2, ".", stat, ".tsv"))
  )
  report(same, paste(dname, stat, "1 thread vs 3 threads and chunks"))
}

cat(sprintf("\n%d comparisons, %d failed\n", n_ok + n_fail, n_fail))
quit(status = if (n_fail > 0) 1 else 0)
