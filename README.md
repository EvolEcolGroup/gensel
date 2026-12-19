# gensel

`gensel` computes haplotype-based statistics to detect positive selection
(iHS, nSL, iHH12, XP-EHH and XP-nSL) directly from VCF files, for phased
haplotypes and for unphased genotypes (multilocus genotypes, as in selscan
2.0).

## Download

Ready-to-run programs of the latest release, **gensel 0.1.4** (no
compilation needed):

| system | download |
|--------|----------|
| Linux, x86-64 (any distribution) | [gensel-0.1.4-linux-x86_64.tar.gz](https://github.com/EvolEcolGroup/gensel/releases/download/v0.1.4/gensel-0.1.4-linux-x86_64.tar.gz) |
| Linux, 64-bit ARM | [gensel-0.1.4-linux-arm64.tar.gz](https://github.com/EvolEcolGroup/gensel/releases/download/v0.1.4/gensel-0.1.4-linux-arm64.tar.gz) |
| macOS 13.3 or later, Apple Silicon | [gensel-0.1.4-macos-arm64.tar.gz](https://github.com/EvolEcolGroup/gensel/releases/download/v0.1.4/gensel-0.1.4-macos-arm64.tar.gz) |
| macOS 13.3 or later, Intel | [gensel-0.1.4-macos-x86_64.tar.gz](https://github.com/EvolEcolGroup/gensel/releases/download/v0.1.4/gensel-0.1.4-macos-x86_64.tar.gz) |
| Windows 10 or later, x86-64 | [gensel-0.1.4-windows-x86_64.zip](https://github.com/EvolEcolGroup/gensel/releases/download/v0.1.4/gensel-0.1.4-windows-x86_64.zip) |

Checksums, release notes and earlier versions are on the
[releases page](https://github.com/EvolEcolGroup/gensel/releases); how to
install the program, or build it from source, is in
[Installation](#installation).

The statistics follow the definitions and conventions of
[selscan](https://github.com/szpiech/selscan) (Szpiech & Hernandez 2014;
Szpiech 2024; Rahman, Smith & Szpiech 2026), but are computed differently:
each chromosome is swept once in each direction with a positional
Burrows-Wheeler transform, so that the cost of a scan is linear in the
number of haplotypes and loci and does not depend on how far EHH extends
from each core.

A full description of the algorithm and implementation is found in
[Han & Manica (2026)](https://www.biorxiv.org/content/10.64898/2026.12.15.774234v1).

`gensel` is the command line front end of
[tidygensel](https://github.com/EvolEcolGroup/tidygensel), the R package
that computes the same statistics on the `gen_tibble` objects of
[tidypopgen](https://github.com/EvolEcolGroup/tidypopgen). Both compile
the same C++ code, which lives in tidygensel (free of any R dependency) and
is included here as a git submodule: the kernel (`src/ehh_core.cpp`: the
sweeps and the integrals of EHH) and the results layer around it
(`src/ehh_results.cpp`: the choice of retained and core loci, the
parameters of each statistic, the formulas of the scores, how the statuses
of the two directions are combined, and the standardisation; see
tidygensel's `dev_notes/implementation.md`, section 3). What each program writes
on its own is its interface: here, the reading of VCF files, the options
and their defaults, the output files and the log. The regression tests
compare `gensel`'s output with `tidygensel`'s on the same data, locus by
locus: they check what is not shared, and that the submodule is at the
version of tidygensel that made the expected results.

## Installation

### Precompiled binaries

Each [release](https://github.com/EvolEcolGroup/gensel/releases/latest)
has ready-to-run binaries, built and tested by GitHub Actions:

| file | system |
|------|--------|
| `gensel-<version>-linux-x86_64.tar.gz` | Linux, x86-64 (static: any distribution) |
| `gensel-<version>-linux-arm64.tar.gz` | Linux, 64-bit ARM (static) |
| `gensel-<version>-macos-arm64.tar.gz` | macOS 13.3 or later, Apple Silicon |
| `gensel-<version>-macos-x86_64.tar.gz` | macOS 13.3 or later, Intel |
| `gensel-<version>-windows-x86_64.zip` | Windows 10 or later, x86-64 |

Unpack the archive and put `gensel` (`gensel.exe` on Windows) somewhere on
your `PATH`, e.g.:

```sh
tar -xzf gensel-0.1.4-linux-x86_64.tar.gz
cp gensel-0.1.4-linux-x86_64/gensel ~/.local/bin/
gensel --version
```

All of them run on several threads (OpenMP). On macOS, a file downloaded
with a web browser is blocked until it is cleared:
`xattr -d com.apple.quarantine gensel` (not needed for files downloaded
with `curl`). `gensel-<version>-SHA256SUMS.txt` has the checksums of the
archives.

### From source

`gensel` needs a C and C++17 compiler, CMake (3.17 or later), zlib and,
optionally, OpenMP (for `--threads`). libdeflate 1.27, which decompresses
bgzipped files several times as fast as zlib, is included as a git
submodule (`external/libdeflate`).

```sh
git clone --recurse-submodules https://github.com/EvolEcolGroup/gensel.git
cd gensel
cmake -S . -B build
cmake --build build -j4
# optional
ctest --test-dir build
cmake --install build --prefix ~/.local   # installs bin/gensel
```

If the repository was cloned without `--recurse-submodules`, run
`git submodule update --init` first: the kernel and the results layer are
compiled from `external/tidygensel/src/ehh_core.cpp` and `ehh_results.cpp`
(without `external/libdeflate`, gensel uses the system's libdeflate if it
finds it, else zlib; the first line of the log says which).

On macOS, Apple's compiler has no OpenMP: install Homebrew's libomp
(`brew install libomp`) and add
`-DOpenMP_ROOT=$(brew --prefix libomp)` to `cmake -S . -B build`. On
Windows, build in the UCRT64 shell of [MSYS2](https://www.msys2.org)
(`pacman -S mingw-w64-ucrt-x86_64-{gcc,libgomp,cmake,ninja,zlib} git`).

Useful options of `cmake -S . -B build`:

| option | meaning |
|--------|---------|
| `-DCMAKE_BUILD_TYPE=Release` | the default (`-O2`); `RelWithDebInfo` or `Debug` for debugging |
| `-DGENSEL_CORE_DIR=<dir>` | use the shared code (`ehh_core.*` and `ehh_results.*`) of another directory (e.g. the `src` of a working copy of tidygensel) |
| `-DGENSEL_LIBDEFLATE=OFF` | decompress with zlib instead of libdeflate |
| `-DGENSEL_JCC_MITIGATION=OFF` | do not pass `-Wa,-mbranches-within-32B-boundaries` to the assembler (on by default on x86-64 when supported: it avoids slowdowns of the kernel's hot loops on Intel CPUs affected by the JCC erratum) |
| `-DGENSEL_E2E_TESTS=ON` | also compare with tidygensel through R (see [Tests](#tests)) |

## Usage

```
gensel <statistic> [options]
```

where `<statistic>` is one of `ihs`, `nsl`, `ihh12`, `xpehh` and `xpnsl`,
or several of them separated by commas (`ihs,nsl,ihh12`; see
[Several statistics in one run](#several-statistics-in-one-run)), and
`gensel <statistic> --help` gives the options of each.

```sh
# iHS, with a genetic map, for each population of a sample file
gensel ihs --vcf chr2.vcf.gz --map chr2.map --pops populations.txt \
  --out results/chr2

# nSL (no genetic map needed), 4 threads, only one population
gensel nsl --vcf chr2.vcf.gz --pops populations.txt --pop CEU --threads 4 \
  --out results/chr2

# XP-EHH of pop1 against pop2, from one VCF and a sample file
gensel xpehh --vcf chr2.vcf.gz --map chr2.map --pops populations.txt \
  --pop-a pop1 --pop-b pop2 --out results/chr2

# XP-nSL from two VCF files with the same sites (all samples of each file)
gensel xpnsl --vcf pop1.vcf.gz --vcf-ref pop2.vcf.gz --out results/chr2

# iHH12 (phased data only), physical distances instead of a genetic map
gensel ihh12 --vcf chr2.vcf.gz --pmap --out results/chr2

# iHS, nSL and iHH12 in one run, nSL extended up to 200 loci
gensel ihs,nsl,ihh12 --vcf chr2.vcf.gz --map chr2.map --pops populations.txt \
  --max-extend-nsl 200 --threads 4 --out results/chr2

# iHS in every population, and XP-EHH of pop1 against pop2, in one run
gensel ihs,xpehh --vcf chr2.vcf.gz --map chr2.map --pops populations.txt \
  --pop-a pop1 --pop-b pop2 --threads 4 --out results/chr2

# iHS with two minimum allele frequencies, in one run
# (results/chr2.<pop>.ihs.tsv and results/chr2.<pop>.ihs_maf0.01.tsv)
gensel ihs,ihs:maf=0.01 --vcf chr2.vcf.gz --map chr2.map \
  --pops populations.txt --out results/chr2

# iHS and nSL for each set of parameters of a JSON file (selscan's
# --multi-param): results/chr2.pconfig0.*, results/chr2.pconfig1.*, ...
gensel ihs,nsl --vcf chr2.vcf.gz --map chr2.map --pops populations.txt \
  --multi-param params.json --out results/chr2
```

### Several statistics in one run

A comma-separated list of statistics (`gensel ihs,nsl,ihh12`) computes them
all in one run, which is faster than one run per statistic: the VCF is read
once, and the statistics of each kind (single-population: `ihs`, `nsl`,
`ihh12`; cross-population: `xpehh`, `xpnsl`) share one pass over each
chromosome (the positional Burrows-Wheeler transform, the larger part of
the work), while each statistic scores the cores itself.

- Each statistic writes the files of its own run (`.tsv` and `.log`; see
  [Output](#output)), with the same results.
- An option applies to every statistic of the list that takes it, as in a
  combined run of selscan: one `--cutoff` (not used by nSL), one `--maf`
  and `--keep-low-freq` (single-population statistics only), and
  `--max-extend` in bp for `ihs`, `ihh12` and `xpehh`, while the new
  `--max-extend-nsl` gives the extension of `nsl` and `xpnsl` in loci
  (default 100). In a run of only `nsl` and `xpnsl`, `--max-extend` is in
  loci, as in a run of one of them.
- Single-population and cross-population statistics can be mixed
  (`gensel ihs,nsl,xpehh,xpnsl`): this needs `--pops`, with `--pop-a` and
  `--pop-b` (or a file with exactly two populations); `--vcf-ref` is not
  allowed. The single-population statistics are computed for the
  populations of `--pop` (default: every population of `--pops`), and the
  cross-population ones for `--pop-a` against `--pop-b`.
- `ihh12` needs phased data, so it can not be combined with `--unphased`.

### Several sets of parameters in one run

A statistic can also appear several times in one run, with different
parameters (e.g. iHS with several values of `--maf`, as a check of the
results), in two ways, which can be combined. The results are the same as
those of one run per set of parameters, but the VCF is read once, and the
statistics with the same loci (the same `maf` and `keep-low-freq` for the
single-population statistics; all of them for XP) share the pass over each
chromosome.

**Options of a statistic of the list**, after `:`, override those of the
command line for that statistic: `maf`, `keep-low-freq`, `cutoff`,
`max-extend` (in bp, or in loci for `nsl` and `xpnsl`), `gap-scale`,
`max-gap`, `trunc-ok`, `alt` (the last four as `alt` or `alt=yes`, and
`alt=no`), and `name`, the name of its output files, which by default is
the statistic followed by its options:

```sh
# iHS with maf 0.05 (the default) and 0.01, nSL with --alt and up to 200
# loci, and iHS keeping the low-frequency loci, named ihs_klf
gensel ihs,ihs:maf=0.01,nsl:alt:max-extend=200,ihs:keep-low-freq:name=ihs_klf \
  --vcf chr2.vcf.gz --map chr2.map --pops populations.txt --out results/chr2
```

writes, for each population, `results/chr2.<pop>.ihs.tsv`,
`results/chr2.<pop>.ihs_maf0.01.tsv`,
`results/chr2.<pop>.nsl_alt_max-extend200.tsv` and
`results/chr2.<pop>.ihs_klf.tsv`, each with its log
(`results/chr2.ihs_maf0.01.log`, ...). Two statistics of the list can not
have the same name: `gensel ihs,ihs` is an error.

**`--multi-param <file>`** runs the whole list for each set of parameters
of a JSON file, in the format of selscan 3.1's `--multi-param`: an object
with an array `params` of sets, each with any of `maf`, `cutoff`,
`max-extend` and `max-extend-nsl` (as the options of the same names; any
other key is an error). For example, with `params.json`

```json
{
  "params": [
    {"maf": 0.01},
    {"maf": 0.05, "cutoff": 0.1},
    {"maf": 0.1, "max-extend": 500000, "max-extend-nsl": 200}
  ]
}
```

`gensel ihs,nsl --multi-param params.json --out results/chr2 ...` writes
the outputs of the first set as `results/chr2.pconfig0.<pop>.ihs.tsv`,
`results/chr2.pconfig0.<pop>.nsl.tsv` and their logs, of the second as
`results/chr2.pconfig1.*`, and so on, as selscan does. A set takes the
values of the command line for the keys it does not give, and the options
of a statistic of the list override those of every set
(`gensel ihs,nsl:maf=0.2 --multi-param params.json` computes nSL with
`maf` 0.2 in every set).

### Input

- `--vcf` reads `.vcf` and `.vcf.gz` (or bgzipped) files with diploid
  genotypes. Only biallelic SNPs are used; other sites are skipped and
  counted in the log. The file must be sorted (loci in order within
  contiguous chromosomes), and sites at duplicated positions are an error
  unless `--skip-duplicates` is given.
- The data are **phased** only if every genotype uses `|`. Any genotype
  written with `/`, **including homozygous ones such as `0/0` or `1/1`**,
  means that the data are unphased, and the unphased statistics (selscan
  2.0) are computed; missing genotypes (`./.`, `.`) do not count. The
  phasing is decided on the first chromosome: if it is phased and a later
  chromosome has a `/` genotype, `gensel` stops rather than mixing the two.
  `--unphased` computes the unphased statistics on phased data; `ihh12`
  needs phased data. To use phased statistics on a phased file whose
  homozygous genotypes are written with `/`, rewrite them with `|` first.
- EHH statistics need **complete data**: a missing genotype at a site that
  is used is an error naming the site (as in tidygensel and selscan);
  `--skip-missing-sites` drops such sites instead.
- `--pops <file>` is a file with two columns, sample and population,
  separated by a tab or spaces. Single-population statistics are computed
  for every population in it, or for those given with `--pop` (which can be
  repeated, or take a comma-separated list), and write one output per
  population. Without `--pops`, all the samples of the VCF form one
  population. XP statistics take `--pop-a` and `--pop-b` (or the two
  populations of the file, if it has exactly two), or two VCF files with
  the same sites (`--vcf` and `--vcf-ref`).
- `--map <file>` is a genetic map in selscan's format (chromosome, locus
  name, genetic position, physical position; one row per site, matched by
  chromosome and position); `--pmap` uses physical distances instead
  (positions in Mb, as selscan: gaps and `--max-extend` are still in bp).
  nSL and XP-nSL need neither.
- Memory holds one chromosome at a time, two bits per genotype and per
  site used (sites whose minor allele frequency is below `--maf` in every
  population analysed are not stored, unless `--keep-low-freq`), plus a
  mask for each site with missing genotypes in a population that does not
  use it, plus the raw scores: about 4 GB for chromosome 1 of 1000 Genomes
  (2,504 individuals) with all its 6.2 million segregating sites.

### Output

`--out <prefix>` writes, for each statistic and each population analysed
(single-population statistics), a tab-separated file
`<prefix>[.<population>].<statistic>.tsv` with a header, and a log
`<prefix>.<statistic>.log` (with several sets of parameters, the name of
the statistic is that of its set: see
[Several sets of parameters in one run](#several-sets-of-parameters-in-one-run))
with the parameters, the numbers of sites read,
skipped, retained and scored, and the loci without a score by reason. The
columns are those of the corresponding `tidygensel` function, in the same
order:

| statistic | columns |
|-----------|---------|
| `ihs` (phased) | name, chromosome, position, freq, ihh1, ihh0, ihs, ihs_std, status |
| `ihs` (unphased) | name, chromosome, position, freq, ihh2, ihh0, ihh_not2, ihh_not0, lr2, lr0, ihs, ihs_std, status |
| `nsl` | the same, with `sl` in place of `ihh` and `nsl` in place of `ihs` |
| `ihh12` | name, chromosome, position, freq, ihh12, ihh12_std, status |
| `xpehh` | name, chromosome, position, freq_a, freq_b, ihh_a, ihh_b, xpehh, xpehh_std, status |
| `xpnsl` | the same, with `sl_a`, `sl_b`, xpnsl, xpnsl_std |

`freq` is the frequency of the alternate allele (treated as derived, as
selscan treats the allele coded 1), the unstandardised score is
`log10(ihh1 / ihh0)` (see the help pages of `tidygensel` for the unphased
and cross-population scores), and `*_std` is the standardised score: in 100
frequency bins (`--bins`) for iHS and nSL, genome-wide for iHH12, XP-EHH
and XP-nSL, as selscan's `norm`. Bins with fewer than `--min-bin-size`
scores, or whose scores are all equal, give `NA`. The standardisation uses
all the loci of the run (all chromosomes of the VCF), so a whole genome
should be analysed in one run, or the scores standardised afterwards.

Only scored loci are written; `--all-loci` writes every locus, with `NA`
scores and a `status` column saying why there is none: `not_core` (not a
core locus), `edge` (the end of the chromosome was reached before EHH
decayed), `gap` (a gap longer than `--max-gap`), `hets` (unphased data,
too many heterozygotes), `too_few` (EHH is undefined: fewer than 2
haplotypes carry an allele at the core, or, for unphased data, fewer than 2
individuals are homozygous for one of the alleles; 1 with `--alt`; for XP
statistics, a population with fewer than 2 haplotypes; see tidygensel's
`dev_notes/decisions.md`, section 10) or `zero_ihh` (an integral is zero).

### Parameters

The defaults are selscan's and tidygensel's: `--maf 0.05`, `--cutoff 0.05`,
`--max-extend 1000000` (bp; 100 loci for nSL and XP-nSL, given with
`--max-extend-nsl` in a run that also has statistics extended in bp),
`--gap-scale 20000`, `--max-gap 200000`. `--keep-low-freq`, `--trunc-ok` and `--alt`
have the same meaning as in selscan, and `--threads` sets the number of
threads. See `gensel <statistic> --help`.

With very large samples (more than about 300,000 haplotypes) the scan is
limited by the memory of the machine rather than by its processor, and can
be faster with fewer threads (e.g. `--threads 4` instead of 8): it is worth
timing a few values.

## Relationship with tidygensel and selscan

- **tidygensel** computes the same statistics in R, on `gen_tibble`
  objects, reading genotypes from tidypopgen's file-backed matrix, and adds
  EHH decay curves and window-based outlier analyses. `gensel` is for VCF
  files and for pipelines without R: the kernel and the computation of the
  scores, statuses and standardised scores are the same code, and the
  results are the same (see [Tests](#tests)). The choices where selscan's
  versions disagree, and the validation against selscan, are documented in
  tidygensel's `dev_notes/decisions.md`.
- **selscan** is the reference implementation, and `gensel` reproduces the
  results of selscan v3.1.0 wherever EHH is defined (see tidygensel's
  validation), with the same defaults and filters.
  The differences are selscan's input formats (`.hap`/`.map`, and its own
  VCF reader), its per-core algorithm (in a combined run, selscan shares
  the reading of the input, but computes each statistic in a pass of its
  own), and the statistics and analyses that
  `gensel` does not implement (`norm` against neutral simulations, window
  and gene-based summaries, EHH decay around a locus).

## Tests

`ctest --test-dir build` runs:

- unit tests of the VCF reader (phased, unphased, missing, multiallelic,
  gzipped, CRLF, malformed records), of the populations, the genetic map
  and the options, of the used and core loci and the kernel's parameters,
  and of the scores, statuses and standardisation that gensel takes from
  the shared code;
- regression tests: `gensel` on the example data in `tests/data` against
  the results of `tidygensel` on the same data (made by
  `tests/data/make_expected.R`), locus by locus;
- runs of several statistics (`tests/run_multi.cmake`; one kind, and both
  kinds mixed), and of several sets of parameters (`tests/run_params.cmake`;
  options of the statistics of the list, and `--multi-param`): every output
  byte-identical to that of the statistic's own run with the same
  parameters.

With `-DGENSEL_E2E_TESTS=ON` (and R with `tidygensel` and `tidypopgen`
installed), `tests/e2e/compare_tidygensel.R` also runs both programs on
data written on the fly, for every statistic, phased and unphased, with
several parameter sets, several chromosomes and populations, and compares
every locus; `-DGENSEL_E2E_SELSCAN_INPUTS=<inputs.rds>` adds selscan's
example data (prepared by tidygensel's `data-raw/selscan/prepare_inputs.R`).

## Acknowledgements

The definitions of the statistics, their default parameters, the filters
and the normalisation follow selscan and its documentation, in particular
the description of selscan 3 by Rahman, Smith & Szpiech (2026). The VCF
reader is adapted from the fast VCF parser of
[tidypopgen](https://github.com/EvolEcolGroup/tidypopgen) (GPL-3). The
example data in `tests/data` are the example data distributed with selscan
(GPL-3).

## Citation

If you use `gensel`, please cite the paper describing its algorithm and
implementation, as well as selscan, whose definitions and conventions it
follows:

- Han J-X, Manica A (2026) tidygensel and gensel: exact EHH-based selection
  scans with the positional Burrows-Wheeler transform. bioRxiv.
  <https://www.biorxiv.org/content/10.64898/2026.12.15.774234v1>
- Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
  analysis with selscan. Human Population Genetics and Genomics 6(2): 0005.
  <https://doi.org/10.47248/hpgg2606020005>
- Szpiech ZA, Hernandez RD (2014) selscan: an efficient multithreaded
  program to perform EHH-based scans for positive selection. Molecular
  Biology and Evolution 31: 2824-2827.
- Szpiech ZA (2024) selscan 2.0: scanning for sweeps in unphased data.
  Bioinformatics 40: btae006.

## References

- Han J-X, Manica A (2026) tidygensel and gensel: exact EHH-based selection
  scans with the positional Burrows-Wheeler transform. bioRxiv.
  <https://www.biorxiv.org/content/10.64898/2026.12.15.774234v1>
- Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
  analysis with selscan. Human Population Genetics and Genomics 6(2): 0005.
  <https://doi.org/10.47248/hpgg2606020005>
- Rahman A, Smith TQ, Szpiech ZA (2025) Fast and memory-efficient dynamic
  programming approach for large-scale EHH-based selection scans. Molecular
  Biology and Evolution 42(11): msaf275.
- Szpiech ZA, Hernandez RD (2014) selscan: an efficient multithreaded
  program to perform EHH-based scans for positive selection. Molecular
  Biology and Evolution 31: 2824-2827.
- Szpiech ZA (2024) selscan 2.0: scanning for sweeps in unphased data.
  Bioinformatics 40: btae006.
- Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006) A map of recent
  positive selection in the human genome. PLoS Biology 4: e72.
- Ferrer-Admetlla A, Liang M, Korneliussen T, Nielsen R (2014) On detecting
  incomplete soft or hard selective sweeps using haplotype structure.
  Molecular Biology and Evolution 31: 1275-1291.
- Sabeti PC, Varilly P, Fry B, et al. (2007) Genome-wide detection and
  characterization of positive selection in human populations. Nature 449:
  913-918.
- Szpiech ZA, Novak TE, Bailey NP, Stevison LS (2021) Application of a novel
  haplotype-based scan for local adaptation to study high-altitude
  adaptation in rhesus macaques. Evolution Letters 5: 408-421.
- Torres R, Szpiech ZA, Hernandez RD (2018) Human demographic history has
  amplified the effects of background selection across the genome. PLoS
  Genetics 14: e1007387.
- Durbin R (2014) Efficient haplotype matching and storage using the
  positional Burrows-Wheeler transform (PBWT). Bioinformatics 30: 1266-1272.

## Licence

GPL-3 (see `LICENSE.md`), as `tidygensel`, `tidypopgen` and `selscan`.
