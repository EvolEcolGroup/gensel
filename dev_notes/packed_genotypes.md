# Packed-bit genotype storage

gensel keeps the genotypes of one chromosome in memory while it scans it.
Today that is one byte per individual per locus, the tidypopgen encoding
(0 = 0|0, 1 = 0|1, 2 = 1|1, 3 = missing, 4 = 1|0): `ChromData::geno` in
`src/reader.h`, filled by `InputReader::copy_columns()` and passed to the
kernel by `Analysis::scan_chromosome()` in `src/scan.cpp` as
`ehh::GenotypeMatrix` with the decoding tables `ehh::ByteCode`. A genotype
has at most four valid states, so two bits per individual are enough. This
document describes how to store gensel's genotypes in two bits, and how to
give the kernel (`src/ehh_core.*` of tidygensel, shared through the submodule
`external/tidygensel`) a packed input beside the byte input it has now. The
aim is 4x less memory for the genotype matrix, and less time: the kernel can
then skip its byte decoding and its own repacking of the alleles.

Status (2026-12-18): the gensel side that does not touch the kernel is done
on `feat/packed-genotypes` (local, not pushed): population-ordered rows
(`43ab199`, test `021124c`) and packed storage in the reader (`fe8b5bc`),
with a temporary expansion back to bytes in `scan.cpp`. Changes to the
kernel wait for tidygensel `dev` to have the merged speed stack (iHH12
sharing the curve pass, binned decay guesses, reuse of neighbouring cores),
and for Andrea's go-ahead.

## Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Two bits per individual: bit 2i is the first allele of row i, bit 2i+1 the second, 64-bit little-endian words, each column a whole number of words | one bit-plane per haplotype across loci (row-major); 2-bit codes 0..3 as in PLINK .bed | it puts haplotype h of a task at bit h of its rows' range, the order the kernel's PBWT already uses (`x[2i]`, `x[2i+1]`), so a task whose rows are contiguous reads its alleles in place, with no copy; PLINK codes would need a table to decode, like the bytes | 2026-12-18 | Claude (proposed) |
| The same layout for unphased data: the two bits are the two alleles in any order, dosage = their sum | a separate 0/1/2 code | one layout and one reader for both; gensel already stores the unphased heterozygote as 0\|1 | 2026-12-18 | Claude (proposed) |
| Missing genotypes: a dense mask (one bit per individual) stored only for the columns that have any, and an index of one entry per column (-1 if none); the genotype bits of a missing genotype are 0 | refuse missing genotypes at read time; a sparse list of rows; a mask for every column (3 bits per individual) | they cannot all be refused: gensel stores a site used by one population even when another population, which does not use it, has missing genotypes there (`InputReader::commit_site()` refuses them only in the populations that use the site). The kernel must keep stopping a task that meets one, as with ByteCode's -1 entries. A mask only where needed costs nothing on complete data (1000 Genomes) and at most one more bit per individual; a sparse list can cost 32 bits per missing genotype | 2026-12-18 | Claude (proposed) |
| gensel numbers its rows population by population (the XP pair first, A then B), not in VCF order | keep VCF order and gather the rows in the kernel | 1000 Genomes VCFs list samples by ID, so with `--pops` each population's rows come in runs of a few samples; gathering bit pairs one row at a time costs about as much as the byte decode it replaces. Contiguous rows make every single-population task, and the XP task, one bit range, read in place. Outputs byte-identical to dev's (41 output files, interleaved populations) | 2026-12-18 | Claude (proposed; done in `43ab199`) |
| The kernel gets a packed overload of `validate_tasks()` and `run_scan()`; the byte input stays as it is | replace the byte input; a flag in GenotypeMatrix | tidygensel passes tidypopgen's FBM.code256 bytes and must keep doing so; overloads leave its code, and its results, untouched | 2026-12-18 | Andrea (task brief) |
| Inside the kernel, the sweep reads a column through a small "column source" (byte source = today's Decoder and RowAccess; packed source = the bit range), as a template parameter of run_sweep() and of the warm-up passes | a virtual call per column; a second copy of run_sweep() | the byte path compiles to the same code as now, and the loop being rewritten tonight (reuse of neighbouring cores) needs to change at one call site, not in two copies | 2026-12-18 | Claude (proposed) |

## How it works

### The layout

For a matrix of `nrow` individuals and `ncol` loci:

- `words_per_col = ceil(2 * nrow / 64)`; column `j` is the
  `words_per_col` 64-bit words starting at `base + j * words_per_col`.
- Row `i`'s two alleles are bits `2i` and `2i + 1` of the column (bit `b` is
  bit `b % 64` of word `b / 64`). 0 is the reference (ancestral) allele, 1
  the alternative (derived), as in tidygensel. The bits beyond `2 * nrow` in
  the last word are 0.
- Phased data: bit `2i` = first haplotype, bit `2i + 1` = second, so 1|0 and
  0|1 differ.
- Unphased data: the dosage is the sum of the two bits (gensel writes the
  heterozygote 0/1 as 0|1).
- Missing genotypes: both bits 0, and bit `i` set in the column's missing
  mask. `missing_index[j]` is -1 when column `j` has no missing genotype,
  otherwise `k`: its mask is the `mask_words = ceil(nrow / 64)` words at
  `missing + k * mask_words`.

The proposed kernel interface (ehh_core.h, beside `GenotypeMatrix` and
`ByteCode`):

```cpp
// The genotypes, two bits per individual (see dev_notes/implementation.md):
// column j is words_per_col 64-bit words at base + j * words_per_col; bits
// 2i and 2i + 1 are the two alleles (0/1) of row i (phased: first and second
// haplotype; unphased: any order, the dosage is their sum). Missing
// genotypes: missing_index[j] = -1 if column j has none, otherwise the
// index k of its mask, the ceil(nrow / 64) words at missing + k * that, in
// which bit i marks row i as missing (missing_index may be null when no
// column has any). As with ByteCode's -1 entries, a missing genotype in a
// task stops its sweeps with an error.
struct PackedGenotypeMatrix {
  const uint64_t* base;
  size_t nrow;
  size_t ncol;
  size_t words_per_col;           // >= ceil(2 * nrow / 64)
  const int64_t* missing_index;   // ncol entries, or null
  const uint64_t* missing;
};

int validate_tasks(const PackedGenotypeMatrix& g,
                   const std::vector<MultiScanTask>& tasks,
                   const std::vector<ScanParams>& ps,
                   std::string* message = nullptr, int* task_index = nullptr);
int run_scan(const PackedGenotypeMatrix& g,
             std::vector<MultiScanTask>& tasks,
             const std::vector<ScanParams>& ps, int n_cores);
// (and the same pair for std::vector<ScanTask>, as for the byte input)
```

No ByteCode: the meaning of the bits is fixed. `validate_tasks()` also
checks `words_per_col` and the mask index (a new code, or `VAL_LENGTHS`).

### Inside the kernel

Only `Pbwt::update*` uses the decoded alleles: the scorers read the PBWT
state (`pb.a`, `pb.d`, `pb.cnt`). So the packed input changes the
per-locus step of `run_sweep()` and of the warm-up passes of `run_tasks()`
(decode, then update), and nothing downstream.

- **Column source.** At the start of a sweep, the task's rows are turned
  into runs of consecutive rows. For each column, the packed source:
  1. checks the missing mask, if the column has one: the task's bits of the
     mask (taken like the genotype bits below) must all be 0, or the sweep
     stops with the error, exactly as the byte path does;
  2. gives the task's haplotype bits. One run (a contiguous task): a pointer
     into the column and a bit offset `2 * row0`, with no copy. Several runs
     (an XP task whose two populations are not adjacent, or tidygensel's
     arbitrary rows): the runs' bit ranges are copied one after the other
     into a scratch buffer of `ceil(M / 64)` words, with shifts (a funnel
     copy, two loads and two shifts per word);
  3. counts the alleles with `popcount` (phased: `cnt[1]` = number of 1 bits,
     `cnt[0] = M - cnt[1]`; unphased: the number of 11 pairs and of 01/10
     pairs).
- **Phased update.** `update_2_packed()` already reads one bit per
  haplotype from `xbits`. Split it into "pack the bytes" and
  `update_2_bits(k, const uint64_t* bits, bit_offset, cnt)`; the byte path
  calls both (same result as now), the packed path only the second. Below
  `pack_min` haplotypes (32,768), where the byte update is faster because the
  bytes fit in L1, the packed path either reads the bits directly or expands
  them to bytes (16 or 32 bytes per SIMD step, 4-8x cheaper than the
  table decode) and calls `update_2()`: to be decided by timing (see below).
- **Unphased update.** `update_3()` needs a code 0/1/2 per individual:
  expand the bit pairs (dosage = b1 + b2) into the byte buffer with SIMD,
  then `update_3()` as now.
- **SIMD.** The expansions get scalar, SSE2 and AVX2 versions behind the
  same `simd_level()` switch as the rest, so the forced-path test covers
  them.

### In gensel

- `ChromData::geno` becomes the packed words, `words_per_col` per stored
  column, plus `missing_index` and `missing` (a `ByteBuffer`-like growable
  store keeps the realloc and page-population behaviour of today).
- `InputReader::process_batch_item()` still decodes each record into bytes
  (`VcfFile::decode_record()`, with `count_alleles()` on them), then packs
  the column into the batch's packed buffer (in the parallel phase), and
  builds its mask if it has a missing genotype. `commit_site()`,
  `save_pending()` and `copy_columns()` move packed words instead of bytes.
- Rows: `make_layout()` numbers the analysed samples by population (the XP
  pair first, A then B, then the other populations in `--pops` order).
  `row_of_sample` already maps VCF samples to rows, so the decoder needs no
  change, but its contiguous fast path (`first_row`) then serves only the
  runs without `--pops`. `consecutive_rows()` still applies to those.
- `scan.cpp` builds `PackedGenotypeMatrix` and calls the packed
  `run_scan()`, without `ByteCode`.
- Until the kernel has the packed input, `scan.cpp` expands each chromosome
  back into bytes before calling the byte kernel (a temporary step, never
  merged), so that the reader can be checked against the 20 ctest tests and
  whole real runs now.

### Checks that guard it

- Bit-identical outputs to the byte path:
  - tidygensel: `benchmarks/save_outputs.R` and `compare_outputs.R` at
    tolerance 0 (the byte path must not change at all);
  - a new tidygensel test that runs the packed and the byte input on the
    same genotypes (phased and unphased, contiguous and scattered rows, a
    missing genotype in a task and one outside every task) and compares the
    outputs exactly, under every forced SIMD path
    (`ehh_simd_level_cpp()`); it needs an internal Rcpp entry that packs an
    FBM and calls the packed `run_scan()` (used by the tests only);
  - gensel: ctest (20 tests) in Release, Debug+ASan and Debug+UBSan, plus a
    unit test of the packing (bytes to packed and back, masks), and a
    regression run with interleaved populations;
  - whole runs on real VCFs, old gensel against new, compared with `cmp`.
- Each new test is shown to catch its bug by a deliberate break (mutation):
  e.g. swap the two bits of a pair, drop the mask check, an off-by-one in the
  funnel copy.

## Expected effect

### Memory

Bytes per stored locus: today `nrow`; packed `8 * ceil(2 * nrow / 64)` (plus
`ceil(nrow / 64) * 8` for each column with a missing genotype, none in
1000 Genomes). The matrix is most of gensel's peak RSS: one chromosome at a
time, plus about 16 MB of batch buffers.

| data | individuals | stored loci | bytes now | packed | ratio |
|---|---|---|---|---|---|
| per million loci, NYGC 1000 Genomes | 3,202 | 1 M | 3.20 GB | 0.81 GB | 3.96 |
| chr1, phase 3, maf 0.05 (one population) | 2,504 | 0.53 M | 1.33 GB | 0.34 GB | 3.96 |
| chr1, phase 3, all segregating sites (`--keep-low-freq`) | 2,504 | 6.2 M | 15.5 GB | 3.9 GB | 3.96 |
| chr1 at 3,202 individuals, all sites (scaled from phase 3) | 3,202 | 6.2 M | 19.9 GB | 5.0 GB | 3.96 |
| xp_chr1, CEU + CHB, all segregating sites | 202 | 4.8 M | 0.97 GB | 0.27 GB | 3.6 |
| scale_500k (per 100,000 loci) | 250,000 | 0.1 M | 25 GB | 6.25 GB | 4.0 |

(Locus counts from tidygensel's `paper/benchmark/plan.md`, the paper's
Table 1; to be replaced by the logs of the real runs on manica01. With
`--pops` and 26 populations, gensel stores the union of each population's
loci, so the numbers are larger, with the same ratio.)

### Speed

- Decoding was 9-11% of the time of the XP pair (profile, December 2026),
  and the PBWT update 46-49%. In a contiguous task the packed path replaces
  the table decode (one load, one table lookup and a two-byte store per
  individual) with a popcount over `M / 64` words and, below `pack_min`, a
  SIMD expansion of the bits: expected saving most of that 9-11%, i.e.
  **5-10% of the whole run** on one thread.
- The update itself is unchanged below `pack_min` (chr19, chr1: 5,008-6,404
  haplotypes; XP: 404). At and above it (scale_100k, scale_500k), the
  repacking step of `update_2_packed()` goes: a few percent at most.
- Less memory traffic: each sweep reads every column of its task, twice per
  task (two directions) plus the warm-up passes of chunked sweeps. Reading
  2 bits instead of 8 per individual may matter more with 8 threads sharing
  the memory bandwidth than on one.
- Reading: the reader packs each column (cheap, in the parallel phase) but
  writes and page-faults 4x fewer bytes into the matrix
  (`ByteBuffer::populate()`, `copy_columns()`): neutral or faster.
- Scattered rows (tidygensel's arbitrary rows, or gensel if rows were left in
  VCF order) would gain little: the gather costs about as much as the byte
  decode. Hence gensel's population-ordered rows.

## Numbers

| measure | value | machine | commit | date |
|---|---|---|---|---|
| whole runs, dev against `fe8b5bc` (rows by population, packed reader, temporary expansion): output files compared with `cmp` | 68 of 68 identical (iHS, nSL, iHH12, XP-EHH, XP-nSL, mixed; phased and unphased; missing masks; `--skip-missing-sites`; 1-4 threads) | laptopX1gen14 | `fe8b5bc` | 2026-12-18 |
| gensel ctest, Release, Debug+ASan, Debug+UBSan | 20/20 each; unit tests 38, 136,732 checks | laptopX1gen14 | `fe8b5bc` | 2026-12-18 |
| mutations of the packing (swapped 0\|1 and 1\|0 bits, short last word, no mask, mask lost across batches, wrong mask index, unpack ignoring the mask) | 6 of 6 caught by the new tests | laptopX1gen14 | `fe8b5bc` | 2026-12-18 |
| timings | none yet: on manica01 once the kernel side exists | | | |

To reproduce the comparisons: build dev (worktree `~/git/gensel_base`) and the
branch in Release under `~/project_temp/claude/gensel/build_{base,new}`, run
both on the same inputs and `cmp` the TSVs; the inputs (pops files with
interleaved populations, a VCF with missing genotypes in the population that
does not use the sites) are made in `~/project_temp/claude/gensel/cmp_rows/`
from tidygensel's simulated `~/project_temp/claude/tidygensel/vcf/L.vcf.gz`.
Timings: driver scripts under `~/project_temp/claude/gensel/bench/` on
manica01 (to be written), on the data in
`~/project_temp/claude/tidygensel/bench/gt/`.

## Open questions

- Below `pack_min`, read the bits directly in `update_2()`, or expand them to
  bytes first? Settled by timing chr19 (5,008+ haplotypes) and xp_chr1 (404)
  both ways.
- gensel's outputs are byte-identical with rows numbered by population on
  the test data and the simulated L dataset (1,000 samples, 100,000 sites,
  5 interleaved populations): still to check on real chromosomes (1000
  Genomes with `--pops`, 26 populations) on manica01.
- Should tidygensel use the packed input too (packing the FBM once per
  scan, a quarter of its size)? Only if the timings show a gain worth the
  extra memory; not part of this job.
