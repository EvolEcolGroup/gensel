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

Status (2026-12-19): merged (tidygensel#55 and #56, gensel#16; gensel dev
`44b184d`, submodule on tidygensel dev `d21bffe`). tidygensel
`perf/packed-input` (`ad08a1f` packed
input, `578dd1d` merge of dev 3fd9688, `5640ef1` and `d164e9b` tests,
`6c2f13b` NEWS and 0.1.2.9006) gives the kernel the packed input; gensel
`feat/packed-genotypes` scans with it (`32c1b93`, submodule at `6c2f13b`;
`d02b287` README and 0.1.2.9001; `19b2a06` SSE2 packing). Outputs are
identical to the byte path everywhere checked; peak memory is about half
(the matrix a quarter); times are unchanged to slightly faster (Numbers).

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
  const uint64_t* base = nullptr;
  size_t nrow = 0, ncol = 0;
  size_t words_per_col = 0;                // >= ceil(2 * nrow / 64)
  const int64_t* missing_index = nullptr;  // ncol entries, or null
  const uint64_t* missing = nullptr;
  size_t n_masks = 0;                      // masks at missing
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
checks the matrix (`VAL_MATRIX`): `words_per_col` too small, a null base
with columns, a null `missing` with masks, a mask index out of range.

### Inside the kernel

Only `Pbwt::update*` uses the decoded alleles: the scorers read the PBWT
state (`pb.a`, `pb.d`, `pb.cnt`). So the packed input changes the
per-locus step of `run_sweep()` and of the warm-up passes of `run_tasks()`
(load a column, then update), and nothing downstream.

- **Column sources.** `run_sweep()`, `run_tasks()` and the warm-ups are
  templates on the source (`ByteSource` with the Decoder, or
  `PackedSource`), and read columns through `ColumnsOf<Src>::type`:
  `ByteColumns` (the old decode, unchanged) or `PackedColumns`.
- **`PackedColumns::load()`**, per column:
  1. if the column has a mask, the task's bits of it are gathered (one bit
     per row, `gather_rows()`): any set bit stops the sweep with the
     error, as a -1 of ByteCode does;
  2. the task's 2 bits per row are gathered into `xb_` (`gather_rows()`:
     the rows are turned into runs once per sweep; one run starting at a
     word boundary is a `memcpy` and a masked tail, other runs a funnel
     copy, `read_bits()` plus `BitWriter`);
  3. the counts: phased, popcount of `xb_`; unphased, popcount of
     `a & b` (dosage 2) and `a ^ b` (dosage 1) over the two bit planes,
     and the dosages expanded into bytes (`x_`) for `update_3()`.
- **`PackedColumns::update()`**: unphased, `pb.update(x_)`; phased, from
  `pack_min` haplotypes `update_2_bits(xb_)` (the second half of the old
  `update_2_packed()`, which now packs then calls it); below, the bits are
  expanded into bytes (`expand_bits()`: AVX2 32 at a time, SSE2 16, or
  scalar) and `update_2()` runs as for the bytes.
- **Reuse of neighbouring cores** (tidygensel #53, merged into the branch
  in `578dd1d`): `run_sweep()` asks the source whether the locus is the
  same as, or the complement of, the last polymorphic one kept
  (`same_as_prev()`, `complement_of_prev()`, `keep_as_prev()`).
  `ByteColumns` compares the bytes as #53 did; `PackedColumns` compares
  the bit words when phased (complement: XOR all ones over the M bits), the
  dosage bytes when unphased.
- **Not taken:** reading the bits in place without the copy into `xb_`
  (the copy is a `memcpy` of M/8 bytes for contiguous rows), and a SIMD
  `update_2()` on bits below `pack_min` (the byte update is faster while
  the bytes fit in L1).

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
  `run_scan()`, without `ByteCode` (`32c1b93`; the temporary expansion
  back to bytes of `fe8b5bc` is gone, and so is `unpack_column()`).
- `pack_column()` packs 32 rows per word with SSE2 (`19b2a06`: two byte
  compares and a movemask per 16 rows, the bits spread to the even and odd
  bits of the word).

### Checks that guard it

- tidygensel, test-kernel_edge_cases.R: "the packed input gives the
  results of the bytes, on every path" (150 haplotypes, 120 loci with
  repeated, complementary and near-repeated neighbours and spread-out
  homozygous loci; contiguous, shifted and scattered rows; XP populations
  of period 3; 6 configurations, 1 and 4 threads, scalar/SSE2/AVX2,
  `pack_min` 0 and 1000; missing genotypes whose mask bits cross a word);
  the missing-genotype tests run both inputs; the forced-path test of
  test-scan_multi.R also runs with `options(tidygensel.packed_input =
  TRUE)`, which makes the R scans pack the FBM (`PackedCopy` in
  `ehh_scan.cpp`; tests only).
- gensel: `kernel_packed_input` (test_scores.cpp: the packed and byte
  inputs agree, missing genotypes outside the task ignored and inside it
  an error, and the `VAL_MATRIX` checks, which the R wrapper cannot reach);
  `pack_column_round_trip`, `reader_packed_genotypes_and_masks`,
  `reader_populations`, `layout_xp_with_pops`.
- Each was mutation-checked (Numbers). Mutants left uncaught are
  equivalent: a broken `keep_as_prev()` or a complement test that never
  succeeds only turns off the reuse of neighbouring cores (results
  unchanged); a mutant that crashes R counts as caught.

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
| whole runs, gensel bytes (dev `86c13fa` on tidygensel dev `3fd9688`) against packed (`d02b287` on `6c2f13b`), 8 threads, on the benchmark data (chr19, chr1, xp_chr1, scale_100k, scale_500k, chr1 with 26 populations), compared with `cmp` | 32 of 32 output files identical | manica01 | `d02b287` | 2026-12-18 |
| whole tidygensel runs, `save_outputs.R`/`compare_outputs.R` at tolerance 0 on S_v2, L_v2 (all sets) and W_v2: dev against the branch on bytes and on the packed input | all results match | laptopX1gen14 | `6c2f13b` | 2026-12-18 |
| gensel ctest on the packed kernel, Release, Debug+ASan, Debug+UBSan; whole runs against dev | 20/20 each; 72 of 72 output files identical | laptopX1gen14 | `32c1b93` | 2026-12-18 |
| mutations of the kernel's packed input (bit copies across words, aligned tails, the missing check, the counts, the SIMD expansions, the comparisons with the previous locus) | all caught except the equivalent ones (see Checks) | laptopX1gen14 | `d164e9b` | 2026-12-18 |
| SSE2 `pack_column()`: cycles of a whole gensel iHS run (simulated L as BGZF, 1 thread) | -2 to -3% | laptopX1gen14 (indicative) | `19b2a06` | 2026-12-18 |

Timings, bytes against packed, medians of 6 alternated rounds (min-max), wall
time of the whole gensel run (reading included), and its peak RSS
(manica01, 1 thread on core 2, 8 threads on P-cores 0-7 with
`OMP_PROC_BIND=close OMP_PLACES=cores`; 2026-12-18; `86c13fa`+`3fd9688`
against `d02b287`+`6c2f13b`; data in
`~/project_temp/claude/tidygensel/bench/filtered/` with `*.gensel.map`;
iHS unless stated; chr19 is NYGC 3,202 individuals, chr1 phase 3 2,504):

| data | threads | bytes s | packed s | change | cycles | peak RSS bytes -> packed (MB) |
|---|---|---|---|---|---|---|
| chr19 | 1 | 8.16 (8.12-8.57) | 8.00 (7.95-8.15) | -2.0% | -1.1% | 659 -> 280 |
| chr19 | 8 | 1.56 (1.54-1.60) | 1.55 (1.48-1.60) | -0.3% | -0.5% | 669 -> 287 |
| chr1 | 1 | 21.25 (21.14-21.55) | 20.76 (20.72-21.69) | -2.3% | -1.3% | 1734 -> 796 |
| chr1 | 8 | 4.24 (4.20-4.90) | 4.02 (3.98-4.18) | -5.2% | -0.9% | 1769 -> 808 |
| xp_chr1 (CEU, CHB), XP-EHH | 1 | 5.52 (5.51-5.75) | 5.43 (5.41-5.45) | -1.6% | -1.1% | 550 -> 402 |
| xp_chr1 (CEU, CHB), XP-EHH | 8 | 1.44 (1.43-1.48) | 1.40 (1.38-1.49) | -3.1% | -1.8% | 587 -> 429 |
| scale_100k | 1 | 3.92 (3.91-3.92) | 3.65 (3.64-3.72) | -6.9% | -5.1% | 603 -> 199 |
| scale_100k | 8 | 0.73 (0.73-0.73) | 0.66 (0.66-0.66) | -9.6% | -7.5% | 666 -> 262 |
| scale_500k | 1 | 19.37 (19.34-19.38) | 18.08 (18.02-18.41) | -6.6% | -4.8% | 2734 -> 758 |
| scale_500k | 8 | 12.00 (11.93-12.08) | 10.82 (10.79-10.90) | -9.8% | -9.5% | 3039 -> 1072 |
| chr1, 26 populations, iHS + XP-EHH (CEU, CHB) | 8 | 13.62 (13.58-13.80) | 13.36 (13.20-16.81) | -2.0% | +0.9% | 8928 -> 5912 |

So: the same speed or slightly faster on real chromosomes, 7-10% faster
at 100,000-500,000 haplotypes, and 2.2-3.6x less peak memory (the matrix is
a quarter; the rest is the reader's batches, the kernel's buffers and the
results). Driver: `~/project_temp/claude/gensel/driver.sh` on manica01
(copy in `~/project_temp/claude/gensel/m01/` on laptopX1gen14), results in
`~/project_temp/claude/gensel/run/times.tsv` there.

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
