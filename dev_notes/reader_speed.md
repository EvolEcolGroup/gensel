# Reading speed (VCF to genotype matrix)

gensel reads each chromosome of the VCF into memory before scanning it:
BGZF blocks are decompressed in parallel (libdeflate), the lines split and
the record headers parsed in parallel, the genotypes decoded and counted in
parallel (`InputReader::process_batch_item()`), then the stored sites are
committed in file order and their packed columns copied into the matrix.
The pieces are parallel, but each runs over a whole chunk of records in
turn (`LineReader::refill_chunk()`, `VcfFile::parse_chunk()`,
`next_chromosome()`'s phase 2), with a barrier between them.

This document holds what was measured about that reading time, and the
speed leads that depend on it (tidygensel's speed leads 5 and 10, handed to
the gensel session on 2026-12-18).

## Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Chunks of 2 to 16 records per thread, and about 16 MB beyond 2 per thread (`9be3015`) | 16 records per thread (before: 128 MB at 250,000 samples and 8 threads); 1 or 4 per thread; fusing decompression and decoding per record | the text of a chunk stays in the last-level cache (36 MB on manica01) between the decompression and the decoding; 2 per thread was as fast as 4 and faster than 1 (scale_500k, 8 threads), and a fused pass is not needed for that gain | 2026-12-19 | Claude |
| `pack_column()` packs 32 rows per word with SSE2 (`19b2a06`) | a table per row (before); AVX2 with `pdep` | two compares and a movemask per 16 rows and a bit spread are portable SSE2 and 2-3% of a whole run on one thread; `pdep` is slow on older AMD CPUs | 2026-12-18 | Claude |

## How it works

- Chunk size: `VcfFile`'s constructor asks for chunks of 2 to 16 records
  per thread (4 bytes per genotype plus 256), about 16 MB once there are
  more than 2 per thread, at most 1 GB. A batch is the records of one chunk
  (up to `max_batch`, at least 64 or 16 per thread).
- Before `9be3015` it was at least 16 records per thread: at 250,000
  samples and 8 threads, 128 MB of text per chunk, written to memory by the
  decompression and read back by the decoder (about 54 GB of text for
  scale_500k's 54,000 sites).

## Numbers

Whole gensel iHS runs and the reading alone (`--maf 0.49`, so that almost
no site is stored and the scan is negligible), packed build `d02b287` on
tidygensel `6c2f13b`, manica01, 2026-12-18, wall seconds (2 runs, equal to
0.1 s):

| data | threads | whole run | reading alone | reading share |
|---|---|---|---|---|
| chr1 (2,504 individuals) | 1 | 20.8 | 11.7 | 56% |
| chr1 | 8 | 4.0 | 2.6 | 65% |
| scale_500k (250,000 individuals) | 1 | 18.0 | 9.4 | 52% |
| scale_500k | 8 | 10.9 | 5.4 | 50% |

Thread scaling of the whole scale_500k run (packed; bytes in brackets):
1 thread 18.0 s (19.4), 2 threads 10.6 (11.4), 4 threads 8.0 (8.8),
8 threads 10.9 (11.9). Eight threads are slower than four: user cycles
94 G at 1 thread, 156 G at 4, 420 G at 8, and last-level cache misses
19 M, 45 M, 157 M. The reading alone takes 49 G cycles at 1 thread and
203 G at 8 for 1.7x less time.

Records per thread in a chunk, reading alone (`--maf 0.49`), 8 threads,
2 runs each, wall seconds (`9be3015`'s rule gives 2 for scale_500k and 16
for chr1; manica01, 2026-12-19; a build with an environment override):

| data | 16 | 4 | 2 | 1 |
|---|---|---|---|---|
| scale_500k | 5.38, 5.41 | 1.54, 1.53 | 1.52, 1.52 | 1.82, 1.97 |
| chr1 | 2.69, 2.65 | 2.57, 2.54 | 2.68, 2.69 | 2.56, 2.55 |

Whole scale_500k iHS runs, 16 against 2 records per thread: 8 threads
10.43, 10.01 against 6.36, 6.28 s; 4 threads 7.30, 7.23 against 5.33,
5.36 s; reading alone on 1 thread 9.31, 9.33 against 9.31, 9.30 s.
Identical outputs. On 8 threads, after the change, the reading profile of
scale_500k is `decode_record()` 42%, decompression 49%, `count_alleles()`
2%, CRC32 2%.

Profile of the reading alone, one thread, simulated L dataset as BGZF
(1,000 samples; laptopX1gen14): decompression about 41%, CRC32 5%,
`decode_record()` 18%, `count_alleles()` 7%, memset 3%, memchr 3%,
memmove 3%.

## Open questions

- Lead 10 (scale_500k scales 1.6x at 8 threads): mostly the reader and
  memory traffic, not `run_tasks()`' chunking. With max-extend 1 Mb on its
  10 Mb, scale_500k's iHS sweeps take 4 independent chunks each (8 tasks
  for 8 threads), so the kernel's split is adequate; its PBWT arrays (4 x
  2 MB per sweep) exceed the cache together.
- Lead 5 (fuse decompression and decoding): smaller chunks (`9be3015`)
  gave the gain a fused pass would have aimed at for large panels
  (scale_500k reading 3.5x faster on 8 threads). A fused pass per record
  would still save the cache traffic of chr1-sized records, but chr1's
  reading did not change with the chunk size, so little is expected:
  not done.
- scale_500k is still slower on 8 threads (6.3 s) than on 4 (5.3 s): the
  kernel's PBWT arrays at 500,000 haplotypes. Lead 10's other idea, from
  the tidygensel session (2026-12-19): each chunk of a sweep replays the
  PBWT over its max-extend window, +19% instructions at 6 threads on
  chr19_small in tidygensel; fewer chunks when the sweeps already fill the
  threads (t1 rather than t2 in `run_tasks()`) was tested by the tidygensel
  session in a scratch build (2026-12-19): no change at 6 threads on
  chr19_small (85.7 against 85.6 G instructions, 1.71 against 1.69 s for
  10 calls), as t1 was already chosen there. The extra work is the
  warm-up windows themselves, and it is large only because chr19_small is a
  5 Mb region (each 1 Mb window a fifth of the sweep); on whole
  chromosomes the warm-ups replay about 2-7% (chr19) and 1-2% (chr1) of the
  loci. Shorter or shared warm-ups would matter only for scans of small
  regions at many threads (P3 at most).
