# gensel: summary

Updated 2026-12-19 (laptopX1gen14), after the merges. gensel's jobs are tracked in
tidygensel's issue, dramanica/claude_jobs#6 (Andrea, 2026-12-18): its items
there start with "gensel packed genotypes", and are added to that issue's
body by hand (not with `sync_issue.py`, which would replace tidygensel's
items).

## gensel packed genotypes: dramanica/claude_jobs#6 (shared with tidygensel)

gensel, the standalone C++ program that runs tidygensel's EHH kernel on VCF
files: packed-bit genotype storage, and the speed leads that depend on it.

**Status.** Merged on 19 December 2026: gensel#16 (gensel dev `44b184d`,
submodule on tidygensel dev `d21bffe`) stores the genotypes in two bits and
scans them through the kernel's new packed input (tidygensel#55,
0.1.2.9007; the rare-allele update is #56, 0.1.2.9008); outputs are identical to the byte path, and peak memory falls
2.2-3.6x (chr1 1.73 to 0.80 GB) at the same speed or up to 10% faster.
Handover: `dev_notes/handover.md`.

On manica01 (medians of 6 alternated rounds), bytes to packed: chr1 iHS
21.3 to 20.8 s on 1 thread and 4.24 to 4.02 s on 8; scale_500k 19.4 to
18.1 s and 12.0 to 10.8 s; chr1 with 26 populations 13.6 to 13.4 s, with
8.9 to 5.9 GB. The tidygensel session's speed lead 7, an AVX2 PBWT update
for loci with a rare allele (tidygensel#56),
makes whole gensel runs 3-13% faster again on one thread (identical
outputs). Measuring lead 10 showed that reading the VCF is half of a whole
gensel run on real data (chr1: 11.7 of 20.8 s); at 250,000 samples the
reader's chunks were 128 MB, beyond the cache, and making them about 16 MB
(lead 5) cuts the whole scale_500k run from 10.2 to 6.3 s on 8 threads
(`9be3015`; `reader_speed.md`).

**Next steps**
- [ ] **P3** [claude] Lead 10 (optional): shorter or shared warm-ups of the chunks of a sweep in `run_tasks()`, which matter only for scans of small regions at many threads (+19% instructions on a 5 Mb region at 6 threads; 1-7% of the loci replayed on whole chromosomes; fewer chunks gains nothing).
- [ ] **P3** [claude] Decode VCF genotypes straight into packed bits and counts, skipping the byte column (a quarter of the reading time on one thread).

**Done**
- [x] Merged tidygensel#55, #56 and gensel#16 (19 December 2026); worktrees and scratch files removed.
