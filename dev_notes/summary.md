# gensel: summary

Updated 2026-12-18 (laptopX1gen14). gensel's jobs are tracked in
tidygensel's issue, dramanica/claude_jobs#6 (Andrea, 2026-12-18): its items
there start with "gensel packed genotypes", and are added to that issue's
body by hand (not with `sync_issue.py`, which would replace tidygensel's
items).

## gensel packed genotypes: dramanica/claude_jobs#6 (shared with tidygensel)

gensel, the standalone C++ program that runs tidygensel's EHH kernel on VCF
files: packed-bit genotype storage.

**Status.** The design is in `dev_notes/packed_genotypes.md`, and its gensel
side (rows numbered by population, genotypes packed two bits per individual
in the reader) is on the local branch `feat/packed-genotypes`, with ctest
passing in Release, ASan and UBSan and whole-run outputs byte-identical to
dev's. The genotype matrix will take a quarter of the memory (chr1 of
1000 Genomes with all segregating sites: 15.5 GB to 3.9 GB). Handover:
`dev_notes/handover.md`.

The kernel (tidygensel's `src/ehh_core.*`) still reads bytes, so gensel
expands each chromosome back into bytes before the scan: the memory and
speed gains come only with the packed input of the kernel, which waits for
tidygensel `dev` to have tonight's merged speed stack. The expected speed
gain is 5-10% on one thread (decoding was 9-11% of the XP pair's time),
possibly more with 8 threads (a quarter of the memory traffic).

**Next steps**
- [ ] **P1** [decide] Go ahead with the kernel changes once tidygensel dev has the merged stack? Recommended: yes, as designed in `packed_genotypes.md` (a packed overload beside the byte input). Blocks the next two.
- [ ] **P1** [claude] Add the packed input to the kernel in tidygensel (branch from the merged dev, tests under every forced SIMD path, version bump, NEWS): done when a PR into dev is ready.
- [ ] **P1** [claude] Switch gensel's scan to the packed kernel, dropping the temporary expansion: done when ctest (Release, ASan, UBSan) and whole runs match dev.
- [ ] **P2** [desktop] Time packed against bytes on manica01: gensel dev and `feat/packed-genotypes`, chr19, chr1, xp_chr1, scale_100k, scale_500k, 1 and 8 threads, with peak RSS; about 2 hours. Results in `packed_genotypes.md`.
- [ ] **P2** [review] Review and merge `feat/packed-genotypes` into gensel dev, after the steps above.
- [ ] **P3** [cleanup] Remove the worktrees `~/git/gensel_base`, `~/git/gensel_check` and the builds under `~/project_temp/claude/gensel/` when the job is done.
