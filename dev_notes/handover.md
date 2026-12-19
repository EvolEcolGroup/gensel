# gensel: handover

Updated 2026-12-19 (laptopX1gen14), after the merges. For the next session: read this and
`summary.md` first. History is in `progress.md`; designs and numbers are in
the topic documents listed in `README.md`.

## Branches

- `ci/workflows` (CI on three OSes, release binaries, Windows output fix):
  merged into dev (#19) without a version bump (Andrea, 2026-12-19: CI
  only); `main` unchanged. `release.yml` runs only from `main`, so the
  first binaries come with 0.1.4 (Andrea, 2026-12-19).

None open for this job. gensel#16 (`feat/packed-genotypes`), tidygensel#55
(`perf/packed-input`) and #56 (`perf/rare-update`) were merged on 19
December 2026; gensel dev `44b184d` has its submodule on tidygensel dev
`d21bffe` (0.1.2.9008).

## Next tasks

### 1. **P3** [claude] Lead 10: shorter or shared warm-ups

- **Read:** `reader_speed.md`, "Open questions"; in tidygensel
  `src/ehh_core.cpp`, `run_tasks()`: each independent chunk of a sweep
  replays the PBWT (decode and update) over its max-extend window:
  +19% instructions at 6 threads on chr19_small, a 5 Mb region, but only
  1-7% of the loci replayed on whole chromosomes (tidygensel session), so
  this matters only for scans of small regions.
  Fewer chunks (t1 rather than t2) was tested on 2026-12-19 and gains
  nothing (t1 was already chosen). Lead 5 (the reader's chunks) is done:
  `9be3015`.
- **Do:** shorter warm-ups (start where the EHH of the chunk's first cores
  can reach, not max-extend) or a shared serial state pass; time chr19,
  chr1 and scale_500k at 8 threads on manica01.
- **Check:** compare_outputs at tolerance 0, the full suite.

### 2. **P3** [claude] Decode straight into packed bits

- `decode_record()` writes a byte per row, `count_alleles()` reads it,
  `pack_column()` packs it: one pass could count and pack (18% + 7% + 1% of
  the reading on one thread, simulated L).

## Desktop queue

Nothing queued. The drivers of December 2026 were deleted with the scratch
files; `packed_genotypes.md` and `reader_speed.md` say what they ran (data,
rounds, pinning). Before timing: ListAgents, ask the other sessions to
pause, run a detached driver with DONE markers, tell them when done. Build
the kernel with `-DEHH_NO_AVX2` too before pushing kernel changes (#56
broke on macOS arm64 because a function sat outside its AVX2 guard).

## Backlog

- tidygensel could pack its FBM once per scan to use the packed input (and
  count the alleles in the same pass, as the tidygensel session suggested):
  only if timings show a gain worth the extra pass; tidygensel's scans read
  bytes today.
- The PBWT arrays at 500,000 haplotypes (4 x 2 MB per sweep) do not fit in
  the cache with 8 sweeps at once: narrower divergences (16-bit offsets)
  would halve part of that traffic (lead 10, not tried).
