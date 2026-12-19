# gensel: handover

Updated 2026-12-19 (laptopX1gen14). For the next session: read this and
`summary.md` first. History is in `progress.md`; designs and numbers are in
the topic documents listed in `README.md`.

## Branches

All three branches are pushed, with PRs open (Andrea's go-ahead, 19
December 2026); none is merged.

| repository | branch | purpose | base | pushed |
|---|---|---|---|---|
| gensel | `feat/packed-genotypes` | packed genotypes: rows by population, packed reader, scan on the kernel's packed input, SSE2 `pack_column()`, dev_notes | `dev` `86c13fa` | yes, gensel#16 |
| tidygensel (worktree `~/git/tidygensel_packed`) | `perf/packed-input` | the kernel's packed input (`PackedGenotypeMatrix`), tests, NEWS, 0.1.2.9006 | `dev` `3fd9688` (merged in) | yes, tidygensel#55 |
| tidygensel (worktree `~/git/tidygensel_rare`) | `perf/rare-update` | AVX2 PBWT update for loci with a rare allele (lead 7), NEWS, 0.1.2.9007 | `perf/packed-input` `6c2f13b` | yes, tidygensel#56 (stacked on #55) |

gensel's submodule `external/tidygensel` points at `6c2f13b`, the tip of
tidygensel `perf/packed-input`: keep that branch on GitHub until the
submodule has moved to the merged tidygensel dev.

## Next tasks

### 1. **P1** [review] Merge tidygensel#55, then #56, then gensel#16

- **Order:** tidygensel#55 (`perf/packed-input`, 0.1.2.9006) into `dev`;
  then #56 (`perf/rare-update`, 0.1.2.9007; stacked on #55, so it retargets
  to `dev` when `perf/packed-input` is deleted, or retarget it by hand);
  then gensel#16, after a commit that moves its submodule to the merged
  tidygensel dev (re-run ctest in Release, ASan and UBSan, and the
  whole-run `cmp` against the branch).
- **Version:** tidygensel#54 (`perf/xp-curves`) is open and bumps the
  version too: whichever merges after it needs a re-bump, and a merge of
  the new dev with the full suite and `compare_outputs.R` at tolerance 0.
- **Done when:** the three PRs are merged (by Andrea).

### 2. **P3** [claude] Lead 10: shorter or shared warm-ups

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

### 3. **P3** [claude] Decode straight into packed bits

- `decode_record()` writes a byte per row, `count_alleles()` reads it,
  `pack_column()` packs it: one pass could count and pack (18% + 7% + 1% of
  the reading on one thread, simulated L).

## Desktop queue

Nothing queued. The drivers used on 2026-12-18 are in
`~/project_temp/claude/gensel/` on manica01 (`driver.sh`: bytes against
packed; `driver2.sh`: packed against packed + rare, and the scale_500k
scaling; `driver3.sh`: reading alone; `rpt_test.sh`: reader chunk sizes),
copies in `~/project_temp/claude/gensel/m01/` on laptopX1gen14; results in
`run*/` there. Before timing: ListAgents, ask the tidygensel and autogeoref
sessions to pause (autogeoref needs 15-20 minutes to drain its maps),
detached driver with DONE markers, tell them when done.

## Backlog

- tidygensel could pack its FBM once per scan to use the packed input (and
  count the alleles in the same pass, as the tidygensel session suggested):
  only if timings show a gain worth the extra pass; tidygensel's scans read
  bytes today.
- The PBWT arrays at 500,000 haplotypes (4 x 2 MB per sweep) do not fit in
  the cache with 8 sweeps at once: narrower divergences (16-bit offsets)
  would halve part of that traffic (lead 10, not tried).
- Clean-up when the job is merged: worktrees `~/git/gensel_base`,
  `~/git/gensel_check`, `~/git/tidygensel_packed`, `~/git/tidygensel_rare`;
  `~/project_temp/claude/gensel/` on both machines.
