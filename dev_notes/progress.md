# gensel: progress

Newest entry first. Never rewrite old entries: add a correction as a new
entry.

## 2026-12-19 (laptopX1gen14): CI and release binaries

- Branch `ci/workflows` (#19 into dev, no version bump: Andrea, CI only; main waits for 0.1.4): `ci.yml` builds and runs
  ctest on Linux, macOS arm64 (Homebrew libomp) and Windows (MSYS2 UCRT64),
  plus Linux with `-DEHH_NO_AVX2`; about 1-1.5 min per OS.
- `release.yml` (push to main, or by hand with a tag) attaches static
  binaries to Release v<version>: Linux x86-64/arm64, macOS arm64/x86-64
  (13.3+, Andrea's choice: std::to_chars needs it; static libomp from LLVM
  21.1.8, cached), Windows x86-64. Tested on throw-away `v0.0.0-citest`.
- Windows: std::rename() did not replace existing outputs; MoveFileExA
  there, new test regression_overwrite; Linux outputs byte-identical.

## 2026-12-19 (laptopX1gen14): merged

- The tidygensel session merged, with Andrea's go-ahead: tidygensel#55
  (after #54, so re-bumped to 0.1.2.9007), #56 (0.1.2.9008; fixed for
  macOS arm64 in aaed225, `update_3_rare_avx2()` had been left outside the
  AVX2 guard) and gensel#16 (`44b184d`, submodule on `d21bffe`; ctest in
  Release, ASan and UBSan, and 34 whole-run outputs identical).
- Worktrees and scratch files removed on both machines.

## 2026-12-19 (laptopX1gen14): PRs opened

- With Andrea's go-ahead, pushed and opened tidygensel#55
  (`perf/packed-input`), tidygensel#56 (`perf/rare-update`, stacked on
  #55) and gensel#16 (`feat/packed-genotypes`). Neither dev had moved since
  the last checks, so they were not re-run. gensel's submodule stays on
  `6c2f13b` until #55 and #56 are merged.

## 2026-12-19 night (laptopX1gen14, manica01): timings, speed leads 7, 5, 10

- manica01, gensel bytes against packed (6 alternated rounds, 1 and 8
  threads, 5 datasets and chr1 with 26 populations): identical outputs,
  peak memory 2.2-3.6x lower, times equal to 10% faster
  (`packed_genotypes.md`, Numbers).
- Lead 7 (from the tidygensel session): AVX2 PBWT update for loci with a
  rare allele, tidygensel `perf/rare-update` (`75634a1`, NEWS and
  0.1.2.9007 `24b9962`, local): whole gensel runs 3-13% faster on one
  thread, identical; mutants caught.
- Lead 10: reading is half of a whole run; at 250,000 samples the reader's
  128 MB chunks were the problem. Lead 5: chunks of about 16 MB
  (`9be3015`): scale_500k 10.2 -> 6.3 s on 8 threads (`reader_speed.md`).
- Also `19b2a06` SSE2 `pack_column()` (-2-3% cycles, laptop).

## 2026-12-18 late (laptopX1gen14): packed input of the kernel, gensel on it

- Andrea's go-ahead for the kernel (2026-12-18, evening). tidygensel branch
  `perf/packed-input` (local, worktree `~/git/tidygensel_packed`) from dev:
  `ad08a1f` packed input (PackedGenotypeMatrix, column sources, SIMD
  expansion, `ehh_scan_cpp(packed = TRUE)` and tests), `578dd1d` merge of
  dev 3fd9688 (#53, reuse of neighbouring cores, through the column
  source), `5640ef1` and `d164e9b` stronger tests, `6c2f13b` NEWS and
  0.1.2.9006.
- gensel `32c1b93` scans the packed genotypes (submodule at `6c2f13b`),
  `d02b287` README and 0.1.2.9001.
- Checks: tidygensel 2369 expectations pass; compare_outputs tolerance 0 on
  S/L/W (dev vs bytes vs packed); gensel ctest 20/20 in Release, ASan,
  UBSan; 72/72 whole-run outputs identical to the byte kernel; mutations:
  all non-equivalent ones caught (two equivalent ones, which only disable
  the reuse of neighbouring cores, listed in `packed_genotypes.md`).
- Coordination: the tidygensel session (shared-pbwt-multi-stat-sweep)
  merged the speed stack and handed over speed leads 5, 7 and 10.

## 2026-12-18 (laptopX1gen14): packed genotypes, design and gensel side

- Read gensel's reader and scan path and the kernel on tidygensel `dev`
  (`6c65a5f`); wrote the design in `packed_genotypes.md` (2 bits per
  individual, missing masks only where needed, a packed overload of the
  kernel's `run_scan()`, population-ordered rows; memory 4x smaller,
  expected 5-10% faster on one thread).
- Branch `feat/packed-genotypes` from `dev` (`86c13fa`), local:
  `43ab199` rows numbered by population, `021124c` its test,
  `fe8b5bc` packed storage in the reader (temporary expansion to bytes
  before the byte kernel).
- Checks: ctest 20/20 in Release, ASan and UBSan; 68 whole-run output
  files byte-identical to dev's; 6 of 6 mutations caught.
- Kernel changes not started: they wait for tidygensel `dev` to have the
  merged speed stack, and for Andrea's go-ahead (task brief).
