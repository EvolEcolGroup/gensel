# gensel: progress

Newest entry first. Never rewrite old entries: add a correction as a new
entry.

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
