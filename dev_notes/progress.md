# gensel: progress

Newest entry first. Never rewrite old entries: add a correction as a new
entry.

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
