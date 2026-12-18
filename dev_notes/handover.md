# gensel: handover

Updated 2026-12-18 (laptopX1gen14). For the next session: read this and
`summary.md` first. History is in `progress.md`; designs are in the topic
documents listed in `README.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `feat/packed-genotypes` | packed genotypes: population-ordered rows, packed reader (temporary expansion to bytes in `scan.cpp`) | `dev` (`86c13fa`) | no | no |

The kernel side will be a branch of tidygensel, from `dev` once it has the
merged speed stack (see task 1).

## Next tasks

### 1. **P1** [claude] Add the packed input to the kernel (tidygensel)

- **Wait for:** Andrea's go-ahead, once tidygensel `dev` has the merged
  stack (iHH12 sharing the curve pass, binned decay guesses, reuse of
  neighbouring cores; PR #50, AVX2, is in). Then `git fetch`, branch
  `perf/packed-input` from `origin/dev`, and check it is up to date.
- **Read first:** `dev_notes/packed_genotypes.md` (here); in tidygensel
  `src/README.md`, `dev_notes/implementation.md`, and `src/ehh_core.cpp`:
  `Pbwt::update*`, `Decoder`, `RowAccess`, `run_sweep()`, `run_tasks()`.
- **Do:** `PackedGenotypeMatrix` and the packed `validate_tasks()` /
  `run_scan()` overloads; a column source (byte / packed) as a template
  parameter of the sweep and of the warm-up passes; split
  `update_2_packed()` into packing and `update_2_bits()`; SIMD expansions
  (scalar, SSE2, AVX2); an internal Rcpp entry for the tests; a testthat
  test comparing packed and byte inputs under every forced SIMD path;
  version bump and NEWS item.
- **Check:** tidygensel's 2240+ tests; `benchmarks/save_outputs.R` and
  `compare_outputs.R` at tolerance 0; each new test fails on a mutation.
- **Done when:** a PR into tidygensel `dev` is ready (not opened without
  Andrea's go-ahead).

### 2. **P1** [claude] Switch gensel to the packed kernel

- **Branch:** `feat/packed-genotypes`; point `GENSEL_CORE_DIR` (or the
  submodule `external/tidygensel`) at the kernel branch.
- **Do:** in `scan.cpp`, replace the temporary expansion with
  `ehh::PackedGenotypeMatrix{...}` and the packed `run_scan()` (no
  `ByteCode`); drop `make_byte_code()` if unused.
- **Check:** ctest in Release, Debug+ASan, Debug+UBSan; whole runs against
  dev with `cmp` (the recipe in `packed_genotypes.md`, "Numbers"); real
  VCFs on manica01.

### 3. **P2** [desktop] Time packed against bytes on manica01

- See the desktop queue.

## Desktop queue

### Packed against byte genotypes

- **Branch and set-up:** release builds of gensel dev and of
  `feat/packed-genotypes` (with the kernel branch), installed under
  `~/project_temp/claude/gensel/` on manica01; data in
  `~/project_temp/claude/tidygensel/bench/gt/` (chr19, chr1, xp_chr1,
  scale_100k, scale_500k).
- **Run:** a detached driver script with DONE markers, balanced alternated
  rounds (A B B A A B), `perf stat -e cycles:u,instructions:u` beside the
  wall times, peak RSS (`/usr/bin/time -v`); 1 thread `taskset -c 2`,
  8 threads `taskset -c 0-7` with `OMP_PROC_BIND=close OMP_PLACES=cores`.
  Also the 26-population runs of 1000 Genomes with `--pops`, compared with
  `cmp`.
- **Before:** ListAgents, ask the other sessions to pause (the autogeoref
  session was waiting for manica01 on 2026-12-18), wait for each to confirm;
  tell them when done.
- **Results:** the numbers in `packed_genotypes.md`, "Numbers"; a progress
  entry.

## Backlog

- Decode VCF genotypes straight into packed bits (the SIMD decoder of
  `decode_fixed_width()` already has the two alleles of 16 genotypes in
  registers), skipping the byte column; only if the reader shows up in the
  timings.
- tidygensel could pack its FBM once per scan to use the packed input too;
  only if the timings show a gain worth the extra memory.
