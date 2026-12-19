# gensel 0.1.4

* An existing output is now replaced on Windows too: a second run with the
  same `--out` stopped with "cannot rename", because `std::rename()` does
  not replace files there (#19). Linux and macOS were not affected.
* Precompiled binaries for Linux (x86-64 and arm64, static), macOS (Apple
  Silicon and Intel, macOS 13.3 or later) and Windows (x86-64) are attached
  to each GitHub release, with their SHA-256 checksums (#19).
* Continuous integration builds gensel and runs its tests on Linux, macOS
  and Windows (#19).
* `NEWS.md` lists the changes of each release.

# gensel 0.1.3

* Genotypes are stored packed, two bits per individual, a quarter of the
  memory of one byte each, and scanned through the kernel's packed input
  (#16).
* The VCF reader works on chunks of about 16 MB, so that their text stays
  in the cache (#16).
* The tidygensel core of tidygensel 0.1.3: faster scans (tidygensel #49-#56),
  with identical results.

# gensel 0.1.2

* Several statistics in one run, e.g. `gensel ihs,nsl,ihh12`, including
  single-population and cross-population statistics together (#11).
* Several sets of parameters in one run: options in the list of statistics
  (`ihs,ihs:maf=0.01`) and selscan's `--multi-param` files (#13).
* The outputs of the populations are formatted and written in parallel (#8),
  and the serial steps of the VCF reader are faster (#9).
* The tidygensel core of tidygensel 0.1.2: iHS and nSL, and XP-EHH and
  XP-nSL, share their EHH curves.

# gensel 0.1.1

* gensel's releases now carry the version of the tidygensel release whose
  core they use (#12). No code changes since 0.1.0.
* The README links to the preprint of Han and Manica (2026) (#10).

# gensel 0.1.0

* First release: a command-line program for iHS, nSL, iHH12, XP-EHH and
  XP-nSL, with the EHH kernel and results layer of tidygensel (a git
  submodule), following the rules of selscan v3.1.0 (#1, #2).
* Multithreaded BGZF decompression and VCF reading (#3), with the bundled
  libdeflate 1.27 and SIMD decoding of the genotypes (#5).
* The faster kernel of tidygensel (#4, #6); very large samples can scan
  faster with fewer threads (#7).
