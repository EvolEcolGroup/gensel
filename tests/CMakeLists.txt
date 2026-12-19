add_executable(unit_tests
  test_runner.cpp
  test_scores.cpp
  test_vcf.cpp
  test_reader.cpp)
target_link_libraries(unit_tests PRIVATE gensel_lib)
target_include_directories(unit_tests PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME unit_tests COMMAND unit_tests
         WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")

# command-line checks
add_test(NAME cli_version COMMAND gensel --version)
add_test(NAME cli_help COMMAND gensel ihs --help)
add_test(NAME cli_no_statistic COMMAND gensel)
add_test(NAME cli_bad_option COMMAND gensel ihs --vcf x.vcf --pmap --bad)
set_tests_properties(cli_no_statistic cli_bad_option PROPERTIES WILL_FAIL TRUE)

# regression tests: gensel on tidygensel's example data (tests/data) against
# the results of tidygensel (tests/data/expected, made by
# tests/data/make_expected.R); optional argument: the number of runs (2: the
# second run replaces the outputs of the first)
add_executable(compare_tsv compare_tsv.cpp)
target_link_libraries(compare_tsv PRIVATE gensel_lib)
set(D "${CMAKE_CURRENT_SOURCE_DIR}/data")
set(W "${CMAKE_CURRENT_BINARY_DIR}/regression")
file(MAKE_DIRECTORY "${W}")
function(regression_test name args outputs expected)
  add_test(NAME ${name}
           COMMAND "${CMAKE_COMMAND}" -DGENSEL=$<TARGET_FILE:gensel>
                   -DCOMPARE=$<TARGET_FILE:compare_tsv>
                   "-DARGS=${args}" "-DOUTPUTS=${outputs}"
                   "-DEXPECTED=${expected}" "-DRUNS=${ARGV4}"
                   -P "${CMAKE_CURRENT_SOURCE_DIR}/run_regression.cmake")
endfunction()
set(IN "--vcf|${D}/example.vcf.gz|--pops|${D}/example.pops|--all-loci|--quiet")
regression_test(regression_ihs
  "ihs|${IN}|--map|${D}/example.map.gz|--out|${W}/ihs"
  "${W}/ihs.pop1.ihs.tsv|${W}/ihs.pop2.ihs.tsv"
  "${D}/expected/pop1.ihs.tsv.gz|${D}/expected/pop2.ihs.tsv.gz")
regression_test(regression_ihs_pmap
  "ihs|${IN}|--pmap|--maf|0.1|--trunc-ok|--alt|--bins|20|--out|${W}/ihsp"
  "${W}/ihsp.pop1.ihs.tsv|${W}/ihsp.pop2.ihs.tsv"
  "${D}/expected/pop1.ihs_pmap.tsv.gz|${D}/expected/pop2.ihs_pmap.tsv.gz")
regression_test(regression_nsl_unphased
  "nsl|${IN}|--unphased|--threads|2|--out|${W}/r"
  "${W}/r.pop1.nsl.tsv|${W}/r.pop2.nsl.tsv"
  "${D}/expected/pop1.nsl_unphased.tsv.gz|${D}/expected/pop2.nsl_unphased.tsv.gz")
regression_test(regression_overwrite
  "nsl|${IN}|--unphased|--out|${W}/again"
  "${W}/again.pop1.nsl.tsv|${W}/again.pop2.nsl.tsv"
  "${D}/expected/pop1.nsl_unphased.tsv.gz|${D}/expected/pop2.nsl_unphased.tsv.gz" 2)
regression_test(regression_ihh12
  "ihh12|${IN}|--map|${D}/example.map.gz|--out|${W}/r"
  "${W}/r.pop1.ihh12.tsv|${W}/r.pop2.ihh12.tsv"
  "${D}/expected/pop1.ihh12.tsv.gz|${D}/expected/pop2.ihh12.tsv.gz")
regression_test(regression_xpehh
  "xpehh|${IN}|--map|${D}/example.map.gz|--pop-a|pop1|--pop-b|pop2|--out|${W}/r"
  "${W}/r.xpehh.tsv" "${D}/expected/xpehh.tsv.gz")
regression_test(regression_xpnsl_unphased
  "xpnsl|${IN}|--unphased|--threads|3|--min-chunk|100|--out|${W}/r"
  "${W}/r.xpnsl.tsv" "${D}/expected/xpnsl_unphased.tsv.gz")

# several statistics in one run (gensel ihs,nsl,ihh12): each output must be
# byte-identical to that of the statistic's own run
# (optional arguments: those of only the single-population statistics, and
# those of only the XP statistics)
function(multi_test name stats args map_args nsl_ext pops)
  add_test(NAME ${name}
           COMMAND "${CMAKE_COMMAND}" -DGENSEL=$<TARGET_FILE:gensel>
                   "-DSTATS=${stats}" "-DARGS=${args}"
                   "-DMAP_ARGS=${map_args}" "-DNSL_EXT=${nsl_ext}"
                   "-DPOPS=${pops}" "-DSINGLE_ARGS=${ARGV6}"
                   "-DXP_ARGS=${ARGV7}" "-DW=${W}/${name}"
                   -P "${CMAKE_CURRENT_SOURCE_DIR}/run_multi.cmake")
endfunction()
set(MAP "--map|${D}/example.map.gz")
multi_test(multi_ihs_nsl_ihh12 "ihs|nsl|ihh12" "${IN}|--threads|2"
  "${MAP}" "50" "pop1|pop2")
multi_test(multi_unphased_pmap "nsl|ihs" "${IN}|--unphased|--maf|0.1|--alt|--trunc-ok"
  "--pmap" "" "pop1|pop2")
multi_test(multi_xp "xpehh|xpnsl"
  "${IN}|--pop-a|pop2|--pop-b|pop1|--threads|3|--min-chunk|100"
  "${MAP}" "" "")
# both kinds of statistics in one run: one reading, one pass per kind
multi_test(multi_mixed "ihs|xpnsl|nsl|xpehh" "${IN}|--threads|2"
  "${MAP}" "40" "pop1|pop2" "--maf|0.1" "--pop-a|pop2|--pop-b|pop1")
# (iHH12 with XP-nSL on one population and the pair; unphased iHS with XP)
multi_test(multi_mixed_pop "ihh12|xpnsl" "${IN}"
  "${MAP}" "" "pop1" "--pop|pop1" "--pop-a|pop1|--pop-b|pop2")
multi_test(multi_mixed_unphased "xpehh|ihs" "${IN}|--unphased|--threads|3|--min-chunk|100"
  "--pmap" "" "pop1|pop2" "" "--pop-a|pop1|--pop-b|pop2")

# several sets of parameters in one run (ihs,ihs:maf=0.1, --multi-param):
# each output byte-identical to that of the statistic's own run with the
# same parameters
function(params_test name list args json cases)
  add_test(NAME ${name}
           COMMAND "${CMAKE_COMMAND}" -DGENSEL=$<TARGET_FILE:gensel>
                   "-DLIST=${list}" "-DARGS=${args}" "-DJSON=${json}"
                   "-DCASES=${cases}" "-DW=${W}/${name}"
                   -P "${CMAKE_CURRENT_SOURCE_DIR}/run_params.cmake")
endfunction()
set(V "--vcf!${D}/example.vcf.gz!--pops!${D}/example.pops!--all-loci!--quiet")
set(VM "${V}!--map!${D}/example.map.gz")
params_test(params_inline
  "ihs,ihs:maf=0.1,nsl:max-extend=40:alt,ihs:keep-low-freq:name=k,ihh12:cutoff=0.1:trunc-ok"
  "${IN}|--map|${D}/example.map.gz|--threads|2" ""
  "pop1.ihs.tsv!pop1.ihs.tsv!ihs!${VM}!--threads!2^\
pop2.ihs_maf0.1.tsv!pop2.ihs.tsv!ihs!${VM}!--maf!0.1^\
pop1.ihs_maf0.1.tsv!pop1.ihs.tsv!ihs!${VM}!--maf!0.1^\
pop1.nsl_max-extend40_alt.tsv!pop1.nsl.tsv!nsl!${V}!--max-extend!40!--alt^\
pop2.k.tsv!pop2.ihs.tsv!ihs!${VM}!--keep-low-freq^\
pop1.ihh12_cutoff0.1_trunc-ok.tsv!pop1.ihh12.tsv!ihh12!${VM}!--cutoff!0.1!--trunc-ok")
params_test(params_multi_param_mixed
  "ihs,xpehh:cutoff=0.1,xpnsl,nsl:maf=0.2"
  "${IN}|--pmap|--pop-a|pop2|--pop-b|pop1|--threads|3|--min-chunk|100"
  "{\"params\": [{\"maf\": 0.1, \"cutoff\": 0.2}, {\"max-extend\": 200000, \"max-extend-nsl\": 30}]}"
  "pconfig0.pop1.ihs.tsv!pop1.ihs.tsv!ihs!${V}!--pmap!--maf!0.1!--cutoff!0.2^\
pconfig0.xpehh_cutoff0.1.tsv!xpehh.tsv!xpehh!${V}!--pmap!--pop-a!pop2!--pop-b!pop1!--cutoff!0.1^\
pconfig0.xpnsl.tsv!xpnsl.tsv!xpnsl!${V}!--pop-a!pop2!--pop-b!pop1!--cutoff!0.2^\
pconfig0.pop2.nsl_maf0.2.tsv!pop2.nsl.tsv!nsl!${V}!--maf!0.2^\
pconfig1.pop2.ihs.tsv!pop2.ihs.tsv!ihs!${V}!--pmap!--max-extend!200000^\
pconfig1.xpnsl.tsv!xpnsl.tsv!xpnsl!${V}!--pop-a!pop2!--pop-b!pop1!--max-extend!30^\
pconfig1.pop1.nsl_maf0.2.tsv!pop1.nsl.tsv!nsl!${V}!--maf!0.2!--max-extend!30")
params_test(params_unphased
  "nsl,nsl:maf=0.2:name=n2,ihs:maf=0.2"
  "${IN}|--pmap|--unphased|--threads|3|--min-chunk|100" ""
  "pop1.nsl.tsv!pop1.nsl.tsv!nsl!${V}!--unphased^\
pop2.n2.tsv!pop2.nsl.tsv!nsl!${V}!--unphased!--maf!0.2^\
pop2.ihs_maf0.2.tsv!pop2.ihs.tsv!ihs!${V}!--pmap!--unphased!--maf!0.2")

# end-to-end comparison with tidygensel (needs R with the tidygensel and
# tidypopgen packages; set R_LIBS if they are in a private library)
option(GENSEL_E2E_TESTS "Compare gensel with tidygensel (needs R)" OFF)
set(GENSEL_E2E_SELSCAN_INPUTS "" CACHE FILEPATH
    "inputs.rds of selscan's example data (tidygensel data-raw/selscan/prepare_inputs.R), optional")
if(GENSEL_E2E_TESTS)
  find_program(RSCRIPT Rscript REQUIRED)
  add_test(NAME e2e_tidygensel
           COMMAND "${RSCRIPT}" "${CMAKE_CURRENT_SOURCE_DIR}/e2e/compare_tidygensel.R"
                   $<TARGET_FILE:gensel> "${CMAKE_CURRENT_BINARY_DIR}/e2e_work"
                   "${GENSEL_E2E_SELSCAN_INPUTS}")
endif()
