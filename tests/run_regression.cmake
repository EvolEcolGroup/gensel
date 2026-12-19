# Run gensel and compare its outputs with the expected ones.
# Variables: GENSEL, COMPARE (compare_tsv), ARGS (arguments of gensel, a
# list separated by '|'), OUTPUTS and EXPECTED (lists separated by '|', the
# outputs written by gensel and the expected files); RUNS (optional): run
# gensel this many times (default 1), e.g. 2 to check that a run replaces the
# outputs of an earlier one.
string(REPLACE "|" ";" args "${ARGS}")
string(REPLACE "|" ";" outputs "${OUTPUTS}")
string(REPLACE "|" ";" expected "${EXPECTED}")
foreach(f IN LISTS outputs)
  file(REMOVE "${f}")
endforeach()
if(NOT RUNS)
  set(RUNS 1)
endif()
foreach(run RANGE 1 ${RUNS})
  execute_process(COMMAND "${GENSEL}" ${args} RESULT_VARIABLE res)
  if(NOT res EQUAL 0)
    message(FATAL_ERROR "gensel failed (${res}, run ${run})")
  endif()
endforeach()
foreach(out exp IN ZIP_LISTS outputs expected)
  execute_process(COMMAND "${COMPARE}" "${exp}" "${out}" RESULT_VARIABLE res)
  if(NOT res EQUAL 0)
    message(FATAL_ERROR "${out} differs from ${exp}")
  endif()
endforeach()
