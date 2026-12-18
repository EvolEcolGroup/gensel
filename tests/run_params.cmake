# Run gensel once with several sets of parameters (options of the items of
# the list, e.g. ihs,ihs:maf=0.1, or --multi-param), then each statistic
# alone with the same parameters, and check that the outputs are
# byte-identical.
# Variables: GENSEL; LIST (the list of statistics); ARGS (the arguments of
# the combined run, separated by '|'); JSON (optional: the text of a
# --multi-param file, written to <W>/params.json and passed to the combined
# run); CASES (the comparisons, separated by '^': each is
# <output of the combined run>!<output of the own run>!<its arguments>,
# the arguments separated by '!', with the output files named after the
# prefix <W>/multi and <W>/one); W (the working directory).
file(REMOVE_RECURSE "${W}")
file(MAKE_DIRECTORY "${W}")
string(REPLACE "|" ";" args "${ARGS}")
if(NOT JSON STREQUAL "")
  file(WRITE "${W}/params.json" "${JSON}")
  list(APPEND args --multi-param "${W}/params.json")
endif()
execute_process(COMMAND "${GENSEL}" ${LIST} ${args}
                        --out "${W}/multi" RESULT_VARIABLE res)
if(NOT res EQUAL 0)
  message(FATAL_ERROR "gensel ${LIST} failed (${res})")
endif()
string(REPLACE "^" ";" cases "${CASES}")
set(i 0)
foreach(c IN LISTS cases)
  string(REPLACE "!" ";" parts "${c}")
  list(GET parts 0 multi_file)
  list(GET parts 1 one_file)
  list(SUBLIST parts 2 -1 one_args)
  execute_process(COMMAND "${GENSEL}" ${one_args}
                          --out "${W}/one${i}" RESULT_VARIABLE res)
  if(NOT res EQUAL 0)
    message(FATAL_ERROR "gensel ${one_args} failed (${res})")
  endif()
  execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files
                          "${W}/multi.${multi_file}" "${W}/one${i}.${one_file}"
                  RESULT_VARIABLE res)
  if(NOT res EQUAL 0)
    message(FATAL_ERROR "${W}/multi.${multi_file} differs from ${W}/one${i}.${one_file}")
  endif()
  math(EXPR i "${i} + 1")
endforeach()
