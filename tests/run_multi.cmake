# Run gensel on several statistics at once, then on each statistic alone,
# and check that the outputs (and nothing else) are byte-identical.
# Variables: GENSEL; STATS (the statistics, separated by '|'); ARGS (the
# arguments shared by all the runs, separated by '|'); MAP_ARGS (added for
# the statistics that use a map: ihs, ihh12, xpehh); NSL_EXT (optional: the
# maximum extension of nSL and XP-nSL, --max-extend-nsl in the run of
# several statistics, --max-extend in their own runs); POPS (the
# populations of the outputs, separated by '|', or empty for XP); W (the
# working directory).
string(REPLACE "|" ";" stats "${STATS}")
string(REPLACE "|" ";" args "${ARGS}")
string(REPLACE "|" ";" map_args "${MAP_ARGS}")
string(REPLACE "|" ";" pops "${POPS}")
string(REPLACE ";" "," stat_list "${stats}")
set(multi_args ${args})
set(uses_map FALSE)
set(nsl_like FALSE)
foreach(s IN LISTS stats)
  if(s STREQUAL "ihs" OR s STREQUAL "ihh12" OR s STREQUAL "xpehh")
    set(uses_map TRUE)
  else()
    set(nsl_like TRUE)
  endif()
endforeach()
if(uses_map)
  list(APPEND multi_args ${map_args})
endif()
if(NOT NSL_EXT STREQUAL "" AND nsl_like)
  list(APPEND multi_args --max-extend-nsl ${NSL_EXT})
endif()
file(REMOVE_RECURSE "${W}")
file(MAKE_DIRECTORY "${W}")
execute_process(COMMAND "${GENSEL}" ${stat_list} ${multi_args}
                        --out "${W}/multi" RESULT_VARIABLE res)
if(NOT res EQUAL 0)
  message(FATAL_ERROR "gensel ${stat_list} failed (${res})")
endif()
foreach(s IN LISTS stats)
  set(one_args ${args})
  if(s STREQUAL "ihs" OR s STREQUAL "ihh12" OR s STREQUAL "xpehh")
    list(APPEND one_args ${map_args})
  elseif(NOT NSL_EXT STREQUAL "")
    list(APPEND one_args --max-extend ${NSL_EXT})
  endif()
  execute_process(COMMAND "${GENSEL}" ${s} ${one_args} --out "${W}/one"
                  RESULT_VARIABLE res)
  if(NOT res EQUAL 0)
    message(FATAL_ERROR "gensel ${s} failed (${res})")
  endif()
  if(pops)
    set(names "")
    foreach(p IN LISTS pops)
      list(APPEND names "${p}.${s}.tsv")
    endforeach()
  else()
    set(names "${s}.tsv")
  endif()
  foreach(n IN LISTS names)
    execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files
                            "${W}/multi.${n}" "${W}/one.${n}"
                    RESULT_VARIABLE res)
    if(NOT res EQUAL 0)
      message(FATAL_ERROR "${W}/multi.${n} differs from ${W}/one.${n}")
    endif()
  endforeach()
  if(NOT EXISTS "${W}/multi.${s}.log")
    message(FATAL_ERROR "${W}/multi.${s}.log was not written")
  endif()
endforeach()
