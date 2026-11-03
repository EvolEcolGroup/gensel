add_executable(unit_tests
  test_runner.cpp
  test_scores.cpp
  test_vcf.cpp
  test_reader.cpp)
target_link_libraries(unit_tests PRIVATE gensel_lib)
target_include_directories(unit_tests PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME unit_tests COMMAND unit_tests
         WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")

# command-line checks that do not need the core
add_test(NAME cli_version COMMAND gensel --version)
add_test(NAME cli_help COMMAND gensel ihs --help)
add_test(NAME cli_no_statistic COMMAND gensel)
add_test(NAME cli_bad_option COMMAND gensel ihs --vcf x.vcf --pmap --bad)
set_tests_properties(cli_no_statistic cli_bad_option PROPERTIES WILL_FAIL TRUE)
