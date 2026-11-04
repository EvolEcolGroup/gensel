cmake_minimum_required(VERSION 3.17)

# -O2 by default for release builds (CMake's default is -O3); set
# CMAKE_CXX_FLAGS_RELEASE to override
set(CMAKE_CXX_FLAGS_RELEASE "-O2 -DNDEBUG" CACHE STRING
    "Flags used by the C++ compiler during release builds")

project(gensel VERSION 0.1.0 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# The C++ code shared with tidygensel, from the submodule external/tidygensel:
# the EHH kernel (src/ehh_core.h and src/ehh_core.cpp) and the results layer
# around it (src/ehh_results.h and src/ehh_results.cpp: loci, kernel
# parameters, scores, statuses, standardisation). GENSEL_PLACEHOLDER_CORE
# builds gensel with a copy of the kernel's interface and a stub whose scans
# fail at run time, so that the rest can be built and tested without the
# kernel.
option(GENSEL_PLACEHOLDER_CORE
       "Build with the placeholder core (no scans; for development)" OFF)
set(GENSEL_CORE_DIR "${PROJECT_SOURCE_DIR}/external/tidygensel/src" CACHE PATH
    "Directory with the tidygensel core (ehh_core.* and ehh_results.*)")
option(GENSEL_BUILD_TESTS "Build the unit tests" ON)

find_package(ZLIB REQUIRED)
find_package(OpenMP)
if(NOT OpenMP_CXX_FOUND)
  message(WARNING "OpenMP not found: gensel will run on a single thread")
endif()

if(GENSEL_PLACEHOLDER_CORE)
  message(WARNING "Building with the placeholder core: scans will fail")
  set(CORE_INCLUDE_DIR "${PROJECT_SOURCE_DIR}/placeholder")
  set(CORE_SOURCES "${PROJECT_SOURCE_DIR}/placeholder/ehh_core_stub.cpp")
  set(CORE_VERSION "placeholder")
else()
  foreach(f ehh_core.h ehh_core.cpp ehh_results.h ehh_results.cpp)
    if(NOT EXISTS "${GENSEL_CORE_DIR}/${f}")
      message(FATAL_ERROR
        "The tidygensel core was not found in ${GENSEL_CORE_DIR} (no ${f}).\n"
        "Run 'git submodule update --init' (the submodule must be on a "
        "version of tidygensel with src/ehh_core.cpp and "
        "src/ehh_results.cpp), set GENSEL_CORE_DIR, or configure with "
        "-DGENSEL_PLACEHOLDER_CORE=ON to build without it.")
    endif()
  endforeach()
  set(CORE_INCLUDE_DIR "${GENSEL_CORE_DIR}")
  set(CORE_SOURCES "${GENSEL_CORE_DIR}/ehh_core.cpp"
                   "${GENSEL_CORE_DIR}/ehh_results.cpp")
  # the version of the core: the commit of the tidygensel submodule
  set(CORE_VERSION "unknown")
  find_package(Git QUIET)
  if(GIT_FOUND)
    execute_process(
      COMMAND "${GIT_EXECUTABLE}" -C "${GENSEL_CORE_DIR}" describe --always
              --dirty --abbrev=10
      OUTPUT_VARIABLE CORE_VERSION_GIT
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_QUIET
      RESULT_VARIABLE CORE_VERSION_RESULT)
    if(CORE_VERSION_RESULT EQUAL 0 AND CORE_VERSION_GIT)
      set(CORE_VERSION "${CORE_VERSION_GIT}")
    endif()
  endif()
endif()
message(STATUS "tidygensel core: ${CORE_INCLUDE_DIR} (${CORE_VERSION})")

# everything except main(), shared by the program and the tests
add_library(gensel_lib STATIC
  src/genetic_map.cpp
  src/options.cpp
  src/output.cpp
  src/reader.cpp
  src/samples.cpp
  src/scan.cpp
  src/scores.cpp
  src/util.cpp
  src/vcf.cpp
  ${CORE_SOURCES})
target_include_directories(gensel_lib PUBLIC
  "${PROJECT_SOURCE_DIR}/src" "${CORE_INCLUDE_DIR}")
target_compile_definitions(gensel_lib PRIVATE
  GENSEL_VERSION="${PROJECT_VERSION}"
  GENSEL_CORE_VERSION="${CORE_VERSION}")
target_link_libraries(gensel_lib PUBLIC ZLIB::ZLIB)
if(OpenMP_CXX_FOUND)
  target_link_libraries(gensel_lib PUBLIC OpenMP::OpenMP_CXX)
endif()
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(gensel_lib PRIVATE -Wall -Wextra)
endif()

# On Intel CPUs affected by the "JCC erratum", the speed of the hot loops of
# the core depends on where they fall relative to 32-byte boundaries, which
# changes with unrelated edits; this assembler option removes the
# sensitivity (see dev/implementation.md, section 3.1, in tidygensel)
include(CheckCXXCompilerFlag)
option(GENSEL_JCC_MITIGATION
  "Keep branches within 32-byte boundaries (x86-64 assemblers)" ON)
if(GENSEL_JCC_MITIGATION AND CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64")
  check_cxx_compiler_flag("-Wa,-mbranches-within-32B-boundaries"
    GENSEL_HAS_JCC_FLAG)
  if(GENSEL_HAS_JCC_FLAG)
    target_compile_options(gensel_lib PRIVATE
      "-Wa,-mbranches-within-32B-boundaries")
  endif()
endif()

add_executable(gensel src/main.cpp)
target_link_libraries(gensel PRIVATE gensel_lib)

install(TARGETS gensel RUNTIME DESTINATION bin)

if(GENSEL_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
