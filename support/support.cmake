#[[ Typed Linear Algebra
Version 0.5.0
https://github.com/FrancoisCarouge/TypedLinearAlgebra

SPDX-License-Identifier: Unlicense

This is free and unencumbered software released into the public domain.

Anyone is free to copy, modify, publish, use, compile, sell, or
distribute this software, either in source code form or as a compiled
binary, for any purpose, commercial or non-commercial, and by any
means.

In jurisdictions that recognize copyright laws, the author or authors
of this software dedicate any and all copyright interest in the
software to the public domain. We make this dedication for the benefit
of the public at large and to the detriment of our heirs and
successors. We intend this dedication to be an overt act of
relinquishment in perpetuity of all present and future rights to this
software under copyright law.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
IN NO EVENT SHALL THE AUTHORS BE LIABLE FOR ANY CLAIM, DAMAGES OR
OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE,
ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
OTHER DEALINGS IN THE SOFTWARE.

For more information, please refer to <https://unlicense.org> ]]

if(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
  # Workaround: CMake does not record MSVC as supporting the C++26 language
  # dialect yet, so requesting it through `CMAKE_CXX_STANDARD` hard-fails
  # configuration, including inside fetched dependencies' own checks (for
  # example mp-units' `check_cxx_feature_supported`). Leave the standard unset
  # on MSVC and rely on `/std:c++latest`, set in `support/CMakeLists.txt`, to
  # opt in to C++26 features directly.
  unset(CMAKE_CXX_STANDARD)
endif()

check_ipo_supported(RESULT IPO_SUPPORTED OUTPUT _)

# Interprocedural optimization defaults on for the benchmark drivers, unless
# explicitly disabled: coverage instrumentation produces no data from link-time
# optimized objects, and static analysis captures the compilation of each
# translation unit and has no use for them.
if(DEFINED CMAKE_INTERPROCEDURAL_OPTIMIZATION
   AND NOT CMAKE_INTERPROCEDURAL_OPTIMIZATION)
  set(IPO_SUPPORTED OFF)
endif()

# Add a given benchmark.
#
# * NAME The name of the benchmark file without extension.
# * SIZE The size factor under measurement.
# * BACKENDS Optional list of backends to use against the benchmark.
function(bench NAME SIZE)
  set(multiValueArgs BACKENDS)
  cmake_parse_arguments(PARSE_ARGV 0 TEST "" "${oneValueArgs}"
                        "${multiValueArgs}")

  get_filename_component(CALLER "${CMAKE_CURRENT_SOURCE_DIR}" NAME)

  foreach(BACKEND IN ITEMS ${TEST_BACKENDS})
    configure_file("${NAME}.cpp" "${NAME}_${SIZE}.cpp")
    add_executable(
      typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_${SIZE}_bench_driver
      "${NAME}_${SIZE}.cpp")
    target_link_libraries(
      typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_${SIZE}_bench_driver
      PRIVATE
        tlinalg typed_linear_algebra_realtime typed_linear_algebra_options
        typed_linear_algebra_${BACKEND} nanobench::nanobench)
    if(IPO_SUPPORTED)
      set_target_properties(
        typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_${SIZE}_bench_driver
        PROPERTIES INTERPROCEDURAL_OPTIMIZATION TRUE)
    endif()
    separate_arguments(TEST_COMMAND UNIX_COMMAND $ENV{COMMAND})
    add_test(
      NAME typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_${SIZE}_bench
      COMMAND
        ${TEST_COMMAND}
        $<TARGET_FILE:typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_${SIZE}_bench_driver>
    )
    if(DEFINED DEPENDENCIES)
      list(APPEND DEPENDENCIES
           "typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_${SIZE}_bench")
    endif()
  endforeach()

  if(DEFINED DEPENDENCIES)
    set(DEPENDENCIES "${DEPENDENCIES}" PARENT_SCOPE)
  endif()
endfunction(bench)

# Add a given compile-time-only test.
#
# The test passes when its file compiles: its verifications are static
# assertions. No executable is linked nor run. The test is named as a run-time
# test is: `typed_linear_algebra_<backend>_<directory>_<name>_pass`.
#
# * NAME The name of the test file without extension.
# * BACKENDS Optional list of backends to use against the test.
function(build NAME)
  set(multiValueArgs BACKENDS)
  cmake_parse_arguments(PARSE_ARGV 0 TEST "" "${oneValueArgs}"
                        "${multiValueArgs}")

  get_filename_component(CALLER "${CMAKE_CURRENT_SOURCE_DIR}" NAME)

  foreach(BACKEND IN ITEMS ${TEST_BACKENDS})
    add_library(
      typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_build_driver
      OBJECT "${NAME}.cpp")
    target_link_libraries(
      typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_build_driver
      PRIVATE
        tlinalg typed_linear_algebra_options typed_linear_algebra_${BACKEND})
    set_target_properties(
      typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_build_driver
      PROPERTIES EXCLUDE_FROM_ALL TRUE)
    add_test(
      NAME typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_pass
      COMMAND
        ${CMAKE_COMMAND}
        --build
        ${CMAKE_BINARY_DIR}
        --config
        $<CONFIG>
        --target
        typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_build_driver)
    set_tests_properties(
      typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_pass
      PROPERTIES RESOURCE_LOCK "typed_linear_algebra_build_tree")
  endforeach()
endfunction(build)

# Add a given compile-fail test.
#
# The test passes when its file fails to compile. No executable is linked nor
# run, so only a compilation error makes it pass.
#
# * NAME The name of the test file without extension.
# * BACKENDS Optional list of backends to use against the test.
function(fail NAME)
  set(multiValueArgs BACKENDS)
  cmake_parse_arguments(PARSE_ARGV 0 TEST "" "${oneValueArgs}"
                        "${multiValueArgs}")

  get_filename_component(CALLER "${CMAKE_CURRENT_SOURCE_DIR}" NAME)

  foreach(BACKEND IN ITEMS ${TEST_BACKENDS})
    add_library(
      typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_driver
      OBJECT "${NAME}.cpp")
    target_link_libraries(
      typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_driver
      PRIVATE
        tlinalg typed_linear_algebra_options typed_linear_algebra_${BACKEND})
    set_target_properties(
      typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_driver
      PROPERTIES EXCLUDE_FROM_ALL TRUE)
    add_test(
      NAME typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}
      COMMAND
        ${CMAKE_COMMAND}
        --build
        ${CMAKE_BINARY_DIR}
        --config
        $<CONFIG>
        --target
        typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_driver)
    set_tests_properties(
      typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}
      PROPERTIES RESOURCE_LOCK "typed_linear_algebra_build_tree" WILL_FAIL TRUE)
  endforeach()
endfunction(fail)

# Add a given run-time test.
#
# The test passes when its file compiles, links, and runs to completion: its
# verifications are assertions. The test is named after the backend, the
# directory it is declared in, and its file name:
# `typed_linear_algebra_<backend>_<directory>_<name>_pass`.
#
# * NAME The name of the test file without extension.
# * BACKENDS Optional list of backends to use against the test.
function(pass NAME)
  set(multiValueArgs BACKENDS)
  cmake_parse_arguments(PARSE_ARGV 0 TEST "" "${oneValueArgs}"
                        "${multiValueArgs}")

  get_filename_component(CALLER "${CMAKE_CURRENT_SOURCE_DIR}" NAME)

  foreach(BACKEND IN ITEMS ${TEST_BACKENDS})
    add_executable(typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_pass_driver
                   "${NAME}.cpp")
    target_link_libraries(
      typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_pass_driver
      PRIVATE
        tlinalg typed_linear_algebra_main typed_linear_algebra_options
        typed_linear_algebra_${BACKEND})
    separate_arguments(TEST_COMMAND UNIX_COMMAND $ENV{COMMAND})
    add_test(
      NAME typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_pass
      COMMAND
        ${TEST_COMMAND}
        $<TARGET_FILE:typed_linear_algebra_${BACKEND}_${CALLER}_${NAME}_pass_driver>
    )
  endforeach()
endfunction(pass)

# Add a given sample.
#
# The sample is a run-time test named `typed_linear_algebra_sample_<name>`.
#
# * NAME The name of the sample file without extension.
# * BACKENDS The backends the sample is written for, linked into it.
function(sample NAME)
  set(multiValueArgs BACKENDS)
  cmake_parse_arguments(PARSE_ARGV 0 SAMPLE "" "${oneValueArgs}"
                        "${multiValueArgs}")

  list(TRANSFORM SAMPLE_BACKENDS PREPEND "typed_linear_algebra_")
  add_executable(typed_linear_algebra_sample_${NAME}_driver "${NAME}.cpp")
  target_link_libraries(
    typed_linear_algebra_sample_${NAME}_driver
    PRIVATE
      tlinalg typed_linear_algebra_options typed_linear_algebra_main
      ${SAMPLE_BACKENDS})
  separate_arguments(SAMPLE_COMMAND UNIX_COMMAND $ENV{COMMAND})
  add_test(
    NAME typed_linear_algebra_sample_${NAME}
    COMMAND
      ${SAMPLE_COMMAND}
      $<TARGET_FILE:typed_linear_algebra_sample_${NAME}_driver>)
endfunction(sample)
