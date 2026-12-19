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

if(NOT BUILD_TESTING)
  return()
endif()

add_subdirectory("footprint")

if(CMAKE_CROSSCOMPILING)
  return()
endif()

FetchContent_Declare(
  nanobench
  GIT_REPOSITORY "https://github.com/martinus/nanobench.git"
  GIT_SHALLOW TRUE
  SYSTEM
  FIND_PACKAGE_ARGS NAMES nanobench)
FetchContent_MakeAvailable(nanobench)

target_link_libraries(nanobench PRIVATE typed_linear_algebra_options)

# Without benchmarking, each benchmark is built and run at one size only, its
# largest that runs within the test timeout under Valgrind, to verify it still
# compiles and runs: the largest sizes are the first to exceed a compiler limit.
# The mdspan products stop at 32, their 64 size exceeding the timeout on the
# Valgrind runner.
if(BUILD_BENCHMARKING)
  FetchContent_Declare(
    matplotplusplus
    GIT_REPOSITORY "https://github.com/alandefreitas/matplotplusplus.git"
    GIT_SHALLOW TRUE
    SYSTEM
    FIND_PACKAGE_ARGS NAMES matplot)
  FetchContent_MakeAvailable(matplotplusplus)

  set(DEPENDENCIES "")

  bench("compound_assignment" "2" BACKENDS "eigexed" "armadilloxed" "sparse")
  bench("compound_assignment" "4" BACKENDS "eigexed" "armadilloxed" "sparse")
  bench("compound_assignment" "8" BACKENDS "eigexed" "armadilloxed" "sparse")
  bench("compound_assignment" "16" BACKENDS "eigexed" "armadilloxed")
  bench("compound_assignment" "32" BACKENDS "sparse")
endif()

# The type sanitizer exceeds the test time limit on the 32x32 sparse matrices.
bench("compound_assignment" "16" BACKENDS "sparse")
bench("compound_assignment" "32" BACKENDS "eigexed" "armadilloxed")

if(BUILD_BENCHMARKING)
  bench("eigen_product" "1" BACKENDS "eigen")
  bench("eigen_product" "2" BACKENDS "eigen")
  bench("eigen_product" "4" BACKENDS "eigen")
  bench("eigen_product" "8" BACKENDS "eigen")
  bench("eigen_product" "16" BACKENDS "eigen")
  bench("eigen_product" "32" BACKENDS "eigen")
  bench("eigen_product" "64" BACKENDS "eigen")
endif()

bench("eigen_product" "128" BACKENDS "eigen")

if(BUILD_BENCHMARKING)
  bench("typed_eigen_product" "1" BACKENDS "eigexed")
  bench("typed_eigen_product" "2" BACKENDS "eigexed")
  bench("typed_eigen_product" "4" BACKENDS "eigexed")
  bench("typed_eigen_product" "8" BACKENDS "eigexed")
  bench("typed_eigen_product" "16" BACKENDS "eigexed")
  bench("typed_eigen_product" "32" BACKENDS "eigexed")
  bench("typed_eigen_product" "64" BACKENDS "eigexed")
endif()

bench("typed_eigen_product" "128" BACKENDS "eigexed")

if(BUILD_BENCHMARKING)
  bench("mdspan_product" "1" BACKENDS "kokkos")
  bench("mdspan_product" "2" BACKENDS "kokkos")
  bench("mdspan_product" "4" BACKENDS "kokkos")
  bench("mdspan_product" "8" BACKENDS "kokkos")
  bench("mdspan_product" "16" BACKENDS "kokkos")
endif()

bench("mdspan_product" "32" BACKENDS "kokkos")

if(BUILD_BENCHMARKING)
  bench("mdspan_product" "64" BACKENDS "kokkos")
  bench("mdspan_product" "128" BACKENDS "kokkos")
  bench("typed_mdspan_product" "1" BACKENDS "mp_units_std")
  bench("typed_mdspan_product" "2" BACKENDS "mp_units_std")
  bench("typed_mdspan_product" "4" BACKENDS "mp_units_std")
  bench("typed_mdspan_product" "8" BACKENDS "mp_units_std")
  bench("typed_mdspan_product" "16" BACKENDS "mp_units_std")
endif()

bench("typed_mdspan_product" "32" BACKENDS "mp_units_std")

if(BUILD_BENCHMARKING)
  bench("typed_mdspan_product" "64" BACKENDS "mp_units_std")
  bench("typed_mdspan_product" "128" BACKENDS "mp_units_std")
  bench("mdspan_tuple_product" "1" BACKENDS "mp_units_std")
  bench("mdspan_tuple_product" "2" BACKENDS "mp_units_std")
  bench("mdspan_tuple_product" "4" BACKENDS "mp_units_std")
  bench("mdspan_tuple_product" "8" BACKENDS "mp_units_std")
endif()

bench("mdspan_tuple_product" "16" BACKENDS "mp_units_std")

if(BUILD_BENCHMARKING)
  bench("typed_mdspan_tupled_product" "1" BACKENDS "mp_units_std")
  bench("typed_mdspan_tupled_product" "2" BACKENDS "mp_units_std")
  bench("typed_mdspan_tupled_product" "4" BACKENDS "mp_units_std")
  bench("typed_mdspan_tupled_product" "8" BACKENDS "mp_units_std")
endif()

bench("typed_mdspan_tupled_product" "16" BACKENDS "mp_units_std")

if(BUILD_BENCHMARKING)
  add_executable(plot plot.cpp)
  target_link_libraries(
    plot
    PRIVATE Matplot++::matplot typed_linear_algebra_realtime)
  add_test(NAME typed_linear_algebra_plot_bench COMMAND $<TARGET_FILE:plot>)
  set_tests_properties(
    typed_linear_algebra_plot_bench
    PROPERTIES DEPENDS "${DEPENDENCIES}")
endif()
