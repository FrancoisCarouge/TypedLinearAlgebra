/* Typed Linear Algebra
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

For more information, please refer to <https://unlicense.org> */

#include "fcarouge/linalg.hpp"

#include <cassert>
#include <chrono>
#include <cstddef>
#include <functional>
#include <mdspan>
#include <tuple>

namespace fcarouge::test {
using representation = double;

namespace {
//! @test Verifies the updating matrix rank-1 update algorithm adds durations to
//! a matrix of time points: the types differ, their scale does not.
[[maybe_unused]] const auto test{[] -> int {
  using seconds = std::chrono::duration<representation>;
  using instant = std::chrono::time_point<std::chrono::system_clock, seconds>;
  using row_indexes = std::tuple<instant, instant>;
  using column_indexes = std::tuple<std::identity, std::identity>;

  representation storage_lhs[2]{1., 2.};
  representation storage_rhs[2]{3., -4.};
  representation storage_addend[4]{10., 20., 30., 40.};
  representation storage_result[4]{};

  std::mdspan span_lhs{&storage_lhs[0], std::extents<std::size_t, 2, 1>{}};
  std::mdspan span_rhs{&storage_rhs[0], std::extents<std::size_t, 2, 1>{}};
  std::mdspan span_addend{&storage_addend[0],
                          std::extents<std::size_t, 2, 2>{}};
  std::mdspan span_result{&storage_result[0],
                          std::extents<std::size_t, 2, 2>{}};

  const column_vector<representation, seconds, seconds> lhs{span_lhs};
  const column_vector<representation, representation, representation> rhs{
      span_rhs};
  const matrix<representation, row_indexes, column_indexes> addend{span_addend};
  matrix<representation, row_indexes, column_indexes> result{span_result};

  matrix_rank_1_update(lhs, rhs, addend, result);

  assert((result.at<0, 0>() == instant{seconds{13.}}));
  assert((result.at<0, 1>() == instant{seconds{16.}}));
  assert((result.at<1, 0>() == instant{seconds{36.}}));
  assert((result.at<1, 1>() == instant{seconds{32.}}));

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
