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
#include <mdspan>
#include <tuple>

namespace fcarouge::test {
namespace {
//! @test Verifies the updating matrix rank-1 update algorithm adds to a matrix
//! of another representation than that of the vectors and of the result.
[[maybe_unused]] const auto test{[] -> int {
  using seconds = std::chrono::duration<double>;
  using whole_seconds = std::chrono::duration<int>;
  using scalars = std::tuple<double, double>;

  double storage_lhs[2]{1., 2.};
  double storage_rhs[2]{3., -4.5};
  int storage_addend[4]{10, 20, 30, 40};
  double storage_result[4]{};

  std::mdspan span_lhs{&storage_lhs[0], std::extents<std::size_t, 2, 1>{}};
  std::mdspan span_rhs{&storage_rhs[0], std::extents<std::size_t, 2, 1>{}};
  std::mdspan span_addend{&storage_addend[0],
                          std::extents<std::size_t, 2, 2>{}};
  std::mdspan span_result{&storage_result[0],
                          std::extents<std::size_t, 2, 2>{}};

  const column_vector<double, seconds, seconds> lhs{span_lhs};
  const column_vector<double, double, double> rhs{span_rhs};
  const matrix<int, std::tuple<whole_seconds, whole_seconds>, scalars> addend{
      span_addend};
  matrix<double, std::tuple<seconds, seconds>, scalars> result{span_result};

  matrix_rank_1_update(lhs, rhs, addend, result);

  assert((result.at<0, 0>() == seconds{13.}));
  assert((result.at<0, 1>() == seconds{15.5}));
  assert((result.at<1, 0>() == seconds{36.}));
  assert((result.at<1, 1>() == seconds{31.}));

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
