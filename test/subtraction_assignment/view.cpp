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

#include <array>
#include <cassert>

namespace fcarouge::test {
namespace {
using matrix2 = matrix<double, 2, 1>;
using view = typed_matrix<Eigen::Map<matrix2::matrix>, matrix2::row_indexes,
                          matrix2::column_indexes>;
using constant_view =
    typed_matrix<Eigen::Map<const matrix2::matrix>, matrix2::row_indexes,
                 matrix2::column_indexes>;

template <typename Lhs, typename Rhs>
concept assignable_by = requires(Lhs lhs, Rhs rhs) { lhs -= rhs; };

static_assert(assignable_by<view, matrix2>);
static_assert(not assignable_by<constant_view, matrix2>);
static_assert(not assignable_by<decltype(matrix2{} + matrix2{}), matrix2>);
} // namespace

namespace {
//! @test Verifies the subtraction assignment operator writes through a view,
//! and rejects a view of constant elements and an expression.
[[maybe_unused]] const auto test{[] -> int {
  std::array<double, 2> storage{5., 8.};
  view a{Eigen::Map<matrix2::matrix>{storage.data()}};
  const matrix2 b{3., 4.};

  a -= b;

  assert(storage[0] == 2.);
  assert(storage[1] == 4.);

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
