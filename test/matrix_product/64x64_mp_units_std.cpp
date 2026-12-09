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
#include <cstddef>
#include <mdspan>

namespace fcarouge::test {
using representation = double;

template <auto QuantityReference>
using quantity = mp_units::quantity<QuantityReference, representation>;

using mp_units::si::unit_symbols::m;
using mp_units::si::unit_symbols::m2;

namespace {
//! @brief The count of rows and columns of the square matrices, the product
//! of which has as many terms to check as their count of elements times this
//! size.
constexpr std::size_t size{64};

//! @test Verifies the matrix product algorithm of large matrices, of one meter
//! square and two meters square elements: their elements are checked once per
//! distinct element type, not once per term.
[[maybe_unused]] const auto test{[] -> int {
  using length = quantity<mp_units::isq::length[m]>;
  using area = tla::product<length, length>;
  using indexes = tla::tuple_n_type<length, size>;
  using area_indexes = tla::tuple_n_type<area, size>;

  constexpr auto m4{m2 * m2};

  double storage_a[size * size]{};
  double storage_b[size * size]{};
  double storage_r[size * size]{};

  for (std::size_t index{0}; index < size * size; ++index) {
    storage_a[index] = 1.;
    storage_b[index] = 2.;
  }

  std::mdspan span_a{&storage_a[0], std::extents<std::size_t, size, size>{}};
  std::mdspan span_b{&storage_b[0], std::extents<std::size_t, size, size>{}};
  std::mdspan span_r{&storage_r[0], std::extents<std::size_t, size, size>{}};

  matrix<representation, indexes, indexes> a{span_a};
  matrix<representation, indexes, indexes> b{span_b};
  matrix<representation, area_indexes, area_indexes> r{span_r};

  matrix_product(a, b, r);

  for (std::size_t i{0}; i < size; ++i) {
    for (std::size_t j{0}; j < size; ++j) {
      assert((r(i, j) == 128. * m4));
    }
  }

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
