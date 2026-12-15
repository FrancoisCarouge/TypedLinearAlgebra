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
#include <tuple>

namespace fcarouge::test {
using representation = double;
using mp_units::one;
using mp_units::si::unit_symbols::m;
using mp_units::si::unit_symbols::s;

namespace {
//! @test Verifies the multiplication assignment operator of a row vector of
//! distinct types by a matrix of distinct types keeping them.
[[maybe_unused]] const auto test{[] -> int {
  using position = mp_units::quantity<mp_units::isq::length[m], representation>;
  using velocity =
      mp_units::quantity<mp_units::isq::velocity[m / s], representation>;
  using per_position = mp_units::quantity<one / m, representation>;
  using per_velocity = mp_units::quantity<s / m, representation>;

  row_vector<representation, position, velocity> a{1. * m, 2. * m / s};
  matrix<representation, std::tuple<per_position, per_velocity>,
         std::tuple<position, velocity>>
      b;

  b.at<0, 0>(3. * one);
  b.at<0, 1>(4. * one / s);
  b.at<1, 0>(5. * s);
  b.at<1, 1>(6. * one);

  a *= b;

  assert((13. * m == a.at<0>()));
  assert((16. * m / s == a.at<1>()));

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
