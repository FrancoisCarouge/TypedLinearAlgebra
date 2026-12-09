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
#include <cmath>

namespace fcarouge::test {
namespace {
//! @test Verifies the matrix by matrix division operator of a denominator
//! whose first pivot is zero: the solution permutes the rows of the
//! elimination. The quotient times the denominator is the numerator.
[[maybe_unused]] const auto test{[] -> int {
  const matrix<double, 2, 3> lhs{{8., 4., 4.}, {17., 10., 13.}};
  const matrix<double, 3, 3> rhs{{0., 1., 2.}, {1., 0., 1.}, {2., 1., 0.}};

  const matrix<double, 2, 3> quotient{lhs / rhs};

  assert(std::abs(quotient.at<0, 0>() - 1.) < 1e-12);
  assert(std::abs(quotient.at<0, 1>() - 2.) < 1e-12);
  assert(std::abs(quotient.at<0, 2>() - 3.) < 1e-12);
  assert(std::abs(quotient.at<1, 0>() - 4.) < 1e-12);
  assert(std::abs(quotient.at<1, 1>() - 5.) < 1e-12);
  assert(std::abs(quotient.at<1, 2>() - 6.) < 1e-12);

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
