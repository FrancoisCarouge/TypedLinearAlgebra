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
#include <chrono>
#include <cstddef>
#include <mdspan>
#include <ratio>

namespace fcarouge::test {
using representation = unsigned int;
namespace {
//! @test Verifies the subtraction assignment operator with the mdspan backend
//! of unsigned elements, which have no negative scale.
[[maybe_unused]] const auto test{[] -> int {
  using first = std::chrono::duration<representation>;
  using second = std::chrono::duration<representation, std::ratio<60>>;

  std::array<representation, 2> storage_a{};
  std::array<representation, 2> storage_b{};

  row_vector<representation, first, second> a{
      std::mdspan{storage_a.data(), std::extents<std::size_t, 1, 2>{}}};
  row_vector<representation, first, second> b{
      std::mdspan{storage_b.data(), std::extents<std::size_t, 1, 2>{}}};

  a.at<0>(first{5U});
  a.at<1>(second{8U});
  b.at<0>(first{3U});
  b.at<1>(second{4U});

  a -= b;

  assert(storage_a[0] == 2U);
  assert(storage_a[1] == 4U);

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
