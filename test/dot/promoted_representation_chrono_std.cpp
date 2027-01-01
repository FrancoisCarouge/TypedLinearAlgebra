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
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <mdspan>

namespace fcarouge::test {
using representation = std::int16_t;

namespace {
//! @test Verifies the dot product of vectors of small integers, whose products
//! are promoted, is not converted back to the small type on the way to the
//! result.
[[maybe_unused]] const auto test{[] -> int {
  representation storage_a[]{300, 300};
  representation storage_b[]{300, 300};

  std::mdspan span_a{&storage_a[0], std::extents<std::size_t, 1, 2>{}};
  std::mdspan span_b{&storage_b[0], std::extents<std::size_t, 1, 2>{}};

  const row_vector<representation, representation, representation> a{span_a};
  const row_vector<representation, representation, representation> b{span_b};

  static_assert(std::same_as<decltype(dot(a, b)), int>);

  assert(dot(a, b) == 180'000);

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
