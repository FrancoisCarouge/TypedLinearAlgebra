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

#include <chrono>

namespace fcarouge::test {
using representation = double;

namespace {
//! @test Verifies the Frobenius norm rejects affine std::chrono time points,
//! which are not addable, unlike durations.
[[maybe_unused]] const auto test{[] {
  using seconds = std::chrono::duration<representation>;
  using time_point = std::chrono::sys_time<seconds>;

  // Intended:
  // const column_vector<representation, seconds, seconds> value{seconds{3.},
  // seconds{4.}};
  const column_vector<representation, time_point, time_point> value{
      time_point{seconds{3.}}, time_point{seconds{4.}}};

  [[maybe_unused]] const auto norm{matrix_frob_norm(value)};

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
