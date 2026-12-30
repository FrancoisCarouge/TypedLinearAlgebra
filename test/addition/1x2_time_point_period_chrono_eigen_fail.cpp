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
#include <ratio>

namespace fcarouge::test {
using representation = double;

namespace {
//! @test Verifies a time point vector and a duration vector of another period
//! cannot be added: their stored numbers are not of one scale.
[[maybe_unused]] const auto test{[] -> int {
  using seconds = std::chrono::duration<representation>;
  using milliseconds = std::chrono::duration<representation, std::milli>;
  using instant = std::chrono::time_point<std::chrono::system_clock, seconds>;

  const row_vector<representation, instant, instant> a{instant{seconds{5.}},
                                                       instant{seconds{9.}}};
  const row_vector<representation, milliseconds, milliseconds> b{
      milliseconds{2000.}, milliseconds{3000.}};

  // Intended:
  // const row_vector<representation, seconds, seconds> b{seconds{2.},
  //                                                      seconds{3.}};
  const auto r{a + b};

  assert(instant{seconds{7.}} == r.at<0>());

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
