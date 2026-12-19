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
#include <functional>
#include <tuple>

namespace fcarouge::test {
using representation = double;
namespace {
//! @brief A requires-expression only yields `false` on substitution failure
//! within a template, hence the concept.
template <typename Lhs, typename Rhs>
concept assignable_by = requires(Lhs lhs, Rhs rhs) { lhs *= rhs; };

using duration = std::chrono::duration<representation>;
using point = std::chrono::time_point<std::chrono::system_clock, duration>;
using factors =
    matrix<representation, std::tuple<representation, representation>,
           std::tuple<std::identity, std::identity>>;
} // namespace

namespace {
//! @test Verifies the multiplication assignment constraint is SFINAE-friendly
//! for elements without a product, the time points.
static_assert(assignable_by<row_vector<representation, duration, duration>,
                            representation>);
static_assert(
    assignable_by<row_vector<representation, duration, duration>, factors>);
static_assert(
    not assignable_by<row_vector<representation, point>, representation>);
static_assert(not assignable_by<row_vector<representation, point, point>,
                                representation>);
static_assert(not assignable_by<row_vector<representation, duration, point>,
                                representation>);
static_assert(
    not assignable_by<row_vector<representation, point, point>, factors>);
static_assert(
    not assignable_by<row_vector<representation, duration, point>, factors>);
} // namespace
} // namespace fcarouge::test
