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

#include <cstdint>

namespace fcarouge::test {
namespace {
//! @brief A requires-expression only yields `false` on substitution failure
//! within a template, hence the concepts.
template <typename Matrix, typename Value>
concept writable =
    requires(Matrix matrix, Value value) { matrix.template at<>(value); };

template <typename Matrix, typename Value>
concept writable_at_0 =
    requires(Matrix matrix, Value value) { matrix.template at<0>(value); };

template <typename Matrix, typename Value>
concept writable_at_0_1 =
    requires(Matrix matrix, Value value) { matrix.template at<0, 1>(value); };

//! @test Verifies an element is not written a value it does not hold exactly,
//! which the implicit conversion to the element would otherwise truncate.
static_assert(writable<matrix<int, 1, 1>, int>);
static_assert(not writable<matrix<int, 1, 1>, double>);
static_assert(writable_at_0<matrix<double, 1, 2>, int>);
static_assert(writable_at_0<matrix<double, 1, 2>, double>);
static_assert(not writable_at_0<matrix<double, 1, 2>, std::int64_t>);
static_assert(not writable_at_0<matrix<int, 1, 2>, double>);
static_assert(not writable_at_0<matrix<float, 1, 2>, double>);
static_assert(writable_at_0_1<matrix<int, 2, 2>, int>);
static_assert(not writable_at_0_1<matrix<int, 2, 2>, double>);
static_assert(not writable_at_0_1<matrix<float, 2, 2>, int>);
} // namespace
} // namespace fcarouge::test
