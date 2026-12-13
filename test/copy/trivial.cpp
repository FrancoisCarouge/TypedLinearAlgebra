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

#include <type_traits>

namespace fcarouge::test {
namespace {
using matrix23 = matrix<double, 2, 3>;
using vector3 = column_vector<double, 3>;

//! @test Verifies that copying and moving a typed matrix over a trivially
//! copyable storage are trivial, from a non-const lvalue too, which the
//! converting constructor and assignment operator must not take.
static_assert(std::is_trivially_constructible_v<matrix23, const matrix23 &>);
static_assert(std::is_trivially_constructible_v<matrix23, matrix23 &>);
static_assert(std::is_trivially_constructible_v<matrix23, matrix23 &&>);
static_assert(std::is_trivially_assignable_v<matrix23 &, const matrix23 &>);
static_assert(std::is_trivially_assignable_v<matrix23 &, matrix23 &>);
static_assert(std::is_trivially_assignable_v<matrix23 &, matrix23 &&>);

//! @test Verifies that copying and moving a typed vector over a trivially
//! copyable storage are trivial, from a non-const lvalue too.
static_assert(std::is_trivially_constructible_v<vector3, const vector3 &>);
static_assert(std::is_trivially_constructible_v<vector3, vector3 &>);
static_assert(std::is_trivially_constructible_v<vector3, vector3 &&>);
static_assert(std::is_trivially_assignable_v<vector3 &, const vector3 &>);
static_assert(std::is_trivially_assignable_v<vector3 &, vector3 &>);
static_assert(std::is_trivially_assignable_v<vector3 &, vector3 &&>);
} // namespace
} // namespace fcarouge::test
