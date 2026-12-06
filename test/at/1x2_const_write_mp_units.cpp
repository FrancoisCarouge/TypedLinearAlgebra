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
#include <utility>

namespace fcarouge::test {
namespace {
using literals::operator""_i;
using representation = double;

template <auto QuantityReference>
using quantity = mp_units::quantity<QuantityReference, representation>;

using mp_units::si::unit_symbols::m;
using mp_units::si::unit_symbols::s;

using position = quantity<mp_units::isq::length[m]>;
using velocity = quantity<mp_units::isq::velocity[m / s]>;

using distinct = row_vector<representation, position, velocity>;
using uniform = row_vector<representation, position, position>;

// Whether the element an access yields keeps a write: a reference takes it,
// or rejects it if constant, and a constant value rejects it, while a
// modifiable temporary would take it, by assignment or by any modifying
// function, and lose it.
template <typename Element>
concept keeps_writes =
    (std::is_lvalue_reference_v<Element>) or (std::is_const_v<Element>);

//! @test Verifies no write is lost through any accessor form of a constant
//! matrix.
static_assert(keeps_writes<decltype(std::declval<const distinct &>().at<0>())>);
static_assert(keeps_writes<decltype(std::declval<const distinct &>().at<1>())>);
static_assert(
    keeps_writes<decltype(std::declval<const distinct &>().at<position>())>);
static_assert(
    keeps_writes<decltype(std::declval<const distinct &>().at<0_i>())>);
static_assert(keeps_writes<decltype(std::declval<const distinct &>()[0_i])>);
static_assert(keeps_writes<decltype(std::declval<const distinct &>()(0_i))>);
static_assert(keeps_writes<decltype(std::declval<const uniform &>()[0])>);
static_assert(keeps_writes<decltype(std::declval<const uniform &>()(0))>);

//! @test Verifies no write is lost through any accessor form of a modifiable
//! matrix.
static_assert(keeps_writes<decltype(std::declval<distinct &>().at<0>())>);
static_assert(keeps_writes<decltype(std::declval<distinct &>().at<1>())>);
static_assert(
    keeps_writes<decltype(std::declval<distinct &>().at<position>())>);
static_assert(keeps_writes<decltype(std::declval<distinct &>().at<0_i>())>);
static_assert(keeps_writes<decltype(std::declval<distinct &>()[0_i])>);
static_assert(keeps_writes<decltype(std::declval<distinct &>()(0_i))>);
static_assert(keeps_writes<decltype(std::declval<uniform &>()[0])>);
static_assert(keeps_writes<decltype(std::declval<uniform &>()(0))>);
} // namespace
} // namespace fcarouge::test
