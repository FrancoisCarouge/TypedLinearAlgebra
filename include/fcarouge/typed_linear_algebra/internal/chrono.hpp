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

#ifndef FCAROUGE_TYPED_LINEAR_ALGEBRA_INTERNAL_CHRONO_HPP
#define FCAROUGE_TYPED_LINEAR_ALGEBRA_INTERNAL_CHRONO_HPP

//! @file
//!
//! @brief The selection of the `std::chrono` element types.
//!
//! @details Kept apart from `utility.hpp` so that only a hosted implementation
//! pulls in `<chrono>`, and ahead of the core header's declarations of the
//! element conversions they select.

#if __STDC_HOSTED__

#include <chrono>
#include <concepts>
#include <type_traits>

namespace fcarouge::typed_linear_algebra::internal {
// True for a `std::chrono::duration`, regardless of its period or
// representation.
template <typename T>
concept chrono_duration = std::same_as<
    std::remove_cvref_t<T>,
    std::chrono::duration<typename std::remove_cvref_t<T>::rep,
                          typename std::remove_cvref_t<T>::period>>;

// True for a `std::chrono::time_point`, regardless of its clock or duration.
template <typename T>
concept chrono_time_point = std::same_as<
    std::remove_cvref_t<T>,
    std::chrono::time_point<typename std::remove_cvref_t<T>::clock,
                            typename std::remove_cvref_t<T>::duration>>;
} // namespace fcarouge::typed_linear_algebra::internal

#endif // __STDC_HOSTED__
#endif // FCAROUGE_TYPED_LINEAR_ALGEBRA_INTERNAL_CHRONO_HPP
