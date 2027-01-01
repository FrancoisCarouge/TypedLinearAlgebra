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

#ifndef FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_SCALE_TPP
#define FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_SCALE_TPP

//! @todo Remove the feature check when supporting native C++26.
#ifdef __cpp_lib_linalg

#include <linalg>

//! @todo Reflect over the std::linalg algorithms to provide the typed bindings?

namespace fcarouge {

//! @brief Multiply the elements of an object in place by a scalar.
//!
//! @details The scalar converts to the stored numbers' type without a loss, as
//! that of `operator*=`: `0.5` does not scale an `int` matrix, nor `2` a
//! `float` one.
//!
//! @see std::linalg::scale
//!
//! @complexity Linear in the count of elements, `O(rc)`. Constant space,
//! `O(1)`.
constexpr void scale(const auto &α, same_as_typed_matrix auto &result) {
  static_assert(
      tla::keeps_value<
          std::remove_cvref_t<decltype(α)>,
          typename std::remove_cvref_t<decltype(result)>::underlying>,
      "Matrix scaling requires a scalar converting to the type of the stored "
      "numbers without a loss, convert first.");

  using std::linalg::scale;
  scale(α, result.data());
}
} // namespace fcarouge

#endif
#endif // FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_SCALE_TPP
