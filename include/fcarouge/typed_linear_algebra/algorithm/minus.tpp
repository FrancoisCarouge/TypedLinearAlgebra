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

#ifndef FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_MINUS_TPP
#define FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_MINUS_TPP

namespace fcarouge {
//! @brief Element-wise negation of a typed matrix.
//!
//! @complexity Linear in the count of elements, `O(rc)`. Constant space,
//! `O(1)`. At compile time, linear in the counts of rows and columns, and in
//! the count `d` of distinct element types, `O(r + c + d)` template
//! instantiations.
[[nodiscard]] constexpr auto operator-(const rank_typed_matrix<2> auto &value) {
  using matrix = std::remove_cvref_t<decltype(value)>;

  // Each typed element of the matrix must be negatable.
  static_assert(
      tla::all_of_distinct_positions<matrix>([](auto i, auto j) -> bool {
        using element = typename matrix::template element<i, j>;

        return requires { -std::declval<element>(); };
      }),
      "Matrix negation requires negatable element types.");

  using row_indexes = typename matrix::row_indexes;
  using column_indexes = typename matrix::column_indexes;

  const auto negation{[&] -> auto { return -value.data(); }};

  return typed_matrix<std::invoke_result_t<decltype(negation)>, row_indexes,
                      column_indexes>{std::in_place, negation};
}

[[nodiscard]] constexpr auto operator-(const rank_typed_matrix<1> auto &value) {
  using matrix = std::remove_cvref_t<decltype(value)>;

  // Each typed element of the matrix must be negatable.
  static_assert(
      tla::all_of_indexes<matrix::rows * matrix::columns>([](auto i) -> bool {
        using element = typename matrix::template element<i>;

        return requires { -std::declval<element>(); };
      }),
      "Matrix negation requires negatable element types.");

  using row_indexes = typename matrix::row_indexes;
  using column_indexes = typename matrix::column_indexes;

  const auto negation{[&] -> auto { return -value.data(); }};

  return typed_matrix<std::invoke_result_t<decltype(negation)>, row_indexes,
                      column_indexes>{std::in_place, negation};
}

[[nodiscard]] constexpr auto operator-(const rank_typed_matrix<0> auto &value) {
  using matrix = std::remove_cvref_t<decltype(value)>;
  using element = typename matrix::template element<>;

  static_assert(
      requires { -std::declval<element>(); },
      "Matrix negation requires negatable element types.");

  return -value.template at<>();
}
} // namespace fcarouge

#endif // FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_MINUS_TPP
