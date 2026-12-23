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

#ifndef FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_DIVIDE_TPP
#define FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_DIVIDE_TPP

namespace fcarouge {
//! @details Matrix division is a mathematical abuse of terminology. Informally
//! defined as multiplication by the inverse. Similarly to division by zero in
//! real numbers, there exist matrices that are not invertible. Remember the
//! division operation is not commutative. Matrix inversion can be avoided by
//! solving `X * rhs = lhs` for `rhs` through a decomposer. There exist several
//! ways to decompose and solve the equation. Implementations trade off
//! numerical stability, triangularity, symmetry, space, time, etc. Dividing an
//! `R1 x C` matrix by an `R2 x C` matrix results in an `R1 x R2` matrix. The
//! division is rejected when no element types make `X * rhs = lhs`
//! dimensionally consistent, for example a dimensionless row divided by a
//! matrix whose columns carry different units.
//!
//! @complexity That of the backend's solution: for a dense decomposition of
//! `rhs`, of `R2` rows and `C` columns, `O(R2 * C * min(R2, C))` for the
//! decomposition and `O(R1 * R2 * C)` for the substitution of the `R1` rows of
//! `lhs`. Space of the decomposition, linear in the count of elements of `rhs`,
//! `O(R2 * C)`.
//!
//! @todo Combine? Generalize?
[[nodiscard]] constexpr auto operator/(const same_as_typed_matrix auto &lhs,
                                       const same_as_typed_matrix auto &rhs) {
  using lhs_matrix = std::remove_cvref_t<decltype(lhs)>;
  using rhs_matrix = std::remove_cvref_t<decltype(rhs)>;

  //! @todo Convert to a requires clause?
  static_assert(lhs_matrix::columns == rhs_matrix::columns,
                "Matrix division requires compatible sizes.");

  using lhs_row_indexes = typename lhs_matrix::row_indexes;
  using lhs_column_indexes = typename lhs_matrix::column_indexes;
  using rhs_row_indexes = typename rhs_matrix::row_indexes;
  using rhs_column_indexes = typename rhs_matrix::column_indexes;
  // Solving `X(i, k) * rhs(k, 0) = lhs(i, 0)` for the first column gives
  // `X(i, k) = lhs_row(i) * lhs_column(0) / (rhs_row(k) * rhs_column(0))`. The
  // per-column ratio `lhs_column(0) / rhs_column(0)` is folded into the rows.
  // It is not unity in general: the split of an element type between its row
  // and column indexes is not unique, for example a product may carry all units
  // in its rows and leave its columns dimensionless.
  using row_indexes =
      tla::product<lhs_row_indexes,
                   tla::quotient<std::tuple_element_t<0, lhs_column_indexes>,
                                 std::tuple_element_t<0, rhs_column_indexes>>>;
  using column_indexes = tla::quotient<std::identity, rhs_row_indexes>;

  // The quotient `X` must satisfy `X * rhs = lhs` element-wise: every term
  // `X(i, k) * rhs(k, j)` must convert to `lhs(i, j)`. The result indexes are
  // derived from the first columns only, so this does not hold by construction.
  // Every element type is the product of its row and column indexes: a term
  // and its target element share the row index factor of `i`, and a term's
  // dependence on `k` and on `j` are separate factors. Verifying the terms of
  // the first row, along `k` in the first column and along `j` for the first
  // `k`, thus verifies every term, at a cost linear in the size of the
  // matrices rather than cubic, for element types whose product is associative
  // and commutative, as the result indexes already require. Matrices of
  // `std::identity` indexes only have no terms to verify.
  if constexpr (not(tla::identity_typed_matrix<lhs_matrix> and
                    tla::identity_typed_matrix<rhs_matrix>)) {
    const auto verify{[](auto k, auto j) {
      using term =
          tla::product<tla::product<std::tuple_element_t<0, row_indexes>,
                                    std::tuple_element_t<k, column_indexes>>,
                       tla::element_at<rhs_matrix, k, j>>;
      using element = tla::element_at<lhs_matrix, 0, j>;

      static_assert(std::is_convertible_v<term, element>,
                    "Matrix division requires compatible element types.");
      static_assert(
          tla::is_same_scale<term, element, typename lhs_matrix::underlying>(),
          "Matrix division requires terms of the same scale, convert first.");
    }};
    constexpr std::integral_constant<std::size_t, 0> first{};

    tla::for_constexpr<rhs_matrix::rows>(
        [&verify, &first](auto k) { verify(k, first); });
    tla::for_constexpr<lhs_matrix::columns>(
        [&verify, &first](auto j) { verify(first, j); });
  }

  const auto quotient{[&] -> auto { return lhs.data() / rhs.data(); }};

  return typed_matrix<std::invoke_result_t<decltype(quotient)>, row_indexes,
                      column_indexes>{std::in_place, quotient};
}

[[nodiscard]] constexpr auto operator/(const rank_typed_matrix<0> auto &lhs,
                                       const other auto &rhs) {
  return lhs.template at<>() / rhs;
}

[[nodiscard]] constexpr auto operator/(const other auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs) {
  //! @todo Should there be constraints on the type?
  return lhs / rhs.template at<>();
}

[[nodiscard]] constexpr auto operator/(const rank_typed_matrix<0> auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs) {
  //! @todo Should there be constraints on the type?
  return lhs.template at<>() / rhs.template at<>();
}

[[nodiscard]] constexpr auto operator/(const other auto &lhs,
                                       const rank_typed_matrix<1> auto &rhs)
  requires tla::keeps_value<
      std::remove_cvref_t<decltype(lhs)>,
      typename std::remove_cvref_t<decltype(rhs)>::underlying>
{
  static_assert(column_typed_matrix<decltype(rhs)>,
                "Division of an element is only valid for a column vector.");

  using type = std::remove_cvref_t<decltype(lhs)>;
  using matrix = std::remove_cvref_t<decltype(rhs)>;
  using underlying = typename matrix::underlying;
  using row_indexes = tla::quotient<type, typename matrix::column_indexes>;
  using column_indexes =
      tla::quotient<std::identity, typename matrix::row_indexes>;

  //! @todo Add type verification, perhaps with a generalization of the
  //! multiplication verification?

  const auto quotient{
      [&] -> auto { return cast<underlying, type>(lhs) / rhs.data(); }};

  return typed_matrix<std::invoke_result_t<decltype(quotient)>, row_indexes,
                      column_indexes>{std::in_place, quotient};
}

//! @brief Divides each element of a typed matrix by a scalar.
//!
//! @details The divisor converts to the stored numbers' type without a loss:
//! the stored numbers are divided as they are, so a fraction dividing integers
//! would first become a zero. A singleton is divided by its own overload
//! instead, into an element.
//!
//! @complexity Linear in the count of elements, `O(rc)`. Constant space,
//! `O(1)`. At compile time, linear in the count of rows, `O(r)` template
//! instantiations.
[[nodiscard]] constexpr auto operator/(const same_as_typed_matrix auto &lhs,
                                       const other auto &rhs)
  requires(not rank_typed_matrix<decltype(lhs), 0>) and
          tla::keeps_value<
              std::remove_cvref_t<decltype(rhs)>,
              typename std::remove_cvref_t<decltype(lhs)>::underlying>
{
  //! @todo Should there be constraints on the type?
  using type = std::remove_cvref_t<decltype(rhs)>;
  using matrix = std::remove_cvref_t<decltype(lhs)>;
  using underlying = typename matrix::underlying;
  using row_indexes = tla::quotient<typename matrix::row_indexes, type>;
  using column_indexes = typename matrix::column_indexes;

  const auto quotient{
      [&] -> auto { return lhs.data() / cast<underlying, type>(rhs); }};

  return typed_matrix<std::invoke_result_t<decltype(quotient)>, row_indexes,
                      column_indexes>{std::in_place, quotient};
}
} // namespace fcarouge

#endif // FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_DIVIDE_TPP
