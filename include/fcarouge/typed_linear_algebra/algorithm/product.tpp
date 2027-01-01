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

#ifndef FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_PRODUCT_TPP
#define FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_PRODUCT_TPP

#include <functional>

#ifdef __cpp_lib_linalg

#include <linalg>

#endif

namespace fcarouge {
namespace typed_linear_algebra::internal {
//! @brief Concept of typed matrix shapes admitting a matrix product.
//!
//! @details Excludes singleton by singleton, an ordinary scalar product
//! served by a dedicated, simpler overload.
template <typename Lhs, typename Rhs>
concept multipliable_shape =
    same_as_typed_matrix<Lhs> and same_as_typed_matrix<Rhs> and
    (std::remove_cvref_t<Lhs>::columns == std::remove_cvref_t<Rhs>::rows) and
    (std::remove_cvref_t<Lhs>::columns > 1 or
     std::remove_cvref_t<Lhs>::rows > 1 or
     std::remove_cvref_t<Rhs>::columns > 1);

//! @brief Whether every per-term product of the `Lhs * Rhs` matrix product
//! converts to the type of its row-column's first term, as required to sum
//! them.
//!
//! @details The terms of the first row-column are verified, at a cost linear in
//! the inner dimension rather than cubic in the size of the matrices: an
//! element type is the product of its row and column indexes, so each term of
//! another row-column is the corresponding term of the first row-column times
//! the same row and column index factors. This holds for element types whose
//! product is associative and commutative, as the result indexes, formed from
//! the first column and row of the operands, already require. Matrices of
//! `std::identity` indexes only have no terms to verify.
//!
//! @pre `Lhs` and `Rhs` are `multipliable_shape`.
template <typename Lhs, typename Rhs>
constexpr auto are_terms_multipliable() -> bool {
  using lhs_matrix = std::remove_cvref_t<Lhs>;
  using rhs_matrix = std::remove_cvref_t<Rhs>;

  if constexpr (tla::identity_typed_matrix<lhs_matrix> and
                tla::identity_typed_matrix<rhs_matrix>) {
    return true;
  } else {
    using first = tla::product<tla::element_at<lhs_matrix, 0, 0>,
                               tla::element_at<rhs_matrix, 0, 0>>;

    bool convertible{true};

    tla::for_constexpr<lhs_matrix::columns>([&convertible](auto k) {
      if constexpr (tla::has_product<tla::element_at<lhs_matrix, 0, k>,
                                     tla::element_at<rhs_matrix, k, 0>>) {
        convertible &= std::is_convertible_v<
            tla::product<tla::element_at<lhs_matrix, 0, k>,
                         tla::element_at<rhs_matrix, k, 0>>,
            first>;
      } else {
        convertible = false;
      }
    });

    return convertible;
  }
}

//! @brief Concept of typed matrices whose per-term products can be summed
//! into a matrix product result.
template <typename Lhs, typename Rhs>
concept multipliable_elements =
    tla::has_product<tla::element_at<Lhs, 0, 0>, tla::element_at<Rhs, 0, 0>> and
    are_terms_multipliable<Lhs, Rhs>();

//! @brief Whether every per-term product of the `Lhs * Rhs` matrix product is
//! of the scale of its row-column's first term, as required to sum their stored
//! numbers.
//!
//! @details The terms of the first row-column are verified, for the reasons
//! of `are_terms_multipliable`: the scale of a product is the product of the
//! scales of its factors.
//!
//! @pre `Lhs` and `Rhs` are `multipliable_shape`.
template <typename Lhs, typename Rhs>
constexpr auto are_terms_same_scale() -> bool {
  using lhs_matrix = std::remove_cvref_t<Lhs>;
  using rhs_matrix = std::remove_cvref_t<Rhs>;

  if constexpr (tla::identity_typed_matrix<lhs_matrix> and
                tla::identity_typed_matrix<rhs_matrix>) {
    return true;
  } else {
    using underlying = typename lhs_matrix::underlying;
    using first = tla::product<tla::element_at<lhs_matrix, 0, 0>,
                               tla::element_at<rhs_matrix, 0, 0>>;

    bool same_scale{true};

    tla::for_constexpr<lhs_matrix::columns>([&same_scale](auto k) {
      same_scale &=
          tla::is_same_scale<tla::product<tla::element_at<lhs_matrix, 0, k>,
                                          tla::element_at<rhs_matrix, k, 0>>,
                             first, underlying>();
    });

    return same_scale;
  }
}

//! @brief Concept of typed matrices whose per-term products can be summed from
//! their stored numbers: convert the operands first otherwise.
template <typename Lhs, typename Rhs>
concept same_scale_terms = are_terms_same_scale<Lhs, Rhs>();

//! @brief Concept of typed matrices that can be multiplied together.
template <typename Lhs, typename Rhs>
concept multipliable =
    multipliable_shape<Lhs, Rhs> and multipliable_elements<Lhs, Rhs> and
    same_scale_terms<Lhs, Rhs>;

//! @brief Concept of a type scalable by another.
//!
//! @details Named so the deduced-return-type overloads below can constrain
//! themselves on it, rather than leaving the multiplication unconstrained: an
//! unconstrained, deduced return type forces the compiler to instantiate the
//! function body, and thus fail hard, merely to probe whether the
//! multiplication is well-formed, for example when third party code, such as
//! `mp-units`, uses a `requires` expression to check whether some unrelated
//! type supports multiplication by a rank zero typed matrix's element type.
template <typename Scaled, typename Scale>
concept scalable_by = requires {
  std::declval<const Scaled &>() * std::declval<const Scale &>();
};

//! @brief Concept of a typed matrix scalable by a type.
//!
//! @details The scaled matrix's row indexes are those of the typed matrix
//! times the scale, column indexes unchanged, so each row index must multiply
//! by the scale. Named for the reasons of `scalable_by`: `mp-units` probes
//! whether a typed matrix multiplies by one of its unit magnitudes, which an
//! unconstrained overload would answer with a hard error rather than `false`.
template <typename Matrix, typename Scale>
concept matrix_scalable_by = requires {
  typename tla::product<typename std::remove_cvref_t<Matrix>::row_indexes,
                        std::remove_cvref_t<Scale>>;
};
} // namespace typed_linear_algebra::internal

//! @brief Multiplies two matrices, or a matrix and a vector, of multipliable
//! shapes and element types.
//!
//! @complexity Linear in the product of the counts of rows of `lhs`, of columns
//! of `lhs`, and of columns of `rhs`, `O(rkc)`. Constant space, `O(1)`. At
//! compile time, linear in the counts of rows, of inner indexes, and of
//! columns, `O(r + k + c)` template instantiations.
[[nodiscard]] constexpr auto operator*(const same_as_typed_matrix auto &lhs,
                                       const same_as_typed_matrix auto &rhs)
  requires tla::multipliable<decltype(lhs), decltype(rhs)>
{
  using lhs_matrix = std::remove_cvref_t<decltype(lhs)>;
  using rhs_matrix = std::remove_cvref_t<decltype(rhs)>;
  using lhs_column_indexes = typename lhs_matrix::column_indexes;
  using rhs_row_indexes = typename rhs_matrix::row_indexes;
  using row_indexes = tla::product<typename lhs_matrix::row_indexes,
                                   std::tuple_element_t<0, lhs_column_indexes>>;
  using column_indexes = tla::product<typename rhs_matrix::column_indexes,
                                      std::tuple_element_t<0, rhs_row_indexes>>;

  const auto product{[&] -> auto { return lhs.data() * rhs.data(); }};

  return typed_matrix<std::invoke_result_t<decltype(product)>, row_indexes,
                      column_indexes>{std::in_place, product};
}

//! @brief Scales a vector or a matrix.
//!
//! @details A singleton is scaled by its own overloads instead, into an
//! element. The two sets are disjoint rather than ordered by constraint
//! subsumption, which compilers do not agree on across these constraints.
//!
//! The scale converts to the stored numbers' type without a loss: the stored
//! numbers are scaled as they are, so a fraction scaling integers would first
//! become a zero. Scale by an exact value, or convert the matrix first.
//!
//! @complexity Linear in the count of elements, `O(rc)`. Constant space,
//! `O(1)`. At compile time, linear in the count of rows, `O(r)` template
//! instantiations.
[[nodiscard]] constexpr auto operator*(const same_as_typed_matrix auto &lhs,
                                       const other auto &rhs)
  requires(not rank_typed_matrix<decltype(lhs), 0>) and
          tla::matrix_scalable_by<decltype(lhs), decltype(rhs)> and
          tla::keeps_value<
              std::remove_cvref_t<decltype(rhs)>,
              typename std::remove_cvref_t<decltype(lhs)>::underlying>
{
  using type = std::remove_cvref_t<decltype(rhs)>;
  using matrix = std::remove_cvref_t<decltype(lhs)>;
  using row_indexes = typename matrix::row_indexes;
  using column_indexes = typename matrix::column_indexes;
  using underlying = typename matrix::underlying;

  const auto product{
      [&] -> auto { return lhs.data() * cast<underlying, type>(rhs); }};

  return typed_matrix<std::invoke_result_t<decltype(product)>,
                      tla::product<row_indexes, type>, column_indexes>{
      std::in_place, product};
}

//! @see operator*(const same_as_typed_matrix auto &, const other auto &)
[[nodiscard]] constexpr auto operator*(const other auto &lhs,
                                       const same_as_typed_matrix auto &rhs)
  requires(not rank_typed_matrix<decltype(rhs), 0>) and
          tla::matrix_scalable_by<decltype(rhs), decltype(lhs)> and
          tla::keeps_value<
              std::remove_cvref_t<decltype(lhs)>,
              typename std::remove_cvref_t<decltype(rhs)>::underlying>
{
  using type = std::remove_cvref_t<decltype(lhs)>;
  using matrix = std::remove_cvref_t<decltype(rhs)>;
  using row_indexes = typename matrix::row_indexes;
  using column_indexes = typename matrix::column_indexes;
  using underlying = typename matrix::underlying;

  const auto product{
      [&] -> auto { return cast<underlying, type>(lhs) * rhs.data(); }};

  return typed_matrix<std::invoke_result_t<decltype(product)>,
                      tla::product<row_indexes, type>, column_indexes>{
      std::in_place, product};
}

[[nodiscard]] constexpr auto operator*(const other auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs)
  requires tla::scalable_by<
      decltype(lhs),
      typename std::remove_cvref_t<decltype(rhs)>::template element<>>
{
  return lhs * rhs.template at<>();
}

//! @see operator*(const other auto &, const rank_typed_matrix<0> auto &)
[[nodiscard]] constexpr auto operator*(const rank_typed_matrix<0> auto &lhs,
                                       const other auto &rhs)
  requires tla::scalable_by<
      typename std::remove_cvref_t<decltype(lhs)>::template element<>,
      decltype(rhs)>
{
  return lhs.template at<>() * rhs;
}

[[nodiscard]] constexpr auto operator*(const rank_typed_matrix<0> auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs) {
  return lhs.template at<>() * rhs.template at<>();
}

namespace typed_linear_algebra::internal {
//! @brief The element types of a matrix product held by the storage of the left
//! operand.
template <typename Lhs, typename Rhs>
using product_in_place = result_elements<
    typename Lhs::underlying,
    product<typename Lhs::row_indexes,
            std::tuple_element_t<0, typename Lhs::column_indexes>>,
    product<typename Rhs::column_indexes,
            std::tuple_element_t<0, typename Rhs::row_indexes>>>;

//! @brief The element types of a scaled matrix held by the storage of the
//! matrix.
template <typename Matrix, typename Scale>
using scaled_in_place =
    result_elements<typename Matrix::underlying,
                    product<typename Matrix::row_indexes, Scale>,
                    typename Matrix::column_indexes>;

//! @brief Concept of a storage with the multiplication assignment by another,
//! or by a factor.
template <typename Lhs, typename Rhs>
concept multiplication_assignable_storage =
    requires(Lhs &lhs, const Rhs &rhs) { lhs *= rhs; };

//! @brief Concept of a storage holding its own elements, which can be assigned
//! its product by another, or by a factor.
template <typename Lhs, typename Rhs>
concept assignable_multiplication_storage =
    owning_storage<Lhs> and
    requires(Lhs &lhs, const Rhs &rhs) { lhs = lhs * rhs; };

#ifdef __cpp_lib_linalg

//! @brief Concept of a storage the standard linear algebra scales in place.
template <typename Matrix, typename Scale>
concept linalg_scale_assignable_storage = requires(
    Matrix &value, const Scale &factor) { std::linalg::scale(factor, value); };

#else

template <typename Matrix, typename Scale>
concept linalg_scale_assignable_storage = false;

#endif

//! @brief Concept of typed matrices with a multiplication assignment: the
//! product is of the shape and of the element types of the left operand.
template <typename Lhs, typename Rhs>
concept multiplication_assignable =
    modifiable_typed_matrix<Lhs> and multipliable<Lhs, Rhs> and
    (not rank_typed_matrix<Lhs, 0>) and
    (std::remove_cvref_t<Rhs>::columns == std::remove_cvref_t<Lhs>::columns) and
    std::same_as<typename std::remove_cvref_t<Rhs>::underlying,
                 typename std::remove_cvref_t<Lhs>::underlying> and
    is_result_assignable<
        product_in_place<std::remove_cvref_t<Lhs>, std::remove_cvref_t<Rhs>>,
        std::remove_cvref_t<Lhs>>() and
    (multiplication_assignable_storage<
         typename std::remove_cvref_t<Lhs>::matrix,
         typename std::remove_cvref_t<Rhs>::matrix> or
     assignable_multiplication_storage<
         typename std::remove_cvref_t<Lhs>::matrix,
         typename std::remove_cvref_t<Rhs>::matrix>);

//! @brief Concept of a typed matrix with a scaling assignment by a type: the
//! scaled matrix is of the element types of the matrix.
template <typename Matrix, typename Scale>
concept scale_assignable =
    modifiable_typed_matrix<Matrix> and (not rank_typed_matrix<Matrix, 0>) and
    matrix_scalable_by<Matrix, Scale> and
    keeps_value<std::remove_cvref_t<Scale>,
                typename std::remove_cvref_t<Matrix>::underlying> and
    is_result_assignable<scaled_in_place<std::remove_cvref_t<Matrix>,
                                         std::remove_cvref_t<Scale>>,
                         std::remove_cvref_t<Matrix>>() and
    (multiplication_assignable_storage<
         typename std::remove_cvref_t<Matrix>::matrix,
         typename std::remove_cvref_t<Matrix>::underlying> or
     assignable_multiplication_storage<
         typename std::remove_cvref_t<Matrix>::matrix,
         typename std::remove_cvref_t<Matrix>::underlying> or
     linalg_scale_assignable_storage<
         typename std::remove_cvref_t<Matrix>::matrix,
         typename std::remove_cvref_t<Matrix>::underlying>);
} // namespace typed_linear_algebra::internal

//! @brief Multiplication assignment of a matrix, or a row vector, by a matrix.
//!
//! @details Computes `lhs = lhs * rhs`, through the backend's multiplication
//! assignment or, for a backend without one, the assignment of the backend's
//! product, which the standard linear algebra has not in place. Available when
//! the product is of the shape of `lhs`, each of its elements converts
//! implicitly to that of `lhs`, at the same scale, the storage types are one,
//! and that of `lhs` can hold it: the type of `lhs` cannot change. The operands
//! may be the same matrix where the backend's assignment permits it.
//!
//! @return The assigned matrix.
//!
//! @complexity Linear in the product of the counts of rows of `lhs`, and of
//! columns squared, `O(rc²)`. Space of the backend's, at most that of the
//! product, `O(rc)`. At compile time, linear in the counts of rows and columns,
//! and in the count `d` of distinct element types, `O(r + c + d)` template
//! instantiations.
constexpr auto operator*=(same_as_typed_matrix auto &lhs,
                          const same_as_typed_matrix auto &rhs) -> auto &
  requires tla::multiplication_assignable<decltype(lhs), decltype(rhs)>
{
  using lhs_storage = typename std::remove_cvref_t<decltype(lhs)>::matrix;
  using rhs_storage = typename std::remove_cvref_t<decltype(rhs)>::matrix;

  if constexpr (tla::multiplication_assignable_storage<lhs_storage,
                                                       rhs_storage>) {
    lhs.data() *= rhs.data();
  } else {
    lhs.data() = lhs.data() * rhs.data();
  }

  return lhs;
}

//! @brief Scaling assignment of a vector or a matrix.
//!
//! @details Computes `lhs = lhs * rhs` in place, through the backend's scaling
//! assignment, the standard linear algebra `scale` of a view, or, for a backend
//! without either, the assignment of the backend's scaling. Available when each
//! scaled element converts implicitly to that of `lhs`, at the same scale and
//! without losing its fraction, and the factor converts to the stored numbers'
//! type without a loss: a factor with a dimension, or `0.5` scaling a `float`
//! matrix, does not compile. The factor may be an element of `lhs`.
//!
//! @return The assigned matrix.
//!
//! @complexity Linear in the count of elements, `O(rc)`. Constant space,
//! `O(1)`, for a backend operating in place. At compile time, linear in the
//! counts of rows and columns, and in the count `d` of distinct element types,
//! `O(r + c + d)` template instantiations.
constexpr auto operator*=(same_as_typed_matrix auto &lhs, const other auto &rhs)
    -> auto &
  requires tla::scale_assignable<decltype(lhs), decltype(rhs)>
{
  using type = std::remove_cvref_t<decltype(rhs)>;
  using matrix = std::remove_cvref_t<decltype(lhs)>;
  using storage = typename matrix::matrix;
  using underlying = typename matrix::underlying;

  // A copy, before the first element changes: the factor may be one of them.
  const underlying factor{cast<underlying, type>(rhs)};

  if constexpr (tla::multiplication_assignable_storage<storage, underlying>) {
    lhs.data() *= factor;
  } else if constexpr (tla::assignable_multiplication_storage<storage,
                                                              underlying>) {
    lhs.data() = lhs.data() * factor;
#ifdef __cpp_lib_linalg
  } else {
    std::linalg::scale(factor, lhs.data());
#endif
  }

  return lhs;
}

//! @brief Multiplication assignment of a singleton, computed on typed elements.
//!
//! @details Available when the factor converts to the element without a loss.
//!
//! @complexity Constant time and space, `O(1)`.
constexpr auto operator*=(rank_typed_matrix<0> auto &lhs,
                          const rank_typed_matrix<0> auto &rhs) -> auto &
  requires tla::singleton_assignable<std::multiplies<>, decltype(lhs),
                                     tla::element_at<decltype(rhs), 0, 0>>
{
  tla::assign_singleton<std::multiplies<>>(lhs, rhs.template at<>());

  return lhs;
}

//! @see operator*=(rank_typed_matrix<0> auto &, const rank_typed_matrix<0> auto
//! &)
constexpr auto operator*=(rank_typed_matrix<0> auto &lhs, const other auto &rhs)
    -> auto &
  requires tla::singleton_assignable<std::multiplies<>, decltype(lhs),
                                     decltype(rhs)>
{
  tla::assign_singleton<std::multiplies<>>(lhs, rhs);

  return lhs;
}
} // namespace fcarouge

#endif // FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_PRODUCT_TPP
