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

#ifndef FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_MATRIX_VECTOR_PRODUCT_TPP
#define FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_MATRIX_VECTOR_PRODUCT_TPP

//! @todo Remove the feature check when supporting native C++26.
#ifdef __cpp_lib_linalg

#include "fcarouge/typed_linear_algebra/internal/as_vector_span.hpp"

#include <linalg>

namespace fcarouge {

//! @brief Computes the product of a matrix and a vector.
//!
//! @see std::linalg::matrix_vector_product
//!
//! @complexity Linear in the count of elements of the matrix, `O(rc)`. Constant
//! space, `O(1)`.
constexpr void matrix_vector_product(const rank_typed_matrix<2> auto &lhs,
                                     const rank_typed_matrix<1> auto &rhs,
                                     rank_typed_matrix<1> auto &result) {
  using lhs_matrix = std::remove_cvref_t<decltype(lhs)>;
  using rhs_matrix = std::remove_cvref_t<decltype(rhs)>;
  using result_matrix = std::remove_cvref_t<decltype(result)>;

  static_assert(lhs_matrix::columns == rhs_matrix::rows * rhs_matrix::columns,
                "Matrix-vector product requires the vector size to match the "
                "matrix column count.");
  static_assert(
      lhs_matrix::rows == result_matrix::rows * result_matrix::columns,
      "Matrix-vector product requires the result size to match the matrix "
      "row count.");

  // Every row-column term summed into a result row's element must convert
  // to that row's first term, as required to sum them, and that first term
  // must be assignable to the result's corresponding element. Mirrors the
  // row and column type convention of `operator*` and `matrix_product`.
  static_assert(
      tla::all_of_positions<lhs_matrix::rows, lhs_matrix::columns>(
          [](auto i, auto k) -> bool {
            using first_term =
                tla::product<typename lhs_matrix::template element<i, 0>,
                             typename rhs_matrix::template element<0>>;
            using term =
                tla::product<typename lhs_matrix::template element<i, k>,
                             typename rhs_matrix::template element<k>>;

            return std::is_convertible_v<term, first_term>;
          }),
      "Matrix-vector product requires compatible element types.");
  static_assert(
      tla::all_of_positions<lhs_matrix::rows, lhs_matrix::columns>(
          [](auto i, auto k) -> bool {
            using first_term =
                tla::product<typename lhs_matrix::template element<i, 0>,
                             typename rhs_matrix::template element<0>>;
            using term =
                tla::product<typename lhs_matrix::template element<i, k>,
                             typename rhs_matrix::template element<k>>;

            return tla::is_same_scale<term, first_term,
                                      typename lhs_matrix::underlying>();
          }),
      "Matrix-vector product requires terms of the same scale, "
      "convert first.");
  static_assert(
      tla::all_of_indexes<lhs_matrix::rows>([](auto i) -> bool {
        using first_term =
            tla::product<typename lhs_matrix::template element<i, 0>,
                         typename rhs_matrix::template element<0>>;

        return requires {
          std::declval<typename result_matrix::template element<i> &>() =
              std::declval<first_term>();
        };
      }),
      "Matrix-vector product requires compatible element types.");
  static_assert(
      tla::all_of_indexes<lhs_matrix::rows>([](auto i) -> bool {
        using first_term =
            tla::product<typename lhs_matrix::template element<i, 0>,
                         typename rhs_matrix::template element<0>>;

        return tla::is_same_scale<first_term,
                                  typename result_matrix::template element<i>,
                                  typename lhs_matrix::underlying>();
      }),
      "Matrix-vector product requires a result of the same scale as its "
      "terms, convert first.");

  using std::linalg::matrix_vector_product;
  matrix_vector_product(lhs.data(), tla::as_vector_span(rhs),
                        tla::as_vector_span(result));
}
} // namespace fcarouge

#endif
#endif // FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_MATRIX_VECTOR_PRODUCT_TPP
