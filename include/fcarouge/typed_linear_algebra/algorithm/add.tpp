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

#ifndef FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_ADD_TPP
#define FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_ADD_TPP

#ifdef __cpp_lib_linalg

#include <linalg>

#endif

namespace fcarouge {
//! @brief Element-wise addition of two typed matrices of the same shape.
//!
//! @complexity Linear in the count of elements, `O(rc)`. Constant space,
//! `O(1)`. At compile time, linear in the counts of rows and columns, and in
//! the count `d` of distinct element types, `O(r + c + d)` template
//! instantiations.
[[nodiscard]] constexpr auto operator+(const rank_typed_matrix<2> auto &lhs,
                                       const rank_typed_matrix<2> auto &rhs) {
  using lhs_matrix = std::remove_cvref_t<decltype(lhs)>;
  using rhs_matrix = std::remove_cvref_t<decltype(rhs)>;

  static_assert(same_shape<lhs_matrix, rhs_matrix>,
                "Matrix addition requires matrices of the same shapes, sizes.");

  // Each typed element of the lhs matrix must be addable to the corresponding
  // typed element of the rhs matrix.
  static_assert(
      tla::all_of_distinct_positions<lhs_matrix, rhs_matrix>(
          [](auto i, auto j) -> bool {
            using lhs_element = typename lhs_matrix::template element<i, j>;
            using rhs_element = typename rhs_matrix::template element<i, j>;

            return requires {
              std::declval<lhs_element>() + std::declval<rhs_element>();
            };
          }),
      "Matrix addition requires compatible element types.");
  static_assert(
      tla::all_of_distinct_positions<lhs_matrix, rhs_matrix>(
          [](auto i, auto j) -> bool {
            using lhs_element = typename lhs_matrix::template element<i, j>;
            using rhs_element = typename rhs_matrix::template element<i, j>;

            return tla::is_same_scale<lhs_element, rhs_element,
                                      typename lhs_matrix::underlying>();
          }),
      "Matrix addition requires elements of the same scale, "
      "convert first.");

  using row_indexes = typename lhs_matrix::row_indexes;
  using column_indexes = typename lhs_matrix::column_indexes;

  const auto sum{[&] -> auto { return lhs.data() + rhs.data(); }};

  return typed_matrix<std::invoke_result_t<decltype(sum)>, row_indexes,
                      column_indexes>{std::in_place, sum};
}

[[nodiscard]] constexpr auto operator+(const rank_typed_matrix<1> auto &lhs,
                                       const rank_typed_matrix<1> auto &rhs) {
  using lhs_matrix = std::remove_cvref_t<decltype(lhs)>;
  using rhs_matrix = std::remove_cvref_t<decltype(rhs)>;

  static_assert(same_shape<lhs_matrix, rhs_matrix>,
                "Matrix addition requires matrices of the same shapes, sizes.");

  // Each typed element of the lhs matrix must be addable to the corresponding
  // typed element of the rhs matrix.
  static_assert(
      tla::all_of_indexes<lhs_matrix::rows * lhs_matrix::columns>(
          [](auto i) -> bool {
            using lhs_element = typename lhs_matrix::template element<i>;
            using rhs_element = typename rhs_matrix::template element<i>;

            return requires {
              std::declval<lhs_element>() + std::declval<rhs_element>();
            };
          }),
      "Matrix addition requires compatible element types.");
  static_assert(
      tla::all_of_indexes<lhs_matrix::rows * lhs_matrix::columns>(
          [](auto i) -> bool {
            using lhs_element = typename lhs_matrix::template element<i>;
            using rhs_element = typename rhs_matrix::template element<i>;

            return tla::is_same_scale<lhs_element, rhs_element,
                                      typename lhs_matrix::underlying>();
          }),
      "Matrix addition requires elements of the same scale, convert first.");

  using row_indexes = typename lhs_matrix::row_indexes;
  using column_indexes = typename lhs_matrix::column_indexes;

  const auto sum{[&] -> auto { return lhs.data() + rhs.data(); }};

  return typed_matrix<std::invoke_result_t<decltype(sum)>, row_indexes,
                      column_indexes>{std::in_place, sum};
}

[[nodiscard]] constexpr auto operator+(const rank_typed_matrix<0> auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs) {
  using lhs_matrix = std::remove_cvref_t<decltype(lhs)>;
  using rhs_matrix = std::remove_cvref_t<decltype(rhs)>;

  static_assert(same_shape<lhs_matrix, rhs_matrix>,
                "Matrix addition requires matrices of the same shapes, sizes.");

  using lhs_element = typename lhs_matrix::template element<>;
  using rhs_element = typename rhs_matrix::template element<>;

  static_assert(
      requires { std::declval<lhs_element>() + std::declval<rhs_element>(); },
      "Matrix addition requires compatible element types.");

  return lhs.template at<>() + rhs.template at<>();
}

[[nodiscard]] constexpr auto operator+(const other auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs) {
  return lhs + rhs.template at<>();
}

[[nodiscard]] constexpr auto operator+(const rank_typed_matrix<0> auto &lhs,
                                       const other auto &rhs) {
  return lhs.template at<>() + rhs;
}

#ifdef __cpp_lib_linalg

//! @brief Element-wise addition of two typed matrices.
//!
//! @see std::linalg::add
//!
//! @complexity Linear in the count of elements, `O(rc)`. Constant space,
//! `O(1)`.
constexpr void add(const rank_typed_matrix<2> auto &lhs,
                   const rank_typed_matrix<2> auto &rhs,
                   same_as_typed_matrix auto &result) {
  using lhs_matrix = std::remove_cvref_t<decltype(lhs)>;
  using rhs_matrix = std::remove_cvref_t<decltype(rhs)>;
  using result_matrix = std::remove_cvref_t<decltype(result)>;

  static_assert(same_shape<lhs_matrix, rhs_matrix>,
                "Matrix addition requires matrices of the same shapes, sizes.");

  // Each typed element of the lhs matrix must be addable to the corresponding
  // typed element of the rhs matrix and assignable to the corresponding typed
  // element of the result matrix.
  static_assert(
      tla::all_of_distinct_positions<lhs_matrix, rhs_matrix, result_matrix>(
          [](auto i, auto j) -> bool {
            using lhs_element = typename lhs_matrix::template element<i, j>;
            using rhs_element = typename rhs_matrix::template element<i, j>;
            using result_element =
                typename result_matrix::template element<i, j>;

            return requires {
              std::declval<result_element &>() =
                  std::declval<lhs_element>() + std::declval<rhs_element>();
            };
          }),
      "Matrix addition requires compatible element types.");
  static_assert(
      tla::all_of_distinct_positions<lhs_matrix, rhs_matrix, result_matrix>(
          [](auto i, auto j) -> bool {
            using lhs_element = typename lhs_matrix::template element<i, j>;
            using rhs_element = typename rhs_matrix::template element<i, j>;
            using result_element =
                typename result_matrix::template element<i, j>;

            return tla::is_same_scale<lhs_element, result_element,
                                      typename lhs_matrix::underlying>() and
                   tla::is_same_scale<rhs_element, result_element,
                                      typename lhs_matrix::underlying>();
          }),
      "Matrix addition requires elements of the same scale, "
      "convert first.");

  using std::linalg::add;
  add(lhs.data(), rhs.data(), result.data());
}

constexpr void add(const rank_typed_matrix<1> auto &lhs,
                   const rank_typed_matrix<1> auto &rhs,
                   same_as_typed_matrix auto &result) {
  using lhs_matrix = std::remove_cvref_t<decltype(lhs)>;
  using rhs_matrix = std::remove_cvref_t<decltype(rhs)>;
  using result_matrix = std::remove_cvref_t<decltype(result)>;

  static_assert(same_shape<lhs_matrix, rhs_matrix>,
                "Matrix addition requires matrices of the same shapes, sizes.");

  // Each typed element of the lhs matrix must be addable to the corresponding
  // typed element of the rhs matrix and assignable to the corresponding typed
  // element of the result matrix.
  static_assert(
      tla::all_of_indexes<lhs_matrix::rows * lhs_matrix::columns>(
          [](auto i) -> bool {
            using lhs_element = typename lhs_matrix::template element<i>;
            using rhs_element = typename rhs_matrix::template element<i>;
            using result_element = typename result_matrix::template element<i>;

            return requires {
              std::declval<result_element &>() =
                  std::declval<lhs_element>() + std::declval<rhs_element>();
            };
          }),
      "Matrix addition requires compatible element types.");
  static_assert(
      tla::all_of_indexes<lhs_matrix::rows * lhs_matrix::columns>(
          [](auto i) -> bool {
            using lhs_element = typename lhs_matrix::template element<i>;
            using rhs_element = typename rhs_matrix::template element<i>;
            using result_element = typename result_matrix::template element<i>;

            return tla::is_same_scale<lhs_element, result_element,
                                      typename lhs_matrix::underlying>() and
                   tla::is_same_scale<rhs_element, result_element,
                                      typename lhs_matrix::underlying>();
          }),
      "Matrix addition requires elements of the same scale, convert first.");

  using std::linalg::add;
  add(lhs.data(), rhs.data(), result.data());
}

constexpr void add(const rank_typed_matrix<0> auto &lhs,
                   const rank_typed_matrix<0> auto &rhs,
                   same_as_typed_matrix auto &result) {
  using lhs_matrix = std::remove_cvref_t<decltype(lhs)>;
  using rhs_matrix = std::remove_cvref_t<decltype(rhs)>;
  using result_matrix = std::remove_cvref_t<decltype(result)>;

  static_assert(same_shape<lhs_matrix, rhs_matrix>,
                "Matrix addition requires matrices of the same shapes, sizes.");

  using lhs_element = typename lhs_matrix::template element<>;
  using rhs_element = typename rhs_matrix::template element<>;
  using result_element = typename result_matrix::template element<>;

  static_assert(
      requires {
        std::declval<result_element &>() =
            std::declval<lhs_element>() + std::declval<rhs_element>();
      }, "Matrix addition requires compatible element types.");
  static_assert(
      tla::is_same_scale<lhs_element, result_element,
                         typename lhs_matrix::underlying>() and
          tla::is_same_scale<rhs_element, result_element,
                             typename lhs_matrix::underlying>(),
      "Matrix addition requires elements of the same scale, convert first.");

  using std::linalg::add;
  add(lhs.data(), rhs.data(), result.data());
}

#endif

} // namespace fcarouge

#endif // FCAROUGE_TYPED_LINEAR_ALGEBRA_ALGORITHM_ADD_TPP
