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

#include <functional>

#ifdef __cpp_lib_linalg

#include <linalg>

#endif

namespace fcarouge {
namespace typed_linear_algebra::internal {
//! @brief Concept of a storage with the addition assignment of another.
template <typename Lhs, typename Rhs>
concept addition_assignable_storage =
    requires(Lhs &lhs, const Rhs &rhs) { lhs += rhs; };

//! @brief Concept of a storage holding its own elements, which can be assigned
//! its addition with another: a view assigned would view other elements.
template <typename Lhs, typename Rhs>
concept assignable_addition_storage =
    owning_storage<Lhs> and
    requires(Lhs &lhs, const Rhs &rhs) { lhs = lhs + rhs; };

#ifdef __cpp_lib_linalg

//! @brief Concept of a storage the standard linear algebra adds to in place.
template <typename Lhs, typename Rhs>
concept linalg_addition_assignable_storage =
    requires(Lhs &lhs, const Rhs &rhs) { std::linalg::add(lhs, rhs, lhs); };

#else

template <typename Lhs, typename Rhs>
concept linalg_addition_assignable_storage = false;

#endif

//! @brief Concept of typed matrices with an addition assignment.
template <typename Lhs, typename Rhs>
concept addition_assignable =
    elementwise_assignable<std::plus<>, Lhs, Rhs> and
    (addition_assignable_storage<typename std::remove_cvref_t<Lhs>::matrix,
                                 typename std::remove_cvref_t<Rhs>::matrix> or
     assignable_addition_storage<typename std::remove_cvref_t<Lhs>::matrix,
                                 typename std::remove_cvref_t<Rhs>::matrix> or
     linalg_addition_assignable_storage<
         typename std::remove_cvref_t<Lhs>::matrix,
         typename std::remove_cvref_t<Rhs>::matrix>);
} // namespace typed_linear_algebra::internal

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
      tla::all_of_indexes<lhs_matrix::rows * lhs_matrix::columns>([](auto i)
                                                                      -> bool {
        using lhs_element = typename lhs_matrix::template element<i>;
        using rhs_element = typename rhs_matrix::template element<i>;

        return tla::is_same_scale_operation<std::plus<>, lhs_element,
                                            rhs_element,
                                            typename lhs_matrix::underlying>();
      }),
      "Matrix addition requires elements of the same scale, convert first.");

  using row_indexes = tla::addition<typename lhs_matrix::row_indexes,
                                    typename rhs_matrix::row_indexes>;
  using column_indexes = tla::addition<typename lhs_matrix::column_indexes,
                                       typename rhs_matrix::column_indexes>;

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

//! @brief Element-wise addition assignment of two typed matrices of the same
//! shape.
//!
//! @details Computes `lhs = lhs + rhs` in place, through the backend's
//! addition assignment, the standard linear algebra `add` of a view, or, for
//! a backend without either, the assignment of the backend's addition.
//! Available when each result element converts implicitly to that of `lhs`,
//! without losing its fraction, the operands are of one scale and one storage
//! type, and the storage of `lhs` can hold the result: the type of `lhs` cannot
//! change. A singleton computes on typed elements instead, of any scale, with
//! an operand converting to its element without a loss.
//!
//! @pre As for the backend's assignment, `rhs` does not read elements of `lhs`
//! at other positions, as a transposition of `lhs` does: evaluate it first.
//!
//! @return The assigned matrix.
//!
//! @complexity Linear in the count of elements, `O(rc)`. Constant space,
//! `O(1)`, for a backend operating in place. At compile time, linear in the
//! counts of rows and columns, and in the count `d` of distinct element types,
//! `O(r + c + d)` template instantiations.
constexpr auto operator+=(same_as_typed_matrix auto &lhs,
                          const same_as_typed_matrix auto &rhs) -> auto &
  requires tla::addition_assignable<decltype(lhs), decltype(rhs)>
{
  using lhs_storage = typename std::remove_cvref_t<decltype(lhs)>::matrix;
  using rhs_storage = typename std::remove_cvref_t<decltype(rhs)>::matrix;

  if constexpr (tla::addition_assignable_storage<lhs_storage, rhs_storage>) {
    lhs.data() += rhs.data();
  } else if constexpr (tla::assignable_addition_storage<lhs_storage,
                                                        rhs_storage>) {
    lhs.data() = lhs.data() + rhs.data();
#ifdef __cpp_lib_linalg
  } else {
    std::linalg::add(lhs.data(), rhs.data(), lhs.data());
#endif
  }

  return lhs;
}

//! @see operator+=(same_as_typed_matrix auto &, const same_as_typed_matrix auto
//! &)
constexpr auto operator+=(rank_typed_matrix<0> auto &lhs,
                          const rank_typed_matrix<0> auto &rhs) -> auto &
  requires tla::singleton_assignable<std::plus<>, decltype(lhs),
                                     tla::element_at<decltype(rhs), 0, 0>>
{
  tla::assign_singleton<std::plus<>>(lhs, rhs.template at<>());

  return lhs;
}

//! @see operator+=(same_as_typed_matrix auto &, const same_as_typed_matrix auto
//! &)
constexpr auto operator+=(rank_typed_matrix<0> auto &lhs, const other auto &rhs)
    -> auto &
  requires tla::singleton_assignable<std::plus<>, decltype(lhs), decltype(rhs)>
{
  tla::assign_singleton<std::plus<>>(lhs, rhs);

  return lhs;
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
