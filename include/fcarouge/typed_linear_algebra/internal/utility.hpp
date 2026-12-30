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

#ifndef FCAROUGE_TYPED_LINEAR_ALGEBRA_INTERNAL_UTILITY_HPP
#define FCAROUGE_TYPED_LINEAR_ALGEBRA_INTERNAL_UTILITY_HPP

#include "fcarouge/typed_linear_algebra_forward.hpp"

#include <array>
#include <concepts>
#include <cstddef>
#include <functional>
#include <limits>
#include <tuple>
#include <type_traits>
#include <utility>

namespace fcarouge::typed_linear_algebra::internal {
//! @brief Linear algebra divides expression type specialization point.
//!
//! @details Matrix division is a mathematical abuse of terminology. Informally
//! defined as multiplication by the inverse. Similarly to division by zero in
//! real numbers, there exist matrices that are not invertible. Remember the
//! division operation is not commutative. Matrix inversion can be avoided by
//! solving `X * rhs = lhs` for `rhs` through a decomposer. There exist several
//! ways to decompose and solve the equation. Implementations trade off
//! numerical stability, triangularity, symmetry, space, time, etc. Dividing an
//! `R1 x C` matrix by an `R2 x C` matrix results in an `R1 x R2` matrix.
template <typename Lhs, typename Rhs> struct divides {
  [[nodiscard]] static constexpr auto operator()(const Lhs &lhs, const Rhs &rhs)
      -> decltype(lhs / rhs);
};

template <typename Lhs, typename Rhs>
using quotient =
    std::invoke_result_t<divides<Lhs, Rhs>, const Lhs &, const Rhs &>;

template <> struct divides<std::identity, std::identity> {
  [[nodiscard]] static constexpr auto operator()(const std::identity &lhs,
                                                 const std::identity &rhs)
      -> std::identity;
};

template <typename Lhs> struct divides<Lhs, std::identity> {
  [[nodiscard]] static constexpr auto operator()(const Lhs &lhs,
                                                 const std::identity &rhs)
      -> Lhs;
};

template <typename Rhs> struct divides<std::identity, Rhs> {
  [[nodiscard]] static constexpr auto operator()(const std::identity &lhs,
                                                 const Rhs &rhs)
      -> quotient<quotient<Rhs, Rhs>, Rhs>;
};

template <typename Lhs, typename... Types>
struct divides<Lhs, std::tuple<Types...>> {
  [[nodiscard]] static constexpr auto
  operator()(const Lhs &lhs, const std::tuple<Types...> &rhs)
      -> std::tuple<quotient<Lhs, Types>...>;
};

template <typename... Types>
struct divides<std::identity, std::tuple<Types...>> {
  [[nodiscard]] static constexpr auto
  operator()(const std::identity &lhs, const std::tuple<Types...> &rhs)
      -> std::tuple<quotient<std::identity, Types>...>;
};

template <typename Rhs, typename... Types>
struct divides<std::tuple<Types...>, Rhs> {
  [[nodiscard]] static constexpr auto
  operator()(const std::tuple<Types...> &lhs, const Rhs &rhs)
      -> std::tuple<quotient<Types, Rhs>...>;
};

template <typename... Types>
struct divides<std::tuple<Types...>, std::identity> {
  [[nodiscard]] static constexpr auto
  operator()(const std::tuple<Types...> &lhs, const std::identity &rhs)
      -> std::tuple<Types...>;
};

template <typename... Types1, typename... Types2>
struct divides<std::tuple<Types1...>, std::tuple<Types2...>> {
  [[nodiscard]] static constexpr auto
  operator()(const std::tuple<Types1...> &lhs, const std::tuple<Types2...> &rhs)
      -> std::tuple<quotient<Types1, Types2>...>;
};

// The call operators that compute a product, rather than name one, are
// templates deducing their operands, so that an ill-formed product is a
// substitution failure: `product` is then not a type, which a `requires`
// expression detects, instead of a hard error.
template <typename Lhs, typename Rhs> struct multiplies {
  template <typename Factor>
  [[nodiscard]] static constexpr auto operator()(const Factor &lhs,
                                                 const Rhs &rhs)
      -> decltype(lhs * rhs);
};

template <typename Lhs, typename Rhs>
using product = std::invoke_result_t<multiplies<Lhs, Rhs>, Lhs, Rhs>;

//! @brief Concept of types with a product, which a time point has not.
template <typename Lhs, typename Rhs>
concept has_product = requires { typename product<Lhs, Rhs>; };

template <typename Lhs>
  requires(not std::same_as<Lhs, std::identity>)
struct multiplies<Lhs, std::identity> {
  [[nodiscard]] static constexpr auto operator()(const Lhs &lhs,
                                                 const std::identity &rhs)
      -> Lhs;
};

template <typename Rhs> struct multiplies<std::identity, Rhs> {
  [[nodiscard]] static constexpr auto operator()(const std::identity &lhs,
                                                 const Rhs &rhs) -> Rhs;
};

template <typename Lhs, typename... Types>
  requires(not std::same_as<Lhs, std::identity>)
struct multiplies<Lhs, std::tuple<Types...>> {
  template <typename... Factors>
  [[nodiscard]] static constexpr auto
  operator()(const Lhs &lhs, const std::tuple<Factors...> &rhs)
      -> std::tuple<product<Lhs, Factors>...>;
};

template <typename Rhs, typename... Types>
struct multiplies<std::tuple<Types...>, Rhs> {
  template <typename... Factors>
  [[nodiscard]] static constexpr auto
  operator()(const std::tuple<Factors...> &lhs, const Rhs &rhs)
      -> std::tuple<product<Factors, Rhs>...>;
};

//! @todo Some specialization with identity may be redundant, to remove.
template <typename... Types>
struct multiplies<std::tuple<Types...>, std::identity> {
  [[nodiscard]] static constexpr auto
  operator()(const std::tuple<Types...> &lhs, const std::identity &rhs)
      -> std::tuple<Types...>;
};

template <typename... Types1, typename... Types2>
struct multiplies<std::tuple<Types1...>, std::tuple<Types2...>> {
  template <typename... Factors1, typename... Factors2>
  [[nodiscard]] static constexpr auto
  operator()(const std::tuple<Factors1...> &lhs,
             const std::tuple<Factors2...> &rhs)
      -> std::tuple<product<Factors1, Factors2>...>;
};

//! @brief Linear algebra adds expression type specialization point.
//!
//! @details Element-wise addition of two same-shape typed matrices' row or
//! column index tuples, position by position, deducing whatever type each
//! position's addition naturally produces rather than assuming it matches
//! either operand's index type. Needed because some element types, notably
//! `std::chrono::time_point`, do not return their own type from every
//! addition (`duration + time_point` yields a `time_point`).
template <typename Lhs, typename Rhs> struct adds {
  [[nodiscard]] static constexpr auto operator()(const Lhs &lhs, const Rhs &rhs)
      -> decltype(lhs + rhs);
};

template <typename Lhs, typename Rhs>
using addition = std::invoke_result_t<adds<Lhs, Rhs>, Lhs, Rhs>;

template <> struct adds<std::identity, std::identity> {
  [[nodiscard]] static constexpr auto operator()(const std::identity &lhs,
                                                 const std::identity &rhs)
      -> std::identity;
};

template <typename... Types1, typename... Types2>
struct adds<std::tuple<Types1...>, std::tuple<Types2...>> {
  [[nodiscard]] static constexpr auto
  operator()(const std::tuple<Types1...> &lhs, const std::tuple<Types2...> &rhs)
      -> std::tuple<addition<Types1, Types2>...>;
};

//! @brief Linear algebra subtracts expression type specialization point.
//!
//! @details Mirrors `adds`/`addition`: element-wise subtraction of two
//! same-shape typed matrices' row or column index tuples, deducing each
//! position's result type rather than assuming it matches either operand's
//! index type. `std::chrono::time_point` is again the motivating case:
//! `time_point - time_point` yields a `duration`, not a `time_point`.
template <typename Lhs, typename Rhs> struct subtracts {
  [[nodiscard]] static constexpr auto operator()(const Lhs &lhs, const Rhs &rhs)
      -> decltype(lhs - rhs);
};

template <typename Lhs, typename Rhs>
using subtraction = std::invoke_result_t<subtracts<Lhs, Rhs>, Lhs, Rhs>;

template <> struct subtracts<std::identity, std::identity> {
  [[nodiscard]] static constexpr auto operator()(const std::identity &lhs,
                                                 const std::identity &rhs)
      -> std::identity;
};

template <typename... Types1, typename... Types2>
struct subtracts<std::tuple<Types1...>, std::tuple<Types2...>> {
  [[nodiscard]] static constexpr auto
  operator()(const std::tuple<Types1...> &lhs, const std::tuple<Types2...> &rhs)
      -> std::tuple<subtraction<Types1, Types2>...>;
};

template <std::size_t... Is, typename F>
constexpr void
for_constexpr_detail([[maybe_unused]] std::index_sequence<Is...> indexes,
                     F &f) {
  (f(std::integral_constant<std::size_t, Is>{}), ...);
}

//! @todo Remove for C++26 P1789 Library Support for Expansion Statements.
template <std::size_t Size, typename Function>
constexpr void for_constexpr(Function function) {
  for_constexpr_detail(std::make_index_sequence<Size>{}, function);
}

template <typename Predicate, std::size_t... Is>
[[nodiscard]] consteval auto
all_of_indexes_detail(const Predicate &predicate,
                      [[maybe_unused]] std::index_sequence<Is...> indexes)
    -> bool {
  return (predicate(std::integral_constant<std::size_t, Is>{}) and ...);
}

//! @brief Whether the predicate holds at each compile-time index, from zero to
//! the size excluded, as an `std::integral_constant` argument.
//!
//! @details Evaluated at compile time only: an element check of a run-time
//! algorithm, which a `for_constexpr` loop of `static_assert`s would compile as
//! a function per element, called at run time, whose count grows with the
//! elements of large matrices. Stops at the first index failing the predicate.
template <std::size_t Size, typename Predicate>
[[nodiscard]] consteval auto all_of_indexes(Predicate predicate) -> bool {
  return all_of_indexes_detail(predicate, std::make_index_sequence<Size>{});
}

template <std::size_t Row, typename Predicate, std::size_t... Columns>
[[nodiscard]] consteval auto
all_of_row(const Predicate &predicate,
           [[maybe_unused]] std::index_sequence<Columns...> columns) -> bool {
  return (predicate(std::integral_constant<std::size_t, Row>{},
                    std::integral_constant<std::size_t, Columns>{}) and
          ...);
}

template <std::size_t Columns, typename Predicate, std::size_t... Rows>
[[nodiscard]] consteval auto
all_of_positions_detail(const Predicate &predicate,
                        [[maybe_unused]] std::index_sequence<Rows...> rows)
    -> bool {
  return (all_of_row<Rows>(predicate, std::make_index_sequence<Columns>{}) and
          ...);
}

//! @brief Whether the predicate holds at each compile-time position of a
//! shape, as a row and a column `std::integral_constant` arguments.
//!
//! @details Evaluated at compile time only, as `all_of_indexes`.
template <std::size_t Rows, std::size_t Columns, typename Predicate>
[[nodiscard]] consteval auto all_of_positions(Predicate predicate) -> bool {
  return all_of_positions_detail<Columns>(predicate,
                                          std::make_index_sequence<Rows>{});
}

//! @brief The object whose address identifies a type in constant evaluation.
//!
//! @details One variable per type, so that comparing types costs a comparison
//! of addresses rather than an instantiation per pair of types.
template <typename Type> inline constexpr char type_token{};

//! @brief The types at one index of several index tuples, as one type.
//!
//! @details Declared only: naming it never completes it.
template <typename... Types> struct index_types;

template <std::size_t Index, typename... Indexes>
using index_types_at = index_types<std::tuple_element_t<Index, Indexes>...>;

//! @brief The first index of each distinct combination of the types of several
//! index tuples, in increasing order, and their count.
template <std::size_t Size> struct distinct_index_list {
  std::array<std::size_t, Size> indexes{};
  std::size_t count{0};
};

//! @brief The first index of each distinct combination of the types at an
//! index of several index tuples of the same size.
//!
//! @complexity One type instantiation per index, `O(s)`, and a count of address
//! comparisons of the size `s` times the count `d` of distinct combinations,
//! `O(sd)`, at most.
template <std::size_t Size, typename... Indexes, std::size_t... Is>
[[nodiscard]] consteval auto
distinct_indexes([[maybe_unused]] std::index_sequence<Is...> indexes)
    -> distinct_index_list<Size> {
  const std::array<const char *, Size> tokens{
      &type_token<index_types_at<Is, Indexes...>>...};
  std::array<const char *, Size> distinct_tokens{};
  distinct_index_list<Size> result;
  auto distinct_token{distinct_tokens.begin()};
  auto distinct_index{result.indexes.begin()};
  std::size_t index{0};

  for (const char *const token : tokens) {
    bool distinct{true};

    for (auto seen{distinct_tokens.begin()}; seen != distinct_token; ++seen) {
      distinct = distinct and *seen != token;
    }

    if (distinct) {
      *distinct_token = token;
      ++distinct_token;
      *distinct_index = index;
      ++distinct_index;
      ++result.count;
    }

    ++index;
  }

  return result;
}

template <auto Rows, auto Columns, std::size_t Row, typename Predicate,
          std::size_t... Cs>
[[nodiscard]] consteval auto
all_of_distinct_row(const Predicate &predicate,
                    [[maybe_unused]] std::index_sequence<Cs...> columns)
    -> bool {
  return (
      predicate(std::integral_constant<std::size_t, Rows.indexes[Row]>{},
                std::integral_constant<std::size_t, Columns.indexes[Cs]>{}) and
      ...);
}

template <auto Rows, auto Columns, typename Predicate, std::size_t... Rs>
[[nodiscard]] consteval auto all_of_distinct_positions_detail(
    const Predicate &predicate,
    [[maybe_unused]] std::index_sequence<Rs...> rows) -> bool {
  return (all_of_distinct_row<Rows, Columns, Rs>(
              predicate, std::make_index_sequence<Columns.count>{}) and
          ...);
}

template <typename First, typename... Rest> struct first_of {
  using type = First;
};

//! @brief The first row of each distinct combination of the row index types of
//! typed matrices of the same shape, and their count.
//!
//! @details A variable template, of static storage duration, rather than a
//! `constexpr` local variable of the `consteval` function using it as a
//! template argument: MSVC rejects a local variable as a template argument
//! (C2131, C2971).
template <typename... Matrices>
inline constexpr auto distinct_rows{
    distinct_indexes<first_of<Matrices...>::type::rows,
                     typename Matrices::row_indexes...>(
        std::make_index_sequence<first_of<Matrices...>::type::rows>{})};

//! @brief The first column of each distinct combination of the column index
//! types of typed matrices of the same shape, and their count.
template <typename... Matrices>
inline constexpr auto distinct_columns{
    distinct_indexes<first_of<Matrices...>::type::columns,
                     typename Matrices::column_indexes...>(
        std::make_index_sequence<first_of<Matrices...>::type::columns>{})};

//! @brief Whether the predicate holds at each compile-time position of typed
//! matrices of the same shape, as a row and a column `std::integral_constant`
//! arguments, checked once per distinct combination of their element types.
//!
//! @details The type of an element is the product of the types of its row and
//! column indexes. Two rows whose index types are the same in every matrix
//! hold the same element types, and so do two such columns: the predicate is
//! evaluated at the first row of each distinct combination of row index types
//! and the first column of each distinct combination of column index types
//! only. A matrix of a few kinds of elements repeated over its rows and columns
//! is checked at a cost that grows with its kinds of elements, not with its
//! size. Evaluated at compile time only, as `all_of_positions`.
//!
//! @pre Every matrix is of the same shape, and the predicate depends on the
//! position only through the element types of the matrices.
//!
//! @tparam Matrices The typed matrices whose element types the predicate
//! checks.
template <typename... Matrices, typename Predicate>
[[nodiscard]] consteval auto all_of_distinct_positions(Predicate predicate)
    -> bool {
  return all_of_distinct_positions_detail<distinct_rows<Matrices...>,
                                          distinct_columns<Matrices...>>(
      predicate, std::make_index_sequence<distinct_rows<Matrices...>.count>{});
}

//! @brief The first row of each distinct combination of the left operand and
//! result row index types of a product, and their count.
template <typename Lhs, typename Result>
inline constexpr auto distinct_term_rows{
    distinct_indexes<Lhs::rows, typename Lhs::row_indexes,
                     typename Result::row_indexes>(
        std::make_index_sequence<Lhs::rows>{})};

//! @brief The first column of each distinct combination of the right operand
//! and result column index types of a product, and their count.
template <typename Rhs, typename Result>
inline constexpr auto distinct_term_columns{
    distinct_indexes<Rhs::columns, typename Rhs::column_indexes,
                     typename Result::column_indexes>(
        std::make_index_sequence<Rhs::columns>{})};

//! @brief The first inner index of each distinct combination of the left
//! operand column and right operand row index types of a product, and their
//! count.
template <typename Lhs, typename Rhs>
inline constexpr auto distinct_term_inners{
    distinct_indexes<Lhs::columns, typename Lhs::column_indexes,
                     typename Rhs::row_indexes>(
        std::make_index_sequence<Lhs::columns>{})};

template <auto Inners, typename Predicate, typename Row, typename Column,
          std::size_t... Ks>
[[nodiscard]] consteval auto
all_of_distinct_inners(const Predicate &predicate, Row row, Column column,
                       [[maybe_unused]] std::index_sequence<Ks...> inners)
    -> bool {
  return (
      predicate(row, column,
                std::integral_constant<std::size_t, Inners.indexes[Ks]>{}) and
      ...);
}

//! @brief Whether the predicate holds at each compile-time term of the product
//! of two typed matrices into a result, as a row, a column, and an inner
//! `std::integral_constant` arguments, checked once per distinct combination of
//! their element types.
//!
//! @details The term at the row `i`, the column `j`, and the inner index `k`
//! multiplies the left element at `(i, k)` by the right element at `(k, j)`
//! into the result element at `(i, j)`. The type of an element is the product
//! of the types of its row and column indexes: the predicate is evaluated at
//! the first row of each distinct combination of the left and result row index
//! types, the first column of each distinct combination of the right and
//! result column index types, and the first inner index of each distinct
//! combination of the left column and right row index types only. A product of
//! a few kinds of elements is checked at a cost that grows with its kinds of
//! elements, not with the cube of its size. Evaluated at compile time only, as
//! `all_of_positions`.
//!
//! @pre The matrices are of product-compatible shapes, and the predicate
//! depends on the term only through the element types of the matrices.
//!
//! @tparam Lhs The left operand typed matrix type.
//! @tparam Rhs The right operand typed matrix type.
//! @tparam Result The result typed matrix type.
template <typename Lhs, typename Rhs, typename Result, typename Predicate>
[[nodiscard]] consteval auto all_of_distinct_terms(Predicate predicate)
    -> bool {
  return all_of_distinct_positions_detail<distinct_term_rows<Lhs, Result>,
                                          distinct_term_columns<Rhs, Result>>(
      [&predicate](auto i, auto j) -> bool {
        return all_of_distinct_inners<distinct_term_inners<Lhs, Rhs>>(
            predicate, i, j,
            std::make_index_sequence<distinct_term_inners<Lhs, Rhs>.count>{});
      },
      std::make_index_sequence<distinct_term_rows<Lhs, Result>.count>{});
}

//! @brief Whether the type is a typed matrix class template instantiation.
//!
//! @details Matched by partial specialization on the template arguments alone,
//! so asking about any other type never instantiates it. Probing a member of
//! the type instead would complete it: completing a `std::tuple` is then
//! reentrant when that question arises while selecting its own
//! `std::tuple_size` specialization, as libc++'s does by evaluating
//! `std::tuple_size_v` of itself in its class definition.
template <typename Type> struct is_typed_matrix : std::false_type {};

template <typename Matrix, typename RowIndexes, typename ColumnIndexes>
struct is_typed_matrix<typed_matrix<Matrix, RowIndexes, ColumnIndexes>>
    : std::true_type {};

template <typename Type>
concept same_as_typed_matrix =
    is_typed_matrix<std::remove_cvref_t<Type>>::value;

//! @brief Access the storage element at the given storage row and column.
//!
//! @details Tries the storage access syntaxes from most to least specific: a
//! two-index subscript, a two-index call operator, and a two-index `.at()`
//! member. Each overload spells its access in its return type, so naming the
//! type of an access only needs the declaration: the body, with its index
//! conversions, is not instantiated.
template <typename Storage>
[[nodiscard]] constexpr auto access_element(Storage &storage, auto row,
                                            auto column)
    -> decltype(storage[row, column]) {
  return storage[row, column];
}

template <typename Storage>
[[nodiscard]] constexpr auto access_element(Storage &storage, auto row,
                                            auto column)
    -> decltype(storage(row, column))
  requires(not requires { storage[row, column]; })
{
  return storage(row, column);
}

template <typename Storage>
[[nodiscard]] constexpr auto access_element(Storage &storage, auto row,
                                            auto column)
    -> decltype(storage.at(row, column))
  requires(
      not requires { storage[row, column]; } and
      not requires { storage(row, column); })
{
  return storage.at(row, column);
}

//! @brief An index argument converting to exactly the `Index` type.
//!
//! @details Only named in unevaluated operands, never constructed. Its
//! conversion function template deduces the parameter type of the access it
//! is passed to, and is constrained to `Index` alone: an access accepting it
//! takes `Index` as its exact index parameter type.
template <typename Index> struct exact_index {
  template <std::same_as<Index> Type> operator Type() const noexcept;
};

//! @brief Whether the storage element access takes exactly `Index` indexes.
//!
//! @details The access with `Index` indexes must also reach the same access as
//! with `std::size_t` indexes, so that a templated access selecting another
//! overload for a class type argument, as Eigen's `IndexedView` call operator,
//! does not match.
template <typename Storage, typename Index>
concept indexed_by = requires(Storage &storage) {
  {
    access_element(storage, exact_index<Index>{}, exact_index<Index>{})
  } -> std::same_as<decltype(access_element(storage, std::size_t{},
                                            std::size_t{}))>;
};

//! @brief A candidate storage index type, matching or not.
template <typename Index, bool Matches = true>
struct index_candidate : std::bool_constant<Matches> {
  using type = Index;
};

//! @brief The index type of the storage element access.
//!
//! @details The first standard integer type the access takes as its exact
//! index parameter type, such as Eigen's signed `Index` or Armadillo's
//! unsigned `uword`. Otherwise `std::size_t`, for an access taking any index
//! type and converting it itself, such as `std::mdspan`'s.
template <typename Storage>
using storage_index = typename std::disjunction<
    index_candidate<std::size_t, indexed_by<Storage, std::size_t>>,
    index_candidate<std::ptrdiff_t, indexed_by<Storage, std::ptrdiff_t>>,
    index_candidate<int, indexed_by<Storage, int>>,
    index_candidate<unsigned int, indexed_by<Storage, unsigned int>>,
    index_candidate<long, indexed_by<Storage, long>>,
    index_candidate<unsigned long, indexed_by<Storage, unsigned long>>,
    index_candidate<long long, indexed_by<Storage, long long>>,
    index_candidate<unsigned long long,
                    indexed_by<Storage, unsigned long long>>,
    index_candidate<short, indexed_by<Storage, short>>,
    index_candidate<unsigned short, indexed_by<Storage, unsigned short>>,
    index_candidate<std::size_t>>::type;

//! @brief The storage row and column of the given typed matrix index(es).
//!
//! @details Two indexes as-is, the linear index of a one-dimension matrix split
//! row-major as `element` does, no index to the origin.
//!
//! @tparam Columns The count of columns of the typed matrix.
//!
//! @param indexes Compile-time or runtime position(s) of the element.
template <std::size_t Columns>
[[nodiscard]] constexpr auto
storage_position(std::convertible_to<std::size_t> auto... indexes)
    -> std::array<std::size_t, 2> {
  if constexpr (sizeof...(indexes) == 2) {
    return {static_cast<std::size_t>(indexes)...};
  } else if constexpr (sizeof...(indexes) == 1) {
    const std::size_t index{static_cast<std::size_t>(indexes)...};
    return {index / Columns, index % Columns};
  } else {
    return {0, 0};
  }
}

//! @brief Read the storage element at the given typed matrix index(es).
//!
//! @details Maps the index(es) to a storage row and column, see
//! `storage_position`. Then reads through a composed `typed_matrix`
//! storage, a two-index element access, or a materialized expression template,
//! in that order. The row and column cast to the storage index type, so none
//! reaches the storage through an implicit sign or narrowing conversion.
//!
//! @tparam Columns The count of columns of the typed matrix.
//!
//! @param storage Passed unforwarded, as an lvalue: constness, not value
//! category, flows from the caller.
//! @param indexes Compile-time or runtime position(s) of the element.
template <std::size_t Columns, typename Storage>
[[nodiscard]] constexpr auto
read_element(Storage &&storage,
             std::convertible_to<std::size_t> auto... indexes)
    -> decltype(auto) {
  const auto [row, column]{storage_position<Columns>(indexes...)};

  if constexpr (same_as_typed_matrix<Storage>) {
    return read_element<Columns>(storage.data(), indexes...);
  } else if constexpr (requires { access_element(storage, row, column); }) {
    using index = storage_index<std::remove_reference_t<Storage>>;

    return access_element(storage, static_cast<index>(row),
                          static_cast<index>(column));
  } else if constexpr (requires { storage.eval(); }) {
    // `auto{...}` copies the element out of the local evaluation before it
    // goes out of scope.
    auto evaluated{storage.eval()};
    return auto{read_element<Columns>(evaluated, indexes...)};
  } else {
    static_assert(sizeof(Storage) == 0,
                  "Element access is not supported for this linear algebra "
                  "backend.");
  }
}

//! @brief Read the storage element at the given compile-time typed matrix
//! index(es).
//!
//! @details Offers the storage the position as compile-time constants, of the
//! standard type of the `_i` literal, as `write_element_at` does, for a storage
//! whose element access depends on the position, which then needs no run-time
//! lookup of it. A storage without a subscript of two indexes reads as for a
//! run-time position.
//!
//! @tparam Columns The count of columns of the typed matrix.
//! @tparam Indexes Compile-time position(s) of the element.
//!
//! @param storage Passed unforwarded, as an lvalue: constness, not value
//! category, flows from the caller.
template <std::size_t Columns, auto... Indexes, typename Storage>
[[nodiscard]] constexpr auto read_element_at(Storage &&storage)
    -> decltype(auto) {
  static constexpr std::array<std::size_t, 2> position{
      storage_position<Columns>(Indexes...)};

  using row = std::integral_constant<std::size_t, position[0]>;
  using column = std::integral_constant<std::size_t, position[1]>;

  if constexpr (same_as_typed_matrix<Storage>) {
    return read_element_at<Columns, Indexes...>(storage.data());
  } else if constexpr (requires { storage[row{}, column{}]; }) {
    return storage[row{}, column{}];
  } else {
    return read_element<Columns>(storage, Indexes...);
  }
}

//! @brief Write the storage element at the given typed matrix index(es).
//!
//! @details Writes through `read_element`, whose access must therefore yield a
//! reference. The `value` is already converted to the storage underlying type.
template <std::size_t Columns, typename Storage, typename Value>
constexpr void write_element(Storage &&storage, Value &&value,
                             std::convertible_to<std::size_t> auto... indexes) {
  static_assert(std::is_lvalue_reference_v<decltype(read_element<Columns>(
                    storage, indexes...))>,
                "Element write access requires a referenceable storage "
                "element.");

  read_element<Columns>(storage, indexes...) = std::forward<Value>(value);
}

//! @brief Concept of a storage with a reference to its element at the given
//! compile-time storage row and column, through either element access.
//!
//! @tparam Storage The backend matrix type.
//! @tparam Columns The count of columns of the typed matrix.
//! @tparam Row The storage row of the element.
//! @tparam Column The storage column of the element.
template <typename Storage, std::size_t Columns, std::size_t Row,
          std::size_t Column>
concept writable_element_at =
    requires(Storage &storage) {
      requires std::is_lvalue_reference_v<
          decltype(storage[std::integral_constant<std::size_t, Row>{},
                           std::integral_constant<std::size_t, Column>{}])>;
    } or
    std::is_lvalue_reference_v<decltype(read_element<Columns>(
        std::declval<Storage &>(), Row, Column))>;

//! @brief Write the storage element at the given compile-time typed matrix
//! index(es).
//!
//! @details Offers the storage the position as compile-time constants, of the
//! standard type of the `_i` literal, for a storage whose addressable elements
//! depend on the position. A storage without a reference for this position
//! writes as for a run-time position.
//!
//! @tparam Columns The count of columns of the typed matrix.
//! @tparam Indexes Compile-time position(s) of the element.
template <std::size_t Columns, auto... Indexes, typename Storage,
          typename Value>
constexpr void write_element_at(Storage &&storage, Value &&value) {
  static constexpr std::array<std::size_t, 2> position{
      storage_position<Columns>(Indexes...)};

  using row = std::integral_constant<std::size_t, position[0]>;
  using column = std::integral_constant<std::size_t, position[1]>;

  if constexpr (requires {
                  requires std::is_lvalue_reference_v<
                      decltype(storage[row{}, column{}])>;
                }) {
    storage[row{}, column{}] = std::forward<Value>(value);
  } else {
    write_element<Columns>(storage, std::forward<Value>(value), Indexes...);
  }
}

//! @brief Deduces the scalar representation type stored by a linear algebra
//! backend.
//!
//! @details The type obtained by reading a backend's first element, decayed,
//! recursing through this library's own alias for a composed `typed_matrix`
//! backend. No backend-specific member type name (Eigen's `Scalar`,
//! `std::mdspan`'s `element_type`, ...) is spelled: the probe rides on the same
//! element access `typed_matrix` already relies on for every backend it
//! composes. See `read_element`.
template <typename Type> struct underlying_deducer {
  [[nodiscard]] static constexpr auto operator()() {
    using matrix = std::remove_cvref_t<Type>;

    if constexpr (same_as_typed_matrix<matrix>) {
      return std::type_identity<typename matrix::underlying>{};
    } else {
      // The count of columns only matters to a linear index.
      return std::type_identity<std::remove_cvref_t<decltype(read_element<1>(
          std::declval<const matrix &>(), std::size_t{0}, std::size_t{0}))>>{};
    }
  }
};

template <typename Type>
using underlying =
    typename std::invoke_result_t<underlying_deducer<Type>>::type;

template <std::size_t Rows, std::size_t Columns>
constexpr std::size_t rank{[] {
  if constexpr (Rows > 1 && Columns > 1) {
    return 2;
  } else if constexpr (Rows == 1 && Columns == 1) {
    return 0;
  } else {
    return 1;
  }
}()};

//! @brief The type of the element at the given row and column matrix
//! indexes.
//!
//! @details Internal helper, oblivious to the matrix's rank. Reused by the
//! rank-checked `element_selector` specializations below and by algorithms that
//! must visit every row and column position of a matrix regardless of its
//! rank, for example homogeneity checks.
template <typename Type, std::size_t RowIndex, std::size_t ColumnIndex>
using element_at = std::remove_cvref_t<product<
    std::tuple_element_t<RowIndex,
                         typename std::remove_cvref_t<Type>::row_indexes>,
    std::tuple_element_t<ColumnIndex,
                         typename std::remove_cvref_t<Type>::column_indexes>>>;

//! @brief Linear algebra element type specialization point.
//!
//! @details The count of indexes must match the rank of the matrix: no
//! index for a singleton matrix, one index for a row or column vector, two
//! indexes for any other matrix. Naming
//! `element_selector<Type, Indexes...>::type` is always well-formed regardless
//! of the count of indexes matching the rank of the matrix: standard library
//! facilities may need to complete this placeholder `type` while probing
//! members excluded by their own `requires` clause, so completion must stay
//! harmless. Only an actual construction attempt, the signature of a genuine
//! mismatch, is diagnosed, by deleting every constructor.
template <typename Type, std::size_t... Indexes> struct element_selector {
  struct type {
    type() = delete;
    type(const type &) = delete;
    type(type &&) = delete;
    ~type() = delete;
    type &operator=(const type &) = delete;
    type &operator=(type &&) = delete;
  };
};

template <typename Type, std::size_t RowIndex, std::size_t ColumnIndex>
  requires(rank<std::remove_cvref_t<Type>::rows,
                std::remove_cvref_t<Type>::columns> == 2)
struct element_selector<Type, RowIndex, ColumnIndex> {
  using type = element_at<Type, RowIndex, ColumnIndex>;
};

template <typename Type, std::size_t Index>
  requires(rank<std::remove_cvref_t<Type>::rows,
                std::remove_cvref_t<Type>::columns> == 1)
struct element_selector<Type, Index> {
  using type = element_at<Type, Index / std::remove_cvref_t<Type>::columns,
                          Index % std::remove_cvref_t<Type>::columns>;
};

template <typename Type>
  requires(rank<std::remove_cvref_t<Type>::rows,
                std::remove_cvref_t<Type>::columns> == 0)
struct element_selector<Type> {
  using type = element_at<Type, 0, 0>;
};

template <typename Type, std::size_t... Indexes>
using element = element_selector<Type, Indexes...>::type;

//! @brief The row-major tuple of every element type of the typed matrix.
//!
//! @details One entry per position, `rows * columns` in total, following the
//! same rank-oblivious row/column mapping as `element_at` (and therefore as
//! `element` and `at`). Built from `element_at` so the type reported for a
//! position is exactly the one `at<Row, Column>()` yields there.
//!
//! @tparam Type The typed matrix type to enumerate.
template <same_as_typed_matrix Type> struct typed_matrix_tupler {
  using matrix = std::remove_cvref_t<Type>;

  template <typename = std::make_index_sequence<matrix::rows * matrix::columns>>
  struct helper;

  template <std::size_t... Indexes>
  struct helper<std::index_sequence<Indexes...>> {
    using type = std::tuple<element_at<matrix, Indexes / matrix::columns,
                                       Indexes % matrix::columns>...>;
  };

  using type = typename helper<>::type;
};

template <same_as_typed_matrix Type>
using tuple_typed_matrix = typename typed_matrix_tupler<Type>::type;

//! @brief The linear position of the first `Tuple` element implicitly
//! convertible to `To`, or `std::tuple_size_v<Tuple>` when none is.
//!
//! @details The direction is element-to-request: a position matches when its
//! type implicitly converts to `To`. Row-major, like `tuple_typed_matrix`. Use
//! `count_convertible_indexes` to detect an ambiguous request before trusting
//! this position.
template <typename To, typename Tuple>
constexpr auto find_first_convertible_index() -> std::size_t {
  constexpr std::size_t size{std::tuple_size_v<Tuple>};

  constexpr auto search{
      []<std::size_t... Indexes>(std::index_sequence<Indexes...>) {
        std::size_t result{0};

        (void)((std::is_convertible_v<std::tuple_element_t<Indexes, Tuple>, To>
                    ? true
                    : (++result, false)) ||
               ...);

        return result;
      }};

  return search(std::make_index_sequence<size>{});
}

//! @brief The count of `Tuple` elements implicitly convertible to `To`.
//!
//! @details More than one means a by-type lookup of `To` would be ambiguous.
//! Same element-to-request direction as `find_first_convertible_index`.
template <typename To, typename Tuple>
constexpr auto count_convertible_indexes() -> std::size_t {
  constexpr auto counter{
      []<std::size_t... Indexes>(std::index_sequence<Indexes...>) {
        return (std::size_t{0} + ... +
                (std::is_convertible_v<std::tuple_element_t<Indexes, Tuple>, To>
                     ? std::size_t{1}
                     : std::size_t{0}));
      }};

  return counter(std::make_index_sequence<std::tuple_size_v<Tuple>>{});
}

//! @brief Concept of a typed matrix in which exactly one element type is
//! implicitly convertible to `Type`.
//!
//! @details The exact, per-request precondition of a by-type lookup: the
//! request names a single position, whatever the other positions' types. The
//! direction is element-to-request, as in `count_convertible_indexes`.
//!
//! @tparam TypedMatrix The typed matrix type to look into.
//! @tparam Type The requested type the element is looked up by.
template <typename TypedMatrix, typename Type>
concept locatable_by =
    same_as_typed_matrix<TypedMatrix> and
    count_convertible_indexes<Type, tuple_typed_matrix<TypedMatrix>>() == 1;

template <typename Type> constexpr auto is_uniform_typed_matrix() -> bool {
  using matrix = std::remove_cvref_t<Type>;
  bool result{true};

  for_constexpr<matrix::rows>([&result](auto i) {
    for_constexpr<matrix::columns>([&result, &i](auto j) {
      result &=
          std::is_same_v<element_at<matrix, i, j>, element_at<matrix, 0, 0>>;
    });
  });

  return result;
}

template <typename Type>
concept uniform_typed_matrix =
    same_as_typed_matrix<Type> and is_uniform_typed_matrix<Type>();

template <typename Indexes> inline constexpr bool is_identity_indexes{false};

template <typename... Types>
inline constexpr bool is_identity_indexes<std::tuple<Types...>>{
    (std::same_as<Types, std::identity> and ...)};

//! @brief Concept of a typed matrix whose row and column indexes are all the
//! dimensionless `std::identity`, an untyped matrix of its underlying type.
//!
//! @details Decided on the indexes alone, without forming any element type, so
//! that algorithms can skip their per-element verifications at a cost linear
//! in the size of the matrix.
template <typename Type>
concept identity_typed_matrix =
    same_as_typed_matrix<Type> and
    is_identity_indexes<typename std::remove_cvref_t<Type>::row_indexes> and
    is_identity_indexes<typename std::remove_cvref_t<Type>::column_indexes>;

template <typename Type>
concept column_typed_matrix =
    same_as_typed_matrix<Type> and (std::remove_cvref_t<Type>::columns == 1);

template <typename Type>
concept row_typed_matrix =
    same_as_typed_matrix<Type> and (std::remove_cvref_t<Type>::rows == 1);

template <typename Type, auto Rank>
concept rank_typed_matrix = same_as_typed_matrix<Type> and
                            (rank<std::remove_cvref_t<Type>::rows,
                                  std::remove_cvref_t<Type>::columns> == Rank);

template <typename Lhs, typename Rhs>
concept same_shape =
    same_as_typed_matrix<Lhs> and same_as_typed_matrix<Rhs> and
    (std::remove_cvref_t<Lhs>::rows == std::remove_cvref_t<Rhs>::rows) and
    (std::remove_cvref_t<Lhs>::columns == std::remove_cvref_t<Rhs>::columns);

//! @brief Whether each element type of a typed matrix implicitly converts to
//! the corresponding element type of another typed matrix of the same shape.
//!
//! @details The element types are compared, not the indexes: the split of an
//! element type between its row and column indexes is not unique.
//!
//! @tparam From The source typed matrix type.
//! @tparam To The destination typed matrix type, of the same shape.
template <typename From, typename To>
constexpr auto is_convertible_typed_matrix() -> bool {
  using from_matrix = std::remove_cvref_t<From>;
  using to_matrix = std::remove_cvref_t<To>;
  bool result{true};

  for_constexpr<to_matrix::rows>([&result](auto i) {
    for_constexpr<to_matrix::columns>([&result, &i](auto j) {
      result &= std::is_convertible_v<element_at<from_matrix, i, j>,
                                      element_at<to_matrix, i, j>>;
    });
  });

  return result;
}

//! @brief Whether the same stored number means the same value in two element
//! types.
//!
//! @details The storage holds bare numbers, each in its own element's unit. A
//! computation on the storage is therefore only correct between elements of one
//! scale, whether or not their types are the same: the speed and the velocity
//! in meters per second share a scale, the meter and the kilometer do not. The
//! typed values of the numbers zero and one are compared, the second telling
//! scales apart, the first offsets. Types without a common type are not of one
//! scale: comparing them directly may hard-error instead, as in Au and
//! nholthaus/units between dimensions.
//!
//! @tparam Lhs The first element type.
//! @tparam Rhs The second element type.
//! @tparam LhsUnderlying The storage type of the first element.
//! @tparam RhsUnderlying The storage type of the second element.
template <typename Lhs, typename Rhs, typename LhsUnderlying,
          typename RhsUnderlying = LhsUnderlying>
constexpr auto is_same_scale() -> bool {
  if constexpr (std::same_as<Lhs, Rhs>) {
    return true;
  } else if constexpr (requires { typename std::common_type_t<Lhs, Rhs>; }) {
    using lhs_caster = element_caster<Lhs, LhsUnderlying>;
    using rhs_caster = element_caster<Rhs, RhsUnderlying>;

    return lhs_caster{}(LhsUnderlying{1}) == rhs_caster{}(RhsUnderlying{1}) and
           lhs_caster{}(LhsUnderlying{0}) == rhs_caster{}(RhsUnderlying{0});
  } else {
    return false;
  }
}

//! @brief Whether an operation on the stored numbers of two element types is
//! that on their typed values.
//!
//! @details The operands of one scale qualify. So do the operands without a
//! common type whose typed operation is of the scale of its result: a time
//! point and a duration of the same period add up to a time point.
//!
//! @tparam Operation The function object of the addition or subtraction.
//! @tparam Lhs The left operand element type.
//! @tparam Rhs The right operand element type.
//! @tparam Underlying The storage type of the elements.
template <typename Operation, typename Lhs, typename Rhs, typename Underlying>
constexpr auto is_same_scale_operation() -> bool {
  if constexpr (is_same_scale<Lhs, Rhs, Underlying>()) {
    return true;
  } else if constexpr (requires { typename std::common_type_t<Lhs, Rhs>; }) {
    return false;
  } else if constexpr (std::invocable<Operation, Lhs, Rhs>) {
    using result =
        std::remove_cvref_t<std::invoke_result_t<Operation, Lhs, Rhs>>;

    const auto is_same{[](Underlying lhs, Underlying rhs) -> bool {
      return Operation{}(element_caster<Lhs, Underlying>{}(lhs),
                         element_caster<Rhs, Underlying>{}(rhs)) ==
             element_caster<result, Underlying>{}(Operation{}(lhs, rhs));
    }};

    return is_same(Underlying{0}, Underlying{0}) and
           is_same(Underlying{1}, Underlying{0}) and
           is_same(Underlying{1}, Underlying{1});
  } else {
    return false;
  }
}

//! @brief Whether each element type of a typed matrix is of the same scale as
//! the corresponding element type of another typed matrix of the same shape.
//!
//! @tparam From The source typed matrix type.
//! @tparam To The destination typed matrix type, of the same shape.
template <typename From, typename To>
constexpr auto is_same_scale_typed_matrix() -> bool {
  using from_matrix = std::remove_cvref_t<From>;
  using to_matrix = std::remove_cvref_t<To>;
  bool result{true};

  for_constexpr<to_matrix::rows>([&result](auto i) {
    for_constexpr<to_matrix::columns>([&result, &i](auto j) {
      result &= is_same_scale<
          element_at<from_matrix, i, j>, element_at<to_matrix, i, j>,
          typename from_matrix::underlying, typename to_matrix::underlying>();
    });
  });

  return result;
}

//! @brief Concept of a backend matrix holding its own elements, independent
//! from any other: the precondition to hold values converted from another
//! matrix. A view has no storage of its own: copying one shares the viewed
//! elements, which are the ones `std::mdspan` exposes through `data_handle()`.
template <typename Matrix>
concept owning_storage = std::default_initializable<Matrix> and
                         not requires(Matrix &value) { value.data_handle(); };

//! @brief Concept of a typed matrix a compound assignment can modify: not
//! constant, of a storage holding its own elements or of a view of elements it
//! can write, which neither an expression nor a view of constant elements is.
template <typename Type>
concept modifiable_typed_matrix =
    same_as_typed_matrix<Type> and
    (not std::is_const_v<std::remove_reference_t<Type>>) and
    (owning_storage<typename std::remove_cvref_t<Type>::matrix> or
     std::is_assignable_v<
         decltype(read_element<std::remove_cvref_t<Type>::columns>(
             std::declval<typename std::remove_cvref_t<Type>::matrix &>(),
             std::size_t{0}, std::size_t{0})),
         typename std::remove_cvref_t<Type>::underlying>);

//! @brief Concept of a conversion keeping the fraction of a value, which the
//! implicit conversion of a floating-point number to an integer loses.
template <typename From, typename To>
concept keeps_fraction = not(std::floating_point<From> and std::integral<To>);

//! @brief Whether every value of an arithmetic type is exactly a value of
//! another arithmetic type.
//!
//! @details A floating-point type holds every value of a floating-point type of
//! no more digits and no wider exponent range, and of an integer type of no
//! more digits. An integer type holds every value of an integer type of no more
//! digits, unless only the source is signed, and of no floating-point type.
template <typename From, typename To>
[[nodiscard]] consteval auto is_exact_arithmetic() -> bool {
  using from = std::numeric_limits<From>;
  using to = std::numeric_limits<To>;

  if constexpr (std::floating_point<To>) {
    if constexpr (std::floating_point<From>) {
      return from::radix == to::radix and from::digits <= to::digits and
             from::max_exponent <= to::max_exponent and
             from::min_exponent >= to::min_exponent;
    } else {
      return to::radix == 2 and from::digits <= to::digits;
    }
  } else if constexpr (std::floating_point<From>) {
    return false;
  } else {
    return (to::is_signed or not from::is_signed) and
           from::digits <= to::digits;
  }
}

//! @brief Concept of a conversion keeping every value.
//!
//! @details Between arithmetic types, when the type holds every value of the
//! other exactly. The conversion of a class type, such as a quantity, is that
//! of its element caster.
template <typename From, typename To>
concept keeps_value =
    not(std::is_arithmetic_v<From> and std::is_arithmetic_v<To>) or
    is_exact_arithmetic<From, To>();

//! @brief Whether a result of the stored numbers of elements of type `From`
//! assigns as is to elements of type `To`.
//!
//! @details The element converts implicitly, keeping its fraction, and the
//! types are of one scale, as the numbers are not converted.
template <typename From, typename To, typename FromUnderlying,
          typename ToUnderlying>
[[nodiscard]] consteval auto is_assignable_in_place() -> bool {
  if constexpr (std::is_convertible_v<From, To> and keeps_fraction<From, To>) {
    return is_same_scale<From, To, FromUnderlying, ToUnderlying>();
  } else {
    return false;
  }
}

//! @brief Whether each element of an element-wise operation assigns in place to
//! that of its left operand.
//!
//! @details The operands are of one scale, as their stored numbers are combined
//! directly, and the typed result converts to the left operand's element type.
//!
//! @tparam Operation The function object of the operation.
//! @tparam Lhs The left operand typed matrix type, the result.
//! @tparam Rhs The right operand typed matrix type, of the same shape.
template <typename Operation, typename Lhs, typename Rhs>
[[nodiscard]] consteval auto is_elementwise_assignable() -> bool {
  return all_of_distinct_positions<Lhs, Rhs>([](auto i, auto j) -> bool {
    using lhs_element = element_at<Lhs, i, j>;
    using rhs_element = element_at<Rhs, i, j>;

    // The scale first: the operation may hard-error instead of being absent,
    // as in Au between dimensions.
    if constexpr (not is_same_scale<lhs_element, rhs_element,
                                    typename Lhs::underlying,
                                    typename Rhs::underlying>()) {
      return false;
    } else if constexpr (std::invocable<Operation, const lhs_element &,
                                        const rhs_element &>) {
      using result = std::remove_cvref_t<std::invoke_result_t<
          Operation, const lhs_element &, const rhs_element &>>;

      return std::is_convertible_v<result, lhs_element> and
             keeps_fraction<result, lhs_element>;
    } else {
      return false;
    }
  });
}

//! @brief Concept of typed matrices, singletons excepted, whose element-wise
//! operation assigns in place to the left operand.
//!
//! @details Of one storage type: a backend may hard-error on mixing two, as
//! Eigen does.
template <typename Operation, typename Lhs, typename Rhs>
concept elementwise_assignable =
    modifiable_typed_matrix<Lhs> and same_shape<Lhs, Rhs> and
    (not rank_typed_matrix<Lhs, 0>) and
    std::same_as<typename std::remove_cvref_t<Rhs>::underlying,
                 typename std::remove_cvref_t<Lhs>::underlying> and
    is_elementwise_assignable<Operation, std::remove_cvref_t<Lhs>,
                              std::remove_cvref_t<Rhs>>();

//! @brief Concept of elements an operation can be asked of without a hard
//! error, which Au's addition of two dimensions is: those of a product, of a
//! common type, converting to the assigned one, or adding to it in place, as a
//! duration to a time point.
template <typename Operation, typename Lhs, typename Rhs>
concept combinable = std::same_as<Operation, std::multiplies<>> or
                     std::is_convertible_v<Rhs, Lhs> or
                     requires { typename std::common_type_t<Lhs, Rhs>; } or
                     (std::same_as<Operation, std::plus<>> and
                      requires(Lhs &lhs, const Rhs &rhs) { lhs += rhs; }) or
                     (std::same_as<Operation, std::minus<>> and
                      requires(Lhs &lhs, const Rhs &rhs) { lhs -= rhs; });

//! @brief Concept of a singleton whose operation with an element assigns to it.
//!
//! @details Computed on the typed elements, the scales of which may then
//! differ, as for the binary operators of a singleton. The element converts to
//! that of the singleton without a loss.
template <typename Operation, typename Lhs, typename Element>
concept singleton_assignable =
    modifiable_typed_matrix<Lhs> and rank_typed_matrix<Lhs, 0> and
    keeps_value<std::remove_cvref_t<Element>, element_at<Lhs, 0, 0>> and
    combinable<Operation, element_at<Lhs, 0, 0>,
               std::remove_cvref_t<Element>> and
    std::invocable<Operation, const element_at<Lhs, 0, 0> &,
                   const std::remove_cvref_t<Element> &> and
    std::is_convertible_v<
        std::invoke_result_t<Operation, const element_at<Lhs, 0, 0> &,
                             const std::remove_cvref_t<Element> &>,
        element_at<Lhs, 0, 0>> and
    keeps_fraction<std::remove_cvref_t<std::invoke_result_t<
                       Operation, const element_at<Lhs, 0, 0> &,
                       const std::remove_cvref_t<Element> &>>,
                   element_at<Lhs, 0, 0>>;

//! @brief Assign to a singleton the result of an operation on typed elements.
template <typename Operation>
constexpr void assign_singleton(auto &lhs, const auto &value) {
  using lhs_element = element_at<decltype(lhs), 0, 0>;

  // Copy-initialization: the implicit conversion the concept verified.
  const lhs_element result = Operation{}(lhs.template at<>(), value);

  lhs.template at<>(result);
}

//! @brief The element types of a result, some of which may be absent, as the
//! product of a time point, where a typed matrix would hard-error.
template <typename Underlying, typename RowIndexes, typename ColumnIndexes>
struct result_elements {
  using underlying = Underlying;
  using row_indexes = RowIndexes;
  using column_indexes = ColumnIndexes;
};

//! @brief Whether each element of a result is present and assigns in place to
//! that of the typed matrix of the same shape.
//!
//! @tparam From The result element types.
//! @tparam To The assigned typed matrix type.
template <typename From, typename To>
[[nodiscard]] consteval auto is_result_assignable() -> bool {
  return all_of_distinct_positions<To, From>([](auto i, auto j) -> bool {
    if constexpr (requires { typename element_at<From, i, j>; }) {
      return is_assignable_in_place<
          element_at<From, i, j>, element_at<To, i, j>,
          typename From::underlying, typename To::underlying>();
    } else {
      return false;
    }
  });
}

//! @brief Whether each element the storage of `To` cannot write keeps its value
//! on conversion from `From`.
//!
//! @details An element the storage cannot write, as a structural zero, is a
//! constant of the storage, the value it reads by default. A conversion cannot
//! change it, so it is only exact when converting the element keeps that value:
//! a conversion between scales without an offset keeps a zero, one with an
//! offset, as between temperatures in degrees Celsius and in kelvin, does not.
//!
//! @tparam From The source typed matrix type.
//! @tparam To The destination typed matrix type, of the same shape.
template <typename From, typename To>
constexpr auto keeps_fixed_elements() -> bool {
  using from_matrix = std::remove_cvref_t<From>;
  using to_matrix = std::remove_cvref_t<To>;
  using storage = typename to_matrix::matrix;
  using from_underlying = typename from_matrix::underlying;
  using to_underlying = typename to_matrix::underlying;
  bool result{true};

  for_constexpr<to_matrix::rows>([&result](auto i) {
    for_constexpr<to_matrix::columns>([&result, &i](auto j) {
      if constexpr (not writable_element_at<storage, to_matrix::columns, i,
                                            j>) {
        using from_element = element_at<from_matrix, i, j>;
        using to_element = element_at<to_matrix, i, j>;

        constexpr to_underlying fixed{
            read_element<to_matrix::columns>(storage{}, i, j)};

        // Copy-initialization: the implicit conversion the concept verifies.
        const to_element converted =
            element_caster<from_element, from_underlying>{}(fixed);

        result &=
            element_caster<to_underlying, to_element>{}(converted) == fixed;
      }
    });
  });

  return result;
}

//! @brief Concept of a typed matrix implicitly convertible to another typed
//! matrix, element by element.
//!
//! @details A conversion keeps the value of each element, as converting the
//! element itself does. The matrices must be of the same shape, and each source
//! element type must implicitly convert to the corresponding destination
//! element type, otherwise a mistyped expression would be silently relabeled on
//! conversion. Elements of different scales must also convert into a storage
//! able to hold the converted values, which a non-owning view cannot, nor an
//! element the storage cannot write whose value the conversion would change.
//! Either way, the destination storage is constructed from the source storage,
//! which a storage holding fewer elements, as a narrower sparsity pattern, may
//! not be. A typed matrix converts to its own type without verifying its
//! elements, which overload resolution would otherwise do on each copy and move
//! of a typed matrix, at a cost linear in its count of elements.
//!
//! @tparam From The source typed matrix type.
//! @tparam To The destination typed matrix type.
template <typename From, typename To>
concept convertible_typed_matrix =
    std::same_as<std::remove_cvref_t<From>, std::remove_cvref_t<To>> or
    (same_shape<From, To> and is_convertible_typed_matrix<From, To>() and
     std::constructible_from<typename std::remove_cvref_t<To>::matrix,
                             decltype(std::declval<const From &>().data())> and
     (is_same_scale_typed_matrix<From, To>() or
      (owning_storage<typename std::remove_cvref_t<To>::matrix> and
       keeps_fixed_elements<From, To>())));

//! @brief A typed matrix convertible to the typed matrix `To`, of another type.
//!
//! @details Practical to disambiguate the forwarding converting constructor and
//! assignment operator from the copy and move ones, which then also take a
//! non-const lvalue of the same type. The type is checked first, so a typed
//! matrix of the same type is rejected without verifying its elements.
//!
//! @tparam From The source typed matrix type.
//! @tparam To The destination typed matrix type.
template <typename From, typename To>
concept other_convertible_typed_matrix =
    (not std::same_as<std::remove_cvref_t<From>, std::remove_cvref_t<To>>) and
    convertible_typed_matrix<From, To>;

//! @brief The storage of the typed matrix `To` keeping the values of `from`.
//!
//! @details Elements of one scale need no conversion: their storage is passed
//! as-is. Otherwise, each element converts through its type, read from an
//! evaluation of the source, which may be an expression template, and written
//! at its compile-time position. An element the storage cannot write keeps its
//! default value, which the concept verified the conversion keeps.
template <typename To>
[[nodiscard]] constexpr auto converted_storage(auto &&from) -> decltype(auto) {
  using from_matrix = std::remove_cvref_t<decltype(from)>;
  using to_matrix = std::remove_cvref_t<To>;

  if constexpr (is_same_scale_typed_matrix<from_matrix, to_matrix>()) {
    return std::forward<decltype(from)>(from).data();
  } else {
    using storage = typename to_matrix::matrix;
    using from_underlying = typename from_matrix::underlying;
    using to_underlying = typename to_matrix::underlying;

    const storage evaluated{from.data()};
    storage result{};

    // The casters are named directly, the `cast` object is declared after the
    // class.
    for_constexpr<to_matrix::rows>([&](auto i) {
      for_constexpr<to_matrix::columns>([&](auto j) {
        using from_element = element_at<from_matrix, i, j>;
        using to_element = element_at<to_matrix, i, j>;

        if constexpr (writable_element_at<storage, to_matrix::columns, i, j>) {
          // Copy-initialization: the implicit conversion the concept verified.
          const to_element converted =
              element_caster<from_element, from_underlying>{}(
                  read_element_at<from_matrix::columns, decltype(i)::value,
                                  decltype(j)::value>(evaluated));

          write_element_at<to_matrix::columns, decltype(i)::value,
                           decltype(j)::value>(
              result, element_caster<to_underlying, to_element>{}(converted));
        }
      });
    });

    return storage{result};
  }
}

template <typename Type, std::size_t Size> struct tupler {
  template <typename = std::make_index_sequence<Size>> struct helper;

  template <std::size_t... Indexes>
  struct helper<std::index_sequence<Indexes...>> {
    template <std::size_t> using wrap = Type;
    using type = std::tuple<wrap<Indexes>...>;
  };

  using type = typename helper<>::type;
};

//! @brief An alias for making a tuple of the same type.
//!
//! @details Not `std::tuple_cat` of a `std::array`: libstdc++ nests one
//! template instantiation per element, exceeding the depth limit near 900.
template <typename Type, std::size_t Size>
using tuple_n_type = typename tupler<Type, Size>::type;

using identity_index = std::tuple<std::identity>;

template <typename Type>
concept index =
    std::same_as<Type, std::integral_constant<std::size_t, Type::value>>;

//! @brief A type presenting the standard tuple-like protocol with exactly
//! `Size` gettable elements.
//!
//! @details Matches any type `std::tuple_size` reports as having `Size`
//! elements, each retrievable through an unqualified, index-templated `get`
//! call resolved by argument-dependent lookup, e.g. `mp_units::quantity`
//! (vector-represented quantities specialize `std::tuple_size` and
//! `std::tuple_element`, and expose `get<Index>`), `std::tuple`,
//! `std::array`, or `std::pair`. This is the same protocol structured
//! bindings rely on. Unlike duck-typing a single member name, this does not
//! collide with unrelated types: `std::chrono::duration`, for example, does
//! not specialize `std::tuple_size`.
template <typename Type, std::size_t Size>
concept tuple_like =
    requires {
      {
        std::tuple_size<std::remove_cvref_t<Type>>::value
      } -> std::convertible_to<std::size_t>;
    } and
    (std::tuple_size_v<std::remove_cvref_t<Type>> ==
     Size) and[]<std::size_t... Indexes>(std::index_sequence<Indexes...>) {
  return (requires(const Type &value) { get<Indexes>(value); } and ...);
}
(std::make_index_sequence<Size>{});

// The element-wise folds are partially specialized variable templates rather
// than immediately invoked templated lambdas: MSVC evaluating such a lambda
// within a constraint reports control reaching the end of its constexpr call
// operator, failing the constraint as not a constant expression.
template <typename Value, typename Matrix, typename Indexes>
inline constexpr bool is_convertible_tuple_like_v{false};

template <typename Value, typename Matrix, std::size_t... Indexes>
inline constexpr bool is_convertible_tuple_like_v<
    Value, Matrix, std::index_sequence<Indexes...>>{(
    std::is_convertible_v<decltype(get<Indexes>(std::declval<const Value &>())),
                          element<Matrix, Indexes>> and
    ...)};

template <typename Value, typename Matrix, typename Indexes>
inline constexpr bool is_constructible_tuple_like_v{false};

template <typename Value, typename Matrix, std::size_t... Indexes>
inline constexpr bool is_constructible_tuple_like_v<
    Value, Matrix, std::index_sequence<Indexes...>>{
    (std::is_constructible_v<element<Matrix, Indexes>,
                             decltype(get<Indexes>(
                                 std::declval<const Value &>()))> and
     ...)};

//! @brief Whether each element of a tuple-like value implicitly converts to
//! the corresponding element type of a one-dimension typed matrix.
//!
//! @tparam Value The tuple-like type, of the typed matrix's size.
//! @tparam TypedMatrix The destination typed matrix type.
template <typename Value, typename TypedMatrix>
constexpr auto is_convertible_tuple_like() -> bool {
  using matrix = std::remove_cvref_t<TypedMatrix>;

  return is_convertible_tuple_like_v<
      Value, matrix, std::make_index_sequence<matrix::rows * matrix::columns>>;
}

//! @brief Whether each element of a tuple-like value explicitly converts to
//! the corresponding element type of a one-dimension typed matrix.
//!
//! @tparam Value The tuple-like type, of the typed matrix's size.
//! @tparam TypedMatrix The destination typed matrix type.
template <typename Value, typename TypedMatrix>
constexpr auto is_constructible_tuple_like() -> bool {
  using matrix = std::remove_cvref_t<TypedMatrix>;

  return is_constructible_tuple_like_v<
      Value, matrix, std::make_index_sequence<matrix::rows * matrix::columns>>;
}

//! @brief A tuple-like value convertible to the given one-dimension typed
//! matrix, but neither that typed matrix nor already convertible to its
//! underlying matrix.
//!
//! @details Practical to disambiguate the typed vector's tuple-like
//! convert-constructor from the copy/move and raw-matrix constructors: both
//! `Value` being another typed matrix and `Value` being convertible to
//! `TypedMatrix`'s underlying matrix are excluded, else those constructors
//! would compete with this one. Each element of the value must at least
//! explicitly convert to the corresponding element type, e.g. a quantity of
//! the same kind in any unit, otherwise the value is not convertible. See
//! `tuple_like`.
template <typename Value, typename TypedMatrix>
concept other_tuple_like_vector =
    rank_typed_matrix<TypedMatrix, 1> and (not same_as_typed_matrix<Value>) and
    (not std::convertible_to<
        Value, typename std::remove_cvref_t<TypedMatrix>::matrix>) and
    tuple_like<Value, std::remove_cvref_t<TypedMatrix>::rows *
                          std::remove_cvref_t<TypedMatrix>::columns> and
    is_constructible_tuple_like<Value, TypedMatrix>();

template <char... Digits> constexpr auto parse_digits() -> std::size_t {
  static_assert((('0' <= Digits && Digits <= '9') && ...),
                "Characters must only be digits.");

  std::size_t number{0};
  ((number = (number * 10) + (Digits - '0')), ...);

  return number;
}
} // namespace fcarouge::typed_linear_algebra::internal

#endif // FCAROUGE_TYPED_LINEAR_ALGEBRA_INTERNAL_UTILITY_HPP
