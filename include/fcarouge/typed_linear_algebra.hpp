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

#ifndef FCAROUGE_TYPED_LINEAR_ALGEBRA_HPP
#define FCAROUGE_TYPED_LINEAR_ALGEBRA_HPP

//! @file
//!
//! @brief Typed linear algebra implementation.
//!
//! @details Typed matrix, vectors, and operations.
//!
//! @note Freestanding compatible. The formatting and `std::chrono` support
//! require a hosted implementation.

#include "typed_linear_algebra/internal/chrono.hpp"
#include "typed_linear_algebra/internal/utility.hpp"
#include "typed_linear_algebra_forward.hpp"

#include <concepts>
#include <cstddef>
#include <functional>
#include <initializer_list>
#include <tuple>
#include <type_traits>
#include <utility>

#if __STDC_HOSTED__
#include <format>
#endif

namespace fcarouge {
namespace tla = typed_linear_algebra::internal;

//! @name Concepts
//! @{

//! @brief Concept of a typed matrix type.
template <typename Type>
concept same_as_typed_matrix = tla::same_as_typed_matrix<Type>;

//! @brief Concept of a typed matrix in which all element types are the same.
//!
//! @details Matrices with uniform types are type safe even with the traditional
//! access operators.
//!
//! @note A matrix may be uniform with different row and column indexes.
//!
//! @todo Identical types may be too conservative. Convertible may be
//! intended.
template <typename Type>
concept uniform_typed_matrix = tla::uniform_typed_matrix<Type>;

//! @brief Concept of a row, one-dimension typed matrix, vector.
template <typename Type>
concept row_typed_matrix = tla::row_typed_matrix<Type>;

//! @brief Concept of a column, one-dimension typed matrix, vector.
template <typename Type>
concept column_typed_matrix = tla::column_typed_matrix<Type>;

//! @brief Concept of a typed matrix of a given rank.
template <typename Type, auto Rank>
concept rank_typed_matrix = tla::rank_typed_matrix<Type, Rank>;

//! @brief Concept of matrices of the same shape.
//!
//! @details The same shape of the matrices, that is they have the same number
//! of rows and columns.
template <typename Lhs, typename Rhs>
concept same_shape = tla::same_shape<Lhs, Rhs>;

//! @brief Concept of a typed matrix implicitly convertible to another typed
//! matrix, element by element.
//!
//! @details The matrices are of the same shape, and each element type of the
//! source matrix implicitly converts to the corresponding element type of the
//! destination matrix, whatever their row and column indexes. A conversion
//! keeps the value of each element, as converting the element itself does. A
//! non-owning view cannot hold converted values, so it only converts from
//! elements of the same scale. An element the storage cannot write, as a
//! structural zero, only converts when its conversion keeps its value, as one
//! without an offset keeps a zero.
//!
//! @tparam From The source typed matrix type.
//! @tparam To The destination typed matrix type.
template <typename From, typename To>
concept convertible_typed_matrix = tla::convertible_typed_matrix<From, To>;

//! @brief Concept of any type other than the typed matrix type.
//!
//! @details Practical for disambiguation.
template <typename Type>
concept other = not tla::same_as_typed_matrix<Type>;

//! @brief Concept of a tuple-like vector convertible to a one-dimension matrix.
//!
//! @details Practical for disambiguation of the typed vector's tuple-like
//! convert-constructor from the copy/move and raw-matrix constructors. See
//! `tuple_like`.
template <typename Value, typename TypedMatrix>
concept other_tuple_like_vector =
    tla::other_tuple_like_vector<Value, TypedMatrix>;

//! @brief Concept of compile-time index.
template <typename Type>
concept index = tla::index<Type>;

//! @}

//! @name Types
//! @{

//! @brief Strongly typed matrix.
//!
//! @details Compose a linear algebra backend matrix into a typed matrix. Row
//! and column indexes provide each element's index type.
//!
//! @tparam Matrix The underlying linear algebra matrix.
//! @tparam RowIndexes The tuple type of the row indexes.
//! @tparam ColumnIndexes The tuple type of the column indexes.
//!
//! @note Type safety cannot be guaranteed at compilation time without index
//! safety. The indexes can either be non-type template parameters or strong
//! types overloadings. Converting a runtime index to a dependent template type
//! is not possible in C++. A proxy reference could be used to allow traditional
//! assignment syntax but the runtime check and extra indirection are not
//! interesting tradeoffs. A template call operator can be used for getting a
//! type safe value but impractical syntax for setting. Without index safety,
//! the accepted tradeoff is a templated index `at<i, j>()` method.
//!
//! @note Deduction guides are tricky because a given element type comes from
//! a row and column index to be deduced.
//!
//! @note Constructors, operators, and algorithms forward to the composed
//! `Matrix` where possible. The value semantics and memory guarantees are those
//! of the backend's.
//!
//! @note The complexity of a member or an operation is that of the backend's on
//! its storage: the typed layer adds no run-time cost, its type verifications
//! all run at compile time. Each `@complexity` states the time, then the space
//! beyond the operands and the result, for a backend storing every element and
//! evaluating eagerly. A backend of expression templates defers the cost of an
//! operation to the evaluation of its expression, and a sparse backend's cost
//! is in its stored elements instead. The Big-O notations are of a matrix of
//! `r` rows and `c` columns, and of a product of a `lhs` of `r` rows and `k`
//! columns by a `rhs` of `k` rows and `c` columns. A last sentence states the
//! cost at compile time when it grows with the sizes, as measured on Clang in
//! template instantiations, over a backend whose own instantiations do not grow
//! with them, such as Eigen's fixed-size matrices: `d` counts the distinct
//! element types of a matrix, at most `rc`.
//!
//! @todo Don't limit the dimension to two? Use parameter pack of index tuples
//! for tensor types.
//! @todo Document the lack of bound checking on the classical API or remove
//! altogether?
template <typename Matrix, typename RowIndexes, typename ColumnIndexes>
class typed_matrix {
public:
  //! @name Public Member Types
  //! @{

  //! @brief The type of the composed matrix.
  using matrix = Matrix;

  //! @brief The tuple with the row components of the indexes.
  using row_indexes = RowIndexes;

  //! @brief The tuple with the column components of the indexes.
  using column_indexes = ColumnIndexes;

  //! @brief The type of the element's underlying storage.
  using underlying = tla::underlying<Matrix>;

  //! @brief The type of the element at the given matrix indexes position.
  //!
  //! @details The count of indexes must match the rank of the matrix: no
  //! index for a singleton matrix, one index for a row or column vector, two
  //! indexes for any other matrix.
  template <auto... Indexes>
  using element = tla::element<typed_matrix, Indexes...>;

  //! @}

  //! @name Public Member Variables
  //! @{

  //! @brief The count of rows.
  static constexpr auto rows{std::tuple_size_v<row_indexes>};

  //! @brief The count of rows.
  static constexpr auto columns{std::tuple_size_v<column_indexes>};

  //! @brief The number of dimensions in the matrix.
  static constexpr auto rank{tla::rank<rows, columns>};

  //! @}

  //! @name Public Member Functions
  //! @{

  //! @brief Construct a zero-initialized typed matrix.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`. Constant space,
  //! `O(1)`.
  constexpr typed_matrix()
    requires std::default_initializable<Matrix>;

  //! @brief Copy construct a typed matrix.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`. Constant space,
  //! `O(1)`.
  constexpr typed_matrix(const typed_matrix &other) = default;

  //! @brief Copy assign a typed matrix.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`. Constant space,
  //! `O(1)`.
  constexpr auto operator=(const typed_matrix &other)
      -> typed_matrix & = default;

  //! @brief Move construct a typed matrix.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`, constant for a
  //! backend moving its storage by pointer, `O(1)`. Constant space, `O(1)`.
  constexpr typed_matrix(typed_matrix &&other) = default;

  //! @brief Move construct a typed matrix.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`, constant for a
  //! backend moving its storage by pointer, `O(1)`. Constant space, `O(1)`.
  constexpr auto operator=(typed_matrix &&other) -> typed_matrix & = default;

  //! @brief Copy construct generalization of a compatible typed matrix.
  //!
  //! @details Implicit conversions expected per default equivalency. The
  //! matrices must be of the same shape, and each element type of the other
  //! matrix must implicitly convert to the corresponding element type of this
  //! matrix, whatever their row and column indexes. Otherwise, the constructor
  //! does not participate in overload resolution, so that the typed matrix is
  //! not reported convertible from a matrix it cannot be constructed from. Each
  //! element keeps its value, as converting the element itself does. Between
  //! elements of different scales, each element converts in turn, so a
  //! non-owning view, which cannot hold the converted values, does not
  //! participate, nor does a storage element it cannot write whose conversion
  //! would change its value.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`, each converted.
  //! Constant space, `O(1)`. At compile time, the conversion of every element
  //! is checked, `O(rc)` template instantiations.
  constexpr explicit(false)
      typed_matrix(const convertible_typed_matrix<typed_matrix> auto &other);

  //! @brief Copy assign generalization of a compatible typed matrix.
  //!
  //! @details Same element type requirements as the converting constructor.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`, each converted.
  //! Space linear in the count of elements, `O(rc)`, of the converted storage.
  //! At compile time, the conversion of every element is checked, `O(rc)`
  //! template instantiations.
  constexpr auto
  operator=(const convertible_typed_matrix<typed_matrix> auto &other)
      -> typed_matrix &;

  //! @brief Move construct generalization of a compatible typed matrix.
  //!
  //! @details Same element type requirements as the converting constructor. A
  //! typed matrix of the same type, a non-const lvalue included, is taken by
  //! the copy or move constructor instead.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`, each converted.
  //! Constant space, `O(1)`. At compile time, the conversion of every element
  //! is checked, `O(rc)` template instantiations.
  constexpr explicit(false) typed_matrix(
      tla::other_convertible_typed_matrix<typed_matrix> auto &&other);

  //! @brief Move assign generalization of a compatible typed matrix.
  //!
  //! @details Same element type requirements as the converting constructor. A
  //! typed matrix of the same type, a non-const lvalue included, is taken by
  //! the copy or move assignment operator instead.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`, each converted.
  //! Space linear in the count of elements, `O(rc)`, of the converted storage.
  //! At compile time, the conversion of every element is checked, `O(rc)`
  //! template instantiations.
  constexpr auto
  operator=(tla::other_convertible_typed_matrix<typed_matrix> auto &&other)
      -> typed_matrix &;

  //! @brief Convert construct a singleton typed matrix from a single value.
  //!
  //! @details Applicable to singleton matrix: one element.
  //!
  //! @param value Element of compatible type.
  //!
  //! @complexity Constant time and space, `O(1)`.
  constexpr explicit typed_matrix(const element<> &value)
    requires rank_typed_matrix<typed_matrix, 0>;

  //! @brief A singleton typed matrix does not construct from a value its
  //! element does not hold exactly.
  //!
  //! @details Deleted, rather than left to the implicit conversion of the
  //! value to the element, which would store `0.5` as `0` in an `int` element.
  //! Convert the value explicitly first.
  template <typename Value>
    requires rank_typed_matrix<typed_matrix, 0> and
                 (not tla::keeps_value<Value, element<>>)
  constexpr explicit typed_matrix(const Value &value) = delete;

  //! @brief Convert copy assign a singleton typed matrix from a single value.
  //!
  //! @details Applicable to singleton matrix: one element.
  //!
  //! @param value Element of compatible type.
  //!
  //! @complexity Constant time and space, `O(1)`.
  constexpr auto operator=(const element<> &value) -> typed_matrix &
    requires rank_typed_matrix<typed_matrix, 0>;

  //! @brief A singleton typed matrix is not assigned a value its element does
  //! not hold exactly.
  //!
  //! @details Deleted, for the reason of the deleted constructor.
  template <typename Value>
    requires rank_typed_matrix<typed_matrix, 0> and
                 (not tla::keeps_value<Value, element<>>)
  constexpr auto operator=(const Value &value) -> typed_matrix & = delete;

  //! @brief Convert construct a singleton typed matrix from a one-element
  //! array.
  //!
  //! @details Applicable to singleton matrix: one element. Single-argument
  //! constructors taking arrays of data need implicit constructors.
  //!
  //! @param elements C-style array of the single element.
  //!
  //! @complexity Constant time and space, `O(1)`.
  constexpr explicit(false)
      typed_matrix(const element<> (&elements)[rows * columns])
    requires rank_typed_matrix<typed_matrix, 0>;

  //! @brief Copy assign a singleton typed matrix from a one-element array.
  //!
  //! @details Applicable to singleton matrix: one element. Single-argument
  //! constructors taking arrays of data need implicit constructors.
  //!
  //! @param elements C-style array of the single element.
  //!
  //! @complexity Constant time and space, `O(1)`.
  constexpr auto operator=(const element<> (&elements)[rows * columns])
      -> typed_matrix &
    requires rank_typed_matrix<typed_matrix, 0>;

  //! @brief Convert construct one-dimension uniformly typed matrix from array.
  //!
  //! @details Applicable to one-dimension, uniformly typed matrix: column- or
  //! row-vector with identical element types. Single-argument constructors
  //! taking arrays of data need implicit constructors.
  //!
  //! @param elements C-style array of elements of identical types.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`. Constant space,
  //! `O(1)`.
  constexpr explicit(false)
      typed_matrix(const element<0> (&elements)[rows * columns])
    requires rank_typed_matrix<typed_matrix, 1> and
             uniform_typed_matrix<typed_matrix>;

  //! @brief Copy assign one-dimension uniformly typed matrix from array.
  //!
  //! @details Applicable to one-dimension, uniformly typed matrix: column- or
  //! row-vector with identical element types. Single-argument constructors
  //! taking arrays of data need implicit constructors.
  //!
  //! @param elements C-style array of elements of identical types.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`. Constant space,
  //! `O(1)`.
  constexpr auto operator=(const element<0> (&elements)[rows * columns])
      -> typed_matrix &
    requires rank_typed_matrix<typed_matrix, 1> and
             uniform_typed_matrix<typed_matrix>;

  //! @brief Convert construct a uniformly typed matrix from list-initializers.
  //!
  //! @details Applicable to matrix of uniform elements type. Single-argument
  //! constructors taking arrays of data should get implicit constructors.
  //!
  //! @param row_list List-initializers of list-initializer of elements.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`. Constant space,
  //! `O(1)`.
  template <typename Type>
  constexpr explicit(false)
      typed_matrix(std::initializer_list<std::initializer_list<Type>> row_list)
    requires uniform_typed_matrix<typed_matrix>;

  //! @brief Convert construct a row or column typed vector from elements.
  //!
  //! @details Applicable to one-dimension matrix. The first and second value
  //! parameter help in determining which constructor should the compiler call.
  //! The count of values must match the size of the vector. Each value is
  //! converted to the corresponding element type, e.g. to the element's unit.
  //! The constructor is implicit when every value implicitly converts, explicit
  //! otherwise. See the tuple-like constructor.
  //!
  //! @tparam First First element type.
  //! @tparam Second Second element type.
  //! @tparam Values Other elements types.
  //!
  //! @param first_value First element.
  //! @param second_value Second element.
  //! @param values Other elements.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`, each converted.
  //! Constant space, `O(1)`.
  //
  // Defined in the class: MSVC drops the value-dependent explicit specifier
  // of a constructor template once its out-of-class definition is seen, see
  // https://developercommunity.visualstudio.com/t/856958.
  template <typename First, typename Second, typename... Values>
  constexpr explicit(
      not tla::is_convertible_tuple_like<
          std::tuple<const First &, const Second &, const Values &...>,
          typed_matrix>())
      typed_matrix(const First &first_value, const Second &second_value,
                   const Values &...values)
    requires other_tuple_like_vector<
        std::tuple<const First &, const Second &, const Values &...>,
        typed_matrix>
      : typed_matrix{std::tie(first_value, second_value, values...)} {}

  //! @brief Convert copy construct a typed matrix from an underlying matrix.
  //!
  //! @warning Useful for operations implementation where underlying data
  //! construction is needed. Not recommended for convenience construction due
  //! to absence of type validation.
  //!
  //! @note Alternative design could evaluate feasibility of private
  //! constructor, operator friendship, attorney-client, or key idioms.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`. Constant space,
  //! `O(1)`.
  constexpr explicit typed_matrix(const Matrix &other);

  //! @brief Convert move construct a typed matrix from an underlying matrix.
  //!
  //! @warning Same type validation absence as the copy overload.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`, constant for a
  //! backend moving its storage by pointer, `O(1)`. Constant space, `O(1)`.
  constexpr explicit typed_matrix(Matrix &&other);

  //! @brief Construct a typed matrix in place from the underlying matrix an
  //! invocable returns.
  //!
  //! @details The storage is initialized directly from the returned value,
  //! without copy nor move. The `std::in_place` tag selects the construction,
  //! as it does for `std::optional`, `std::variant`, or `std::expected`, whose
  //! constructors forward arguments to the contained value's constructor. The
  //! argument here is instead invoked, the only way to initialize the storage
  //! from the result of an operation without an intermediate value.
  //!
  //! @tparam Invocable Type of the invocable, without arguments, returning
  //! the underlying matrix by value.
  //!
  //! @param tag The in-place construction tag.
  //! @param invocable The invocable returning the underlying matrix.
  //!
  //! @warning Same type validation absence as the copy overload.
  //!
  //! @complexity That of the invocable. Constant space, `O(1)`.
  template <std::invocable Invocable>
    requires std::same_as<std::invoke_result_t<Invocable>, Matrix>
  constexpr explicit typed_matrix(std::in_place_t tag, Invocable &&invocable);

  //! @brief Convert construct a typed vector from a tuple-like value.
  //!
  //! @details Applicable to one-dimension matrix. Converts any value
  //! matching the vector's size and presenting the standard tuple-like
  //! protocol (`std::tuple_size` and an unqualified, argument-dependent
  //! `get<Index>`), e.g. `std::tuple`, `std::array`, or `std::pair`. See
  //! `other_tuple_like_vector`. Each element of the value is converted to the
  //! corresponding element type, e.g. to the element's unit. The constructor
  //! is implicit when every element implicitly converts, explicit otherwise.
  //!
  //! @tparam Value Tuple-like type.
  //!
  //! @param value Tuple-like value presenting a `get<Index>` API over its
  //! elements.
  //!
  //! @complexity Linear in the count of elements, `O(rc)`, each converted.
  //! Constant space, `O(1)`.
  //
  // Defined in the class: MSVC drops the value-dependent explicit specifier
  // of a constructor template once its out-of-class definition is seen, see
  // https://developercommunity.visualstudio.com/t/856958.
  template <other_tuple_like_vector<typed_matrix> Value>
  constexpr explicit(not tla::is_convertible_tuple_like<Value, typed_matrix>())
      typed_matrix(const Value &value) {
    tla::for_constexpr<rows * columns>([&](auto i) {
      // Convert to the element type first, e.g. to the element's unit, so the
      // caster only ever stores values of the element type. The caster is
      // named directly, the `cast` object is declared after the class.
      const element<i> converted{get<i>(value)};
      tla::write_element<columns>(
          storage, element_caster<underlying, element<i>>{}(converted), i);
    });
  }

  //! @brief Destruct a default typed matrix.
  //!
  //! @complexity Constant, `O(1)`, or linear in the count of elements for an
  //! element type with a destructor, `O(rc)`. Constant space, `O(1)`.
  constexpr ~typed_matrix() = default;

  //! @brief Read the singleton, one-element typed matrix element.
  //!
  //! @details Applicable to singleton matrix: one element. Returns the unique
  //! element of the typed matrix.
  //!
  //! @return The unique element of the typed matrix.
  //!
  //! @complexity Constant time and space, `O(1)`.
  [[nodiscard]] constexpr explicit operator element<>(this auto &&self)
    requires rank_typed_matrix<typed_matrix, 0>;

  //! @brief Read the specified element.
  //!
  //! @details Returns a strongly typed element at the specified location. A
  //! reference is returned for non-const calls when the storage has an
  //! addressable element, a constant value otherwise, of a constant matrix
  //! too, so that a write that would be lost does not compile. Bound
  //! checking is performed for compile-time indexes. This access operator
  //! cannot exist for heterogeneous matrices with runtime indexes.
  //!
  //! @tparam Indexes Type(s) of the indexes. Use a template pack because some
  //! compilers have internal compiler errors with a placeholder type specifier.
  //!
  //! @param self Explicit object parameter deducing this: not user specified.
  //! @param indexes Position(s) of the element to return.
  //!
  //! @return A reference to the strongly typed element at the specified
  //! location for non-const access, or a constant prvalue otherwise.
  //!
  //! @complexity Constant, `O(1)`, the backend's element access. Constant
  //! space, `O(1)`.
  template <typename... Indexes>
  [[nodiscard]] constexpr auto operator[](this auto &&self, Indexes... indexes)
      -> decltype(auto)
    requires(sizeof...(Indexes) == rank) and
            ((index<Indexes> && ...) or uniform_typed_matrix<typed_matrix>);

  //! @brief Read the specified element.
  //!
  //! @details Returns a strongly typed element at the specified location. A
  //! reference is returned for non-const calls when the storage has an
  //! addressable element, a constant value otherwise, of a constant matrix
  //! too, so that a write that would be lost does not compile. Bound
  //! checking is performed for compile-time indexes. This access operator
  //! cannot exist for heterogeneous matrices with runtime indexes.
  //!
  //! @tparam Indexes Type(s) of the indexes. Use a template pack because some
  //! compilers have internal compiler errors with a placeholder type specifier.
  //!
  //! @param self Explicit object parameter deducing this: not user specified.
  //! @param indexes Position(s) of the element to return.
  //!
  //! @return A reference to the strongly typed element at the specified
  //! location for non-const access, or a constant prvalue otherwise.
  //!
  //! @complexity Constant, `O(1)`, the backend's element access. Constant
  //! space, `O(1)`.
  template <typename... Indexes>
  [[nodiscard]] constexpr auto operator()(this auto &&self, Indexes... indexes)
      -> decltype(auto)
    requires(sizeof...(Indexes) == rank) and
            ((index<Indexes> && ...) or uniform_typed_matrix<typed_matrix>);

  //! @brief Read the specified element.
  //!
  //! @details Returns a strongly typed element at the specified compile-time
  //! bound checked location element.
  //!
  //! @tparam Indexes Position(s) of the element to return. Both row and column
  //! indexes for any matrix, one index for one-dimension matrices, no index for
  //! singleton matrices.
  //!
  //! @warning Typed elements are not guaranteed to be referenceable. The
  //! underlying storage may not be referenceable. The returned value may be a
  //! prvalue, then constant, so that a write to it, by assignment or by any
  //! modifying function, a write that would be lost, does not compile, of a
  //! constant matrix too. There is no good solutions in C++: constant values
  //! cannot be returned; temporary lifetime extension of constant reference is
  //! risky.
  //!
  //! @return The strongly typed element at the specified location.
  //!
  //! @complexity Constant time and space, `O(1)`.
  template <auto... Indexes>
  [[nodiscard]] constexpr auto at(this auto &&self) -> decltype(auto)
    requires(sizeof...(Indexes) == rank);

  //! @brief Read the element located by its type.
  //!
  //! @details Returns the strongly typed element whose own type is implicitly
  //! convertible to `Type`, resolved at compile time. The direction is
  //! element-to-request, so `Type` may name the element type exactly or any
  //! type it converts to. Only available when exactly one element type
  //! converts to `Type`: the request, not the whole matrix, must be
  //! unambiguous. A matrix with repeated element types may still be read by
  //! the type of an element that occurs once, while a request that no element
  //! type, or more than one, converts to does not satisfy the constraint.
  //!
  //! @tparam Type The requested type the element is looked up by.
  //!
  //! @warning Typed elements are not guaranteed to be referenceable. The
  //! underlying storage may not be referenceable. The returned value may be a
  //! prvalue, then constant, so that a write to it, by assignment or by any
  //! modifying function, a write that would be lost, does not compile, of a
  //! constant matrix too. There is no good solutions in C++: constant values
  //! cannot be returned; temporary lifetime extension of constant reference is
  //! risky.
  //!
  //! @return The strongly typed element the request resolves to, in its own
  //! element type rather than necessarily `Type`.
  //!
  //! @complexity Constant time and space, `O(1)`. The lookup of the element is
  //! linear in the count of elements, `O(rc)`, at compile time.
  template <typename Type>
  [[nodiscard]] constexpr auto at(this auto &&self) -> decltype(auto)
    requires tla::locatable_by<typed_matrix, Type>;

  //! @brief Write the specified element.
  //!
  //! @details Sets the strongly typed element at the specified compile-time
  //! bound checked location element.
  //!
  //! @tparam Indexes Position(s) of the element to write. Both row and column
  //! indexes for any matrix, one index for one-dimension matrices, no index for
  //! singleton matrices.
  //!
  //! @complexity Constant time and space, `O(1)`.
  template <auto... Indexes>
  constexpr void at(this auto &&self, const element<Indexes...> &value)
    requires(sizeof...(Indexes) == rank);

  //! @brief An element is not written a value it does not hold exactly.
  //!
  //! @details Deleted, rather than left to the implicit conversion of the
  //! value to the element, which would write `0.5` as `0` in an `int` element.
  //! Convert the value explicitly first.
  template <auto... Indexes, typename Value>
    requires(sizeof...(Indexes) == rank) and
                (not tla::keeps_value<Value, element<Indexes...>>)
  constexpr void at(this auto &&self, const Value &value) = delete;

  //! @brief Direct access to the underlying storage.
  //!
  //! @details Reference to the underlying element storage.
  //!
  //! @warning Useful for operations implementation where underlying data
  //! access is needed. Not recommended for convenience access due to
  //! absence of type validation.
  //!
  //! @return A reference to the underlying element storage.
  //!
  //! @complexity Constant time and space, `O(1)`.
  [[nodiscard]] constexpr auto data(this auto &&self) -> decltype(auto);

  //! @}

private:
  //! @name Private Member Variables
  //! @{

  //! @brief Underlying algebraic backend data storage.
  Matrix storage;

  //! @}
};

//! @brief Strongly typed row vector.
template <typename Matrix, typename... ColumnIndexes>
using typed_row_vector =
    typed_matrix<Matrix, tla::identity_index, std::tuple<ColumnIndexes...>>;

//! @brief Strongly typed column vector.
template <typename Matrix, typename... RowIndexes>
using typed_column_vector =
    typed_matrix<Matrix, std::tuple<RowIndexes...>, tla::identity_index>;

//! @brief Typed matrix element conversions customization point.
//!
//! @details Specialize this template to allow conversion of element's type and
//! underlying type.
template <typename To, typename From> struct element_caster {
  [[nodiscard]] static constexpr auto operator()(From value) -> To;
};

//! @brief Element type computation CPO.
//!
//! @details Customization point object (CPO) for computing the element type of
//! a matrix. The element type is computed from the row and column indexes of
//! the matrix. The end-user can specialize this CPO to provide their own
//! element type computation. This is a multiplication function object. Unlike
//! `std::multiplies` the two operands and resulting types can be different: `W
//! multiplies::operator(const U& lhs, const V& rhs)`.
using tla::multiplies;

//! @}

//! @name Adapters
//! @{

//! @brief Matrix element and storage conversion CPO.
//!
//! @details Customization point object (CPO) for the element caster function
//! objects which allows the end-user to specialize conversion of their element
//! types to/from the storage underlying types.
template <typename To, typename From>
static inline constexpr element_caster<To, From> cast{};

#if __STDC_HOSTED__
template <typename To, tla::chrono_duration From>
struct element_caster<To, From>;

template <tla::chrono_duration To, typename From>
struct element_caster<To, From>;

template <tla::chrono_duration To, typename From>
struct element_caster<To &, From &>;

template <typename To, tla::chrono_time_point From>
struct element_caster<To, From>;

template <tla::chrono_time_point To, typename From>
struct element_caster<To, From>;

template <tla::chrono_time_point To, typename From>
struct element_caster<To &, From &>;
#endif // __STDC_HOSTED__

//! @brief Get function argument-dependent lookup overload.
//!
//! @details Also provides support for structured bindings.
//!
//! @complexity Constant time and space, `O(1)`.
template <std::size_t Index>
auto get(rank_typed_matrix<1> auto &&value) -> decltype(auto);

//! @brief Get function argument-dependent lookup overload.
//!
//! @details Also provides support for structured bindings.
//!
//! @complexity Constant time and space, `O(1)`.
template <std::size_t Index>
auto get(rank_typed_matrix<0> auto &&value) -> decltype(auto);

} // namespace fcarouge

//! @brief Common type specialization of two typed matrices of the same indexes.
//!
//! @details The typed matrix of the standard common type of the underlying
//! matrices, with the same row and column indexes. None if the underlying
//! matrices have no common type.
//!
//! @complexity That of the common type of the underlying matrices, at compile
//! time.
template <typename Lhs, typename Rhs, typename RowIndexes,
          typename ColumnIndexes>
  requires std::common_with<Lhs, Rhs>
struct std::common_type<fcarouge::typed_matrix<Lhs, RowIndexes, ColumnIndexes>,
                        fcarouge::typed_matrix<Rhs, RowIndexes, ColumnIndexes>>;

#if __STDC_HOSTED__
//! @brief Specialization of the standard formatter for the typed matrix.
//!
//! @details Formats every element with the formatter of its own type: a
//! singleton as its element, a row vector as a list of elements, a column
//! vector or a matrix as a list of rows. No format specification is supported.
//! Hosted implementation only.
//!
//! @complexity Linear in the count of elements, `O(rc)`. Constant space,
//! `O(1)`.
template <typename Matrix, typename RowIndexes, typename ColumnIndexes,
          typename Char>
struct std::formatter<fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>,
                      Char>;
#endif // __STDC_HOSTED__

namespace fcarouge {

//! @}

//! @name Literals
//! @{

namespace literals {
//! @brief Integer literal operator to compile-time index.
//!
//! @details Converts an integer to an integral constant typed index which
//! permits compile-time indexing for the access operators.
//!
//! @complexity Linear in the count `d` of digits, `O(d)`, at compile time.
//! Constant time and space at run time, `O(1)`.
template <char... Digits> constexpr auto operator""_i() noexcept {
  return std::integral_constant<size_t, tla::parse_digits<Digits...>()>{};
}
} // namespace literals

//! @}

} // namespace fcarouge

//! @name Adapters
//! @{

template <typename Matrix, typename RowIndexes, typename ColumnIndexes>
  requires fcarouge::rank_typed_matrix<
      fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>, 1>
struct std::tuple_size<
    fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>>;

template <std::size_t Index, typename Matrix, typename RowIndexes,
          typename ColumnIndexes>
  requires fcarouge::rank_typed_matrix<
               fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>, 1> and
           (Index <
            std::tuple_size_v<RowIndexes> * std::tuple_size_v<ColumnIndexes>)
struct std::tuple_element<
    Index, fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>>;

template <typename Matrix, typename RowIndexes, typename ColumnIndexes>
  requires fcarouge::rank_typed_matrix<
      fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>, 0>
struct std::tuple_size<
    fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>>;

template <std::size_t Index, typename Matrix, typename RowIndexes,
          typename ColumnIndexes>
  requires fcarouge::rank_typed_matrix<
               fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>, 0> and
           (Index == 0)
struct std::tuple_element<
    Index, fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>>;

template <typename Lhs, typename Rhs, typename RowIndexes,
          typename ColumnIndexes>
  requires std::common_with<Lhs, Rhs>
struct std::common_type<fcarouge::typed_matrix<Lhs, RowIndexes, ColumnIndexes>,
                        fcarouge::typed_matrix<Rhs, RowIndexes, ColumnIndexes>>;

//! @}

#include "typed_linear_algebra/algorithm/add.tpp"
#include "typed_linear_algebra/algorithm/divide.tpp"
#include "typed_linear_algebra/algorithm/dot.tpp"
#include "typed_linear_algebra/algorithm/equal_to.tpp"
#include "typed_linear_algebra/algorithm/magnitude.tpp"
#include "typed_linear_algebra/algorithm/matrix_frob_norm.tpp"
#include "typed_linear_algebra/algorithm/matrix_inf_norm.tpp"
#include "typed_linear_algebra/algorithm/matrix_one_norm.tpp"
#include "typed_linear_algebra/algorithm/matrix_product.tpp"
#include "typed_linear_algebra/algorithm/matrix_rank_1_update.tpp"
#include "typed_linear_algebra/algorithm/matrix_vector_product.tpp"
#include "typed_linear_algebra/algorithm/minus.tpp"
#include "typed_linear_algebra/algorithm/product.tpp"
#include "typed_linear_algebra/algorithm/scale.tpp"
#include "typed_linear_algebra/algorithm/subtract.tpp"
#include "typed_linear_algebra/algorithm/transposed.tpp"
#include "typed_linear_algebra/cast.tpp"
#include "typed_linear_algebra/chrono.tpp"
#include "typed_linear_algebra/common_type.tpp"
#include "typed_linear_algebra/format.tpp"
#include "typed_linear_algebra/tuple.tpp"
#include "typed_linear_algebra/typed_linear_algebra.tpp"

namespace fcarouge {

//! @name Algorithms
//! @{

[[nodiscard]] constexpr auto dot(const rank_typed_matrix<1> auto &lhs,
                                 const rank_typed_matrix<1> auto &rhs);

[[nodiscard]] constexpr auto magnitude(const uniform_typed_matrix auto &value);

[[nodiscard]] constexpr auto
matrix_frob_norm(const uniform_typed_matrix auto &value);

[[nodiscard]] constexpr auto
matrix_inf_norm(const uniform_typed_matrix auto &value);

[[nodiscard]] constexpr auto
matrix_one_norm(const uniform_typed_matrix auto &value);

[[nodiscard]] constexpr auto operator==(const rank_typed_matrix<2> auto &lhs,
                                        const rank_typed_matrix<2> auto &rhs)
    -> bool;
[[nodiscard]] constexpr auto operator==(const rank_typed_matrix<1> auto &lhs,
                                        const rank_typed_matrix<1> auto &rhs)
    -> bool;
[[nodiscard]] constexpr auto operator==(const rank_typed_matrix<0> auto &lhs,
                                        const rank_typed_matrix<0> auto &rhs)
    -> bool;
[[nodiscard]] constexpr auto operator==(const rank_typed_matrix<0> auto &lhs,
                                        const auto &rhs) -> bool;

[[nodiscard]] constexpr auto operator+(const rank_typed_matrix<2> auto &lhs,
                                       const rank_typed_matrix<2> auto &rhs);
[[nodiscard]] constexpr auto operator+(const rank_typed_matrix<1> auto &lhs,
                                       const rank_typed_matrix<1> auto &rhs);
[[nodiscard]] constexpr auto operator+(const rank_typed_matrix<0> auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs);
[[nodiscard]] constexpr auto operator+(const rank_typed_matrix<0> auto &lhs,
                                       const other auto &rhs);
[[nodiscard]] constexpr auto operator+(const other auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs);

[[nodiscard]] constexpr auto operator-(const rank_typed_matrix<2> auto &lhs,
                                       const rank_typed_matrix<2> auto &rhs);
[[nodiscard]] constexpr auto operator-(const rank_typed_matrix<1> auto &lhs,
                                       const rank_typed_matrix<1> auto &rhs);
[[nodiscard]] constexpr auto operator-(const rank_typed_matrix<0> auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs);
[[nodiscard]] constexpr auto operator-(const rank_typed_matrix<0> auto &lhs,
                                       const other auto &rhs);
[[nodiscard]] constexpr auto operator-(const other auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs);

[[nodiscard]] constexpr auto operator-(const rank_typed_matrix<2> auto &value);
[[nodiscard]] constexpr auto operator-(const rank_typed_matrix<1> auto &value);
[[nodiscard]] constexpr auto operator-(const rank_typed_matrix<0> auto &value);

[[nodiscard]] constexpr auto operator*(const same_as_typed_matrix auto &lhs,
                                       const same_as_typed_matrix auto &rhs)
  requires tla::multipliable<decltype(lhs), decltype(rhs)>;
[[nodiscard]] constexpr auto operator*(const same_as_typed_matrix auto &lhs,
                                       const other auto &rhs)
  requires(not rank_typed_matrix<decltype(lhs), 0>) and
          tla::matrix_scalable_by<decltype(lhs), decltype(rhs)> and
          tla::keeps_value<
              std::remove_cvref_t<decltype(rhs)>,
              typename std::remove_cvref_t<decltype(lhs)>::underlying>;
[[nodiscard]] constexpr auto operator*(const other auto &lhs,
                                       const same_as_typed_matrix auto &rhs)
  requires(not rank_typed_matrix<decltype(rhs), 0>) and
          tla::matrix_scalable_by<decltype(rhs), decltype(lhs)> and
          tla::keeps_value<
              std::remove_cvref_t<decltype(lhs)>,
              typename std::remove_cvref_t<decltype(rhs)>::underlying>;
[[nodiscard]] constexpr auto operator*(const rank_typed_matrix<0> auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs);
[[nodiscard]] constexpr auto operator*(const rank_typed_matrix<0> auto &lhs,
                                       const other auto &rhs)
  requires tla::scalable_by<
      typename std::remove_cvref_t<decltype(lhs)>::template element<>,
      decltype(rhs)>;
[[nodiscard]] constexpr auto operator*(const other auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs)
  requires tla::scalable_by<
      decltype(lhs),
      typename std::remove_cvref_t<decltype(rhs)>::template element<>>;

constexpr auto operator+=(same_as_typed_matrix auto &lhs,
                          const same_as_typed_matrix auto &rhs) -> auto &
  requires tla::addition_assignable<decltype(lhs), decltype(rhs)>;
constexpr auto operator+=(rank_typed_matrix<0> auto &lhs,
                          const rank_typed_matrix<0> auto &rhs) -> auto &
  requires tla::singleton_assignable<std::plus<>, decltype(lhs),
                                     tla::element_at<decltype(rhs), 0, 0>>;
constexpr auto operator+=(rank_typed_matrix<0> auto &lhs, const other auto &rhs)
    -> auto &
  requires tla::singleton_assignable<std::plus<>, decltype(lhs), decltype(rhs)>;

constexpr auto operator-=(same_as_typed_matrix auto &lhs,
                          const same_as_typed_matrix auto &rhs) -> auto &
  requires tla::subtraction_assignable<decltype(lhs), decltype(rhs)>;
constexpr auto operator-=(rank_typed_matrix<0> auto &lhs,
                          const rank_typed_matrix<0> auto &rhs) -> auto &
  requires tla::singleton_assignable<std::minus<>, decltype(lhs),
                                     tla::element_at<decltype(rhs), 0, 0>>;
constexpr auto operator-=(rank_typed_matrix<0> auto &lhs, const other auto &rhs)
    -> auto &
  requires tla::singleton_assignable<std::minus<>, decltype(lhs), decltype(rhs)>
;

constexpr auto operator*=(same_as_typed_matrix auto &lhs,
                          const same_as_typed_matrix auto &rhs) -> auto &
  requires tla::multiplication_assignable<decltype(lhs), decltype(rhs)>;
constexpr auto operator*=(same_as_typed_matrix auto &lhs, const other auto &rhs)
    -> auto &
  requires tla::scale_assignable<decltype(lhs), decltype(rhs)>;
constexpr auto operator*=(rank_typed_matrix<0> auto &lhs,
                          const rank_typed_matrix<0> auto &rhs) -> auto &
  requires tla::singleton_assignable<std::multiplies<>, decltype(lhs),
                                     tla::element_at<decltype(rhs), 0, 0>>;
constexpr auto operator*=(rank_typed_matrix<0> auto &lhs, const other auto &rhs)
    -> auto &
  requires tla::singleton_assignable<std::multiplies<>, decltype(lhs),
                                     decltype(rhs)>;

[[nodiscard]] constexpr auto operator/(const same_as_typed_matrix auto &lhs,
                                       const same_as_typed_matrix auto &rhs);
[[nodiscard]] constexpr auto operator/(const same_as_typed_matrix auto &lhs,
                                       const other auto &rhs)
  requires(not rank_typed_matrix<decltype(lhs), 0>) and
          tla::keeps_value<
              std::remove_cvref_t<decltype(rhs)>,
              typename std::remove_cvref_t<decltype(lhs)>::underlying>;
[[nodiscard]] constexpr auto operator/(const rank_typed_matrix<0> auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs);
[[nodiscard]] constexpr auto operator/(const other auto &lhs,
                                       const rank_typed_matrix<0> auto &rhs);
[[nodiscard]] constexpr auto operator/(const other auto &lhs,
                                       const rank_typed_matrix<1> auto &rhs)
  requires tla::keeps_value<
      std::remove_cvref_t<decltype(lhs)>,
      typename std::remove_cvref_t<decltype(rhs)>::underlying>;

[[nodiscard]] constexpr auto transposed(const same_as_typed_matrix auto &value);

#ifdef __cpp_lib_linalg

constexpr void add(const rank_typed_matrix<2> auto &lhs,
                   const rank_typed_matrix<2> auto &rhs,
                   same_as_typed_matrix auto &result);
constexpr void add(const rank_typed_matrix<1> auto &lhs,
                   const rank_typed_matrix<1> auto &rhs,
                   same_as_typed_matrix auto &result);
constexpr void add(const rank_typed_matrix<0> auto &lhs,
                   const rank_typed_matrix<0> auto &rhs,
                   same_as_typed_matrix auto &result);

constexpr void matrix_product(const same_as_typed_matrix auto &lhs,
                              const same_as_typed_matrix auto &rhs,
                              same_as_typed_matrix auto &result);

constexpr void matrix_rank_1_update(const rank_typed_matrix<1> auto &lhs,
                                    const rank_typed_matrix<1> auto &rhs,
                                    rank_typed_matrix<2> auto &result);
constexpr void matrix_rank_1_update(const rank_typed_matrix<1> auto &lhs,
                                    const rank_typed_matrix<1> auto &rhs,
                                    const rank_typed_matrix<2> auto &addend,
                                    rank_typed_matrix<2> auto &result);

constexpr void matrix_vector_product(const rank_typed_matrix<2> auto &lhs,
                                     const rank_typed_matrix<1> auto &rhs,
                                     rank_typed_matrix<1> auto &result);

constexpr void scale(const auto &α, same_as_typed_matrix auto &result);

#endif

//! @}

} // namespace fcarouge

#endif // FCAROUGE_TYPED_LINEAR_ALGEBRA_HPP
