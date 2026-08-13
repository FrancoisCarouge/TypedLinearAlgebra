## François Carouge / Typed Linear Algebra

Physical unit mismatches in matrix and vector computations have crashed projects and cost billions, because ordinary linear algebra treats a mismatched unit, an out-of-order axis, or a mixed-up reference frame as just another number and lets it compile, run, and fail silently. This library is a C++ strongly-typed facade to a matrix linear algebra backend [Eigen, std::linalg/mdspan, Kokkos, Armadillo, Sparse Linear Algebra] adapting strong types [Au, mp-units, nholthaus/units, std::chrono] that brings type safety to matrix operations. It turns mismatches into compile errors and preventing common errors in scientific and engineering computations.

```cpp
state x{3. * m,
        2. * m / s,
        1. * m / s2};

std::println("{}", x * transposed(x));

// [[9 m²,    6 m²/s,  3 m²/s²],
//  [6 m²/s,  4 m²/s², 2 m²/s³],
//  [3 m²/s², 2 m²/s³, 1 m²/s⁴]]
```

[![Try it live on Compiler Explorer](https://img.shields.io/badge/Try_live_on-Compiler_Explorer-black?style=for-the-badge&logo=compilerexplorer&labelColor=black&color=67C52A)](https://godbolt.org/z/cW3TGqf6r)

[![Pipeline](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/pipeline.yml/badge.svg)](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/pipeline.yml)
[![Freestanding](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/freestanding.yml/badge.svg)](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/freestanding.yml)
[![Sanitizer](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/sanitizer.yml/badge.svg)](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/sanitizer.yml)
[![Format](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/format.yml/badge.svg)](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/format.yml)
[![ClangTidy](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/clang_tidy.yml/badge.svg)](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/clang_tidy.yml)
[![CppCheck](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/cppcheck.yml/badge.svg)](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/cppcheck.yml)
[![Coverity Scan](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/coverity.yml/badge.svg)](https://scan.coverity.com/projects/francoiscarouge-typedlinearalgebra)
[![Doxygen](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/doxygen.yml/badge.svg)](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/doxygen.yml)
[![Valgrind](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/valgrind_memory.yml/badge.svg)](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/valgrind_memory.yml)
[![Public Domain](https://img.shields.io/badge/License-Public%20Domain%20%F0%9F%94%97-brightgreen)](https://raw.githubusercontent.com/francoiscarouge/TypedLinearAlgebra/master/LICENSE.txt)
[![License Scan](https://app.fossa.com/api/projects/git%2Bgithub.com%2FFrancoisCarouge%2FTypedLinearAlgebra.svg?type=shield)](https://app.fossa.com/projects/git%2Bgithub.com%2FFrancoisCarouge%2FTypedLinearAlgebra?ref=badge_shield)
[![OpenSSF Baseline](https://www.bestpractices.dev/projects/14936/baseline)](https://www.bestpractices.dev/projects/14936)
[![Deploy Unit Test Code Coverage](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/deploy_coverage.yml/badge.svg)](https://francoiscarouge.github.io/TypedLinearAlgebra/unit_test_coverage.xhtml)
[![Deploy Doxygen](https://github.com/FrancoisCarouge/TypedLinearAlgebra/actions/workflows/deploy_doxygen.yml/badge.svg)](https://francoiscarouge.github.io/TypedLinearAlgebra/index.xhtml)
[![Sponsor](https://img.shields.io/badge/Support-Sponsor%20%F0%9F%94%97-brightgreen)](http://paypal.me/francoiscarouge)
[![Discussions](https://img.shields.io/github/discussions/FrancoisCarouge/TypedLinearAlgebra)](https://github.com/FrancoisCarouge/TypedLinearAlgebra/discussions)


## Installation & Usage

See [INSTALL.md](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/INSTALL.md) for installation instructions. Only the `include/` folder is the library: `cmake --install` and the release packages deliver it, with its CMake package configuration, and nothing else. The `support/`, `sample/`, `test/`, and `benchmark/` folders are development examples and tooling, not part of the delivered library.

## Samples

| Interoperability | Sample |
| --- | --- |
| Au + Armadillo | [Usage example: `sample/au_armadillo.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/au_armadillo.cpp). |
| Au + Eigen | [Usage example: `sample/au_eigen.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/au_eigen.cpp). |
| Au + std::linalg | [Usage example: `sample/au_std.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/au_std.cpp). |
| mp-units + Armadillo | [Usage example: `sample/mp_units_armadillo.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/mp_units_armadillo.cpp). |
| mp-units + Eigen | [Usage example: `sample/mp_units_eigen.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/mp_units_eigen.cpp). |
| mp-units + Sparse | [Usage example: `sample/mp_units_sparse.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/mp_units_sparse.cpp). |
| mp-units + std::linalg | [Usage example: `sample/mp_units_std.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/mp_units_std.cpp). |
| mp-units + std::linalg + std::array | [Usage example: `sample/mp_units_std_array.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/mp_units_std_array.cpp). |
| mp-units + std::linalg + Boost.Multi | [Usage example: `sample/mp_units_std_boost_multi.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/mp_units_std_boost_multi.cpp). |
| nholthaus/units + Armadillo | [Usage example: `sample/nholthaus_armadillo.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/nholthaus_armadillo.cpp). |
| nholthaus/units + Eigen | [Usage example: `sample/nholthaus_eigen.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/nholthaus_eigen.cpp). |
| nholthaus/units + std::linalg | [Usage example: `sample/nholthaus_std.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/nholthaus_std.cpp). |
| std::chrono + Armadillo | [Usage example: `sample/chrono_armadillo.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/chrono_armadillo.cpp). |
| std::chrono + Eigen | [Usage example: `sample/chrono_eigen.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/chrono_eigen.cpp). |
| std::chrono + std::linalg | [Usage example: `sample/chrono_std.cpp`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/sample/chrono_std.cpp). |

## Reference

### Layers

![Where Typed Linear Algebra sits in the technical stack: below the application, composing a linear algebra backend and adapting strong element types.](https://francoiscarouge.github.io/TypedLinearAlgebra/typed_linear_algebra/layers.svg)

The library is the type-safety layer between the application and an established linear algebra backend.

### CMake

Link against the CMake target `fcarouge-typed-linear-algebra::tlinalg`.

### Include

Include the library header in your sources:

```cpp
#include "fcarouge/typed_linear_algebra.hpp"
```

For forward declarations only, include instead:

```cpp
#include "fcarouge/typed_linear_algebra_forward.hpp"
```

The library is header-only. Two single-header amalgamations are also published: [`typed_linear_algebra.h`](https://francoiscarouge.github.io/TypedLinearAlgebra/amalgamate/fcarouge/typed_linear_algebra.h), the library alone, and [`typed_linear_algebra_mp_units_eigen.h`](https://francoiscarouge.github.io/TypedLinearAlgebra/amalgamate/fcarouge/typed_linear_algebra_mp_units_eigen.h), the library with its mp-units and Eigen plug-in, for use with those libraries.

### Public API

![The public API of Typed Linear Algebra: the typed_matrix class template, its member types, construction, and element access, the concepts and customization points around it, its operations, aliases, literal, and adapters to the standard library, and the plug-in a user supplies.](https://francoiscarouge.github.io/TypedLinearAlgebra/typed_linear_algebra/api.svg)

Every public class, function, type, constant, and customization point of the library at a glance, detailed in the reference below.

### Namespace

The public API lives in the `fcarouge` namespace. Import it with a using-declaration or namespace alias as your project's style prefers.

### Plug-ins

Add a plug-in for each strong type and/or linear algebra backend you use. The plug-ins below are examples, not installed: write your own for your project.

| Integration | Example Plug-in |
| --- | --- |
| Armadillo | [Example plug-in: `support/armadillo`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/support). |
| Au | [Example plug-in: `support/au`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/support). |
| Built-in Types | No plug-in needed. |
| Eigen | [Example plug-in: `support/eigen`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/support). |
| Freestanding | [Example plug-in: `support/freestanding`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/support). |
| Kokkos | [Example plug-in: `support/kokkos`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/support). |
| mp-units | [Example plug-in: `support/mp_units`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/support). |
| nholthaus/units | [Example plug-in: `support/nholthaus`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/support). |
| Sparse Linear Algebra | [Example plug-in: `support/sparse`](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/support). |
| std::chrono | No plug-in needed. Hosted implementation only. |
| std::linalg | No plug-in needed. Hosted implementation only. |

### Class Typed Matrix

Strongly typed matrix. Compose a linear algebra backend matrix into a typed matrix. Row and column indexes provide each element's index type.

Also documented in the [fcarouge/typed_linear_algebra.hpp](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/include/fcarouge/typed_linear_algebra.hpp) header.

#### Declaration

```cpp
template <typename Matrix, typename RowIndexes, typename ColumnIndexes>
class typed_matrix
```

#### Template Parameters

| Template Parameter | Definition |
| --- | --- |
| `Matrix` | The underlying linear algebra matrix. |
| `RowIndexes` | The tuple type of the row indexes. |
| `ColumnIndexes` | The tuple type of the row indexes. |

#### Member Types

| Member Type | Definition |
| --- | --- |
| `matrix` | The type of the composed matrix. |
| `underlying` | The type of the element's underlying storage. |
| `row_indexes` | The tuple with the row components of the indexes. |
| `column_indexes` | The tuple with the column components of the indexes. |
| `element<i, j>` | The type of the element at the given matrix indexes position. |

#### Member Variables

| Member Variable | Definition |
| --- | --- |
| `rows` | The count of rows. |
| `columns` | The count of columns. |

#### Member Functions

| Member Function | Definition |
| --- | --- |
| `(default constructor)` | Construct a default typed matrix. |
| `(default copy constructor)` | Copy construct the typed matrix. |
| `(default copy assignment operator)` | Copy assign a typed matrix. |
| `(default move constructor)` | Move construct a typed matrix. |
| `(default move assignment operator)` | Move construct a typed matrix. |
| `(conversion copy constructor)` | Copy construct generalization of a compatible typed matrix. |
| `(conversion copy assignment operator)` | Copy assign generalization of a compatible typed matrix. |
| `(conversion move constructor)` | Move construct generalization of a compatible typed matrix. |
| `(conversion move assignment operator)` | Move assign generalization of a compatible typed matrix. |
| `(conversion copy constructor)` | Convert copy construct a typed matrix from an underlying matrix. |
| `(conversion move constructor)` | Convert move construct a typed matrix from an underlying matrix. |
| `(conversion copy constructor)` | Convert construct a one-dimension uniformly typed matrix from array. |
| `(conversion copy constructor)` | Convert construct a uniformly typed matrix from list-initializers. |
| `(conversion copy constructor)` | Convert construct a row or column typed vector from elements. |
| `(conversion copy constructor)` | Convert construct a singleton typed matrix from a single value its element holds exactly. |
| `operator[i, j]` | Read the specified element. |
| `operator(i, j)` | Read the specified element. |
| `at<i, j>()` | Read, write the specified element. A written value converts to the element without a loss: `0.5` is not written to an `int` element. |
| `at<Type>()` | Read the one element whose type is implicitly convertible to `Type`. |
| `(conversion operator)` | Access the singleton typed matrix element. |
| `(destructor)` | Destruct a default typed matrix. |

### Operations

The following useful operations are supported. This library attempts to align its nomenclature aligned with that of the primitives provided by `std::linalg`. This library attempts some compatibility with other C++ standard library primitives, ranges, and iterators.

| Operation | Definition |
| --- | --- |
| `-` | Subtraction where the terms are of identical shapes and subtractable types. Unary negation of a singleton, row, column, or regular matrix. |
| `*` | Multiplication where the factors are of multipliable shapes and multipliable types. A scalar factor converts to the stored numbers' type without a loss: `0.5` does not scale an `int` matrix, nor `2` a `float` one. |
| `/` | Solution, if there exists one, to the inverse multiplication, where the factor are of compatible shapes and types. A scalar converts to the stored numbers' type without a loss. |
| `+` | Addition where the terms are of identical shapes and addable types. |
| `+=` | Addition assignment, where the result keeps the types of the assigned matrix. |
| `-=` | Subtraction assignment, where the result keeps the types of the assigned matrix. |
| `*=` | Multiplication assignment by a matrix or a scalar, where the product keeps the shape and the types of the assigned matrix, and a scalar converts to the stored numbers' type without a loss. |
| `==` | Direct, strict equality comparison, with traditional floating-point comparison pitfalls. |
| `add` | Element-wise add two matrices. |
| `dot` | Sum of the products of the corresponding elements of two vectors. |
| `magnitude` | Euclidean L2 norm of a row or column vector. |
| `matrix_frob_norm` | Frobenius norm of a matrix: the square root of the sum of the squares of the absolute values of its elements. |
| `matrix_inf_norm` | Infinity norm of a matrix: the maximum absolute row sum. |
| `matrix_one_norm` | One norm of a matrix: the maximum absolute column sum. |
| `matrix_product` | General matrix-matrix product. |
| `matrix_rank_1_update` | Outer product `A = x yᵀ` of two vectors, or its sum `A = E + x yᵀ` with a matrix. |
| `matrix_vector_product` | Matrix-vector product. |
| `scale` | Multiply matrix elements by a scalar. |
| `transposed` | Transpose the input matrix. |

The compound assignments follow the aliasing rules of the backend: evaluate a right operand such as `transposed(a)` before `a += transposed(a)`.

### Aliases

```cpp
template <typename Matrix, typename... ColumnIndexes>
typed_row_vector;

template <typename Matrix, typename... RowIndexes>
typed_column_vector;
```

### Adapters

| Adapter | Definition |
| --- | --- |
| `std::common_type` | The typed matrix of the common type of the underlying matrices, with the same indexes. |
| `std::formatter` | See [Format](#format). |
| `std::tuple_size` | The element count of the vectors and singletons, in support of structured bindings. |
| `std::tuple_element` | The type of an element of the vectors and singletons by its index, in support of structured bindings. |
| `get` | The element of the vectors and singletons by its index, found by argument-dependent lookup, in support of structured bindings. |

### Format

A specialization of the standard formatter is provided for the typed matrix. A matrix formats every element with the formatter of its own type: a singleton as its element, a row vector as a list of elements, a column vector or a matrix as a list of rows. No format specification is supported yet. Hosted implementation only.

```cpp
std::println("{}", x); // [[3 m], [2 m/s], [1 m/s²]]
```

### Literals

A user-defined literal `_i` operator in the `fcarouge::literals` namespace that converts a decimal integer literal into a compile-time index type permitting the use of traditional accessor operator with strong types.

```cpp
using literals::operator""_i;
std::println("{}", m[1_i, 2_i]); // Same as: m.at<1, 2>()
```

### Concepts

| Concept | Definition |
| --- | --- |
| `column_typed_matrix` | Concept of a column typed matrix, vector. |
| `convertible_typed_matrix` | Concept of a typed matrix implicitly convertible to another typed matrix of the same shape, element by element, keeping each element's value. A non-owning view only converts from elements of the same scale, and an element the storage cannot write, as a sparse structural zero, only through a conversion keeping its value. |
| `index` | Concept of a compile-time index. |
| `other` | Concept of any type other than the typed matrix type. |
| `other_tuple_like_vector` | Concept of a tuple-like vector convertible to a one-dimension typed matrix. |
| `rank_typed_matrix<0>` | Concept of a singleton, one-element typed matrix type. |
| `rank_typed_matrix<1>` | Concept of a typed matrix with only one dimension, row, or column. |
| `rank_typed_matrix<2>` | Concept of a regular two-dimension typed matrix. |
| `row_typed_matrix` | Concept of a row typed matrix, vector. |
| `same_as_typed_matrix` | Concept of a typed matrix type. |
| `same_shape` | Concept of typed matrices of the same shape, that is they have the same number of rows and columns. |
| `uniform_typed_matrix` | Concept of a typed matrix in which all element types are the same. |

### Structure Element Caster

Typed matrix element conversions customization point. Specialize this template to allow conversion to and from the element's type and underlying type.

```cpp
template <typename To, typename From>
struct element_caster;
```

The library uses a static instance of `element_caster` to make a call to the function call operator allowing the instance to be called as if it were a conversion function. This idiom permits the conversion to be externally defined and found through template specialization lookup.

```cpp
// Specialize the conversion class for your types:
template <typename To, typename From>
struct element_caster<To, From> {
  [[nodiscard]] static constexpr auto operator()(From value) -> To {
    // Implement the conversion for this specialization:
    return result;
  }
};
```

A variety of conversions may be needed, notably value and reference conversions. Performance considerations may influence the value conversion implementation and whether the converted value is provided by a value parameter or by a constant reference parameter.

## More

### Use Cases

The library serves computations where a matrix or vector is not a bag of interchangeable numbers but a collection of quantities that carry meaning: a state estimate, a set of sensor readings, a set of correlated measures. Ordinary linear algebra erases that meaning at the type level, so a mismatched unit, an out-of-order axis, or a mixed-up reference frame compiles cleanly and fails silently, if at all, at runtime. By attaching an index type to each row and column, the library keeps that meaning through every operation, so dimensionally or semantically invalid computations fail to compile instead of producing a wrong number downstream.

Domains and use cases include:

- **Estimation and filtering**: state, measurement, and covariance vectors and matrices where each element is a distinct physical quantity and covariance terms compound units automatically.
- **Guidance, navigation, and control**: vehicle or robot state combining position, velocity, and orientation across multiple coordinate frames that must not be interchanged.
- **Aerospace and spacecraft systems**: interface data exchanged between subsystems where a unit or frame mismatch has historically caused mission-critical failures.
- **Robotics**: transform and kinematic chains where axes, joints, and reference frames must remain distinguishable through composition.
- **Structural and mechanical engineering**: stiffness, compliance, and gain matrices mixing forces, moments, and rates that must not be scaled or combined incorrectly.
- **Process and chemical engineering**: reaction and rate matrices where dimensional homogeneity across concentration, rate, and energy terms is a correctness requirement.
- **Quantitative finance and econometrics**: covariance and factor matrices over labeled instruments or risk factors where a misaligned row or column silently corrupts a risk figure.
- **Computer graphics and simulation**: transforms and state buffers spanning multiple spaces or units that are easy to conflate without a type-level distinction.
- **Machine learning and scientific computing**: tensors and feature matrices where axis meaning and shape compatibility are as important as the numeric values themselves.

### As seen at CppNow 2026

This library was [presented](https://schedule.cppnow.org/session/2026/typed-linear-algebra/) at CppNow 2026 as a first, free, and open-source implementation that integrates dimensional analysis in linear algebra computations through the type system while preserving the performance of established numerical backends. The talk motivated the safety proposition. And worked through the typed matrix definition and examples. We evaluated ergonomics and compatibility with std::linalg, std::mdspan, Eigen, mp-units. We noted lessons learned, tradeoffs, frictions. We looked to other additional safeties, open problems, and opportunities for better linear algebra in C++ applications. The discussions identified improvements for the library. The [slides](https://francoiscarouge.github.io/TypedLinearAlgebra/typed_linear_algebra/index.html) and the [video](https://www.youtube.com/watch?v=xZO7X8LH6Dg).

[![Typed Linear Algebra - How to Not Crash on Mars - François Carouge - C++Now 2026](https://francoiscarouge.github.io/TypedLinearAlgebra/typed_linear_algebra/youtube.png)](https://www.youtube.com/watch?v=xZO7X8LH6Dg)

### Roadmap & Vision

The library's core `typed_matrix` API, the element-casting customization point, and the backend plug-in shape are stable in practice but not yet frozen; version 1.0 will mark a settled public API and ABI-relevant surface, complete operator coverage matching `std::linalg`'s algorithm set, and every backend exercised by the same test matrix, with the longer-term ambition of tracking `std::linalg` as it grows in the standard library implementations so that dimensional and semantic type safety becomes a thin, zero-overhead layer over the standard's own primitives, rather than a competing linear algebra library, and the `std::mdspan`-based backend needs less bridging as `std::linalg` gains adoption, not more.

Toward version 1.0:

- Match `std::linalg`'s operator and algorithm coverage.
- Track `std::linalg`/`std::mdspan` maturity; shrink plug-ins.
- Broaden the test matrix: one safety guarantee, one test.
- Stabilize the public API and element-casting customization points.
- Evaluate compatibility with more strong types and backends.
- Evaluate integration with established use cases.

### Lessons Learned

Type safety cannot be guaranteed at compilation time without **index safety**. The indexes can either be non-type template parameters or strong types overloadings. Converting a runtime index to a dependent template type is not possible in C++. A proxy reference could be used to allow traditional assignment syntax but the runtime check and extra indirection are not interesting tradeoffs. A template call operator can be used for getting a type safe value but impractical syntax for setting. Without index safety, the accepted tradeoff is a templated index `at<i, j>()` method.

**Lvalue reference assignment** cannot be provided due to a contradiction. For example, in user code: `m[0_i, 0_i] = 2 * m;`. On one hand, if the storage is a tuple of strong types, then the access for linear operations suffers a performance penalty because `std::tuple` is not a contiguous array. Tuples are stored in implementation-dependent order, alignment, size, and padding. On the other hand, if the storage is a contiguous of built-in types, then materializing a lvalue reference of strong type from the built-in type is undefined behavior. Reinterpret-casting is never constexpr and undefined behavior when aliasing, punning types, even when appropriately sized and aligned memory. Fortunately, there is a conjecture that lvalue reference assignment is never useful given linear algebra works over vector and matrix entities, and not their elements. A practical set of constructors should suffice. While lvalue reference assignment could be conditionally provided given compatible storage, the end-user experience would be confusing when assignment could not be provided. Assigning an element is supported via the `at` member function. An element read by value is constant, of a constant matrix too, so that a write to it, by assignment or by any modifying function, a write that would be lost, does not compile.

**Unit scales** separate conversions from arithmetic. The storage holds bare numbers, each in its own element's unit, and the backends compute on those numbers, so a computation is only correct between elements of one scale. A conversion states its intent, so it keeps the value: a vector of seconds constructed from a vector of minutes holds sixty times the numbers, at no run-time cost when the scales already match. Arithmetic does not, so mixing scales is a compile error rather than a hidden per-element conversion that would give up delegating the numerics to the backend: `seconds_vector + minutes_vector` is rejected, `seconds_vector + seconds_vector{minutes_vector}` computes. Terms of one scale in different units still compute, for example each term of `[1/km, 1/m] * [km, m]` cancels its own unit. A non-owning view has nowhere to hold converted values, so a conversion needing them is rejected. Singletons compute on their typed elements and accept mixed scales.

**Extraneous indexes** tradeoffs convenience for safety. For example, `m[0, 0, 0, 0, ...]` to access the first row/column element of a matrix, rank 2. While the allowance was practical for generic meta-programming in early development, community feedback informed of the user defects permitted by the mis-matching number of indices, weak guarantees. For safety, the number of indexes must match the rank at compile-time.

**Strongly typed memory storage** is not a selected design due to its performance tradeoff. A `std::tuple` or other type-list storages can be used as underlying memory storage. Such storage permits strongly typed lvalue reference assignment which improves the end-user ergonomics. Unfortunately `std::tuple` does not offer the same guarantees provided by contiguous memory storage and its alignment, padding, and ordering specification. The lack of guarantees prevents the direct, efficient, optimized memory accesses, resulting in a performance penalty. Undefined behavior is avoided. No known solution.

**Interoperability and compatibility** with other libraries works well with customization point objects (CPO) and presence/absence of overloads and specializations. The argument-dependent lookup (ADL) supports extensions of either integrated parties with limited collisions. The compatibility dimishes when static assertions are abused to replace, constrain application programming interfaces in place of concepts. Static assertions should be kept for internal validation, not for interface type availability.

**A vector of *C++* typed values is not a *mathematically* typed vector** even though both may support linear algebra algorithms. The difference may appear subtle. Especially when the types in the vector are homogeneous. And particularly in some engineering domains where both tools cohabit, interconvert to solve their respective [uses cases](https://mpusz.github.io/mp-units/HEAD/blog/2026/06/23/units-meet-linear-algebra-two-approaches-two-problems/). Software is a reductive abstraction of the physical reality to make computation possible. This library supports aggregates of types and the subset of algorithms that are meaningful over these types. Usage friction may reveal inadequate tooling selection.

**The matrix cell unit convention** admits two valid choices when combining a row type and a column type into the type of cell `(i, j)`: the product, `row[i] * column[j]`, or the quotient, `row[i] / column[j]`. Mathematically, this encodes whether the matrix is interpreted as a bilinear form or as a linear map. A bilinear form combines two vectors into a scalar, `sum(i, j, v[i] * w[j] * G(i, j))`; both indices play the same, covector role, so the product convention is natural. A linear map transforms a vector into a vector, `y[i] = sum(j, A[i][j] * x[j])`; the column index cancels against the input unit, so the quotient convention is natural instead. In tensor index notation, the quotient corresponds to mixed variance, `M^i_j`, and the product to same variance, `G_ij`. In C++, `RowIndexes` and `ColumnIndexes` are tuples of types, and `element<i, j>` is computed through a `product<>` or a symmetric `quotient<>` type metafunction. Neither convention is more correct, only suited to a different use. The library keeps the product convention, favoring bilinear forms and quadratic, energy-like expressions over vectors. Consumers relying on linear map semantics, such as state-transition matrices, must declare column types as the reciprocal of the corresponding input type, not the input type itself.

### Performance

The speed of the typed matrix product is compared to that of its backends in the [benchmarks](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/benchmark/README.md).

The [embedded footprint](https://francoiscarouge.github.io/TypedLinearAlgebra/footprint.xhtml) reports the flash, RAM, and worst-case stack sizes of the operations of the freestanding backend on a bare-metal Arm Cortex-M4 target, for the typed matrix and for its untyped storage. The typing costs zero bytes for the addition, the subtraction, the negation, the scaling, the product, and their compound assignments, verified by the continuous integration.

### Projects

The library is used in projects:

- [Kalman](https://github.com/FrancoisCarouge/Kalman): A Kalman filter library.

*Your project link here!*

### Resources

1. G. W. Hart, *Multidimensional Analysis: Algebras and Systems for Science and Engineering*. New York, NY, USA: Springer-Verlag, 1995.
2. B. D. Hall, "Software support for physical quantities," in *Proc. 9th Electronics New Zealand Conf. (ENZCON)*, Dunedin, New Zealand, 2002.
3. M. Pusz, "Implementing Physical Units Library for C++" presented at C++Now, Aspen, CO, USA, May 2019. [Online]. Available: <https://www.youtube.com/watch?v=wKchCktZPHU>
4. C. Hogg, "Units Libraries and Autonomous Vehicles: Lessons from the Trenches," presented at CppCon, Aurora, CO, USA, Oct. 2021. [Online]. Available: <https://www.youtube.com/watch?v=5dhFtSu3wCo>
5. D. Withopf, "Taking Static Type-Safety to the Next Level: Physical Units for Matrices," presented at C++Now, Aspen, CO, USA, May 2022. [Online]. Available: <https://www.youtube.com/watch?v=SLSTS-EvOx4>
6. D. Withopf, "Compile-time Is the New Constexpr: Leveraging Compile-time Sparsity for Vectors and Matrices," presented at C++Now, Aspen, CO, USA, May 2023. [Online]. Available: <https://schedule.cppnow.org/session/2023/compile-time-is-the-new-constexpr-leveraging-compile-time-sparsity-for-vectors-and-matrices/>
7. M. Hoemmen, "std::linalg: Linear Algebra Coming to Standard C++" (WG21 P1673), presented at CppCon, Aurora, CO, USA, Oct. 2023. [Online]. Available: <https://www.youtube.com/watch?v=-UXHMlAMXNk>
8. D. Hanson, "Guide to Linear Algebra With the Eigen C++ Library," presented at CppCon, Aurora, CO, USA, Sep. 2024. [Online]. Available: <https://www.youtube.com/watch?v=99G-APJkMc0>

### Third Party Acknowledgement

The library is designed, developed, and tested with the help of third-party tools and services acknowledged and thanked here:

- [actionlint](https://github.com/rhysd/actionlint) for GitHub Actions workflow linting.
- [actions-gh-pages](https://github.com/peaceiris/actions-gh-pages) to upload the documentation to GitHub pages.
- [Arm GNU Toolchain](https://developer.arm.com/Tools%20and%20Software/GNU%20Toolchain) for bare-metal Arm cross-compilation.
- [Armadillo](https://arma.sourceforge.net/) for linear algebra.
- [Au](https://github.com/aurora-opensource/au) the physical units library for C++, by Aurora Innovation.
- [Boost.Multi](https://gitlab.com/correaa/boost-multi) for multidimensional arrays.
- [check-jsonschema](https://github.com/python-jsonschema/check-jsonschema) for workflow, Dependabot, and citation file schema validation.
- [Clang](https://clang.llvm.org) for compilation and code sanitizers.
- [clang-format](https://clang.llvm.org/docs/ClangFormat.html) for code formatting.
- [clang-tidy](https://clang.llvm.org/extra/clang-tidy/) for static analysis.
- [CMake](https://cmake.org) for build automation.
- [cmakefmt](https://cmakefmt.dev) for pretty CMake list files.
- [CodeQL](https://codeql.github.com) for code scanning.
- [codespell](https://github.com/codespell-project/codespell) for spell checking.
- [Coverity Scan](https://scan.coverity.com/projects/francoiscarouge-typedlinearalgebra) for static analysis.
- [cppcheck](https://cppcheck.sourceforge.io) for static analysis.
- [Doxygen](https://doxygen.nl) for documentation generation.
- [Doxygen Awesome](https://github.com/jothepro/doxygen-awesome-css) for pretty documentation.
- [Eigen](https://eigen.tuxfamily.org/) for linear algebra.
- [FOSSA](https://fossa.com) for license scanning.
- [GCC](https://gcc.gnu.org) for compilation and code sanitizers.
- [gitleaks](https://github.com/gitleaks/gitleaks) for secret scanning.
- [gsl-lite](https://github.com/gsl-lite/gsl-lite) for guidelines support library.
- [Kokkos](https://github.com/kokkos/kokkos) for performance-portable parallel programming.
- [lcov](http://ltp.sourceforge.net/coverage/lcov.php) to process coverage information.
- [Matplot++](https://github.com/alandefreitas/matplotplusplus) for plotting.
- [mdspan](https://github.com/kokkos/mdspan) for multidimensional array views.
- [mp-units](https://github.com/mpusz/mp-units) the quantities and units library for C++.
- [MSVC](https://docs.microsoft.com/en-US/cpp/windows/latest-supported-vc-redist) for compilation and code sanitizers.
- [nanobench](https://github.com/martinus/nanobench) for benchmarking.
- [nholthaus/units](https://github.com/nholthaus/units) the compile-time dimensional analysis and unit conversion library for C++.
- [OpenSSF Scorecard](https://github.com/ossf/scorecard) for supply-chain security assessment.
- [pre-commit](https://pre-commit.com) for repository hygiene hooks.
- [Sparse Linear Algebra](https://github.com/FrancoisCarouge/SparseLinearAlgebra) for compile-time sparsity pattern linear algebra.
- [stdBLAS](https://github.com/kokkos/stdBLAS) for standard BLAS interface.
- [Valgrind](https://valgrind.org) to check for correct memory management.

### Contributors

Thank you to everyone who has contributed code, tests, or documentation!

- [François Carouge](https://github.com/FrancoisCarouge) — creator and maintainer.
- [Shin Umeda](https://github.com/DolphinGui) — compile-time subscripting.

See [CONTRIBUTORS.md](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/CONTRIBUTORS.md) for the full, credited list, [CHANGELOG.md](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/CHANGELOG.md) for notable changes, and [CONTRIBUTING.md](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/CONTRIBUTING.md) to join.

### Sponsors

Become a sponsor today! Support this project with coffee and infrastructure!

[![Sponsor](https://img.shields.io/badge/Support-Sponsor-brightgreen)](http://paypal.me/francoiscarouge)

<!--! @cond GITHUB
-->
<a href="https://www.star-history.com/?repos=francoiscarouge%2Ftypedlinearalgebra&type=timeline&logscale=&legend=top-left">
 <picture>
   <source media="(prefers-color-scheme: dark)" srcset="https://api.star-history.com/chart?repos=francoiscarouge/typedlinearalgebra&type=timeline&theme=dark&logscale&legend=top-left" />
   <source media="(prefers-color-scheme: light)" srcset="https://api.star-history.com/chart?repos=francoiscarouge/typedlinearalgebra&type=timeline&logscale&legend=top-left" />
   <img alt="Star History Chart" src="https://api.star-history.com/chart?repos=francoiscarouge/typedlinearalgebra&type=timeline&logscale&legend=top-left" />
 </picture>
</a>
<!--! @endcond -->

#### Corporations & Institutions

*Your group logo and link here!*

#### Individuals

*Your name and link here!*

Thanks everyone!

### Commercial Support & Consulting

Need help adopting typed linear algebra, units, or a custom backend in your product? Commercial support, consulting, training, and custom development are available. [Get in touch](https://www.linkedin.com/in/francoiscarouge/).


## License

<img align="right" width="100" src="https://opensource.org/wp-content/uploads/2006/09/OSIApproved.png" alt="Open Source Initiative Approved License">

TypedLinearAlgebra is public domain:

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

For more information, please refer to <https://unlicense.org>

## TODO

### Modules

* Use `import std;` in place of the standard library includes.
* Provide the library as a named module, alongside the headers.
* Provide the backend plug-ins as modules.
* Install, test, and exercise the modules in CI.

### Future Operations

The following top-10 operations and their variations are to be implemented. They are sorted by most commonly used, needed by end-users, in the industry. They are a partial superset of all supported backends. Prioritizing std::linalg and other standard library support.

| Priority | Operation Description | Prototype |
| --- | --- | --- |
| 1 | **Norms**: L1 sum of magnitudes, index of the largest magnitude, and the one and infinity matrix norms, complementing the vector L2 `magnitude` and the Frobenius `matrix_frob_norm`. `std::linalg` `vector_abs_sum`, `vector_idx_abs_max`, `matrix_one_norm`, `matrix_inf_norm`; BLAS ASUM, IAMAX; Eigen `.lpNorm<p>()`; NumPy `linalg.norm`. | `[[nodiscard]] constexpr auto matrix_one_norm(const uniform_typed_matrix auto &A);` |
| 2 | **Outer product**: overwriting `A = x yᵀ` and updating `A = E + x yᵀ` rank-1 update of two vectors, and their symmetric, Hermitian, and rank-2 variants. `std::linalg` `matrix_rank_1_update`, `symmetric_matrix_rank_1_update`, `symmetric_matrix_rank_2_update`; BLAS GER, SYR, SYR2; Eigen `x * y.transpose()`; NumPy `outer`. | `constexpr void matrix_rank_1_update(const column_typed_matrix auto &x, const column_typed_matrix auto &y, rank_typed_matrix<2> auto &A);` |
| 3 | **Triangular solve**: solve `Ax = b` or `AX = B` for a lower or upper triangular `A`, the companion of the Cholesky and LU factorizations. `std::linalg` `triangular_matrix_vector_solve`, `triangular_matrix_matrix_left_solve`, `triangular_matrix_matrix_right_solve`; BLAS TRSV, TRSM; Eigen `.triangularView<Mode>().solve()`; SciPy `linalg.solve_triangular`. | `constexpr void triangular_matrix_vector_solve(const rank_typed_matrix<2> auto &A, auto triangle, auto diagonal, const column_typed_matrix auto &b, column_typed_matrix auto &x);` |
| 4 | **Inverse**: the matrix inverse, whose indexes are the reciprocal, transposed indexes of the operand. Eigen `.inverse()`; Armadillo `inv()`; LAPACK GETRF, GETRI; NumPy `linalg.inv`. | `[[nodiscard]] constexpr auto inverse(const rank_typed_matrix<2> auto &A);` |
| 5 | **Element-wise product**: Hadamard product, and quotient, of two matrices of identical shapes. Eigen `.cwiseProduct()`, `.cwiseQuotient()`; Armadillo `%`, `/`; NumPy `multiply`. | `[[nodiscard]] constexpr auto hadamard_product(const same_as_typed_matrix auto &lhs, const same_as_typed_matrix auto &rhs);` |
| 6 | **Eigendecomposition**: eigenvalues and eigenvectors of a square matrix, and of a self-adjoint matrix. Eigen `EigenSolver`, `SelfAdjointEigenSolver`; Armadillo `eig_gen()`, `eig_sym()`; LAPACK GEEV, SYEV; NumPy `linalg.eig`, `linalg.eigh`. | `[[nodiscard]] constexpr auto eigen_decomposition(const rank_typed_matrix<2> auto &A);` |
| 7 | **Cross product**: vector product of two three-element vectors. Eigen `.cross()`; Armadillo `cross()`; NumPy `cross`. | `[[nodiscard]] constexpr auto cross(const rank_typed_matrix<1> auto &lhs, const rank_typed_matrix<1> auto &rhs);` |
| 8 | **Singular value decomposition**: factors `A = U Σ Vᵀ`, the basis of the pseudo-inverse and of least-squares solutions. Eigen `JacobiSVD`, `BDCSVD`; Armadillo `svd()`; LAPACK GESVD, GESDD; NumPy `linalg.svd`. | `[[nodiscard]] constexpr auto singular_value_decomposition(const rank_typed_matrix<2> auto &A);` |
| 9 | **Trace**: sum of the diagonal elements of a square matrix whose diagonal elements are of compatible types. Eigen `.trace()`; Armadillo `trace()`; NumPy `trace`. | `[[nodiscard]] constexpr auto trace(const rank_typed_matrix<2> auto &A);` |
| 10 | **Cholesky decomposition**: lower triangular factor `L` of a symmetric positive-definite `A = L Lᵀ`, and its `L D Lᵀ` variant. Eigen `LLT`, `LDLT`; Armadillo `chol()`; LAPACK POTRF; NumPy `linalg.cholesky`; SciPy `linalg.cholesky`, `linalg.cho_factor`. | `[[nodiscard]] constexpr auto cholesky(const rank_typed_matrix<2> auto &A);` |

The `std::linalg` operations come first, then the others by decreasing usage, measured as call counts in the non-test code of about 4,000 scientific Python repositories surveyed by [python-api-inspect](https://github.com/Quansight-Labs/python-api-inspect): norm 6,690; inverse 2,088; outer product 1,990; element-wise product 1,911; eigendecomposition 1,798; cross product 1,506; singular value decomposition 1,190; trace 761; Cholesky 751; determinant 663; least-squares 568; triangular solve 153.
