# Changelog

All notable changes to TypedLinearAlgebra are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- The compound assignments `+=` and `-=` by a matrix, and `*=` by a matrix or a scalar, delegating to the backend, where the result keeps the shape and the types of the assigned matrix.

### Changed

- Requires CMake 4.5, up from 4.3.
- `scale` rejects a factor which does not convert to the stored numbers' type without a loss, as `*=` does: scaling the integers 3 and 5 by `0.5` gave 1 and 2.

### Fixed

- `matrix_rank_1_update` with an addend rejects an addend, or products, of another scale than the result: 5 mm² plus 1 m² gave 6 m².
- `dot` no longer converts its result to the type of the numbers stored by the left vector: with integers on the left, it lost the fractions of the floating-point numbers on the right.
- An element read by value from a constant matrix is constant, as from a modifiable one: a write to it, by assignment or by a modifying function of a class element type, would otherwise compile and be lost.
- `matrix_product` rejects operands and a result whose shapes do not match: a 2 x 2 matrix times a 3 x 2 one compiled.

## [0.4.0] - 2026-11-27

### Added

- Algorithms: `dot`, `matrix_frob_norm`, `matrix_one_norm`, `matrix_inf_norm`, and `matrix_rank_1_update`.
- Backends: Armadillo (`armadillo`, `armadilloxed`, and its Au, `std::chrono`, mp-units, and nholthaus variants), SparseLinearAlgebra (`sparse` and its variants), Boost.Multi, `std::array`, and `freestanding`.
- Freestanding and real-time support, and a single-header amalgamation.
- An embedded Arm Cortex-M4 footprint page and gate.
- The `convertible_typed_matrix` concept.

### Changed

- `at<Type>()` only requires exactly one element type to convert to the requested type, rather than a matrix of distinct element types.
- Backends access their elements through the multidimensional subscript `operator[](i, j)`.
- Matrix conversions are constrained on element convertibility and convert vector elements to their declared types; quantity elements are constructed from their value and reference.
- Element checks run at compile time only, once per distinct element type, and product and division terms are verified in linear time.
- Utilities internalized under a consistent internal namespace.

### Removed

- The `distinct_typed_matrix` concept.
- The non-standard formatter `matrix` alias.

### Compiler & Build

- macOS, real-time sanitizer, Coverity, and pre-commit workflows; full line and function coverage required; installation test.
- Conversion, old-style cast, cast-qual, and null-dereference warnings; MSVC `/permissive-`; CMake formatted with cmakefmt.

### Fixed

- Division units and types, and MSVC 19.52 and mp-units compatibility.

## [0.3.0] - 2026-09-12

### Added

- Operations: unary `minus` (with rank-0 support), `magnitude`, a generalized `transposed`, `equal_to`, and `matrix_vector_product`.
- Backend plug-ins: Au (`au`, `au_eigen`, `au_std`) and nholthaus/units (`nholthaus`, `nholthaus_eigen`, `nholthaus_std`), plus `std::chrono` duration integration (`chrono_eigen`, `chrono_std`).
- `distinct_typed_matrix` and `uniform_typed_matrix` concepts for element-type verification.
- Roadmap section and additional reference/use-case documentation, including AI agent guidance (`AGENTS.md`).

### Changed

- Matrix-matrix product constraints tightened; more tests for `transposed`, `scale`, and `matrix_product`.
- Division disambiguated from the other operators, with added quantity tests.

### Compiler & Build

- CI now covers Ubuntu 26.04 and Clang 19-22, alongside continued MSVC C++26 support and interprocedural-optimization/strict-aliasing hardening.
- Sanitizer coverage expanded with memory, control-flow integrity, and integer sanitizers; clang-tidy jobs sharded for turnaround.

### Fixed

- A typo in the `magnitude` assertion message.

### Dependencies

- Routine `dependabot` bumps to `codeql-action`, `harden-runner`, `checkout`, `cff-validator`, and `ossf/scorecard-action`.

## [0.2.0] - 2026-06-30

### Added

- Safe write interface and `at<i,j>()` compile-time element accessors.
- Index-literal operators, with expanded documentation and tests.
- Compile-fail CMake test support (the `fail()` test generator).
- Initial `benchmark/` suite, including matrix-product benchmarks.

### Changed

- Element and index-count checks now consistently require the number of indexes to match rank across `at`, construction, addition, subtraction, multiplication, transpose, and operator tests.
- Documentation clarified around member and `explicit` semantics; test suite reorganized.

### Breaking Changes & Build Requirements

- **C++ Standard:** now targets C++26.
- **Compiler:** added Visual Studio 2026 / MSVC and GCC 15 pipelines, with MSVC warnings-as-errors enforced.
- Hardened structured-binding access was removed in favor of the safer write interface above; downstream code relying on the old accessor shape needs to migrate to `at<i,j>()`.

### Fixed

- Compile-time accessor and access-constraint bugs.
- gsl-lite `C4875` warning workaround on MSVC.
- A temporary mp-units regression workaround on MSVC.

### Dependencies

- Routine `dependabot` bumps to `codeql-action`, `harden-runner`, `checkout`, `add-pr-comment`, `actions-gh-pages`, `cff-validator`, and `dependency-review-action`.

## [0.1.0] - 2026-03-16

### Added

- Initial release: the `fcarouge::typed_matrix` strongly-typed facade over a linear algebra backend, composing (not inheriting) the underlying matrix representation.
- Core algorithms and operators: `add`, `divide`, `magnitude`, `matrix_product`, `product`, `scale`, `subtract`, plus structured bindings and compile-time subscripting.
- Backend plug-ins: `std::linalg`, Eigen, Kokkos, and mp-units.
- `std::formatter` specialization for typed matrices.
- CMake install/export support (`fcarouge-typed-linear-algebra::tlinalg`), Doxygen documentation, and initial samples.

### Compiler & Build

- CI established across multiple compilers and Windows, with CppCheck and CodeQL integrated.

[Unreleased]: https://github.com/FrancoisCarouge/TypedLinearAlgebra/compare/0.4.0...HEAD
[0.4.0]: https://github.com/FrancoisCarouge/TypedLinearAlgebra/compare/0.3.0...0.4.0
[0.3.0]: https://github.com/FrancoisCarouge/TypedLinearAlgebra/compare/0.2.0...0.3.0
[0.2.0]: https://github.com/FrancoisCarouge/TypedLinearAlgebra/compare/0.1.0...0.2.0
[0.1.0]: https://github.com/FrancoisCarouge/TypedLinearAlgebra/releases/tag/0.1.0
