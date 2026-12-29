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

#include "fcarouge/linalg.hpp"
#include "fcarouge/realtime.hpp"

#include <nanobench.h>

#include <cstddef>
#include <cstdlib>
#include <format>
#include <fstream>
#include <ios>
#include <random>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>

namespace fcarouge::benchmark {
namespace {
//! @brief The benchmark measures, prints, and tears down its counters past its
//! entry point: it opts out of the real-time verification for its lifetime.
const not_realtime opt_out;

//! @brief Nanoseconds in a second, nanobench measuring elapsed time in seconds.
constexpr double nanoseconds_per_second{1e9};

//! @brief Percent in a ratio, nanobench reporting its median absolute
//! percentage error as a ratio.
constexpr double percent_per_ratio{100.};

//! @brief The name of the backend of a storage, told apart by its members: the
//! source is configured once for all of the backends.
template <typename Storage>
[[nodiscard]] consteval auto backend_name() -> std::string_view {
  if constexpr (requires(Storage &value) { value.noalias(); }) {
    return "Eigen";
  } else if constexpr (requires(Storage &value) { value.memptr(); }) {
    return "Armadillo";
  } else {
    return "SparseLinearAlgebra";
  }
}

//! @brief The median elapsed time in nanoseconds of an operation updating its
//! left operand, and its median absolute percentage error in percent, as two
//! Markdown table cells.
//!
//! @details The operands escape before the operation and the updated one after
//! it, the memory clobbered: the compiler can neither assume their values nor
//! drop a write.
auto measure(const char *title, auto lhs, const auto &operation,
             const auto &...rhs) -> std::string {
  ankerl::nanobench::Bench runner;

  runner.output(nullptr).title(title).run([&]() -> void {
    (ankerl::nanobench::doNotOptimizeAway(&rhs), ...);
    ankerl::nanobench::doNotOptimizeAway(&lhs);
    operation(lhs, rhs...);
    ankerl::nanobench::doNotOptimizeAway(&lhs);
  });

  const auto &result{runner.results().front()};

  return std::format(
      "{:.2f} | {:.2f}",
      result.median(ankerl::nanobench::Result::Measure::elapsed) *
          nanoseconds_per_second,
      result.medianAbsolutePercentError(
          ankerl::nanobench::Result::Measure::elapsed) *
          percent_per_ratio);
}

//! @brief An operation and its assignment, then its compound assignment, from
//! the same operands, appended as a Markdown table row.
void bench(const char *title, std::size_t size, const auto &lhs,
           const auto &binary, const auto &compound, const auto &...rhs) {
  using storage = typename std::remove_cvref_t<decltype(lhs)>::matrix;

  const std::string assigned{measure(title, lhs, binary, rhs...)};
  const std::string in_place{measure(title, lhs, compound, rhs...)};
  std::ofstream results{"compound_assignment.txt", std::ios::app};

  results << std::format("| {} | {} | {}x{} | {} | {} |\n",
                         backend_name<storage>(), title, size, size, assigned,
                         in_place);
}

//! @brief The elements of a dense storage, contiguous in the backend's order.
[[nodiscard]] auto elements(auto &storage) {
  if constexpr (requires { storage.memptr(); }) {
    return std::span{storage.memptr(), storage.n_elem};
  } else if constexpr (requires { storage.data().data(); }) {
    return std::span{storage.data()};
  } else {
    return std::span{storage.data(), static_cast<std::size_t>(storage.size())};
  }
}

//! @brief A matrix of the elements a function computes from their positions,
//! each set symmetric, or of one row or column, or random: whatever the order
//! of the storage.
//!
//! @details Written to the storage in a loop: a compile-time write per element
//! would instantiate, and lint, a thousand of them.
template <std::size_t Row, std::size_t Column>
[[nodiscard]] auto generate(const auto &function)
    -> matrix<double, Row, Column> {
  matrix<double, Row, Column> result;
  std::size_t position{0};

  for (double &element : elements(result.data())) {
    element = function(position / Column, position % Column);
    ++position;
  }

  return result;
}

constexpr auto add{[](auto &lhs, const auto &rhs) -> void { lhs = lhs + rhs; }};
constexpr auto add_assign{
    [](auto &lhs, const auto &rhs) -> void { lhs += rhs; }};
constexpr auto subtract{
    [](auto &lhs, const auto &rhs) -> void { lhs = lhs - rhs; }};
constexpr auto subtract_assign{
    [](auto &lhs, const auto &rhs) -> void { lhs -= rhs; }};
constexpr auto multiply{
    [](auto &lhs, const auto &rhs) -> void { lhs = lhs * rhs; }};
constexpr auto multiply_assign{
    [](auto &lhs, const auto &rhs) -> void { lhs *= rhs; }};
constexpr auto correct{
    [](auto &lhs, const auto &gain, const auto &observation) -> void {
      lhs = lhs - gain * observation;
    }};
constexpr auto correct_assign{
    [](auto &lhs, const auto &gain, const auto &observation) -> void {
      lhs -= gain * observation;
    }};
} // namespace
} // namespace fcarouge::benchmark

//! @benchmark Each compound assignment against the assignment of its operation,
//! of one size, and the correction of a covariance by a scalar observation,
//! `p -= k * h`.
//!
//! @details The right operands are neutral, of zeros, of the identity, or a one
//! the compiler cannot assume: the updated operand neither diverges nor decays
//! into subnormal numbers, however many iterations.
auto main() -> int {
  namespace benchmark = fcarouge::benchmark;

  constexpr std::size_t size{${SIZE}};

  std::random_device device;
  std::mt19937 generator{device()};
  std::uniform_real_distribution<> distribution{1., 2.};
  const auto random{[&](std::size_t, std::size_t) -> double {
    return distribution(generator);
  }};
  const auto zero{[](std::size_t, std::size_t) -> double { return 0.; }};
  const auto kronecker{[](std::size_t row, std::size_t column) -> double {
    return row == column ? 1. : 0.;
  }};

  const auto matrix{benchmark::generate<size, size>(random)};
  const auto zeros{benchmark::generate<size, size>(zero)};
  const auto identity{benchmark::generate<size, size>(kronecker)};
  const auto gain{benchmark::generate<size, 1>(zero)};
  const auto observation{benchmark::generate<1, size>(random)};
  const double one{1.};

  benchmark::bench("a += b", size, matrix, benchmark::add,
                   benchmark::add_assign, zeros);
  benchmark::bench("a -= b", size, matrix, benchmark::subtract,
                   benchmark::subtract_assign, zeros);
  benchmark::bench("a *= scalar", size, matrix, benchmark::multiply,
                   benchmark::multiply_assign, one);
  benchmark::bench("a *= b", size, matrix, benchmark::multiply,
                   benchmark::multiply_assign, identity);
  benchmark::bench("p -= k * h", size, matrix, benchmark::correct,
                   benchmark::correct_assign, gain, observation);

  return EXIT_SUCCESS;
}
