#[[ Typed Linear Algebra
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

For more information, please refer to <https://unlicense.org> ]]

build(
  "1x2_const_write_au"
  BACKENDS "au_eigen" "au_armadillo" "au_sparse" "au_std")
build(
  "1x2_const_write_chrono"
  BACKENDS "chrono_eigen" "chrono_armadillo" "chrono_sparse" "chrono_std")
build(
  "1x2_const_write_mp_units"
  BACKENDS
    "mp_units_eigen" "mp_units_armadillo" "mp_units_sparse" "mp_units_std")
build(
  "1x2_const_write_nholthaus"
  BACKENDS
    "nholthaus_eigen" "nholthaus_armadillo" "nholthaus_sparse" "nholthaus_std")
build("2x2_compile_time_read" BACKENDS "eigexed" "sparse")
build(
  "write_constraint"
  BACKENDS "eigexed" "nested_typed_eigen" "armadilloxed" "sparse")

pass(
  "1x1_const"
  BACKENDS "eigexed" "nested_typed_eigen" "armadilloxed" "sparse")
pass("1x1" BACKENDS "eigexed" "nested_typed_eigen" "armadilloxed" "sparse")
pass("1x1_chrono_std" BACKENDS "chrono_std")
pass("1x2_au_eigen" BACKENDS "au_eigen" "au_armadillo" "au_sparse")
pass("1x2_au_std" BACKENDS "au_std")
pass(
  "1x2_chrono_eigen"
  BACKENDS "chrono_eigen" "chrono_armadillo" "chrono_sparse")
pass("1x2_chrono_std" BACKENDS "chrono_std")
pass("1x2_mp_units_std" BACKENDS "mp_units_std")
pass(
  "1x2_nholthaus_eigen"
  BACKENDS "nholthaus_eigen" "nholthaus_armadillo" "nholthaus_sparse")
pass("1x2_nholthaus_std" BACKENDS "nholthaus_std")
pass(
  "1x3_const"
  BACKENDS "eigexed" "nested_typed_eigen" "armadilloxed" "sparse")
pass("1x3" BACKENDS "eigexed" "nested_typed_eigen" "armadilloxed" "sparse")
pass(
  "3x1_const"
  BACKENDS "eigexed" "nested_typed_eigen" "armadilloxed" "sparse")
pass("3x1" BACKENDS "eigexed" "nested_typed_eigen" "armadilloxed" "sparse")
pass("3x1_chrono_std" BACKENDS "chrono_std")
pass(
  "3x3_const"
  BACKENDS "eigexed" "nested_typed_eigen" "armadilloxed" "sparse")
pass("3x3" BACKENDS "eigexed" "nested_typed_eigen" "armadilloxed" "sparse")
pass(
  "1x3_mp_units_eigen"
  BACKENDS "mp_units_eigen" "mp_units_armadillo" "mp_units_sparse")
pass(
  "3x1_mp_units_eigen"
  BACKENDS "mp_units_eigen" "mp_units_armadillo" "mp_units_sparse")
pass("2x2_mp_units_eigen" BACKENDS "mp_units_eigen")
pass("2x3_mp_units_eigen" BACKENDS "mp_units_eigen")
pass("2x3_repeated_au_eigen" BACKENDS "au_eigen" "au_armadillo" "au_sparse")
pass(
  "2x3_repeated_mp_units_eigen"
  BACKENDS "mp_units_eigen" "mp_units_armadillo" "mp_units_sparse")
pass("4x1_au_eigen" BACKENDS "au_eigen" "au_armadillo" "au_sparse")
pass(
  "4x1_mp_units_eigen"
  BACKENDS "mp_units_eigen" "mp_units_armadillo" "mp_units_sparse")
fail("1x1_no_match_fail" BACKENDS "eigexed")
fail("1x2_ambiguous_fail" BACKENDS "eigexed")
fail(
  "1x2_const_assign_chrono_fail"
  BACKENDS "chrono_eigen" "chrono_armadillo" "chrono_sparse")
fail(
  "1x2_const_assign_mp_units_fail"
  BACKENDS "mp_units_eigen" "mp_units_armadillo" "mp_units_sparse")
fail(
  "1x2_const_increment_chrono_fail"
  BACKENDS "chrono_eigen" "chrono_armadillo" "chrono_sparse")
fail(
  "1x2_const_run_time_assign_chrono_fail"
  BACKENDS "chrono_eigen" "chrono_armadillo" "chrono_sparse")
fail("3x1_no_match_fail" BACKENDS "mp_units_eigen" "mp_units_armadillo")
fail("2x2_ambiguous_fail" BACKENDS "eigexed")
fail("2x3_ambiguous_fail" BACKENDS "mp_units_eigen" "mp_units_armadillo")
fail("4x1_ambiguous_fail" BACKENDS "mp_units_eigen" "mp_units_armadillo")
