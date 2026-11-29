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

if(NOT BUILD_TESTING OR CMAKE_CROSSCOMPILING)
  return()
endif()

sample("au_armadillo" BACKENDS "au_armadillo")
sample("au_eigen" BACKENDS "au_eigen")
sample("au_std" BACKENDS "au_std")
sample("chrono_armadillo" BACKENDS "chrono_armadillo")
sample("chrono_eigen" BACKENDS "chrono_eigen")
sample("chrono_std" BACKENDS "chrono_std")
sample("mp_units_armadillo" BACKENDS "mp_units_armadillo")
sample("mp_units_eigen" BACKENDS "mp_units_eigen")
sample("mp_units_sparse" BACKENDS "mp_units_sparse")
sample("mp_units_std" BACKENDS "mp_units_std")
sample("mp_units_std_array" BACKENDS "mp_units_std")
sample("mp_units_std_boost_multi" BACKENDS "mp_units_std_boost_multi")
sample("nholthaus_armadillo" BACKENDS "nholthaus_armadillo")
sample("nholthaus_eigen" BACKENDS "nholthaus_eigen")
sample("nholthaus_std" BACKENDS "nholthaus_std")
