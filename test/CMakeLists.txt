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

add_subdirectory("add")
add_subdirectory("addition")
add_subdirectory("addition_assignment")
add_subdirectory("amalgamate")
add_subdirectory("assign")
add_subdirectory("at")
add_subdirectory("boost_multi")
add_subdirectory("column_typed_matrix")
add_subdirectory("common_with")
add_subdirectory("constructor")
add_subdirectory("copy")
add_subdirectory("division")
add_subdirectory("dot")
add_subdirectory("element")
add_subdirectory("equal_to")
add_subdirectory("format")
add_subdirectory("freestanding")
add_subdirectory("install")
add_subdirectory("magnitude")
add_subdirectory("matrix_frob_norm")
add_subdirectory("matrix_inf_norm")
add_subdirectory("matrix_one_norm")
add_subdirectory("matrix_product")
add_subdirectory("matrix_rank_1_update")
add_subdirectory("matrix_vector_product")
add_subdirectory("minus")
add_subdirectory("mp_units")
add_subdirectory("multiplication")
add_subdirectory("multiplication_assignment")
add_subdirectory("nested")
add_subdirectory("operator")
add_subdirectory("rank_typed_matrix")
add_subdirectory("row_typed_matrix")
add_subdirectory("same_as_typed_matrix")
add_subdirectory("same_shape")
add_subdirectory("scale")
add_subdirectory("std_array")
add_subdirectory("structured_bindings")
add_subdirectory("subtraction")
add_subdirectory("subtraction_assignment")
add_subdirectory("transposed")
add_subdirectory("tuple")
add_subdirectory("underlying")
add_subdirectory("uniform_typed_matrix")
add_subdirectory("unit_scale")
