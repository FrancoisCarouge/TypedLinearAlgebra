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

#ifndef FCAROUGE_TYPED_LINEAR_ALGEBRA_FORMAT_TPP
#define FCAROUGE_TYPED_LINEAR_ALGEBRA_FORMAT_TPP

//! @file
//!
//! @brief Formatting support for the typed matrix.
//!
//! @note The standard `<format>` library is not part of the freestanding
//! subset: a freestanding implementation omits this formatting support.

#if __STDC_HOSTED__

#include "fcarouge/typed_linear_algebra/internal/utility.hpp"
#include "fcarouge/typed_linear_algebra_forward.hpp"

#include <cstddef>
#include <format>

//! @brief Specialization of the standard formatter for the typed matrix.
template <typename Matrix, typename RowIndexes, typename ColumnIndexes,
          typename Char>
struct std::formatter<fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>,
                      Char> {
  //! @todo Add a pretty, multi-line, aligned format option?
  //! @todo Add a debug, showing index-types, format option?
  static constexpr auto
  parse(std::basic_format_parse_context<Char> &parse_context) {
    return parse_context.begin();
  }

  template <typename FormatContext>
  constexpr auto
  format(const fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes> &value,
         FormatContext &format_context) const -> FormatContext::iterator {
    format_context.advance_to(std::format_to(format_context.out(), "["));

    fcarouge::tla::for_constexpr<rows>([&value, &format_context](auto i) {
      if constexpr (i > 0) {
        format_context.advance_to(std::format_to(format_context.out(), ", "));
      }

      format_context.advance_to(std::format_to(format_context.out(), "["));

      // The row index is named by the type of `i` rather than by a reference
      // capture of it: MSVC 19.52 rejects a reference capture as a template
      // argument, although its conversion reads no state.
      fcarouge::tla::for_constexpr<columns>([&value, &format_context](auto j) {
        if constexpr (j > 0) {
          format_context.advance_to(std::format_to(format_context.out(), ", "));
        }

        format_context.advance_to(
            std::format_to(format_context.out(), "{}",
                           value.template at<decltype(i)::value, j>()));
      });

      format_context.advance_to(std::format_to(format_context.out(), "]"));
    });

    format_context.advance_to(std::format_to(format_context.out(), "]"));

    return format_context.out();
  }

  template <typename FormatContext>
  constexpr auto
  format(const fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes> &value,
         FormatContext &format_context) const -> FormatContext::iterator
    requires fcarouge::tla::column_typed_matrix<
                 fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>> and
             fcarouge::tla::rank_typed_matrix<
                 fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>, 1>
  {
    format_context.advance_to(std::format_to(format_context.out(), "["));

    fcarouge::tla::for_constexpr<rows>([&value,
                                        &format_context](auto position) {
      if constexpr (position > 0) {
        format_context.advance_to(std::format_to(format_context.out(), ", "));
      }

      format_context.advance_to(std::format_to(format_context.out(), "[{}]",
                                               value.template at<position>()));
    });

    format_context.advance_to(std::format_to(format_context.out(), "]"));

    return format_context.out();
  }

  template <typename FormatContext>
  constexpr auto
  format(const fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes> &value,
         FormatContext &format_context) const -> FormatContext::iterator
    requires fcarouge::tla::row_typed_matrix<
                 fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>> and
             fcarouge::tla::rank_typed_matrix<
                 fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>, 1>
  {
    format_context.advance_to(std::format_to(format_context.out(), "["));

    fcarouge::tla::for_constexpr<columns>([&value,
                                           &format_context](auto position) {
      if constexpr (position > 0) {
        format_context.advance_to(std::format_to(format_context.out(), ", "));
      }

      format_context.advance_to(std::format_to(format_context.out(), "{}",
                                               value.template at<position>()));
    });

    format_context.advance_to(std::format_to(format_context.out(), "]"));

    return format_context.out();
  }

  template <typename FormatContext>
  constexpr auto
  format(const fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes> &value,
         FormatContext &format_context) const -> FormatContext::iterator
    requires fcarouge::tla::rank_typed_matrix<
        fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>, 0>
  {
    format_context.advance_to(
        std::format_to(format_context.out(), "{}", value.at()));

    return format_context.out();
  }

private:
  static constexpr std::size_t rows{
      fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>::rows};
  static constexpr std::size_t columns{
      fcarouge::typed_matrix<Matrix, RowIndexes, ColumnIndexes>::columns};
};

#endif // __STDC_HOSTED__
#endif // FCAROUGE_TYPED_LINEAR_ALGEBRA_FORMAT_TPP
