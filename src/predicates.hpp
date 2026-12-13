// SPDX-License-Identifier: MIT

#pragma once

#include "delaunay32/delaunay.hpp"

#include <cstdint>

namespace delaunay32::detail {

// Largest equal x/y spans whose predicates fit int64. Asymmetric inputs may
// support a larger span on one axis.
constexpr std::int64_t kFastCoordinateSpan = 29609;

// The exact predicate path certified by conservative bounds for the spans.
PredicateWidth predicate_width_for_spans(std::uint64_t x_span,
                                         std::uint64_t y_span) noexcept;

// Whether Int128 in-circle tests may keep their inner products in int64.
bool int64_wide_intermediates_for_spans(std::uint64_t x_span,
                                        std::uint64_t y_span) noexcept;

}  // namespace delaunay32::detail
