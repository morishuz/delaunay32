// SPDX-License-Identifier: MIT

#pragma once

#include "delaunay32/delaunay.hpp"
#include "internal.hpp"

#include <cstdint>
#include <vector>

namespace delaunay32::detail {

// Site indices of one ring, closing edge implicit.
using Ring = std::vector<std::uint32_t>;
// An outer ring followed by its holes.
using Rings = std::vector<Ring>;

// Validates polygons whose ring entries map to sites through
// original_to_site. Appends one error per invalid polygon, sorted by polygon,
// and returns the rings of the valid ones in input order: deduplicated, outer
// rings counterclockwise and holes clockwise, so interiors lie on the left.
std::vector<Rings> validate_polygons(
    const std::vector<Site>& sites,
    const std::vector<std::uint32_t>& original_to_site,
    const std::vector<PolygonDomain>& polygons,
    std::vector<PolygonError>& errors);

// The outer ring for ring 0, otherwise hole ring - 1.
const std::vector<std::uint32_t>& listed_ring(const PolygonDomain& polygon,
                                              std::uint32_t ring);

// Reports polygons that alone span more than the exact predicate range.
// Sites must still be in input order.
std::vector<PolygonError> find_out_of_range_polygons(
    const std::vector<Site>& sites, const std::vector<PolygonDomain>& polygons);

}  // namespace delaunay32::detail
