// SPDX-License-Identifier: MIT

#pragma once

#include "delaunay32/extras/geometry.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace delaunay32::extras::detail {

void validate_domain(const PolygonDomain& domain, std::size_t point_count,
                     const std::string& label);

bool point_is_strictly_inside_domain_unchecked(
    const Point& point, const PolygonDomain& domain,
    const std::vector<Point>& points);

bool point_is_strictly_inside_domain_unchecked(
    const FloatPoint& point, const PolygonDomain& domain,
    const std::vector<FloatPoint>& points);

// How one ring edge relates to a point in the even-odd ring test: the point
// lies on the edge, a rightward ray from the point crosses it, or neither.
// This is the per-edge step of point_is_strictly_inside_domain_unchecked, so
// indexes that visit only the relevant edges reproduce its result exactly.
enum class RingEdgeHit {
    none,
    crossing,
    boundary,
};

RingEdgeHit classify_ring_edge(const FloatPoint& point, const FloatPoint& a,
                               const FloatPoint& b);

}  // namespace delaunay32::extras::detail
