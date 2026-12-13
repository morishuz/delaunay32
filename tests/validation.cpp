// SPDX-License-Identifier: MIT

#include "predicates.hpp"
#include "test_support.hpp"

#include "delaunay32/delaunay.hpp"
#include "delaunay32/quantization.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace delaunay32 {
namespace {

using benchmark_support::Dataset;
using namespace test_support;

void configure_strict(Triangulator& triangulator) {
    TriangulationOptions options;
    options.strict_polygons = true;
    triangulator.set_options(options);
}

std::vector<Triangle> triangulate_constrained(
    Triangulator& triangulator, const std::vector<Point>& points,
    std::vector<Constraint> constraints) {
    triangulator.set_points(points);
    triangulator.set_constraints(std::move(constraints));
    return triangulator.triangulate().triangles;
}

std::vector<Triangle> triangulate_polygon(
    Triangulator& triangulator, const std::vector<Point>& points,
    std::vector<std::uint32_t> outer,
    std::vector<std::vector<std::uint32_t>> holes = {}) {
    triangulator.set_points(points);
    triangulator.set_polygons({
        {std::move(outer), std::move(holes)},
    });
    return triangulator.triangulate().triangles;
}

std::vector<Triangle> quantize_and_triangulate(
    Triangulator& triangulator, const std::vector<FloatPoint>& points,
    const QuantizationOptions& options = {}) {
    const QuantizationResult quantized = quantize(points, options);
    triangulator.set_points(quantized.points);
    return triangulator.triangulate().triangles;
}

struct QuantizedTriangulationResult : TriangulationResult {
    QuantizationReport quantization;
};

QuantizedTriangulationResult quantize_and_triangulate_full(
    Triangulator& triangulator, const std::vector<FloatPoint>& points,
    const QuantizationOptions& options = {}, std::size_t thread_count = 1) {
    const QuantizationResult quantized = quantize(points, options);
    configure(triangulator, thread_count, ResultDetail::Full);
    triangulator.set_points(quantized.points);
    QuantizedTriangulationResult result;
    static_cast<TriangulationResult&>(result) = triangulator.triangulate();
    result.quantization = quantized.report;
    return result;
}

void test_mesh_validator_rejects_incomplete_mesh() {
    const std::vector<Point> points = {
        {0, 0}, {2, 0}, {0, 2}, {10, 0}, {12, 0}, {10, 2},
    };
    const std::vector<Triangle> disconnected = {
        {0, 1, 2},
        {3, 4, 5},
    };
    std::string error;
    require(!benchmark_support::validate_mesh(points, disconnected, error),
            "mesh validator accepted a disconnected, incomplete mesh");
}

std::uint32_t triangle_vertex(const Triangle& triangle,
                              std::size_t local_index) {
    switch (local_index) {
        case 0:
            return triangle.i0;
        case 1:
            return triangle.i1;
        default:
            return triangle.i2;
    }
}

bool mesh_has_edge(const std::vector<Triangle>& triangles, std::uint32_t a,
                   std::uint32_t b) {
    for (const Triangle& triangle : triangles) {
        const std::array<std::uint32_t, 3> vertices = {
            triangle.i0,
            triangle.i1,
            triangle.i2,
        };
        for (std::size_t i = 0; i < vertices.size(); ++i) {
            const std::uint32_t u = vertices[i];
            const std::uint32_t v = vertices[(i + 1) % vertices.size()];
            if ((u == a && v == b) || (u == b && v == a)) {
                return true;
            }
        }
    }
    return false;
}

bool point_on_segment(const std::vector<Point>& points, std::uint32_t point,
                      std::uint32_t a, std::uint32_t b) {
    if (benchmark_support::orient(points[a], points[b], points[point]) != 0) {
        return false;
    }
    return points[point].x >= std::min(points[a].x, points[b].x) &&
           points[point].x <= std::max(points[a].x, points[b].x) &&
           points[point].y >= std::min(points[a].y, points[b].y) &&
           points[point].y <= std::max(points[a].y, points[b].y);
}

bool triangle_centroid_in_ring(const std::vector<Point>& points,
                               const Triangle& triangle,
                               const std::vector<std::uint32_t>& input_ring) {
    std::vector<std::uint32_t> ring = input_ring;
    if (ring.size() > 1 && ring.front() == ring.back()) {
        ring.pop_back();
    }
    const std::int64_t x3 = static_cast<std::int64_t>(points[triangle.i0].x) +
                            points[triangle.i1].x + points[triangle.i2].x;
    const std::int64_t y3 = static_cast<std::int64_t>(points[triangle.i0].y) +
                            points[triangle.i1].y + points[triangle.i2].y;
    bool inside = false;
    for (std::size_t i = 0; i < ring.size(); ++i) {
        const Point& a = points[ring[i]];
        const Point& b = points[ring[(i + 1) % ring.size()]];
        const std::int64_t ay3 = static_cast<std::int64_t>(a.y) * 3;
        const std::int64_t by3 = static_cast<std::int64_t>(b.y) * 3;
        const std::int64_t orientation =
            (static_cast<std::int64_t>(b.x) - a.x) * (y3 - ay3) -
            (static_cast<std::int64_t>(b.y) - a.y) *
                (x3 - static_cast<std::int64_t>(a.x) * 3);
        if ((ay3 <= y3 && y3 < by3 && orientation > 0) ||
            (by3 <= y3 && y3 < ay3 && orientation < 0)) {
            inside = !inside;
        }
    }
    return inside;
}

std::int64_t twice_ring_area(const std::vector<Point>& points,
                             const std::vector<std::uint32_t>& input_ring) {
    std::vector<std::uint32_t> ring = input_ring;
    if (ring.size() > 1 && ring.front() == ring.back()) {
        ring.pop_back();
    }
    std::int64_t area = 0;
    for (std::size_t i = 0; i < ring.size(); ++i) {
        const Point& a = points[ring[i]];
        const Point& b = points[ring[(i + 1) % ring.size()]];
        area += static_cast<std::int64_t>(a.x) * b.y -
                static_cast<std::int64_t>(a.y) * b.x;
    }
    return area < 0 ? -area : area;
}

void require_polygon_boundary_chain(
    const std::vector<Point>& points,
    const std::unordered_map<std::uint64_t, unsigned>& edges,
    std::uint32_t start, std::uint32_t finish, const std::string& label) {
    std::vector<std::vector<std::uint32_t>> adjacency(points.size());
    for (const auto& entry : edges) {
        const std::uint32_t a = static_cast<std::uint32_t>(entry.first >> 32U);
        const std::uint32_t b = static_cast<std::uint32_t>(entry.first);
        if (point_on_segment(points, a, start, finish) &&
            point_on_segment(points, b, start, finish)) {
            adjacency[a].push_back(b);
            adjacency[b].push_back(a);
        }
    }
    std::vector<std::uint32_t> pending = {start};
    std::vector<bool> reached(points.size(), false);
    reached[start] = true;
    while (!pending.empty()) {
        const std::uint32_t vertex = pending.back();
        pending.pop_back();
        for (const std::uint32_t neighbor : adjacency[vertex]) {
            if (!reached[neighbor]) {
                reached[neighbor] = true;
                pending.push_back(neighbor);
            }
        }
    }
    require(reached[finish], label + ": polygon boundary chain is missing");
}

void require_valid_polygon_mesh(
    const std::vector<Point>& points, const std::vector<Triangle>& triangles,
    const std::vector<std::uint32_t>& outer,
    const std::vector<std::vector<std::uint32_t>>& holes,
    const std::string& label) {
    std::unordered_map<std::uint64_t, unsigned> edges;
    edges.reserve(triangles.size() * 2);
    std::int64_t triangle_area = 0;
    for (const Triangle& triangle : triangles) {
        require(triangle.i0 < points.size() && triangle.i1 < points.size() &&
                    triangle.i2 < points.size(),
                label + ": triangle index is outside the input");
        const std::int64_t area =
            static_cast<std::int64_t>(benchmark_support::orient(
                points[triangle.i0], points[triangle.i1], points[triangle.i2]));
        require(area > 0, label + ": triangle is not counterclockwise");
        triangle_area += area;
        require(triangle_centroid_in_ring(points, triangle, outer),
                label + ": triangle lies outside the outer ring");
        for (const std::vector<std::uint32_t>& hole : holes) {
            require(!triangle_centroid_in_ring(points, triangle, hole),
                    label + ": triangle lies inside a hole");
        }
        const std::array<std::uint32_t, 3> vertices = {triangle.i0, triangle.i1,
                                                       triangle.i2};
        for (std::size_t i = 0; i < vertices.size(); ++i) {
            const std::uint64_t key = benchmark_support::edge_key(
                vertices[i], vertices[(i + 1) % vertices.size()]);
            const unsigned count = ++edges[key];
            require(count <= 2, label + ": mesh has a non-manifold edge");
        }
    }

    std::int64_t expected_area = twice_ring_area(points, outer);
    for (const std::vector<std::uint32_t>& hole : holes) {
        expected_area -= twice_ring_area(points, hole);
    }
    require(triangle_area == expected_area,
            label + ": triangle area does not match the polygon domain");

    const auto require_ring = [&](const std::vector<std::uint32_t>& input) {
        std::vector<std::uint32_t> ring = input;
        if (ring.size() > 1 && ring.front() == ring.back()) {
            ring.pop_back();
        }
        for (std::size_t i = 0; i < ring.size(); ++i) {
            require_polygon_boundary_chain(points, edges, ring[i],
                                           ring[(i + 1) % ring.size()], label);
        }
    };
    require_ring(outer);
    for (const std::vector<std::uint32_t>& hole : holes) {
        require_ring(hole);
    }
}

bool segments_properly_intersect(const Point& a, const Point& b, const Point& c,
                                 const Point& d) {
    const auto ab_c = benchmark_support::orient(a, b, c);
    const auto ab_d = benchmark_support::orient(a, b, d);
    const auto cd_a = benchmark_support::orient(c, d, a);
    const auto cd_b = benchmark_support::orient(c, d, b);
    const auto opposite = [](const auto& lhs, const auto& rhs) {
        return (lhs > 0 && rhs < 0) || (lhs < 0 && rhs > 0);
    };
    return opposite(ab_c, ab_d) && opposite(cd_a, cd_b);
}

void require_valid_constrained_mesh(const std::vector<Point>& points,
                                    const std::vector<Triangle>& triangles,
                                    const std::vector<Constraint>& constraints,
                                    const std::string& label) {
    struct Record {
        std::uint32_t a = 0;
        std::uint32_t b = 0;
        std::uint32_t opposite = 0;
        std::uint32_t neighbor_opposite = 0;
        unsigned count = 0;
    };
    std::unordered_map<std::uint64_t, Record> edges;
    edges.reserve(triangles.size() * 2);
    std::vector<bool> used(points.size(), false);
    const auto add_edge = [&](std::uint32_t a, std::uint32_t b,
                              std::uint32_t opposite) {
        const std::uint64_t key = benchmark_support::edge_key(a, b);
        auto [iterator, inserted] =
            edges.emplace(key, Record{a, b, opposite, 0, 1});
        if (!inserted) {
            require(iterator->second.count == 1,
                    label + ": mesh contains a non-manifold edge");
            iterator->second.neighbor_opposite = opposite;
            iterator->second.count = 2;
        }
    };
    for (const Triangle& triangle : triangles) {
        require(triangle.i0 < points.size() && triangle.i1 < points.size() &&
                    triangle.i2 < points.size(),
                label + ": triangle index is outside the input");
        require(
            benchmark_support::orient(points[triangle.i0], points[triangle.i1],
                                      points[triangle.i2]) > 0,
            label + ": triangle is not counterclockwise");
        used[triangle.i0] = true;
        used[triangle.i1] = true;
        used[triangle.i2] = true;
        add_edge(triangle.i0, triangle.i1, triangle.i2);
        add_edge(triangle.i1, triangle.i2, triangle.i0);
        add_edge(triangle.i2, triangle.i0, triangle.i1);
    }
    require(std::find(used.begin(), used.end(), false) == used.end(),
            label + ": mesh does not reference every input point");

    std::unordered_set<std::uint64_t> constrained_edges;
    for (const Constraint constraint : constraints) {
        require(constraint.i0 < points.size() && constraint.i1 < points.size(),
                label + ": test constraint endpoint is invalid");
        std::vector<std::vector<std::uint32_t>> adjacency(points.size());
        for (const auto& entry : edges) {
            const Record& edge = entry.second;
            if (point_on_segment(points, edge.a, constraint.i0,
                                 constraint.i1) &&
                point_on_segment(points, edge.b, constraint.i0,
                                 constraint.i1)) {
                adjacency[edge.a].push_back(edge.b);
                adjacency[edge.b].push_back(edge.a);
                constrained_edges.insert(entry.first);
            } else {
                require(!segments_properly_intersect(
                            points[constraint.i0], points[constraint.i1],
                            points[edge.a], points[edge.b]),
                        label + ": mesh edge crosses a constraint");
            }
        }
        std::vector<std::uint32_t> pending = {constraint.i0};
        std::vector<bool> reached(points.size(), false);
        reached[constraint.i0] = true;
        while (!pending.empty()) {
            const std::uint32_t vertex = pending.back();
            pending.pop_back();
            for (const std::uint32_t neighbor : adjacency[vertex]) {
                if (!reached[neighbor]) {
                    reached[neighbor] = true;
                    pending.push_back(neighbor);
                }
            }
        }
        require(reached[constraint.i1],
                label + ": constraint is not represented by a mesh-edge chain");
    }

    for (const auto& entry : edges) {
        const Record& edge = entry.second;
        if (edge.count != 2 || constrained_edges.count(entry.first) != 0) {
            continue;
        }
        require(!benchmark_support::inside_circumcircle(
                    points[edge.a], points[edge.b], points[edge.opposite],
                    points[edge.neighbor_opposite]),
                label + ": unconstrained edge is locally illegal");
    }
}

void require_exported_adjacency(const TriangulationResult& result,
                                const std::string& label) {
    // Reconstruct adjacency independently of the internal dart map. This
    // includes clipped boundaries and holes, whose opposite must be -1.
    std::vector<std::int64_t> expected(result.triangles.size() * 3, -1);
    std::unordered_map<std::uint64_t, std::size_t> first_edges;
    for (std::size_t edge = 0; edge < expected.size(); ++edge) {
        const Triangle& triangle = result.triangles[edge / 3];
        const std::size_t local = edge % 3;
        const std::uint64_t key = benchmark_support::edge_key(
            triangle_vertex(triangle, local),
            triangle_vertex(triangle, (local + 1) % 3));
        const auto inserted = first_edges.emplace(key, edge);
        if (!inserted.second) {
            const std::size_t opposite = inserted.first->second;
            expected[edge] = static_cast<std::int64_t>(opposite);
            expected[opposite] = static_cast<std::int64_t>(edge);
        }
    }
    require(result.halfedges == expected,
            label + ": incorrect halfedge adjacency");
}

void require_full_topology(const std::vector<Point>& points,
                           const TriangulationResult& result,
                           const std::string& label) {
    const std::size_t edge_count = result.triangles.size() * 3;
    require(result.halfedges.size() == edge_count,
            label + ": halfedge count does not match triangles");

    std::unordered_map<std::uint32_t, std::uint32_t> boundary;
    for (std::size_t edge = 0; edge < edge_count; ++edge) {
        const Triangle& triangle = result.triangles[edge / 3];
        const std::size_t local = edge % 3;
        const std::uint32_t a = triangle_vertex(triangle, local);
        const std::uint32_t b = triangle_vertex(triangle, (local + 1) % 3);
        const std::int64_t opposite = result.halfedges[edge];
        if (opposite == -1) {
            require(boundary.emplace(a, b).second,
                    label + ": boundary branches at a hull vertex");
            continue;
        }
        require(
            opposite >= 0 && static_cast<std::uint64_t>(opposite) < edge_count,
            label + ": halfedge points outside the flattened edge array");
        const std::size_t opposite_edge = static_cast<std::size_t>(opposite);
        require(
            result.halfedges[opposite_edge] == static_cast<std::int64_t>(edge),
            label + ": halfedge pairing is not reciprocal");
        const Triangle& neighbor = result.triangles[opposite_edge / 3];
        const std::size_t neighbor_local = opposite_edge % 3;
        require(a == triangle_vertex(neighbor, (neighbor_local + 1) % 3) &&
                    b == triangle_vertex(neighbor, neighbor_local),
                label + ": paired halfedges do not reverse endpoints");
    }

    require(result.hull.size() == boundary.size(),
            label + ": hull length differs from boundary edge count");
    require(!result.hull.empty(), label + ": nonempty mesh has no hull");
    require(result.hull.front() ==
                *std::min_element(result.hull.begin(), result.hull.end()),
            label + ": hull is not rotated to its lowest input index");
    long double twice_area = 0.0L;
    for (std::size_t i = 0; i < result.hull.size(); ++i) {
        const std::uint32_t a = result.hull[i];
        const std::uint32_t b = result.hull[(i + 1) % result.hull.size()];
        require(a < points.size() && b < points.size(),
                label + ": hull index is outside the input");
        const auto iterator = boundary.find(a);
        require(iterator != boundary.end() && iterator->second == b,
                label + ": hull order does not follow boundary halfedges");
        twice_area += static_cast<long double>(points[a].x) * points[b].y -
                      static_cast<long double>(points[a].y) * points[b].x;
    }
    require(twice_area > 0.0L, label + ": hull is not counterclockwise");
}

std::vector<Point> quantize_from_report(const std::vector<FloatPoint>& points,
                                        const QuantizationReport& report) {
    std::vector<Point> quantized;
    quantized.reserve(points.size());
    for (const FloatPoint& point : points) {
        quantized.push_back({
            static_cast<std::int32_t>(
                std::llround((static_cast<double>(point.x) - report.origin_x) *
                             report.scale)),
            static_cast<std::int32_t>(
                std::llround((static_cast<double>(point.y) - report.origin_y) *
                             report.scale)),
        });
    }
    return quantized;
}

#if defined(__SIZEOF_INT128__)
std::pair<std::uint64_t, std::uint64_t> coordinate_spans(
    const std::vector<Point>& points) {
    std::int32_t min_x = points.front().x;
    std::int32_t max_x = min_x;
    std::int32_t min_y = points.front().y;
    std::int32_t max_y = min_y;
    for (const Point& point : points) {
        min_x = std::min(min_x, point.x);
        max_x = std::max(max_x, point.x);
        min_y = std::min(min_y, point.y);
        max_y = std::max(max_y, point.y);
    }
    return {
        static_cast<std::uint64_t>(static_cast<std::int64_t>(max_x) - min_x),
        static_cast<std::uint64_t>(static_cast<std::int64_t>(max_y) - min_y),
    };
}
#endif

void test_merged_hull_extrema() {
    Triangulator triangulator;
    const auto check = [&](const std::vector<Point>& source, bool collinear) {
        for (unsigned order = 0; order < 3; ++order) {
            std::vector<Point> points = source;
            if (order == 1) {
                std::reverse(points.begin(), points.end());
            } else if (order == 2) {
                std::mt19937 random(0x32a11cU);
                std::shuffle(points.begin(), points.end(), random);
            }
            if (order != 0) {
                // Small spans remain portable even without int128 predicates.
                for (Point& point : points) {
                    point.x += std::numeric_limits<std::int32_t>::max() - 4096;
                    point.y += std::numeric_limits<std::int32_t>::min() + 4096;
                }
            }
            for (const std::size_t threads : {std::size_t{1}, std::size_t{8}}) {
                const std::string label =
                    "merged hull extrema n=" + std::to_string(points.size()) +
                    " order=" + std::to_string(order) +
                    " threads=" + std::to_string(threads);
                configure(triangulator, threads, ResultDetail::Full);
                triangulator.set_points(points);
                const TriangulationResult result = triangulator.triangulate();
                if (points.size() >= 50000) {
                    require(
                        result.report.actual_thread_count == threads,
                        label + ": expected execution path was not exercised");
                }
                if (collinear) {
                    require(
                        result.triangles.empty() && result.halfedges.empty(),
                        label + ": collinear input produced faces");
                    const auto endpoints = std::minmax_element(
                        points.begin(), points.end(),
                        [](const Point& a, const Point& b) {
                            return a.x < b.x || (a.x == b.x && a.y < b.y);
                        });
                    std::vector<std::uint32_t> expected = {
                        static_cast<std::uint32_t>(endpoints.first -
                                                   points.begin()),
                        static_cast<std::uint32_t>(endpoints.second -
                                                   points.begin())};
                    require(result.hull == expected,
                            label + ": incorrect endpoints");
                } else {
                    require_valid_mesh(points, result.triangles, label.c_str());
                    require_exported_adjacency(result, label);
                    auto expected =
                        benchmark_support::convex_hull_indices(points);
                    std::rotate(
                        expected.begin(),
                        std::min_element(expected.begin(), expected.end()),
                        expected.end());
                    require(result.hull == expected,
                            label + ": incorrect hull");
                }
                require(result.representatives.size() == points.size(),
                        label + ": incorrect representative count");
                for (std::size_t i = 0; i < points.size(); ++i) {
                    require(result.representatives[i] == i,
                            label + ": distinct point lost its representative");
                }
            }
        }
    };

    // Separated rows/columns give tied extrema and collinear child hulls for
    // each split axis; the square grid exercises the parallel merge levels.
    for (const auto& dimensions :
         std::array<std::pair<std::int32_t, std::int32_t>, 3>{
             {{17, 3}, {3, 17}, {256, 256}}}) {
        std::vector<Point> points;
        points.reserve(
            static_cast<std::size_t>(dimensions.first * dimensions.second));
        for (std::int32_t y = 0; y < dimensions.second; ++y) {
            for (std::int32_t x = 0; x < dimensions.first; ++x) {
                points.push_back({x * (dimensions.first == 3 ? 1000 : 1),
                                  y * (dimensions.second == 3 ? 1000 : 1)});
            }
        }
        check(points, false);
    }
    // In fully collinear merges, the first and last tangent are one edge pair.
    for (unsigned direction = 0; direction < 4; ++direction) {
        std::vector<Point> points;
        for (std::int32_t i = 0; i < 33; ++i) {
            points.push_back({direction == 1 ? 0 : i,
                              direction == 0 ? 0 : (direction == 3 ? -i : i)});
        }
        check(points, true);
    }
}

void test_predicate_selection() {
    const auto expect = [](std::uint64_t x_span, std::uint64_t y_span,
                           PredicateWidth expected, const char* label) {
        require(detail::predicate_width_for_spans(x_span, y_span) == expected,
                std::string("predicate-width selector failed for ") + label);
    };

    expect(29609, 29609, PredicateWidth::Int64, "int64 square boundary");
    expect(50000, 10000, PredicateWidth::Int64, "thin int64 domain");
#if defined(__SIZEOF_INT128__)
    expect(29610, 29610, PredicateWidth::Int128, "first wider square");
    expect(100000, 100000, PredicateWidth::Int128, "100k square");
    expect(1940470527, 1940470527, PredicateWidth::Int128,
           "int128 square boundary");
    expect(1940470528, 1940470528, PredicateWidth::Unsupported,
           "first unsupported square");
    expect(std::numeric_limits<std::uint32_t>::max(),
           std::numeric_limits<std::uint32_t>::max(),
           PredicateWidth::Unsupported, "full int32 square");
    require(detail::int64_wide_intermediates_for_spans(100000, 100000),
            "100k mixed-width selector failed");
    require(!detail::int64_wide_intermediates_for_spans(1940470527, 1940470527),
            "large int128 selector unexpectedly chose int64 intermediates");
#else
    expect(29610, 29610, PredicateWidth::Unsupported, "unsupported square");
#endif
}

void test_deterministic_cases() {
    constexpr std::array<std::size_t, 16> sizes = {
        3,   4,    5,    15,   16,   17,    127,   998,
        999, 1000, 1001, 9998, 9999, 10000, 10001, 50000,
    };
    constexpr std::array<Dataset, 3> datasets = {
        Dataset::Uniform,
        Dataset::Clustered,
        Dataset::Diagonal,
    };

    Triangulator serial;
    configure(serial, 1);
    Triangulator parallel;
    configure(parallel, 2);
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        const Dataset dataset = datasets[i % datasets.size()];
        const std::vector<Point> points = benchmark_support::generate_points(
            dataset, sizes[i], 0x1000ULL + i, 20000);
        const std::vector<Triangle> candidate =
            triangulate_points(serial, points);
        require_valid_mesh(points, candidate, "serial deterministic case");

        if (sizes[i] >= 50000) {
            const std::vector<Triangle> parallel_candidate =
                triangulate_points(parallel, points);
            require_valid_mesh(points, parallel_candidate,
                               "parallel deterministic case");
            require(
                benchmark_support::meshes_equal(candidate, parallel_candidate),
                "serial and parallel triangle sets differ");
        }
    }
}

void test_full_integer_result() {
    const std::vector<Point> points = {
        {0, 0}, {10, 0}, {0, 0}, {10, 10}, {0, 10}, {5, 5}, {5, 5},
    };
    const std::vector<std::uint32_t> expected_representatives = {
        0, 1, 0, 3, 4, 5, 5,
    };

    Triangulator triangulator;
    configure(triangulator, 4);
    const TriangulationResult result =
        triangulate_full(triangulator, points, 4);
    require(!result.triangles.empty(), "full integer result is empty");
    require(result.representatives == expected_representatives,
            "full integer representative mapping is incorrect");
    require(result.report.predicate_width == PredicateWidth::Int64,
            "full integer result reported the wrong predicate width");
    require(result.report.actual_thread_count == 1,
            "small full integer result did not report serial execution");
    require(result.report.input_points == points.size() &&
                result.report.unique_points == 5 &&
                result.report.collapsed_points == 2,
            "full integer result report is incorrect");
    require_full_topology(points, result, "full integer result");

    const std::vector<Triangle> triangle_only =
        triangulate_points(triangulator, points);
    require(benchmark_support::meshes_equal(result.triangles, triangle_only),
            "full and triangle-only integer APIs differ");

    const std::vector<Point> collinear = {
        {3, 7},
        {-4, 7},
        {9, 7},
        {0, 7},
    };
    const TriangulationResult collinear_result =
        triangulate_full(triangulator, collinear);
    require(collinear_result.triangles.empty() &&
                collinear_result.halfedges.empty(),
            "collinear full result contains faces or halfedges");
    require(collinear_result.hull == std::vector<std::uint32_t>({1, 2}),
            "collinear full result does not contain its endpoints");
}

void test_explicit_quantization() {
    const std::vector<FloatPoint> points = {
        {0.125F, 0.25F}, {5.5F, 0.1F},  {6.0F, 4.5F},
        {-1.0F, 5.0F},   {2.75F, 2.0F}, {4.125F, 3.25F},
    };
    const std::vector<FloatPoint> original = points;

    Triangulator triangulator;
    const QuantizedTriangulationResult result =
        quantize_and_triangulate_full(triangulator, points);
    const QuantizationReport& report = result.quantization;
    const std::vector<Triangle>& vector_mesh = result.triangles;
    require(!vector_mesh.empty(), "float input produced no triangles");
    require(report.scale > 0.0, "float quantization scale is not positive");
    require(report.grid_step > 0.0, "float grid step is not positive");
    require(std::abs(report.scale * report.grid_step - 1.0) < 1e-12,
            "float grid step is not the inverse scale");
    require(report.max_coordinate_error <= report.grid_step * 0.500001,
            "reported float quantization error exceeds half a grid step");
    require(
        report.unique_points == points.size() && report.collapsed_points == 0,
        "distinct float input unexpectedly collapsed");
    for (std::size_t i = 0; i < points.size(); ++i) {
        require(points[i].x == original[i].x && points[i].y == original[i].y,
                "float input coordinates were modified");
    }

    const std::vector<Point> quantized = quantize_from_report(points, report);
    const std::vector<Triangle> integer_mesh =
        triangulate_points(triangulator, quantized);
    require(
        benchmark_support::meshes_equal(vector_mesh, integer_mesh),
        "quantized triangulation differs from its reported integer mapping");

    const std::vector<Triangle> triangle_only_mesh =
        quantize_and_triangulate(triangulator, points);
    require(benchmark_support::meshes_equal(vector_mesh, triangle_only_mesh),
            "full and triangle-only quantized triangulations differ");
}

void test_quantization_options() {
    const std::vector<FloatPoint> points = {
        {0.125F, 0.125F}, {2.125F, 0.125F}, {2.125F, 2.125F},
        {0.125F, 2.125F}, {1.125F, 0.875F},
    };
    QuantizationOptions grid_options;
    grid_options.mode = QuantizationMode::GridStep;
    grid_options.grid_step = 0.25;

    Triangulator triangulator;
    const QuantizedTriangulationResult grid_result =
        quantize_and_triangulate_full(triangulator, points, grid_options);
    require(grid_result.quantization.origin_x == 0.125 &&
                grid_result.quantization.origin_y == 0.125 &&
                grid_result.quantization.scale == 4.0 &&
                grid_result.quantization.grid_step == 0.25,
            "grid-step quantization report is incorrect");
    const std::vector<Point> grid_points =
        quantize_from_report(points, grid_result.quantization);
    require(benchmark_support::meshes_equal(
                grid_result.triangles,
                triangulate_points(triangulator, grid_points)),
            "grid-step float mesh differs from its integer mapping");

    QuantizationOptions fixed_options;
    fixed_options.mode = QuantizationMode::FixedScale;
    fixed_options.origin_x = -10.0;
    fixed_options.origin_y = -20.0;
    fixed_options.scale = 8.0;
    const QuantizedTriangulationResult fixed_result =
        quantize_and_triangulate_full(triangulator, points, fixed_options);
    require(fixed_result.quantization.origin_x == -10.0 &&
                fixed_result.quantization.origin_y == -20.0 &&
                fixed_result.quantization.scale == 8.0,
            "fixed quantization report is incorrect");
    require(benchmark_support::meshes_equal(
                fixed_result.triangles,
                triangulate_points(
                    triangulator,
                    quantize_from_report(points, fixed_result.quantization))),
            "fixed-scale float mesh differs from its integer mapping");

    QuantizationOptions strict_error = grid_options;
    strict_error.max_coordinate_error = 0.05;
    const std::vector<FloatPoint> inexact = {
        {0.0F, 0.0F},
        {2.0F, 0.0F},
        {0.0F, 2.0F},
        {0.12F, 0.12F},
    };
    require_invalid(
        [&] { quantize_and_triangulate(triangulator, inexact, strict_error); },
        "requested maximum quantization error");

    QuantizationOptions reject_collisions;
    reject_collisions.mode = QuantizationMode::GridStep;
    reject_collisions.grid_step = 1.0;
    reject_collisions.collision_policy = QuantizationCollisionPolicy::Reject;
    const std::vector<FloatPoint> colliding = {
        {0.0F, 0.0F},
        {0.2F, 0.2F},
        {2.0F, 0.0F},
        {0.0F, 2.0F},
    };
    require_invalid(
        [&] {
            quantize_and_triangulate(triangulator, colliding,
                                     reject_collisions);
        },
        "rejected quantization collision");
}

void test_quantization_collisions() {
    const float maximum = std::numeric_limits<float>::max();
    const std::vector<FloatPoint> points = {
        {-maximum, -maximum}, {maximum, -maximum}, {maximum, maximum},
        {-maximum, maximum},  {0.0F, 0.0F},        {1.0F, 1.0F},
    };

    Triangulator triangulator;
    const QuantizedTriangulationResult result =
        quantize_and_triangulate_full(triangulator, points);
    const QuantizationReport& report = result.quantization;
    const std::vector<Triangle>& candidate = result.triangles;
    require(report.unique_points == 5 && report.collapsed_points == 1,
            "full-range float collision was not reported");
    for (const Triangle& triangle : candidate) {
        require(triangle.i0 != 5 && triangle.i1 != 5 && triangle.i2 != 5,
                "quantized duplicate did not retain its lowest input index");
    }

    const std::vector<Point> quantized = quantize_from_report(points, report);
    const std::vector<Triangle> expected =
        triangulate_points(triangulator, quantized);
    require(benchmark_support::meshes_equal(candidate, expected),
            "full-range float mesh differs from integer quantization");
}

void test_quantized_full_result() {
    const float maximum = std::numeric_limits<float>::max();
    const std::vector<FloatPoint> points = {
        {-maximum, -maximum}, {maximum, -maximum}, {maximum, maximum},
        {-maximum, maximum},  {0.0F, 0.0F},        {1.0F, 1.0F},
    };
    const std::vector<std::uint32_t> expected_representatives = {
        0, 1, 2, 3, 4, 4,
    };

    Triangulator triangulator;
    const QuantizedTriangulationResult result =
        quantize_and_triangulate_full(triangulator, points);
    require(result.quantization.unique_points == 5 &&
                result.quantization.collapsed_points == 1,
            "full float result has incorrect quantization counts");
    require(result.representatives == expected_representatives,
            "full float representative mapping is incorrect");
    require(result.report.predicate_width != PredicateWidth::Unsupported,
            "full float result reported unsupported predicates");
    const std::vector<Point> quantized =
        quantize_from_report(points, result.quantization);
    require_full_topology(quantized, result, "full float result");

    const std::vector<Triangle> triangle_only =
        quantize_and_triangulate(triangulator, points);
    require(benchmark_support::meshes_equal(result.triangles, triangle_only),
            "full and triangle-only quantized triangulations differ");
}

void test_quantized_parallel() {
    const std::vector<Point> integer_points =
        benchmark_support::generate_points(Dataset::Uniform, 60000, 0xf10a7ULL,
                                           20000);
    std::vector<FloatPoint> points;
    points.reserve(integer_points.size());
    for (const Point& point : integer_points) {
        points.push_back({
            static_cast<float>(point.x) * 0.25F + 0.125F,
            static_cast<float>(point.y) * 0.25F - 0.375F,
        });
    }

    Triangulator serial;
    configure(serial, 1);
    Triangulator parallel;
    configure(parallel, 2);
    const std::vector<Triangle> serial_mesh =
        quantize_and_triangulate(serial, points);
    const std::vector<Triangle> parallel_mesh =
        quantize_and_triangulate(parallel, points);
    require(benchmark_support::meshes_equal(serial_mesh, parallel_mesh),
            "serial and parallel float triangle sets differ");

    const QuantizedTriangulationResult full =
        quantize_and_triangulate_full(parallel, points, {}, 2);
    require(benchmark_support::meshes_equal(serial_mesh, full.triangles),
            "parallel full float triangle set differs");
    require(full.quantization.unique_points == points.size() &&
                full.quantization.collapsed_points == 0,
            "parallel float quantization unexpectedly collapsed points");
    require(full.report.actual_thread_count == 2,
            "parallel full result reported the wrong actual thread count");
    require(full.representatives.size() == points.size(),
            "parallel full result omitted representative entries");
    for (std::size_t i = 0; i < full.representatives.size(); ++i) {
        require(full.representatives[i] == i,
                "parallel full result changed a unique representative");
    }
    require_full_topology(quantize_from_report(points, full.quantization), full,
                          "parallel full float result");
}

void test_quantized_collinear_input() {
    Triangulator triangulator;
    const std::vector<FloatPoint> points = {
        {-4.5F, 7.25F}, {-1.5F, 7.25F}, {0.0F, 7.25F},
        {3.0F, 7.25F},  {9.0F, 7.25F},
    };
    require(quantize_and_triangulate(triangulator, points).empty(),
            "axis-aligned collinear float input produced a triangle");
}

void test_duplicates() {
    const std::vector<Point> unique = {
        {0, 0}, {10, 0}, {0, 10}, {10, 10}, {4, 3},
    };
    const std::array<std::uint32_t, 5> representative = {0, 1, 3, 4, 6};
    const std::vector<Point> duplicated = {
        unique[0], unique[1], unique[0], unique[2],
        unique[3], unique[1], unique[4], unique[4],
    };

    Triangulator triangulator;
    std::vector<Triangle> expected = triangulate_points(triangulator, unique);
    for (Triangle& triangle : expected) {
        triangle.i0 = representative[triangle.i0];
        triangle.i1 = representative[triangle.i1];
        triangle.i2 = representative[triangle.i2];
    }

    const std::vector<Triangle> candidate =
        triangulate_points(triangulator, duplicated);
    require(benchmark_support::meshes_equal(expected, candidate),
            "duplicate compaction changed the triangle set or representatives");
}

void test_morton_key_ranges_and_reuse() {
    struct RangeCase {
        Point extreme;
        const char* label;
    };
    // With a minimum coordinate of (0, 0), these extrema reach the
    // radix-pass and digit-width boundaries exactly, without duplicating
    // Morton encoding in the test. Alternate large and small ranges to
    // exercise retained scratch buffers and both result-buffer parities.
    const std::array<RangeCase, 10> cases = {{
        {{0, 65535}, "full-width Morton key"},
        {{31, 31}, "Morton key 2^10 - 1"},
        {{1024, 0}, "Morton key 2^20"},
        {{32, 0}, "Morton key 2^10"},
        {{63, 31}, "Morton key 2^11 - 1"},
        {{2048, 0}, "Morton key 2^22"},
        {{0, 32}, "Morton key 2^11"},
        {{2047, 2047}, "Morton key 2^22 - 1"},
        {{1023, 1023}, "Morton key 2^20 - 1"},
        {{31, 31}, "repeated narrow Morton range"},
    }};
    Triangulator reused;
    for (const RangeCase& test : cases) {
        std::vector<Point> unique = {{0, 0}, test.extreme};
        for (const Point& point : benchmark_support::generate_points(
                 Dataset::Uniform, 96, 0x11a2210ULL, 24)) {
            if (point.x != 0 || point.y != 0) {
                unique.push_back(point);
            }
        }
        Triangulator fresh;
        const TriangulationResult reference = triangulate_full(fresh, unique);
        require_valid_mesh(unique, reference.triangles, test.label);

        // Translation crosses zero on both axes while preserving the
        // geometry, normalized Morton keys, and original input indices.
        std::vector<Point> shifted = unique;
        for (Point& point : shifted) {
            point.x -= 13;
            point.y -= 7;
        }
        const TriangulationResult translated =
            triangulate_full(reused, shifted);
        const std::string label = test.label;
        require(benchmark_support::meshes_equal(reference.triangles,
                                                translated.triangles),
                label + ": signed translation or instance reuse changed mesh");
        require_full_topology(shifted, translated, label);

        std::vector<Point> duplicated;
        std::vector<std::uint32_t> first_indices;
        std::vector<std::uint32_t> expected_representatives;
        for (std::size_t i = 0; i < shifted.size(); ++i) {
            first_indices.push_back(
                static_cast<std::uint32_t>(duplicated.size()));
            duplicated.push_back(shifted[i]);
            expected_representatives.push_back(first_indices.back());
            if (i % 3 == 0) {
                duplicated.push_back(shifted[i / 2]);
                expected_representatives.push_back(first_indices[i / 2]);
            }
        }
        for (std::size_t i = shifted.size(); i > 0; --i) {
            duplicated.push_back(shifted[i - 1]);
            expected_representatives.push_back(first_indices[i - 1]);
        }

        std::vector<Triangle> expected = reference.triangles;
        for (Triangle& triangle : expected) {
            triangle.i0 = first_indices[triangle.i0];
            triangle.i1 = first_indices[triangle.i1];
            triangle.i2 = first_indices[triangle.i2];
        }
        const TriangulationResult result = triangulate_full(reused, duplicated);
        require(benchmark_support::meshes_equal(expected, result.triangles),
                label + ": duplicate compaction changed the mesh");
        require(result.representatives == expected_representatives,
                label + ": duplicates did not retain their lowest input index");
        require(result.report.unique_points == unique.size() &&
                    result.report.collapsed_points ==
                        duplicated.size() - unique.size(),
                label + ": incorrect duplicate counts");
        require_full_topology(duplicated, result, label);
    }
}

void test_collinear_input() {
    Triangulator triangulator;
    const std::vector<Triangle> horizontal = triangulate_points(
        triangulator, {{-4, 7}, {-1, 7}, {0, 7}, {3, 7}, {9, 7}});
    require(horizontal.empty(), "collinear input produced a triangle");

    const std::vector<Triangle> diagonal = triangulate_points(
        triangulator, {{-4, -7}, {-1, -1}, {0, 1}, {3, 7}, {9, 19}});
    require(diagonal.empty(), "diagonal collinear input produced a triangle");
}

void test_wide_predicates() {
#if defined(__SIZEOF_INT128__)
    constexpr std::array<Dataset, 3> datasets = {
        Dataset::Uniform,
        Dataset::Clustered,
        Dataset::Diagonal,
    };
    Triangulator serial;
    configure(serial, 1);
    for (std::size_t i = 0; i < datasets.size(); ++i) {
        const std::vector<Point> points = benchmark_support::generate_points(
            datasets[i], 10000, 0x9000ULL + i, 100000);
        const auto [x_span, y_span] = coordinate_spans(points);
        require(detail::predicate_width_for_spans(x_span, y_span) ==
                    PredicateWidth::Int128,
                "wide-domain input did not select int128 predicates");
        const std::vector<Triangle> candidate =
            triangulate_points(serial, points);
        require_valid_mesh(points, candidate, "wide-predicate case");
    }

    const std::vector<Point> parallel_points =
        benchmark_support::generate_points(Dataset::Uniform, 60000, 0xfeedULL,
                                           100000);
    const std::vector<Triangle> serial_mesh =
        triangulate_points(serial, parallel_points);
    Triangulator parallel;
    configure(parallel, 2);
    const std::vector<Triangle> parallel_mesh =
        triangulate_points(parallel, parallel_points);
    require(benchmark_support::meshes_equal(serial_mesh, parallel_mesh),
            "wide serial and parallel triangle sets differ");
    require_valid_mesh(parallel_points, parallel_mesh, "wide parallel case");

    const std::vector<Point> extreme_strip = {
        {std::numeric_limits<std::int32_t>::min(), 0},
        {std::numeric_limits<std::int32_t>::max(), 0},
        {std::numeric_limits<std::int32_t>::min(), 1},
        {std::numeric_limits<std::int32_t>::max(), 1},
    };
    const std::vector<Triangle> strip_mesh =
        triangulate_points(serial, extreme_strip);
    require(detail::predicate_width_for_spans(
                std::numeric_limits<std::uint32_t>::max(), 1) ==
                PredicateWidth::Int128,
            "full-width thin domain did not select int128 predicates");
    require(!detail::int64_wide_intermediates_for_spans(
                std::numeric_limits<std::uint32_t>::max(), 1),
            "full-width thin domain selected mixed-width intermediates");
    require_valid_mesh(extreme_strip, strip_mesh, "full-width thin domain");
#endif
}

void test_single_constraint_recovery() {
    const std::vector<Point> points = {
        {0, 0},
        {100, 0},
        {100, 100},
        {0, 100},
    };
    Triangulator triangulator;
    const std::vector<Triangle> unconstrained =
        triangulate_points(triangulator, points);
    const Constraint missing = mesh_has_edge(unconstrained, 0, 2)
                                   ? Constraint{1, 3}
                                   : Constraint{0, 2};
    const std::vector<Triangle> constrained =
        triangulate_constrained(triangulator, points, {missing});
    require_valid_constrained_mesh(points, constrained, {missing},
                                   "single constraint recovery");
    require(mesh_has_edge(constrained, missing.i0, missing.i1),
            "single constraint was not recovered");
}

void test_constrained_random_cases() {
    for (std::uint64_t seed = 0; seed < 300; ++seed) {
        const std::size_t point_count = 20 + seed % 80;
        const std::vector<Point> points = benchmark_support::generate_points(
            Dataset::Uniform, point_count, 0xCD7000ULL + seed, 2000);
        const Constraint constraint = {
            static_cast<std::uint32_t>(seed % point_count),
            static_cast<std::uint32_t>((seed * 17 + point_count / 2) %
                                       point_count),
        };
        if (constraint.i0 == constraint.i1) {
            continue;
        }
        Triangulator triangulator;
        configure(triangulator, seed % 2 == 0 ? 1 : 2);
        const std::vector<Triangle> triangles =
            triangulate_constrained(triangulator, points, {constraint});
        require_valid_constrained_mesh(points, triangles, {constraint},
                                       "random single-constraint case");
    }
}

void test_multiple_constraints() {
    const std::vector<Point> points = benchmark_support::generate_points(
        Dataset::Uniform, 80, 0xC07A1AULL, 5000);
    std::vector<Constraint> constraints;
    for (std::uint32_t vertex = 1; vertex < 16; ++vertex) {
        constraints.push_back({0, vertex});
    }
    constraints.push_back(constraints[3]);
    constraints.push_back({constraints[5].i1, constraints[5].i0});

    Triangulator triangulator;
    const std::vector<Triangle> triangles =
        triangulate_constrained(triangulator, points, constraints);
    require_valid_constrained_mesh(points, triangles, constraints,
                                   "multiple constraints");
}

void test_collinear_constraint_chain() {
    const std::vector<Point> points = {
        {0, 0}, {10, 0}, {20, 0}, {30, 0}, {0, 20}, {30, 20}, {15, 10},
    };
    const std::vector<Constraint> constraints = {
        {0, 3},
        {1, 2},
        {3, 0},
    };
    Triangulator triangulator;
    const std::vector<Triangle> triangles =
        triangulate_constrained(triangulator, points, constraints);
    require_valid_constrained_mesh(points, triangles, constraints,
                                   "collinear constraint chain");
    require(mesh_has_edge(triangles, 0, 1), "constraint chain misses 0-1");
    require(mesh_has_edge(triangles, 1, 2), "constraint chain misses 1-2");
    require(mesh_has_edge(triangles, 2, 3), "constraint chain misses 2-3");
}

void test_constraint_cycle() {
    constexpr std::size_t ring_size = 24;
    constexpr double pi = 3.14159265358979323846;
    std::vector<Point> points;
    points.reserve(ring_size + 100);
    for (std::size_t i = 0; i < ring_size; ++i) {
        const double angle =
            2.0 * pi * static_cast<double>(i) / static_cast<double>(ring_size);
        const double radius = i % 2 == 0 ? 900.0 : 450.0;
        points.push_back({
            static_cast<std::int32_t>(std::llround(radius * std::cos(angle))),
            static_cast<std::int32_t>(std::llround(radius * std::sin(angle))),
        });
    }
    std::vector<Point> background = benchmark_support::generate_points(
        Dataset::Uniform, 100, 0xC1C1EULL, 1800);
    for (Point& point : background) {
        point.x -= 900;
        point.y -= 900;
    }
    points.insert(points.end(), background.begin(), background.end());

    std::vector<Constraint> constraints;
    constraints.reserve(ring_size);
    for (std::uint32_t i = 0; i < ring_size; ++i) {
        constraints.push_back({
            i,
            static_cast<std::uint32_t>((i + 1) % ring_size),
        });
    }
    Triangulator triangulator;
    const std::vector<Triangle> triangles =
        triangulate_constrained(triangulator, points, constraints);
    require_valid_constrained_mesh(points, triangles, constraints,
                                   "nonconvex constraint cycle");
}

void test_constraint_split_at_unconnected_site() {
    const std::vector<Point> points = {
        {0, 0},   {10, 0},   {20, 0},   {5, 1},   {5, -1},  {15, 1},
        {15, -1}, {-5, -10}, {25, -10}, {25, 10}, {-5, 10},
    };
    Triangulator triangulator;
    const std::vector<Triangle> ordinary =
        triangulate_points(triangulator, points);
    require(!mesh_has_edge(ordinary, 0, 1) && !mesh_has_edge(ordinary, 1, 2),
            "split-site fixture unexpectedly starts with constraint subedges");

    const std::vector<Constraint> constraints = {{0, 2}};
    const std::vector<Triangle> constrained =
        triangulate_constrained(triangulator, points, constraints);
    require_valid_constrained_mesh(
        points, constrained, constraints,
        "constraint split at an initially unconnected site");
    require(mesh_has_edge(constrained, 0, 1), "split recovery misses 0-1");
    require(mesh_has_edge(constrained, 1, 2), "split recovery misses 1-2");
}

void test_constraints_meet_at_existing_site() {
    const std::vector<Point> points = {
        {-20, 0},   {20, 0},   {0, -20}, {0, 20},   {0, 0},
        {-30, -30}, {30, -30}, {30, 30}, {-30, 30},
    };
    const std::vector<Constraint> constraints = {{0, 1}, {2, 3}};
    Triangulator triangulator;
    const std::vector<Triangle> triangles =
        triangulate_constrained(triangulator, points, constraints);
    require_valid_constrained_mesh(points, triangles, constraints,
                                   "constraints meeting at an existing site");
    require(mesh_has_edge(triangles, 0, 4), "horizontal chain misses 0-4");
    require(mesh_has_edge(triangles, 4, 1), "horizontal chain misses 4-1");
    require(mesh_has_edge(triangles, 2, 4), "vertical chain misses 2-4");
    require(mesh_has_edge(triangles, 4, 3), "vertical chain misses 4-3");
}

void test_constrained_duplicates_and_empty_input() {
    const std::vector<Point> unique = {
        {0, 0}, {100, 0}, {0, 100}, {100, 100}, {35, 45},
    };
    const std::array<std::uint32_t, 5> representative = {0, 1, 3, 4, 6};
    const std::vector<Point> duplicated = {
        unique[0], unique[1], unique[0], unique[2],
        unique[3], unique[1], unique[4], unique[4],
    };

    Triangulator triangulator;
    std::vector<Triangle> expected =
        triangulate_constrained(triangulator, unique, {{0, 4}});
    for (Triangle& triangle : expected) {
        triangle.i0 = representative[triangle.i0];
        triangle.i1 = representative[triangle.i1];
        triangle.i2 = representative[triangle.i2];
    }
    const std::vector<Triangle> candidate =
        triangulate_constrained(triangulator, duplicated, {{2, 7}});
    require(benchmark_support::meshes_equal(expected, candidate),
            "duplicate constraint endpoints did not map to representatives");
    require(mesh_has_edge(candidate, representative[0], representative[4]),
            "constraint using duplicate endpoints was not recovered");

    const std::vector<Triangle> ordinary =
        triangulate_points(triangulator, unique);
    const std::vector<Triangle> empty =
        triangulate_constrained(triangulator, unique, {});
    require(benchmark_support::meshes_equal(ordinary, empty),
            "empty constraint input changed the ordinary triangulation");

    require_invalid(
        [&] { triangulate_constrained(triangulator, duplicated, {{0, 2}}); },
        "distinct constraint indices at the same coordinate");
}

void test_collinear_constrained_input() {
    const std::vector<Point> points = {
        {-20, -39}, {-10, -19}, {0, 1}, {10, 21}, {20, 41},
    };
    Triangulator triangulator;
    require(triangulate_constrained(triangulator, points, {{0, 4}}).empty(),
            "collinear constrained input produced a triangle");
}

void test_parallel_constraints() {
    std::vector<Point> grid;
    grid.reserve(50000);
    for (std::int32_t y = 0; y < 200; ++y) {
        for (std::int32_t x = 0; x < 250; ++x) {
            grid.push_back({x, y});
        }
    }
    const std::vector<Constraint> grid_constraints = {{0, 49999}};
    Triangulator grid_serial;
    configure(grid_serial, 1);
    Triangulator grid_parallel;
    configure(grid_parallel, 4);
    const std::vector<Triangle> grid_serial_mesh =
        triangulate_constrained(grid_serial, grid, grid_constraints);
    const std::vector<Triangle> grid_parallel_mesh =
        triangulate_constrained(grid_parallel, grid, grid_constraints);
    require(
        benchmark_support::meshes_equal(grid_serial_mesh, grid_parallel_mesh),
        "cocircular constrained serial and parallel triangle sets differ");
    require_valid_constrained_mesh(grid, grid_parallel_mesh, grid_constraints,
                                   "cocircular parallel constrained case");

#if defined(__SIZEOF_INT128__)
    const std::vector<Point> points = benchmark_support::generate_points(
        Dataset::Uniform, 60000, 0xCD7128ULL, 100000);
    const std::vector<Constraint> constraints = {{17, 42371}};
    Triangulator serial;
    configure(serial, 1);
    Triangulator parallel;
    configure(parallel, 4);
    const std::vector<Triangle> serial_mesh =
        triangulate_constrained(serial, points, constraints);
    const std::vector<Triangle> parallel_mesh =
        triangulate_constrained(parallel, points, constraints);
    require(benchmark_support::meshes_equal(serial_mesh, parallel_mesh),
            "wide constrained serial and parallel triangle sets differ");
    require_valid_constrained_mesh(points, parallel_mesh, constraints,
                                   "wide parallel constrained case");
#endif
}

void test_invalid_constraints() {
    const std::vector<Point> square = {
        {0, 0},
        {100, 0},
        {100, 100},
        {0, 100},
    };
    Triangulator triangulator;
    require_invalid(
        [&] { triangulate_constrained(triangulator, square, {{0, 4}}); },
        "constraint endpoint outside point array");
    require_invalid(
        [&] { triangulate_constrained(triangulator, square, {{2, 2}}); },
        "zero-length constraint");
    require_invalid(
        [&] {
            triangulate_constrained(triangulator, square, {{0, 2}, {1, 3}});
        },
        "properly intersecting constraints");

    const std::vector<Triangle> recovered =
        triangulate_constrained(triangulator, square, {{0, 2}});
    require_valid_constrained_mesh(square, recovered, {{0, 2}},
                                   "reuse after invalid constrained input");
}

void test_polygon_outer_domains() {
    {
        const std::vector<Point> points = {
            {0, 0},   {100, 0},  {100, 100}, {0, 100},  {20, 20},  {80, 20},
            {50, 75}, {-40, 50}, {140, 50},  {50, -40}, {50, 140},
        };
        const std::vector<std::uint32_t> outer = {0, 3, 2, 1, 0};
        Triangulator triangulator;
        const std::vector<Triangle> triangles =
            triangulate_polygon(triangulator, points, outer);
        require_valid_polygon_mesh(points, triangles, outer, {},
                                   "clockwise square polygon");
        std::vector<bool> used(points.size(), false);
        for (const Triangle& triangle : triangles) {
            used[triangle.i0] = true;
            used[triangle.i1] = true;
            used[triangle.i2] = true;
        }
        for (std::size_t outside = 7; outside < points.size(); ++outside) {
            require(!used[outside],
                    "square polygon retained a point outside its domain");
        }
    }

    {
        const std::vector<Point> points = {
            {0, 0},   {120, 0}, {120, 40}, {50, 40}, {50, 120}, {0, 120},
            {20, 20}, {80, 20}, {20, 80},  {80, 80}, {-20, 60},
        };
        const std::vector<std::uint32_t> outer = {0, 1, 2, 3, 4, 5};
        Triangulator triangulator;
        const std::vector<Triangle> triangles =
            triangulate_polygon(triangulator, points, outer, {});
        require_valid_polygon_mesh(points, triangles, outer, {},
                                   "concave polygon");
        for (const Triangle& triangle : triangles) {
            require(triangle.i0 != 9 && triangle.i1 != 9 && triangle.i2 != 9 &&
                        triangle.i0 != 10 && triangle.i1 != 10 &&
                        triangle.i2 != 10,
                    "concave polygon retained an excluded point");
        }
    }
}

void test_polygon_holes_and_boundary_chains() {
    const std::vector<Point> points = {
        {0, 0},   {100, 0}, {100, 100}, {0, 100}, {20, 20}, {40, 20}, {40, 40},
        {20, 40}, {60, 55}, {85, 55},   {85, 80}, {60, 80}, {50, 20}, {50, 85},
        {30, 30}, {70, 65}, {-20, 50},  {50, 0},  {20, 30},
    };
    const std::vector<std::uint32_t> outer = {0, 3, 2, 1, 0};
    const std::vector<std::vector<std::uint32_t>> holes = {
        {4, 5, 6, 7},
        {8, 11, 10, 9, 8},
    };
    Triangulator triangulator;
    const std::vector<Triangle> triangles =
        triangulate_polygon(triangulator, points, outer, holes);
    require_valid_polygon_mesh(
        points, triangles, outer, holes,
        "polygon with two holes and boundary-chain sites");

    std::vector<bool> used(points.size(), false);
    for (const Triangle& triangle : triangles) {
        used[triangle.i0] = true;
        used[triangle.i1] = true;
        used[triangle.i2] = true;
    }
    require(!used[14], "polygon retained a point inside its first hole");
    require(!used[15], "polygon retained a point inside its second hole");
    require(!used[16], "polygon retained a point outside its outer ring");
    require(used[17], "polygon omitted an unlisted outer-boundary point");
    require(used[18], "polygon omitted an unlisted hole-boundary point");
}

void test_polygon_duplicate_representatives() {
    const std::vector<Point> points = {
        {0, 0}, {100, 0}, {100, 100}, {0, 100}, {50, 50},
        {0, 0}, {100, 0}, {100, 100}, {0, 100},
    };
    Triangulator triangulator;
    const std::vector<Triangle> expected =
        triangulate_polygon(triangulator, points, {0, 1, 2, 3});
    const std::vector<Triangle> candidate =
        triangulate_polygon(triangulator, points, {5, 6, 7, 8, 5});
    require(
        benchmark_support::meshes_equal(expected, candidate),
        "polygon ring indices did not resolve to duplicate representatives");
}

void test_polygon_radial_cases() {
    constexpr double pi = 3.14159265358979323846;
    for (std::uint64_t seed = 0; seed < 120; ++seed) {
        const std::size_t outer_size = 8 + seed % 13;
        const std::size_t hole_size = 5 + seed % 7;
        std::vector<Point> points;
        std::vector<std::uint32_t> outer;
        std::vector<std::uint32_t> hole;
        points.reserve(outer_size + hole_size + 40);
        for (std::size_t i = 0; i < outer_size; ++i) {
            const double angle = 2.0 * pi * static_cast<double>(i) /
                                 static_cast<double>(outer_size);
            const double radius =
                700.0 + static_cast<double>((i * 97 + seed * 31) % 180);
            outer.push_back(static_cast<std::uint32_t>(points.size()));
            points.push_back({
                static_cast<std::int32_t>(
                    std::llround(radius * std::cos(angle))),
                static_cast<std::int32_t>(
                    std::llround(radius * std::sin(angle))),
            });
        }
        for (std::size_t i = 0; i < hole_size; ++i) {
            const double angle = 2.0 * pi * static_cast<double>(i) /
                                 static_cast<double>(hole_size);
            const double radius =
                130.0 + static_cast<double>((i * 41 + seed * 17) % 45);
            hole.push_back(static_cast<std::uint32_t>(points.size()));
            points.push_back({
                static_cast<std::int32_t>(
                    std::llround(70.0 + radius * std::cos(angle))),
                static_cast<std::int32_t>(
                    std::llround(-40.0 + radius * std::sin(angle))),
            });
        }
        std::vector<Point> background = benchmark_support::generate_points(
            Dataset::Uniform, 40, 0xB01700ULL + seed, 2200);
        for (Point& point : background) {
            point.x -= 1100;
            point.y -= 1100;
        }
        points.insert(points.end(), background.begin(), background.end());

        if (seed % 2 == 0) {
            std::reverse(outer.begin(), outer.end());
        }
        if (seed % 3 == 0) {
            std::reverse(hole.begin(), hole.end());
        }
        if (seed % 5 == 0) {
            outer.push_back(outer.front());
            hole.push_back(hole.front());
        }
        const std::vector<std::vector<std::uint32_t>> holes = {hole};
        Triangulator triangulator;
        configure(triangulator, seed % 2 == 0 ? 1 : 2);
        const std::vector<Triangle> triangles =
            triangulate_polygon(triangulator, points, outer, holes);
        require_valid_polygon_mesh(
            points, triangles, outer, holes,
            "radial polygon case " + std::to_string(seed));
    }
}

void test_parallel_polygon() {
    constexpr std::int32_t width = 250;
    constexpr std::int32_t height = 200;
    std::vector<Point> points;
    points.reserve(static_cast<std::size_t>(width * height));
    for (std::int32_t y = 0; y < height; ++y) {
        for (std::int32_t x = 0; x < width; ++x) {
            points.push_back({x, y});
        }
    }
    const auto index = [=](std::int32_t x, std::int32_t y) {
        return static_cast<std::uint32_t>(y * width + x);
    };
    const std::vector<std::uint32_t> outer = {
        index(0, 0),
        index(width - 1, 0),
        index(width - 1, height - 1),
        index(0, height - 1),
    };
    const std::vector<std::vector<std::uint32_t>> holes = {{
        index(80, 70),
        index(170, 70),
        index(170, 130),
        index(80, 130),
    }};

    Triangulator serial;
    configure(serial, 1);
    Triangulator parallel;
    configure(parallel, 4);
    const std::vector<Triangle> expected =
        triangulate_polygon(serial, points, outer, holes);
    const std::vector<Triangle> candidate =
        triangulate_polygon(parallel, points, outer, holes);
    require(benchmark_support::meshes_equal(expected, candidate),
            "polygon serial and parallel triangle sets differ");
    require_valid_polygon_mesh(points, candidate, outer, holes,
                               "parallel polygon grid");
    // Thread timing decides which worker claims which edge block; the output
    // order must not depend on it.
    for (int run = 0; run < 8; ++run) {
        Triangulator repeat;
        configure(repeat, 4, ResultDetail::Full);
        repeat.set_points(points);
        repeat.set_polygons({{outer, holes}});
        const auto first = repeat.triangulate();
        repeat.set_points(points);
        repeat.set_polygons({{outer, holes}});
        const auto second = repeat.triangulate();
        require(first.triangles.size() == second.triangles.size() &&
                    std::equal(first.triangles.begin(), first.triangles.end(),
                               second.triangles.begin(),
                               [](const Triangle& a, const Triangle& b) {
                                   return a.i0 == b.i0 && a.i1 == b.i1 &&
                                          a.i2 == b.i2;
                               }) &&
                    first.halfedges == second.halfedges,
                "parallel output order changed between runs");
    }

    // Alternate clipped and complete exports on the same arena so stale
    // map entries cannot masquerade as neighbors across a removed face.
    Triangulator ordinary;
    configure(ordinary, 1);
    const auto complete = triangulate_points(ordinary, points);
    for (bool clipped : {true, false, true}) {
        configure(parallel, 2, ResultDetail::Full);
        parallel.set_points(points);
        parallel.set_polygons(clipped
                                  ? std::vector<PolygonDomain>{{outer, holes}}
                                  : std::vector<PolygonDomain>{});
        const auto full = parallel.triangulate();
        require(full.report.actual_thread_count == 2,
                "full polygon export did not use parallel execution");
        require(benchmark_support::meshes_equal(full.triangles,
                                                clipped ? expected : complete),
                "full polygon export changed the triangle set");
        require_exported_adjacency(full, "parallel polygon export reuse");
    }

    // A tiny retained domain leaves most arena ranges without output faces.
    // Exercise empty worker slices, then reuse the same instance for both a
    // collinear result and a complete mesh with a much larger output.
    const std::vector<std::uint32_t> tiny_outer = {
        index(3, 3),
        index(9, 3),
        index(9, 9),
        index(3, 9),
    };
    const std::vector<std::vector<std::uint32_t>> tiny_holes = {{
        index(5, 5),
        index(7, 5),
        index(7, 7),
        index(5, 7),
    }};
    const std::vector<Point> collinear = {
        {3, 7}, {-4, 7}, {9, 7}, {0, 7}, {3, 7},
    };
    for (const std::size_t threads : {1U, 8U}) {
        configure(parallel, threads, ResultDetail::Full);
        parallel.set_points(points);
        parallel.set_polygons({{tiny_outer, tiny_holes}});
        const auto tiny = parallel.triangulate();
        require(tiny.report.actual_thread_count == threads,
                "sparse full export used the wrong thread count");
        require_valid_polygon_mesh(points, tiny.triangles, tiny_outer,
                                   tiny_holes, "sparse full polygon export");
        require_exported_adjacency(tiny, "sparse full polygon export");

        parallel.set_points(collinear);
        const auto empty = parallel.triangulate();
        require(empty.triangles.empty() && empty.halfedges.empty() &&
                    empty.hull == std::vector<std::uint32_t>({1, 2}) &&
                    empty.representatives ==
                        std::vector<std::uint32_t>({0, 1, 2, 3, 0}),
                "full export retained data after collinear reuse");

        parallel.set_points(points);
        const auto restored = parallel.triangulate();
        require(benchmark_support::meshes_equal(restored.triangles, complete),
                "full export lost faces after sparse and collinear reuse");
        require_full_topology(points, restored, "restored full export");
    }
}

// Contact meshes may have several boundary fans at one vertex. Check their
// embedding and adjacency directly rather than imposing a single hull loop.
void require_contact_mesh(const std::vector<Point>& points,
                          const TriangulationResult& result,
                          PolygonDomain domain, const std::string& label,
                          bool check_crossings = true) {
    const auto remap = [&](auto& ring) {
        for (auto& vertex : ring)
            vertex = result.representatives[vertex];
    };
    remap(domain.outer_ring);
    for (auto& hole : domain.holes)
        remap(hole);
    require_valid_polygon_mesh(points, result.triangles, domain.outer_ring,
                               domain.holes, label);
    require_exported_adjacency(result, label);
    for (std::size_t edge = 0; edge < result.halfedges.size(); ++edge) {
        const auto& triangle = result.triangles[edge / 3];
        const auto a = triangle_vertex(triangle, edge % 3);
        const auto b = triangle_vertex(triangle, (edge + 1) % 3);
        const auto c = triangle_vertex(triangle, (edge + 2) % 3);
        const auto neighbor = result.halfedges[edge];
        if (neighbor >= 0) {
            const auto other = static_cast<std::size_t>(neighbor);
            const auto& adjacent = result.triangles[other / 3];
            require(triangle_vertex(adjacent, other % 3) == b &&
                        triangle_vertex(adjacent, (other + 1) % 3) == a,
                    label + ": adjacent triangles overlap across their edge");
            require(!benchmark_support::inside_circumcircle(
                        points[a], points[b], points[c],
                        points[triangle_vertex(adjacent, (other + 2) % 3)]),
                    label + ": interior edge is not locally Delaunay");
        }
        if (!check_crossings)
            continue;
        for (const auto& other : result.triangles) {
            for (std::size_t e = 0; e < 3; ++e) {
                require(
                    !segments_properly_intersect(
                        points[a], points[b], points[triangle_vertex(other, e)],
                        points[triangle_vertex(other, (e + 1) % 3)]),
                    label + ": output edges cross");
            }
        }
    }
}

void test_polygon_vertex_contacts() {
    using Coordinates = std::vector<Point>;
    const Coordinates square = {{0, 0}, {100, 0}, {100, 100}, {0, 100}};
    const std::vector<std::vector<Coordinates>> cases = {
        {square, {{0, 0}, {20, 10}, {10, 20}}},
        {square,
         {{20, 20}, {50, 20}, {50, 50}, {20, 50}},
         {{50, 50}, {80, 50}, {80, 80}, {50, 80}}},
        {square, {{0, 0}, {20, 10}, {10, 20}}, {{20, 10}, {40, 10}, {30, 30}}},
        {square,
         {{50, 50}, {30, 40}, {30, 20}},
         {{50, 50}, {70, 30}, {70, 40}},
         {{50, 50}, {60, 70}, {40, 70}}},
        {square, {{0, 0}, {10, 40}, {5, 40}}, {{0, 0}, {40, 5}, {40, 10}}},
        {{{0, 0}, {100, 0}, {100, 40}, {40, 40}, {40, 100}, {0, 100}},
         {{40, 40}, {20, 60}, {20, 20}}},
        {{{0, 0}, {100, 0}, {100, 100}, {0, 100}, {0, 50}},
         {{0, 50}, {20, 40}, {20, 60}}},
    };
    Triangulator triangulator;
    configure(triangulator, 1, ResultDetail::Full);
    for (const auto& rings : cases) {
        for (unsigned variant = 0; variant < 12; ++variant) {
            std::vector<Point> points;
            PolygonDomain domain;
            for (std::size_t r = 0; r < rings.size(); ++r) {
                std::vector<std::uint32_t> indices;
                // Exercise both indexed/queried ring choices and duplicate
                // representatives at contacts without changing the geometry.
                const int steps =
                    (variant % 3 == 1 && r == 0) || (variant % 3 == 2 && r != 0)
                        ? 16
                        : 1;
                for (std::size_t i = 0; i < rings[r].size(); ++i) {
                    const auto a = rings[r][i],
                               b = rings[r][(i + 1) % rings[r].size()];
                    for (int j = 0; j < steps; ++j) {
                        indices.push_back(
                            static_cast<std::uint32_t>(points.size()));
                        points.push_back(
                            {16 * a.x + (b.x - a.x) * 16 * j / steps,
                             16 * a.y + (b.y - a.y) * 16 * j / steps});
                    }
                }
                std::rotate(indices.begin(),
                            indices.begin() + static_cast<std::ptrdiff_t>(
                                                  variant % indices.size()),
                            indices.end());
                if (variant & 1U)
                    std::reverse(indices.begin(), indices.end());
                if (variant & 2U)
                    indices.push_back(indices.front());
                if (r == 0)
                    domain.outer_ring = indices;
                else
                    domain.holes.push_back(indices);
            }
            // Wide predicates, extreme offsets, reflections, hole ordering.
            std::int64_t scale = variant >= 6 ? 10000 : 1;
#if !defined(__SIZEOF_INT128__)
            scale = 1;  // Wide spans need 128-bit predicates.
#endif
            const std::int64_t offset =
                variant & 4U ? -2000000000LL : 2000000000LL;
            for (auto& p : points) {
                p.x = static_cast<std::int32_t>(offset + scale * p.x);
                p.y = static_cast<std::int32_t>(
                    offset + scale * ((variant & 2U) ? -p.y : p.y));
            }
            if (variant & 1U)
                std::reverse(domain.holes.begin(), domain.holes.end());
            triangulator.set_points(points);
            triangulator.set_polygons({domain});
            const auto result = triangulator.triangulate();
            require_contact_mesh(points, result, domain,
                                 "shared-vertex polygon");
        }
    }
}

void test_parallel_polygon_vertex_contact() {
    std::vector<Point> points;
    for (int y = 0; y <= 224; ++y)
        for (int x = 0; x <= 224; ++x)
            points.push_back({x, y});
    const auto at = [](int x, int y) {
        return static_cast<std::uint32_t>(y * 225 + x);
    };
    const PolygonDomain domain{
        {at(16, 16), at(208, 16), at(208, 208), at(16, 208)},
        {{at(16, 16), at(80, 32), at(32, 80)},
         {at(80, 32), at(120, 32), at(100, 60)}}};
    Triangulator triangulator;
    configure(triangulator, 1, ResultDetail::Full);
    triangulator.set_points(points);
    triangulator.set_polygons({domain});
    const auto serial = triangulator.triangulate();
    require_contact_mesh(points, serial, domain, "large serial vertex contacts",
                         false);
    configure(triangulator, 4, ResultDetail::Full);
    triangulator.set_points(points);
    triangulator.set_polygons({domain});
    const auto parallel = triangulator.triangulate();
    require(parallel.report.actual_thread_count == 4,
            "contact test did not use parallel topology");
    require_contact_mesh(points, parallel, domain,
                         "large parallel vertex contacts", false);
    require(
        benchmark_support::meshes_equal(serial.triangles, parallel.triangles),
        "parallel shared-vertex mesh differs");
    // Reuse after polygon clipping must also restore the ordinary point path.
    const auto restored = triangulate_points(triangulator, points);
    require_valid_mesh(points, restored, "point reuse after vertex contacts");
}

void test_invalid_polygon_contacts() {
    using Coordinates = std::vector<Point>;
    const Coordinates outer = {
        {-100, -100}, {200, -100}, {200, 200}, {-100, 200}};
    const std::vector<std::vector<Coordinates>> invalid = {
        // Crossing at shared vertices, without a proper segment crossing.
        {outer,
         {{0, 0}, {100, 0}, {100, 100}, {0, 100}},
         {{0, 0}, {100, 100}, {0, 120}, {-20, 50}}},
        // Nested interiors meeting at a corner.
        {outer,
         {{0, 0}, {100, 0}, {100, 100}, {0, 100}},
         {{0, 0}, {40, 10}, {10, 40}}},
        // Hole outside its outer ring, touching at one vertex.
        {{{0, 0}, {100, 0}, {100, 100}, {0, 100}},
         {{0, 0}, {-20, 10}, {-10, 20}}},
        // Two vertex contacts disconnect the polygon interior.
        {{{0, 0}, {100, 0}, {100, 100}, {0, 100}},
         {{0, 0}, {100, 100}, {20, 80}}},
        // A ring of holes encloses a disconnected island.
        {outer,
         {{0, 0}, {40, 0}, {40, 40}, {0, 40}},
         {{40, 40}, {80, 40}, {80, 80}, {40, 80}},
         {{0, 80}, {40, 80}, {40, 120}, {0, 120}},
         {{-40, 40}, {0, 40}, {0, 80}, {-40, 80}}},
        // Positive-length overlap remains invalid.
        {{{0, 0}, {100, 0}, {100, 100}, {0, 100}}, {{0, 0}, {40, 0}, {20, 20}}},
    };
    for (std::size_t example = 0; example < invalid.size(); ++example)
        for (unsigned variant = 0; variant < 8; ++variant) {
            const auto& rings = invalid[example];
            std::vector<Point> points;
            PolygonDomain domain;
            for (std::size_t r = 0; r < rings.size(); ++r) {
                std::vector<std::uint32_t> indices;
                for (auto p : rings[r]) {
                    indices.push_back(
                        static_cast<std::uint32_t>(points.size()));
                    points.push_back(p);
                }
                std::rotate(indices.begin(),
                            indices.begin() + static_cast<std::ptrdiff_t>(
                                                  variant % indices.size()),
                            indices.end());
                if (variant & 1U)
                    std::reverse(indices.begin(), indices.end());
                if (r == 0)
                    domain.outer_ring = indices;
                else
                    domain.holes.push_back(indices);
            }
            if (variant & 2U)
                std::reverse(domain.holes.begin(), domain.holes.end());
            Triangulator triangulator;
            configure_strict(triangulator);
            bool rejected = false;
            try {
                triangulator.set_points(points);
                triangulator.set_polygons({domain});
                triangulator.triangulate();
            } catch (const PolygonValidationError& error) {
                rejected = true;
                if (example == 3 || example == 4) {
                    require(
                        error.errors.front().kind ==
                            PolygonErrorKind::DisconnectedInterior,
                        "contact cycle was not detected by the topology check");
                }
            }
            require(rejected, "invalid polygon contact was accepted");
        }
}

void require_domains_accepted(const std::vector<Point>& points,
                              const std::vector<PolygonDomain>& domains,
                              const std::string& label);

void test_vertex_on_edge_contacts() {
    using Rings = std::vector<std::vector<Point>>;
    const std::vector<Point> square = {{0, 0}, {100, 0}, {100, 100}, {0, 100}};
    struct Case {
        const char* label;
        Rings rings;
        bool valid;
    };
    const std::vector<Case> cases = {
        {"hole vertex on outer edge",
         {square, {{50, 0}, {60, 20}, {40, 20}}},
         true},
        {"hole vertex on outer edge, outside",
         {square, {{50, 0}, {40, -20}, {60, -20}}},
         false},
        {"hole vertex on outer edge, along it",
         {square, {{50, 0}, {60, 0}, {55, 20}}},
         false},
        {"hole across outer edge",
         {square, {{40, 0}, {60, 0}, {50, 20}}},
         false},
        {"two hole vertices on outer edges",
         {square, {{50, 0}, {100, 50}, {50, 20}}},
         false},
        {"hole vertex on outer edge and a shared corner",
         {square, {{50, 0}, {100, 100}, {70, 20}}},
         false},
        {"reflex outer vertex on hole edge",
         {{{0, 0}, {100, 0}, {100, 100}, {50, 60}, {0, 100}},
          {{20, 60}, {80, 60}, {50, 40}}},
         true},
        {"outer vertex on hole edge, hole outside",
         {{{0, 0}, {100, 0}, {100, 100}, {50, 60}, {0, 100}},
          {{20, 60}, {80, 60}, {50, 80}}},
         false},
        {"hole vertex on another hole's edge",
         {square,
          {{20, 20}, {50, 20}, {50, 60}, {20, 60}},
          {{50, 40}, {80, 30}, {80, 50}}},
         true},
        {"hole vertex inside another hole's edge",
         {square,
          {{20, 20}, {50, 20}, {50, 60}, {20, 60}},
          {{50, 40}, {30, 30}, {30, 50}}},
         false},
        {"chain of holes along the outer edge",
         {square,
          {{50, 0}, {60, 20}, {40, 20}},
          {{50, 20}, {60, 40}, {40, 40}}},
         true},
        {"holes closing a loop",
         {square,
          {{50, 0}, {60, 50}, {40, 50}},
          {{50, 50}, {80, 60}, {60, 70}}},
         true},
        {"holes closing a loop through the outer ring",
         {square,
          {{50, 0}, {60, 50}, {40, 50}},
          {{50, 50}, {60, 80}, {50, 100}}},
         false},
    };
    for (const Case& test : cases) {
        for (unsigned variant = 0; variant < 32; ++variant) {
            std::int32_t scale = variant & 16U ? 1000003 : 1;
#if !defined(__SIZEOF_INT128__)
            scale = 1;
#endif
            std::vector<Point> points;
            PolygonDomain domain;
            for (std::size_t r = 0; r < test.rings.size(); ++r) {
                std::vector<std::uint32_t> ring;
                for (Point p : test.rings[r]) {
                    if (variant & 8U)
                        std::swap(p.x, p.y);
                    ring.push_back(static_cast<std::uint32_t>(points.size()));
                    points.push_back({p.x * scale, p.y * scale});
                }
                std::rotate(ring.begin(), ring.begin() + variant % 3,
                            ring.end());
                if (variant & (r == 0 ? 1U : 2U))
                    std::reverse(ring.begin(), ring.end());
                if (variant & 4U)
                    ring.push_back(ring.front());
                if (r == 0)
                    domain.outer_ring = ring;
                else
                    domain.holes.push_back(ring);
            }
            if (variant & 4U)
                std::reverse(domain.holes.begin(), domain.holes.end());
            const std::string label =
                std::string(test.label) + " " + std::to_string(variant);
            if (test.valid) {
                require_domains_accepted(points, {domain}, label);
                continue;
            }
            Triangulator triangulator;
            triangulator.set_points(points);
            triangulator.set_polygons({domain});
            const auto errors = triangulator.triangulate().polygon_errors;
            require(
                errors.size() == 1 &&
                    (errors[0].kind == PolygonErrorKind::RingsIntersect ||
                     errors[0].kind == PolygonErrorKind::DisconnectedInterior),
                label + ": was not rejected");
        }
    }
}

void test_invalid_polygons() {
    const std::vector<Point> square = {
        {0, 0},    {100, 0}, {100, 100}, {0, 100},  {25, 25}, {75, 25},
        {75, 75},  {25, 75}, {35, 35},   {65, 35},  {65, 65}, {35, 65},
        {-20, 20}, {-5, 20}, {-5, 40},   {-20, 40},
    };
    Triangulator triangulator;
    configure_strict(triangulator);
    require_invalid([&] { triangulate_polygon(triangulator, square, {0, 1}); },
                    "polygon ring with fewer than three indices");
    require_invalid(
        [&] { triangulate_polygon(triangulator, square, {0, 1, 16}); },
        "polygon ring index outside the point array");
    require_invalid(
        [&] { triangulate_polygon(triangulator, square, {0, 1, 2, 1, 3}); },
        "polygon ring with a repeated coordinate");
    require_invalid(
        [&] { triangulate_polygon(triangulator, square, {0, 2, 1, 3}); },
        "self-intersecting polygon ring");

    const std::vector<Point> backtracking = {
        {0, 0},
        {100, 0},
        {50, 0},
        {0, 100},
    };
    require_invalid(
        [&] { triangulate_polygon(triangulator, backtracking, {0, 1, 2, 3}); },
        "polygon ring with overlapping adjacent edges");

    require_invalid(
        [&] {
            triangulate_polygon(triangulator, square, {0, 1, 2, 3},
                                {{12, 13, 14, 15}});
        },
        "hole outside the polygon");

    const std::vector<Point> crossing_outer = {
        {0, 0},    {100, 0}, {100, 100}, {0, 100},
        {-10, 25}, {25, 25}, {25, 75},   {-10, 75},
    };
    require_invalid(
        [&] {
            triangulate_polygon(triangulator, crossing_outer, {0, 1, 2, 3},
                                {{4, 5, 6, 7}});
        },
        "hole crossing the outer ring");
    require_invalid(
        [&] {
            triangulate_polygon(triangulator, square, {0, 1, 2, 3},
                                {{4, 5, 6, 7}, {8, 9, 10, 11}});
        },
        "nested polygon holes");

    const std::vector<Point> touching_holes = {
        {0, 0},   {100, 0}, {100, 100}, {0, 100}, {10, 10}, {50, 10},
        {50, 50}, {10, 50}, {50, 20},   {80, 20}, {80, 60}, {50, 60},
    };
    require_invalid(
        [&] {
            triangulate_polygon(triangulator, touching_holes, {0, 1, 2, 3},
                                {{4, 5, 6, 7}, {8, 9, 10, 11}});
        },
        "touching polygon holes");

    const std::vector<Point> crossing_holes = {
        {0, 0},   {100, 0}, {100, 100}, {0, 100}, {10, 10}, {60, 10},
        {60, 60}, {10, 60}, {40, 40},   {80, 40}, {80, 80}, {40, 80},
    };
    require_invalid(
        [&] {
            triangulate_polygon(triangulator, crossing_holes, {0, 1, 2, 3},
                                {{4, 5, 6, 7}, {8, 9, 10, 11}});
        },
        "crossing polygon holes");

    const std::vector<Point> duplicate_coordinate = {
        {0, 0}, {100, 0}, {100, 100}, {0, 100}, {100, 0},
    };
    require_invalid(
        [&] {
            triangulate_polygon(triangulator, duplicate_coordinate,
                                {0, 1, 2, 4, 3});
        },
        "ring repeating a duplicate representative");

    const std::vector<Triangle> recovered =
        triangulate_polygon(triangulator, square, {0, 1, 2, 3});
    require_valid_polygon_mesh(square, recovered, {0, 1, 2, 3}, {},
                               "reuse after invalid polygon input");
}

void test_polygon_error_reports() {
    using Kind = PolygonErrorKind;
    using Coordinates = std::vector<Point>;
    struct Case {
        Kind kind;
        std::vector<Coordinates> rings;
        // Expected {ring, vertex} on each side of the conflict.
        std::array<std::uint32_t, 2> at;
        std::array<std::uint32_t, 2> other;
        Point location;
    };
    const Coordinates square = {{0, 0}, {100, 0}, {100, 100}, {0, 100}};
    const std::vector<Case> cases = {
        // A point listed several times in a row counts once.
        {Kind::TooFewVertices,
         {{{0, 0}, {100, 0}, {100, 0}}},
         {0, 0},
         {0, 0},
         {0, 0}},
        {Kind::RepeatedVertex,
         {{{0, 0},
           {100, 0},
           {100, 0},
           {50, 50},
           {50, 50},
           {100, 0},
           {100, 0},
           {0, 100}}},
         {0, 5},
         {0, 1},
         {100, 0}},
        {Kind::SelfIntersection,
         {{{0, 0},
           {0, 0},
           {100, 100},
           {100, 100},
           {100, 0},
           {0, 100},
           {0, 100},
           {0, 0}}},
         {0, 1},
         {0, 4},
         {50, 50}},
        {Kind::TooFewVertices,
         {square, {{20, 20}, {30, 30}, {20, 20}}},
         {1, 0},
         {1, 0},
         {20, 20}},
        {Kind::RepeatedVertex,
         {{{0, 0}, {100, 0}, {50, 50}, {100, 0}, {0, 100}}},
         {0, 3},
         {0, 1},
         {100, 0}},
        {Kind::OverlappingEdges,
         {{{0, 0}, {100, 0}, {50, 0}, {0, 100}}},
         {0, 0},
         {0, 1},
         {100, 0}},
        // The spike is at the first vertex, so its edges wrap around.
        {Kind::OverlappingEdges,
         {{{100, 0}, {50, 0}, {0, 100}, {0, 0}}},
         {0, 3},
         {0, 0},
         {100, 0}},
        {Kind::SelfIntersection,
         {{{0, 0}, {100, 100}, {100, 0}, {0, 100}}},
         {0, 0},
         {0, 2},
         {50, 50}},
        // A crossing that is off the integer grid.
        {Kind::SelfIntersection,
         {{{0, 0}, {100, 100}, {100, 0}, {0, 50}}},
         {0, 0},
         {0, 2},
         {33, 33}},
        {Kind::SelfIntersection,
         {{{0, 0}, {100, 0}, {100, 100}, {50, 0}, {0, 100}}},
         {0, 0},
         {0, 2},
         {50, 0}},
        // Crossings and contacts between rings, including a closing edge.
        {Kind::RingsIntersect,
         {square, {{-10, 40}, {20, 40}, {20, 60}}},
         {1, 0},
         {0, 3},
         {0, 40}},
        // A hole vertex on the outer ring's edge, but outside it.
        {Kind::RingsIntersect,
         {square, {{50, 0}, {40, -20}, {60, -20}}},
         {1, 0},
         {0, 0},
         {50, 0}},
        {Kind::DisconnectedInterior,
         {square, {{0, 0}, {100, 100}, {20, 80}}},
         {1, 1},
         {0, 2},
         {100, 100}},
        {Kind::HoleOutsideOuterRing,
         {square, {{200, 0}, {220, 0}, {200, 20}}},
         {1, 0},
         {0, 0},
         {200, 0}},
        {Kind::NestedHoles,
         {square,
          {{10, 10}, {90, 10}, {90, 90}, {10, 90}},
          {{40, 40}, {60, 40}, {50, 60}}},
         {2, 0},
         {1, 0},
         {40, 40}},
    };
    // Shift every case to polygon 1, beside a valid polygon on either side.
    const auto append = [](std::vector<Point>& points,
                           const std::vector<Coordinates>& rings,
                           std::int32_t x, std::int32_t scale) {
        PolygonDomain domain;
        for (std::size_t r = 0; r < rings.size(); ++r) {
            std::vector<std::uint32_t> ring;
            for (const Point p : rings[r]) {
                ring.push_back(static_cast<std::uint32_t>(points.size()));
                points.push_back({x + scale * p.x, scale * p.y});
            }
            if (r == 0)
                domain.outer_ring = ring;
            else
                domain.holes.push_back(ring);
        }
        return domain;
    };
    for (const Case& test : cases) {
        // The large scale selects wide predicates where they exist.
        for (const std::int32_t scale : {1, 10000}) {
            const std::string label =
                "error report " + std::to_string(&test - cases.data());
            const std::int32_t offset = 1000 * scale;
            std::vector<Point> points;
            const PolygonDomain before =
                append(points, {square}, -offset, scale);
            PolygonDomain bad = append(points, test.rings, 0, scale);
            const PolygonDomain after = append(points, {square}, offset, scale);
#if !defined(__SIZEOF_INT128__)
            if (scale != 1)
                continue;
#endif
            Triangulator triangulator;
            configure(triangulator, 1, ResultDetail::Full);
            triangulator.set_points(points);
            triangulator.set_polygons({before, bad, after});
            const auto result = triangulator.triangulate();
            require(result.polygon_errors.size() == 1,
                    label + ": expected exactly one error");
            const PolygonError& error = result.polygon_errors[0];
            require(error.kind == test.kind,
                    label + ": wrong kind: " + to_string(error));
            require(error.at.polygon == 1 && error.other.polygon == 1 &&
                        error.at.ring == test.at[0] &&
                        error.at.vertex == test.at[1] &&
                        error.other.ring == test.other[0] &&
                        error.other.vertex == test.other[1],
                    label + ": wrong vertex: " + to_string(error));
            const Point expected = test.location;
            // Rounding differs by up to one unit of the unscaled grid.
            require(
                error.location.has_value() &&
                    std::abs(error.location->x - scale * expected.x) < scale &&
                    std::abs(error.location->y - scale * expected.y) < scale,
                label + ": wrong location: " + to_string(error));

            Triangulator reference;
            configure(reference, 1, ResultDetail::Full);
            // As if the skipped polygon's points had not been given.
            std::vector<Point> kept_points = points;
            for (std::size_t i = before.outer_ring.size();
                 i < after.outer_ring.front(); ++i) {
                kept_points[i] = kept_points[0];
            }
            reference.set_points(kept_points);
            reference.set_polygons({before, after});
            const auto kept = reference.triangulate();
            require(kept.polygon_errors.empty() && kept.triangles.size() == 4,
                    label + ": valid polygons were not kept");
            require(benchmark_support::meshes_equal(result.triangles,
                                                    kept.triangles) &&
                        result.hull == kept.hull,
                    label + ": skipped polygon changed the mesh");
            require_exported_adjacency(result, label);
        }
    }

    // Positions refer to the ring as listed: rotated, reversed, or closed.
    const std::vector<Point> bow = {{0, 0}, {100, 100}, {100, 0}, {0, 100}};
    for (std::uint32_t rotation = 0; rotation < 4; ++rotation) {
        for (const bool reversed : {false, true}) {
            std::vector<std::uint32_t> ring = {0, 1, 2, 3};
            std::rotate(ring.begin(),
                        ring.begin() + static_cast<std::ptrdiff_t>(rotation),
                        ring.end());
            if (reversed)
                std::reverse(ring.begin(), ring.end());
            ring.push_back(ring.front());
            Triangulator triangulator;
            triangulator.set_points(bow);
            triangulator.set_polygons({{ring, {}}});
            const auto errors = triangulator.triangulate().polygon_errors;
            require(errors.size() == 1, "closed bow tie was accepted");
            const auto a =
                ring[errors[0].at.vertex] + ring[errors[0].at.vertex + 1];
            const auto b =
                ring[errors[0].other.vertex] + ring[errors[0].other.vertex + 1];
            // The crossing diagonals are 0-1 and 2-3.
            require((a == 1 && b == 5) || (a == 5 && b == 1),
                    "bow tie edges are not the listed diagonals");
        }
    }
    // Holes are normalized to one winding internally; list both.
    for (const bool reversed : {false, true}) {
        const std::vector<Point> points = {{0, 0},    {100, 0}, {100, 100},
                                           {0, 100},  {50, 40}, {70, 60},
                                           {150, 50}, {60, 20}};
        std::vector<std::uint32_t> hole = {4, 5, 6, 7};
        if (reversed)
            std::reverse(hole.begin(), hole.end());
        Triangulator triangulator;
        triangulator.set_points(points);
        triangulator.set_polygons({{{0, 1, 2, 3}, {hole}}});
        const auto errors = triangulator.triangulate().polygon_errors;
        require(errors.size() == 1 && errors[0].kind == Kind::RingsIntersect,
                "crossing hole was accepted");
        const auto a = hole[errors[0].at.vertex];
        const auto b = hole[(errors[0].at.vertex + 1) % 4];
        require((a == 6) != (b == 6) && errors[0].other.ring == 0 &&
                    errors[0].other.vertex == 1 && errors[0].location->x == 100,
                "crossing hole edge was misreported: " + to_string(errors[0]));
    }

    // Several bad polygons, index errors included, in one strict or lenient
    // run.
    const std::vector<Point> points = {
        {0, 0},    {100, 0},   {100, 100}, {0, 100}, {50, 50},
        {150, 50}, {150, 150}, {50, 150},  {110, 0}, {140, 0},
        {140, 40}, {110, 40},  {10, 10},   {10, 20}, {20, 10},
    };
    const std::vector<PolygonDomain> polygons = {
        {{0, 1, 99}, {}},     {{}, {}},
        {{0, 1, 2, 3}, {}},   {{4, 5, 6, 7}, {}},  // Overlaps polygon 2.
        {{8, 9, 10, 11}, {}},  // Valid despite skipped neighbors.
        {{0, 1, 2, 3}, {}},    // Duplicates polygon 2.
        {{12, 13, 14}, {}},    // Nested inside polygon 2.
    };
    Triangulator triangulator;
    triangulator.set_points(points);
    triangulator.set_polygons(polygons);
    const auto lenient = triangulator.triangulate();
    benchmark_support::Exact area = 0;
    for (const Triangle& t : lenient.triangles) {
        area +=
            benchmark_support::orient(points[t.i0], points[t.i1], points[t.i2]);
    }
    require(area == 2 * (100 * 100 + 30 * 40),
            "valid polygons were not retained");
    const auto& errors = lenient.polygon_errors;
    require(errors.size() == 5, "not every bad polygon was reported");
    require(errors[0].kind == Kind::IndexOutOfRange &&
                errors[0].at.polygon == 0 && errors[0].at.vertex == 2 &&
                !errors[0].location,
            "index error was misreported");
    require(errors[1].kind == Kind::TooFewVertices &&
                errors[1].at.polygon == 1 && !errors[1].location,
            "empty ring was misreported");
    require(errors[2].kind == Kind::PolygonsOverlap &&
                errors[2].at.polygon == 3 && errors[2].other.polygon == 2 &&
                errors[2].location->x == 100 && errors[2].location->y == 50,
            "overlap was misreported: " + to_string(errors[2]));
    require(errors[3].kind == Kind::PolygonsOverlap &&
                errors[3].at.polygon == 5 && errors[3].other.polygon == 2,
            "duplicate polygon was misreported: " + to_string(errors[3]));
    require(errors[4].kind == Kind::PolygonsOverlap &&
                errors[4].at.polygon == 6 && errors[4].at.vertex == 0 &&
                errors[4].location->x == 10 && errors[4].location->y == 10,
            "nested polygon was misreported: " + to_string(errors[4]));
    require(to_string(errors[0]) ==
                "polygon 0, ring 0, vertex 2: point index is out of range",
            "unexpected error text: " + to_string(errors[0]));
    require(to_string(errors[2]).find("), conflicts with polygon 2, ring 0") !=
                std::string::npos,
            "unexpected error text: " + to_string(errors[2]));

    configure_strict(triangulator);
    triangulator.set_points(points);
    triangulator.set_polygons(polygons);
    bool rejected = false;
    try {
        triangulator.triangulate();
    } catch (const PolygonValidationError& error) {
        rejected = true;
        require(error.errors.size() == 5 &&
                    std::string(error.what()).find(to_string(errors[0])) == 0,
                "strict mode did not report every bad polygon");
    }
    require(rejected, "strict mode accepted bad polygons");
    triangulator.set_points(points);
    triangulator.set_polygons({polygons[2]});
    require(!triangulator.triangulate().triangles.empty(),
            "strict mode rejected a valid polygon");

    // No polygon survives: an empty mesh, not the unclipped convex hull.
    configure(triangulator, 1, ResultDetail::Full);
    triangulator.set_points(points);
    triangulator.set_constraints({{8, 10}});
    triangulator.set_polygons({polygons[0]});
    const auto empty = triangulator.triangulate();
    require(empty.triangles.empty() && empty.halfedges.empty() &&
                empty.hull.size() > 2 && empty.polygon_errors.size() == 1,
            "skipping every polygon did not produce an empty mesh");
    triangulator.set_points({{0, 0}, {1, 1}, {3, 3}});
    triangulator.set_polygons({{{0, 1, 2}, {}}});
    const auto line = triangulator.triangulate();
    require(line.triangles.empty() &&
                line.hull == std::vector<std::uint32_t>({0, 2}) &&
                line.polygon_errors.size() == 1 &&
                line.polygon_errors[0].kind == Kind::OverlappingEdges,
            "collinear polygon was misreported");
}

void test_stateful_api_lifecycle() {
    const std::vector<Point> points = {
        {0, 0}, {10, 0}, {10, 10}, {0, 10}, {5, 5}, {5, 5},
    };
    Triangulator triangulator;
    require_throws<std::logic_error>([&] { triangulator.triangulate(); },
                                     "triangulation without points");
    require_throws<std::logic_error>(
        [&] { triangulator.set_constraints({{0, 1}}); },
        "constraints without points");

    configure(triangulator, 1, ResultDetail::Full);
    triangulator.set_points(points);
    const TriangulationResult first = triangulator.triangulate();
    require(first.report.input_points == points.size() &&
                first.report.unique_points == 5 &&
                first.report.collapsed_points == 1,
            "stateful run report has incorrect point counts");
    require(!first.halfedges.empty() && first.representatives.size() == 6,
            "full result detail was not produced");
    require_throws<std::logic_error>(
        [&] { triangulator.triangulate(); },
        "repeated triangulation of a consumed problem");
    require_throws<std::logic_error>([&] { triangulator.set_polygons({}); },
                                     "geometry mutation after a consumed run");

    // set_points() resets the consumed state while options persist.
    triangulator.set_points(points);
    const TriangulationResult second = triangulator.triangulate();
    require(!second.halfedges.empty(),
            "set_points did not preserve triangulation options");

    configure(triangulator, 1, ResultDetail::Triangles);
    triangulator.set_points(points);
    const TriangulationResult lean = triangulator.triangulate();
    require(lean.halfedges.empty() && lean.hull.empty() &&
                lean.representatives.empty(),
            "triangle-only result populated opt-in mesh data");

    Triangulator pending_move;
    configure(pending_move, 1, ResultDetail::Full);
    pending_move.set_points(points);
    Triangulator moved(std::move(pending_move));
    const TriangulationResult moved_result = moved.triangulate();
    require(!moved_result.halfedges.empty() &&
                moved_result.report.input_points == points.size(),
            "move construction did not preserve a configured problem");

    Triangulator pending_assignment;
    configure(pending_assignment, 1, ResultDetail::Full);
    pending_assignment.set_points(points);
    Triangulator assigned;
    assigned.set_points(points);
    (void)assigned.triangulate();
    assigned = std::move(pending_assignment);
    const TriangulationResult assigned_result = assigned.triangulate();
    require(!assigned_result.halfedges.empty() &&
                assigned_result.report.input_points == points.size(),
            "move assignment did not preserve a configured problem");

    // Moving transfers the implementation and its configured problem. Both
    // sources must remain safe to reset, including changing options first.
    for (Triangulator* source : {&pending_move, &pending_assignment}) {
        require_throws<std::logic_error>(
            [&] { source->triangulate(); },
            "moved-from instance retained a configured problem");
        require_throws<std::logic_error>(
            [&] { source->set_constraints({{0, 1}}); },
            "moved-from instance accepted constraints without points");
        require_throws<std::logic_error>(
            [&] { source->set_polygons({}); },
            "moved-from instance accepted polygons without points");
        configure(*source, 1, ResultDetail::Full);
        source->set_points(points);
        const auto reused = source->triangulate();
        require(benchmark_support::meshes_equal(reused.triangles,
                                                moved_result.triangles) &&
                    reused.hull == moved_result.hull &&
                    reused.representatives == moved_result.representatives,
                "moved-from instance could not be reconfigured");
    }
}

void test_geometry_setter_replacement_and_clearing() {
    const std::vector<Point> square = {
        {0, 0},
        {10, 0},
        {10, 10},
        {0, 10},
    };
    Triangulator reference;
    const std::vector<Triangle> ordinary =
        triangulate_points(reference, square);
    const bool ordinary_has_02 = mesh_has_edge(ordinary, 0, 2);
    const Constraint original =
        ordinary_has_02 ? Constraint{0, 2} : Constraint{1, 3};
    const Constraint replacement =
        ordinary_has_02 ? Constraint{1, 3} : Constraint{0, 2};

    Triangulator constraints;
    constraints.set_points(square);
    constraints.set_constraints({original});
    constraints.set_constraints({replacement});
    const std::vector<Triangle> replaced_constraints =
        constraints.triangulate().triangles;
    require(
        mesh_has_edge(replaced_constraints, replacement.i0, replacement.i1) &&
            !mesh_has_edge(replaced_constraints, original.i0, original.i1),
        "constraint setter did not replace its previous collection");

    constraints.set_points(square);
    constraints.set_constraints({replacement});
    constraints.set_constraints({});
    require(benchmark_support::meshes_equal(
                ordinary, constraints.triangulate().triangles),
            "empty constraint collection did not clear constraints");

    const std::vector<Point> domain_points = {
        {0, 0}, {4, 0}, {4, 4}, {0, 4}, {10, 0}, {14, 0}, {14, 4}, {10, 4},
    };
    const PolygonDomain left = {{0, 1, 2, 3}, {}};
    const PolygonDomain right = {{4, 5, 6, 7}, {}};

    Triangulator polygons;
    polygons.set_points(domain_points);
    polygons.set_polygons({left});
    polygons.set_polygons({right});
    const std::vector<Triangle> right_only = polygons.triangulate().triangles;
    benchmark_support::Exact right_area = 0;
    for (const Triangle& triangle : right_only) {
        require(triangle_centroid_in_ring(domain_points, triangle,
                                          right.outer_ring),
                "polygon setter retained its previous collection");
        right_area += benchmark_support::orient(domain_points[triangle.i0],
                                                domain_points[triangle.i1],
                                                domain_points[triangle.i2]);
    }
    require(right_area == 32, "replacement polygon area is incorrect");

    Triangulator domain_reference;
    const std::vector<Triangle> full_mesh =
        triangulate_points(domain_reference, domain_points);
    polygons.set_points(domain_points);
    polygons.set_polygons({left});
    polygons.set_polygons({});
    require(benchmark_support::meshes_equal(full_mesh,
                                            polygons.triangulate().triangles),
            "empty polygon collection did not clear polygon domains");
}

void test_batched_polygon_domains() {
    const std::vector<Point> points = {
        {0, 0}, {10, 0}, {10, 10}, {0, 10}, {3, 3},   {7, 3},
        {7, 7}, {3, 7},  {20, 0},  {30, 0}, {30, 10}, {20, 10},
        {1, 1}, {5, 1},  {9, 9},   {25, 4}, {-5, 2},  {-5, 8},
    };
    const std::vector<PolygonDomain> domains = {
        {{0, 1, 2, 3}, {{4, 5, 6, 7}}},
        {{8, 9, 10, 11}, {}},
    };
    const Constraint interior_constraint{8, 10};
    const Constraint exterior_constraint{16, 17};

    Triangulator triangulator;
    configure(triangulator, 1, ResultDetail::Full);
    triangulator.set_points(points);
    triangulator.set_constraints({
        interior_constraint,
        exterior_constraint,
    });
    triangulator.set_polygons(domains);
    const TriangulationResult result = triangulator.triangulate();

    benchmark_support::Exact triangle_area = 0;
    for (const Triangle& triangle : result.triangles) {
        triangle_area += benchmark_support::orient(
            points[triangle.i0], points[triangle.i1], points[triangle.i2]);
        const bool in_first =
            triangle_centroid_in_ring(points, triangle,
                                      domains[0].outer_ring) &&
            !triangle_centroid_in_ring(points, triangle, domains[0].holes[0]);
        const bool in_second =
            triangle_centroid_in_ring(points, triangle, domains[1].outer_ring);
        require(in_first || in_second,
                "batched polygon retained a triangle outside the union");
    }
    require(triangle_area == 368,
            "batched polygon triangle area does not match the domain union");
    require(mesh_has_edge(result.triangles, 8, 10),
            "standalone constraint was not recovered inside a polygon domain");
    require(!mesh_has_edge(result.triangles, 16, 17),
            "standalone constraint outside polygon domains was not clipped");
    for (const Triangle& triangle : result.triangles) {
        require(triangle.i0 < 16 && triangle.i1 < 16 && triangle.i2 < 16,
                "polygon output retained an exterior constraint endpoint");
    }
    require(std::find(result.hull.begin(), result.hull.end(), 16) !=
                    result.hull.end() &&
                std::find(result.hull.begin(), result.hull.end(), 17) !=
                    result.hull.end(),
            "polygon result hull did not preserve the complete input hull");
    require(result.halfedges.size() == result.triangles.size() * 3,
            "batched full result omitted halfedges");
    require(static_cast<std::size_t>(std::count(
                result.halfedges.begin(), result.halfedges.end(), -1)) == 12,
            "clipped polygon boundaries have incorrect halfedge sentinels");
}

void test_polygon_clipping_across_standalone_constraints() {
    const auto check = [](const std::vector<Point>& points,
                          const std::vector<PolygonDomain>& domains,
                          const std::vector<Constraint>& constraints,
                          const std::string& label) {
        Triangulator triangulator;
        const TriangulationResult ordinary =
            triangulate_full(triangulator, points);
        TriangulationResult result;
        for (const ResultDetail detail :
             {ResultDetail::Triangles, ResultDetail::Full}) {
            configure(triangulator, 1, detail);
            triangulator.set_points(points);
            triangulator.set_constraints(constraints);
            triangulator.set_polygons(domains);
            result = triangulator.triangulate();

            std::vector<std::vector<Triangle>> domain_triangles(domains.size());
            for (const Triangle triangle : result.triangles) {
                std::size_t memberships = 0;
                for (std::size_t i = 0; i < domains.size(); ++i) {
                    bool inside = triangle_centroid_in_ring(
                        points, triangle, domains[i].outer_ring);
                    for (const auto& hole : domains[i].holes) {
                        inside = inside && !triangle_centroid_in_ring(
                                               points, triangle, hole);
                    }
                    if (inside) {
                        domain_triangles[i].push_back(triangle);
                        ++memberships;
                    }
                }
                require(
                    memberships == 1,
                    label + ": retained a triangle outside the polygon union");
            }
            for (std::size_t i = 0; i < domains.size(); ++i) {
                require_valid_polygon_mesh(points, domain_triangles[i],
                                           domains[i].outer_ring,
                                           domains[i].holes, label);
            }

            if (detail == ResultDetail::Full) {
                require_exported_adjacency(result, label);
                require(result.hull == ordinary.hull &&
                            result.representatives == ordinary.representatives,
                        label + ": clipping changed input-set reports");
            }
        }
        return result;
    };

    check({{0, 0},
           {10, 0},
           {10, 10},
           {0, 10},
           {20, 0},
           {30, 0},
           {30, 10},
           {20, 10}},
          {{{0, 1, 2, 3}, {}}}, {{4, 5}, {5, 6}, {6, 7}, {7, 4}},
          "closed constraint loop outside a polygon");

    check({{0, 0},
           {40, 0},
           {40, 40},
           {0, 40},
           {10, 10},
           {30, 10},
           {30, 30},
           {10, 30},
           {15, 15},
           {25, 15},
           {25, 25},
           {15, 25}},
          {{{0, 1, 2, 3}, {{4, 5, 6, 7}}}},
          {{8, 9}, {9, 10}, {10, 11}, {11, 8}},
          "closed constraint loop inside a polygon hole");

    // The hole chord has boundary endpoints but no closed standalone loop.
    // Outer and hole rings omit collinear sites, and standalone constraints
    // overlap both whole ring segments and portions of their recovered chains.
    check({{0, 0},
           {40, 0},
           {40, 40},
           {0, 40},
           {10, 10},
           {30, 10},
           {30, 30},
           {10, 30},
           {20, 10},
           {30, 20},
           {20, 30},
           {10, 20},
           {20, 0},
           {40, 20},
           {20, 40},
           {0, 20}},
          {{{3, 2, 1, 0}, {{7, 6, 5, 4}}}}, {{8, 10}, {0, 12}, {5, 4}},
          "partitioned hole with split and overlapping boundary constraints");

    const TriangulationResult disjoint =
        check({{0, 0},
               {10, 0},
               {10, 10},
               {0, 10},
               {20, 0},
               {30, 0},
               {30, 10},
               {20, 10},
               {-5, -5},
               {35, -5},
               {35, 15},
               {-5, 15}},
              {{{0, 1, 2, 3}, {}}, {{4, 5, 6, 7}, {}}},
              {{8, 9}, {9, 10}, {10, 11}, {11, 8}, {0, 2}},
              "constraint loop enclosing disjoint polygon domains");
    require(mesh_has_edge(disjoint.triangles, 0, 2),
            "polygon clipping removed a retained standalone constraint");

    // Multiple flood components with many unlisted collinear boundary sites.
    // Standalone constraints divide the exterior and holes but must not stop
    // exclusion, and full export must retain the original input hull.
    std::vector<Point> grid;
    for (std::int32_t y = -12; y <= 12; ++y) {
        for (std::int32_t x = -12; x <= 12; ++x) {
            grid.push_back({x, y});
        }
    }
    const auto grid_index = [](std::int32_t x, std::int32_t y) {
        return static_cast<std::uint32_t>((y + 12) * 25 + x + 12);
    };
    const auto rectangle = [&](std::int32_t x0, std::int32_t y0,
                               std::int32_t x1, std::int32_t y1) {
        return std::vector<std::uint32_t>{
            grid_index(x0, y0), grid_index(x1, y0), grid_index(x1, y1),
            grid_index(x0, y1)};
    };
    check(grid,
          {{rectangle(-10, -10, 10, 10),
            {rectangle(-8, -8, -4, -4), rectangle(-8, 4, -4, 8),
             rectangle(4, -8, 8, -4), rectangle(4, 4, 8, 8)}}},
          {{grid_index(-12, -6), grid_index(12, -6)},
           {grid_index(-12, 6), grid_index(12, 6)},
           {grid_index(0, -12), grid_index(0, 12)}},
          "dense grid with several excluded components");
}

void test_large_polygon_validation() {
    const auto square = [](std::vector<Point>& points, std::int32_t x,
                           std::int32_t y, std::int32_t step,
                           std::int32_t segments) {
        std::vector<std::uint32_t> ring;
        const std::int32_t side = step * segments;
        const auto append = [&](std::int32_t px, std::int32_t py) {
            ring.push_back(static_cast<std::uint32_t>(points.size()));
            points.push_back({px, py});
        };
        for (std::int32_t i = 0; i < segments; ++i) {
            append(x + i * step, y);
        }
        for (std::int32_t i = 0; i < segments; ++i) {
            append(x + side, y + i * step);
        }
        for (std::int32_t i = 0; i < segments; ++i) {
            append(x + side - i * step, y + side);
        }
        for (std::int32_t i = 0; i < segments; ++i) {
            append(x, y + side - i * step);
        }
        return ring;
    };
    const auto reject = [](const std::vector<Point>& points,
                           const std::vector<PolygonDomain>& domains,
                           const char* label) {
        Triangulator triangulator;
        configure_strict(triangulator);
        triangulator.set_points(points);
        triangulator.set_polygons(domains);
        require_invalid([&] { triangulator.triangulate(); }, label);
    };

    // Exercise both sides of the index threshold, deeper trees, both winding
    // directions, collinear boundary chains, and centers beyond int32 range.
    for (std::int32_t segments : {15, 16, 17, 64}) {
        std::vector<Point> points;
        const std::int32_t origin =
            std::numeric_limits<std::int32_t>::max() - 1024;
        auto ring = square(points, origin, origin, 4, segments);
        for (unsigned winding = 0; winding < 2; ++winding) {
            Triangulator triangulator;
            const auto triangles =
                triangulate_polygon(triangulator, points, ring);
            require_valid_polygon_mesh(points, triangles, ring, {},
                                       "subdivided large polygon");
            std::reverse(ring.begin(), ring.end());
        }
        auto crossing = ring;
        std::swap(crossing[ring.size() / 4], crossing[3 * ring.size() / 4]);
        reject(points, {{crossing, {}}}, "large self-crossing ring");
        auto backtrack = ring;
        std::swap(backtrack[1], backtrack[2]);
        reject(points, {{backtrack, {}}}, "large adjacent edge overlap");
        auto late_backtrack = ring;
        std::swap(late_backtrack[ring.size() - 2], late_backtrack.back());
        reject(points, {{late_backtrack, {}}}, "late adjacent edge overlap");
        auto late_crossing = ring;
        std::swap(late_crossing[ring.size() / 2], late_crossing.back());
        reject(points, {{late_crossing, {}}},
               "crossing involving final ring edges");
        auto touching_points = points;
        touching_points[ring.size() / 2 + 1] = {origin + 2, origin};
        reject(touching_points, {{ring, {}}}, "large nonadjacent edge contact");
    }

    // The same indexed ring has both an adjacent overlap and a crossing.
    // Its original starting vertex determines which diagnostic wins; a faster
    // spatial traversal must not change that diagnostic precedence.
    std::vector<Point> diagnostic_points;
    const auto diagnostic_ring = square(diagnostic_points, 0, 0, 4, 16);
    for (std::size_t rotation : {0U, 16U, 32U, 48U}) {
        auto ring = diagnostic_ring;
        std::swap(ring[1], ring[2]);
        std::swap(ring[32], ring[63]);
        std::rotate(ring.begin(),
                    ring.begin() + static_cast<std::ptrdiff_t>(rotation),
                    ring.end());
        Triangulator triangulator;
        configure_strict(triangulator);
        bool rejected = false;
        try {
            triangulate_polygon(triangulator, diagnostic_points, ring);
        } catch (const PolygonValidationError& error) {
            rejected = true;
            const auto expected = rotation == 0
                                      ? PolygonErrorKind::OverlappingEdges
                                      : PolygonErrorKind::SelfIntersection;
            require(error.errors.front().kind == expected,
                    "indexed ring changed rejection precedence");
        }
        require(rejected, "indexed ring accepted multiple defects");
    }

    std::vector<Point> points;
    const auto outer = square(points, -256, -256, 16, 32);
    const auto hole = square(points, -128, -128, 4, 16);
    Triangulator triangulator;
    const auto triangles =
        triangulate_polygon(triangulator, points, outer, {hole});
    require_valid_polygon_mesh(points, triangles, outer, {hole},
                               "large polygon with indexed hole");
    reject(points, {{outer, {}}, {hole, {}}}, "large nested outer domains");

    const auto overlapping = square(points, -96, -96, 4, 16);
    reject(points, {{outer, {hole, overlapping}}}, "large intersecting holes");
    const auto touching = square(points, -256, 0, 4, 16);
    reject(points, {{outer, {touching}}}, "large hole touching outer boundary");
    const auto crossing = square(points, 224, 0, 4, 16);
    reject(points, {{outer, {crossing}}}, "large hole crossing outer boundary");

    // Reuse a large outer index for many disjoint holes, including reversed
    // input windings. Bounding-box filters must preserve boundary contacts
    // and nested-hole rejection, not merely separated valid rings.
    std::vector<Point> many_points;
    auto many_outer = square(many_points, 0, 0, 32, 32);
    std::vector<std::vector<std::uint32_t>> many_holes;
    for (int y = 0; y < 8; ++y) {
        for (int x = 0; x < 8; ++x) {
            many_holes.push_back(
                square(many_points, 40 + 100 * x, 40 + 100 * y, 1, 16));
        }
    }
    for (int winding = 0; winding < 2; ++winding) {
        const auto mesh = triangulate_polygon(triangulator, many_points,
                                              many_outer, many_holes);
        require_valid_polygon_mesh(many_points, mesh, many_outer, many_holes,
                                   "cached many-hole validation");
        std::reverse(many_outer.begin(), many_outer.end());
        for (auto& ring : many_holes) {
            std::reverse(ring.begin(), ring.end());
        }
    }
    auto corner_holes = many_holes;
    corner_holes.push_back(square(many_points, 56, 56, 2, 1));
    configure(triangulator, 1, ResultDetail::Full);
    triangulator.set_points(many_points);
    triangulator.set_polygons({{many_outer, corner_holes}});
    const auto corner_mesh = triangulator.triangulate();
    PolygonDomain canonical{many_outer, corner_holes};
    for (auto& ring : canonical.holes)
        for (auto& v : ring)
            v = corner_mesh.representatives[v];
    require_valid_polygon_mesh(many_points, corner_mesh.triangles,
                               canonical.outer_ring, canonical.holes,
                               "indexed holes meet at a shared vertex");
    require_exported_adjacency(corner_mesh, "indexed hole contact adjacency");
    auto nested_holes = many_holes;
    nested_holes.push_back(square(many_points, 44, 44, 2, 1));
    reject(many_points, {{many_outer, nested_holes}},
           "nested hole after bounds filtering");
    auto outside_holes = many_holes;
    outside_holes.push_back(square(many_points, 2000, 2000, 2, 1));
    reject(many_points, {{many_outer, outside_holes}},
           "disjoint hole outside outer ring");

    // Long spikes have many overlapping edge boxes, which used to make
    // validation quadratic. Validate a star with thousands of spikes.
    std::vector<Point> star_points;
    std::vector<std::uint32_t> star;
    constexpr int kSpikes = 4000;
    for (int i = 0; i < 2 * kSpikes; ++i) {
        const double angle = 3.14159265358979323846 * i / kSpikes;
        const double radius = i % 2 == 0 ? 14000.0 : 7000.0;
        star.push_back(static_cast<std::uint32_t>(star_points.size()));
        star_points.push_back({
            static_cast<std::int32_t>(std::lround(radius * std::cos(angle))),
            static_cast<std::int32_t>(std::lround(radius * std::sin(angle))),
        });
    }
    Triangulator star_triangulator;
    configure_strict(star_triangulator);
    star_triangulator.set_points(star_points);
    star_triangulator.set_polygons({{star, {}}});
    require(star_triangulator.triangulate().triangles.size() == star.size() - 2,
            "spiky star polygon");
    std::swap(star[kSpikes], star[kSpikes + 2]);
    reject(star_points, {{star, {}}}, "spiky star with crossed spikes");
}

void test_invalid_batched_domains() {
    const auto reject = [](const std::vector<Point>& points,
                           std::vector<PolygonDomain> domains,
                           const char* label) {
        Triangulator triangulator;
        configure_strict(triangulator);
        triangulator.set_points(points);
        triangulator.set_polygons(std::move(domains));
        require_invalid([&] { triangulator.triangulate(); }, label);
        require_throws<std::logic_error>([&] { triangulator.triangulate(); },
                                         "retry after invalid batched domain");
    };

    reject({{0, 0},
            {10, 0},
            {10, 10},
            {0, 10},
            {5, 0},
            {15, 0},
            {15, 10},
            {5, 10}},
           {{{0, 1, 2, 3}, {}}, {{4, 5, 6, 7}, {}}},
           "overlapping outer domains");
    reject({{0, 0}, {10, 0}, {10, 10}, {0, 10}, {2, 2}, {8, 2}, {8, 8}, {2, 8}},
           {{{0, 1, 2, 3}, {}}, {{4, 5, 6, 7}, {}}}, "nested outer domains");
}

// Checks that a batch is accepted and its mesh covers each polygon once.
void require_domains_accepted(const std::vector<Point>& points,
                              const std::vector<PolygonDomain>& domains,
                              const std::string& label) {
    benchmark_support::Exact expected = 0;
    const auto ring_area = [&](const std::vector<std::uint32_t>& ring) {
        benchmark_support::Exact area = 0;
        for (std::size_t i = 1; i + 1 < ring.size(); ++i) {
            area += benchmark_support::orient(points[ring[0]], points[ring[i]],
                                              points[ring[i + 1]]);
        }
        return area < 0 ? -area : area;
    };
    for (const PolygonDomain& domain : domains) {
        expected += ring_area(domain.outer_ring);
        for (const auto& hole : domain.holes)
            expected -= ring_area(hole);
    }
    Triangulator triangulator;
    configure(triangulator, 1, ResultDetail::Full);
    triangulator.set_points(points);
    triangulator.set_polygons(domains);
    const auto result = triangulator.triangulate();
    require(result.polygon_errors.empty(),
            label + ": rejected: " +
                (result.polygon_errors.empty()
                     ? std::string()
                     : to_string(result.polygon_errors[0])));
    benchmark_support::Exact area = 0;
    for (const Triangle& t : result.triangles) {
        area +=
            benchmark_support::orient(points[t.i0], points[t.i1], points[t.i2]);
    }
    require(area == expected, label + ": wrong area");
    require_exported_adjacency(result, label);
}

void test_touching_polygon_domains() {
    using Rings = std::vector<std::vector<Point>>;
    const auto box = [](int x0, int y0, int x1, int y1) {
        return std::vector<Point>{{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}};
    };
    struct Case {
        const char* label;
        std::vector<Rings> polygons;
        bool valid;
    };
    const auto a = box(0, 0, 10, 10);
    const std::vector<Case> cases = {
        {"shared wall", {{a}, {box(10, 0, 20, 10)}}, true},
        {"part of a wall", {{a}, {box(10, 2, 20, 8)}}, true},
        {"offset wall", {{a}, {box(10, 5, 20, 15)}}, true},
        {"shared corner", {{a}, {box(10, 10, 20, 20)}}, true},
        {"corner on an edge", {{a}, {{{10, 5}, {20, 0}, {20, 10}}}}, true},
        {"four around a point",
         {{a},
          {box(10, 0, 20, 10)},
          {box(10, 10, 20, 20)},
          {box(0, 10, 10, 20)}},
         true},
        // The enclosed courtyard belongs to no polygon.
        {"courtyard",
         {{box(0, 0, 30, 10)},
          {box(0, 20, 30, 30)},
          {box(0, 10, 10, 20)},
          {box(20, 10, 30, 20)}},
         true},
        {"courtyard closed by corners",
         {{box(10, 0, 20, 10)},
          {box(20, 10, 30, 20)},
          {box(10, 20, 20, 30)},
          {box(0, 10, 10, 20)}},
         true},
        {"island in a hole",
         {{box(0, 0, 40, 40), box(10, 10, 30, 30)}, {box(15, 15, 25, 25)}},
         true},
        {"island listed first",
         {{box(15, 15, 25, 25)}, {box(0, 0, 40, 40), box(10, 10, 30, 30)}},
         true},
        {"island filling its hole",
         {{box(0, 0, 40, 40), box(10, 10, 30, 30)}, {box(10, 10, 30, 30)}},
         true},
        {"island splitting its hole",
         {{box(0, 0, 40, 40), box(10, 10, 30, 30)}, {box(18, 10, 22, 30)}},
         true},
        {"island touching a hole corner",
         {{box(0, 0, 40, 40), box(10, 10, 30, 30)},
          {{{10, 10}, {20, 12}, {12, 20}}}},
         true},
        {"identical", {{a}, {a}}, false},
        {"inside", {{a}, {box(2, 2, 8, 8)}}, false},
        {"inside sharing a wall", {{a}, {box(0, 2, 8, 8)}}, false},
        {"inside sharing a corner", {{a}, {{{0, 0}, {6, 3}, {3, 6}}}}, false},
        {"inside touching an edge", {{a}, {{{0, 5}, {6, 3}, {6, 7}}}}, false},
        {"containing sharing a wall", {{a}, {box(0, -5, 20, 20)}}, false},
        {"crossing through vertices",
         {{a}, {{{0, 0}, {10, 10}, {-5, 20}}}},
         false},
        // Every vertex of each is on the other, but they overlap.
        {"star of two triangles",
         {{{{0, 0}, {12, 0}, {6, 12}}}, {{{3, 6}, {9, 6}, {6, 0}}}},
         false},
        {"overlapping a hole wall",
         {{box(0, 0, 40, 40), box(10, 10, 30, 30)}, {box(10, 10, 31, 30)}},
         false},
        {"covering a hole",
         {{box(0, 0, 40, 40), box(10, 10, 30, 30)}, {box(0, 0, 40, 40)}},
         false},
    };
    for (const Case& test : cases) {
        for (std::uint32_t variant = 0; variant < 24; ++variant) {
            // The large scale selects wide predicates where they exist.
            std::int32_t scale = variant & 1U ? 1000003 : 1;
#if !defined(__SIZEOF_INT128__)
            scale = 1;
#endif
            std::vector<Point> points;
            std::vector<PolygonDomain> domains;
            for (const Rings& rings : test.polygons) {
                PolygonDomain domain;
                for (std::size_t r = 0; r < rings.size(); ++r) {
                    std::vector<std::uint32_t> ring;
                    for (Point p : rings[r]) {
                        if (variant & 2U)
                            std::swap(p.x, p.y);
                        ring.push_back(
                            static_cast<std::uint32_t>(points.size()));
                        points.push_back({p.x * scale, p.y * scale});
                    }
                    std::rotate(ring.begin(), ring.begin() + variant / 8,
                                ring.end());
                    if ((variant & 4U) != 0)
                        std::reverse(ring.begin(), ring.end());
                    if (r == 0)
                        domain.outer_ring = ring;
                    else
                        domain.holes.push_back(ring);
                }
                domains.push_back(domain);
            }
            if (test.valid) {
                require_domains_accepted(points, domains, test.label);
                continue;
            }
            Triangulator triangulator;
            triangulator.set_points(points);
            triangulator.set_polygons(domains);
            const auto errors = triangulator.triangulate().polygon_errors;
            require(errors.size() == 1 &&
                        errors[0].kind == PolygonErrorKind::PolygonsOverlap &&
                        errors[0].at.polygon == 1 &&
                        errors[0].other.polygon == 0,
                    std::string(test.label) + ": overlap was not reported");
        }
    }

    // A large grid of cells sharing every wall, plus one overlapping cell.
    std::vector<Point> points;
    std::vector<PolygonDomain> domains;
    constexpr int side = 60;
    const auto add = [&](const std::vector<Point>& ring) {
        PolygonDomain domain;
        for (const Point p : ring) {
            domain.outer_ring.push_back(
                static_cast<std::uint32_t>(points.size()));
            points.push_back(p);
        }
        domains.push_back(domain);
    };
    for (int y = 0; y < side; ++y) {
        for (int x = 0; x < side; ++x) {
            add(box(10 * x, 10 * y, 10 * x + 10, 10 * y + 10));
        }
    }
    require_domains_accepted(points, domains, "grid of shared walls");
    add(box(5, 5, 15, 15));
    Triangulator triangulator;
    triangulator.set_points(points);
    triangulator.set_polygons(domains);
    const auto result = triangulator.triangulate();
    require(result.polygon_errors.size() == 1 &&
                result.polygon_errors[0].at.polygon == side * side &&
                result.polygon_errors[0].other.polygon == 0,
            "overlapping grid cell was not reported");
    // Its corners are inside valid cells but must not refine them.
    require(result.triangles.size() == 2 * side * side,
            "skipped cell's points changed the mesh");
}

void test_skipped_polygon_points() {
    const std::vector<Point> points = {
        {0, 0},   {100, 0},  {100, 100}, {0, 100},  // A valid square.
        {50, 50}, {150, 50}, {150, 150},            // Overlaps it.
        {30, 20},                                   // Not in any polygon.
        {20, 70},                                   // Listed by both.
        {60, 70},                                   // The end of a constraint.
    };
    const std::vector<PolygonDomain> polygons = {
        {{0, 1, 2, 3}, {}}, {{4, 5, 6, 8, 9}, {}}, {{8, 8, 8}, {}}};
    for (const bool constrained : {false, true}) {
        Triangulator triangulator;
        configure(triangulator, 1, ResultDetail::Full);
        triangulator.set_points(points);
        if (constrained)
            triangulator.set_constraints({{7, 9}});
        triangulator.set_polygons(polygons);
        const auto result = triangulator.triangulate();
        std::array<bool, 10> used{};
        for (const Triangle& t : result.triangles) {
            used[t.i0] = used[t.i1] = used[t.i2] = true;
        }
        require(result.polygon_errors.size() == 2 && used[0] && used[7] &&
                    !used[4] && !used[5] && !used[6] && !used[8] &&
                    used[9] == constrained,
                "skipped polygon's points were kept, or others dropped");
        require(result.hull == std::vector<std::uint32_t>({0, 1, 2, 3}) &&
                    result.report.unique_points == 10 &&
                    result.report.collapsed_points == 0 &&
                    result.representatives.size() == 10,
                "skipped polygon's points changed the result's other fields");
        require_exported_adjacency(result, "skipped polygon's points");
    }

    // Too few points for any mesh: report, do not throw.
    for (const std::vector<Point>& few :
         std::vector<std::vector<Point>>{{},
                                         {{1, 1}},
                                         {{1, 1}, {2, 2}},
                                         {{1, 1}, {1, 1}, {1, 1}, {2, 2}}}) {
        for (const auto detail :
             {ResultDetail::Full, ResultDetail::Triangles}) {
            std::vector<std::uint32_t> ring(few.size());
            std::iota(ring.begin(), ring.end(), 0);
            Triangulator triangulator;
            configure(triangulator, 1, detail);
            triangulator.set_points(few);
            triangulator.set_polygons({{ring, {}}});
            const auto result = triangulator.triangulate();
            require(result.triangles.empty() && result.hull.empty() &&
                        result.polygon_errors.size() == 1 &&
                        result.polygon_errors[0].kind ==
                            PolygonErrorKind::TooFewVertices,
                    "degenerate polygon was not reported");
            configure_strict(triangulator);
            triangulator.set_points(few);
            triangulator.set_polygons({{ring, {}}});
            require_invalid([&] { triangulator.triangulate(); },
                            "degenerate polygon in strict mode");
            triangulator.set_points(few);
            require_invalid([&] { triangulator.triangulate(); },
                            "too few points without polygons");
        }
    }

    // One stray coordinate is blamed on its own polygon.
    constexpr auto low = std::numeric_limits<std::int32_t>::min();
    constexpr auto high = std::numeric_limits<std::int32_t>::max();
    const std::vector<Point> stray = {{0, 0},  {9, 0},     {0, 9},
                                      {20, 5}, {30, 5},    {high, low},
                                      {30, 9}, {low, high}};
    Triangulator triangulator;
    configure(triangulator, 1, ResultDetail::Full);
    triangulator.set_points(stray);
    triangulator.set_polygons({{{0, 1, 2}, {}}, {{3, 4, 5, 6}, {}}});
    // Point 7 is in no polygon, so the range is still exceeded.
    require_invalid([&] { triangulator.triangulate(); }, "stray loose point");
    triangulator.set_points({stray.begin(), stray.end() - 1});
    triangulator.set_polygons(
        {{{0, 1, 2}, {}}, {{3, 4, 5, 6}, {}}, {{0, 2}, {}}});
    const auto result = triangulator.triangulate();
    require(result.triangles.size() == 1 && result.polygon_errors.size() == 2 &&
                result.polygon_errors[0].kind ==
                    PolygonErrorKind::CoordinateRange &&
                result.polygon_errors[0].at.polygon == 1 &&
                result.polygon_errors[0].at.vertex == 2 &&
                result.polygon_errors[0].location->x == high &&
                result.polygon_errors[1].at.polygon == 2 &&
                result.hull == std::vector<std::uint32_t>({0, 1, 2}) &&
                result.representatives.size() == 7,
            "stray coordinate was not blamed on its polygon");
}

void test_invalid_inputs() {
    Triangulator triangulator;
    const std::vector<FloatPoint> valid_float_triangle = {
        {0.0F, 0.0F},
        {1.0F, 0.0F},
        {0.0F, 1.0F},
    };
    const auto require_invalid_options = [&](const QuantizationOptions& options,
                                             const char* label) {
        require_invalid(
            [&] {
                quantize_and_triangulate(triangulator, valid_float_triangle,
                                         options);
            },
            label);
    };
    require_invalid([&] { triangulate_points(triangulator, {{0, 0}, {1, 1}}); },
                    "fewer than three points");
    require_invalid(
        [&] {
            triangulate_points(triangulator, {{0, 0}, {0, 0}, {1, 1}, {1, 1}});
        },
        "fewer than three unique points");
    require_invalid(
        [&] {
            quantize_and_triangulate(
                triangulator,
                std::vector<FloatPoint>{{0.0F, 0.0F}, {1.0F, 1.0F}});
        },
        "fewer than three float points");
    require_invalid(
        [&] {
            quantize_and_triangulate(
                triangulator,
                std::vector<FloatPoint>{
                    {0.0F, 0.0F},
                    {1.0F, 0.0F},
                    {std::numeric_limits<float>::quiet_NaN(), 1.0F},
                });
        },
        "NaN float coordinate");
    require_invalid(
        [&] {
            quantize_and_triangulate(
                triangulator,
                std::vector<FloatPoint>{
                    {0.0F, 0.0F},
                    {1.0F, 0.0F},
                    {0.0F, std::numeric_limits<float>::infinity()},
                });
        },
        "infinite float coordinate");
    const double maximum_double = std::numeric_limits<double>::max();
    require_invalid(
        [&] {
            (void)quantize({
                {-maximum_double, 0.0},
                {0.0, 0.0},
                {maximum_double, 0.0},
            });
        },
        "overflowing automatic quantization span");
    for (const double extent :
         {1e-310, std::numeric_limits<double>::denorm_min()}) {
        require_invalid(
            [&] { (void)quantize({{0.0, 0.0}, {extent, 0.0}, {0.0, extent}}); },
            "overflowing automatic quantization scale");
    }
    const auto coincident_tiny = quantize({{1e-310, 1e-310}});
    require(coincident_tiny.report.scale == 0.0 &&
                coincident_tiny.report.max_coordinate_error == 0.0,
            "zero-span tiny input should remain quantizable");
    QuantizationOptions invalid_grid;
    invalid_grid.mode = QuantizationMode::GridStep;
    require_invalid_options(invalid_grid, "zero quantization grid step");
    QuantizationOptions invalid_fixed;
    invalid_fixed.mode = QuantizationMode::FixedScale;
    invalid_fixed.origin_x = 0.0;
    invalid_fixed.origin_y = 0.0;
    invalid_fixed.scale = -1.0;
    require_invalid_options(invalid_fixed, "negative fixed quantization scale");
    QuantizationOptions invalid_error;
    invalid_error.max_coordinate_error =
        std::numeric_limits<double>::quiet_NaN();
    require_invalid_options(invalid_error,
                            "non-finite maximum quantization error");
    QuantizationOptions invalid_mode;
    invalid_mode.mode = static_cast<QuantizationMode>(255);
    require_invalid_options(invalid_mode, "unknown quantization mode");
    QuantizationOptions invalid_collision_policy;
    invalid_collision_policy.collision_policy =
        static_cast<QuantizationCollisionPolicy>(255);
    require_invalid_options(invalid_collision_policy,
                            "unknown quantization collision policy");
    const float maximum = std::numeric_limits<float>::max();
    require_invalid(
        [&] {
            quantize_and_triangulate(triangulator, std::vector<FloatPoint>{
                                                       {-maximum, 0.0F},
                                                       {0.0F, 0.0F},
                                                       {1.0F, 0.0F},
                                                       {2.0F, 0.0F},
                                                   });
        },
        "fewer than three unique quantized float points");
#if defined(__SIZEOF_INT128__)
    require_invalid(
        [&] {
            triangulate_points(triangulator,
                               {
                                   {
                                       std::numeric_limits<std::int32_t>::min(),
                                       std::numeric_limits<std::int32_t>::min(),
                                   },
                                   {
                                       std::numeric_limits<std::int32_t>::max(),
                                       std::numeric_limits<std::int32_t>::min(),
                                   },
                                   {
                                       std::numeric_limits<std::int32_t>::min(),
                                       std::numeric_limits<std::int32_t>::max(),
                                   },
                               });
        },
        "unsupported full int32 square");
#endif
}

}  // namespace
}  // namespace delaunay32

int main() {
    try {
        delaunay32::test_mesh_validator_rejects_incomplete_mesh();
        delaunay32::test_predicate_selection();
        delaunay32::test_deterministic_cases();
        delaunay32::test_merged_hull_extrema();
        delaunay32::test_full_integer_result();
        delaunay32::test_explicit_quantization();
        delaunay32::test_quantization_options();
        delaunay32::test_quantization_collisions();
        delaunay32::test_quantized_full_result();
        delaunay32::test_quantized_parallel();
        delaunay32::test_quantized_collinear_input();
        delaunay32::test_duplicates();
        delaunay32::test_morton_key_ranges_and_reuse();
        delaunay32::test_collinear_input();
        delaunay32::test_wide_predicates();
        delaunay32::test_single_constraint_recovery();
        delaunay32::test_constrained_random_cases();
        delaunay32::test_multiple_constraints();
        delaunay32::test_collinear_constraint_chain();
        delaunay32::test_constraint_cycle();
        delaunay32::test_constraint_split_at_unconnected_site();
        delaunay32::test_constraints_meet_at_existing_site();
        delaunay32::test_constrained_duplicates_and_empty_input();
        delaunay32::test_collinear_constrained_input();
        delaunay32::test_parallel_constraints();
        delaunay32::test_invalid_constraints();
        delaunay32::test_polygon_outer_domains();
        delaunay32::test_polygon_holes_and_boundary_chains();
        delaunay32::test_polygon_duplicate_representatives();
        delaunay32::test_polygon_radial_cases();
        delaunay32::test_parallel_polygon();
        delaunay32::test_invalid_polygons();
        delaunay32::test_polygon_error_reports();
        delaunay32::test_polygon_vertex_contacts();
        delaunay32::test_parallel_polygon_vertex_contact();
        delaunay32::test_invalid_polygon_contacts();
        delaunay32::test_vertex_on_edge_contacts();
        delaunay32::test_stateful_api_lifecycle();
        delaunay32::test_geometry_setter_replacement_and_clearing();
        delaunay32::test_batched_polygon_domains();
        delaunay32::test_polygon_clipping_across_standalone_constraints();
        delaunay32::test_large_polygon_validation();
        delaunay32::test_invalid_batched_domains();
        delaunay32::test_touching_polygon_domains();
        delaunay32::test_skipped_polygon_points();
        delaunay32::test_invalid_inputs();
        std::cout
            << "validation passed: deterministic, duplicate, collinear, "
               "stateful integer API, explicit quantization, full results, "
               "predicate-width, constrained, polygon, and parallel cases\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "validation failed: " << error.what() << '\n';
        return 1;
    }
}
