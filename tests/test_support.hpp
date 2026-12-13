// SPDX-License-Identifier: MIT

#pragma once

#include "support.hpp"

#include "delaunay32/delaunay.hpp"

#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

// Helpers shared by the core test programs.
namespace delaunay32::test_support {

inline void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

template <typename Exception, typename Operation>
void require_throws(Operation&& operation, const std::string& label) {
    try {
        operation();
    } catch (const Exception&) {
        return;
    }
    throw std::runtime_error(label + ": expected exception was not thrown");
}

template <typename Operation>
void require_invalid(Operation&& operation, const std::string& label) {
    require_throws<std::invalid_argument>(operation, label);
}

inline void configure(Triangulator& triangulator, std::size_t thread_count,
                      ResultDetail detail = ResultDetail::Triangles) {
    TriangulationOptions options;
    options.thread_count = thread_count;
    options.result_detail = detail;
    triangulator.set_options(options);
}

inline std::vector<Triangle> triangulate_points(
    Triangulator& triangulator, const std::vector<Point>& points) {
    triangulator.set_points(points);
    return triangulator.triangulate().triangles;
}

inline TriangulationResult triangulate_full(Triangulator& triangulator,
                                            const std::vector<Point>& points,
                                            std::size_t thread_count = 1) {
    configure(triangulator, thread_count, ResultDetail::Full);
    triangulator.set_points(points);
    return triangulator.triangulate();
}

inline bool all_collinear(const std::vector<Point>& points) {
    for (std::size_t i = 2; i < points.size(); ++i) {
        if (benchmark_support::orient(points[0], points[1], points[i]) != 0) {
            return false;
        }
    }
    return true;
}

// A Delaunay mesh of counterclockwise triangles; empty only for collinear
// input.
inline void require_valid_mesh(const std::vector<Point>& points,
                               const std::vector<Triangle>& triangles,
                               const std::string& label) {
    if (triangles.empty()) {
        require(all_collinear(points), label + ": unexpected empty mesh");
        return;
    }
    std::string error;
    require(benchmark_support::validate_mesh(points, triangles, error),
            label + ": " + error);
    for (const Triangle& triangle : triangles) {
        require(
            benchmark_support::orient(points[triangle.i0], points[triangle.i1],
                                      points[triangle.i2]) > 0,
            label + ": triangle is not counterclockwise");
    }
}

}  // namespace delaunay32::test_support
