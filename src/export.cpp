// SPDX-License-Identifier: MIT

#include "triangulator_impl.hpp"

#include <algorithm>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace delaunay32 {
using detail::ThreadBarrier;

// Face discovery and materialization are isolated from the topology kernel.
// Both exporters split the edge ranges into contiguous worker slices, so face
// order is deterministic. A face is owned by its lowest-ranked dart, so the
// scans never mutate shared state.
void Triangulator::Impl::mark_outer_face() {
    std::uint32_t outer = outer_seed_;
    do {
        arena_.origin[outer] |= kVisitedBit;
        outer = lnext(outer);
    } while (outer != outer_seed_);
}

void Triangulator::Impl::finish_triangle_export() {
    mark_outer_face();
    const std::size_t worker_count = range_workers();
    export_scratch_.resize(worker_count);
    triangles_out_.clear();
    std::vector<std::size_t> offsets(worker_count + 1, 0);
    ThreadBarrier barrier(worker_count);

    // Worker 0 writes its faces straight into the output; the others buffer
    // theirs and copy them behind it once the total is known:
    //
    //   face walks -> worker 0 prefix sum/resize -> contiguous copies
    const auto run = [&](std::size_t worker_index) {
        std::vector<Triangle>& buffer = worker_index == 0
                                            ? triangles_out_
                                            : export_scratch_[worker_index];
        try {
            buffer.clear();
            buffer.reserve(points_.size() * 2 / worker_count + 1);
            for_each_export_face(
                worker_index, worker_count,
                [&](std::uint32_t a, std::uint32_t b, std::uint32_t c) {
                    buffer.push_back({
                        points_[org(a)].original,
                        points_[org(b)].original,
                        points_[org(c)].original,
                    });
                });
            offsets[worker_index + 1] = buffer.size();
            if (!barrier.wait()) {
                return;
            }
            if (worker_index == 0) {
                std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
                triangles_out_.resize(offsets.back());
            }
            if (!barrier.wait()) {
                return;
            }
            if (worker_index != 0) {
                std::copy(
                    buffer.begin(),
                    buffer.end(),
                    triangles_out_.begin() +
                        static_cast<std::ptrdiff_t>(offsets[worker_index]));
                buffer.clear();
            }
        } catch (...) {
            barrier.abort();
            throw;
        }
    };
    run_workers(worker_count, run);
}

std::size_t Triangulator::Impl::checked_flat_edge_count(
    std::size_t triangle_count) {
    if (triangle_count > std::numeric_limits<std::uint32_t>::max() / 3) {
        throw std::length_error("internal halfedge index range exceeded");
    }
    return triangle_count * 3;
}

void Triangulator::Impl::export_hull() {
    std::uint32_t outer = outer_seed_;
    do {
        const std::uint32_t point = org(outer) & kIndexMask;
        hull_out_.push_back(points_[point].original);
        outer = lnext(outer);
    } while (outer != outer_seed_);

    // The outer face visits both sides of every edge of a collinear input,
    // and each hull vertex of any other input once.
    if (hull_out_.size() > points_.size()) {
        const auto endpoints = std::minmax_element(
            points_.begin(), points_.end(), SiteLessXY{});
        hull_out_ = {
            endpoints.first->original,
            endpoints.second->original,
        };
        return;
    }

    // lnext traverses the outer face clockwise. Public hull indices are
    // counterclockwise and start at the lowest original input index.
    std::reverse(hull_out_.begin(), hull_out_.end());
    const auto start = std::min_element(
        hull_out_.begin(), hull_out_.end());
    std::rotate(hull_out_.begin(), start, hull_out_.end());
}

void Triangulator::Impl::finish_full_export() {
    mark_outer_face();
    const std::size_t worker_count = range_workers();
    triangles_out_.clear();
    halfedges_out_.clear();
    hull_out_.clear();
    std::vector<std::size_t> offsets(worker_count + 1, 0);
    ThreadBarrier barrier(worker_count);

    // Faces are first stored as dart triples. Once discovery is complete,
    // arena_.next becomes a dense dart-to-output-edge map. Outer and clipped
    // faces carry kVisitedBit, so their darts are never looked up.
    //
    //   worker 0 appends / others count -> prefix sum and resize
    //     -> others store their faces -> map darts -> convert to indices
    //     and halfedges
    const auto run = [&](std::size_t worker_index) {
        try {
            const auto for_each_face = [&](const auto& visit) {
                for_each_export_face(worker_index, worker_count, visit);
            };
            std::size_t count = 0;
            if (worker_index == 0) {
                triangles_out_.reserve(points_.size() * 2 / worker_count + 1);
                for_each_face([&](std::uint32_t a, std::uint32_t b,
                                  std::uint32_t c) {
                    triangles_out_.push_back({a, b, c});
                });
                count = triangles_out_.size();
            } else {
                for_each_face([&](std::uint32_t, std::uint32_t,
                                  std::uint32_t) { ++count; });
            }
            offsets[worker_index + 1] = count;
            if (!barrier.wait()) {
                return;
            }
            if (worker_index == 0) {
                std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
                triangles_out_.resize(offsets.back());
                halfedges_out_.resize(checked_flat_edge_count(offsets.back()));
            }
            if (!barrier.wait()) {
                return;
            }
            if (worker_index != 0) {
                std::size_t triangle = offsets[worker_index];
                for_each_face([&](std::uint32_t a, std::uint32_t b,
                                  std::uint32_t c) {
                    triangles_out_[triangle++] = {a, b, c};
                });
            }
            if (!barrier.wait()) {
                return;
            }
            // Face discovery reads arena_.next, so the map waits until every
            // worker has finished scanning.
            for (std::size_t i = offsets[worker_index];
                 i < offsets[worker_index + 1];
                 ++i) {
                const Triangle& triangle = triangles_out_[i];
                const auto flat_edge = static_cast<std::uint32_t>(i * 3);
                arena_.next[triangle.i0] = flat_edge;
                arena_.next[triangle.i1] = flat_edge + 1U;
                arena_.next[triangle.i2] = flat_edge + 2U;
            }
            if (!barrier.wait()) {
                return;
            }
            for (std::size_t i = offsets[worker_index];
                 i < offsets[worker_index + 1];
                 ++i) {
                Triangle& triangle = triangles_out_[i];
                std::size_t flat_edge = i * 3;
                for (const std::uint32_t dart :
                     {triangle.i0, triangle.i1, triangle.i2}) {
                    const std::uint32_t opposite = sym(dart);
                    halfedges_out_[flat_edge++] =
                        (arena_.origin[opposite] & kVisitedBit) != 0
                            ? -1
                            : static_cast<std::int64_t>(arena_.next[opposite]);
                }
                triangle = {
                    points_[org(triangle.i0)].original,
                    points_[org(triangle.i1)].original,
                    points_[org(triangle.i2)].original,
                };
            }
        } catch (...) {
            barrier.abort();
            throw;
        }
    };
    run_workers(worker_count, run);
    export_hull();
}

TriangulationResult Triangulator::Impl::make_result(
    PredicateWidth predicate_width,
    std::vector<std::uint32_t>&& representatives) {
    TriangulationResult result;
    result.triangles = std::move(triangles_out_);
    result.halfedges = std::move(halfedges_out_);
    result.hull = std::move(hull_out_);
    result.representatives = std::move(representatives);
    result.report.predicate_width = predicate_width;
    result.report.actual_thread_count = active_thread_count_;
    result.report.input_points = input_point_count_;
    return result;
}

}  // namespace delaunay32
