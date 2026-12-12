// SPDX-License-Identifier: MIT

#include "triangulator_impl.hpp"

#include <algorithm>
#include <vector>

namespace delaunay32 {
using detail::ThreadBarrier;

// Face discovery and materialization are isolated from the topology kernel.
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
    //
    // Contiguous range partitions keep the face order deterministic. A face is
    // owned by its smallest dart index, so the scan never mutates shared state.
    const auto run = [&](std::size_t worker_index) {
        std::vector<Triangle>& buffer = worker_index == 0
                                            ? triangles_out_
                                            : export_scratch_[worker_index];
        try {
            buffer.clear();
            buffer.reserve(points_.size() * 2 / worker_count + 1);
            const std::size_t first_range =
                arena_.ranges.size() * worker_index / worker_count;
            const std::size_t last_range =
                arena_.ranges.size() * (worker_index + 1) / worker_count;
            for (std::size_t index = first_range; index < last_range; ++index) {
                const EdgeRange range = arena_.ranges[index];
                const std::uint32_t* const ranks = export_ranks();
                std::uint32_t second = 0;
                std::uint32_t third = 0;
                for (std::uint32_t start = range.first;
                     start < range.last;
                     ++start) {
                    if (find_export_face(start, second, third, ranks)) {
                        buffer.push_back({
                            points_[org(start)].original,
                            points_[org(second)].original,
                            points_[org(third)].original,
                        });
                    }
                }
            }
            offsets[worker_index + 1] = buffer.size();
            if (!barrier.wait()) {
                return;
            }
            if (worker_index == 0) {
                for (std::size_t i = 0; i < worker_count; ++i) {
                    offsets[i + 1] += offsets[i];
                }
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

}  // namespace delaunay32
