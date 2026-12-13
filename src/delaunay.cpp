// SPDX-License-Identifier: MIT

#include "triangulator_impl.hpp"
#include "predicates.hpp"

#include <algorithm>
#include <limits>
#include <memory>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

namespace delaunay32 {
using detail::ThreadBarrier;

// Public entry points, input normalization, and Morton ordering live here.

Triangulator::Triangulator() = default;
Triangulator::~Triangulator() = default;
Triangulator::Triangulator(Triangulator&&) noexcept = default;
Triangulator& Triangulator::operator=(Triangulator&&) noexcept = default;

Triangulator::Impl& Triangulator::implementation() {
    // Lazy ownership also lets a moved-from instance start another problem.
    if (!impl_) {
        impl_ = std::make_unique<Impl>();
    }
    return *impl_;
}

void Triangulator::set_options(TriangulationOptions options) {
    implementation().set_options(options);
}

void Triangulator::set_points(const std::vector<Point>& points) {
    implementation().set_points(points);
}

void Triangulator::set_constraints(std::vector<Constraint> constraints) {
    implementation().set_constraints(std::move(constraints));
}

void Triangulator::set_polygons(std::vector<PolygonDomain> polygons) {
    implementation().set_polygons(std::move(polygons));
}

TriangulationResult Triangulator::triangulate() {
    return implementation().triangulate();
}

void Triangulator::Impl::require_point_count(std::size_t point_count) {
    if (point_count > kIndexMask) {
        throw std::invalid_argument("point count exceeds internal index range");
    }
}

void Triangulator::Impl::ensure_worker_team(std::size_t thread_count) {
    if (thread_count > 1 &&
        (worker_team_size_ != thread_count || worker_team_ == nullptr)) {
        worker_team_ = std::make_unique<detail::WorkerTeam>(thread_count);
        worker_team_size_ = thread_count;
        // Keep per-worker export buffers warm across multi-shot clients.
        export_scratch_.assign(thread_count, {});
    }
}

namespace detail {
namespace {

template <typename UnsignedWide>
bool product_fits(
    UnsignedWide lift_bound,
    UnsignedWide factor,
    UnsignedWide limit) noexcept {
    return factor == 0 || lift_bound <= limit / factor;
}

// Inner in-circle products and the completed determinant have different
// worst cases for thin domains, so both bounds must fit.
template <typename UnsignedWide>
bool predicates_fit_limit(
    UnsignedWide sx,
    UnsignedWide sy,
    UnsignedWide limit) noexcept {
    const UnsignedWide lift_bound = sx * sx + sy * sy;
    return product_fits(lift_bound, 2U * std::max(sx, sy), limit) &&
           product_fits(lift_bound, 6U * sx * sy, limit);
}

}  // namespace

PredicateWidth predicate_width_for_spans(
    std::uint64_t x_span,
    std::uint64_t y_span) noexcept {
#if defined(__SIZEOF_INT128__)
    using UnsignedWide = __uint128_t;
    constexpr std::uint64_t kMaxSpan = std::numeric_limits<std::uint32_t>::max();
#else
    using UnsignedWide = std::uint64_t;
    constexpr std::uint64_t kMaxSpan = 65535U;
#endif
    if (x_span > kMaxSpan || y_span > kMaxSpan) {
        return PredicateWidth::Unsupported;
    }
    const UnsignedWide sx = x_span;
    const UnsignedWide sy = y_span;
    const UnsignedWide lift_bound = sx * sx + sy * sy;
    const UnsignedWide signed64 =
        static_cast<UnsignedWide>(std::numeric_limits<std::int64_t>::max());
    if (2U * sx * sy > signed64) {
        return PredicateWidth::Unsupported;
    }
    if (lift_bound <= std::numeric_limits<std::uint32_t>::max() &&
        predicates_fit_limit(sx, sy, signed64)) {
        return PredicateWidth::Int64;
    }
#if defined(__SIZEOF_INT128__)
    constexpr UnsignedWide kSigned128Max = (UnsignedWide{1} << 127U) - 1U;
    if (lift_bound <= std::numeric_limits<std::uint64_t>::max() &&
        predicates_fit_limit(sx, sy, kSigned128Max)) {
        return PredicateWidth::Int128;
    }
#endif
    return PredicateWidth::Unsupported;
}

bool int64_wide_intermediates_for_spans(
    std::uint64_t x_span,
    std::uint64_t y_span) noexcept {
#if defined(__SIZEOF_INT128__)
    if (x_span > std::numeric_limits<std::uint32_t>::max() ||
        y_span > std::numeric_limits<std::uint32_t>::max()) {
        return false;
    }
    const __uint128_t sx = x_span;
    const __uint128_t sy = y_span;
    return product_fits(
        sx * sx + sy * sy,
        2U * std::max(sx, sy),
        static_cast<__uint128_t>(std::numeric_limits<std::int64_t>::max()));
#else
    (void)x_span;
    (void)y_span;
    return false;
#endif
}

}  // namespace detail

std::size_t Triangulator::Impl::planned_threads(std::size_t point_count) const {
    if (point_count < kParallelMinPoints) {
        return 1;
    }
    const std::size_t threads =
        thread_count_ != 0
            ? thread_count_
            : std::max<std::size_t>(1, std::thread::hardware_concurrency());
    return std::min(threads, kMaxParallelThreads);
}

void Triangulator::Impl::load_int_points(const std::vector<Point>& points) {
    points_.resize(points.size());
    for_slices(points_.size(), [&](std::size_t first, std::size_t last,
                                   std::size_t) {
        for (std::size_t i = first; i < last; ++i) {
            points_[i] = {
                points[i].x, points[i].y, static_cast<std::uint32_t>(i), 0};
        }
    });
    update_bounds();
}

void Triangulator::Impl::update_bounds() {
    struct Bounds {
        std::int32_t min_x, max_x, min_y, max_y;
    };
    const Bounds empty{
        std::numeric_limits<std::int32_t>::max(),
        std::numeric_limits<std::int32_t>::min(),
        std::numeric_limits<std::int32_t>::max(),
        std::numeric_limits<std::int32_t>::min(),
    };
    std::vector<Bounds> partial(planned_threads(points_.size()), empty);
    for_slices(points_.size(), [&](std::size_t first, std::size_t last,
                                   std::size_t worker) {
        Bounds bounds = empty;
        for (std::size_t i = first; i < last; ++i) {
            bounds.min_x = std::min(bounds.min_x, points_[i].x);
            bounds.max_x = std::max(bounds.max_x, points_[i].x);
            bounds.min_y = std::min(bounds.min_y, points_[i].y);
            bounds.max_y = std::max(bounds.max_y, points_[i].y);
        }
        partial[worker] = bounds;
    });
    Bounds total = empty;
    for (const Bounds& bounds : partial) {
        total.min_x = std::min(total.min_x, bounds.min_x);
        total.max_x = std::max(total.max_x, bounds.max_x);
        total.min_y = std::min(total.min_y, bounds.min_y);
        total.max_y = std::max(total.max_y, bounds.max_y);
    }
    if (points_.empty()) {
        total = {0, 0, 0, 0};
    }
    min_x_ = total.min_x;
    max_x_ = total.max_x;
    min_y_ = total.min_y;
    max_y_ = total.max_y;
}

PredicateWidth Triangulator::Impl::loaded_predicate_width() const {
    return detail::predicate_width_for_spans(
        static_cast<std::uint64_t>(std::int64_t{max_x_} - min_x_),
        static_cast<std::uint64_t>(std::int64_t{max_y_} - min_y_));
}

void Triangulator::Impl::set_options(TriangulationOptions options) {
    if (options.result_detail != ResultDetail::Triangles &&
        options.result_detail != ResultDetail::Full) {
        throw std::invalid_argument("unknown result detail");
    }
    thread_count_ = options.thread_count;
    result_detail_ = options.result_detail;
    strict_polygons_ = options.strict_polygons;
}

void Triangulator::Impl::set_points(const std::vector<Point>& points) {
    problem_ready_ = false;
    constraints_.clear_problem();
    triangles_out_.clear();
    halfedges_out_.clear();
    hull_out_.clear();
    require_point_count(points.size());
    input_point_count_ = points.size();
    load_int_points(points);
    problem_ready_ = true;
}

void Triangulator::Impl::require_ready_problem() const {
    if (!problem_ready_) {
        throw std::logic_error(
            "set_points() is required before configuring or triangulating");
    }
}

void Triangulator::Impl::set_constraints(
    std::vector<Constraint> constraints) {
    require_ready_problem();
    for (const Constraint constraint : constraints) {
        if (constraint.i0 >= input_point_count_ ||
            constraint.i1 >= input_point_count_) {
            throw std::invalid_argument(
                "constraint endpoint is outside the point array");
        }
        if (constraint.i0 == constraint.i1) {
            throw std::invalid_argument(
                "constraint endpoints are coincident");
        }
    }
    constraints_.segments = std::move(constraints);
}

void Triangulator::Impl::set_polygons(
    std::vector<PolygonDomain> polygons) {
    require_ready_problem();
    constraints_.polygons = std::move(polygons);
}

TriangulationResult Triangulator::Impl::triangulate() {
    require_ready_problem();
    // A failed run is consumed as well: topology construction and constraint
    // recovery mutate the loaded sites and edge arena in place.
    problem_ready_ = false;

    const bool need_representatives =
        result_detail_ == ResultDetail::Full ||
        !constraints_.segments.empty() || !constraints_.polygons.empty();
    std::vector<std::uint32_t> representatives;
    std::vector<PolygonError> polygon_errors;
    if (constraints_.polygons.empty()) {
        if (points_.size() < 3) {
            throw std::invalid_argument("need at least 3 points");
        }
    } else if (loaded_predicate_width() == PredicateWidth::Unsupported) {
        polygon_errors =
            detail::find_out_of_range_polygons(points_, constraints_.polygons);
        drop_skipped_points(polygon_errors, false);
    }
    PredicateWidth predicate_width = build_loaded_topology(
        need_representatives ? &representatives : nullptr);
    const std::size_t unique_points = points_.size();
    const bool degenerate = unique_points < 3;

    if (!constraints_.segments.empty() || !constraints_.polygons.empty()) {
        build_constraint_indices(representatives, input_point_count_);
        auto domains = detail::validate_polygons(
            points_, constraints_.original_to_site, constraints_.polygons,
            polygon_errors);
        if (strict_polygons_ && !polygon_errors.empty()) {
            throw PolygonValidationError(std::move(polygon_errors));
        }
        // Points that only skipped polygons list must not end up inside the
        // remaining ones. If none remain there is no mesh to protect.
        if (!polygon_errors.empty() && !domains.empty()) {
            // Rebuilding renumbers sites, so rings hold input indices meanwhile.
            const auto remap = [&](const auto& site_of) {
                for (auto& rings : domains) {
                    for (auto& ring : rings) {
                        for (std::uint32_t& site : ring) site = site_of(site);
                    }
                }
            };
            remap([&](std::uint32_t site) { return points_[site].original; });
            if (drop_skipped_points(polygon_errors, true)) {
                predicate_width = build_loaded_topology();
                build_constraint_indices(representatives, input_point_count_);
            }
            remap([&](std::uint32_t index) {
                return constraints_.original_to_site[index];
            });
        }
        std::vector<Constraint> combined = constraints_.segments;
        std::size_t boundary_count = 0;
        for (const auto& domain : domains) {
            for (const auto& ring : domain) {
                boundary_count += ring.size();
            }
        }
        combined.reserve(combined.size() + boundary_count);
        for (const auto& domain : domains) {
            for (const auto& ring : domain) {
                for (std::size_t i = 0; i < ring.size(); ++i) {
                    combined.push_back({
                        points_[ring[i]].original,
                        points_[ring[(i + 1) % ring.size()]].original,
                    });
                }
            }
        }
        if (!degenerate) recover_constraints(combined);
        // With every polygon skipped this excludes all faces.
        if (!degenerate && !constraints_.polygons.empty()) {
            mark_polygon_excluded_faces(domains);
        }
    }

    if (result_detail_ == ResultDetail::Full) {
        if (!degenerate) finish_full_export();
    } else {
        if (!degenerate) finish_triangle_export();
        representatives.clear();
        halfedges_out_.clear();
        hull_out_.clear();
    }
    TriangulationResult result =
        make_result(predicate_width, std::move(representatives));
    result.report.unique_points = unique_points;
    result.report.collapsed_points = input_point_count_ - unique_points;
    result.polygon_errors = std::move(polygon_errors);
    return result;
}

PredicateWidth Triangulator::Impl::build_loaded_topology(
    std::vector<std::uint32_t>* representatives) {
    std::size_t point_count = points_.size();
    if (representatives != nullptr) {
        representatives->resize(input_point_count_);
        for (std::size_t i = 0; i < input_point_count_; ++i) {
            (*representatives)[i] = static_cast<std::uint32_t>(i);
        }
    }
    const std::int64_t x_span = static_cast<std::int64_t>(max_x_) - min_x_;
    const std::int64_t y_span = static_cast<std::int64_t>(max_y_) - min_y_;
    const PredicateWidth predicate_width = loaded_predicate_width();
    if (predicate_width == PredicateWidth::Unsupported) {
        throw std::invalid_argument(
            "coordinate spans exceed exact predicate range");
    }
    const bool wide_predicates =
        predicate_width == PredicateWidth::Int128;
    int64_wide_intermediates_ =
        wide_predicates &&
        detail::int64_wide_intermediates_for_spans(
            static_cast<std::uint64_t>(x_span),
            static_cast<std::uint64_t>(y_span));
    const std::uint64_t maximum_span =
        static_cast<std::uint64_t>(std::max(x_span, y_span));
    std::uint32_t morton_shift = 0;
    while ((maximum_span >> morton_shift) > 65535U) {
        ++morton_shift;
    }
    morton_keys_.resize(points_.size());
    if (wide_predicates) {
        wide_lifts_.resize(points_.size());
    } else {
        wide_lifts_.clear();
    }
    std::vector<std::uint32_t> maximum_keys(planned_threads(point_count), 0);
    for_slices(point_count, [&](std::size_t first, std::size_t last,
                                std::size_t worker) {
        std::uint32_t maximum_key = 0;
        for (std::size_t i = first; i < last; ++i) {
            Site& point = points_[i];
            const std::uint32_t x = static_cast<std::uint32_t>(
                static_cast<std::int64_t>(point.x) - min_x_);
            const std::uint32_t y = static_cast<std::uint32_t>(
                static_cast<std::int64_t>(point.y) - min_y_);
            if (!wide_predicates) {
                point.lift = x * x + y * y;
            }
            morton_keys_[i] =
                morton_code(x >> morton_shift, y >> morton_shift);
            maximum_key = std::max(maximum_key, morton_keys_[i]);
        }
        maximum_keys[worker] = maximum_key;
    });
    const std::uint32_t maximum_morton_key =
        *std::max_element(maximum_keys.begin(), maximum_keys.end());
    std::size_t effective_threads = planned_threads(point_count);
    sort_points_morton(effective_threads, maximum_morton_key);
    // Equal coordinates share a Morton key. Keep the unique-input scan
    // write-free; SiteLessXY puts the lowest original index first, and only
    // the suffix after the first duplicate needs in-place compaction.
    std::size_t duplicate_group = points_.size();
    for (std::size_t first = 0; first < points_.size();) {
        std::size_t last = first + 1;
        while (last < points_.size() &&
               morton_keys_[last] == morton_keys_[first]) {
            ++last;
        }
        if (last - first > 1) {
            std::sort(
                points_.begin() + static_cast<std::ptrdiff_t>(first),
                points_.begin() + static_cast<std::ptrdiff_t>(last),
                SiteLessXY{});
            for (std::size_t i = first + 1; i < last; ++i) {
                if (points_[i - 1].x == points_[i].x &&
                    points_[i - 1].y == points_[i].y) {
                    duplicate_group = first;
                    break;
                }
            }
            if (duplicate_group != points_.size()) {
                break;
            }
        }
        first = last;
    }

    std::size_t unique_count = points_.size();
    if (duplicate_group != points_.size()) {
        unique_count = duplicate_group;
        bool group_already_sorted = true;
        for (std::size_t first = duplicate_group;
             first < points_.size();) {
            std::size_t last = first + 1;
            while (last < points_.size() &&
                   morton_keys_[last] == morton_keys_[first]) {
                ++last;
            }
            if (!group_already_sorted && last - first > 1) {
                std::sort(
                    points_.begin() + static_cast<std::ptrdiff_t>(first),
                    points_.begin() + static_cast<std::ptrdiff_t>(last),
                    SiteLessXY{});
            }

            bool have_coordinate = false;
            std::int32_t previous_x = 0;
            std::int32_t previous_y = 0;
            std::uint32_t representative = 0;
            const std::uint32_t key = morton_keys_[first];
            for (std::size_t i = first; i < last; ++i) {
                const Site point = points_[i];
                if (have_coordinate &&
                    point.x == previous_x &&
                    point.y == previous_y) {
                    if (representatives != nullptr) {
                        (*representatives)[point.original] = representative;
                    }
                    continue;
                }
                have_coordinate = true;
                previous_x = point.x;
                previous_y = point.y;
                representative = point.original;
                if (representatives != nullptr) {
                    (*representatives)[point.original] = representative;
                }
                points_[unique_count] = point;
                morton_keys_[unique_count] = key;
                ++unique_count;
            }
            group_already_sorted = false;
            first = last;
        }
        points_.resize(unique_count);
        morton_keys_.resize(unique_count);
        if (wide_predicates) {
            wide_lifts_.resize(unique_count);
        }
    }
    if (unique_count < 3) {
        if (constraints_.polygons.empty()) {
            throw std::invalid_argument("need at least 3 unique points");
        }
        // Every polygon is invalid: report them instead of building a mesh.
        arena_.count = 0;
        arena_.ranges.clear();
        active_thread_count_ = 1;
        return predicate_width;
    }
    point_count = unique_count;
    if (point_count < kParallelMinPoints) {
        effective_threads = 1;
    }
    arena_.count = 0;
    arena_.ranges.clear();
    if (point_count >
        static_cast<std::size_t>(std::numeric_limits<std::uint32_t>::max()) /
            detail::EdgeArena::kDartsPerPoint) {
        throw std::invalid_argument(
            "point count exceeds edge arena index range");
    }
    // A lowered test limit also caps the physical allocation, so sanitizer
    // runs detect a write past a partially filled final edge block.
    const std::size_t edge_capacity = std::min(
        point_count * detail::EdgeArena::kDartsPerPoint,
        detail::EdgeArena::test_dart_limit);
    arena_.capacity_limit = edge_capacity;
    if (arena_.origin.size() < edge_capacity) {
        arena_.resize(edge_capacity);
    }
    active_thread_count_ = effective_threads;
    DirectionalHulls hull;
    bool serial_build = effective_threads == 1;
    if (!serial_build) {
        try {
            hull = wide_predicates
                       ? build_parallel<true>(
                             effective_threads, *worker_team_)
                       : build_parallel<false>(
                             effective_threads, *worker_team_);
        } catch (const detail::ParallelEdgeArenaExhausted&) {
            // The parallel arena deliberately cannot grow while workers hold
            // indices into it. Discard the partial topology and rebuild using
            // the serial allocator, which grows its arrays as needed. Leaf
            // sorting and wide lifts are recomputed during the serial build.
            arena_.count = 0;
            arena_.ranges.clear();
            active_thread_count_ = 1;
            serial_build = true;
        }
    }
    if (serial_build) {
        hull = wide_predicates
                   ? build_morton_range<true>(0, point_count)
                   : build_morton_range<false>(0, point_count);
        arena_.ranges.push_back(
            {0, static_cast<std::uint32_t>(arena_.count)});
    }
    arena_.number_ranges();
    outer_seed_ = sym(hull.x.left_outer);
    return predicate_width;
}

void Triangulator::Impl::sort_points_morton(
    std::size_t thread_count,
    std::uint32_t maximum_key) {
    // Stable LSD radix sort with at most three passes of at most 11 bits.
    unsigned key_bits = 1;
    while (key_bits < 32 && (maximum_key >> key_bits) != 0) {
        ++key_bits;
    }
    const unsigned pass_count = (key_bits + 10) / 11;
    const unsigned digit_bits = (key_bits + pass_count - 1) / pass_count;
    const std::size_t radix_size = std::size_t{1} << digit_bits;
    const std::uint32_t radix_mask = static_cast<std::uint32_t>(radix_size - 1);
    const std::size_t worker_count =
        points_.size() >= kParallelRadixMinPoints ? thread_count : 1;

    sort_scratch_.resize(points_.size());
    morton_scratch_.resize(points_.size());
    sort_counts_.assign(worker_count * radix_size, 0);
    ThreadBarrier barrier(worker_count);

    // Each pass: private histograms -> barrier -> worker 0 assigns bucket
    // offsets -> barrier -> disjoint stable scatter -> barrier. Workers own
    // contiguous input slices, so assigning offsets in worker order preserves
    // the input order within every bucket.
    const auto run = [&](std::size_t worker_index) {
        const std::size_t first =
            points_.size() * worker_index / worker_count;
        const std::size_t last =
            points_.size() * (worker_index + 1) / worker_count;
        std::uint32_t* counts =
            sort_counts_.data() + worker_index * radix_size;

        for (unsigned pass = 0; pass < pass_count; ++pass) {
            std::fill(counts, counts + radix_size, 0);
            const unsigned shift = pass * digit_bits;
            const bool even = (pass & 1U) == 0;
            const std::vector<Site>& input_points =
                even ? points_ : sort_scratch_;
            const std::vector<std::uint32_t>& input_keys =
                even ? morton_keys_ : morton_scratch_;
            std::vector<Site>& output_points = even ? sort_scratch_ : points_;
            std::vector<std::uint32_t>& output_keys =
                even ? morton_scratch_ : morton_keys_;

            for (std::size_t i = first; i < last; ++i) {
                ++counts[(input_keys[i] >> shift) & radix_mask];
            }
            barrier.wait();
            if (worker_index == 0) {
                std::uint32_t offset = 0;
                for (std::size_t bucket = 0; bucket < radix_size; ++bucket) {
                    for (std::size_t worker = 0;
                         worker < worker_count;
                         ++worker) {
                        std::uint32_t& count =
                            sort_counts_[worker * radix_size + bucket];
                        const std::uint32_t next = offset + count;
                        count = offset;
                        offset = next;
                    }
                }
            }
            barrier.wait();
            for (std::size_t i = first; i < last; ++i) {
                const std::uint32_t key = input_keys[i];
                const std::uint32_t destination =
                    counts[(key >> shift) & radix_mask]++;
                output_points[destination] = input_points[i];
                output_keys[destination] = key;
            }
            barrier.wait();
        }
    };
    run_workers(worker_count, run);
    if ((pass_count & 1U) != 0) {
        points_.swap(sort_scratch_);
        morton_keys_.swap(morton_scratch_);
    }
}

std::uint32_t Triangulator::Impl::morton_code(
    std::uint32_t x,
    std::uint32_t y) {
    const auto spread = [](std::uint32_t value) {
        value &= 0x0000ffffU;
        value = (value | (value << 8U)) & 0x00ff00ffU;
        value = (value | (value << 4U)) & 0x0f0f0f0fU;
        value = (value | (value << 2U)) & 0x33333333U;
        value = (value | (value << 1U)) & 0x55555555U;
        return value;
    };
    return spread(x) | (spread(y) << 1U);
}

// Removes sites listed only by skipped polygons and returns whether any were.
// Sites are in input order until the topology is built, and afterwards are
// found through original_to_site.
bool Triangulator::Impl::drop_skipped_points(
    const std::vector<PolygonError>& errors, bool topology_built) {
    std::vector<bool> dropped(input_point_count_, false);
    std::vector<bool> skipped(constraints_.polygons.size(), false);
    for (const PolygonError& error : errors) {
        skipped[error.at.polygon] = true;
    }
    for (const bool mark : {true, false}) {
        for (std::size_t p = 0; p < skipped.size(); ++p) {
            if (skipped[p] != mark) continue;
            const PolygonDomain& polygon = constraints_.polygons[p];
            for (std::uint32_t r = 0; r <= polygon.holes.size(); ++r) {
                for (const std::uint32_t index :
                     r == 0 ? polygon.outer_ring : polygon.holes[r - 1]) {
                    if (index < dropped.size()) dropped[index] = mark;
                }
            }
        }
    }
    for (const Constraint& segment : constraints_.segments) {
        dropped[segment.i0] = dropped[segment.i1] = false;
    }
    std::vector<bool> keep(points_.size(), false);
    for (std::size_t i = 0; i < dropped.size(); ++i) {
        // Points dropped before the build have no site.
        const std::uint32_t site = topology_built
            ? constraints_.original_to_site[i] : static_cast<std::uint32_t>(i);
        if (!dropped[i] && site != kDeletedEdge) keep[site] = true;
    }
    std::size_t kept = 0;
    for (std::size_t i = 0; i < points_.size(); ++i) {
        if (keep[i]) points_[kept++] = points_[i];
    }
    const bool changed = kept != points_.size();
    points_.resize(kept);
    if (changed) update_bounds();
    return changed;
}

}  // namespace delaunay32
