// SPDX-License-Identifier: MIT

#include "triangulator_impl.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace delaunay32 {
namespace {

bool opposite_nonzero_signs(std::int64_t a, std::int64_t b) {
    return (a > 0 && b < 0) || (a < 0 && b > 0);
}

}  // namespace

void Triangulator::Impl::build_constraint_indices(
    const std::vector<std::uint32_t>& representatives,
    std::size_t original_point_count) {
    constraints_.original_to_site.assign(original_point_count, kDeletedEdge);
    constraints_.site_edge.assign(points_.size(), kDeletedEdge);
    std::uint32_t marker_count = 0;
    for (const EdgeRange range : arena_.ranges) {
        marker_count = std::max(marker_count, range.last);
    }
    // Keep constraint-only storage and initialization off the ordinary
    // triangulation path.
    constraints_.edge_flags.assign(marker_count, 0);

    for (std::size_t site = 0; site < points_.size(); ++site) {
        constraints_.original_to_site[points_[site].original] =
            static_cast<std::uint32_t>(site);
    }
    for (std::size_t original = 0;
         original < original_point_count;
         ++original) {
        if (constraints_.original_to_site[original] != kDeletedEdge) {
            continue;
        }
        const std::uint32_t representative = representatives[original];
        constraints_.original_to_site[original] =
            constraints_.original_to_site[representative];
    }
}

std::uint32_t Triangulator::Impl::find_edge(
    std::uint32_t origin,
    std::uint32_t destination) const {
    const std::uint32_t start = constraints_.site_edge[origin];
    if (start == kDeletedEdge || org(start) != origin) {
        throw std::logic_error("invalid site-to-edge mapping");
    }
    std::uint32_t edge = start;
    do {
        if (dest(edge) == destination) {
            return edge;
        }
        edge = onext(edge);
    } while (edge != start);
    return kDeletedEdge;
}

std::uint32_t Triangulator::Impl::first_collinear_edge(
    std::uint32_t origin,
    std::uint32_t destination) const {
    const Site& a = points_[origin];
    const Site& b = points_[destination];
    const std::uint32_t start = constraints_.site_edge[origin];
    std::uint32_t best = kDeletedEdge;
    std::uint64_t best_distance =
        std::numeric_limits<std::uint64_t>::max();
    std::uint32_t edge = start;
    do {
        const std::uint32_t candidate = dest(edge);
        if (candidate != destination &&
            orient(origin, destination, candidate) == 0) {
            const Site& p = points_[candidate];
            const bool between =
                p.x >= std::min(a.x, b.x) &&
                p.x <= std::max(a.x, b.x) &&
                p.y >= std::min(a.y, b.y) &&
                p.y <= std::max(a.y, b.y) &&
                (p.x != a.x || p.y != a.y);
            if (between) {
                const std::int64_t dx =
                    static_cast<std::int64_t>(p.x) - a.x;
                const std::int64_t dy =
                    static_cast<std::int64_t>(p.y) - a.y;
                const std::uint64_t ux = static_cast<std::uint64_t>(
                    dx < 0 ? -dx : dx);
                const std::uint64_t uy = static_cast<std::uint64_t>(
                    dy < 0 ? -dy : dy);
                const std::uint64_t distance = ux * ux + uy * uy;
                if (distance < best_distance) {
                    best = edge;
                    best_distance = distance;
                }
            }
        }
        edge = onext(edge);
    } while (edge != start);
    return best;
}

bool Triangulator::Impl::properly_intersects(
    std::uint32_t edge,
    std::uint32_t a,
    std::uint32_t b) const {
    const std::uint32_t u = org(edge);
    const std::uint32_t v = dest(edge);
    return opposite_nonzero_signs(
               orient(a, b, u), orient(a, b, v)) &&
           opposite_nonzero_signs(
               orient(u, v, a), orient(u, v, b));
}

std::vector<std::uint32_t> Triangulator::Impl::crossed_edges(
    std::uint32_t a,
    std::uint32_t b,
    std::uint32_t& reached) const {
    reached = b;
    std::uint32_t crossed = kDeletedEdge;
    const std::uint32_t start = constraints_.site_edge[a];
    std::uint32_t outgoing = start;
    do {
        std::uint32_t opposite = 0;
        if (left_face_opposite(outgoing, opposite)) {
            const std::uint32_t candidate = lnext(outgoing);
            if (properly_intersects(candidate, a, b)) {
                crossed = candidate;
                break;
            }
        }
        outgoing = onext(outgoing);
    } while (outgoing != start);
    if (crossed == kDeletedEdge) {
        throw std::logic_error(
            "could not locate the first edge crossed by a constraint");
    }

    std::vector<std::uint32_t> result;
    result.reserve(16);
    std::size_t step_count = 0;
    const std::size_t maximum_steps = points_.size() * 3;
    while (true) {
        result.push_back(crossed & ~1U);
        const std::uint32_t entered = sym(crossed);
        const std::uint32_t first = lnext(entered);
        const std::uint32_t second = lnext(first);
        const std::uint32_t third = dest(first);
        if (third == b) {
            return result;
        }
        if (orient(a, b, third) == 0) {
            // An existing site on the requested segment becomes the endpoint
            // of this recovery pass. The caller continues from it, producing
            // a constraint chain without inserting a Steiner point.
            reached = third;
            return result;
        }
        if (properly_intersects(first, a, b)) {
            crossed = first;
        } else if (properly_intersects(second, a, b)) {
            crossed = second;
        } else {
            throw std::logic_error(
                "constraint walk did not leave the current triangle");
        }
        ++step_count;
        if (step_count > maximum_steps) {
            throw std::logic_error("constraint walk did not terminate");
        }
    }
}

void Triangulator::Impl::recover_constraint(
    std::uint32_t a,
    std::uint32_t b,
    std::vector<std::uint32_t>& legalization_queue) {
    while (a != b) {
        const std::uint32_t existing = find_edge(a, b);
        if (existing != kDeletedEdge) {
            mark_constrained(existing);
            return;
        }

        const std::uint32_t collinear = first_collinear_edge(a, b);
        if (collinear != kDeletedEdge) {
            mark_constrained(collinear);
            const std::uint32_t reached = dest(collinear);
            constraints_.site_edge[reached] = sym(collinear);
            a = reached;
            continue;
        }

        std::uint32_t reached = b;
        const std::vector<std::uint32_t> crossed =
            crossed_edges(a, b, reached);
        // A crossed diagonal can initially be nonflippable. Cycling those
        // diagonals lets neighboring flips make their quadrilaterals convex.
        std::deque<std::uint32_t> pending(
            crossed.begin(), crossed.end());
        std::size_t blocked = 0;
        std::size_t flips = 0;
        const std::size_t crossing_count = crossed.size();
        const std::size_t maximum =
            std::numeric_limits<std::size_t>::max();
        const bool flip_bound_overflows =
            crossing_count != 0 &&
            crossing_count > (maximum - 64) / 8 / crossing_count;
        const std::size_t maximum_flips = flip_bound_overflows
                                              ? maximum
                                              : 64 + crossing_count *
                                                         crossing_count * 8;

        while (!pending.empty()) {
            const std::uint32_t edge = pending.front();
            pending.pop_front();
            if (!properly_intersects(edge, a, reached)) {
                blocked = 0;
                continue;
            }
            if (is_constrained(edge)) {
                throw std::invalid_argument(
                    "constraints intersect away from an existing site");
            }
            if (!can_flip(edge)) {
                pending.push_back(edge);
                ++blocked;
                if (blocked >= pending.size()) {
                    throw std::logic_error(
                        "constraint recovery has no flippable crossed edge");
                }
                continue;
            }

            flip_edge(edge);
            seed_constraint_legalization(edge, legalization_queue);
            blocked = 0;
            ++flips;
            if (flips > maximum_flips) {
                throw std::logic_error(
                    "constraint recovery exceeded its flip bound");
            }
            if (properly_intersects(edge, a, reached)) {
                pending.push_back(edge);
            }
        }

        const std::uint32_t recovered = find_edge(a, reached);
        if (recovered == kDeletedEdge) {
            throw std::logic_error(
                "constraint recovery did not create the requested edge");
        }
        mark_constrained(recovered);
        constraints_.site_edge[reached] = sym(recovered);
        a = reached;
    }
}

void Triangulator::Impl::queue_constraint_legalization(
    std::uint32_t edge,
    std::vector<std::uint32_t>& legalization_queue) {
    const std::uint32_t pair = edge & ~1U;
    if ((constraints_.edge_flags[pair] & kLegalizationQueuedBit) != 0) {
        return;
    }
    constraints_.edge_flags[pair] |= kLegalizationQueuedBit;
    constraints_.edge_flags[pair + 1U] |= kLegalizationQueuedBit;
    legalization_queue.push_back(pair);
}

void Triangulator::Impl::seed_constraint_legalization(
    std::uint32_t edge,
    std::vector<std::uint32_t>& legalization_queue) {
    // A diagonal swap can change local Delaunay legality only for the new
    // diagonal and the four sides of its quadrilateral. The input topology is
    // already legal, so the union of these neighborhoods is a complete Lawson
    // worklist after constraint recovery.
    queue_constraint_legalization(edge, legalization_queue);
    const std::uint32_t left_next = lnext(edge);
    const std::uint32_t left_previous = lnext(left_next);
    const std::uint32_t right_next = lnext(sym(edge));
    const std::uint32_t right_previous = lnext(right_next);
    queue_constraint_legalization(left_next, legalization_queue);
    queue_constraint_legalization(left_previous, legalization_queue);
    queue_constraint_legalization(right_next, legalization_queue);
    queue_constraint_legalization(right_previous, legalization_queue);
}

void Triangulator::Impl::legalize_unconstrained_edges(
    std::vector<std::uint32_t>& legalization_queue) {
    // Lawson flips restore local Delaunay legality without ever removing a
    // recovered segment. A strict in-circle test leaves cocircular choices
    // deterministic.
    while (!legalization_queue.empty()) {
        const std::uint32_t edge = legalization_queue.back();
        legalization_queue.pop_back();
        const std::uint32_t pair = edge & ~1U;
        constraints_.edge_flags[pair] &=
            static_cast<std::uint8_t>(~kLegalizationQueuedBit);
        constraints_.edge_flags[pair + 1U] &=
            static_cast<std::uint8_t>(~kLegalizationQueuedBit);
        if (!can_flip(edge)) {
            continue;
        }
        std::uint32_t left = 0;
        std::uint32_t right = 0;
        if (!left_face_opposite(edge, left) ||
            !left_face_opposite(sym(edge), right) ||
            !active_in_circle(org(edge), dest(edge), left, right)) {
            continue;
        }

        flip_edge(edge);
        const std::uint32_t left_next = lnext(edge);
        const std::uint32_t left_previous = lnext(left_next);
        const std::uint32_t right_next = lnext(sym(edge));
        const std::uint32_t right_previous = lnext(right_next);
        queue_constraint_legalization(left_next, legalization_queue);
        queue_constraint_legalization(left_previous, legalization_queue);
        queue_constraint_legalization(right_next, legalization_queue);
        queue_constraint_legalization(right_previous, legalization_queue);
    }
}

void Triangulator::Impl::recover_constraints(
    const std::vector<Constraint>& constraints) {
    std::vector<std::pair<std::uint32_t, std::uint32_t>> normalized;
    normalized.reserve(constraints.size());
    for (const Constraint constraint : constraints) {
        if (constraint.i0 >= constraints_.original_to_site.size() ||
            constraint.i1 >= constraints_.original_to_site.size()) {
            throw std::invalid_argument(
                "constraint endpoint is outside the point array");
        }
        std::uint32_t a = constraints_.original_to_site[constraint.i0];
        std::uint32_t b = constraints_.original_to_site[constraint.i1];
        if (a == b) {
            throw std::invalid_argument(
                "constraint endpoints are coincident");
        }
        if (points_[b].original < points_[a].original) {
            std::swap(a, b);
        }
        normalized.emplace_back(a, b);
    }
    std::sort(
        normalized.begin(), normalized.end(),
        [&](const auto& lhs, const auto& rhs) {
            const auto lhs_key = std::pair<std::uint32_t, std::uint32_t>{
                points_[lhs.first].original,
                points_[lhs.second].original,
            };
            const auto rhs_key = std::pair<std::uint32_t, std::uint32_t>{
                points_[rhs.first].original,
                points_[rhs.second].original,
            };
            return lhs_key < rhs_key;
        });
    normalized.erase(
        std::unique(normalized.begin(), normalized.end()),
        normalized.end());
    if (normalized.empty()) {
        return;
    }

    // Only requested endpoints need an outgoing dart initially. Collinear
    // sites encountered while walking a segment acquire one lazily.
    std::vector<std::uint8_t> endpoint_required(points_.size(), 0);
    std::size_t missing_endpoints = 0;
    const auto require_site_edge = [&](std::uint32_t site) {
        if (endpoint_required[site] == 0) {
            endpoint_required[site] = 1;
            ++missing_endpoints;
        }
    };
    for (const auto& constraint : normalized) {
        require_site_edge(constraint.first);
        require_site_edge(constraint.second);
    }

    // Workers keep the shared maps read-only. An endpoint can occur in
    // several edge ranges, so each worker publishes local candidates and the
    // caller keeps the first one per site.
    const std::size_t worker_count = range_workers();
    std::vector<std::vector<std::pair<std::uint32_t, std::uint32_t>>>
        endpoint_hits(worker_count);
    run_workers(worker_count, [&](std::size_t worker) {
        std::vector<std::pair<std::uint32_t, std::uint32_t>>& hits =
            endpoint_hits[worker];
        const std::size_t first_range =
            arena_.ranges.size() * worker / worker_count;
        const std::size_t last_range =
            arena_.ranges.size() * (worker + 1) / worker_count;
        for (std::size_t index = first_range; index < last_range; ++index) {
            const EdgeRange range = arena_.ranges[index];
            for (std::uint32_t dart = range.first; dart < range.last; ++dart) {
                const std::uint32_t origin = arena_.origin[dart];
                if (origin != kDeletedEdge && endpoint_required[origin] != 0) {
                    hits.emplace_back(origin, dart);
                }
            }
        }
    });
    for (const auto& hits : endpoint_hits) {
        for (const auto& hit : hits) {
            if (constraints_.site_edge[hit.first] == kDeletedEdge) {
                constraints_.site_edge[hit.first] = hit.second;
                --missing_endpoints;
            }
        }
    }
    if (missing_endpoints != 0) {
        throw std::logic_error(
            "constructed topology contains an isolated constraint endpoint");
    }

    std::vector<std::uint32_t> legalization_queue;
    for (const auto& constraint : normalized) {
        recover_constraint(
            constraint.first,
            constraint.second,
            legalization_queue);
    }
    legalize_unconstrained_edges(legalization_queue);
}

std::uint32_t Triangulator::Impl::first_boundary_edge(
    std::uint32_t origin,
    std::uint32_t destination) const {
    std::uint32_t edge = find_edge(origin, destination);
    if (edge == kDeletedEdge) {
        edge = first_collinear_edge(origin, destination);
    }
    if (edge == kDeletedEdge || !is_constrained(edge)) {
        throw std::logic_error(
            "polygon boundary recovery did not create an edge chain");
    }
    return edge;
}

void Triangulator::Impl::mark_polygon_excluded_faces(
    const std::vector<detail::Rings>& domains) {
    constexpr std::uint8_t kBoundaryBit = 1;
    constexpr std::uint8_t kExcludedBit = 2;
    constexpr std::uint8_t kInteriorBit = 4;
    std::vector<std::uint8_t> marks(constraints_.edge_flags.size(), 0);

    // Standalone constraints protect edges during recovery and legalization,
    // but only polygon boundaries stop the exclusion flood. Mark every dart
    // in each recovered boundary chain, including unlisted collinear sites.
    // Interiors are on the left of both outer rings and holes.
    std::vector<std::uint32_t> right_sides;
    for (const detail::Rings& rings : domains) {
        for (const detail::Ring& ring : rings) {
            for (std::size_t i = 0; i < ring.size(); ++i) {
                std::uint32_t origin = ring[i];
                const std::uint32_t destination =
                    ring[(i + 1) % ring.size()];
                while (origin != destination) {
                    const std::uint32_t edge =
                        first_boundary_edge(origin, destination);
                    marks[edge] |= kBoundaryBit | kInteriorBit;
                    marks[sym(edge)] |= kBoundaryBit;
                    right_sides.push_back(sym(edge));
                    origin = dest(edge);
                }
            }
        }
    }

    const auto exclude_component = [&](std::uint32_t initial_seed) {
        std::deque<std::uint32_t> pending = {initial_seed};
        while (!pending.empty()) {
            const std::uint32_t seed = pending.front();
            pending.pop_front();
            if (seed >= marks.size() ||
                (marks[seed] & kExcludedBit) != 0) {
                continue;
            }

            std::uint32_t edge = seed;
            std::size_t face_size = 0;
            do {
                if (edge >= marks.size() || !is_live_edge(edge)) {
                    throw std::logic_error(
                        "polygon face flood reached invalid topology");
                }
                marks[edge] |= kExcludedBit;
                // All origin-based lookups are complete. Face traversal only
                // follows links, so write the final export mark while here.
                arena_.origin[edge] |= kVisitedBit;
                const std::uint32_t neighbor = sym(edge);
                if ((marks[edge] & kBoundaryBit) == 0 &&
                    (marks[neighbor] & kExcludedBit) == 0) {
                    pending.push_back(neighbor);
                }
                edge = lnext(edge);
                ++face_size;
                if (face_size > marks.size()) {
                    throw std::logic_error(
                        "polygon face flood did not close a face");
                }
            } while (edge != seed);
        }
    };

    exclude_component(outer_seed_);
    // Holes, and gaps enclosed by touching polygons, are the faces across a
    // boundary that no polygon claims and the exterior flood did not reach.
    for (const std::uint32_t seed : right_sides) {
        if ((marks[seed] & (kInteriorBit | kExcludedBit)) == 0) {
            exclude_component(seed);
        }
    }
}

}  // namespace delaunay32
