// SPDX-License-Identifier: MIT

#include "polygon.hpp"
#include "predicates.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace delaunay32::detail {
namespace {

using SiteIndex = std::uint32_t;
using Sites = std::vector<Site>;

std::int64_t orient(const Sites& sites, SiteIndex a, SiteIndex b, SiteIndex c) {
    return detail::orient(sites[a], sites[b], sites[c]);
}

struct EdgeBounds {
    std::int32_t min_x;
    std::int32_t max_x;
    std::int32_t min_y;
    std::int32_t max_y;

    bool contains(std::int32_t x, std::int32_t y) const {
        return min_x <= x && x <= max_x && min_y <= y && y <= max_y;
    }

    bool overlaps(const EdgeBounds& other) const {
        return min_x <= other.max_x && other.min_x <= max_x &&
               min_y <= other.max_y && other.min_y <= max_y;
    }

    void include(const EdgeBounds& other) {
        min_x = std::min(min_x, other.min_x);
        max_x = std::max(max_x, other.max_x);
        min_y = std::min(min_y, other.min_y);
        max_y = std::max(max_y, other.max_y);
    }
};

EdgeBounds edge_bounds(const Sites& sites, SiteIndex a, SiteIndex b) {
    return {
        std::min(sites[a].x, sites[b].x),
        std::max(sites[a].x, sites[b].x),
        std::min(sites[a].y, sites[b].y),
        std::max(sites[a].y, sites[b].y),
    };
}

EdgeBounds ring_bounds(const Sites& sites, const Ring& ring) {
    EdgeBounds bounds = edge_bounds(sites, ring.front(), ring.front());
    for (const SiteIndex index : ring) {
        bounds.include(edge_bounds(sites, index, index));
    }
    return bounds;
}

constexpr std::size_t kIndexedRingSize = 64;

// A balanced tree of bounding boxes, usually of ring edges. It only rejects
// disjoint pairs; candidates still use the exact predicates below, including
// endpoint contacts.
class BoxIndex {
public:
    BoxIndex(const Sites& sites, const Ring& ring)
        : BoxIndex(ring.size(), [&](std::size_t i) {
              return edge_bounds(sites, ring[i], ring[(i + 1) % ring.size()]);
          }) {}

    // Indexes any nonempty sequence of boxes.
    template <typename BoundsAt>
    BoxIndex(std::size_t count, const BoundsAt& bounds_at) {
        edges_.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            edges_.push_back({bounds_at(i), i});
        }
        nodes_.reserve(count);
        build(0, count);
    }

    template <typename Predicate>
    bool any_overlap(const EdgeBounds& bounds, const Predicate& predicate,
                     std::size_t minimum_edge = 0) const {
        return query(0, bounds, predicate, minimum_edge);
    }

    // Visit unordered edge pairs together, sharing traversal of disjoint boxes.
    // The predicate receives original ring indices in ascending order.
    template <typename Predicate>
    bool any_pair(const Predicate& predicate) const {
        return query_pair(0, 0, predicate);
    }

private:
    static constexpr std::size_t kLeafSize = 8;
    struct Edge {
        EdgeBounds bounds;
        std::size_t index;
    };
    struct Node {
        EdgeBounds bounds;
        std::size_t first;
        std::size_t last;
        std::size_t right = 0;
        // Self-intersection queries only need later edges. This permits
        // pruning an entire spatial subtree without changing candidate order.
        std::size_t maximum_edge = 0;
    };
    std::vector<Edge> edges_;
    std::vector<Node> nodes_;

    std::size_t build(std::size_t first, std::size_t last) {
        EdgeBounds bounds = edges_[first].bounds;
        std::size_t maximum_edge = edges_[first].index;
        for (std::size_t i = first + 1; i < last; ++i) {
            maximum_edge = std::max(maximum_edge, edges_[i].index);
            bounds.include(edges_[i].bounds);
        }
        const std::size_t node = nodes_.size();
        nodes_.push_back({bounds, first, last, 0, maximum_edge});
        if (last - first > kLeafSize) {
            const bool split_x =
                static_cast<std::int64_t>(bounds.max_x) - bounds.min_x >=
                static_cast<std::int64_t>(bounds.max_y) - bounds.min_y;
            const std::size_t middle = first + (last - first) / 2;
            std::nth_element(
                edges_.begin() + static_cast<std::ptrdiff_t>(first),
                edges_.begin() + static_cast<std::ptrdiff_t>(middle),
                edges_.begin() + static_cast<std::ptrdiff_t>(last),
                [split_x](const Edge& a, const Edge& b) {
                    const auto center = [split_x](const EdgeBounds& box) {
                        return split_x ? static_cast<std::int64_t>(box.min_x) +
                                             box.max_x
                                       : static_cast<std::int64_t>(box.min_y) +
                                             box.max_y;
                    };
                    const std::int64_t ac = center(a.bounds);
                    const std::int64_t bc = center(b.bounds);
                    return ac != bc ? ac < bc : a.index < b.index;
                });
            // The left child immediately follows its parent.
            build(first, middle);
            const std::size_t right = build(middle, last);
            nodes_[node].right = right;
        }
        return node;
    }

    template <typename Predicate>
    bool query_pair(std::size_t first_index, std::size_t second_index,
                    const Predicate& predicate) const {
        const Node& first = nodes_[first_index];
        const Node& second = nodes_[second_index];
        // A subtree's pairs partition into left/left, left/right and
        // right/right. Distinct subtrees below are disjoint edge ranges, so no
        // pair repeats.
        if (first_index == second_index && first.right != 0) {
            return query_pair(first_index + 1, first_index + 1, predicate) ||
                   query_pair(first_index + 1, first.right, predicate) ||
                   query_pair(first.right, first.right, predicate);
        }
        if (!first.bounds.overlaps(second.bounds)) {
            return false;
        }
        if (first.right != 0 &&
            (second.right == 0 ||
             first.last - first.first >= second.last - second.first)) {
            return query_pair(first_index + 1, second_index, predicate) ||
                   query_pair(first.right, second_index, predicate);
        }
        if (second.right != 0) {
            return query_pair(first_index, second_index + 1, predicate) ||
                   query_pair(first_index, second.right, predicate);
        }
        for (std::size_t i = first.first; i < first.last; ++i) {
            const std::size_t begin =
                first_index == second_index ? i + 1 : second.first;
            for (std::size_t j = begin; j < second.last; ++j) {
                if (edges_[i].bounds.overlaps(edges_[j].bounds) &&
                    predicate(std::min(edges_[i].index, edges_[j].index),
                              std::max(edges_[i].index, edges_[j].index))) {
                    return true;
                }
            }
        }
        return false;
    }

    template <typename Predicate>
    bool query(std::size_t index, const EdgeBounds& bounds,
               const Predicate& predicate, std::size_t minimum_edge) const {
        const Node& node = nodes_[index];
        if (node.maximum_edge < minimum_edge || !node.bounds.overlaps(bounds)) {
            return false;
        }
        if (node.right != 0) {
            return query(index + 1, bounds, predicate, minimum_edge) ||
                   query(node.right, bounds, predicate, minimum_edge);
        }
        for (std::size_t i = node.first; i < node.last; ++i) {
            if (edges_[i].index >= minimum_edge &&
                edges_[i].bounds.overlaps(bounds) &&
                predicate(edges_[i].index)) {
                return true;
            }
        }
        return false;
    }
};

// Pairs (i, j), i < j, of overlapping boxes in lexicographic order.
std::vector<std::pair<std::uint32_t, std::uint32_t>> overlapping_pairs(
    const std::vector<EdgeBounds>& bounds) {
    std::vector<std::pair<std::uint32_t, std::uint32_t>> pairs;
    const auto add = [&](std::size_t i, std::size_t j) {
        pairs.emplace_back(static_cast<std::uint32_t>(i),
                           static_cast<std::uint32_t>(j));
        return false;
    };
    if (bounds.size() < kIndexedRingSize) {
        for (std::size_t i = 0; i < bounds.size(); ++i) {
            for (std::size_t j = i + 1; j < bounds.size(); ++j) {
                if (bounds[i].overlaps(bounds[j]))
                    add(i, j);
            }
        }
        return pairs;
    }
    const BoxIndex index(bounds.size(),
                         [&](std::size_t i) { return bounds[i]; });
    index.any_pair(add);
    std::sort(pairs.begin(), pairs.end());
    return pairs;
}

bool point_on_segment(const Sites& sites, SiteIndex point, SiteIndex a,
                      SiteIndex b) {
    if (orient(sites, a, b, point) != 0) {
        return false;
    }
    const auto& p = sites[point];
    const auto& u = sites[a];
    const auto& v = sites[b];
    return p.x >= std::min(u.x, v.x) && p.x <= std::max(u.x, v.x) &&
           p.y >= std::min(u.y, v.y) && p.y <= std::max(u.y, v.y);
}

bool segments_intersect_or_touch(const Sites& sites, SiteIndex a, SiteIndex b,
                                 SiteIndex c, SiteIndex d) {
    if (!edge_bounds(sites, a, b).overlaps(edge_bounds(sites, c, d))) {
        return false;
    }
    const std::int64_t ab_c = orient(sites, a, b, c);
    const std::int64_t ab_d = orient(sites, a, b, d);
    const std::int64_t cd_a = orient(sites, c, d, a);
    const std::int64_t cd_b = orient(sites, c, d, b);
    return (opposite_signs(ab_c, ab_d) && opposite_signs(cd_a, cd_b)) ||
           (ab_c == 0 && point_on_segment(sites, c, a, b)) ||
           (ab_d == 0 && point_on_segment(sites, d, a, b)) ||
           (cd_a == 0 && point_on_segment(sites, a, c, d)) ||
           (cd_b == 0 && point_on_segment(sites, b, c, d));
}

// Shamos-Hoey sweep over `count` segments, `edge(i)` giving the endpoints of
// segment i. Returns false only if `conflict(i, j)` holds for no pair, in
// O(n log n) whatever the segments' bounding boxes. Segments may share
// endpoints. A true result may be spurious: a point on another segment, or
// collinear segments from one point, end the sweep for an exact search.
template <typename Edge, typename Conflict>
bool sweep_may_conflict(const Sites& sites, std::size_t count, const Edge& edge,
                        const Conflict& conflict) {
    struct Segment {
        SiteIndex left;
        SiteIndex right;
        std::size_t index;
    };
    const auto before = [&](SiteIndex a, SiteIndex b) {
        return xy_less(sites[a], sites[b]);
    };
    std::vector<Segment> segments;
    segments.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        const auto [a, b] = edge(i);
        segments.push_back(before(a, b) ? Segment{a, b, i} : Segment{b, a, i});
    }

    // Events at one point insert before they remove, so segments meeting
    // there are compared while both are active.
    struct Event {
        SiteIndex point;
        bool remove;
        std::size_t segment;
    };
    std::vector<Event> events;
    events.reserve(2 * count);
    for (std::size_t i = 0; i < count; ++i) {
        events.push_back({segments[i].left, false, i});
        events.push_back({segments[i].right, true, i});
    }
    std::sort(events.begin(), events.end(),
              [&](const Event& lhs, const Event& rhs) {
                  if (lhs.point != rhs.point) {
                      return before(lhs.point, rhs.point);
                  }
                  return lhs.remove < rhs.remove;
              });

    // Active segments, bottom to top. Two segments are ordered at the later
    // left endpoint, which is where both are first active.
    struct Degenerate {};
    const auto below = [&](std::size_t i, std::size_t j) {
        const bool swap = before(segments[i].left, segments[j].left);
        const Segment& s = segments[swap ? j : i];
        const Segment& t = segments[swap ? i : j];
        std::int64_t side = orient(sites, t.left, t.right, s.left);
        if (side == 0) {
            if (s.left != t.left && s.left != t.right)
                throw Degenerate{};
            side = orient(sites, t.left, t.right, s.right);
            if (side == 0)
                throw Degenerate{};
        }
        return (side < 0) != swap;
    };
    std::set<std::size_t, decltype(below)> active(below);
    std::vector<typename decltype(active)::iterator> position(count);
    const auto check = [&](auto lower, auto upper) {
        return lower != active.end() && upper != active.end() &&
               conflict(
                   std::min(segments[*lower].index, segments[*upper].index),
                   std::max(segments[*lower].index, segments[*upper].index));
    };
    try {
        for (const Event& event : events) {
            if (!event.remove) {
                const auto at = active.insert(event.segment).first;
                position[event.segment] = at;
                const auto lower =
                    at == active.begin() ? active.end() : std::prev(at);
                if (check(lower, at) || check(at, std::next(at))) {
                    return true;
                }
            } else {
                const auto at = position[event.segment];
                const auto upper = std::next(at);
                const auto lower =
                    at == active.begin() ? active.end() : std::prev(at);
                active.erase(at);
                if (check(lower, upper))
                    return true;
            }
        }
    } catch (const Degenerate&) {
        return true;
    }
    return false;
}

// Returns the starts of the first two conflicting edges.
std::optional<std::pair<std::size_t, std::size_t>> find_ring_defect(
    const Sites& sites, const Ring& ring) {
    const std::size_t size = ring.size();
    const auto intersects = [&](std::size_t i, std::size_t j) {
        const SiteIndex a = ring[i];
        const SiteIndex b = ring[(i + 1) % size];
        const SiteIndex c = ring[j];
        const SiteIndex d = ring[(j + 1) % size];
        const bool adjacent = j == i + 1 || (i == 0 && j + 1 == size);
        if (!adjacent) {
            return segments_intersect_or_touch(sites, a, b, c, d);
        }

        const SiteIndex shared = a == c || a == d ? a : b;
        const SiteIndex first_other = a == shared ? b : a;
        const SiteIndex second_other = c == shared ? d : c;
        return point_on_segment(sites, first_other, shared, second_other) ||
               point_on_segment(sites, second_other, shared, first_other);
    };

    if (size >= kIndexedRingSize) {
        // Box pairs are fastest for typical rings. Long edges with
        // overlapping boxes make them quadratic, so past a budget of exact
        // tests switch to the sweep.
        const BoxIndex index(sites, ring);
        std::size_t budget = 16 * size;
        bool exhausted = false;
        const bool candidate =
            index.any_pair([&](std::size_t i, std::size_t j) {
                exhausted = budget-- == 0;
                return exhausted || intersects(i, j);
            });
        if (!candidate || (exhausted && !sweep_may_conflict(
                                            sites, size,
                                            [&](std::size_t i) {
                                                return std::make_pair(
                                                    ring[i],
                                                    ring[(i + 1) % size]);
                                            },
                                            intersects))) {
            return std::nullopt;
        }
        // Pair traversal changes discovery order, and spatial leaf order is
        // unspecified (std::nth_element). Invalid rings report the same defect
        // as the unindexed scan: the first edge i, then its smallest partner j.
        for (std::size_t i = 0; i < size; ++i) {
            std::size_t found = size;
            index.any_overlap(
                edge_bounds(sites, ring[i], ring[(i + 1) % size]),
                [&](std::size_t j) {
                    if (j < found && intersects(i, j))
                        found = j;
                    return false;
                },
                i + 1);
            if (found < size) {
                return std::make_pair(i, found);
            }
        }
    } else {
        for (std::size_t i = 0; i < size; ++i) {
            for (std::size_t j = i + 1; j < size; ++j) {
                if (intersects(i, j)) {
                    return std::make_pair(i, j);
                }
            }
        }
    }
    return std::nullopt;
}

// The ring is simple, so its extreme vertex has a strict turn.
void normalize_ring_winding(const Sites& sites, Ring& ring,
                            bool want_counterclockwise) {
    const auto extreme = std::min_element(
        ring.begin(), ring.end(), [&](SiteIndex lhs, SiteIndex rhs) {
            return xy_less(sites[lhs], sites[rhs]);
        });
    const std::size_t index =
        static_cast<std::size_t>(std::distance(ring.begin(), extreme));
    const std::size_t size = ring.size();
    const std::int64_t winding = orient(sites, ring[(index + size - 1) % size],
                                        ring[index], ring[(index + 1) % size]);
    if ((winding > 0) != want_counterclockwise) {
        std::reverse(ring.begin(), ring.end());
    }
}

// Classify a direction at a boundary point without moving coordinates or
// inventing a tolerance. The boundary runs previous -> current -> next; at a
// point inside an edge the three are collinear. Coincident boundary rays are
// rejected separately.
bool direction_inside_ring(const Sites& sites, SiteIndex previous,
                           SiteIndex current, SiteIndex next, SiteIndex point,
                           bool clockwise) {
    if (clockwise)
        std::swap(previous, next);
    const bool incoming = orient(sites, previous, current, point) > 0;
    const bool outgoing = orient(sites, current, next, point) > 0;
    return orient(sites, previous, current, next) >= 0 ? incoming && outgoing
                                                       : incoming || outgoing;
}

// The sites of two conflicting edges.
struct EdgePair {
    SiteIndex a = 0, b = 0, c = 0, d = 0;
};

// Whether two rings of one polygon conflict. Isolated contact points that
// keep the interiors apart are allowed and appended to `contacts`. Windings
// are normalized: the outer ring counterclockwise, holes clockwise. `index`
// covers the larger ring once either reaches kIndexedRingSize edges.
bool rings_conflict(const Sites& sites, const Ring& first, const Ring& second,
                    bool first_is_outer, const BoxIndex* index, EdgePair& found,
                    std::vector<SiteIndex>& contacts) {
    const auto edges_conflict = [&](std::size_t i, std::size_t j) {
        const SiteIndex a = first[i], b = first[(i + 1) % first.size()];
        const SiteIndex c = second[j], d = second[(j + 1) % second.size()];
        // The boundary on either side of a ring vertex.
        using Around = std::pair<SiteIndex, SiteIndex>;
        const auto around = [](const Ring& ring, std::size_t at) {
            return Around{ring[(at + ring.size() - 1) % ring.size()],
                          ring[(at + 1) % ring.size()]};
        };
        SiteIndex shared = 0;
        Around in_first;
        Around in_second;
        if (a == c || a == d || b == c || b == d) {
            shared = a == c || a == d ? a : b;
            in_first = around(first, a == shared ? i : (i + 1) % first.size());
            in_second =
                around(second, c == shared ? j : (j + 1) % second.size());
        } else {
            if (!segments_intersect_or_touch(sites, a, b, c, d)) {
                return false;
            }
            if (orient(sites, a, b, c) == 0 && orient(sites, a, b, d) == 0) {
                return true;  // Collinear edges that overlap.
            }
            // A vertex of one ring inside an edge of the other is a contact
            // like a shared vertex, with the edge's ends as its neighbors.
            if (point_on_segment(sites, c, a, b)) {
                shared = c;
                in_first = {a, b};
                in_second = around(second, j);
            } else if (point_on_segment(sites, d, a, b)) {
                shared = d;
                in_first = {a, b};
                in_second = around(second, (j + 1) % second.size());
            } else if (point_on_segment(sites, a, c, d)) {
                shared = a;
                in_first = around(first, i);
                in_second = {c, d};
            } else if (point_on_segment(sites, b, c, d)) {
                shared = b;
                in_first = around(first, (i + 1) % first.size());
                in_second = {c, d};
            } else {
                return true;  // A proper crossing.
            }
        }
        for (const SiteIndex u : {in_first.first, in_first.second}) {
            for (const SiteIndex v : {in_second.first, in_second.second}) {
                if (point_on_segment(sites, u, shared, v) ||
                    point_on_segment(sites, v, shared, u)) {
                    return true;  // A shared segment, not an isolated point.
                }
            }
        }
        const auto neighbors_inside = [&](const Around& container,
                                          bool clockwise, const Around& other,
                                          bool inside) {
            return direction_inside_ring(sites, container.first, shared,
                                         container.second, other.first,
                                         clockwise) == inside &&
                   direction_inside_ring(sites, container.first, shared,
                                         container.second, other.second,
                                         clockwise) == inside;
        };
        // A hole must enter the outer interior; neither of two holes may
        // enter the other's interior.
        if (!neighbors_inside(in_first, !first_is_outer, in_second,
                              first_is_outer) ||
            (!first_is_outer &&
             !neighbors_inside(in_second, true, in_first, false))) {
            return true;
        }
        contacts.push_back(shared);
        return false;
    };
    const auto conflicts = [&](std::size_t i, std::size_t j) {
        if (!edges_conflict(i, j))
            return false;
        found = {first[i], first[(i + 1) % first.size()], second[j],
                 second[(j + 1) % second.size()]};
        return true;
    };
    if (index) {
        const Ring& queried = first.size() >= second.size() ? second : first;
        for (std::size_t i = 0; i < queried.size(); ++i) {
            const SiteIndex a = queried[i];
            const SiteIndex b = queried[(i + 1) % queried.size()];
            if (index->any_overlap(
                    edge_bounds(sites, a, b), [&](std::size_t j) {
                        return first.size() >= second.size() ? conflicts(j, i)
                                                             : conflicts(i, j);
                    })) {
                return true;
            }
        }
        return false;
    }
    for (std::size_t i = 0; i < first.size(); ++i) {
        for (std::size_t j = 0; j < second.size(); ++j) {
            if (conflicts(i, j)) {
                return true;
            }
        }
    }
    return false;
}

// The ring/contact-point incidence graph must be a forest: a cycle closes a
// barrier around a disconnected part of the polygon interior. Grouping by
// site permits three or more rings to meet at one point without a false cycle.
// Returns the contact that closes a cycle, or contacts.size().
std::size_t find_contact_cycle(
    std::vector<std::pair<SiteIndex, std::size_t>>& contacts,
    std::size_t ring_count) {
    if (contacts.empty())
        return 0;
    std::sort(contacts.begin(), contacts.end());
    contacts.erase(std::unique(contacts.begin(), contacts.end()),
                   contacts.end());
    std::vector<std::size_t> parent(ring_count);
    std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&](std::size_t node) {
        while (parent[node] != node) {
            parent[node] = parent[parent[node]];
            node = parent[node];
        }
        return node;
    };
    for (std::size_t first = 0; first < contacts.size();) {
        std::size_t next = first + 1;
        while (next < contacts.size() &&
               contacts[next].first == contacts[first].first) {
            const auto a = root(contacts[first].second);
            const auto b = root(contacts[next].second);
            if (a == b) {
                return next;
            }
            parent[b] = a;
            ++next;
        }
        first = next;
    }
    return contacts.size();
}

// Whether the midpoint of sites s and t, or site s when they are equal, is
// inside a boundary, by the parity of edges crossing a ray to the right. The
// point must not be on the boundary. A midpoint may be off the grid, so the
// test works in doubled coordinates. `edges_near(bounds, visit)` must call
// `visit(u, v)` at least for each edge u -> v whose box overlaps `bounds`.
template <typename EdgesNear>
bool midpoint_inside(const Sites& sites, SiteIndex s, SiteIndex t,
                     const EdgesNear& edges_near) {
    const std::int64_t x = std::int64_t{sites[s].x} + sites[t].x;
    const std::int64_t y = std::int64_t{sites[s].y} + sites[t].y;
    const auto half = [](std::int64_t value) {
        return static_cast<std::int32_t>((value - (value & 1)) / 2);
    };
    const EdgeBounds ray{half(x), std::numeric_limits<std::int32_t>::max(),
                         half(y), half(y + 1)};
    bool inside = false;
    edges_near(ray, [&](SiteIndex u, SiteIndex v) {
        const std::int64_t uy = std::int64_t{sites[u].y} * 2;
        const std::int64_t vy = std::int64_t{sites[v].y} * 2;
        const bool up = uy <= y && y < vy;
        const bool down = vy <= y && y < uy;
        if (up || down) {
            // The sign of the sum, without risking its overflow.
            const std::int64_t of_s = orient(sites, u, v, s);
            const std::int64_t of_t = orient(sites, u, v, t);
            if (up ? of_s > -of_t : of_s < -of_t)
                inside = !inside;
        }
        return false;
    });
    return inside;
}

bool point_in_ring(const Sites& sites, SiteIndex point, const Ring& ring,
                   const BoxIndex* index = nullptr) {
    return midpoint_inside(
        sites, point, point, [&](const EdgeBounds& ray, const auto& visit) {
            const auto edge = [&](std::size_t i) {
                return visit(ring[i], ring[(i + 1) % ring.size()]);
            };
            if (index) {
                index->any_overlap(ray, edge);
            } else {
                for (std::size_t i = 0; i < ring.size(); ++i)
                    edge(i);
            }
        });
}

// One polygon's boundary as directed edges with the interior on their left.
// Built only for polygons whose bounding boxes overlap.
struct Boundary {
    struct Edge {
        SiteIndex a;
        SiteIndex b;
        std::uint32_t ring;
    };
    std::vector<Edge> edges;
    std::vector<std::size_t> ring_starts;
    std::optional<BoxIndex> index;

    Boundary(const Sites& sites, const Rings& rings) {
        std::size_t count = 0;
        for (const Ring& ring : rings)
            count += ring.size();
        edges.reserve(count);
        for (std::uint32_t r = 0; r < rings.size(); ++r) {
            const Ring& ring = rings[r];
            ring_starts.push_back(edges.size());
            for (std::size_t i = 0; i < ring.size(); ++i) {
                edges.push_back({ring[i], ring[(i + 1) % ring.size()], r});
            }
        }
        if (count >= kIndexedRingSize) {
            index.emplace(count, [&](std::size_t i) {
                return edge_bounds(sites, edges[i].a, edges[i].b);
            });
        }
    }

    // Visits edges whose boxes overlap `bounds` until `visit` returns true.
    template <typename Visit>
    bool any_overlap(const Sites& sites, const EdgeBounds& bounds,
                     const Visit& visit) const {
        if (index)
            return index->any_overlap(bounds, visit);
        for (std::size_t i = 0; i < edges.size(); ++i) {
            if (edge_bounds(sites, edges[i].a, edges[i].b).overlaps(bounds) &&
                visit(i)) {
                return true;
            }
        }
        return false;
    }

    bool contains_midpoint(const Sites& sites, SiteIndex s, SiteIndex t) const {
        return midpoint_inside(sites, s, t,
                               [&](const EdgeBounds& ray, const auto& visit) {
                                   any_overlap(sites, ray, [&](std::size_t i) {
                                       return visit(edges[i].a, edges[i].b);
                                   });
                               });
    }
};

// Edges that show two polygons overlap. Without contact between the
// boundaries, only the edges' rings are meaningful.
struct BoundaryConflict {
    std::size_t first;
    std::size_t second;
    bool contact;
};

// Finds where the interiors of two valid polygons overlap. Their boundaries
// may touch, so it is not enough to reject every contact. Interiors overlap
// exactly when the boundaries cross, when they share a segment with both
// interiors on the same side, or when part of one boundary is strictly inside
// the other polygon. Contacts between noncrossing edges are always at sites,
// so splitting edges there leaves pieces that each lie on one side.
std::optional<BoundaryConflict> find_interior_overlap(const Sites& sites,
                                                      const Boundary& first,
                                                      const Boundary& second) {
    struct Contact {
        std::size_t edge;
        std::int64_t distance;  // From the edge's origin.
        SiteIndex site;
        std::size_t other;
    };
    struct Side {
        const Boundary& boundary;
        std::vector<Contact> contacts;
        // Pieces shared with the other boundary, which are not inside it.
        std::vector<std::tuple<std::size_t, SiteIndex, SiteIndex>> shared;

        void add(const Sites& points, std::size_t edge, SiteIndex site,
                 std::size_t other) {
            const auto& from = points[boundary.edges[edge].a];
            const auto& at = points[site];
            contacts.push_back({edge,
                                std::abs(std::int64_t{at.x} - from.x) +
                                    std::abs(std::int64_t{at.y} - from.y),
                                site, other});
        }
    };
    Side sides[2] = {{first, {}, {}}, {second, {}, {}}};
    std::optional<BoundaryConflict> conflict;

    const auto visit = [&](std::size_t i, std::size_t j) {
        const SiteIndex a = first.edges[i].a, b = first.edges[i].b;
        const SiteIndex c = second.edges[j].a, d = second.edges[j].b;
        const std::int64_t ab_c = orient(sites, a, b, c);
        const std::int64_t ab_d = orient(sites, a, b, d);
        const std::int64_t cd_a = orient(sites, c, d, a);
        const std::int64_t cd_b = orient(sites, c, d, b);
        if (opposite_signs(ab_c, ab_d) && opposite_signs(cd_a, cd_b)) {
            conflict = {i, j, true};
            return true;
        }
        SiteIndex met[4];
        std::size_t count = 0;
        const auto meet = [&](SiteIndex site, SiteIndex u, SiteIndex v) {
            if (edge_bounds(sites, u, v)
                    .contains(sites[site].x, sites[site].y) &&
                std::find(met, met + count, site) == met + count) {
                met[count++] = site;
            }
        };
        if (ab_c == 0)
            meet(c, a, b);
        if (ab_d == 0)
            meet(d, a, b);
        if (cd_a == 0)
            meet(a, c, d);
        if (cd_b == 0)
            meet(b, c, d);
        for (std::size_t k = 0; k < count; ++k) {
            sides[0].add(sites, i, met[k], j);
            sides[1].add(sites, j, met[k], i);
        }
        if (count == 2 && ab_c == 0 && ab_d == 0) {
            const auto ahead = [&](SiteIndex from, SiteIndex to) {
                return xy_less(sites[from], sites[to]);
            };
            if (ahead(a, b) == ahead(c, d)) {
                conflict = {i, j, true};
                return true;
            }
            const auto [low, high] = std::minmax(met[0], met[1]);
            sides[0].shared.emplace_back(i, low, high);
            sides[1].shared.emplace_back(j, low, high);
        }
        return false;
    };
    const bool query_first = first.edges.size() <= second.edges.size();
    const Boundary& queried = query_first ? first : second;
    const Boundary& searched = query_first ? second : first;
    for (std::size_t i = 0; i < queried.edges.size(); ++i) {
        const auto& edge = queried.edges[i];
        if (searched.any_overlap(
                sites, edge_bounds(sites, edge.a, edge.b), [&](std::size_t j) {
                    return query_first ? visit(i, j) : visit(j, i);
                })) {
            return conflict;
        }
    }

    for (const std::size_t s : {std::size_t{0}, std::size_t{1}}) {
        Side& side = sides[s];
        const Boundary& other = sides[1 - s].boundary;
        const auto& edges = side.boundary.edges;
        const auto found = [&](std::size_t mine, std::size_t theirs,
                               bool contact) {
            return s == 0 ? BoundaryConflict{mine, theirs, contact}
                          : BoundaryConflict{theirs, mine, contact};
        };
        const auto& starts = side.boundary.ring_starts;
        std::vector<bool> touching(starts.size(), false);
        std::sort(side.contacts.begin(), side.contacts.end(),
                  [](const Contact& lhs, const Contact& rhs) {
                      return lhs.edge != rhs.edge ? lhs.edge < rhs.edge
                                                  : lhs.distance < rhs.distance;
                  });
        std::sort(side.shared.begin(), side.shared.end());
        for (std::size_t k = 0; k < side.contacts.size();) {
            const std::size_t e = side.contacts[k].edge;
            touching[edges[e].ring] = true;
            SiteIndex from = edges[e].a;
            const auto inside = [&](SiteIndex to) {
                if (from == to)
                    return false;
                const auto [low, high] = std::minmax(from, to);
                const bool is_shared =
                    std::binary_search(side.shared.begin(), side.shared.end(),
                                       std::make_tuple(e, low, high));
                const bool result =
                    !is_shared && other.contains_midpoint(sites, from, to);
                from = to;
                return result;
            };
            std::size_t theirs = 0;
            for (; k < side.contacts.size() && side.contacts[k].edge == e;
                 ++k) {
                theirs = side.contacts[k].other;
                if (inside(side.contacts[k].site)) {
                    return found(e, theirs, true);
                }
            }
            if (inside(edges[e].b))
                return found(e, theirs, true);
        }
        // A ring without contacts is wholly inside or wholly outside. With no
        // contacts at all, the outer rings settle it.
        const std::size_t ring_count =
            side.contacts.empty() ? 1 : starts.size();
        for (std::size_t ring = 0; ring < ring_count; ++ring) {
            const std::size_t e = starts[ring];
            if (!touching[ring] &&
                other.contains_midpoint(sites, edges[e].a, edges[e].a)) {
                return found(e, 0, false);
            }
        }
    }
    return std::nullopt;
}

// Where two edges meet, or the first edge's origin if they do not.
Point conflict_location(const Sites& sites, SiteIndex a, SiteIndex b,
                        SiteIndex c, SiteIndex d) {
    const auto at = [&](SiteIndex site) {
        return Point{sites[site].x, sites[site].y};
    };
    if (point_on_segment(sites, c, a, b))
        return at(c);
    if (point_on_segment(sites, d, a, b))
        return at(d);
    if (point_on_segment(sites, a, c, d))
        return at(a);
    if (point_on_segment(sites, b, c, d))
        return at(b);
    // A proper crossing has opposite signs, so the division is well
    // conditioned.
    const auto from = static_cast<double>(orient(sites, a, b, c));
    const auto to = static_cast<double>(orient(sites, a, b, d));
    if ((from < 0) == (to < 0))
        return at(a);
    const double t = from / (from - to);
    const auto along = [t](std::int32_t u, std::int32_t v) {
        return static_cast<std::int32_t>(
            std::llround(u + t * (static_cast<double>(v) - u)));
    };
    return {along(sites[c].x, sites[d].x), along(sites[c].y, sites[d].y)};
}

// Validates the configured polygons against deduplicated sites.
struct Validator {
    // A boundary edge between two sites, or a single vertex when a == b.
    struct BoundaryEdge {
        std::uint32_t polygon;
        std::uint32_t ring;
        SiteIndex a;
        SiteIndex b;
    };

    const Sites& sites;
    const std::vector<std::uint32_t>& original_to_site;
    const std::vector<PolygonDomain>& polygons;

    std::vector<Rings> prepare_polygon_domains(
        std::vector<PolygonError>& errors) const;
    PolygonError polygon_error(PolygonErrorKind kind, const BoundaryEdge& at,
                               const BoundaryEdge& other) const;
    std::optional<PolygonError> prepare_polygon_rings(std::uint32_t polygon,
                                                      Rings& rings) const;
};

// Validation works on normalized rings. Map its sites back to the positions
// the caller listed; this runs only on the failure path.
PolygonError Validator::polygon_error(PolygonErrorKind kind,
                                      const BoundaryEdge& at,
                                      const BoundaryEdge& other) const {
    const auto listed = [&](const BoundaryEdge& edge) {
        const auto& ring = listed_ring(polygons[edge.polygon], edge.ring);
        const std::size_t size = ring.size();
        const auto site = [&](std::size_t i) {
            return original_to_site[ring[i % size]];
        };
        // The ring may be reversed internally, and may list points twice.
        for (std::size_t i = 0; i < size; ++i) {
            const SiteIndex from = site(i);
            const SiteIndex to = edge.a == edge.b ? from : site(i + 1);
            if ((from == edge.a && to == edge.b) ||
                (from == edge.b && to == edge.a)) {
                return PolygonVertex{edge.polygon, edge.ring,
                                     static_cast<std::uint32_t>(i)};
            }
        }
        // A contact point can be inside an edge of this ring.
        for (std::size_t i = 0; edge.a == edge.b && i < size; ++i) {
            if (point_on_segment(sites, edge.a, site(i), site(i + 1))) {
                return PolygonVertex{edge.polygon, edge.ring,
                                     static_cast<std::uint32_t>(i)};
            }
        }
        throw std::logic_error("polygon error is not at a listed edge");
    };
    return {kind, listed(at), listed(other),
            conflict_location(sites, at.a, at.b, other.a, other.b)};
}

// Fills `rings` with the outer ring counterclockwise, then holes clockwise.
std::optional<PolygonError> Validator::prepare_polygon_rings(
    std::uint32_t polygon, Rings& rings) const {
    const PolygonDomain& domain = polygons[polygon];
    rings.reserve(domain.holes.size() + 1);
    Ring sorted;
    for (std::uint32_t r = 0; r <= domain.holes.size(); ++r) {
        const auto& input = listed_ring(domain, r);
        Ring& ring = rings.emplace_back();
        ring.reserve(input.size());
        // Points repeated in a row, or to close the ring, count once.
        for (std::uint32_t i = 0; i < input.size(); ++i) {
            if (input[i] >= original_to_site.size()) {
                const PolygonVertex at{polygon, r, i};
                return PolygonError{PolygonErrorKind::IndexOutOfRange, at, at,
                                    std::nullopt};
            }
            const SiteIndex site = original_to_site[input[i]];
            if (ring.empty() || ring.back() != site)
                ring.push_back(site);
        }
        while (ring.size() > 1 && ring.front() == ring.back()) {
            ring.pop_back();
        }
        if (ring.size() < 3) {
            if (ring.empty()) {
                const PolygonVertex at{polygon, r, 0};
                return PolygonError{PolygonErrorKind::TooFewVertices, at, at,
                                    std::nullopt};
            }
            const BoundaryEdge at{polygon, r, ring[0], ring[0]};
            return polygon_error(PolygonErrorKind::TooFewVertices, at, at);
        }
        sorted = ring;
        std::sort(sorted.begin(), sorted.end());
        const auto repeat = std::adjacent_find(sorted.begin(), sorted.end());
        if (repeat != sorted.end()) {
            const BoundaryEdge at{polygon, r, *repeat, *repeat};
            PolygonError error =
                polygon_error(PolygonErrorKind::RepeatedVertex, at, at);
            // Name the first listing that begins a second visit.
            std::uint32_t vertex = error.other.vertex;
            while (original_to_site[input[vertex]] == *repeat)
                ++vertex;
            while (original_to_site[input[vertex]] != *repeat)
                ++vertex;
            error.at.vertex = vertex;
            return error;
        }
    }

    for (std::uint32_t i = 0; i < rings.size(); ++i) {
        const Ring& ring = rings[i];
        if (auto defect = find_ring_defect(sites, ring)) {
            auto [first, second] = *defect;
            const bool wraps = first == 0 && second + 1 == ring.size();
            if (wraps) {
                std::swap(first, second);
            }
            const auto edge = [&](std::size_t start) {
                return BoundaryEdge{polygon, i, ring[start],
                                    ring[(start + 1) % ring.size()]};
            };
            return polygon_error(wraps || second == first + 1
                                     ? PolygonErrorKind::OverlappingEdges
                                     : PolygonErrorKind::SelfIntersection,
                                 edge(first), edge(second));
        }
        normalize_ring_winding(sites, rings[i], i == 0);
    }

    // Winding is now fixed: cached edge indices remain valid until validation
    // ends. A single ring has no cross-ring checks and needs no additional
    // storage.
    std::vector<EdgeBounds> bounds;
    std::vector<std::optional<BoxIndex>> indexes;
    if (rings.size() > 1) {
        bounds.reserve(rings.size());
        for (const Ring& ring : rings) {
            bounds.push_back(ring_bounds(sites, ring));
        }
        indexes.resize(rings.size());
    }
    std::vector<SiteIndex> shared_vertices;
    std::vector<std::pair<SiteIndex, std::size_t>> contacts;
    std::vector<std::pair<std::size_t, std::size_t>> touching_pairs;
    const auto pairs = overlapping_pairs(bounds);
    for (const auto& [first, second] : pairs) {
        const std::size_t indexed =
            rings[first].size() >= rings[second].size() ? first : second;
        const BoxIndex* index = nullptr;
        if (rings[indexed].size() >= kIndexedRingSize) {
            if (!indexes[indexed]) {
                indexes[indexed].emplace(sites, rings[indexed]);
            }
            index = &*indexes[indexed];
        }
        shared_vertices.clear();
        EdgePair found;
        if (rings_conflict(sites, rings[first], rings[second], first == 0,
                           index, found, shared_vertices)) {
            return polygon_error(PolygonErrorKind::RingsIntersect,
                                 {polygon, second, found.c, found.d},
                                 {polygon, first, found.a, found.b});
        }
        if (!shared_vertices.empty()) {
            touching_pairs.emplace_back(first, second);
            for (const SiteIndex site : shared_vertices) {
                contacts.emplace_back(site, first);
                contacts.emplace_back(site, second);
            }
        }
    }
    const std::size_t cycle = find_contact_cycle(contacts, rings.size());
    if (cycle < contacts.size()) {
        const auto contact = [&](std::size_t i) {
            const auto [site, ring] = contacts[i];
            return BoundaryEdge{polygon, static_cast<std::uint32_t>(ring), site,
                                site};
        };
        // The preceding contact is another ring at the same site.
        return polygon_error(PolygonErrorKind::DisconnectedInterior,
                             contact(cycle), contact(cycle - 1));
    }
    const auto first_vertex = [&](std::uint32_t ring) {
        const SiteIndex site =
            original_to_site[listed_ring(domain, ring).front()];
        return BoundaryEdge{polygon, ring, site, site};
    };
    // The contact tests already settle containment for touching pairs; a
    // first-vertex ray test is valid only for separated boundaries.
    const auto touches = [&](std::size_t first, std::size_t second) {
        return std::binary_search(touching_pairs.begin(), touching_pairs.end(),
                                  std::make_pair(first, second));
    };

    for (std::uint32_t hole = 1; hole < rings.size(); ++hole) {
        if (touches(0, hole))
            continue;
        if (!point_in_ring(sites, rings[hole].front(), rings.front(),
                           indexes[0] ? &*indexes[0] : nullptr)) {
            return polygon_error(PolygonErrorKind::HoleOutsideOuterRing,
                                 first_vertex(hole), first_vertex(0));
        }
    }
    for (const auto& [first, second] : pairs) {
        if (first == 0 || touches(first, second))
            continue;
        const auto& a = sites[rings[first].front()];
        const auto& b = sites[rings[second].front()];
        if ((bounds[second].contains(a.x, a.y) &&
             point_in_ring(sites, rings[first].front(), rings[second])) ||
            (bounds[first].contains(b.x, b.y) &&
             point_in_ring(sites, rings[second].front(), rings[first]))) {
            return polygon_error(PolygonErrorKind::NestedHoles,
                                 first_vertex(second), first_vertex(first));
        }
    }
    return std::nullopt;
}

// Appends to any errors already found; those polygons are not examined again.
std::vector<Rings> Validator::prepare_polygon_domains(
    std::vector<PolygonError>& errors) const {
    struct Candidate {
        std::uint32_t polygon;
        Rings rings;
        EdgeBounds bounds;  // Of the outer ring.
        bool accepted = false;
        std::optional<Boundary> boundary;
    };
    const std::size_t count = polygons.size();
    std::vector<Candidate> candidates;
    candidates.reserve(count);

    std::vector<bool> examined(count, false);
    for (const PolygonError& error : errors) {
        examined[error.at.polygon] = true;
    }
    for (std::uint32_t polygon = 0; polygon < count; ++polygon) {
        if (examined[polygon])
            continue;
        Candidate candidate{polygon, {}, {}, false, {}};
        if (auto error = prepare_polygon_rings(polygon, candidate.rings)) {
            errors.push_back(*error);
        } else {
            candidate.bounds = ring_bounds(sites, candidate.rings.front());
            candidates.push_back(std::move(candidate));
        }
    }

    std::optional<BoxIndex> index;
    if (candidates.size() > 1) {
        index.emplace(candidates.size(),
                      [&](std::size_t i) { return candidates[i].bounds; });
    }
    const auto boundary = [&](Candidate& candidate) -> const Boundary& {
        if (!candidate.boundary) {
            candidate.boundary.emplace(sites, candidate.rings);
        }
        return *candidate.boundary;
    };
    // A polygon conflicts only with accepted ones, so the earlier of two
    // overlapping polygons is kept.
    std::vector<std::size_t> nearby;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        Candidate& later = candidates[i];
        later.accepted = true;
        if (!index)
            continue;
        nearby.clear();
        index->any_overlap(later.bounds, [&](std::size_t j) {
            if (j < i && candidates[j].accepted)
                nearby.push_back(j);
            return false;
        });
        std::sort(nearby.begin(), nearby.end());
        for (const std::size_t j : nearby) {
            Candidate& earlier = candidates[j];
            const auto conflict = find_interior_overlap(
                sites, boundary(earlier), boundary(later));
            if (!conflict)
                continue;
            const auto side = [&](const Candidate& candidate, std::size_t e) {
                const Boundary::Edge& edge = candidate.boundary->edges[e];
                if (conflict->contact) {
                    return BoundaryEdge{candidate.polygon, edge.ring, edge.a,
                                        edge.b};
                }
                const SiteIndex site =
                    original_to_site[listed_ring(polygons[candidate.polygon],
                                                 edge.ring)
                                         .front()];
                return BoundaryEdge{candidate.polygon, edge.ring, site, site};
            };
            errors.push_back(polygon_error(PolygonErrorKind::PolygonsOverlap,
                                           side(later, conflict->second),
                                           side(earlier, conflict->first)));
            later.accepted = false;
            later.boundary.reset();
            break;
        }
    }
    std::sort(errors.begin(), errors.end(),
              [](const PolygonError& lhs, const PolygonError& rhs) {
                  return lhs.at.polygon < rhs.at.polygon;
              });
    std::vector<Rings> domains;
    domains.reserve(candidates.size());
    for (Candidate& candidate : candidates) {
        if (candidate.accepted)
            domains.push_back(std::move(candidate.rings));
    }
    return domains;
}

}  // namespace

const std::vector<std::uint32_t>& listed_ring(const PolygonDomain& polygon,
                                              std::uint32_t ring) {
    return ring == 0 ? polygon.outer_ring : polygon.holes[ring - 1];
}

std::vector<Rings> validate_polygons(
    const std::vector<Site>& sites,
    const std::vector<std::uint32_t>& original_to_site,
    const std::vector<PolygonDomain>& polygons,
    std::vector<PolygonError>& errors) {
    return Validator{sites, original_to_site, polygons}.prepare_polygon_domains(
        errors);
}

// Reports polygons that alone exceed the supported coordinate range, as one
// stray vertex can make them do.
std::vector<PolygonError> find_out_of_range_polygons(
    const Sites& sites, const std::vector<PolygonDomain>& polygons) {
    std::vector<PolygonError> errors;
    std::vector<std::int32_t> xs;
    std::vector<std::int32_t> ys;
    for (std::uint32_t p = 0; p < polygons.size(); ++p) {
        const PolygonDomain& polygon = polygons[p];
        xs.clear();
        ys.clear();
        const auto each_vertex = [&](const auto& visit) {
            for (std::uint32_t r = 0; r <= polygon.holes.size(); ++r) {
                const auto& ring = listed_ring(polygon, r);
                for (std::uint32_t v = 0; v < ring.size(); ++v) {
                    // Sites are still in input order here.
                    if (ring[v] < sites.size()) {
                        visit(sites[ring[v]], PolygonVertex{p, r, v});
                    }
                }
            }
        };
        each_vertex([&](const Site& site, const PolygonVertex&) {
            xs.push_back(site.x);
            ys.push_back(site.y);
        });
        if (xs.empty())
            continue;
        const auto span = [](const std::vector<std::int32_t>& values) {
            const auto [low, high] =
                std::minmax_element(values.begin(), values.end());
            return static_cast<std::uint64_t>(std::int64_t{*high} - *low);
        };
        if (detail::predicate_width_for_spans(span(xs), span(ys)) !=
            PredicateWidth::Unsupported) {
            continue;
        }
        // The median is robust, so the farthest vertex from it is the stray.
        const auto median = [](std::vector<std::int32_t>& values) {
            const auto middle =
                values.begin() + static_cast<std::ptrdiff_t>(values.size() / 2);
            std::nth_element(values.begin(), middle, values.end());
            return std::int64_t{*middle};
        };
        const std::int64_t x = median(xs);
        const std::int64_t y = median(ys);
        std::int64_t farthest = -1;
        PolygonError error{PolygonErrorKind::CoordinateRange, {}, {}, {}};
        each_vertex([&](const Site& site, const PolygonVertex& vertex) {
            const std::int64_t distance =
                std::max(std::abs(site.x - x), std::abs(site.y - y));
            if (distance > farthest) {
                farthest = distance;
                error.at = error.other = vertex;
                error.location = Point{site.x, site.y};
            }
        });
        errors.push_back(error);
    }
    return errors;
}

}  // namespace delaunay32::detail

namespace delaunay32 {
namespace {

const char* describe(PolygonErrorKind kind) {
    switch (kind) {
        case PolygonErrorKind::IndexOutOfRange:
            return "point index is out of range";
        case PolygonErrorKind::TooFewVertices:
            return "ring has fewer than three distinct vertices";
        case PolygonErrorKind::RepeatedVertex:
            return "ring repeats a coordinate";
        case PolygonErrorKind::OverlappingEdges:
            return "consecutive edges overlap";
        case PolygonErrorKind::SelfIntersection:
            return "ring crosses or touches itself";
        case PolygonErrorKind::RingsIntersect:
            return "rings cross, share a segment, or touch from the wrong side";
        case PolygonErrorKind::DisconnectedInterior:
            return "ring contacts disconnect the interior";
        case PolygonErrorKind::HoleOutsideOuterRing:
            return "hole is outside the outer ring";
        case PolygonErrorKind::NestedHoles:
            return "holes are nested";
        case PolygonErrorKind::PolygonsOverlap:
            return "polygon overlaps an earlier polygon";
        case PolygonErrorKind::CoordinateRange:
            return "polygon spans more than the supported coordinate range";
    }
    return "unknown polygon error";
}

std::string to_string(const PolygonVertex& v) {
    return "polygon " + std::to_string(v.polygon) + ", ring " +
           std::to_string(v.ring) + ", vertex " + std::to_string(v.vertex);
}

std::string summarize(const std::vector<PolygonError>& errors) {
    if (errors.empty())
        return "invalid polygons";
    std::string text = delaunay32::to_string(errors.front());
    if (errors.size() > 1) {
        text += " (invalid polygons: " + std::to_string(errors.size()) + ")";
    }
    return text;
}

}  // namespace

std::string to_string(const PolygonError& error) {
    const PolygonVertex& at = error.at;
    const PolygonVertex& other = error.other;
    std::string text = to_string(at) + ": " + describe(error.kind);
    if (error.location) {
        text += " at (" + std::to_string(error.location->x) + ", " +
                std::to_string(error.location->y) + ")";
    }
    if (at.polygon != other.polygon || at.ring != other.ring ||
        at.vertex != other.vertex) {
        text += ", conflicts with " + to_string(other);
    }
    return text;
}

PolygonValidationError::PolygonValidationError(
    std::vector<PolygonError> polygon_errors)
    : std::invalid_argument(summarize(polygon_errors)),
      errors(std::move(polygon_errors)) {}

}  // namespace delaunay32
