// Triangulation of a B-rep into a closed mesh, and the check of it.
#include "topology/round.h"
#include <algorithm>
#include <set>
#include <stdexcept>
#include <utility>

namespace wkern {
namespace {

using Position = std::array<Id, 3>;
using Slices = std::array<std::vector<Coord>, 3>;

Slices divide(const BRep& bound) {
    Slices axes;
    for (const auto& p : bound.points)
        for (int k = 0; k < 3; ++k) axes[k].push_back(p[k]);

    if (bound.contact) {
        // Distinguish parallel topological edges with the same end points.
        std::set<std::pair<Id, Id>> seen;
        for (const auto& r : bound.edges) {
            if (seen.insert(std::minmax(r.a, r.b)).second) continue;
            const auto& a = bound.points[r.a];
            const auto& b = bound.points[r.b];
            const int k = r.curve.axis;
            const auto [low, high] = std::minmax(a[k], b[k]);
            const auto length = std::uint64_t(high) - std::uint64_t(low);
            if (length > 1) axes[k].push_back(low + Coord(length / 2));
        }
    }
    for (auto& row : axes) {
        std::stable_sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
    }
    return axes;
}

class MeshBuilder {
    const BRep& bound;
    Slices axes;
    Mesh mesh;
    std::vector<Position> places;
    std::vector<std::vector<Id>> samples;

    // Both neighboring faces take over the same nodes of every edge.
    void sample_mesh() {
        mesh.points = bound.points;
        for (const auto& p : bound.points) {
            Position place;
            for (int k = 0; k < 3; ++k) {
                const auto& row = axes[k];
                place[k] = Id(std::lower_bound(row.begin(), row.end(), p[k]) - row.begin());
            }
            places.push_back(place);
        }
        for (const auto& r : bound.edges) {
            auto& row = samples.emplace_back();
            Point p = bound.points[r.a];
            const int k = r.curve.axis;
            const Id a = places[r.a][k], b = places[r.b][k];
            row.push_back(a < b ? r.a : r.b);
            for (Id i = std::min(a, b) + 1; i < std::max(a, b); ++i) {
                p[k] = axes[k][i];
                row.push_back(Id(mesh.points.size()));
                mesh.points.push_back(p);
            }
            row.push_back(a < b ? r.b : r.a);
        }
    }

    template<class F>
    void along(const Face& face, F visit) const {
        for (Id l : face.loops) {
            const Id start = bound.loops[l].begin;
            Id i = start;
            do {
                const auto& h = bound.half_edges[i];
                visit(h);
                i = h.next;
            } while (i != start);
        }
    }

    void cover(const Face& face) {
        const int axis = face.surface.axis, u = (axis + 1) % 3, v = (axis + 2) % 3;
        Id left = none, right = 0, lower = none, upper = 0;
        along(face, [&](const HalfEdge& h) {
            const auto& p = places[h.begin];
            left = std::min(left, p[u]);
            right = std::max(right, p[u]);
            lower = std::min(lower, p[v]);
            upper = std::max(upper, p[v]);
        });
        const std::size_t width = right - left + 1;
        std::vector<Id> knots(width * (upper - lower + 1), none);
        struct Slice { Id u, low, high; };
        std::vector<std::vector<Slice>> strips(upper - lower);
        auto index = [&](Id i, Id j) { return (j - lower) * width + (i - left); };
        along(face, [&](const HalfEdge& h) {
            const auto& row = samples[h.edge];
            auto p = places[row.front()];
            const bool vertical = p[u] == places[row.back()][u];
            for (std::size_t k = 0; k < row.size(); ++k) {
                knots[index(p[u], p[v])] = row[k];
                if (vertical && k + 1 < row.size())
                    strips[p[v] - lower].push_back({p[u], row[k], row[k + 1]});
                ++p[vertical ? v : u];
            }
        });
        auto point = [&](Id i, Id j) {
            Id& id = knots[index(i, j)];
            if (id == none) {
                Point p;
                p[axis] = face.surface.level;
                p[u] = axes[u][i];
                p[v] = axes[v][j];
                id = Id(mesh.points.size());
                mesh.points.push_back(p);
            }
            return id;
        };
        // Even-odd per open strip, including all holes.
        for (Id j = lower; j < upper; ++j) {
            auto& slices = strips[j - lower];
            std::stable_sort(slices.begin(), slices.end(),
                      [](const Slice& a, const Slice& b) { return a.u < b.u; });
            if (slices.size() % 2) throw std::logic_error("odd number of intersection points");
            for (std::size_t k = 0; k < slices.size(); k += 2) {
                // At a contact keep the own node of each edge.
                const auto& l = slices[k];
                const auto& r = slices[k + 1];
                for (Id i = l.u; i < r.u; ++i) {
                    const Id a = i == l.u ? l.low : point(i, j);
                    const Id c = i + 1 == r.u ? r.high : point(i + 1, j + 1);
                    Id b = i + 1 == r.u ? r.low : point(i + 1, j);
                    Id d = i == l.u ? l.high : point(i, j + 1);
                    if (face.sense < 0) std::swap(b, d);
                    mesh.triangles.push_back({a, b, c});
                    mesh.triangles.push_back({a, c, d});
                }
            }
        }
    }

public:
    explicit MeshBuilder(const BRep& b) : bound(b), axes(divide(b)) {}
    Mesh make() {
        sample_mesh();
        for (const auto& v : bound.faces) cover(v);
        return std::move(mesh);
    }
};

bool degenerate(const Point& a, const Point& b, const Point& c) {
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3;
        if (a[i] == b[i] && a[i] == c[i]) continue;
        const auto left = (BigInt(b[i]) - a[i]) * (BigInt(c[j]) - a[j]);
        const auto right = (BigInt(b[j]) - a[j]) * (BigInt(c[i]) - a[i]);
        if ((left - right).sign()) return false;
    }
    return true;
}

struct Flank {
    std::uint64_t key;
    bool forward;
};

} // namespace

Mesh triangulate(const BRep& bound) {
    if (bound.freeform) return freeform::triangulate(bound);
    if (!bound.exact.empty()) return mold_mesh(bound);
    if (!bound.round.empty()) return round_mesh(bound);
    return MeshBuilder(bound).make();
}

bool closed(const Mesh& mesh) {
    if (mesh.empty_solid) return mesh.points.empty() && mesh.samples.empty() && mesh.triangles.empty();
    if (!mesh.samples.empty()) return round_close(mesh);
    if (mesh.triangles.empty()) return false;
    std::vector<Flank> flanks;
    flanks.reserve(mesh.triangles.size() * 3);
    const auto& p = mesh.points;
    for (const auto& t : mesh.triangles) {
        for (Id i : t) if (i >= p.size()) return false;
        if (degenerate(p[t[0]], p[t[1]], p[t[2]])) return false;
        for (int i = 0; i < 3; ++i) {
            Id a = t[i], b = t[(i + 1) % 3];
            const auto [low, high] = std::minmax(a, b);
            flanks.push_back({(std::uint64_t(low) << 32) | high, a < b});
        }
    }
    std::stable_sort(flanks.begin(), flanks.end(), [](const Flank& a, const Flank& b) {
        return a.key < b.key;
    });
    if (flanks.size() % 2) return false;
    for (std::size_t i = 0; i < flanks.size(); i += 2) {
        if (flanks[i].key != flanks[i + 1].key || flanks[i].forward == flanks[i + 1].forward ||
            (i && flanks[i].key == flanks[i - 1].key)) return false;
    }
    return true;
}

} // namespace wkern
