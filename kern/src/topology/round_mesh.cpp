// Mesh of a B-rep with round edges: strips, columns and closed fans.
#include "topology/round.h"
#include "core/mesh_settings.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>
#include "core/libm.h"

namespace wkern {
namespace {

using Sample = std::array<double, 3>;
using Branch = std::array<Coord, 4>;

void orders(std::vector<double>& row) {
    std::stable_sort(row.begin(), row.end());
    row.erase(std::unique(row.begin(), row.end()), row.end());
}

// Every open strip has two edges and two columns, which may be single points.
struct MeshEdge { Id a, b; int branch; bool forward; };
struct Node { double v; Id point; int sense; };
using Column = std::vector<Node>;

class Strips {
    Mesh& mesh;
    const std::vector<Sample>& p;
    const int u, v;
    std::vector<MeshEdge> edges;
    std::map<std::pair<double, double>, Column> columns;
    std::vector<Id> left, right;

    Column& column(Id a) {
        // The two half laterals share the columns at the extremes.
        return columns[{p[a][u], v == 1 ? p[a][2] : 0.}];
    }

    void along(Id a, Id b, int sense, std::vector<Id>& row) {
        row.clear();
        row.push_back(a);
        if (a == b) return;
        if (!(p[a][v] < p[b][v])) throw std::logic_error("crossed mesh edges");
        auto& k = column(a);
        auto i = std::upper_bound(k.begin(), k.end(), p[a][v],
            [](double s, const Node& t) { return s < t.v; });
        while (i != k.end() && i->v < p[b][v]) {
            const auto height = i->v;
            Id point = i->point;
            do {
                if (i->sense == sense) point = i->point;
                ++i;
            } while (i != k.end() && i->v == height);
            row.push_back(point);
        }
        row.push_back(b);
    }

    void fill(const MeshEdge& low, const MeshEdge& high) {
        if (p[low.a][u] != p[high.a][u] || p[low.b][u] != p[high.b][u] ||
            low.branch != high.branch || low.forward == high.forward)
            throw std::logic_error("incomplete mesh strip");
        const int sense = low.forward ? 1 : -1;
        along(low.a, high.a, -sense, left);
        along(low.b, high.b, sense, right);
        // Zip the columns together along the shortest diagonal.
        std::size_t i = 0, j = 0;
        while (i + 1 < left.size() || j + 1 < right.size()) {
            Id a = left[i], b = right[j];
            const bool to_left = j + 1 == right.size() ||
                (i + 1 < left.size() &&
                 std::abs(p[left[i + 1]][v] - p[b][v]) < std::abs(p[right[j + 1]][v] - p[a][v]));
            const Id c = to_left ? left[++i] : right[++j];
            if (sense < 0) std::swap(a, b);
            mesh.triangles.push_back({a, b, c});
        }
    }

public:
    Strips(Mesh& n, int axis) : mesh(n), p(n.samples), u(axis == 0 ? 2 : 0), v(axis == 1 ? 2 : 1) {}

    void add(Id a, Id b, int branch) {
        if (p[a][u] == p[b][u]) {
            const int sense = p[a][v] < p[b][v] ? 1 : -1;
            column(a).push_back({p[a][v], a, sense});
            column(b).push_back({p[b][v], b, sense});
        } else {
            column(a).push_back({p[a][v], a, 0});
            column(b).push_back({p[b][v], b, 0});
            const bool forward = p[a][u] < p[b][u];
            if (!forward) std::swap(a, b);
            edges.push_back({a, b, branch, forward});
        }
    }

    void cover() {
        for (auto& item : columns) {
            auto& row = item.second;
            std::stable_sort(row.begin(), row.end(), [](const Node& a, const Node& b) { return a.v < b.v; });
        }
        std::stable_sort(edges.begin(), edges.end(), [&](const MeshEdge& a, const MeshEdge& b) {
            if (a.branch != b.branch) return a.branch < b.branch;
            if (p[a.a][u] != p[b.a][u]) return p[a.a][u] < p[b.a][u];
            if (p[a.a][v] != p[b.a][v]) return p[a.a][v] < p[b.a][v];
            return p[a.b][v] < p[b.b][v];
        });
        if (edges.size() % 2) throw std::logic_error("odd number of mesh edges");
        for (std::size_t i = 0; i < edges.size(); i += 2) fill(edges[i], edges[i + 1]);
    }
};

class MeshBuilder {
    const BRep& bound;
    const double unit; // grid steps per µm
    Mesh mesh;
    std::vector<double> x, y, z;
    std::map<Branch, std::map<double, double>> arc;
    std::vector<std::vector<Id>> edges;

    Branch key(const Edge& r) const {
        const auto& c = r.curve.circle;
        const int sense = mesh.samples[r.a][0] > mesh.samples[r.b][0] ? 1 : -1;
        return {c.x, c.z, c.r, sense * r.curve.sense};
    }

    void divide() {
        for (const auto& k : bound.round)
            mesh.samples.push_back({k.x.value(), double(k.y), k.z.value()});
        for (const auto& r : bound.edges) {
            const auto& a = mesh.samples[r.a];
            const auto& b = mesh.samples[r.b];
            const int axis = r.curve.axis;
            if (axis == 1) {
                // A tangent can end in the middle of a side face.
                if (bound.round_contact) {
                    x.push_back(a[0]);
                    z.push_back(a[2]);
                    y.insert(y.end(), {a[1], b[1], (a[1] + b[1]) / 2});
                    for (Id h : {r.forward, r.back}) {
                        const auto l = bound.half_edges[h].loop;
                        const auto& d = bound.faces[bound.loops[l].face].surface;
                        if (d.axis != 3) continue;
                        const auto& c = d.circle;
                        const int branch = a[2] < double(c.z) ? -1 : 1;
                        arc[{c.x,c.z,c.r,branch}][a[0]] = a[2];
                    }
                }
                continue;
            }
            const int i = axis == 2 ? 2 : 0;
            auto& row = i == 2 ? z : x;
            row.push_back(a[i]);
            row.push_back(b[i]);
            // Distinguish parallel contact edges and arcs of a lens.
            if (bound.round_contact || axis == 3) row.push_back((a[i] + b[i]) / 2);
            if (axis != 3) continue;
            const auto s = key(r);
            auto& points = arc[s];
            points[a[0]] = a[2];
            points[b[0]] = b[2];
        }
        constexpr double quarter = 1.57079632679489662;
        for (const auto& item : arc) {
            const auto& s = item.first;
            const double r = double(s[2]);
            // r * step² / 8 <= 800 µm. Leaves room for rounding the x section.
            const int n = std::max(int(detail::mesh_minimum(1.,16.)),int(std::ceil(quarter * std::sqrt(r / unit) / 80)));
            for (int i = 1; i < n; ++i) {
                const double h = r * dmath::cos(quarter * i / n);
                const double dx = detail::fine_mesh && r < 1000 ? h : std::round(h);
                x.push_back(double(s[0]) - dx);
                x.push_back(double(s[0]) + dx);
            }
        }
        orders(x);
        orders(y);
        orders(z);
    }

    // The same projection and nodes on both sides of every edge.
    void sample_mesh(const Edge& r) {
        auto& row = edges.emplace_back();
        const int axis = r.curve.axis;
        const int i = axis == 3 ? 0 : axis;
        const bool times = mesh.samples[r.a][i] > mesh.samples[r.b][i];
        const Id a = times ? r.b : r.a, b = times ? r.a : r.b;
        Sample point = mesh.samples[a];
        const double end = mesh.samples[b][i];
        if (!(point[i] < end)) throw std::logic_error("edge vanishes in the mesh");
        row.push_back(a);
        const auto& slices = i == 0 ? x : i == 1 ? y : z;
        const auto s = key(r);
        const auto* points = axis == 3 ? &arc.at(s) : nullptr;
        auto it = std::upper_bound(slices.begin(), slices.end(), point[i]);
        for (; it != slices.end() && *it < end; ++it) {
            point[i] = *it;
            if (points) {
                // Reuse earlier rounded intersection points at all depths.
                const auto k = points->find(*it);
                if (k != points->end()) point[2] = k->second;
                else {
                    const double l = double(s[0]) - double(s[2]), h = double(s[0]) + double(s[2]);
                    point[2] = double(s[1]) + double(s[3]) * std::sqrt((*it - l) * (h - *it));
                }
            }
            row.push_back(Id(mesh.samples.size()));
            mesh.samples.push_back(point);
        }
        row.push_back(b);
        if (times) std::reverse(row.begin(), row.end());
        if (axis == 3) {
            const double radius = double(r.curve.circle.r);
            for (std::size_t j = 1; j < row.size(); ++j) {
                const auto& p = mesh.samples[row[j - 1]];
                const auto& q = mesh.samples[row[j]];
                const double dx = p[0] - q[0], dz = p[2] - q[2];
                const double e = 1000 * unit;
                if (radius > e && dx * dx + dz * dz > 4 * e * (2 * radius - e))
                    throw std::logic_error("chord error larger than 1 mm");
            }
        }
    }

    void cover(const Face& face) {
        Strips strips(mesh, face.surface.axis);
        for (Id l : face.loops) {
            const auto start = bound.loops[l].begin;
            Id i = start;
            do {
                const auto& h = bound.half_edges[i];
                const auto& r = bound.edges[h.edge];
                const auto& row = edges[h.edge];
                const int branch = face.surface.axis == 3 ? int(key(r)[3]) : 0;
                for (std::size_t j = 1; j < row.size(); ++j) {
                    Id a = row[j - 1], b = row[j];
                    if (h.begin != r.a) std::swap(a, b);
                    strips.add(a, b, branch);
                }
                i = h.next;
            } while (i != start);
        }
        strips.cover();
    }

public:
    explicit MeshBuilder(const BRep& b, Coord scale = 1) : bound(b), unit(double(scale)) {}
    Mesh make() {
        divide();
        for (const auto& r : bound.edges) sample_mesh(r);
        for (const auto& v : bound.faces) cover(v);
        return std::move(mesh);
    }
};

bool degenerate(const Sample& a, const Sample& b, const Sample& c) {
    // Every strip triangle has an axis side. Compare without subtraction.
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        if (a[i] == b[i] && a[j] == b[j])
            return a[k] == b[k] || (a[i] == c[i] && a[j] == c[j]);
        if (a[i] == c[i] && a[j] == c[j])
            return a[k] == c[k] || (a[i] == b[i] && a[j] == b[j]);
        if (b[i] == c[i] && b[j] == c[j])
            return b[k] == c[k] || (a[i] == b[i] && a[j] == b[j]);
    }
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3;
        if ((b[i] - a[i]) * (c[j] - a[j]) != (c[i] - a[i]) * (b[j] - a[j])) return false;
    }
    return true;
}

} // namespace

Mesh round_mesh(const BRep& bound) {
    return MeshBuilder(bound).make();
}

Mesh round_mesh(const BRep& bound, Coord unit) {
    if (unit <= 0) throw std::invalid_argument("invalid mesh unit");
    return MeshBuilder(bound,unit).make();
}

bool round_close(const Mesh& mesh) {
    const auto& p = mesh.samples;
    const auto n = mesh.triangles.size();
    if (!n || n % 2 || n > none / 3 || p.size() > none) return false;
    for (const auto& a : p)
        for (double c : a) if (!std::isfinite(c)) return false;

    // Collect per node all triangle corners with that node as apex. The index of a corner is 3 times the
    // triangle index plus its position.
    std::vector<Id> first(p.size(), none), previous(3 * n);
    Id nr = 0;
    for (const auto& t : mesh.triangles) {
        for (Id i : t) if (i >= p.size()) return false;
        if (degenerate(p[t[0]], p[t[1]], p[t[2]])) return false;
        for (Id i : t) {
            previous[nr] = first[i];
            first[i] = nr++;
        }
    }

    // Around u every oriented triangle (u,v,w) gives a step v -> w. One cycle through all steps means both one
    // closed fan and exactly one side u -> v and one side v -> u for every neighbor v.
    std::vector<Id> follow(p.size(), none);
    for (Id angle : first) {
        if (angle == none) return false;
        Id begin = none, count = 0;
        for (Id i = angle; i != none; i = previous[i]) {
            const auto& t = mesh.triangles[i / 3];
            const Id v = t[(i + 1) % 3], w = t[(i + 2) % 3];
            if (follow[v] != none) return false;
            follow[v] = w;
            begin = v;
            ++count;
        }
        Id v = begin;
        for (Id i = 0; i < count; ++i) {
            Id w = follow[v];
            if (w == none) return false;
            follow[v] = none;
            v = w;
        }
        if (v != begin) return false;
    }
    return true;
}

} // namespace wkern
