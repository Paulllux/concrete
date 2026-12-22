// Meshes of the swept route: polygons with holes (ear clipping, holes with a bridge), convex hulls in 2D and 3D, and
// the conversion to a wkern::Mesh.
#include "core/instr.h"
#include "sweep/swept_internal.h"
#include <algorithm>
#include <limits>
#include <numeric>
#include <unordered_map>
#include "core/libm.h"

namespace wkern::swept10 {

void refuse(const std::string& reason) { throw Unsupported("swept: " + reason); }

void base_perpendicular(const V3& n0, V3& u, V3& v) {
    const V3 n = unit(n0);
    const V3 h = instr::abs(n[0]) < 0.6 ? V3{1,0,0} : instr::abs(n[1]) < 0.6 ? V3{0,1,0} : V3{0,0,1};
    u = unit(cross(h, n));
    v = cross(n, u);
}

// ---------------------------------------------------------------- Gauze
Mesh Gauze::mesh() const {
    Mesh n;
    std::vector<Id> created(p.size(), none);
    for (auto& d : t)
        for (Id i : d)
            if (created[i] == none) {
                created[i] = Id(n.samples.size());
                n.samples.push_back({p[i][0]*1000, p[i][1]*1000, p[i][2]*1000});
            }
    n.triangles.reserve(t.size());
    for (auto& d : t) n.triangles.push_back({created[d[0]], created[d[1]], created[d[2]]});
    return n;
}

// ---------------------------------------------------------------- 2D

namespace {
double cross2(const V2& o, const V2& a, const V2& b) {
    return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0]);
}
}

std::vector<V2> hull2(std::vector<V2> p) {
    std::stable_sort(p.begin(), p.end());
    p.erase(std::unique(p.begin(), p.end()), p.end());
    if (p.size() < 3) return p;
    std::vector<V2> h(2*p.size());
    std::size_t k = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        while (k >= 2 && cross2(h[k-2], h[k-1], p[i]) <= 0) --k;
        h[k++] = p[i];
    }
    for (std::size_t i = p.size()-1, t = k+1; i-- > 0;) {
        while (k >= t && cross2(h[k-2], h[k-1], p[i]) <= 0) --k;
        h[k++] = p[i];
    }
    h.resize(k-1);
    return h;
}

// ---------------------------------------------------------------- ear clipping
std::vector<std::array<Id, 3>> triangulate(std::vector<std::vector<std::pair<V2, Id>>> loops) {
    struct K { V2 p; Id id; };
    auto area = [](const std::vector<std::pair<V2, Id>>& l) {
        double s = 0;
        for (std::size_t i = 0, n = l.size(); i < n; ++i) {
            const auto& a = l[i].first; const auto& b = l[(i+1)%n].first;
            s += a[0]*b[1] - a[1]*b[0];
        }
        return s / 2;
    };
    loops.erase(std::remove_if(loops.begin(), loops.end(), [](auto& l) { return l.size() < 3; }), loops.end());
    if (loops.empty()) return {};
    std::size_t outer = 0;
    for (std::size_t i = 1; i < loops.size(); ++i)
        if (instr::abs(area(loops[i])) > instr::abs(area(loops[outer]))) outer = i;
    std::vector<K> poly;
    {
        auto l = loops[outer];
        if (area(l) < 0) std::reverse(l.begin(), l.end());
        for (auto& [q, id] : l) poly.push_back({q, id});
    }
    std::vector<std::vector<K>> holes;
    for (std::size_t i = 0; i < loops.size(); ++i) {
        if (i == outer) continue;
        auto l = loops[i];
        if (area(l) > 0) std::reverse(l.begin(), l.end());
        std::vector<K> g;
        for (auto& [q, id] : l) g.push_back({q, id});
        holes.push_back(std::move(g));
    }
    auto maxx = [](const std::vector<K>& g) {
        std::size_t m = 0;
        for (std::size_t i = 1; i < g.size(); ++i)
            if (g[i].p[0] > g[m].p[0] || (g[i].p[0] == g[m].p[0] && g[i].p[1] < g[m].p[1])) m = i;
        return m;
    };
    std::stable_sort(holes.begin(), holes.end(), [&](const auto& a, const auto& b) {
        return a[maxx(a)].p[0] > b[maxx(b)].p[0];
    });
    for (const auto& g : holes) {
        const std::size_t m = maxx(g);
        const V2 M = g[m].p;
        // ray towards +x: closest intersection with an edge of the polygon
        double best = std::numeric_limits<double>::infinity();
        std::size_t edge = none, vertex = none;
        const std::size_t n = poly.size();
        for (std::size_t i = 0; i < n; ++i) {
            const V2 a = poly[i].p, b = poly[(i+1)%n].p;
            if (a[1] == M[1]) {
                if (a[0] >= M[0] && a[0] - M[0] < best) { best = a[0] - M[0]; vertex = i; edge = none; }
                continue;
            }
            if (b[1] == M[1]) continue;   // end point on the ray: comes up as a vertex
            if ((a[1] < M[1]) == (b[1] < M[1])) continue;
            const double x = a[0] + (M[1]-a[1])*(b[0]-a[0])/(b[1]-a[1]);
            if (x >= M[0] && x - M[0] < best) { best = x - M[0]; edge = i; vertex = none; }
        }
        std::size_t P;
        if (vertex != none) P = vertex;
        else {
            if (edge == none) refuse("triangulation: hole without a bridge");
            const V2 I{M[0]+best, M[1]};
            const std::size_t a = edge, b = (edge+1)%n;
            P = poly[a].p[0] > poly[b].p[0] ? a : b;
            // convex corner test: a concave corner inside the triangle M, I, P is preferred
            const V2 Pp = poly[P].p;
            double angle = std::numeric_limits<double>::infinity(), dist = angle;
            for (std::size_t i = 0; i < n; ++i) {
                if (i == P) continue;
                const V2 q = poly[i].p;
                const V2 v = poly[(i+n-1)%n].p, w = poly[(i+1)%n].p;
                if (cross2(v, q, w) > 0) continue;     // convex
                const double s1 = cross2(M, I, q), s2 = cross2(I, Pp, q), s3 = cross2(Pp, M, q);
                const bool inner = (s1 >= 0 && s2 >= 0 && s3 >= 0) || (s1 <= 0 && s2 <= 0 && s3 <= 0);
                if (!inner || q[0] < M[0]) continue;
                const double dx = q[0]-M[0], dy = q[1]-M[1];
                const double h = instr::abs(dmath::atan2(dy, dx)), d = dmath::hypot(dx, dy);
                if (h < angle || (h == angle && d < dist)) { angle = h; dist = d; P = i; }
            }
        }
        std::vector<K> created;
        created.reserve(n + g.size() + 2);
        for (std::size_t i = 0; i <= P; ++i) created.push_back(poly[i]);
        for (std::size_t j = 0; j <= g.size(); ++j) created.push_back(g[(m+j)%g.size()]);
        for (std::size_t i = P; i < n; ++i) created.push_back(poly[i]);
        poly = std::move(created);
    }
    // ear clipping
    const std::size_t n = poly.size();
    std::vector<std::size_t> previous(n), next(n);
    for (std::size_t i = 0; i < n; ++i) { previous[i] = (i+n-1)%n; next[i] = (i+1)%n; }
    std::vector<std::array<Id, 3>> out;
    out.reserve(n);
    std::size_t over = n, i = 0, failed = 0;
    auto equal = [](const V2& a, const V2& b) { return a[0] == b[0] && a[1] == b[1]; };
    // an (almost) straight corner is an ear only if there is no other left: otherwise a triangle without area that
    // flips after rounding. First only ears at least 1e-5 of the size of the polygon high, then ears with an angle
    // above 1e-9, then every convex ear.
    double size = 0;
    {
        V2 lo = poly[0].p, hi = poly[0].p;
        for (auto& k : poly) for (int j = 0; j < 2; ++j) { lo[j] = std::min(lo[j], k.p[j]); hi[j] = std::max(hi[j], k.p[j]); }
        size = dmath::hypot(hi[0] - lo[0], hi[1] - lo[1]);
    }
    int strict = 2;
    while (over > 3) {
        const std::size_t a = previous[i], b = next[i];
        const V2 A = poly[a].p, B = poly[i].p, C = poly[b].p;
        const double kr3 = cross2(A, B, C);
        bool ear = kr3 > 0;
        if (ear && strict == 2) {
            if (kr3 <= 1e-5*size*dmath::hypot(C[0] - A[0], C[1] - A[1])) ear = false;
        } else if (ear && strict == 1) {
            const double ab = dmath::hypot(B[0] - A[0], B[1] - A[1]), bc = dmath::hypot(C[0] - B[0], C[1] - B[1]);
            if (kr3 <= 1e-9*ab*bc) ear = false;
        }
        if (ear) {
            for (std::size_t j = next[b]; j != a; j = next[j]) {
                const V2 q = poly[j].p;
                if (equal(q, A) || equal(q, B) || equal(q, C)) continue;
                if (cross2(poly[previous[j]].p, q, poly[next[j]].p) > 0) continue;   // not convex corners
                if (cross2(A, B, q) >= 0 && cross2(B, C, q) >= 0 && cross2(C, A, q) >= 0) { ear = false; break; }
            }
        }
        if (ear) {
            out.push_back({poly[a].id, poly[i].id, poly[b].id});
            next[a] = b; previous[b] = a;
            --over; failed = 0; strict = 2;
            i = a;
        } else {
            i = next[i];
            if (++failed > over) {
                if (strict == 0) refuse("triangulation: no ear");
                --strict; failed = 0;
            }
        }
    }
    {
        const std::size_t a = previous[i], b = next[i];
        if (cross2(poly[a].p, poly[i].p, poly[b].p) <= 0) refuse("triangulation: degenerate remainder");
        out.push_back({poly[a].id, poly[i].id, poly[b].id});
    }
    return out;
}

// ---------------------------------------------------------------- convex hull in 3D
void hull(Gauze& g, const std::vector<V3>& pt) {
    const std::size_t n = pt.size();
    if (n < 4) refuse("hull: too few points");
    V3 lo = pt[0], hi = pt[0];
    for (auto& q : pt) for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], q[k]); hi[k] = std::max(hi[k], q[k]); }
    const double scale = norm(hi - lo), eps = 1e-12 * scale;
    // starting tetrahedron
    std::size_t i0 = 0, i1 = 0, i2 = 0, i3 = 0;
    for (std::size_t i = 0; i < n; ++i) if (norm(pt[i]-pt[i0]) > norm(pt[i1]-pt[i0])) i1 = i;
    double best = -1;
    for (std::size_t i = 0; i < n; ++i) {
        const double d = norm(cross(pt[i1]-pt[i0], pt[i]-pt[i0]));
        if (d > best) { best = d; i2 = i; }
    }
    best = -1;
    const V3 nn = cross(pt[i1]-pt[i0], pt[i2]-pt[i0]);
    for (std::size_t i = 0; i < n; ++i) {
        const double d = instr::abs(dot(nn, pt[i]-pt[i0]));
        if (d > best) { best = d; i3 = i; }
    }
    if (best <= eps * norm(nn)) refuse("hull: planar point cloud");
    struct F { std::size_t a, b, c; V3 n; double d; bool lives; };
    std::vector<F> f;
    std::unordered_map<std::uint64_t, std::size_t> edge;   // oriented edge (a,b) -> face
    auto key = [](std::size_t a, std::size_t b) { return (std::uint64_t(a) << 32) | std::uint64_t(b); };
    auto make = [&](std::size_t a, std::size_t b, std::size_t c) {
        F x{a, b, c, unit(cross(pt[b]-pt[a], pt[c]-pt[a])), 0, true};
        x.d = dot(x.n, pt[a]);
        f.push_back(x);
        const std::size_t k = f.size() - 1;
        edge[key(a,b)] = k; edge[key(b,c)] = k; edge[key(c,a)] = k;
    };
    if (dot(nn, pt[i3]-pt[i0]) > 0) std::swap(i1, i2);
    make(i0, i1, i2); make(i0, i3, i1); make(i1, i3, i2); make(i2, i3, i0);
    std::vector<std::size_t> view;
    std::vector<std::pair<std::size_t, std::size_t>> horizon;
    for (std::size_t i = 0; i < n; ++i) {
        if (i == i0 || i == i1 || i == i2 || i == i3) continue;
        view.clear();
        for (std::size_t k = 0; k < f.size(); ++k)
            if (f[k].lives && dot(f[k].n, pt[i]) - f[k].d > eps) view.push_back(k);
        if (view.empty()) continue;
        for (auto k : view) f[k].lives = false;
        horizon.clear();
        for (auto k : view) {
            const std::size_t r[3] = {f[k].a, f[k].b, f[k].c};
            for (int j = 0; j < 3; ++j) {
                const std::size_t u = r[j], v = r[(j+1)%3];
                auto it = edge.find(key(v, u));
                if (it == edge.end()) refuse("hull: open edge");
                if (f[it->second].lives) horizon.push_back({u, v});
            }
        }
        for (auto k : view) {
            edge.erase(key(f[k].a, f[k].b)); edge.erase(key(f[k].b, f[k].c)); edge.erase(key(f[k].c, f[k].a));
        }
        for (auto [u, v] : horizon) make(u, v, i);
    }
    std::vector<Id> created(n, none);
    for (auto& x : f) {
        if (!x.lives) continue;
        Id d[3];
        const std::size_t r[3] = {x.a, x.b, x.c};
        for (int j = 0; j < 3; ++j) {
            if (created[r[j]] == none) created[r[j]] = g.point(pt[r[j]]);
            d[j] = created[r[j]];
        }
        g.three(d[0], d[1], d[2]);
    }
}

} // namespace wkern::swept10
