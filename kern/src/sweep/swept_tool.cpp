// Tool parts, support functions and projections onto a plane.
#include "core/instr.h"
#include "sweep/swept_family.h"
#include "sweep/swept_exact_region.h"
#include <algorithm>

namespace wkern::swept10 {


// ---------------------------------------------------------------- tool
namespace {
Part rev_part(const V3& p0, const V3& p1, std::vector<V2> profile) {
    Part d;
    d.kind = Part::rev;
    d.p = p0;
    d.a = unit(p1 - p0);
    d.profile = std::move(profile);
    return d;
}
void read_parts(const Json& j, std::vector<Part>& out) {
    if (is_kind(j, "union")) {
        for (std::size_t i = 1; i < j.size(); ++i) read_parts(j[i], out);
        return;
    }
    if (is_kind(j, "revolved")) {
        Part d;
        d.p = j[1].v3(); d.a = unit(j[2].v3());
        for (auto& q : j[3].a) {
            d.profile.push_back({q[0].num(), q[1].num()});
            if (d.profile.back()[1] < 0) refuse("revolved: radius negative");
        }
        if (d.profile.size() < 3) refuse("revolved: profile too short");
        out.push_back(d);
        return;
    }
    if (is_kind(j, "cylinder")) {
        const V3 p0 = j[1].v3(), p1 = j[2].v3();
        const double L = norm(p1 - p0), r = j[3].num();
        out.push_back(rev_part(p0, p1, {{0, 0}, {0, r}, {L, r}, {L, 0}}));
        return;
    }
    if (is_kind(j, "cone")) {
        const V3 p0 = j[1].v3(), p1 = j[2].v3();
        const double L = norm(p1 - p0), r0 = j[3].num(), r1 = j[4].num();
        std::vector<V2> pr{{0, 0}};
        if (r0 > 0) pr.push_back({0, r0});
        if (r1 > 0) pr.push_back({L, r1});
        pr.push_back({L, 0});
        out.push_back(rev_part(p0, p1, pr));
        return;
    }
    if (is_kind(j, "tube")) {
        const V3 p0 = j[1].v3(), p1 = j[2].v3();
        const double L = norm(p1 - p0), r0 = j[3].num(), r1 = j[4].num();
        if (!(r1 > r0 && r0 > 0)) refuse("tube: radii");
        out.push_back(rev_part(p0, p1, {{0, r0}, {0, r1}, {L, r1}, {L, r0}}));
        return;
    }
    if (is_kind(j, "torus")) {
        Part d; d.kind = Part::torus; d.t = read_torus(j); out.push_back(d);
        return;
    }
    if (is_kind(j, "ellipsoid")) {
        Part d; d.kind = Part::ellipsoid; d.c = j[1].v3(); d.half_axis = j[2].v3();
        for (double x : d.half_axis) if (!(x > 0)) refuse("ellipsoid: semi-axis not positive");
        out.push_back(d);
        return;
    }
    if (is_kind(j, "cuboid")) {
        Part d; d.kind = Part::box; d.d = read_box(j); out.push_back(d);
        return;
    }
    refuse("unknown shape of the tool");
}
}

Tool read_tool(const Json& j) {
    Tool g;
    read_parts(j, g.parts);
    return g;
}

double Part::support(const V3& w) const {
    switch (kind) {
    case rev: {
        const double s = instr::sqrt(std::max(0.0, 1 - dot(a, w)*dot(a, w)));
        double m = -1e300;
        for (auto& q : profile) m = std::max(m, dot(p + q[0]*a, w) + q[1]*s);
        return m;
    }
    case torus: {
        const double s = instr::sqrt(std::max(0.0, 1 - dot(t.axis, w)*dot(t.axis, w)));
        return dot(t.c, w) + t.R*s + t.r;
    }
    case ellipsoid:
        return dot(c, w) + instr::sqrt(half_axis[0]*half_axis[0]*w[0]*w[0] + half_axis[1]*half_axis[1]*w[1]*w[1] +
                                     half_axis[2]*half_axis[2]*w[2]*w[2]);
    case box: {
        double m = -1e300;
        for (auto& q : d.angles()) m = std::max(m, dot(q, w));
        return m;
    }
    }
    return 0;
}

double Tool::support(const V3& w) const {
    double m = -1e300;
    for (auto& d : parts) m = std::max(m, d.support(w));
    return m;
}

// ---------------------------------------------------------------- meshes

// ---------------------------------------------------------------- exact planar regions
// Shadow of a part along dh on the plane (U, V) as an exact region (lines and circular arcs).
vx::Region shadow(const FaceBuild& b, const Part& d, const V3& dh, const V3& U, const V3& V) {
    auto face = [&](const V3& x) { return V2{dot(x, U), dot(x, V)}; };
    switch (d.kind) {
    case Part::rev: {
        const double c = dot(d.a, dh);
        if (instr::abs(instr::abs(c) - 1) < 1e-12) {
            double lo = 1e300, hi = 0;
            for (auto& q : d.profile) { lo = std::min(lo, q[1]); hi = std::max(hi, q[1]); }
            if (lo <= 1e-12*hi) return b.disk(face(d.p), hi);
            return b.ring(face(d.p), lo, hi);
        }
        if (instr::abs(c) > 1e-12) refuse("axis of revolution slanted to the translation");
        // perpendicular: {(α, h): |h| <= ρmax(α)}, ρmax the upper envelope of the profile
        const V3 e = unit(cross(d.a, dh));
        const auto& pr = d.profile;
        std::vector<double> axis;
        for (auto& q : pr) axis.push_back(q[0]);
        std::stable_sort(axis.begin(), axis.end());
        axis.erase(std::unique(axis.begin(), axis.end()), axis.end());
        std::vector<V2> upper;   // (α, ρ)
        auto top = [&](double a0, double a1) -> std::pair<double, double> {
            const double m = (a0 + a1)/2;
            double best = -1, v0 = 0, v1 = 0;
            for (std::size_t i = 0; i < pr.size(); ++i) {
                const V2 A = pr[i], B = pr[(i+1)%pr.size()];
                if (std::min(A[0], B[0]) > a0 || std::max(A[0], B[0]) < a1 || A[0] == B[0]) continue;
                auto op = [&](double x) { return A[1] + (B[1] - A[1])*(x - A[0])/(B[0] - A[0]); };
                if (op(m) > best) { best = op(m); v0 = op(a0); v1 = op(a1); }
            }
            if (best < 0) refuse("profile with a gap along the axis");
            return {v0, v1};
        };
        for (std::size_t i = 0; i + 1 < axis.size(); ++i) {
            auto [v0, v1] = top(axis[i], axis[i+1]);
            if (upper.empty() || upper.back()[0] != axis[i] || upper.back()[1] != v0) upper.push_back({axis[i], v0});
            upper.push_back({axis[i+1], v1});
        }
        std::vector<V2> v;
        // forward above, back below; a point on the axis (ρ = 0) only once
        for (auto& q : upper) v.push_back(face(d.p + q[0]*d.a + q[1]*e));
        for (auto it = upper.rbegin(); it != upper.rend(); ++it)
            if ((*it)[1] > 0) v.push_back(face(d.p + (*it)[0]*d.a - (*it)[1]*e));
        return b.polygon(v);
    }
    case Part::torus: {
        const double c = dot(d.t.axis, dh);
        if (instr::abs(instr::abs(c) - 1) < 1e-12) return b.ring(face(d.t.c), d.t.R - d.t.r, d.t.R + d.t.r);
        if (instr::abs(c) > 1e-12) refuse("torus axis slanted to the translation");
        const V3 e = unit(cross(d.t.axis, dh)), n = cross(dh, e);
        const V3 a = d.t.c + d.t.R*e, z = d.t.c - d.t.R*e;
        auto rh = b.polygon({face(a + d.t.r*n), face(z + d.t.r*n), face(z - d.t.r*n), face(a - d.t.r*n)});
        return vx::csg({rh, b.disk(face(a), d.t.r), b.disk(face(z), d.t.r)}, {0, 1, 1});
    }
    case Part::box: {
        std::vector<V2> p;
        for (auto& q : d.d.angles()) p.push_back(face(q));
        return b.polygon(hull2(p));
    }
    case Part::ellipsoid:
        refuse("shadow of an ellipsoid is not a line or circle");
    }
    refuse("shadow");
}

} // namespace wkern::swept10
