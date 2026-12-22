#pragma once
// Tool in the frame of a rotation axis (z = the axis) for the rotation families: per height the ρ range of the section
// with derivatives, and a covering for the angle window.
#include "core/instr.h"
#include "sweep/swept_family.h"
#include <algorithm>
#include <memory>
#include "core/libm.h"

namespace wkern::swept10::dv {


struct System {
    V3 p{}, u{}, v{}, a{};
    V3 to(const V3& x) const { const V3 y = x - p; return {dot(y, u), dot(y, v), dot(y, a)}; }
    V3 direction(const V3& x) const { return {dot(x, u), dot(x, v), dot(x, a)}; }
    V3 back(const V3& q) const { return p + q[0]*u + q[1]*v + q[2]*a; }
};
inline System system(const V3& p, const V3& axis) {
    System s;
    s.p = p;
    s.a = unit(axis);
    V3 x{1, 0, 0};
    if (instr::abs(dot(x, s.a)) > 0.9) x = {0, 1, 0};
    s.u = unit(x - dot(x, s.a)*s.a);
    s.v = cross(s.a, s.u);
    return s;
}

inline double kr(const V2& a, const V2& b) { return a[0]*b[1] - a[1]*b[0]; }
inline double in2(const V2& a, const V2& b) { return a[0]*b[0] + a[1]*b[1]; }
inline V2 min2(const V2& a, const V2& b) { return {a[0] - b[0], a[1] - b[1]}; }

// Section point at height z with its derivative to z and a fixed name (for the switch points).
struct Hp { V2 p, dp; int id; };
// ρ range [a, b] of the section with derivatives; ib = name of the furthest point.
struct Rho {
    bool empty = true;
    double a = 0, da = 0, b = 0, db = 0;
    int ib = -1;
    V2 pa{}, pb{};   // the closest and the furthest point of the section (for their angle)
};

inline std::vector<Hp> hull_hp(std::vector<Hp> h) {
    std::stable_sort(h.begin(), h.end(), [](const Hp& x, const Hp& y) { return x.p < y.p; });
    if (h.size() < 3) return h;
    std::vector<Hp> r(2*h.size());
    std::size_t k = 0;
    for (std::size_t i = 0; i < h.size(); ++i) {
        while (k >= 2 && kr(min2(r[k-1].p, r[k-2].p), min2(h[i].p, r[k-2].p)) <= 0) --k;
        r[k++] = h[i];
    }
    for (std::size_t i = h.size() - 1, t = k + 1; i-- > 0;) {
        while (k >= t && kr(min2(r[k-1].p, r[k-2].p), min2(h[i].p, r[k-2].p)) <= 0) --k;
        r[k++] = h[i];
    }
    r.resize(k - 1);
    return r;
}

// Distance from the origin to the segment [P, Q] with derivative.
inline void distance_piece(const Hp& P, const Hp& Q, double& d, double& dd, V2& X) {
    const V2 e = min2(Q.p, P.p), the = min2(Q.dp, P.dp);
    const double L2 = in2(e, e);
    const double t = L2 > 0 ? -in2(P.p, e)/L2 : 0;
    auto point = [&](const Hp& Y) {
        d = dmath::hypot(Y.p[0], Y.p[1]);
        dd = d > 0 ? in2(Y.p, Y.dp)/d : 0;
        X = Y.p;
    };
    if (L2 == 0 || t <= 0) return point(P);
    if (t >= 1) return point(Q);
    const double L = instr::sqrt(L2), c = kr(e, P.p);
    const double dc = kr(the, P.p) + kr(e, P.dp), dL = in2(e, the)/L;
    d = instr::abs(c)/L;
    dd = (c < 0 ? -1 : 1)*(dc*L - c*dL)/L2;
    X = {P.p[0] + t*e[0], P.p[1] + t*e[1]};
}

inline Rho rho_polygon(std::vector<Hp> h) {
    Rho r;
    if (h.empty()) return r;
    r.empty = false;
    h = hull_hp(std::move(h));
    double best = -1;
    for (auto& x : h) {
        const double n = dmath::hypot(x.p[0], x.p[1]);
        if (n > best) { best = n; r.b = n; r.db = n > 0 ? in2(x.p, x.dp)/n : 0; r.ib = x.id; r.pb = x.p; }
    }
    if (h.size() >= 3) {
        bool inner = true;
        for (std::size_t i = 0; i < h.size() && inner; ++i) {
            const auto& P = h[i]; const auto& Q = h[(i+1) % h.size()];
            if (kr(min2(Q.p, P.p), {-P.p[0], -P.p[1]}) < 0) inner = false;
        }
        if (inner) { r.a = 0; r.da = 0; return r; }
    }
    double best_d = 1e300;
    const std::size_t n = h.size();
    for (std::size_t i = 0; i < (n >= 3 ? n : n - 1 + (n == 1)); ++i) {
        double d, dd;
        V2 X;
        distance_piece(h[i], h[(i+1) % n], d, dd, X);
        if (d < best_d) { best_d = d; r.a = d; r.da = dd; r.pa = X; }
    }
    return r;
}

// Angle of the circle of radius ρ on the boundary of a convex polygon (without the origin): sign = +1 the largest, -1
// the smallest, measured around hm. Branch piece: on [r0, r1] that extreme lies on side ie (from h[ie] to h[ie+1]) at
// parameter t0 .. t1; between the radii of vertices and foot points the side does not switch, a switch in between is
// located (bisection).
struct BranchPiece { int ie; double t0, t1; };
inline double angle_round(const V2& X, double hm) {
    const V2 m{dmath::cos(hm), dmath::sin(hm)};
    return hm + dmath::atan2(kr(m, X), in2(m, X));
}
inline bool extreme_angle(const std::vector<Hp>& h, double q, double hm, int sign, double& v, int& ie, int& sg) {
    const std::size_t n = h.size();
    double best = -1e300;
    ie = -1; sg = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const V2 P = h[i].p, E = min2(h[(i+1)%n].p, P);
        const double A2 = in2(E, E);
        if (A2 == 0) continue;
        const double B = in2(P, E), k = kr(P, E);
        double d = A2*q*q - k*k;   // = B² - A2(|P|² - q²)
        if (d < 0) { if (d > -1e-12*A2*q*q) d = 0; else continue; }
        for (int g : {-1, 1}) {
            const double t = (-B + g*instr::sqrt(d))/A2;
            if (t < -1e-12 || t > 1 + 1e-12) continue;
            const double tc = std::clamp(t, 0.0, 1.0);
            const double a = angle_round({P[0] + tc*E[0], P[1] + tc*E[1]}, hm);
            if (sign*a > best) { best = sign*a; v = a; ie = int(i); sg = g; }
        }
    }
    return ie >= 0;
}
inline std::vector<BranchPiece> branches_angle(const std::vector<Hp>& h, double r0, double r1, double hm, int sign) {
    std::vector<BranchPiece> out;
    const std::size_t n = h.size();
    std::vector<double> br{r0, r1};
    for (std::size_t i = 0; i < n; ++i) {
        const double q = dmath::hypot(h[i].p[0], h[i].p[1]);
        if (q > r0 && q < r1) br.push_back(q);
        const V2 E = min2(h[(i+1)%n].p, h[i].p);
        const double A2 = in2(E, E);
        if (A2 == 0) continue;
        const double t = -in2(h[i].p, E)/A2;
        if (t > 0 && t < 1) {
            const double f = instr::abs(kr(h[i].p, E))/instr::sqrt(A2);
            if (f > r0 && f < r1) br.push_back(f);
        }
    }
    std::stable_sort(br.begin(), br.end());
    br.erase(std::unique(br.begin(), br.end()), br.end());
    auto branch = [&](double q, int& ie, int& sg) { double v; extreme_angle(h, q, hm, sign, v, ie, sg); };
    auto t_op = [&](int ie, int sg, double q) {
        const V2 P = h[std::size_t(ie)].p, E = min2(h[(std::size_t(ie)+1)%n].p, P);
        // at a foot point (tangent circle) d is zero up to rounding: then exactly the foot point, otherwise the root
        // of that rounding costs up to 1e-8 along the side
        const double A2 = in2(E, E), k = kr(P, E);
        double d = A2*q*q - k*k;
        if (d <= 1e-13*A2*q*q) d = 0;
        return std::clamp((-in2(P, E) + sg*instr::sqrt(d))/A2, 0.0, 1.0);
    };
    for (std::size_t k = 0; k + 1 < br.size(); ++k) {
        std::vector<double> rr{br[k]};
        const int NP = 6;
        int ip, sp;
        branch(br[k] + (br[k+1] - br[k])/(2*NP), ip, sp);
        for (int j = 1; j < NP; ++j) {
            const double q = br[k] + (br[k+1] - br[k])*(j + 0.5)/NP;
            int ie, sg;
            branch(q, ie, sg);
            if (ie != ip || sg != sp) {
                double lo = br[k] + (br[k+1] - br[k])*(j - 0.5)/NP, hi = q;
                for (int it = 0; it < 200; ++it) {
                    const double mq = (lo + hi)/2;
                    if (mq <= lo || mq >= hi) break;
                    int i2, s2;
                    branch(mq, i2, s2);
                    (i2 == ip && s2 == sp ? lo : hi) = mq;
                }
                rr.push_back((lo + hi)/2);
                ip = ie; sp = sg;
            }
        }
        rr.push_back(br[k+1]);
        for (std::size_t j = 0; j + 1 < rr.size(); ++j) {
            int ie, sg;
            branch((rr[j] + rr[j+1])/2, ie, sg);
            if (ie < 0) refuse("circle misses the section");
            const double t0 = t_op(ie, sg, rr[j]), t1 = t_op(ie, sg, rr[j+1]);
            if (t0 != t1) out.push_back({ie, t0, t1});
        }
    }
    return out;
}

// ---------------------------------------------------------------- shapes in the frame of the axis
struct Shape {
    double zlo = 0, zhi = 0;
    std::vector<double> kink;       // breaks inside (zlo, zhi)
    std::vector<V3> enveloping;      // vertices of a convex solid that contains the tool
    std::vector<std::pair<V3, double>> spheres;   // or: balls that together cover the tool
    std::vector<std::pair<V3, double>> covering() const {
        auto b = spheres;
        for (auto& q : enveloping) b.push_back({q, 0.0});
        return b;
    }
    virtual ~Shape() = default;
    // side: -1 the limit from below, +1 from above, 0 inside a smooth piece
    virtual Rho rho(double z, int flank) const = 0;
    // the section as a convex polygon (counter-clockwise), if the tool has one
    virtual std::vector<Hp> polygon(double, int) const { return {}; }
    bool present(double z, int flank) const {
        if (flank < 0) return z > zlo && z <= zhi;
        if (flank > 0) return z >= zlo && z < zhi;
        return z >= zlo && z <= zhi;
    }
};

// Convex polyhedron {x : n·x <= d}.
struct Polyhedron : Shape {
    std::vector<V3> hp;
    std::vector<std::pair<int, int>> edges;   // not horizontal, z(first) < z(second)
    explicit Polyhedron(const std::vector<std::array<double, 4>>& vl) {
        double scale = 1;
        for (auto& v : vl) scale = std::max(scale, instr::abs(v[3]));
        const double tol = 1e-9*scale;
        std::vector<std::vector<int>> active;
        const int n = int(vl.size());
        for (int i = 0; i < n; ++i)
            for (int j = i+1; j < n; ++j)
                for (int k = j+1; k < n; ++k) {
                    const V3 a{vl[i][0], vl[i][1], vl[i][2]}, b{vl[j][0], vl[j][1], vl[j][2]}, c{vl[k][0], vl[k][1], vl[k][2]};
                    const double det = dot(a, cross(b, c));
                    if (instr::abs(det) < 1e-12*norm(a)*norm(b)*norm(c)) continue;
                    const V3 x = (1/det)*(vl[i][3]*cross(b, c) + vl[j][3]*cross(c, a) + vl[k][3]*cross(a, b));
                    bool ok = true;
                    for (auto& v : vl) if (v[0]*x[0] + v[1]*x[1] + v[2]*x[2] > v[3] + tol*norm(V3{v[0], v[1], v[2]})) { ok = false; break; }
                    if (!ok) continue;
                    bool is_double = false;
                    for (auto& q : hp) if (norm(q - x) <= tol) { is_double = true; break; }
                    if (is_double) continue;
                    hp.push_back(x);
                    std::vector<int> act;
                    for (int m = 0; m < n; ++m)
                        if (instr::abs(vl[m][0]*x[0] + vl[m][1]*x[1] + vl[m][2]*x[2] - vl[m][3]) <= tol*norm(V3{vl[m][0], vl[m][1], vl[m][2]}))
                            act.push_back(m);
                    active.push_back(act);
                }
        if (hp.size() < 4) refuse("polyhedron: no solid");
        zlo = 1e300; zhi = -1e300;
        for (auto& q : hp) { zlo = std::min(zlo, q[2]); zhi = std::max(zhi, q[2]); }
        for (std::size_t i = 0; i < hp.size(); ++i)
            for (std::size_t j = i+1; j < hp.size(); ++j) {
                int common = 0;
                for (int x : active[i]) if (std::find(active[j].begin(), active[j].end(), x) != active[j].end()) ++common;
                if (common < 2) continue;
                if (hp[i][2] == hp[j][2]) continue;
                edges.push_back(hp[i][2] < hp[j][2] ? std::pair<int,int>{int(i), int(j)} : std::pair<int,int>{int(j), int(i)});
            }
        for (auto& q : hp) if (q[2] > zlo && q[2] < zhi) kink.push_back(q[2]);
        enveloping = hp;
    }
    std::vector<Hp> polygon(double z, int flank) const override {
        if (!present(z, flank)) return {};
        std::vector<Hp> h;
        for (std::size_t e = 0; e < edges.size(); ++e) {
            const V3& P = hp[edges[e].first];
            const V3& Q = hp[edges[e].second];
            const bool act = flank > 0 ? (P[2] <= z && z < Q[2]) : flank < 0 ? (P[2] < z && z <= Q[2]) : (P[2] <= z && z <= Q[2]);
            if (!act) continue;
            const double hz = Q[2] - P[2], t = (z - P[2])/hz;
            h.push_back({{P[0] + t*(Q[0] - P[0]), P[1] + t*(Q[1] - P[1])}, {(Q[0] - P[0])/hz, (Q[1] - P[1])/hz}, int(e)});
        }
        return hull_hp(std::move(h));
    }
    Rho rho(double z, int flank) const override {
        if (!present(z, flank)) return {};
        return rho_polygon(polygon(z, flank));
    }
};

// Cylinder with a horizontal axis (perpendicular to the rotation axis): every section is a rectangle.
struct Lying : Shape {
    V3 P0{}, P1{};
    double r = 0;
    V2 n{};
    Lying(const V3& a, const V3& b, double r_) : P0(a), P1(b), r(r_) {
        const V2 e{b[0] - a[0], b[1] - a[1]};
        const double L = dmath::hypot(e[0], e[1]);
        n = {-e[1]/L, e[0]/L};
        zlo = a[2] - r; zhi = a[2] + r;
        for (const V3& P : {P0, P1})
            for (double s : {-r, r})
                for (double t : {-r, r}) enveloping.push_back({P[0] + s*n[0], P[1] + s*n[1], P[2] + t});
    }
    std::vector<Hp> polygon(double z, int flank) const override {
        if (!present(z, flank)) return {};
        const double dz = z - P0[2], w = instr::sqrt(std::max(0.0, r*r - dz*dz)), dw = w > 0 ? -dz/w : 0;
        std::vector<Hp> h;
        int id = 0;
        for (const V3& P : {P0, P1})
            for (double s : {-1.0, 1.0})
                h.push_back({{P[0] + s*w*n[0], P[1] + s*w*n[1]}, {s*dw*n[0], s*dw*n[1]}, id++});
        return hull_hp(std::move(h));
    }
    Rho rho(double z, int flank) const override {
        if (!present(z, flank)) return {};
        return rho_polygon(polygon(z, flank));
    }
};

// Ring about an upright axis (parallel to the rotation axis) with radii rin(z) <= rout(z).
struct Upright : Shape {
    V2 c{};
    double D = 0;
    std::function<void(double, double&, double&, double&, double&)> radii;
    Rho rho(double z, int flank) const override {
        if (!present(z, flank)) return {};
        double ri, dri, ro, dro;
        radii(z, ri, dri, ro, dro);
        Rho r;
        r.empty = false;
        r.b = D + ro; r.db = dro; r.ib = 0;
        r.a = 0; r.da = 0;
        if (D - ro > r.a) { r.a = D - ro; r.da = -dro; }
        if (ri - D > r.a) { r.a = ri - D; r.da = dri; }
        if (D > 0) {
            r.pa = {c[0]/D*(D - ro), c[1]/D*(D - ro)};
            r.pb = {c[0]/D*r.b, c[1]/D*r.b};
        }
        return r;
    }
};

// Upright cylinder, halved by the plane through its axis and the rotation axis: the half with n·(x - c) <= 0. The
// section is a half disk; its diameter lies on the ray through c, so the ρ range is [D - r, D + r] with both extreme
// points on that ray.
struct HalfUpright : Shape {
    V2 c{}, n{};
    double D = 0, r = 0;
    HalfUpright(const V3& a, const V3& b, double r_, const V3& nw) : r(r_) {
        c = {a[0], a[1]};
        D = dmath::hypot(c[0], c[1]);
        const double nn = dmath::hypot(nw[0], nw[1]);
        if (!(nn > 0) || instr::abs(nw[2]) > 1e-12*norm(nw)) refuse("half cylinder: cutting plane not upright");
        n = {nw[0]/nn, nw[1]/nn};
        if (!(D > r) || instr::abs(in2(n, c)) > 1e-12*D) refuse("half cylinder: cutting plane not through the rotation axis");
        zlo = std::min(a[2], b[2]); zhi = std::max(a[2], b[2]);
        for (double z : {zlo, zhi})
            for (double s : {-r, r}) for (double t : {-r, r}) enveloping.push_back({c[0] + s, c[1] + t, z});
    }
    Rho rho(double z, int flank) const override {
        if (!present(z, flank)) return {};
        Rho q;
        q.empty = false;
        q.a = D - r; q.b = D + r; q.ib = 0;
        q.pa = {c[0]/D*q.a, c[1]/D*q.a};
        q.pb = {c[0]/D*q.b, c[1]/D*q.b};
        return q;
    }
};

// Torus with a slanted axis. The tube is the set of points within r of the center circle q(θ); at height z every q
// with
// z - q_z| <= r gives a disk with center q_h and radius w = √(r² - (z - q_z)²), with ρ range [max(0, |q_h| - w),
// q_h| + w]. So b(z) = max_θ (|q_h| + w), a(z) = min_θ (|q_h| - w)⁺, and b'(z) = ∂w/∂z at the optimum (envelope theorem).
// If R·sin(tilt) <= r, the set of admitted θ is an arc (or the whole circle): the intervals depend continuously on a
// connected parameter, so their union is one interval.
struct SlantedTorus : Shape {
    V3 c{}, e1{}, e2{};
    double R = 0, r = 0;
    SlantedTorus(const V3& c_, const V3& n, double R_, double r_) : c(c_), R(R_), r(r_) {
        base_perpendicular(n, e1, e2);
        const double A = R*instr::sqrt(std::max(0.0, 1 - n[2]*n[2]));
        if (A > r) refuse("slanted torus: section not proven connected (R sin tilt > r)");
        zlo = c[2] - A - r; zhi = c[2] + A + r;
        // balls around M points of the center circle with radius r + R·π/M: every point of the arc lies within R·π/M
        // of the closest sample
        const int M = 720;
        for (int k = 0; k < M; ++k) {
            const double t = 2*PI*k/M;
            spheres.push_back({c + (R*dmath::cos(t))*e1 + (R*dmath::sin(t))*e2, r + R*PI/M});
        }
    }
    // f = |q_h| ± w and its derivative to θ; valid = inside the tube at height z
    bool value(double z, double t, int sign, double& f, double& df, double& dz) const {
        const auto [st, ct] = dmath::sincos(t);
        const V3 q = c + (R*ct)*e1 + (R*st)*e2;
        const V3 dq = (-R*st)*e1 + (R*ct)*e2;
        const double h = z - q[2], w2 = r*r - h*h;
        if (w2 < 0) return false;
        const double w = instr::sqrt(w2), qh = dmath::hypot(q[0], q[1]);
        const double dqh = qh > 0 ? (q[0]*dq[0] + q[1]*dq[1])/qh : 0;
        const double dw = w > 0 ? h*dq[2]/w : 0;
        f = qh + sign*w; df = dqh + sign*dw;
        dz = w > 0 ? -sign*h/w : 0;
        return true;
    }
    // max (sign +1) or min (sign -1, then maximize -f) over θ
    bool optimum(double z, int sign, double& best, double& dbest, int& id) const {
        const int M = 64;
        double fb = -1e300, tb = 0;
        int kb = -1;
        for (int k = 0; k < M; ++k) {
            double f, df, dz;
            const double t = 2*PI*k/M;
            if (!value(z, t, sign, f, df, dz)) continue;
            if (sign*f > fb) { fb = sign*f; tb = t; kb = k; }
        }
        if (kb < 0) return false;
        // Newton on f'(θ) = 0 with a numerical second derivative
        double t = tb;
        for (int it = 0; it < 30; ++it) {
            double f, df, dz, f2, df2, dz2;
            const double h = 1e-6;
            if (!value(z, t, sign, f, df, dz) || !value(z, t + h, sign, f2, df2, dz2)) break;
            const double dd = (df2 - df)/h;
            if (!(sign*dd < 0)) break;
            double step = -df/dd;
            step = std::clamp(step, -2*PI/M, 2*PI/M);
            double fn, dfn, dzn;
            if (!value(z, t + step, sign, fn, dfn, dzn)) break;
            t += step;
            if (instr::abs(step) < 1e-15) break;
        }
        double f, df, dz;
        if (!value(z, t, sign, f, df, dz) || sign*f < fb) refuse("slanted torus: optimum not found");
        // an optimum on the boundary of the admitted arc (w = 0) has no envelope derivative
        const double h = z - (c + (R*dmath::cos(t))*e1 + (R*dmath::sin(t))*e2)[2];
        if (r*r - h*h < 1e-10*r*r && zlo < z && z < zhi) refuse("slanted torus: optimum on the boundary of the tube");
        best = f; dbest = dz;
        id = int(std::floor(std::fmod(t + 4*PI, 2*PI)/(2*PI)*16));
        return true;
    }
    Rho rho(double z, int flank) const override {
        if (!present(z, flank)) return {};
        Rho r_;
        int id;
        if (!optimum(z, 1, r_.b, r_.db, id)) refuse("slanted torus: no section within the range");
        r_.ib = id;
        double a, da;
        int ia;
        optimum(z, -1, a, da, ia);
        if (a <= 0) { a = 0; da = 0; }
        r_.a = a; r_.da = da;
        r_.empty = false;
        return r_;
    }
};

inline std::unique_ptr<Shape> read_shape(const Json& j, const System& S) {
    if (is_kind(j, "cuboid") || is_kind(j, "polyhedron")) {
        std::vector<std::array<double, 4>> vl;
        auto append = [&](const V3& nw, double d) {
            const V3 nl = S.direction(nw);
            vl.push_back({nl[0], nl[1], nl[2], d - dot(nw, S.p)});
        };
        if (is_kind(j, "cuboid")) {
            const Box d = read_box(j);
            for (int k = 0; k < 3; ++k) {
                append(d.e[k], dot(d.o, d.e[k]) + d.hi[k]);
                append(-1*d.e[k], -(dot(d.o, d.e[k]) + d.lo[k]));
            }
        } else {
            for (auto& v : j[1].a) append({v[0].num(), v[1].num(), v[2].num()}, v[3].num());
        }
        return std::make_unique<Polyhedron>(vl);
    }
    if (is_kind(j, "cylinder")) {
        const V3 a = S.to(j[1].v3()), b = S.to(j[2].v3());
        const double r = j[3].num();
        const V3 e = unit(b - a);
        if (instr::abs(e[2]) <= 1e-12) return std::make_unique<Lying>(a, V3{b[0], b[1], a[2]}, r);
        if (instr::abs(instr::abs(e[2]) - 1) <= 1e-12) {
            auto v = std::make_unique<Upright>();
            v->c = {a[0], a[1]};
            v->D = dmath::hypot(a[0], a[1]);
            v->zlo = std::min(a[2], b[2]); v->zhi = std::max(a[2], b[2]);
            v->radii = [r](double, double& ri, double& dri, double& ro, double& dro) { ri = 0; dri = 0; ro = r; dro = 0; };
            for (double z : {v->zlo, v->zhi})
                for (double s : {-r, r}) for (double t : {-r, r}) v->enveloping.push_back({a[0] + s, a[1] + t, z});
            return v;
        }
        refuse("cylinder slanted to the rotation axis: not supported yet");
    }
    if (is_kind(j, "half_cylinder")) {
        const V3 a = S.to(j[1].v3()), b = S.to(j[2].v3());
        const V3 e = unit(b - a);
        if (instr::abs(instr::abs(e[2]) - 1) > 1e-12) refuse("half cylinder: axis not parallel to the rotation axis");
        return std::make_unique<HalfUpright>(a, b, j[3].num(), S.direction(j[4].v3()));
    }
    if (is_kind(j, "revolved_profile")) {
        // ["revolved_profile", point, axis, [piece, ...]]: solid of revolution about an axis parallel to the rotation axis,
        // radius r(h) along the axis (h from point): ["line", [h0, r0], [h1, r1]] or ["arc", [h0, r0], [h1, r1], [hc,
        // rc], R] (r = rc ± √(R² - (h - hc)²)).
        const V3 p = S.to(j[1].v3()), axis = S.direction(unit(j[2].v3()));
        if (instr::abs(axis[2] - 1) > 1e-12) refuse("upright: axis not along the rotation axis");
        struct Piece { bool arc; double h0, r0, h1, r1, hc, rc, R, s; };
        std::vector<Piece> st;
        for (auto& q : j[3].a) {
            Piece x{};
            x.arc = q[0].s == "arc";
            x.h0 = q[1][0].num(); x.r0 = q[1][1].num(); x.h1 = q[2][0].num(); x.r1 = q[2][1].num();
            if (!(x.h1 > x.h0) || x.r0 < 0 || x.r1 < 0) refuse("upright: piece");
            if (x.arc) {
                x.hc = q[3][0].num(); x.rc = q[3][1].num(); x.R = q[4].num();
                x.s = (x.r0 + x.r1)/2 >= x.rc ? 1 : -1;
                for (auto [h, r] : {std::pair<double,double>{x.h0, x.r0}, {x.h1, x.r1}}) {
                    const double v = x.rc + x.s*instr::sqrt(std::max(0.0, x.R*x.R - (h - x.hc)*(h - x.hc)));
                    if (instr::abs(v - r) > 1e-9*std::max(1.0, x.R)) refuse("upright: arc does not fit");
                }
            }
            if (!st.empty() && (st.back().h1 != x.h0 || instr::abs(st.back().r1 - x.r0) > 1e-12*std::max(1.0, x.r0)))
                refuse("upright: profile not contiguous");
            st.push_back(x);
        }
        if (st.empty()) refuse("upright: empty profile");
        auto v = std::make_unique<Upright>();
        v->c = {p[0], p[1]};
        v->D = dmath::hypot(p[0], p[1]);
        v->zlo = p[2] + st.front().h0; v->zhi = p[2] + st.back().h1;
        for (std::size_t i = 1; i < st.size(); ++i) v->kink.push_back(p[2] + st[i].h0);
        const double pz = p[2];
        v->radii = [st, pz](double z, double& ri, double& dri, double& ro, double& dro) {
            const double h = z - pz;
            std::size_t i = 0;
            while (i + 1 < st.size() && h > st[i].h1) ++i;
            const Piece& x = st[i];
            ri = 0; dri = 0;
            if (!x.arc) {
                const double k = (x.r1 - x.r0)/(x.h1 - x.h0);
                ro = x.r0 + k*(h - x.h0); dro = k;
            } else {
                const double w = instr::sqrt(std::max(0.0, x.R*x.R - (h - x.hc)*(h - x.hc)));
                ro = x.rc + x.s*w; dro = w > 0 ? -x.s*(h - x.hc)/w : 0;
            }
        };
        double rmax = 0;
        for (auto& x : st) {
            rmax = std::max({rmax, x.r0, x.r1});
            if (x.arc && x.s > 0 && x.hc > x.h0 && x.hc < x.h1) rmax = std::max(rmax, x.rc + x.R);
        }
        for (double z : {v->zlo, v->zhi})
            for (double s : {-rmax, rmax}) for (double t : {-rmax, rmax}) v->enveloping.push_back({p[0] + s, p[1] + t, z});
        return v;
    }
    if (is_kind(j, "torus")) {
        const Torus t = read_torus(j);
        const V3 c = S.to(t.c), axis = S.direction(t.axis);
        if (instr::abs(instr::abs(axis[2]) - 1) > 1e-12) return std::make_unique<SlantedTorus>(c, axis, t.R, t.r);
        auto v = std::make_unique<Upright>();
        v->c = {c[0], c[1]};
        v->D = dmath::hypot(c[0], c[1]);
        v->zlo = c[2] - t.r; v->zhi = c[2] + t.r;
        const double R = t.R, r = t.r, cz = c[2];
        v->radii = [R, r, cz](double z, double& ri, double& dri, double& ro, double& dro) {
            const double dz = z - cz, w = instr::sqrt(std::max(0.0, r*r - dz*dz)), dw = w > 0 ? -dz/w : 0;
            ri = R - w; dri = -dw; ro = R + w; dro = dw;
        };
        const double m = R + r;
        for (double z : {v->zlo, v->zhi})
            for (double s : {-m, m}) for (double q : {-m, m}) v->enveloping.push_back({c[0] + s, c[1] + q, z});
        return v;
    }
    refuse("unknown shape of the tool");
}

// Angle window [pmin, pmax] of the tool about the axis (from the covering); refuses if the projection can enclose the
// axis.
inline void window(const Shape& T, double& pmin, double& pmax) {
    const auto bed = T.covering();
    V2 m{0, 0};
    for (auto& [q, rq] : bed) {
        const double n = dmath::hypot(q[0], q[1]);
        if (!(n > rq)) refuse("tool on the rotation axis");
        m[0] += q[0]/n; m[1] += q[1]/n;
    }
    const double mn = dmath::hypot(m[0], m[1]);
    if (!(mn > 0)) refuse("tool around the rotation axis");
    m = {m[0]/mn, m[1]/mn};
    const double hm = dmath::atan2(m[1], m[0]);
    pmin = 1e300; pmax = -1e300;
    for (auto& [q, rq] : bed) {
        const V2 p{q[0], q[1]};
        const double n = dmath::hypot(p[0], p[1]), z = dmath::asin(std::min(1.0, rq/n));
        const double h = dmath::atan2(kr(m, p), in2(m, p));
        if (instr::abs(h) + z >= PI/2) refuse("tool around the rotation axis");
        pmin = std::min(pmin, hm + h - z); pmax = std::max(pmax, hm + h + z);
    }
}

} // namespace wkern::swept10::dv
