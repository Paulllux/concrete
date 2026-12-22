// Tool as contact curves in a screw motion (sweep/swept_screw_curves.h), for measurement and B-rep of a screw sweep.
#include "core/instr.h"
#include "sweep/swept_screw_curves.h"
#include <algorithm>
#include <array>
#include <functional>
#include <string>
#include "core/libm.h"

namespace wkern::swept10 {
using namespace dv;
namespace {

V3 perpendicular(const V3& d) {
    const V3 z{0, 0, 1};
    const V3 c = cross(z, d);
    return norm(c) > 1e-6 ? unit(c) : unit(cross(V3{1, 0, 0}, d));
}

// frustum of a cone or cylinder: axis P0 -> P1, radii r0, r1
void curve_stomp(std::vector<Curve>& K, V3 P0, V3 P1, double r0, double r1, double h) {
    const double T = norm(P1 - P0);
    const V3 d = (1/T)*(P1 - P0), e1 = perpendicular(d), e2 = cross(d, e1), Z{0, 0, 1};
    const double rp = (r1 - r0)/T;
    auto zx = [&](const V3& q) { return V3{-q[1], q[0], 0}; };   // ẑ x q
    auto coefs = [=](double t, double& A, double& B, double& C, double& dA, double& dB) {
        const V3 q = P0 + t*d, zq = zx(q), zd = zx(d);
        const double rr = r0 + rp*t;
        auto coef = [&](const V3& e) { return dot(e, zq) - rr*rp*dot(Z, cross(e, d)) + h*e[2]; };
        A = coef(e1); B = coef(e2);
        C = -rp*dot(d, zq) - h*rp*d[2];
        dA = dot(e1, zd) - rp*rp*dot(Z, cross(e1, d));
        dB = dot(e2, zd) - rp*rp*dot(Z, cross(e2, d));
    };
    auto disc = [&](double t) { double A, B, C, dA, dB; coefs(t, A, B, C, dA, dB); return A*A + B*B - C*C; };
    // subintervals where the contact curve exists
    const int N = 64;
    std::vector<std::pair<double, double>> iv;
    double begin = disc(0) > 0 ? 0.0 : -1.0;
    for (int i = 1; i <= N; ++i) {
        const double ta = T*(i - 1)/N, tb = T*i/N;
        const bool a_in = disc(ta) > 0, b_in = disc(tb) > 0;
        if (a_in != b_in) {
            double lo = ta, hi = tb;
            for (int it = 0; it < 200; ++it) { const double m = (lo + hi)/2; if (m <= lo || m >= hi) break; ((disc(m) > 0) == a_in ? lo : hi) = m; }
            if (a_in) { iv.push_back({begin, lo}); begin = -1; } else begin = hi;
        }
    }
    if (begin >= 0) iv.push_back({begin, T});
    for (auto [ta, tb] : iv)
        for (int sg : {-1, 1})
            K.push_back({[=](double t, V3& p, V3& dp) {
                double A, B, C, dA, dB;
                coefs(t, A, B, C, dA, dB);
                const double n = instr::sqrt(A*A + B*B);
                const double al = dmath::atan2(B, A) + sg*dmath::acos(std::clamp(-C/n, -1.0, 1.0));
                const double ca = dmath::cos(al), sa = dmath::sin(al), rr = r0 + rp*t;
                const V3 u = ca*e1 + sa*e2, ul = (-sa)*e1 + ca*e2;
                const double Fa = -A*sa + B*ca, Ft = dA*ca + dB*sa;
                const double valley = Fa != 0 ? -Ft/Fa : 0;
                p = P0 + t*d + rr*u;
                dp = d + rp*u + (rr*valley)*ul;
            }, ta, tb});
    // boundary circles and tangents on the end faces
    for (int e = 0; e < 2; ++e) {
        const double te = e == 0 ? 0 : T, re = e == 0 ? r0 : r1;
        if (!(re > 1e-12*T)) continue;
        const V3 q = P0 + te*d;
        K.push_back({[=](double b, V3& p, V3& dp) {
            const double cb = dmath::cos(b), sb = dmath::sin(b);
            p = q + re*(cb*e1 + sb*e2);
            dp = re*((-sb)*e1 + cb*e2);
        }, 0, 2*PI});
        const double a = dot(Z, cross(e1, d)), b = dot(Z, cross(e2, d)), c = -h*d[2] - dot(Z, cross(q, d));
        const double ab = a*a + b*b;
        if (ab < 1e-24) continue;
        const double x0 = a*c/ab, y0 = b*c/ab, d0 = dmath::hypot(x0, y0);
        if (!(d0 < re)) continue;
        const double l = instr::sqrt(re*re - d0*d0), dx = -b/instr::sqrt(ab), dy = a/instr::sqrt(ab);
        K.push_back({[=](double s, V3& p, V3& dp) {
            p = q + (x0 + s*dx)*e1 + (y0 + s*dy)*e2;
            dp = dx*e1 + dy*e2;
        }, -l, l});
    }
}

// torus: tube of radius r around the circle of radius Rt about C, axis A; on the meridian β the contact point lies
// where α cos t + (δ - Rt γ) sin t = 0 (linear in cos t, sin t)
void curve_torus(std::vector<Curve>& K, V3 C, V3 A, double Rt, double r, double h) {
    const V3 e1 = perpendicular(A), e2 = cross(A, e1), Z{0, 0, 1};
    const double the = dot(Z, cross(C, A)) + h*A[2];
    // degenerate meridians: α = 0 and δ - Rt γ = 0 at the same time (the wheel lies along the helix there); then the
    // whole meridian circle touches, and the two branches run into it
    const double a1 = cross(C, e1)[2] + h*e1[2], a2 = cross(C, e2)[2] + h*e2[2];
    const double g1 = cross(A, e1)[2], g2 = cross(A, e2)[2];
    std::vector<double> degenerate;
    if (dmath::hypot(a1, a2) > 0)
        for (double b : {dmath::atan2(-a1, a2), dmath::atan2(a1, -a2)}) {
            const double B = the - Rt*(dmath::cos(b)*g1 + dmath::sin(b)*g2);
            if (instr::abs(B) <= 1e-9*(instr::abs(the) + Rt)) degenerate.push_back(b < 0 ? b + 2*PI : b);
        }
    std::stable_sort(degenerate.begin(), degenerate.end());
    for (double b : degenerate) {
        const V3 u = dmath::cos(b)*e1 + dmath::sin(b)*e2;
        K.push_back({[=](double t, V3& p, V3& dp) {
            p = C + (Rt + r*dmath::cos(t))*u + (r*dmath::sin(t))*A;
            dp = (-r*dmath::sin(t))*u + (r*dmath::cos(t))*A;
        }, 0, 2*PI});
    }
    std::vector<std::pair<double, double>> range;
    const double eps = 1e-7;
    if (degenerate.empty()) range.push_back({0, 2*PI});
    else for (std::size_t i = 0; i < degenerate.size(); ++i)
        range.push_back({degenerate[i] + eps, (i + 1 < degenerate.size() ? degenerate[i+1] : degenerate[0] + 2*PI) - eps});
    for (auto [ba, bb] : range)
    for (int branch = 0; branch < 2; ++branch)
        K.push_back({[=](double b, V3& p, V3& dp) {
            const double cb = dmath::cos(b), sb = dmath::sin(b);
            const V3 u = cb*e1 + sb*e2, ul = (-sb)*e1 + cb*e2;
            const double al = dot(Z, cross(C, u)) + h*u[2], B = the - Rt*dot(Z, cross(A, u));
            const double valley = dot(Z, cross(C, ul)) + h*ul[2], dB = -Rt*dot(Z, cross(A, ul));
            const double t = branch == 0 ? dmath::atan2(-al, B) : dmath::atan2(al, -B);
            const double ct = dmath::cos(t), st = dmath::sin(t);
            const double Ft = -al*st + B*ct, dt = Ft != 0 ? -(valley*ct + dB*st)/Ft : 0;
            p = C + (Rt + r*ct)*u + (r*st)*A;
            dp = (Rt + r*ct)*ul + (-r*st*dt)*u + (r*ct*dt)*A;
        }, ba, bb});
}

void curve_sphere(std::vector<Curve>& K, V3 C, double r, double h) {
    const V3 m = unit(V3{-C[1], C[0], h});
    const V3 e1 = perpendicular(m), e2 = cross(m, e1);
    K.push_back({[=](double b, V3& p, V3& dp) {
        const double cb = dmath::cos(b), sb = dmath::sin(b);
        p = C + r*(cb*e1 + sb*e2);
        dp = r*((-sb)*e1 + cb*e2);
    }, 0, 2*PI});
}

// closed uniform cubic B-spline (X, Z), periodic with n pieces
struct Spline {
    std::vector<V2> P;
    void op(double s, V2& x, V2& dx, V2& ddx) const {
        const int n = int(P.size());
        double fl = std::floor(s);
        int i = int(fl) % n; if (i < 0) i += n;
        const double u = s - fl, v = 1 - u;
        const double b[4] = {v*v*v/6, (3*u*u*u - 6*u*u + 4)/6, (-3*u*u*u + 3*u*u + 3*u + 1)/6, u*u*u/6};
        const double db[4] = {-v*v/2, (3*u*u - 4*u)/2, (-3*u*u + 2*u + 1)/2, u*u/2};
        const double ddb[4] = {v, 3*u - 2, -3*u + 1, u};
        x = dx = ddx = V2{0, 0};
        for (int k = 0; k < 4; ++k) {
            const V2& c = P[std::size_t((i + k) % n)];
            for (int j = 0; j < 2; ++j) { x[j] += b[k]*c[j]; dx[j] += db[k]*c[j]; ddx[j] += ddb[k]*c[j]; }
        }
    }
};

// prism with a spline as section: p = O + X F + Z ẑ + y E, y in [y0, y1], F = E x ẑ
void curve_spline(std::vector<Curve>& K, const Spline& sp, V3 O, V3 E, double y0, double y1, double h) {
    const V3 Z{0, 0, 1}, F = cross(E, Z);
    const double n = double(sp.P.size());
    const double k = cross(O, F)[2], m = cross(E, F)[2];
    // contact curve: normal ∥ (Z', -X') in (F, ẑ), so Z'(k + y m) - hX' = 0
    auto yv = [=](double s) { V2 x, dx, ddx; sp.op(s, x, dx, ddx); return (h*dx[0] - dx[1]*k)/(dx[1]*m); };
    auto inner = [&](double s) {
        V2 x, dx, ddx; sp.op(s, x, dx, ddx);
        if (instr::abs(dx[1]) < 1e-300) return false;
        const double y = yv(s);
        return y > y0 && y < y1;
    };
    const int N = int(n)*64;
    double begin = inner(0) ? 0.0 : -1.0;
    for (int i = 1; i <= N; ++i) {
        const double sa = n*(i - 1)/N, sb = n*i/N;
        const bool a_in = inner(sa), b_in = inner(sb);
        if (a_in != b_in) {
            double lo = sa, hi = sb;
            for (int it = 0; it < 200; ++it) { const double mm = (lo + hi)/2; if (mm <= lo || mm >= hi) break; (inner(mm) == a_in ? lo : hi) = mm; }
            if (a_in) { if (begin >= 0) K.push_back({{}, begin, lo}); begin = -1; } else begin = hi;
        }
    }
    if (begin >= 0) K.push_back({{}, begin, n});
    for (auto& kr_ : K)
        if (!kr_.f)
            kr_.f = [=](double s, V3& p, V3& dp) {
                V2 x, dx, ddx;
                sp.op(s, x, dx, ddx);
                const double y = (h*dx[0] - dx[1]*k)/(dx[1]*m);
                const double dy = h*(ddx[0]*dx[1] - dx[0]*ddx[1])/(dx[1]*dx[1]*m);
                p = O + x[0]*F + x[1]*Z + y*E;
                dp = dx[0]*F + dx[1]*Z + dy*E;
            };
    for (double ye : {y0, y1})
        K.push_back({[=](double s, V3& p, V3& dp) {
            V2 x, dx, ddx;
            sp.op(s, x, dx, ddx);
            p = O + x[0]*F + x[1]*Z + ye*E;
            dp = dx[0]*F + dx[1]*Z;
        }, 0, n});
}

// piece of revolution with meridian (a(t), ρ(t)) about the axis P0 + a d; mer gives a, ρ and their first and second
// derivative. Contact condition n·(ẑ x X + h ẑ) = 0 with n ∝ a' u - ρ' d is linear in (cos α, sin α): A cos α + B sin
// α + C = 0, A = a'(e1·(ẑ x q) + h e1_z) - ρρ' ẑ·(e1 x d), C = -ρ'(d·(ẑ x q) + h d_z).
using Meridian = std::function<void(double, double&, double&, double&, double&, double&, double&)>;
void curve_meridian(std::vector<Curve>& K, V3 P0, V3 d, Meridian mer, double t0, double t1, double h) {
    const V3 e1 = perpendicular(d), e2 = cross(d, e1), Z{0, 0, 1};
    auto zx = [](const V3& q) { return V3{-q[1], q[0], 0}; };
    auto coefs = [=](double t, double& A, double& B, double& C, double& dA, double& dB, double& dC) {
        double a, r, a1, r1, a2, r2;
        mer(t, a, r, a1, r1, a2, r2);
        const V3 q = P0 + a*d, zq = zx(q), zd = zx(d);
        auto coef = [&](const V3& e) { return a1*(dot(e, zq) + h*e[2]) - r*r1*dot(Z, cross(e, d)); };
        auto dcoef = [&](const V3& e) { return a2*(dot(e, zq) + h*e[2]) + a1*a1*dot(e, zd) - (r1*r1 + r*r2)*dot(Z, cross(e, d)); };
        A = coef(e1); B = coef(e2); C = -r1*(dot(d, zq) + h*d[2]);
        dA = dcoef(e1); dB = dcoef(e2); dC = -r2*(dot(d, zq) + h*d[2]);
    };
    auto disc = [&](double t) { double A, B, C, dA, dB, dC; coefs(t, A, B, C, dA, dB, dC); return A*A + B*B - C*C; };
    const int N = 96;
    std::vector<std::pair<double, double>> iv;
    double begin = disc(t0) > 0 ? t0 : NAN;
    for (int i = 1; i <= N; ++i) {
        const double ta = t0 + (t1 - t0)*(i - 1)/N, tb = t0 + (t1 - t0)*i/N;
        const bool a_in = disc(ta) > 0, b_in = disc(tb) > 0;
        if (a_in != b_in) {
            double lo = ta, hi = tb;
            for (int it = 0; it < 200; ++it) { const double m = (lo + hi)/2; if (m <= lo || m >= hi) break; ((disc(m) > 0) == a_in ? lo : hi) = m; }
            if (a_in) { iv.push_back({begin, lo}); begin = NAN; } else begin = hi;
        }
    }
    if (!std::isnan(begin)) iv.push_back({begin, t1});
    for (auto [ta, tb] : iv)
        for (int sg : {-1, 1})
            K.push_back({[=](double t, V3& p, V3& dp) {
                double A, B, C, dA, dB, dC, a, r, a1, r1, a2, r2;
                coefs(t, A, B, C, dA, dB, dC);
                mer(t, a, r, a1, r1, a2, r2);
                const double n = instr::sqrt(A*A + B*B);
                const double al = dmath::atan2(B, A) + sg*dmath::acos(std::clamp(-C/n, -1.0, 1.0));
                const double ca = dmath::cos(al), sa = dmath::sin(al);
                const V3 u = ca*e1 + sa*e2, ul = (-sa)*e1 + ca*e2;
                const double Fa = -A*sa + B*ca, Ft = dA*ca + dB*sa + dC;
                const double valley = Fa != 0 ? -Ft/Fa : 0;
                p = P0 + a*d + r*u;
                dp = a1*d + r1*u + (r*valley)*ul;
            }, ta, tb});
}

// rim (sharp circle) and, at an end face, the tangent line on that face
void curve_edge(std::vector<Curve>& K, V3 q, V3 d, double re, double h, bool face) {
    const V3 e1 = perpendicular(d), e2 = cross(d, e1), Z{0, 0, 1};
    K.push_back({[=](double b, V3& p, V3& dp) {
        const double cb = dmath::cos(b), sb = dmath::sin(b);
        p = q + re*(cb*e1 + sb*e2);
        dp = re*((-sb)*e1 + cb*e2);
    }, 0, 2*PI});
    if (!face) return;
    const double a = dot(Z, cross(e1, d)), b = dot(Z, cross(e2, d)), c = -h*d[2] - dot(Z, cross(q, d));
    const double ab = a*a + b*b;
    if (ab < 1e-24) return;
    const double x0 = a*c/ab, y0 = b*c/ab, d0 = dmath::hypot(x0, y0);
    if (!(d0 < re)) return;
    const double l = instr::sqrt(re*re - d0*d0), dx = -b/instr::sqrt(ab), dy = a/instr::sqrt(ab);
    K.push_back({[=](double s, V3& p, V3& dp) {
        p = q + (x0 + s*dx)*e1 + (y0 + s*dy)*e2;
        dp = dx*e1 + dy*e2;
    }, -l, l});
}

// One arc per circle for a convex solid of revolution K, symmetric under the half turn about a horizontal line ℓ
// through the screw axis (axis ⊥ ℓ, middle M on ℓ at distance xc, profile mirrored about M). The projection P onto the
// xy plane is convex, symmetric about ℓ and contains F = M. If every point of K lies at least R²/xc along ℓ, then |p|²
// <= R² <= xc p_ℓ for p in P with |p| <= R: the segments F-p(±ψ0) do not enter the disk |p| < c, so the arc from
// p(-ψ0) to p(ψ0) lies in the triangle F p(ψ0) p(-ψ0) and in P. Ψ_c is then a symmetric interval and the section with
// the cylinder ρ = c (vertical pieces above Ψ_c) connected.
std::string symmetric_proof(V3 M, V3 d, double rmax, double R) {
    const double xc = dmath::hypot(M[0], M[1]);
    if (!(xc > 0)) return "middle on the screw axis";
    const V3 e{M[0]/xc, M[1]/xc, 0};
    if (instr::abs(dot(e, d)) > 1e-12) return "axis not perpendicular to the line through the middle";
    if (!(xc - rmax >= R*R/xc*(1 + 1e-12))) return "tool too close to the axis for the symmetry proof";
    return "";
}

} // namespace

// one arc (why empty): proven that every circle ρ <= R cuts the tool in one arc (the section with the cylinder is then
// connected)
std::vector<Curve> read_curves(const Json& j, const System& S, double h, double R, std::string& why) {
    std::vector<Curve> K;
    why.clear();
    if (is_kind(j, "cilinder") || is_kind(j, "kegel")) {
        const bool cone = is_kind(j, "kegel");
        const V3 P0 = S.to(j[1].v3()), P1 = S.to(j[2].v3());
        const double r0 = j[3].num(), r1 = cone ? j[4].num() : r0;
        curve_stomp(K, P0, P1, r0, r1, h);
        // one arc: axis horizontal and through the screw axis, entirely on one side; then every section is {x in [x0,
        // x1], |y| <= √(r(x)² - z²)} and |X|² = x² + r² - z² rises away from x0 if x0 + r(x0)r' > 0; the far edge x1
        // counts only if x1 < R
        const V3 d = unit(P1 - P0);
        const double sch = std::max({1.0, norm(P0), norm(P1)});
        const double s0 = dot(P0, d), s1 = dot(P1, d);
        if (instr::abs(d[2]) > 1e-12 || instr::abs(cross(P0, d)[2]) > 1e-12*sch) why = "axis not horizontal through the screw axis";
        else {
            const bool around = instr::abs(s1) < instr::abs(s0);
            const double x0 = around ? -s1 : s0, x1 = around ? -s0 : s1, rn = around ? r1 : r0, rf = around ? r0 : r1;
            const double rpx = (rf - rn)/(x1 - x0);
            if (!(x0 > 0 && x1 > x0)) why = "tool not on one side of the axis";
            else if (!(x0 + rn*std::min(rpx, 0.0) > 0)) why = "section returns to the axis";
            else if (!(x1 >= R)) why = "far end inside the bar";
        }
        return K;
    }
    if (is_kind(j, "bol")) {
        const V3 C = S.to(j[1].v3());
        const double r = j[2].num();
        if (!(dmath::hypot(C[0], C[1]) > r)) why = "sphere touches the axis";
        curve_sphere(K, C, r, h);
        return K;   // a disk always cuts a circle in one arc
    }
    if (is_kind(j, "torus")) {
        const V3 C = S.to(j[1].v3()), A = unit(S.direction(j[2].v3()));
        const double Rt = j[3].num(), r = j[4].num();
        if (!(Rt > r && r > 0)) refuse("torus: sizes");
        curve_torus(K, C, A, Rt, r, h);
        // one arc: the solid torus is the union of balls of radius r on the center circle γ; a ball cuts the cylinder
        // ρ in a connected set, and the balls that touch it (|ρ(γ(s)) - ρ| <= r) form one arc of γ if ρ(γ(s)) has one
        // minimum m on the circle and R - r <= m
        const V3 e1 = perpendicular(A), e2 = cross(A, e1);
        auto rg = [&](double t) { const V3 q = C + Rt*(dmath::cos(t)*e1 + dmath::sin(t)*e2); return dmath::hypot(q[0], q[1]); };
        const int N = 1440;
        int minima = 0;
        double m = 1e300;
        for (int i = 0; i < N; ++i) {
            const double a = rg(2*PI*(i - 1)/N), b = rg(2*PI*i/N), c = rg(2*PI*(i + 1)/N);
            if (b <= a && b < c) ++minima;
            m = std::min(m, b);
        }
        if (minima != 1) why = "center circle has more than one closest point";
        else if (!(R - r <= m - 1e-9*R)) why = "torus tube too deep in the bar";
        return K;
    }
    if (is_kind(j, "spline_staaf")) {
        Spline sp;
        for (std::size_t i = 0; i < j[4].size(); ++i) sp.P.push_back({j[4][i][0].num(), j[4][i][1].num()});
        if (sp.P.size() < 4) refuse("spline: too few points");
        const V3 O = S.to(j[1].v3()), E = unit(S.direction(j[2].v3()));
        const double y0 = j[3][0].num(), y1 = j[3][1].num();
        if (instr::abs(E[2]) > 1e-12) refuse("spline bar: direction not horizontal");
        curve_spline(K, sp, O, E, y0, y1, h);
        // one arc: the section at height z is a rectangle [X1, X2] x [y0, y1] in (F, E); the control polygon is
        // strictly convex (then the spline too), X > 0 and the highest and lowest point lie outside R: then X2 >= R
        // where X1 <= R (X2 is concave) and (X1, 0) is the only local minimum of |X| below R
        const V3 F = cross(E, V3{0, 0, 1});
        const std::size_t n = sp.P.size();
        double s = 0;
        for (std::size_t i = 0; i < n; ++i) s += kr(sp.P[i], sp.P[(i+1)%n]);
        bool sphere = true;
        for (std::size_t i = 0; i < n; ++i)
            if (s*kr(min2(sp.P[(i+1)%n], sp.P[i]), min2(sp.P[(i+2)%n], sp.P[(i+1)%n])) <= 0) sphere = false;
        double xmin = 1e300;
        for (auto& c : sp.P) xmin = std::min(xmin, c[0]);
        if (instr::abs(cross(O, F)[2]) > 1e-12*std::max(1.0, norm(O)) || instr::abs(dot(O, E)) > 1e-12*std::max(1.0, norm(O)))
            why = "section not in a plane through the screw axis";
        else if (!sphere) why = "section not convex";
        else if (!(xmin + dot(O, F) > 0)) why = "section touches the axis";
        else if (!(y0 < 0 && y1 > 0)) why = "bar does not reach across the axis";
        else {
            // highest and lowest point: Z'(u) = 0 per piece (quadratic)
            for (std::size_t i = 0; i < n && why.empty(); ++i) {
                const double c0 = sp.P[i][1], c1 = sp.P[(i+1)%n][1], c2 = sp.P[(i+2)%n][1], c3 = sp.P[(i+3)%n][1];
                // Z'(u) = -(1-u)²/2 c0 + (3u² - 4u)/2 c1 + (-3u² + 2u + 1)/2 c2 + u²/2 c3
                const double qa = (-c0 + 3*c1 - 3*c2 + c3)/2, qb = (2*c0 - 4*c1 + 2*c2)/2, qc = (-c0 + c2)/2;
                std::vector<double> us;
                if (instr::abs(qa) < 1e-300) { if (qb != 0) us.push_back(-qc/qb); }
                else {
                    const double D = qb*qb - 4*qa*qc;
                    if (D >= 0) { us.push_back((-qb - instr::sqrt(D))/(2*qa)); us.push_back((-qb + instr::sqrt(D))/(2*qa)); }
                }
                for (double u : us) {
                    if (u < 0 || u > 1) continue;
                    V2 x, dx, ddx;
                    sp.op(double(i) + u, x, dx, ddx);
                    if (!(x[0] + dot(O, F) > R)) why = "highest or lowest point inside the bar";
                }
            }
        }
        return K;
    }
    if (is_kind(j, "staand") || is_kind(j, "spheroide")) {
        // ["staand", point, axis, pieces(, bore)]: solid of revolution about an arbitrary axis with profile ρ(h) of
        // lines and arcs, end faces where ρ > 0; with a bore (radius ri) it is a ring. ["spheroide", middle, axis, a,
        // c]: ellipse with semi-axis a across and c along the axis.
        const V3 C = S.to(j[1].v3()), d = unit(S.direction(j[2].v3()));
        if (is_kind(j, "spheroide")) {
            const double ae = j[3].num(), ce = j[4].num();
            if (!(ae > 0 && ce > 0)) refuse("spheroid: sizes");
            curve_meridian(K, C, d, [=](double t, double& a, double& r, double& a1, double& r1, double& a2, double& r2) {
                a = -ce*dmath::cos(t); r = ae*dmath::sin(t); a1 = ce*dmath::sin(t); r1 = ae*dmath::cos(t); a2 = -a; r2 = -r;
            }, 0, PI, h);
            why = symmetric_proof(C, d, ae, R);
            return K;
        }
        struct St { bool arc; double h0, r0, h1, r1, hc, rc, Rt, b0, b1; };
        std::vector<St> st;
        double sch = 0;
        for (auto& q : j[3].a) {
            St s{};
            s.arc = q[0].s == "boog";
            s.h0 = q[1][0].num(); s.r0 = q[1][1].num(); s.h1 = q[2][0].num(); s.r1 = q[2][1].num();
            if (!(s.h1 > s.h0) || s.r0 < 0 || s.r1 < 0) refuse("upright: profile not increasing in h");
            if (s.arc) {
                s.hc = q[3][0].num(); s.rc = q[3][1].num(); s.Rt = q[4].num();
                s.b0 = dmath::atan2(s.r0 - s.rc, s.h0 - s.hc); s.b1 = dmath::atan2(s.r1 - s.rc, s.h1 - s.hc);
            } else {
                const double l = dmath::hypot(s.h1 - s.h0, s.r1 - s.r0);
                s.b0 = s.b1 = dmath::atan2((s.h1 - s.h0)/l, -(s.r1 - s.r0)/l);
            }
            if (!st.empty() && (instr::abs(st.back().h1 - s.h0) > 1e-12 || instr::abs(st.back().r1 - s.r0) > 1e-12))
                refuse("upright: profile not contiguous");
            sch = std::max({sch, instr::abs(s.h0), instr::abs(s.h1), s.r0, s.r1});
            st.push_back(s);
        }
        if (st.empty()) refuse("upright: empty profile");
        const double ri = j.size() > 4 ? j[4].num() : 0;
        double rmax = 0, rmin = 1e300;
        for (auto& s : st) {
            if (!s.arc)
                curve_meridian(K, C, d, [=](double t, double& a, double& r, double& a1, double& r1, double& a2, double& r2) {
                    a = s.h0 + t*(s.h1 - s.h0); r = s.r0 + t*(s.r1 - s.r0); a1 = s.h1 - s.h0; r1 = s.r1 - s.r0; a2 = r2 = 0;
                }, 0, 1, h);
            else
                curve_meridian(K, C, d, [=](double t, double& a, double& r, double& a1, double& r1, double& a2, double& r2) {
                    a = s.hc + s.Rt*dmath::cos(t); r = s.rc + s.Rt*dmath::sin(t);
                    a1 = -s.Rt*dmath::sin(t); r1 = s.Rt*dmath::cos(t); a2 = -s.Rt*dmath::cos(t); r2 = -s.Rt*dmath::sin(t);
                }, std::min(s.b0, s.b1), std::max(s.b0, s.b1), h);
            rmax = std::max({rmax, s.r0, s.r1});
            rmin = std::min({rmin, s.r0, s.r1});
            if (s.arc && s.b1 < PI/2 && s.b0 > PI/2) rmax = std::max(rmax, s.rc + s.Rt);
        }
        for (std::size_t m = 0; m + 1 < st.size(); ++m)
            if (instr::abs(st[m].b1 - st[m+1].b0) > 1e-12 && st[m].r1 > 0) curve_edge(K, C + st[m].h1*d, d, st[m].r1, h, false);
        if (st.front().r0 > 0) curve_edge(K, C + st.front().h0*d, d, st.front().r0, h, true);
        if (st.back().r1 > 0) curve_edge(K, C + st.back().h1*d, d, st.back().r1, h, true);
        // one arc: convex (normal angle falling from π to 0), mirrored about the middle, symmetric proof; a bore does
        // not count if it comes nowhere within R of the screw axis
        bool convex = true;
        double previous = PI;
        for (auto& s : st) {
            if (s.b0 > previous + 1e-12 || s.b1 > s.b0 + 1e-12 || s.b1 < -1e-12) convex = false;
            previous = s.b1;
        }
        const double hm = (st.front().h0 + st.back().h1)/2;
        bool mirror = true;
        for (std::size_t m = 0; m < st.size(); ++m) {
            const St &s = st[m], &t = st[st.size() - 1 - m];
            const double tl = 1e-12*std::max(1.0, sch);
            if (s.arc != t.arc || instr::abs(s.h0 - (2*hm - t.h1)) > tl || instr::abs(s.r0 - t.r1) > tl ||
                (s.arc && (instr::abs(s.hc - (2*hm - t.hc)) > tl || instr::abs(s.rc - t.rc) > tl || instr::abs(s.Rt - t.Rt) > tl)))
                mirror = false;
        }
        if (!convex) why = "upright: profile not convex";
        else if (!mirror) why = "upright: profile not mirrored about the middle";
        else why = symmetric_proof(C + hm*d, d, rmax, R);
        if (why.empty() && ri > 0) {
            // distance from the screw axis to the axis segment minus ri
            const double ha = st.front().h0, hb = st.back().h1;
            const double dd = d[0]*d[0] + d[1]*d[1];
            double t = dd > 0 ? -(C[0]*d[0] + C[1]*d[1])/dd : ha;
            t = std::clamp(t, ha, hb);
            const V3 q = C + t*d;
            if (!(ri <= rmin + 1e-12*sch)) why = "upright: bore larger than the profile";
            else if (!(dmath::hypot(q[0], q[1]) - ri > R*(1 + 1e-9))) why = "upright: bore enters the bar";
        }
        return K;
    }
    if (is_kind(j, "sleuf")) {
        // ["sleuf", p0, p1, r0, r1, v]: frustum p0 -> p1 (radii r0, r1) ⊕ segment [0, v], v ⊥ axis (a slanted slot).
        // Boundary: the two frustums, the band between their generators with normal ⊥ v (planes), and the end faces
        // (disk ⊕ segment).
        const V3 P0 = S.to(j[1].v3()), P1 = S.to(j[2].v3()), v = S.direction(j[5].v3());
        const double r0 = j[3].num(), r1 = j[4].num(), T = norm(P1 - P0), lv = norm(v);
        if (!(T > 0 && lv > 0 && r0 > 0 && r1 > 0)) refuse("slot: sizes");
        const V3 d = (1/T)*(P1 - P0);
        if (instr::abs(dot(v, d)) > 1e-12*lv) refuse("slot: segment not perpendicular to the axis");
        curve_stomp(K, P0, P1, r0, r1, h);
        curve_stomp(K, P0 + v, P1 + v, r0, r1, h);
        const double rp = (r1 - r0)/T;
        const V3 w = cross(d, (1/lv)*v), Z{0, 0, 1};
        auto zx = [](const V3& q) { return V3{-q[1], q[0], 0}; };
        auto segment = [&](V3 A, V3 B) {
            if (!(norm(B - A) > 0)) return;
            K.push_back({[=](double s, V3& p, V3& dp) { p = A + s*(B - A); dp = B - A; }, 0, 1});
        };
        for (double sg : {1.0, -1.0}) {
            const V3 us = sg*w, ns = us - rp*d;
            auto L = [&](double t) { return P0 + t*d + (r0 + rp*t)*us; };
            segment(L(0), L(0) + v);
            segment(L(T), L(T) + v);
            // contact points on the band X = L(t) + λv: ns·(ẑ x X) + h ns_z = g00 + gt t + gl λ = 0
            auto g = [&](double t, double lam) { return dot(ns, zx(L(t) + lam*v)) + h*ns[2]; };
            const double g00 = g(0, 0), gt = (g(T, 0) - g00)/T, gl = g(0, 1) - g00;
            if (instr::abs(gl) > 1e-14*(instr::abs(g00) + instr::abs(gt)*T + 1)) {
                double ta = 0, tb = T;
                for (double lam : {0.0, 1.0}) {   // λ(t) = -(g00 + gt t)/gl in [0, 1]
                    if (gt == 0) { const double l = -g00/gl; if (l < 0 || l > 1) { ta = 1; tb = 0; } continue; }
                    const double tl = -(g00 + gl*lam)/gt;
                    const bool rises = (-gt/gl) > 0;   // dλ/dt
                    if ((lam == 0) == rises) ta = std::max(ta, tl); else tb = std::min(tb, tl);
                }
                if (tb > ta) segment(L(ta) + (-(g00 + gt*ta)/gl)*v, L(tb) + (-(g00 + gt*tb)/gl)*v);
            } else if (instr::abs(gt) > 0) {
                const double t = -g00/gt;
                if (t >= 0 && t <= T) segment(L(t), L(t) + v);
            }
        }
        // end faces: tangent line in the plane, clipped to disk(re) ⊕ [0, v]
        const V3 e1 = perpendicular(d), e2 = cross(d, e1);
        for (int e = 0; e < 2; ++e) {
            const V3 q = e == 0 ? P0 : P1;
            const double re = e == 0 ? r0 : r1;
            const double a = dot(Z, cross(e1, d)), b = dot(Z, cross(e2, d)), c = -h*d[2] - dot(Z, cross(q, d));
            const double ab = a*a + b*b;
            if (ab < 1e-24) continue;
            const double x0 = a*c/ab, y0 = b*c/ab, dx = -b/instr::sqrt(ab), dy = a/instr::sqrt(ab);
            auto pt = [&](double s) { return q + (x0 + s*dx)*e1 + (y0 + s*dy)*e2; };
            auto f = [&](double s) {
                const V3 x = pt(s) - q;
                const double l = std::clamp(dot(x, v)/(lv*lv), 0.0, 1.0);
                return norm(x - l*v) - re;
            };
            double lo = -(re + lv + dmath::hypot(x0, y0)), hi = -lo;
            for (int it = 0; it < 200; ++it) {   // minimum of the convex f
                const double m1 = lo + (hi - lo)/3, m2 = hi - (hi - lo)/3;
                (f(m1) < f(m2) ? hi : lo) = (f(m1) < f(m2) ? m2 : m1);
            }
            const double sm = (lo + hi)/2;
            if (!(f(sm) < 0)) continue;
            auto edge = [&](double outer) {
                double a_ = sm, b_ = outer;
                for (int it = 0; it < 200; ++it) { const double m = (a_ + b_)/2; if (m == a_ || m == b_) break; (f(m) < 0 ? a_ : b_) = m; }
                return a_;
            };
            const double sa = edge(-(re + lv + dmath::hypot(x0, y0)) - 1), sb = edge(re + lv + dmath::hypot(x0, y0) + 1);
            segment(pt(sa), pt(sb));
        }
        // one arc: the solid is symmetric under the half turn about its middle axis; if that lies horizontally through
        // the screw axis, then the proof of symmetric_proof with the middle axis as ℓ
        const V3 M0 = P0 + 0.5*v;
        const double sch = std::max({1.0, norm(P0), norm(P1)});
        if (instr::abs(d[2]) > 1e-12 || instr::abs(M0[0]*d[1] - M0[1]*d[0]) > 1e-12*sch) why = "slot: middle axis not horizontal through the screw axis";
        else {
            const double t0 = P0[0]*d[0] + P0[1]*d[1], t1 = P1[0]*d[0] + P1[1]*d[1];   // along ℓ
            const double far = std::max(instr::abs(t0), instr::abs(t1)), is_closed = std::min(instr::abs(t0), instr::abs(t1));
            if (!(t0*t1 > 0)) why = "slot: reaches across the screw axis";
            else if (!(is_closed >= R*R/far*(1 + 1e-12))) why = "slot: too close to the axis for the symmetry proof";
        }
        return K;
    }
    if (is_kind(j, "unie")) {
        // the extremes of ζ over the union lie on the curves of the parts; R2 itself proves connectedness
        for (std::size_t i = 1; i < j.size(); ++i) {
            std::string w;
            const std::vector<Curve> Ki = read_curves(j[i], S, h, R, w);
            K.insert(K.end(), Ki.begin(), Ki.end());
        }
        why = "union: no proof of one arc";
        return K;
    }
    refuse("screw: this tool not supported yet");
}

// ρ-monotone pieces; pieces of fixed ρ (vertical in (ρ, ζ)) do not count
std::vector<Piece> pieces(const std::vector<Curve>& K) {
    std::vector<Piece> out;
    for (std::size_t k = 0; k < K.size(); ++k) {
        const Curve& c = K[k];
        auto dr = [&](double s) { V3 p, dp; c.f(s, p, dp); return (p[0]*dp[0] + p[1]*dp[1])/dmath::hypot(p[0], p[1]); };
        auto rho = [&](double s) { V3 p, dp; c.f(s, p, dp); return dmath::hypot(p[0], p[1]); };
        const int N = 96;
        std::vector<double> sn{c.s0};
        double fa = dr(c.s0);
        for (int i = 1; i <= N; ++i) {
            const double sa = c.s0 + (c.s1 - c.s0)*(i - 1)/N, sb = c.s0 + (c.s1 - c.s0)*i/N;
            const double fb = dr(sb);
            if (fb == 0) {   // an extreme exactly at a sample (e.g. a symmetric segment)
                if (i < N) sn.push_back(sb);
                fa = fb;
                continue;
            }
            if ((fa > 0 && fb < 0) || (fa < 0 && fb > 0)) {
                double lo = sa, hi = sb;
                for (int it = 0; it < 200; ++it) { const double m = (lo + hi)/2; if (m <= lo || m >= hi) break; ((dr(m) > 0) == (fa > 0) ? lo : hi) = m; }
                sn.push_back((lo + hi)/2);
            }
            fa = fb;
        }
        sn.push_back(c.s1);
        double scale = 0;
        for (double s : sn) scale = std::max(scale, rho(s));
        for (std::size_t i = 0; i + 1 < sn.size(); ++i) {
            const double r0 = rho(sn[i]), r1 = rho(sn[i+1]);
            if (instr::abs(r1 - r0) > 1e-12*scale) out.push_back({k, sn[i], sn[i+1], r0, r1});
        }
    }
    return out;
}

} // namespace wkern::swept10
