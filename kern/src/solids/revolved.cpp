// Solids of revolution with chamfered or filleted circular edges, and related shapes in closed form.
#include "core/name.h"
#include "solids/revolved.h"
#include "core/types.h"
#include "topology/stl.h"
#include "inhoud.h"
#include "exact/half_plane.h"
#include <algorithm>
#include <array>
#include <cstdio>
#include <tuple>
#include <cctype>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <optional>
#include <unordered_map>
#include <vector>
#include "core/libm.h"

namespace wkern::revolved {
namespace {

namespace ah = algebra::volume;
using Z = algebra::BigInt;
using Q = algebra::Fraction;

[[noreturn]] void refuse(const std::string& reason) { throw Unsupported("revolution: "+reason); }
struct NotApplicable {};
struct Undecided {};

// ---------------------------------------------------------------- JSON
struct Json {
    enum OpKind { nothing, number, text, list, object } kind = nothing;
    std::string s;
    std::vector<Json> a;
    std::vector<std::pair<std::string,Json>> o;
    const Json* field(std::string_view k) const {
        for (auto& [n,w] : o) if (n == k) return &w;
        return nullptr;
    }
};
struct Reader {
    std::string_view t;
    std::size_t i = 0;
    void blank() { while (i < t.size() && std::strchr(" \t\r\n",t[i])) ++i; }
    char look() { blank(); if (i >= t.size()) throw NotApplicable{}; return t[i]; }
    std::string text() {
        std::string s;
        ++i;
        while (i < t.size() && t[i] != '"') {
            if (t[i] == '\\' && i+1 < t.size()) ++i;
            s += t[i++];
        }
        ++i;
        return s;
    }
    Json value() {
        Json j;
        char c = look();
        if (c == '"') { j.kind = Json::text; j.s = text(); return j; }
        if (c == '[') {
            j.kind = Json::list; ++i;
            if (look() == ']') { ++i; return j; }
            while (true) {
                j.a.push_back(value());
                char d = look(); ++i;
                if (d == ']') return j;
                if (d != ',') throw NotApplicable{};
            }
        }
        if (c == '{') {
            j.kind = Json::object; ++i;
            if (look() == '}') { ++i; return j; }
            while (true) {
                if (look() != '"') throw NotApplicable{};
                auto k = text();
                if (look() != ':') throw NotApplicable{};
                ++i;
                j.o.emplace_back(k,value());
                char d = look(); ++i;
                if (d == '}') return j;
                if (d != ',') throw NotApplicable{};
            }
        }
        std::size_t b = i;
        while (i < t.size() && std::strchr("+-.0123456789eE",t[i])) ++i;
        if (b == i) {
            // true, false, null
            while (i < t.size() && std::isalpha((unsigned char)t[i])) ++i;
            j.s = std::string(t.substr(b,i-b));
            return j;
        }
        j.kind = Json::number;
        j.s = std::string(t.substr(b,i-b));
        return j;
    }
};

// Exact fraction from the decimal text, also with an exponent.
Q decimal(const std::string& s) {
    std::size_t i = 0;
    bool min = false;
    if (i < s.size() && (s[i] == '-' || s[i] == '+')) min = s[i++] == '-';
    Z t(0);
    long long scale = 0;
    bool point = false;
    for (; i < s.size() && s[i] != 'e' && s[i] != 'E'; ++i) {
        if (s[i] == '.') { point = true; continue; }
        t = t*Z(10) + Z(s[i]-'0');
        if (point) --scale;
    }
    if (i < s.size()) scale += std::stoll(s.substr(i+1));
    Z power(1);
    for (long long k = 0; k < std::llabs(scale); ++k) power = power*Z(10);
    Q q = scale >= 0 ? Q(t*power) : Q(t,power);
    return min ? -q : q;
}
Q number(const Json& j) {
    if (j.kind != Json::number) throw NotApplicable{};
    return decimal(j.s);
}
double dbl(const Json& j) { return number(j).value(); }

// --------------------------------------------------- proven intervals
thread_local std::size_t P = 96;
struct G { ah::Series x; };
using Band = ah::Series::Band;
G make(const Q& q) {
    ah::Series b{P,{Band{Z(0),Z(0)}}};
    return {b.constant(ah::Bounds{q.t,q.t,q.n})};
}
G make(long long n) { return make(Q(n)); }
G operator+(const G& a, const G& b) { return {a.x+b.x}; }
G operator-(const G& a, const G& b) { return {a.x-b.x}; }
G operator-(const G& a) { return {-a.x}; }
G operator*(const G& a, const G& b) { return {a.x*b.x}; }
int sign(const G& a) {
    const auto& b = a.x.c[0];
    if (b.l.sign() > 0) return 1;
    if (b.h.sign() < 0) return -1;
    if (!b.l.sign() && !b.h.sign()) return 0;
    throw Undecided{};
}
bool exact_zero(const G& a) { return !a.x.c[0].l.sign() && !a.x.c[0].h.sign(); }
G operator/(const G& a, const G& b) {
    if (!sign(b)) refuse("division by zero");
    return {a.x/b.x};
}
// For a quantity that is mathematically non-negative (distance²).
G root(G a) {
    auto& b = a.x.c[0];
    if (b.h.sign() < 0) refuse("root of a negative number");
    if (b.l.sign() < 0) b.l = Z(0);
    return {ah::root(a.x)};
}
double value(const G& a) {
    const auto& b = a.x.c[0];
    return algebra::round_off(b.l+b.h,Z(1).shift(a.x.bits+1));
}
double width(const G& a) {
    const auto& b = a.x.c[0];
    return algebra::round_off(b.h-b.l,Z(1).shift(a.x.bits+1));
}
G pi() {
    thread_local std::map<std::size_t,G> cache;
    auto i = cache.find(P);
    if (i == cache.end()) i = cache.emplace(P,G{ah::atan(make(1).x)*Z(4)}).first;
    return i->second;
}
G atan(const G& a) { return {ah::atan(a.x)}; }
// Enclosed magnitude [-e, e] as an extra term.
G ample(const Q& e) {
    auto g = ah::Bounds{-e.t,e.t,e.n};
    ah::Series b{P,{Band{Z(0),Z(0)}}};
    return {b.constant(g)};
}
// sin and cos for |x| <= 4 with Taylor and the remainder term |x|^n/n! <= 4^n/n!.
std::pair<G,G> sincos(const G& x) {
    if (sign(x*x - make(16)) > 0) refuse("angle too large for the series");
    const int N = int(P/2)+24;
    G s = make(0), c = make(0), term = make(1);
    Z fac(1);
    for (int k = 0; k < 2*N; ++k) {
        if (k) term = {(term*x).x / Z(k)};
        if (k % 2 == 0) c = (k/2) % 2 ? c - term : c + term;
        else s = ((k-1)/2) % 2 ? s - term : s + term;
    }
    Z denominator(1);
    for (int k = 2; k <= 2*N; ++k) denominator = denominator*Z(k);
    Q rest(Z(1).shift(std::size_t(4*N)),denominator);
    return {s+ample(rest),c+ample(rest)};
}

// --------------------------------------------------- exact a + b√c
struct Kw { Q p, q; Z c; };
Kw kw(const Q& p) { return {p,Q(0),Z(0)}; }
Surd as_root(const Kw& a) {
    if (!a.q.sign()) return Surd(a.p.t,Z(0),Z(0),a.p.n);
    return Surd(a.p.t*a.q.n,a.q.t*a.p.n,a.c,a.p.n*a.q.n);
}
int vgl(const Kw& a, const Kw& b) { return compare(as_root(a),as_root(b)); }
int vgl(const Kw& a, const Q& b) { return vgl(a,kw(b)); }
Kw operator*(Kw a, const Q& k) { a.p = a.p*k; a.q = a.q*k; return a; }
Kw operator+(Kw a, const Q& k) { a.p = a.p+k; return a; }
G number(const Kw& a) {
    G x = make(a.p);
    if (a.q.sign()) {
        // q·√c with a large c and a small q (input with many decimals): scale by 2^m as in to_exact, otherwise
        // the fixed point rounds q to zero and the interval becomes uselessly wide
        const std::size_t m = a.c.bits() > 160 ? a.c.bits()/2 - 64 : 0;
        x = x + make(a.q*Q(Z(1).shift(m)))*root(make(Q(a.c,Z(1).shift(2*m))));
    }
    return x;
}
double dbl(const Kw& a) {
    return a.p.value() + (a.q.sign() ? a.q.value()*std::sqrt(Q(a.c).value()) : 0.);
}
std::optional<Q> rational(const Kw& a) {
    if (!a.q.sign()) return a.p;
    Z s = a.c.root_floor();
    if (!compare(s*s,a.c)) return a.p+a.q*Q(s);
    return std::nullopt;
}
Q from_double(double x) {
    int e;
    double m = std::frexp(x,&e);
    long long n = (long long)std::ldexp(m,53);
    e -= 53;
    return e >= 0 ? Q(Z(n)*Z(1).shift(std::size_t(e))) : Q(Z(n),Z(1).shift(std::size_t(-e)));
}

// ------------------------------------------------ exact meridian region
struct QP { Q r, t; };
struct WP { Kw r, t; };
bool equal(const WP& a, const WP& b) { return !vgl(a.r,b.r) && !vgl(a.t,b.t); }
WP wp(const QP& p) { return {kw(p.r),kw(p.t)}; }
Q cross(const QP& a, const QP& b) { return a.r*b.t - a.t*b.r; }
Q in(const QP& a, const QP& b) { return a.r*b.r + a.t*b.t; }
QP min(const QP& a, const QP& b) { return {a.r-b.r,a.t-b.t}; }

struct Prim {
    // torus: c = height, R = major radius, r1 = tube radius
    enum OpKind { cyl, cone, sphere, glue, torus, rev, sweep } kind;
    std::vector<std::pair<Q,Q>> profile;                       // revolved: polygon (r, z)
    struct Loop { bool circle = false; std::vector<std::pair<Q,Q>> pt; Q R; };
    std::vector<Loop> loops;                                   // sweep: outer loop, then holes (r, z)
    Q t0, t1, r1, r2, c, R;
    bool inner(const Q& rr, const Q& t) const {
        switch (kind) {
        case cyl: return compare(t0,t) <= 0 && compare(t,t1) <= 0 && compare(rr,r1*r1) <= 0;
        case cone: {
            if (compare(t0,t) > 0 || compare(t,t1) > 0) return false;
            Q f = r1 + (r2-r1)*(t-t0)/(t1-t0);
            return f.sign() >= 0 && compare(rr,f*f) <= 0;
        }
        case sphere: return compare(rr+(t-c)*(t-c),R*R) <= 0;
        case glue: return compare(t0,t) <= 0 && compare(t,t1) <= 0;
        case torus: case rev: case sweep: throw NotApplicable{};   // only via the exact face route
        }
        return false;
    }
};
// Surface in the half-plane; the region of the primitive lies on the left.
struct Surface2 {
    bool arc;
    QP a, b;     // segment a -> b
    Q c, R;      // arc: center (0,c), from (0,c-R) counterclockwise to (0,c+R)
    int prim;
};
// Position on the surface for ordering.
Kw key(const Surface2& d, const WP& p) {
    if (d.arc) return p.t;
    QP v = min(d.b,d.a);
    bool r = compare(v.r.sign() < 0 ? -v.r : v.r, v.t.sign() < 0 ? -v.t : v.t) >= 0;
    const Kw& x = r ? p.r : p.t;
    int s = (r ? v.r : v.t).sign();
    return s > 0 ? x : x*Q(-1);
}

std::vector<WP> intersection_points(const Surface2& d, const Surface2& e) {
    std::vector<WP> out;
    if (!d.arc && !e.arc) {
        QP u = min(d.b,d.a), v = min(e.b,e.a), w = min(e.a,d.a);
        Q den = cross(u,v);
        if (den.sign()) {
            Q s = cross(w,v)/den, t = cross(w,u)/den;
            if (s.sign() >= 0 && compare(s,Q(1)) <= 0 && t.sign() >= 0 && compare(t,Q(1)) <= 0)
                out.push_back(wp({d.a.r+u.r*s,d.a.t+u.t*s}));
        } else if (!cross(w,u).sign()) {
            Q uu = in(u,u);
            for (const QP& x : {e.a,e.b}) {
                Q s = in(min(x,d.a),u)/uu;
                if (s.sign() >= 0 && compare(s,Q(1)) <= 0) out.push_back(wp(x));
            }
        }
        return out;
    }
    if (d.arc && e.arc) {
        if (!compare(d.c,e.c)) return out;
        Q t = (d.R*d.R - e.R*e.R + e.c*e.c - d.c*d.c)/(Q(2)*(e.c-d.c));
        Q rr = d.R*d.R - (t-d.c)*(t-d.c);
        if (rr.sign() < 0) return out;
        if (!rr.sign()) { out.push_back({kw(Q(0)),kw(t)}); return out; }
        out.push_back({Kw{Q(0),Q(Z(1),rr.n),rr.t*rr.n},kw(t)});
        return out;
    }
    const Surface2& l = d.arc ? e : d;
    const Surface2& b = d.arc ? d : e;
    QP u = min(l.b,l.a), f = {l.a.r,l.a.t-b.c};
    Q A = in(u,u), B = in(u,f), C = in(f,f) - b.R*b.R;
    Q D = B*B - A*C;
    if (D.sign() < 0) return out;
    std::vector<Kw> s;
    if (!D.sign()) s.push_back(kw(-B/A));
    else for (int z : {-1,1}) s.push_back(Kw{-B/A,Q(Z(z))/(A*Q(D.n)),D.t*D.n});
    for (auto& x : s) {
        if (vgl(x,Q(0)) < 0 || vgl(x,Q(1)) > 0) continue;
        WP p{x*u.r+l.a.r,x*u.t+l.a.t};
        if (vgl(p.r,Q(0)) < 0) continue;
        out.push_back(p);
    }
    return out;
}

struct Piece0 { int surface; WP p, q; };   // in the direction with the region on the left

struct Region {
    std::vector<Surface2> surfaces;
    std::vector<std::vector<Piece0>> cycles;   // surface -1 = along the axis
    Q scale;                                 // largest size, for tolerances
};

Region region(const std::vector<Prim>& prims, const std::vector<int>& feat) {
    Region g;
    for (int i = 0; i < int(prims.size()); ++i) {
        const auto& p = prims[i];
        auto line = [&](QP a, QP b) { g.surfaces.push_back({false,a,b,{},{},i}); };
        switch (p.kind) {
        case Prim::cyl:
            line({0,p.t0},{p.r1,p.t0}); line({p.r1,p.t0},{p.r1,p.t1}); line({p.r1,p.t1},{0,p.t1});
            break;
        case Prim::cone:
            if (p.r1.sign()) line({0,p.t0},{p.r1,p.t0});
            line({p.r1,p.t0},{p.r2,p.t1});
            if (p.r2.sign()) line({p.r2,p.t1},{0,p.t1});
            break;
        case Prim::sphere:
            g.surfaces.push_back({true,{},{},p.c,p.R,i});
            break;
        case Prim::glue:
            line({0,p.t0},{p.r1,p.t0}); line({p.r1,p.t1},{0,p.t1});
            break;
        case Prim::torus: case Prim::rev: case Prim::sweep:
            throw NotApplicable{};
        }
    }
    auto csg = [&](const std::vector<bool>& m) {
        bool b = false;
        for (std::size_t i = 0; i < prims.size(); ++i) {
            switch (feat[i]) {
            case 0: b = m[i]; break;
            case 1: b = b || m[i]; break;
            case 2: b = b && !m[i]; break;
            case 3: b = b && m[i]; break;
            }
        }
        return b;
    };
    std::vector<Piece0> pieces;
    for (int i = 0; i < int(g.surfaces.size()); ++i) {
        const auto& d = g.surfaces[i];
        std::vector<WP> pt;
        if (d.arc) { pt.push_back(wp({0,d.c-d.R})); pt.push_back(wp({0,d.c+d.R})); }
        else { pt.push_back(wp(d.a)); pt.push_back(wp(d.b)); }
        for (int j = 0; j < int(g.surfaces.size()); ++j)
            if (j != i) for (auto& p : intersection_points(d,g.surfaces[j])) pt.push_back(p);
        std::stable_sort(pt.begin(),pt.end(),[&](const WP& a, const WP& b) {
            return vgl(key(d,a),key(d,b)) < 0;
        });
        std::vector<WP> distinct;
        for (auto& p : pt) if (distinct.empty() || !equal(distinct.back(),p)) distinct.push_back(p);
        for (std::size_t k = 0; k+1 < distinct.size(); ++k) {
            const WP &e0 = distinct[k], &e1 = distinct[k+1];
            // rational sample strictly inside the piece
            Q mr, mt, rr;
            if (d.arc) {
                mt = from_double((dbl(e0.t)+dbl(e1.t))/2);
                if (vgl(e0.t,mt) >= 0 || vgl(e1.t,mt) <= 0) refuse("piece too short for a sample");
                rr = d.R*d.R - (mt-d.c)*(mt-d.c);
            } else {
                QP u = min(d.b,d.a);
                double a0 = ((dbl(e0.r)-d.a.r.value())*u.r.value()+(dbl(e0.t)-d.a.t.value())*u.t.value())/in(u,u).value();
                double a1 = ((dbl(e1.r)-d.a.r.value())*u.r.value()+(dbl(e1.t)-d.a.t.value())*u.t.value())/in(u,u).value();
                Q s = from_double((a0+a1)/2);
                mr = d.a.r+u.r*s; mt = d.a.t+u.t*s;
                WP m = wp({mr,mt});
                if (vgl(key(d,e0),key(d,m)) >= 0 || vgl(key(d,m),key(d,e1)) >= 0)
                    refuse("piece too short for a sample");
                rr = mr*mr;
            }
            if (rr.sign() <= 0) continue;
            std::vector<bool> left(prims.size()), right(prims.size());
            for (std::size_t j = 0; j < prims.size(); ++j) {
                int same = 0;   // +1 same direction on the edge, -1 opposite
                for (const auto& e : g.surfaces) {
                    if (e.prim != int(j)) continue;
                    if (d.arc != e.arc) continue;
                    if (d.arc) {
                        if (!compare(d.c,e.c) && !compare(d.R,e.R)) same = 1;
                        continue;
                    }
                    QP u = min(d.b,d.a), v = min(e.b,e.a);
                    if (cross(u,v).sign() || cross(min(e.a,d.a),u).sign()) continue;
                    Q s = in(min(QP{mr,mt},e.a),v)/in(v,v);
                    if (s.sign() < 0 || compare(s,Q(1)) > 0) continue;
                    same = in(u,v).sign() > 0 ? 1 : -1;
                }
                if (same) { left[j] = same > 0; right[j] = same < 0; }
                else left[j] = right[j] = prims[j].inner(rr,mt);
            }
            bool l = csg(left), r = csg(right);
            if (l == r) continue;
            Piece0 s{i,l ? e0 : e1, l ? e1 : e0};
            bool is_double = false;
            for (auto& o : pieces)
                if (equal(o.p,s.p) && equal(o.q,s.q) && g.surfaces[o.surface].arc == d.arc) is_double = true;
            if (!is_double) pieces.push_back(s);
        }
    }
    // Chaining. On the axis the edge goes down to the next piece.
    std::vector<bool> used(pieces.size());
    for (std::size_t s0 = 0; s0 < pieces.size(); ++s0) {
        if (used[s0]) continue;
        std::vector<Piece0> c;
        std::size_t k = s0;
        while (true) {
            used[k] = true;
            c.push_back(pieces[k]);
            const WP e = pieces[k].q;
            int next = -1;
            for (std::size_t j = 0; j < pieces.size(); ++j)
                if (equal(pieces[j].p,e) && (j == s0 || !used[j])) {
                    if (next >= 0) refuse("edge touches itself (non-manifold)");
                    next = int(j);
                }
            if (next < 0) {
                if (vgl(e.r,Q(0))) refuse("open meridian edge");
                for (std::size_t j = 0; j < pieces.size(); ++j) {
                    if (vgl(pieces[j].p.r,Q(0)) || vgl(pieces[j].p.t,e.t) >= 0) continue;
                    if (j != s0 && used[j]) continue;
                    if (next < 0 || vgl(pieces[j].p.t,pieces[next].p.t) > 0) next = int(j);
                }
                if (next < 0) refuse("open meridian edge on the axis");
                c.push_back({-1,e,pieces[next].p});
            }
            if (next == int(s0)) break;
            k = std::size_t(next);
        }
        g.cycles.push_back(std::move(c));
    }
    return g;
}

// ----------------------------------------------- interval form and operations
struct IP { G r, t; std::optional<QP> exact; };
struct IS {
    enum OpKind { line, arc, axis } kind;
    IP p, q;
    G cr, ct, rho;       // arc
    bool ccw = true;
    bool axis_mid = false; // center exactly on the axis
    int shape = -1;         // line: 0 plane, 1 cylinder, 2 cone; -1 = from the intervals
};
IP ipq(const QP& p) { return {make(p.r),make(p.t),p}; }
Q abs(const Q& q) { return q.sign() < 0 ? -q : q; }
IP ip(const WP& w) {
    IP x{number(w.r),number(w.t),{}};
    auto r = rational(w.r), t = rational(w.t);
    if (r && t) x.exact = QP{*r,*t};
    return x;
}
G kw2(const G& a, const G& b) { return a*a + b*b; }
G distance2(const IP& a, const IP& b) { return kw2(a.r-b.r,a.t-b.t); }
double ddist(double r0, double t0, double r1, double t1) { return dmath::hypot(r0-r1,t0-t1); }

// Smallest distance from a point to a piece (for picking, in doubles).
double distance_until(const IS& s, double r, double t) {
    const double pr0 = value(s.p.r), pt0 = value(s.p.t), pr1 = value(s.q.r), pt1 = value(s.q.t);
    if (s.kind != IS::arc) {
        // perpendicular projection on the segment
        const double ur = pr1-pr0, ut = pt1-pt0, uu = ur*ur+ut*ut;
        const double u = uu > 0 ? std::clamp(((r-pr0)*ur+(t-pt0)*ut)/uu,0.,1.) : 0.;
        return ddist(pr0+ur*u,pt0+ut*u,r,t);
    }
    const double cr = value(s.cr), ct = value(s.ct), rho = value(s.rho);
    double a0 = dmath::atan2(pt0-ct,pr0-cr), a1 = dmath::atan2(pt1-ct,pr1-cr);
    if (s.ccw && a1 < a0) a1 += 2*pi_d;
    if (!s.ccw && a1 > a0) a1 -= 2*pi_d;
    double best = std::min(ddist(pr0,pt0,r,t),ddist(pr1,pt1,r,t));
    // the point of the circle in the direction of (r, t), if it lies on the arc
    double a = dmath::atan2(t-ct,r-cr);
    for (double k : {-2*pi_d,0.,2*pi_d}) {
        const double b = a+k;
        if ((b-a0)*(b-a1) <= 0) best = std::min(best,ddist(cr+rho*dmath::cos(b),ct+rho*dmath::sin(b),r,t));
    }
    return best;
}

// Compare d² with |a-b|²: -1, 0 or +1. Exact if everything is rational.
int compare_length(const IP& a, const IP& b, const Q& d) {
    if (a.exact && b.exact) {
        QP v = min(a.exact.value(),b.exact.value());
        return compare(d*d,in(v,v));
    }
    return sign(make(d*d) - distance2(a,b));
}

// Point at chord distance d from V along piece s; V is the start (forward) or the end. Gives the point and
// whether the other end is reached exactly.
std::pair<IP,bool> on_distance(const IS& s, bool ahead, const Q& d) {
    const IP& V = ahead ? s.p : s.q;
    const IP& E = ahead ? s.q : s.p;
    int c = compare_length(V,E,d);
    if (c > 0) refuse("distance past the end of the adjacent face");
    if (c == 0) return {E,true};
    if (s.kind == IS::line && V.exact && E.exact) {
        // Axis-aligned face: the point is rational.
        QP v = min(*E.exact,*V.exact);
        if (!v.r.sign() || !v.t.sign()) {
            Q f = d/(abs(v.r)+abs(v.t));
            return {ipq({V.exact->r+v.r*f,V.exact->t+v.t*f}),false};
        }
    }
    if (s.kind == IS::line) {
        G L = root(distance2(V,E));
        G f = make(d)/L;
        return {IP{V.r+(E.r-V.r)*f,V.t+(E.t-V.t)*f,{}},false};
    }
    if (!s.axis_mid) refuse("chamfer next to an earlier fillet");
    // Intersect circle (C, rho) with circle (V, d). On the right half t rises.
    G rho2 = s.rho*s.rho, dd = make(d*d);
    G a = (rho2*make(2) - dd)/(s.rho*make(2));
    G h = root(rho2 - a*a);
    G ur = (V.r-s.cr)/s.rho, ut = (V.t-s.ct)/s.rho;
    G mr = s.cr+ur*a, mt = s.ct+ut*a;
    int direction = sign(E.t-V.t);
    for (int z : {1,-1}) {
        G xr = mr - ut*h*make(z), xt = mt + ur*h*make(z);
        if (sign(xt-V.t) == direction) return {IP{xr,xt,{}},false};
    }
    refuse("no point on the arc");
}

// Intersection point of the ray A + s·w (s > 0) with the surface of piece k, inside the piece.
IP radius_cuts(const IP& A, const G& wr, const G& wt, const IS& k) {
    std::vector<G> ss;
    if (k.kind == IS::line) {
        G ur = k.q.r-k.p.r, ut = k.q.t-k.p.t;
        G den = wr*ut - wt*ur;
        if (!sign(den)) refuse("chamfer parallel to the face");
        G fr = k.p.r-A.r, ft = k.p.t-A.t;
        ss.push_back((fr*ut - ft*ur)/den);
    } else {
        if (!k.axis_mid) refuse("chamfer next to an earlier fillet");
        G fr = A.r-k.cr, ft = A.t-k.ct;
        G b = wr*fr + wt*ft, c = kw2(fr,ft) - k.rho*k.rho;
        G D = b*b - c;   // w is a unit vector
        if (sign(D) < 0) refuse("chamfer misses the other face");
        G w = root(D);
        ss.push_back(-b - w);
        ss.push_back(-b + w);
    }
    std::optional<IP> best;
    std::optional<G> bs;
    for (auto& s : ss) {
        if (sign(s) <= 0) continue;
        IP X{A.r+wr*s,A.t+wt*s,{}};
        // inside the piece?
        bool inner;
        if (k.kind == IS::line) {
            G ur = k.q.r-k.p.r, ut = k.q.t-k.p.t;
            G u = ((X.r-k.p.r)*ur + (X.t-k.p.t)*ut)/kw2(ur,ut);
            inner = sign(u) >= 0 && sign(u-make(1)) <= 0;
        } else {
            int a = sign(X.t-k.p.t), b = sign(X.t-k.q.t);
            inner = sign(X.r) >= 0 && a*b <= 0;
        }
        if (!inner) continue;
        if (!bs || sign(s-*bs) < 0) { best = X; bs = s; }
    }
    if (!best) refuse("chamfer does not touch the other face within that face");
    return *best;
}

// Tangent direction in point X of piece s, in the direction of travel.
std::pair<G,G> touch(const IS& s, const IP& X) {
    if (s.kind == IS::line) return {s.q.r-s.p.r,s.q.t-s.p.t};
    G dr = X.r-s.cr, dt = X.t-s.ct;
    return s.ccw ? std::pair<G,G>{-dt,dr} : std::pair<G,G>{dt,-dr};
}

IS part(const IS& s, const IP& a, const IP& b) { IS x = s; x.p = a; x.q = b; return x; }

// Fillet between two axis-aligned, perpendicular faces: touch points and center are rational, even if the arc
// consumes a face completely.
bool straight_line_blend(const IS& k1, const IS& k2, const Q& R, std::vector<IS>& created) {
    if (k1.kind != IS::line || k2.kind != IS::line) return false;
    if (!k1.p.exact || !k1.q.exact || !k2.p.exact || !k2.q.exact) return false;
    QP u1 = min(*k1.q.exact,*k1.p.exact), u2 = min(*k2.q.exact,*k2.p.exact);
    if ((u1.r.sign() && u1.t.sign()) || (u2.r.sign() && u2.t.sign()) || in(u1,u2).sign()) return false;
    Q L1 = abs(u1.r)+abs(u1.t), L2 = abs(u2.r)+abs(u2.t);
    int c1 = compare(R,L1), c2 = compare(R,L2);
    if (c1 > 0 || c2 > 0) refuse("fillet radius larger than the adjacent face");
    QP e1{u1.r/L1,u1.t/L1}, e2{u2.r/L2,u2.t/L2};
    const QP& V = *k1.q.exact;
    QP T1{V.r-e1.r*R,V.t-e1.t*R}, T2{V.r+e2.r*R,V.t+e2.t*R};
    QP C{T1.r+e2.r*R,T1.t+e2.t*R};
    if (C.r.sign() < 0) refuse("fillet across the axis");
    int sphere = cross(e1,e2).sign();
    if (c1) created.push_back(part(k1,k1.p,ipq(T1)));
    IS a;
    a.kind = IS::arc;
    a.p = c1 ? ipq(T1) : k1.p;
    a.q = c2 ? ipq(T2) : k2.q;
    a.cr = make(C.r); a.ct = make(C.t); a.rho = make(R);
    a.ccw = sphere > 0;
    a.axis_mid = !C.r.sign();
    created.push_back(a);
    if (c2) created.push_back(part(k2,ipq(T2),k2.q));
    return true;
}

struct Operation2 {
    bool fillet;
    std::vector<std::pair<double,double>> angles;   // (r, t) of the chosen circles
    Q d1, d2;                                        // distances or radius
    std::optional<Q> angle;                           // degrees for distance + angle
    std::optional<std::pair<double,double>> face;    // (r, t) of the reference point
};

void edit(std::vector<std::vector<IS>>& cycles, const Operation2& b, double tol) {
    for (auto [r0,t0] : b.angles) {
        int ci = -1, ii = -1;
        for (int c = 0; c < int(cycles.size()); ++c)
            for (int i = 0; i < int(cycles[c].size()); ++i) {
                const auto& q = cycles[c][i].q;
                if (ddist(value(q.r),value(q.t),r0,t0) <= tol) {
                    if (ci >= 0) refuse("chosen edge not unambiguous");
                    ci = c; ii = i;
                }
            }
        if (ci < 0) refuse("chosen circle is not an edge of the solid");
        auto& c = cycles[ci];
        const int n = int(c.size());
        IS k1 = c[ii], k2 = c[(ii+1)%n];
        if (k1.kind == IS::axis || k2.kind == IS::axis) refuse("edge on the axis");
        const IP V = k1.q;
        std::vector<IS> created;
        if (!b.fillet) {
            IP A, B;
            bool opA = false, opB = false;
            if (b.angle) {
                // d on the reference face, then at the angle to the other face
                bool ref1 = distance_until(k1,b.face->first,b.face->second) <=
                            distance_until(k2,b.face->first,b.face->second);
                const IS& ref = ref1 ? k1 : k2;
                const IS& other = ref1 ? k2 : k1;
                if (ref.kind != IS::line) refuse("angle measured against a curved face");
                auto [X,op] = on_distance(ref,!ref1,b.d1);
                G L = make(b.d1);
                G wr = (V.r-X.r)/L, wt = (V.t-X.t)/L;
                // Both turning senses; the intersection point closest to V is the chamfer.
                G h = make(*b.angle)*pi()/make(180);
                auto [sn,cs] = sincos(h);
                std::optional<IP> Yb;
                double best_val = 0;
                for (int sense : {1,-1}) {
                    G dr = wr*cs - wt*sn*make(sense), dt = wr*sn*make(sense) + wt*cs;
                    try {
                        IP Y = radius_cuts(X,dr,dt,other);
                        double a = ddist(value(Y.r),value(Y.t),value(V.r),value(V.t));
                        if (!Yb || a < best_val) { Yb = Y; best_val = a; }
                    } catch (const Unsupported&) {}
                }
                if (!Yb) refuse("chamfer at this angle does not touch the other face");
                IP Y = *Yb;
                if (ref1) { A = X; opA = op; B = Y; } else { B = X; opB = op; A = Y; }
            } else {
                Q da = b.d1, db = b.d2;
                if (b.face && distance_until(k1,b.face->first,b.face->second) >
                              distance_until(k2,b.face->first,b.face->second)) std::swap(da,db);
                std::tie(A,opA) = on_distance(k1,false,da);
                std::tie(B,opB) = on_distance(k2,true,db);
            }
            if (!opA) created.push_back(part(k1,k1.p,A));
            IS l; l.kind = IS::line; l.p = A; l.q = B;
            created.push_back(l);
            if (!opB) created.push_back(part(k2,B,k2.q));
        } else if (!straight_line_blend(k1,k2,b.d1,created)) {
            const G r = make(b.d1);
            auto [ar,at] = touch(k1,V);
            auto [br,bt] = touch(k2,V);
            int sphere = sign(ar*bt - at*br);   // left turn = convex corner
            if (!sphere) refuse("tangent planes in one line");
            // Shift both surfaces to the left (convex) or right (concave).
            struct Off { bool line; G pr, pt, ur, ut, cr, ct, R; };
            auto translate = [&](const IS& s) {
                Off o;
                if (s.kind == IS::line) {
                    G ur = s.q.r-s.p.r, ut = s.q.t-s.p.t, L = root(kw2(ur,ut));
                    G nr = -ut/L*make(sphere), nt = ur/L*make(sphere);
                    o.line = true; o.pr = s.p.r+nr*r; o.pt = s.p.t+nt*r; o.ur = ur; o.ut = ut;
                } else {
                    // the center lies on the left of a counterclockwise arc
                    int to_middle = (s.ccw ? 1 : -1)*sphere;
                    o.line = false; o.cr = s.cr; o.ct = s.ct; o.R = s.rho - r*make(to_middle);
                    if (sign(o.R) <= 0) refuse("fillet radius too large for the arc");
                }
                return o;
            };
            Off o1 = translate(k1), o2 = translate(k2);
            std::vector<std::pair<G,G>> cand;
            if (o1.line && o2.line) {
                G den = o1.ur*o2.ut - o1.ut*o2.ur;
                if (!sign(den)) refuse("parallel faces");
                G fr = o2.pr-o1.pr, ft = o2.pt-o1.pt;
                G s = (fr*o2.ut - ft*o2.ur)/den;
                cand.push_back({o1.pr+o1.ur*s,o1.pt+o1.ut*s});
            } else if (o1.line != o2.line) {
                const Off& l = o1.line ? o1 : o2;
                const Off& k = o1.line ? o2 : o1;
                G fr = l.pr-k.cr, ft = l.pt-k.ct;
                G A = kw2(l.ur,l.ut), B = l.ur*fr + l.ut*ft, C = kw2(fr,ft) - k.R*k.R;
                G D = B*B - A*C;
                if (sign(D) < 0) refuse("no tangent circle");
                G w = root(D);
                for (int z : {-1,1}) {
                    G s = (-B + w*make(z))/A;
                    cand.push_back({l.pr+l.ur*s,l.pt+l.ut*s});
                }
            } else {
                G dr = o2.cr-o1.cr, dt = o2.ct-o1.ct, d2 = kw2(dr,dt);
                if (!sign(d2)) refuse("concentric arcs");
                G d = root(d2);
                G a = (o1.R*o1.R - o2.R*o2.R + d2)/(d*make(2));
                G h = root(o1.R*o1.R - a*a);
                for (int z : {-1,1})
                    cand.push_back({o1.cr+(dr*a - dt*h*make(z))/d,o1.ct+(dt*a + dr*h*make(z))/d});
            }
            // feet on both pieces; choose the center closest to V
            auto foot = [&](const IS& s, const G& cr, const G& ct, IP& T, bool& ending, bool ahead) {
                if (s.kind == IS::line) {
                    G ur = s.q.r-s.p.r, ut = s.q.t-s.p.t;
                    G u = ((cr-s.p.r)*ur + (ct-s.p.t)*ut)/kw2(ur,ut);
                    if (sign(u) < 0 || sign(u-make(1)) > 0) return false;
                    T = IP{s.p.r+ur*u,s.p.t+ut*u,{}};
                    ending = ahead ? exact_zero(u-make(1)) : exact_zero(u);
                    if (ahead && exact_zero(u-make(1))) T = s.q;
                    if (!ahead && exact_zero(u)) T = s.p;
                    return true;
                }
                G dr = cr-s.cr, dt = ct-s.ct, L = root(kw2(dr,dt));
                for (int z : {1,-1}) {
                    G tr = s.cr+dr/L*s.rho*make(z), tt = s.ct+dt/L*s.rho*make(z);
                    int a = sign(tt-s.p.t), b = sign(tt-s.q.t);
                    if (sign(tr) >= 0 && a*b <= 0) {
                        T = IP{tr,tt,{}}; ending = false;
                        return true;
                    }
                }
                return false;
            };
            std::optional<std::tuple<double,G,G,IP,IP,bool,bool>> best;
            for (auto& [cr,ct] : cand) {
                IP T1, T2;
                bool e1 = false, e2 = false;
                if (!foot(k1,cr,ct,T1,e1,false) || !foot(k2,cr,ct,T2,e2,true)) continue;
                double dv = ddist(value(cr),value(ct),value(V.r),value(V.t));
                if (!best || dv < std::get<0>(*best)) best.emplace(dv,cr,ct,T1,T2,e1,e2);
            }
            if (!best) refuse("fillet does not fit between the adjacent faces");
            auto& [dv,cr,ct,T1,T2,e1,e2] = *best;
            (void)dv;
            if (!e1) created.push_back(part(k1,k1.p,T1));
            IS a;
            a.kind = IS::arc; a.p = T1; a.q = T2; a.cr = cr; a.ct = ct; a.rho = r;
            a.ccw = sphere > 0;
            a.axis_mid = exact_zero(cr);
            created.push_back(a);
            if (!e2) created.push_back(part(k2,T2,k2.q));
        }
        std::vector<IS> rest;
        for (int j = ii+2; j < ii+n; ++j) rest.push_back(c[j%n]);
        std::vector<IS> out = created;
        out.insert(out.end(),rest.begin(),rest.end());
        // Along the axis: connect the new start and end with the existing axis pieces.
        for (std::size_t j = 0; j < out.size(); ++j) {
            auto& a = out[j];
            auto& v = out[(j+1)%out.size()];
            if (v.kind == IS::axis) v.p = a.q;
            if (a.kind == IS::axis) a.q = v.p;
        }
        // A new end point on the axis without an axis piece in between: add it.
        std::vector<IS> off;
        for (std::size_t j = 0; j < out.size(); ++j) {
            off.push_back(out[j]);
            const auto& a = out[j];
            const auto& v = out[(j+1)%out.size()];
            if (a.kind != IS::axis && v.kind != IS::axis && exact_zero(a.q.r) && exact_zero(v.p.r) &&
                !(exact_zero(a.q.t-v.p.t))) {
                IS s; s.kind = IS::axis; s.p = a.q; s.q = v.p; off.push_back(s);
            }
        }
        // Remove axis pieces without length.
        c.clear();
        for (auto& s : off)
            if (!(s.kind == IS::axis && exact_zero(s.p.t-s.q.t) && exact_zero(s.p.r-s.q.r))) c.push_back(s);
    }
}

// ------------------------------------------------------------- integrals
struct Sum { G V, Mz, R3, RT2, A; };
Sum integrals(const std::vector<std::vector<IS>>& cycles) {
    Sum s{make(0),make(0),make(0),make(0),make(0)};
    const G two = make(2), three = make(3), four = make(4), six = make(6), eight = make(8);
    for (const auto& c : cycles) for (const auto& k : c) {
        if (k.kind == IS::axis) continue;
        if (k.kind == IS::line) {
            const G &r0 = k.p.r, &t0 = k.p.t, &r1 = k.q.r, &t1 = k.q.t;
            G dt = t1-t0;
            s.V = s.V + dt*(r0*r0 + r0*r1 + r1*r1)/six;
            s.Mz = s.Mz + dt*(three*r0*r0*t0 + r0*r0*t1 + two*r0*r1*t0 + two*r0*r1*t1 + r1*r1*t0 + three*r1*r1*t1)/make(24);
            s.R3 = s.R3 + dt*(r0*r0*r0*r0 + r0*r0*r0*r1 + r0*r0*r1*r1 + r0*r1*r1*r1 + r1*r1*r1*r1)/make(20);
            s.RT2 = s.RT2 + dt*(six*r0*r0*t0*t0 + three*r0*r0*t0*t1 + r0*r0*t1*t1 + three*r0*r1*t0*t0
                    + four*r0*r1*t0*t1 + three*r0*r1*t1*t1 + r1*r1*t0*t0 + three*r1*r1*t0*t1 + six*r1*r1*t1*t1)/make(60);
            s.A = s.A + (r0+r1)*root(kw2(r1-r0,t1-t0))/two;
            continue;
        }
        const G &cr = k.cr, &ct = k.ct, &rho = k.rho;
        auto SC = [&](const IP& p) { return std::pair<G,G>{(p.t-ct)/rho,(p.r-cr)/rho}; };
        auto [S0,C0] = SC(k.p);
        auto [S1,C1] = SC(k.q);
        // Angle difference, only needed if the center is not on the axis.
        G da = make(0);
        if (!exact_zero(cr)) {
            G x = C0*C1 + S0*S1, y = C0*S1 - S0*C1;   // cos and sin of the difference
            int sx = 0;
            try { sx = sign(x); } catch (Undecided&) { sx = 0; }
            if (sx > 0) da = atan(y/x);
            else {
                int sy = sign(y);
                da = pi()*make(sy)/two - atan(x/y);
            }
        }
        auto GV = [&](const G& S, const G& C) {
            return C*S*cr*rho*rho/two - S*S*S*rho*rho*rho/six + S*cr*cr*rho/two + S*rho*rho*rho/two;
        };
        auto GMz = [&](const G& S, const G& C) {
            G C2 = C*C, S2 = S*S;
            return -C2*C2*rho*rho*rho*rho/eight - C2*C*cr*rho*rho*rho/three + C*S*cr*ct*rho*rho/two
                   - S2*S*ct*rho*rho*rho/six + S2*cr*cr*rho*rho/four + S*cr*cr*ct*rho/two + S*ct*rho*rho*rho/two;
        };
        auto GR3 = [&](const G& S, const G& C) {
            G r2 = rho*rho, r3 = r2*rho, r4 = r2*r2, r5 = r4*rho, S2 = S*S, S3 = S2*S;
            return C*C*C*S*cr*r4/four + C*S*cr*cr*cr*r2/two + three*C*S*cr*r4/eight + S3*S2*r5/make(20)
                   - S3*cr*cr*r3/two - S3*r5/six + S*cr*cr*cr*cr*rho/four + three*S*cr*cr*r3/two + S*r5/four;
        };
        auto GRT2 = [&](const G& S, const G& C) {
            G r2 = rho*rho, r3 = r2*rho, r4 = r2*r2, r5 = r4*rho, S2 = S*S, S3 = S2*S, C2 = C*C;
            return -C2*C2*ct*r4/four - C2*C*S*cr*r4/four - two*C2*C*cr*ct*r3/three + C*S*cr*ct*ct*r2/two
                   + C*S*cr*r4/eight - S3*S2*r5/make(10) + S3*cr*cr*r3/six - S3*ct*ct*r3/six + S3*r5/six
                   + S2*cr*cr*ct*r2/two + S*cr*cr*ct*ct*rho/two + S*ct*ct*r3/two;
        };
        G kV = cr*rho*rho/two;
        G kMz = cr*ct*rho*rho/two;
        G kR3 = cr*rho*rho*(four*cr*cr + three*rho*rho)/eight;
        G kRT2 = cr*rho*rho*(four*ct*ct + rho*rho)/eight;
        s.V = s.V + kV*da + GV(S1,C1) - GV(S0,C0);
        s.Mz = s.Mz + kMz*da + GMz(S1,C1) - GMz(S0,C0);
        s.R3 = s.R3 + kR3*da + GR3(S1,C1) - GR3(S0,C0);
        s.RT2 = s.RT2 + kRT2*da + GRT2(S1,C1) - GRT2(S0,C0);
        G A = cr*rho*da + S1*rho*rho - S0*rho*rho;
        s.A = s.A + (k.ccw ? A : -A);
    }
    G tp = pi()*two;
    return {s.V*tp,s.Mz*tp,s.R3*tp,s.RT2*tp,s.A*tp};
}


// ------------------------------------------------- exact face operations
namespace vx = face_exact;
vx::Region to_exact(const Region& g) {
    std::vector<std::pair<Z,vx::Ex>> roots;
    auto ex = [&](const Kw& a) {
        if (!a.q.sign()) return vx::Ex(a.p);
        // q·√c with a large c and a small q: scale by 2^m (m = half the bits of c), so both factors have
        // ordinary size; the fixed-point approximation otherwise loses the small factor. Scale only large
        // radicands: small ones stay equal to the roots that face_exact makes itself.
        const std::size_t m = a.c.bits() > 160 ? a.c.bits()/2 - 64 : 0;
        vx::Ex w;
        bool found = false;
        for (auto& [c,x] : roots) if (!compare(c,a.c)) { w = x; found = true; break; }
        if (!found) { w = vx::root(vx::Ex(Q(a.c,Z(1).shift(2*m)))); roots.push_back({a.c,w}); }
        return vx::Ex(a.p) + vx::Ex(a.q*Q(Z(1).shift(m)))*w;
    };
    auto pt = [&](const WP& w) { return vx::Pt{ex(w.r),ex(w.t)}; };
    vx::Region out;
    for (const auto& c : g.cycles) {
        vx::Cycle cy;
        for (const auto& s : c) {
            vx::Piece x;
            x.p = pt(s.p); x.q = pt(s.q);
            if (s.surface < 0) x.v = {vx::Ex(),vx::Ex(vgl(s.q.t,s.p.t) > 0 ? 1 : -1)};
            else {
                const auto& d = g.surfaces[s.surface];
                if (d.arc) {
                    x.arc = true; x.c = {vx::Ex(),vx::Ex(d.c)}; x.R = vx::Ex(d.R);
                    x.ccw = vgl(s.q.t,s.p.t) > 0;
                } else {
                    QP u = min(d.b,d.a);
                    const bool along = vgl(key(d,s.q),key(d,s.p)) > 0;
                    x.v = along ? vx::Pt{vx::Ex(u.r),vx::Ex(u.t)} : vx::Pt{vx::Ex(-u.r),vx::Ex(-u.t)};
                }
            }
            cy.push_back(x);
        }
        out.push_back(std::move(cy));
    }
    return out;
}
G gx(const vx::Ex& e) {
    try { return {vx::approximate(e,P)}; }
    catch (vx::Undetermined&) { throw Undecided{}; }
}
IP ipx(const vx::Pt& p) {
    IP x{gx(p.r),gx(p.t),{}};
    const Q *r = p.r.rational(), *t = p.t.rational();
    if (r && t) x.exact = QP{*r,*t};
    return x;
}
} // namespace

// ---------------------------------------------------------------- solid
struct Solid {
    Region region;
    std::vector<Operation2> operations;
    std::shared_ptr<const vx::Region> exact;   // after a face operation: the exact section
    Q part;                                    // partial revolution in degrees (0 = full)
    double angle0 = 0;                          // angle of the start plane (radians)
    int sense = 1;                               // +1 counterclockwise, seen from above
    double tol;
    double rmax;
    mutable std::map<std::size_t,std::vector<std::vector<IS>>> cache;
    // Interval form at precision p; throws Undecided.
    const std::vector<std::vector<IS>>& shape(std::size_t p) const {
        P = p;
        if (auto i = cache.find(p); i != cache.end()) return i->second;
        return cache.emplace(p,make_shape()).first->second;
    }
    std::vector<std::vector<IS>> make_shape() const {
        std::vector<std::vector<IS>> cycles;
        if (exact) {
            for (const auto& c : *exact) {
                std::vector<IS> v;
                for (const auto& s : c) {
                    IS x;
                    x.p = ipx(s.p); x.q = ipx(s.q);
                    if (vx::on_axis(s)) x.kind = IS::axis;
                    else if (s.arc) {
                        x.kind = IS::arc;
                        x.cr = gx(s.c.r); x.ct = gx(s.c.t); x.rho = gx(s.R); x.ccw = s.ccw;
                        const Q* cr = s.c.r.rational();
                        x.axis_mid = cr && !cr->sign();
                    } else {
                        x.kind = IS::line;
                        x.shape = !vx::vgl(s.p.t,s.q.t) ? 0 : !vx::vgl(s.p.r,s.q.r) ? 1 : 2;
                    }
                    v.push_back(x);
                }
                cycles.push_back(std::move(v));
            }
            return cycles;
        }
        for (const auto& c : region.cycles) {
            std::vector<IS> v;
            for (const auto& s : c) {
                IS x;
                x.p = ip(s.p); x.q = ip(s.q);
                if (s.surface < 0) x.kind = IS::axis;
                else {
                    const auto& d = region.surfaces[s.surface];
                    if (d.arc) {
                        x.kind = IS::arc; x.cr = make(0); x.ct = make(d.c); x.rho = make(d.R);
                        x.axis_mid = true;
                        // The arc runs counterclockwise if t rises.
                        x.ccw = vgl(s.q.t,s.p.t) > 0;
                    } else x.kind = IS::line;
                }
                v.push_back(x);
            }
            cycles.push_back(std::move(v));
        }
        for (const auto& b : operations) edit(cycles,b,tol);
        return cycles;
    }
};

struct Command { Json ops; };

std::shared_ptr<const Command> find(std::string_view bank, std::string_view name) {
    try {
        Reader lz{bank};
        Json b = lz.value();
        for (const auto& g : b.a) {
            const auto* n = g.field("name");
            if (!n || n->s != name) continue;
            if (const auto* o = g.field("ops")) return std::make_shared<Command>(Command{*o});
        }
    } catch (NotApplicable&) {}
    return nullptr;
}

namespace {
// The shapes directly as an exact region (needed for the torus: a disk off the axis).
vx::Region exact_shape(const std::vector<Prim>& prims, const std::vector<int>& feat) {
    std::vector<vx::Region> v;
    std::vector<int> b;
    for (std::size_t i = 0; i < prims.size(); ++i) {
        const auto& p = prims[i];
        using vx::Ex;
        switch (p.kind) {
        case Prim::cyl: v.push_back(vx::cylinder(Ex(p.t0),Ex(p.t1),Ex(p.r1))); break;
        case Prim::cone: v.push_back(vx::frustum(Ex(p.t0),Ex(p.t1),Ex(p.r1),Ex(p.r2))); break;
        case Prim::sphere: v.push_back(vx::sphere_disk(Ex(p.c),Ex(p.R))); break;
        case Prim::glue: v.push_back(vx::glue(Ex(p.t0),Ex(p.t1),Ex(p.r1))); break;
        case Prim::torus: {
            // The revolution of the whole disk: if it crosses the axis, its mirror image counts as well.
            v.push_back(vx::circle_region({Ex(p.R),Ex(p.c)},Ex(p.r1)));
            if (compare(p.R,p.r1) < 0) {
                b.push_back(feat[i]);
                v.push_back(vx::circle_region({Ex(-p.R),Ex(p.c)},Ex(p.r1)));
                b.push_back(feat[i] == 0 ? 1 : feat[i]);
                continue;
            }
            break;
        }
        case Prim::rev: {
            std::vector<vx::Pt> pt;
            for (const auto& [r,z] : p.profile) pt.push_back({Ex(r),Ex(z)});
            v.push_back(vx::polygon(pt));
            break;
        }
        case Prim::sweep: {
            std::vector<vx::Region> d;
            std::vector<int> db;
            for (const auto& l : p.loops) {
                if (l.circle) d.push_back(vx::circle_region({Ex(l.pt[0].first),Ex(l.pt[0].second)},Ex(l.R)));
                else {
                    std::vector<vx::Pt> pt;
                    for (const auto& [r,z] : l.pt) pt.push_back({Ex(r),Ex(z)});
                    d.push_back(vx::polygon(pt));
                }
                db.push_back(db.empty() ? 0 : 2);
            }
            v.push_back(vx::csg(d,db));
            break;
        }
        }
        b.push_back(feat[i]);
    }
    return vx::csg(v,b);
}

void face_operation(Solid& L, const std::vector<const Json*>& ops, const vx::Region* base) {
    auto text = [&](const Json* o, const char* field, const char* standard) {
        const Json* v = o ? o->field(field) : nullptr;
        return v ? v->s : std::string(standard);
    };
    auto largest = [](const vx::Region& g) {
        double r = 0;
        for (const auto& c : g) for (const auto& s : c) for (const vx::Pt* p : {&s.p,&s.q}) r = std::max(r,vx::dbl(p->r));
        return r;
    };
    try {
        vx::Region M = vx::normal(base ? *base : to_exact(L.region));
        // Fillets beforehand, exact: the arc touches both adjacent pieces.
        for (const auto& b : L.operations) {
            if (!b.fillet || b.angle || b.face || compare(b.d1,b.d2)) throw NotApplicable{};
            M = vx::fillet_edges(M,b.angles,vx::Ex(b.d1),1e-7*std::max(1.,L.rmax));
        }
        L.operations.clear();
        vx::Region out = M;   // without further operation: only the fillets
        for (const Json* area : ops) {
        const Json& op = *area;
        const auto& name = op.a[0].s;
        auto options = [&](std::size_t i) -> const Json* { return op.a.size() > i && op.a[i].kind == Json::object ? &op.a[i] : nullptr; };
        const double tol = 1e-7*std::max(1.,largest(M));
        if (name == "offset") {
            if (text(options(2),"join","arc") != "arc") throw NotApplicable{};
            const Q d = number(op.a.at(1));
            if (!d.sign()) refuse("offset nul");
            out = d.sign() > 0 ? vx::grow(M,vx::Ex(d)) : vx::shrink(M,vx::Ex(-d));
        } else if (name == "delete_faces" || name == "move_faces") {
            // ["delete_faces", choice] and ["move_faces", choice, [0, 0, dz]]
            const auto& sel = op.a.at(1);
            const auto* kind = sel.field("kind");
            const auto* points = sel.field("points");
            if (!kind || kind->s != "faces" || !points || points->a.empty()) throw NotApplicable{};
            std::vector<std::pair<double,double>> pt;
            for (const auto& x : points->a) pt.push_back({dmath::hypot(dbl(x.a.at(0)),dbl(x.a.at(1))),dbl(x.a.at(2))});
            const auto k = vx::choose(M,pt,tol);
            if (name == "delete_faces") out = vx::remove(M,k);
            else {
                const auto& d = op.a.at(2);
                if (d.a.size() != 3 || number(d.a[0]).sign() || number(d.a[1]).sign()) throw NotApplicable{};
                out = vx::displace(M,k,vx::Ex(number(d.a[2])));
            }
        } else if (name == "draft") {
            // ["draft", choice, pull direction, point of the neutral plane, angle in degrees, {parting}]
            const auto& sel = op.a.at(1);
            const auto* kind = sel.field("kind");
            const auto* points = sel.field("points");
            if (!kind || kind->s != "faces" || !points || op.a.size() < 5) throw NotApplicable{};
            const auto& tr = op.a.at(2);
            const auto& nv = op.a.at(3);
            if (tr.a.size() != 3 || nv.a.size() != 3) throw NotApplicable{};
            if (number(tr.a[0]).sign() || number(tr.a[1]).sign() || number(nv.a[0]).sign() || number(nv.a[1]).sign())
                throw NotApplicable{};
            const Q tz = number(tr.a[2]);
            if (compare(tz,Q(1)) && compare(tz,Q(-1))) throw NotApplicable{};
            const Q angle = number(op.a.at(4));
            const Q k3 = angle/Q(3);
            if (compare(k3.n,Z(1))) throw NotApplicable{};   // only multiples of 3°
            const Json* o = options(5);
            const bool separation = o && o->field("parting") && o->field("parting")->s == "true";
            std::vector<std::pair<double,double>> pt;
            for (const auto& x : points->a) pt.push_back({dmath::hypot(dbl(x.a.at(0)),dbl(x.a.at(1))),dbl(x.a.at(2))});
            const auto k = vx::choose(M,pt,tol);
            out = vx::draft(M,k,tz.sign(),vx::Ex(number(nv.a[2])),vx::tan_three_degrees(std::stoll(k3.t.text())),separation);
        } else {
            const auto& sel = op.a.at(1);
            const auto* kind = sel.field("kind");
            const auto* points = sel.field("points");
            if (!kind || kind->s != "faces" || !points) throw NotApplicable{};
            std::vector<std::pair<double,double>> pt;
            for (const auto& x : points->a) pt.push_back({dmath::hypot(dbl(x.a.at(0)),dbl(x.a.at(1))),dbl(x.a.at(2))});
            const Q t = number(op.a.at(2));
            if (t.sign() <= 0) refuse("thickness not positive");
            const auto k = vx::choose(M,pt,tol);
            const Json* o = options(3);
            if (text(o,"join","arc") != "arc") throw NotApplicable{};
            if (name == "shell") {
                const auto z = text(o,"side","inside");
                if (z != "inside" && z != "outside") throw NotApplicable{};
                out = vx::shell(M,k,vx::Ex(t),z == "outside");
            } else {
                const auto z = text(o,"side","outside");
                const int side = z == "outside" ? -1 : z == "inside" ? 1 : z == "both" ? 0 : 2;
                if (side == 2) throw NotApplicable{};
                out = vx::thicken(M,k,vx::Ex(t),side);
            }
        }
        if (out.empty()) refuse("empty solid after the operation");
        if (area != ops.back()) M = vx::normal(out);   // only if another operation follows
        }
        double rmax = 0, tmax = 0;
        for (const auto& c : out) for (const auto& s : c) {
            for (const vx::Pt* p : {&s.p,&s.q}) { rmax = std::max(rmax,vx::dbl(p->r)); tmax = std::max(tmax,std::abs(vx::dbl(p->t))); }
            if (s.arc) rmax = std::max(rmax,vx::dbl(s.c.r) + vx::dbl(s.R));
        }
        L.exact = std::make_shared<const vx::Region>(vx::for_measurement(out));
        L.rmax = rmax;
        L.tol = 1e-9*std::max({1.,rmax,tmax});
    } catch (Unsupported&) { throw; }
    catch (NotApplicable&) { throw; }
    catch (std::exception& e) { refuse(std::string("face operation: ")+e.what()); }
}
} // namespace

std::shared_ptr<const Solid> build(const Command& command) {
    try {
        const Json& ops = command.ops;
        if (ops.kind != Json::list || ops.a.empty()) return nullptr;
        std::vector<Prim> prims;
        std::vector<int> feat;
        auto L = std::make_shared<Solid>();
        Q rmax(0);
        bool edges = false, torus = false, pivot = false;   // spil: spindle torus (R < r)
        bool own = false;                                // a shape that only this route knows (sweep)
        std::vector<const Json*> face_ops;
        std::vector<std::pair<int,const Json*>> boxes;
        for (const auto& op : ops.a) {
            if (op.kind != Json::list || op.a.empty() || op.a[0].kind != Json::text) return nullptr;
            const auto& name = op.a[0].s;
            int b = name == "base" ? 0 : name == "add" ? 1 : name == "subtract" ? 2 : name == "intersect" ? 3 : -1;
            if (b >= 0) {
                if (edges || !face_ops.empty()) return nullptr;   // shape after an operation: another route
                const auto& p = op.a.at(1);
                if (p.kind != Json::list || p.a.empty()) return nullptr;
                const auto& kind = p.a[0].s;
                auto opas = [&](const Json& c) {
                    if (c.kind != Json::list || c.a.size() != 3) throw NotApplicable{};
                    if (number(c.a[0]).sign() || number(c.a[1]).sign()) throw NotApplicable{};
                    return number(c.a[2]);
                };
                Prim x{};
                if (kind == "cyl") {
                    if (p.a.size() != 5 || p.a[4].s != "z") return nullptr;
                    x.kind = Prim::cyl; x.t0 = opas(p.a[1]); x.r1 = number(p.a[2]); x.t1 = x.t0+number(p.a[3]);
                    rmax = compare(x.r1,rmax) > 0 ? x.r1 : rmax;
                } else if (kind == "cone") {
                    if (p.a.size() != 6 || p.a[5].s != "z") return nullptr;
                    x.kind = Prim::cone; x.t0 = opas(p.a[1]); x.r1 = number(p.a[2]); x.r2 = number(p.a[3]);
                    x.t1 = x.t0+number(p.a[4]);
                    for (auto& r : {x.r1,x.r2}) if (compare(r,rmax) > 0) rmax = r;
                } else if (kind == "sphere") {
                    if (p.a.size() != 3) return nullptr;
                    x.kind = Prim::sphere; x.c = opas(p.a[1]); x.R = number(p.a[2]);
                    rmax = compare(x.R,rmax) > 0 ? x.R : rmax;
                } else if (kind == "torus") {
                    if (p.a.size() != 6) return nullptr;
                    if (number(p.a[4]).sign() || compare(number(p.a[5]),Q(360))) return nullptr;
                    x.kind = Prim::torus; x.c = opas(p.a[1]); x.R = number(p.a[2]); x.r1 = number(p.a[3]);
                    if (x.R.sign() < 0 || x.r1.sign() <= 0) return nullptr;
                    x.t0 = x.c-x.r1; x.t1 = x.c+x.r1;
                    if (compare(x.R+x.r1,rmax) > 0) rmax = x.R+x.r1;
                    torus = true;
                    if (compare(x.R,x.r1) < 0) pivot = true;   // spindle torus (R < r)
                } else if (kind == "sweep") {
                    // ["sweep", {"profile": [loop, ...], "path": ["arc", [0,0,c], [0,0,±1], degrees]}] loop:
                    // ["circle", [x,y,z], radius] or ["polygon", [[x,y,z], ...]]; the first is the outer loop.
                    // The profile lies in a half-plane through the z axis; the path is an arc about that axis:
                    // a partial revolution of the profile.
                    if (b != 0 || p.a.size() != 2 || p.a[1].kind != Json::object) return nullptr;
                    const Json* pr = p.a[1].field("profile");
                    const Json* pd = p.a[1].field("path");
                    if (!pr || !pd || pr->kind != Json::list || pr->a.empty()) return nullptr;
                    if (pd->a.size() != 4 || pd->a[0].s != "arc") return nullptr;
                    for (int i = 0; i < 2; ++i) if (number(pd->a[1].a.at(i)).sign() || number(pd->a[2].a.at(i)).sign()) return nullptr;
                    const Q zc = number(pd->a[1].a.at(2)), az = number(pd->a[2].a.at(2));
                    if (zc.sign() || (compare(az,Q(1)) && compare(az,Q(-1)))) return nullptr;
                    const Q gr = number(pd->a[3]);
                    if (gr.sign() <= 0 || compare(gr,Q(360)) > 0) return nullptr;
                    // half-plane: axis 0 = +x, 1 = +y, 2 = -x, 3 = -y
                    int hv = -1;
                    const bool full = !compare(gr,Q(360));
                    auto rz = [&](const Json& q) -> std::pair<Q,Q> {
                        if (q.a.size() != 3) throw NotApplicable{};
                        const Q x = number(q.a[0]), y = number(q.a[1]);
                        if (full && !y.sign()) {
                            // full revolution of a profile in the xz plane: r = x with sign, the csg clips the
                            // part with r < 0 (the half-plane x >= 0 revolves)
                            hv = 0;
                            if (compare(x,rmax) > 0) rmax = x;
                            return {x,number(q.a[2])};
                        }
                        int h = -1; Q r;
                        if (!y.sign() && x.sign() > 0) { h = 0; r = x; }
                        else if (!x.sign() && y.sign() > 0) { h = 1; r = y; }
                        else if (!y.sign() && x.sign() < 0) { h = 2; r = Q(0) - x; }
                        else if (!x.sign() && y.sign() < 0) { h = 3; r = Q(0) - y; }
                        else if (!x.sign() && !y.sign()) throw NotApplicable{};   // on the axis: not this route
                        else throw NotApplicable{};
                        if (hv >= 0 && h != hv) throw NotApplicable{};
                        hv = h;
                        if (compare(r,rmax) > 0) rmax = r;
                        return {r,number(q.a[2])};
                    };
                    x.kind = Prim::sweep;
                    for (const auto& l : pr->a) {
                        if (l.kind != Json::list || l.a.size() < 2) return nullptr;
                        Prim::Loop loop;
                        if (l.a[0].s == "circle") {
                            if (l.a.size() != 3) return nullptr;
                            loop.circle = true;
                            loop.pt.push_back(rz(l.a[1]));
                            loop.R = number(l.a[2]);
                            if (loop.R.sign() <= 0 || (!full && compare(loop.R,loop.pt[0].first) >= 0)) return nullptr;
                            if (compare(loop.pt[0].first + loop.R,rmax) > 0) rmax = loop.pt[0].first + loop.R;
                        } else if (l.a[0].s == "polygon") {
                            for (const auto& q : l.a[1].a) loop.pt.push_back(rz(q));
                            if (loop.pt.size() < 3) return nullptr;
                        } else return nullptr;
                        x.loops.push_back(loop);
                    }
                    if (compare(gr,Q(360))) L->part = gr;
                    L->angle0 = hv*pi_d/2;
                    L->sense = az.sign();
                    torus = true;   // exact shape route
                    own = true;
                } else if (kind == "revolved") {
                    // profile of revolution (r, z) about the z axis through the origin
                    if (p.a.size() != 3 || p.a[1].kind != Json::list) return nullptr;
                    const auto& h = p.a[2];
                    if (h.kind != Json::list || h.a.size() != 3) return nullptr;
                    for (const auto& c : h.a) if (number(c).sign()) return nullptr;
                    x.kind = Prim::rev;
                    for (const auto& q : p.a[1].a) {
                        if (q.kind != Json::list || q.a.size() != 2) return nullptr;
                        Q r = number(q.a[0]), z = number(q.a[1]);
                        if (r.sign() < 0) return nullptr;
                        if (compare(r,rmax) > 0) rmax = r;
                        x.profile.push_back({r,z});
                    }
                    if (x.profile.size() < 3) return nullptr;
                    torus = true;   // exact shape route
                } else if (kind == "box") {
                    if (b == 0 || b == 1) return nullptr;
                    x.kind = Prim::glue;
                    boxes.push_back({int(prims.size()),&p});
                } else return nullptr;
                if (x.kind != Prim::glue && x.kind != Prim::rev && x.kind != Prim::sweep && (compare(x.t1,x.t0) < 0)) return nullptr;
                prims.push_back(x);
                feat.push_back(b);
                continue;
            }
            if (name == "offset" || name == "shell" || name == "thicken" || name == "draft" || name == "delete_faces" || name == "move_faces") {
                face_ops.push_back(&op);
                continue;
            }
            if (!face_ops.empty()) return nullptr;
            if (name != "chamfer" && name != "fillet") return nullptr;
            edges = true;
            const auto& sel = op.a.at(1);
            const auto* kind = sel.field("kind");
            const auto* list = sel.field("list");
            if (!kind || kind->s != "edges" || !list) return nullptr;
            Operation2 w;
            w.fillet = name == "fillet";
            for (const auto& r : list->a) {
                if (r.a.size() != 2) return nullptr;
                double x0 = dbl(r.a[0].a.at(0)), y0 = dbl(r.a[0].a.at(1)), z0 = dbl(r.a[0].a.at(2));
                double x1 = dbl(r.a[1].a.at(0)), y1 = dbl(r.a[1].a.at(1)), z1 = dbl(r.a[1].a.at(2));
                double s = std::max({1.,std::abs(x0),std::abs(x1),std::abs(z0)});
                if (std::abs(x0+x1) > 1e-9*s || std::abs(y0+y1) > 1e-9*s || std::abs(z0-z1) > 1e-9*s ||
                    std::abs(std::abs(x1-x0)-std::abs(y1-y0)) > 1e-9*s || std::abs(x1-x0) < 1e-9*s)
                    return nullptr;
                w.angles.push_back({std::abs(x1-x0)/2,z0});
            }
            const auto& par = op.a.at(2);
            if (par.kind == Json::number) { w.d1 = w.d2 = number(par); }
            else if (par.kind == Json::object && !w.fillet) {
                auto face = par.field("face");
                if (face) {
                    double px = dbl(face->a.at(0)), py = dbl(face->a.at(1)), pz = dbl(face->a.at(2));
                    w.face = std::pair<double,double>{dmath::hypot(px,py),pz};
                }
                if (auto a = par.field("distances")) { w.d1 = number(a->a.at(0)); w.d2 = number(a->a.at(1)); }
                else if (auto e = par.field("distance")) {
                    w.d1 = w.d2 = number(*e);
                    auto h = par.field("angle");
                    if (!h || !face) return nullptr;
                    w.angle = number(*h);
                    if (compare(*w.angle,Q(0)) <= 0 || compare(*w.angle,Q(180)) >= 0) refuse("angle outside (0, 180)");
                } else return nullptr;
            } else return nullptr;
            if (w.d1.sign() <= 0 || w.d2.sign() <= 0) refuse("distance or radius not positive");
            L->operations.push_back(w);
        }
        // Without an operation other routes take over, except for the spindle torus (STEP).
        const bool face_op = !face_ops.empty();
        if ((!edges && !face_op && !pivot && !own) || prims.empty() || feat.front() != 0) return nullptr;
        // Boxes must span the whole solid transversely: then they are slabs.
        for (auto [i,p] : boxes) {
            auto h = p->a.at(1), m = p->a.at(2);
            Q x0 = number(h.a.at(0)), y0 = number(h.a.at(1)), z0 = number(h.a.at(2));
            Q dx = number(m.a.at(0)), dy = number(m.a.at(1)), dz = number(m.a.at(2));
            if (compare(x0,-rmax) > 0 || compare(y0,-rmax) > 0 ||
                compare(x0+dx,rmax) < 0 || compare(y0+dy,rmax) < 0) return nullptr;
            prims[i].t0 = z0; prims[i].t1 = z0+dz; prims[i].r1 = rmax*Q(2)+Q(1);
        }
        L->tol = 1e-9*std::max(1.,rmax.value());
        L->rmax = rmax.value();
        if (torus) {
            vx::Region base;
            try { base = exact_shape(prims,feat); }
            catch (NotApplicable&) { throw; }
            catch (std::exception& e) { refuse(std::string("face operation: ")+e.what()); }
            if (base.empty()) refuse("empty solid");
            if (face_op || edges) face_operation(*L,face_ops,&base);
            else L->exact = std::make_shared<const vx::Region>(vx::for_measurement(base));
        } else {
            L->region = region(prims,feat);
            if (L->region.cycles.empty()) refuse("empty solid");
            if (face_op) face_operation(*L,face_ops,nullptr);
        }
        // Check that the operations succeed at a reasonable precision.
        for (std::size_t p = 96;; p *= 2) {
            try { (void)L->shape(p); break; }
            catch (Undecided&) { if (p >= 3072) refuse("decision undecided after 3072 bits"); }
        }
        return L;
    } catch (NotApplicable&) {
        return nullptr;
    }
}

namespace {
struct FlatPattern { G V, A, Mz, R3, RT2; std::size_t p; };
FlatPattern calc(const Solid& l) {
    for (std::size_t p = 96;; p *= 2) {
        try {
            const auto& c = l.shape(p);
            auto s = integrals(c);
            auto decided = [&](const G& x) {
                const auto& b = x.x.c[0];
                Z n = Z(1).shift(p);
                double lo = Q(b.l,n).value(), hi = Q(b.h,n).value();
                return lo == hi && std::signbit(lo) == std::signbit(hi);
            };
            if ((decided(s.V) && decided(s.A)) || p >= 3072) {
                if (!decided(s.V) || !decided(s.A)) refuse("rounding not decided after 3072 bits");
                return {s.V,s.A,s.Mz,s.R3,s.RT2,p};
            }
        } catch (Undecided&) {
            if (p >= 3072) refuse("decision undecided after 3072 bits");
        }
    }
}
// The interval form at the lowest precision that decides everything and at which every number is determined to
// 1e-15 of the profile size: the middle of a wider interval is not a well-rounded number. For a solid of 1e-4
// mm with sixteen-digit sizes (9.999999999999999e-05) 96 bits decide everything, but the end point of an arc,
// as the middle of its interval, was 1e-6 relative off the circle and the STEP measured 1.6e-6 too little.
const std::vector<std::vector<IS>>& doubles(const Solid& l) {
    for (std::size_t p = 96;; p *= 2) {
        try {
            const auto& v = l.shape(p);
            double size = 0;
            for (auto& cy : v) for (auto& s : cy) for (const G* g : {&s.p.r,&s.p.t,&s.q.r,&s.q.t})
                size = std::max(size,std::abs(value(*g)));
            bool narrow = true;
            for (auto& cy : v) for (auto& s : cy) {
                for (const G* g : {&s.p.r,&s.p.t,&s.q.r,&s.q.t}) narrow = narrow && width(*g) <= 1e-15*size;
                if (s.kind == IS::arc) for (const G* g : {&s.cr,&s.ct,&s.rho}) narrow = narrow && width(*g) <= 1e-15*size;
            }
            if (narrow) return v;
            if (p >= 3072) refuse("profile cannot be approximated accurately enough");
        }
        catch (Undecided&) { if (p >= 3072) refuse("decision undecided"); }
    }
}
}

namespace { double section_area(const Solid& l); }

Measurement measure(const Solid& l) {
    auto u = calc(l);
    P = u.p;
    Measurement m{};
    m.bits = u.p;
    m.volume = value(u.V);
    m.total_area = value(u.A);
    m.volume_error = width(u.V);
    m.area_error = width(u.A);
    G z = u.Mz/u.V;
    m.centroid = {0.,0.,value(z)};
    m.error_centroid = {0.,0.,width(z)};
    G Izz = u.R3;
    G Ixx = u.R3/make(2) + u.RT2 - u.V*z*z;
    m.inertia = {{{value(Ixx),0.,0.},{0.,value(Ixx),0.},{0.,0.,value(Izz)}}};
    m.error_inertia = {{{width(Ixx),0.,0.},{0.,width(Ixx),0.},{0.,0.,width(Izz)}}};
    const auto& c = doubles(l);
    for (auto& cy : c) for (auto& s : cy) {
        if (s.kind == IS::axis) continue;
        if (s.kind == IS::arc) (s.axis_mid ? m.faces_sphere : m.faces_torus) += 2;
        else if (exact_zero(s.q.t-s.p.t)) m.faces_face += 2;
        else if (exact_zero(s.q.r-s.p.r)) m.faces_cylinder += 2;
        else m.faces_cone += 2;
    }
    if (l.part.sign()) {
        // partial revolution over part degrees: the lateral proportionally, plus two end faces
        const double f = l.part.value()/360, A = section_area(l);
        m.volume *= f; m.volume_error *= f;
        m.total_area = m.total_area*f + 2*A;
        m.area_error = m.area_error*f + 1e-13*A;
        m.without_shape = true;
        m.faces_face += 2;
    }
    return m;
}

namespace {
// Profile in doubles.
struct DS {
    int kind;            // 0 line, 1 arc, 2 axis
    double r0, t0, r1, t1;
    double cr, ct, rho;
    bool ccw, axis_mid;
    int shape;             // 0 plane, 1 cylinder, 2 cone, 3 sphere, 4 torus
};
std::vector<std::vector<DS>> profile(const Solid& l) {
    const auto& c = doubles(l);
    std::vector<std::vector<DS>> out;
    for (auto& cy : c) {
        std::vector<DS> v;
        for (auto& s : cy) {
            DS d{};
            d.kind = s.kind == IS::line ? 0 : s.kind == IS::arc ? 1 : 2;
            d.r0 = value(s.p.r); d.t0 = value(s.p.t); d.r1 = value(s.q.r); d.t1 = value(s.q.t);
            if (exact_zero(s.p.r)) d.r0 = 0;
            if (exact_zero(s.q.r)) d.r1 = 0;
            if (d.kind == 1) {
                d.cr = value(s.cr); d.ct = value(s.ct); d.rho = value(s.rho); d.ccw = s.ccw;
                d.axis_mid = s.axis_mid;
                d.shape = s.axis_mid ? 3 : 4;
            } else if (d.kind == 0) {
                if (s.shape >= 0) d.shape = s.shape;
                else if (s.p.exact && s.q.exact)
                    d.shape = !compare(s.p.exact->t,s.q.exact->t) ? 0 : !compare(s.p.exact->r,s.q.exact->r) ? 1 : 2;
                else d.shape = exact_zero(s.q.t-s.p.t) ? 0 : exact_zero(s.q.r-s.p.r) ? 1 : 2;
            }
            v.push_back(d);
        }
        // Pieces shorter than the model tolerance merge, as in every CAD kernel. The measurement does use the
        // exact profile.
        for (bool away = true; away && v.size() > 2;) {
            away = false;
            for (std::size_t j = 0; j < v.size(); ++j) {
                const auto s = v[j];
                if (dmath::hypot(s.r1-s.r0,s.t1-s.t0) > l.tol) continue;
                auto& n = v[(j+1)%v.size()];
                n.r0 = s.r0; n.t0 = s.t0;
                v.erase(v.begin()+std::ptrdiff_t(j));
                away = true;
                break;
            }
        }
        out.push_back(std::move(v));
    }
    return out;
}
double angle_of(const DS& s, double r, double t) { return dmath::atan2(t-s.ct,r-s.cr); }
// Area of the section, Green: the sum of r dt along the edge (the region on the left).
double section_area(const Solid& l) {
    double A = 0;
    for (auto& cy : profile(l)) for (auto& s : cy) {
        if (s.kind == 2) continue;
        if (s.kind == 0) { A += (s.r0 + s.r1)/2*(s.t1 - s.t0); continue; }
        double a0 = angle_of(s,s.r0,s.t0), a1 = angle_of(s,s.r1,s.t1);
        if (s.ccw && a1 < a0) a1 += 2*pi_d;
        if (!s.ccw && a1 > a0) a1 -= 2*pi_d;
        A += s.cr*s.rho*(dmath::sin(a1) - dmath::sin(a0)) + s.rho*s.rho/2*((a1 - a0) + (dmath::sin(2*a1) - dmath::sin(2*a0))/2);
    }
    return std::abs(A);
}

// Triangles of a planar region with holes (loops in (r, t), outer loops counterclockwise, holes clockwise); the
// vertices numbered over all loops in sequence. Holes are attached to their outer loop with a bridge, then ear
// clipping.
std::vector<std::array<int,3>> triangulate(const std::vector<std::vector<std::pair<double,double>>>& loops) {
    std::vector<std::pair<double,double>> Pk;
    std::vector<std::vector<int>> id;
    for (auto& l : loops) {
        std::vector<int> v;
        for (auto& x : l) { v.push_back(int(Pk.size())); Pk.push_back(x); }
        id.push_back(v);
    }
    auto area = [&](const std::vector<int>& v) {
        double a = 0;
        for (std::size_t i = 0; i < v.size(); ++i) {
            auto& p = Pk[v[i]]; auto& q = Pk[v[(i+1)%v.size()]];
            a += p.first*q.second - q.first*p.second;
        }
        return a/2;
    };
    auto cross = [&](int a, int b, int c) {
        return (Pk[b].first-Pk[a].first)*(Pk[c].second-Pk[a].second) - (Pk[b].second-Pk[a].second)*(Pk[c].first-Pk[a].first);
    };
    auto inner_loop = [&](const std::vector<int>& v, std::pair<double,double> x) {
        bool in = false;
        for (std::size_t i = 0, j = v.size()-1; i < v.size(); j = i++) {
            auto& a = Pk[v[i]]; auto& b = Pk[v[j]];
            if ((a.second > x.second) != (b.second > x.second) &&
                x.first < (b.first-a.first)*(x.second-a.second)/(b.second-a.second) + a.first) in = !in;
        }
        return in;
    };
    auto cutting = [&](int a, int b, int c, int d) {   // open segments ab and cd really intersect
        if (a == c || a == d || b == c || b == d) return false;
        auto k1 = cross(a,b,c), k2 = cross(a,b,d), k3 = cross(c,d,a), k4 = cross(c,d,b);
        return ((k1 > 0) != (k2 > 0)) && ((k3 > 0) != (k4 > 0)) && k1 && k2 && k3 && k4;
    };
    std::vector<std::array<int,3>> out;
    std::vector<int> outer, holes;
    for (std::size_t i = 0; i < id.size(); ++i) (area(id[i]) > 0 ? outer : holes).push_back(int(i));
    for (int b : outer) {
        std::vector<int> v = id[std::size_t(b)];
        std::vector<int> mine;
        for (int g : holes) if (inner_loop(id[std::size_t(b)],Pk[id[std::size_t(g)][0]])) mine.push_back(g);
        std::stable_sort(mine.begin(),mine.end(),[&](int x, int y) {
            double mx = -1e300, my = -1e300;
            for (int i : id[std::size_t(x)]) mx = std::max(mx,Pk[i].first);
            for (int i : id[std::size_t(y)]) my = std::max(my,Pk[i].first);
            return mx > my;
        });
        for (std::size_t gi = 0; gi < mine.size(); ++gi) {
            const auto& h = id[std::size_t(mine[gi])];
            std::size_t hi = 0;
            for (std::size_t i = 1; i < h.size(); ++i) if (Pk[h[i]].first > Pk[h[hi]].first) hi = i;
            const int H = h[hi];
            std::vector<std::size_t> follow(v.size());
            for (std::size_t i = 0; i < v.size(); ++i) follow[i] = i;
            auto d2 = [&](int a) { double dr = Pk[a].first-Pk[H].first, dt = Pk[a].second-Pk[H].second; return dr*dr+dt*dt; };
            std::stable_sort(follow.begin(),follow.end(),[&](std::size_t x, std::size_t y) { return d2(v[x]) < d2(v[y]); });
            std::size_t choice = v.size();
            for (std::size_t c : follow) {
                const int V = v[c];
                bool freeform = true;
                for (std::size_t i = 0; i < v.size() && freeform; ++i) if (cutting(H,V,v[i],v[(i+1)%v.size()])) freeform = false;
                for (std::size_t k = gi; k < mine.size() && freeform; ++k) {
                    const auto& g = id[std::size_t(mine[k])];
                    for (std::size_t i = 0; i < g.size() && freeform; ++i) if (cutting(H,V,g[i],g[(i+1)%g.size()])) freeform = false;
                }
                if (freeform) { choice = c; break; }
            }
            if (choice == v.size()) throw Unsupported("STL: no bridge to a hole");
            std::vector<int> n(v.begin(),v.begin()+std::ptrdiff_t(choice)+1);
            for (std::size_t i = 0; i <= h.size(); ++i) n.push_back(h[(hi+i)%h.size()]);
            n.insert(n.end(),v.begin()+std::ptrdiff_t(choice),v.end());
            v = n;
        }
        // ears
        std::size_t guard = 0;
        while (v.size() > 3) {
            if (++guard > 100000) throw Unsupported("STL: triangles of an end face");
            bool found = false;
            for (std::size_t i = 0; i < v.size() && !found; ++i) {
                const int a = v[(i+v.size()-1)%v.size()], c = v[i], d = v[(i+1)%v.size()];
                const double k = cross(a,c,d);
                if (k <= 0) continue;
                bool empty = true;
                for (int x : v) {
                    if (x == a || x == c || x == d) continue;
                    if (Pk[x] == Pk[a] || Pk[x] == Pk[c] || Pk[x] == Pk[d]) continue;
                    if (cross(a,c,x) >= 0 && cross(c,d,x) >= 0 && cross(d,a,x) >= 0) { empty = false; break; }
                }
                if (!empty) continue;
                out.push_back({a,c,d});
                v.erase(v.begin()+std::ptrdiff_t(i));
                found = true;
            }
            if (!found) throw Unsupported("STL: no ear in an end face");
        }
        if (cross(v[0],v[1],v[2]) > 0) out.push_back({v[0],v[1],v[2]});
    }
    return out;
}

// Points along an arc (without start and end).
std::vector<std::pair<double,double>> between(const DS& s, int n) {
    std::vector<std::pair<double,double>> v;
    double a0 = angle_of(s,s.r0,s.t0), a1 = angle_of(s,s.r1,s.t1);
    if (s.ccw && a1 < a0) a1 += 2*pi_d;
    if (!s.ccw && a1 > a0) a1 -= 2*pi_d;
    for (int k = 1; k < n; ++k) {
        double a = a0+(a1-a0)*k/n;
        double r = s.cr+s.rho*dmath::cos(a);
        v.push_back({r < 0 ? 0. : r,s.ct+s.rho*dmath::sin(a)});
    }
    return v;
}
}

void write_stl(const Solid& l, const std::string& path, double volume) {
    auto pr = profile(l);
    // Same density as the revolutions of the main kernel (fine mesh).
    const int N = 8*int(std::clamp(std::ceil(pi_d*std::sqrt(l.rmax/1.6)/8),6.,32.));
    Mesh mesh;
    const bool part = l.part.sign() != 0;
    const double phi = part ? l.part.value()*pi_d/180 : 2*pi_d;
    const int NS = part ? std::max(8,int(std::ceil(N*phi/(2*pi_d)))) : N;   // cells around the axis
    const int K = part ? NS + 1 : N;                                         // points per ring
    auto ring = [&](double r, double t) {
        int begin = int(mesh.samples.size());
        if (r <= 0) {
            if (part) throw Unsupported("STL: partial revolution against the axis");
            mesh.samples.push_back({0.,0.,t*1000}); return std::pair<int,bool>{begin,true};
        }
        for (int k = 0; k < K; ++k) {
            double a = part ? l.angle0 + l.sense*phi*k/NS : 2*pi_d*k/N;
            mesh.samples.push_back({r*dmath::cos(a)*1000,r*dmath::sin(a)*1000,t*1000});
        }
        return std::pair<int,bool>{begin,false};
    };
    auto triangle = [&](Id a, Id b, Id c) {
        if (l.sense < 0) mesh.triangles.push_back({a,c,b});
        else mesh.triangles.push_back({a,b,c});
    };
    std::vector<std::vector<std::pair<double,double>>> cap_loops;
    std::vector<std::vector<int>> cap_rings;
    for (auto& cy : pr) {
        // profile points in order; one ring per point
        std::vector<std::pair<double,double>> pt;
        std::vector<bool> seam;   // the previous piece is an axis piece
        for (auto& s : cy) {
            if (s.kind == 2) { pt.push_back({s.r0,s.t0}); seam.push_back(true); continue; }
            pt.push_back({s.r0,s.t0}); seam.push_back(false);
            if (s.kind == 1) {
                double a0 = angle_of(s,s.r0,s.t0), a1 = angle_of(s,s.r1,s.t1);
                double da = std::abs(a1-a0);
                if (da > pi_d) da = 2*pi_d-da;
                int n = std::max(8,int(std::ceil(da/(2*pi_d/N))));
                for (auto& p : between(s,n)) { pt.push_back(p); seam.push_back(false); }
            }
        }
        std::vector<std::pair<int,bool>> rings;
        for (auto& [r,t] : pt) rings.push_back(ring(r,t));
        const int M = int(pt.size());
        for (int i = 0; i < M; ++i) {
            if (seam[i]) continue;   // along the axis
            auto [a,pa] = rings[i];
            auto [b,pb] = rings[(i+1)%M];
            if (pa && pb) continue;
            for (int k = 0; k < NS; ++k) {
                int k1 = part ? k+1 : (k+1)%N;
                Id A0 = Id(pa ? a : a+k), A1 = Id(pa ? a : a+k1);
                Id B0 = Id(pb ? b : b+k), B1 = Id(pb ? b : b+k1);
                if (!pa) triangle(A0,A1,B1);
                if (!pb) triangle(A0,B1,B0);
            }
        }
        if (part) {
            cap_loops.push_back(pt);
            std::vector<int> rg;
            for (auto& [a,pa] : rings) rg.push_back(a);
            cap_rings.push_back(rg);
        }
    }
    if (part) {
        // end faces: the same triangles in the start and the end face, with opposite orientation
        std::vector<int> nr;
        for (auto& rg : cap_rings) nr.insert(nr.end(),rg.begin(),rg.end());
        for (auto& [a,b,c] : triangulate(cap_loops)) {
            triangle(Id(nr[std::size_t(a)]),Id(nr[std::size_t(b)]),Id(nr[std::size_t(c)]));
            triangle(Id(nr[std::size_t(a)]+NS),Id(nr[std::size_t(c)]+NS),Id(nr[std::size_t(b)]+NS));
        }
    }
    ::wkern::write_stl(mesh,path,volume);
}

void write_step(const Solid& l, const std::string& path) {
    if (l.part.sign()) throw Unsupported("STEP: partial revolution not yet");
    auto pr = profile(l);
    std::string data;
    int ordinal = 0;
    auto set = [&](const std::string& s) {
        std::string id = "#"+std::to_string(++ordinal);
        data += id+"="+s+";\n";
        return id;
    };
    auto number = [](double x) {
        if (x == 0) return std::string("0.");
        char b[48];
        std::snprintf(b,sizeof b,"%.17G",x);
        std::string s(b);
        if (s.find('.') == std::string::npos) {
            auto e = s.find('E');
            s.insert(e == std::string::npos ? s.size() : e,".");
        }
        return s;
    };
    auto point = [&](double x, double y, double z) {
        return set("CARTESIAN_POINT('',("+number(x)+","+number(y)+","+number(z)+"))");
    };
    auto direction = [&](double x, double y, double z) {
        double n = std::sqrt(x*x+y*y+z*z);
        return set("DIRECTION('',("+number(x/n)+","+number(y/n)+","+number(z/n)+"))");
    };
    auto base = [&](double x, double y, double z, double ax, double ay, double az, double rx, double ry, double rz) {
        return set("AXIS2_PLACEMENT_3D(''," + point(x,y,z) + "," + direction(ax,ay,az) + "," + direction(rx,ry,rz) + ")");
    };
    set("APPLICATION_CONTEXT('automotive design')");
    set("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#1)");
    set("PRODUCT_CONTEXT('',#1,'mechanical')");
    set("PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design')");
    set("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
    set("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
    set("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())");
    set("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-9),#5,'distance_accuracy_value','')");
    set("(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#8)) "
        "GLOBAL_UNIT_ASSIGNED_CONTEXT((#5,#6,#7)) REPRESENTATION_CONTEXT('','3D'))");
    set("PRODUCT('" KERNEL_NAME "','" KERNEL_NAME "','',(#3))");
    set("PRODUCT_DEFINITION_FORMATION('','',#10)");
    set("PRODUCT_DEFINITION('design','',#11,#4)");
    set("PRODUCT_DEFINITION_SHAPE('','',#12)");
    set("PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#10))");

    // On the axis every loop falls apart into shells: a series of pieces between two axis pieces revolves into
    // a closed surface with two poles; a loop without an axis piece into a toroidal surface. faces: (loop,
    // surface, sense) with the normal out of the material; a cavity gets them reversed only when written
    struct Shell { std::vector<std::tuple<std::string,std::string,bool>> faces; std::vector<std::pair<double,double>> polygon; double mr = 0, mt = 0; };
    std::vector<Shell> shells;
    auto oe = [&](const std::string& e, bool sense) { return set("ORIENTED_EDGE('',*,*," + e + "," + (sense ? ".T." : ".F.") + ")"); };
    for (const auto& cy : pr) {
    const int n = int(cy.size());
    int first = 0;
    for (int j = 0; j < n; ++j) if (cy[j].kind == 2) { first = (j+1) % n; break; }
    const int base_shell = int(shells.size());
    std::vector<int> shell_of(n,-1);
    {
        int nr = -1;
        for (int k = 0; k < n; ++k) {
            const int j = (first + k) % n;
            if (cy[j].kind == 2) continue;
            if (nr < 0 || cy[(j+n-1) % n].kind == 2) { ++nr; shells.emplace_back(); }
            shell_of[j] = base_shell + nr;
            auto& sch = shells.back();
            if (sch.polygon.empty()) sch.polygon.push_back({cy[j].r0,cy[j].t0});
            if (cy[j].kind == 1) for (auto& x : between(cy[j],8)) sch.polygon.push_back(x);
            sch.polygon.push_back({cy[j].r1,cy[j].t1});
            if (sch.polygon.size() == 2 || (sch.mr == 0 && sch.mt == 0)) {
                if (cy[j].kind == 1) { auto m = between(cy[j],2); sch.mr = m[0].first; sch.mt = m[0].second; }
                else { sch.mr = (cy[j].r0+cy[j].r1)/2; sch.mt = (cy[j].t0+cy[j].t1)/2; }
            }
        }
    }
    // nodes: per profile point i (start of piece i) two vertices or one pole
    std::vector<std::array<std::string,2>> node(n);
    std::vector<double> kr(n), kt(n);
    for (int i = 0; i < n; ++i) {
        kr[i] = cy[i].r0; kt[i] = cy[i].t0;
        if (kr[i] <= 0) {
            auto v = set("VERTEX_POINT(''," + point(0,0,kt[i]) + ")");
            node[i] = {v,v};
        } else {
            node[i][0] = set("VERTEX_POINT(''," + point(kr[i],0,kt[i]) + ")");
            node[i][1] = set("VERTEX_POINT(''," + point(-kr[i],0,kt[i]) + ")");
        }
    }
    // half circles per node
    std::vector<std::array<std::string,2>> circle(n);
    for (int i = 0; i < n; ++i) {
        if (kr[i] <= 0) continue;
        auto c = set("CIRCLE(''," + base(0,0,kt[i],0,0,1,1,0,0) + "," + number(kr[i]) + ")");
        circle[i][0] = set("EDGE_CURVE(''," + node[i][0] + "," + node[i][1] + "," + c + ",.T.)");
        circle[i][1] = set("EDGE_CURVE(''," + node[i][1] + "," + node[i][0] + "," + c + ",.T.)");
    }
    for (int j = 0; j < n; ++j) {
        const auto& s = cy[j];
        if (s.kind == 2) continue;
        auto& faces = shells[shell_of[j]].faces;
        const int i0 = j, i1 = (j+1)%n;
        // A whole sphere (an arc from axis to axis, the center on the axis): one face bounded by a vertex loop
        // in a pole, as OCCT writes a sphere. In two half faces with the meridians as edges, the brep-bench
        // meter measured a cavity of 5e-6 mm in a solid of 5 mm as a face without area.
        if (s.kind == 1 && s.shape == 3 && kr[i0] <= 0 && kr[i1] <= 0) {
            auto m = between(s,2);
            const double mr = m[0].first, mt = m[0].second;
            const double tr = s.ccw ? -(mt-s.ct) : (mt-s.ct), tt = s.ccw ? (mr-s.cr) : -(mr-s.cr);
            const double nr = tt, nt = -tr;
            auto surface = set("SPHERICAL_SURFACE(''," + base(0,0,s.ct,0,0,1,1,0,0) + "," + number(s.rho) + ")");
            faces.emplace_back(set("VERTEX_LOOP(''," + node[i0][0] + ")"),surface,(mr-s.cr)*nr + (mt-s.ct)*nt > 0);
            continue;
        }
        // meridian edges at theta = 0 (h=0) and theta = pi (h=1)
        std::array<std::string,2> mer;
        for (int h = 0; h < 2; ++h) {
            double sx = h ? -1 : 1;
            std::string curve;
            bool sense = true;
            if (s.kind == 0) {
                auto v = set("VECTOR(''," + direction(sx*(s.r1-s.r0),0,s.t1-s.t0) + ",1.)");
                curve = set("LINE(''," + point(sx*s.r0,0,s.t0) + "," + v + ")");
            } else {
                auto b = h ? base(-s.cr,0,s.ct,0,1,0,-1,0,0) : base(s.cr,0,s.ct,0,-1,0,1,0,0);
                curve = set("CIRCLE(''," + b + "," + number(s.rho) + ")");
                sense = s.ccw;
            }
            mer[h] = set("EDGE_CURVE(''," + node[i0][h] + "," + node[i1][h] + "," + curve + "," + (sense ? ".T." : ".F.") + ")");
        }
        // surface and material sense
        std::string surface;
        bool same = true;
        double nr = s.t1-s.t0, nt = -(s.r1-s.r0);    // outward normal at a line
        if (s.kind == 1) {
            // outward normal in the middle of the arc
            auto m = between(s,2);
            double mr = m[0].first, mt = m[0].second;
            double tr = s.ccw ? -(mt-s.ct) : (mt-s.ct), tt = s.ccw ? (mr-s.cr) : -(mr-s.cr);
            nr = tt; nt = -tr;
            if (s.shape == 3) {
                surface = set("SPHERICAL_SURFACE(''," + base(0,0,s.ct,0,0,1,1,0,0) + "," + number(s.rho) + ")");
                same = (mr-s.cr)*nr + (mt-s.ct)*nt > 0;
            } else {
                // Horn or spindle torus: the profile keeps only r >= 0, so the part off the axis (the apple).
                if (s.cr <= s.rho)
                    surface = set("DEGENERATE_TOROIDAL_SURFACE(''," + base(0,0,s.ct,0,0,1,1,0,0) + "," + number(s.cr) + "," + number(s.rho) + ",.T.)");
                else
                    surface = set("TOROIDAL_SURFACE(''," + base(0,0,s.ct,0,0,1,1,0,0) + "," + number(s.cr) + "," + number(s.rho) + ")");
                same = (mr-s.cr)*nr + (mt-s.ct)*nt > 0;
            }
        } else if (s.shape == 0) {
            surface = set("PLANE(''," + base(0,0,s.t0,0,0,1,1,0,0) + ")");
            same = nt > 0;
        } else if (s.shape == 1) {
            surface = set("CYLINDRICAL_SURFACE(''," + base(0,0,s.t0,0,0,1,1,0,0) + "," + number(s.r0) + ")");
            same = nr > 0;
        } else {
            double slope = (s.r1-s.r0)/(s.t1-s.t0);
            // A nearly flat cone (half apex angle within ~0.006° of 90°) is correct in STEP, but readers that
            // integrate over the lateral lose precision on it: then no STEP, the kernel's own exact measurement
            // is the answer.
            if (std::abs(slope) > 1e4) throw Unsupported("STEP: nearly flat cone");
            double az = slope > 0 ? 1 : -1;
            surface = set("CONICAL_SURFACE(''," + base(0,0,s.t0,0,0,az,1,0,0) + "," + number(s.r0) + "," +
                         number(dmath::atan(std::abs(slope))) + ")");
            same = nr > 0;
        }
        for (int h = 0; h < 2; ++h) {
            std::vector<std::string> loop;
            if (kr[i0] > 0) loop.push_back(oe(circle[i0][h],true));
            loop.push_back(oe(mer[1-h],true));
            if (kr[i1] > 0) loop.push_back(oe(circle[i1][h],false));
            loop.push_back(oe(mer[h],false));
            std::string row = "(";
            for (auto& e : loop) { if (row.size() > 1) row += ","; row += e; }
            row += ")";
            auto el = set("EDGE_LOOP(''," + row + ")");
            faces.emplace_back(el,surface,same);
        }
    }
    }
    // nesting in the meridian plane: even depth = outer shell, odd = cavity in the enclosing shell
    auto inner = [](const std::vector<std::pair<double,double>>& v, double r, double t) {
        bool in = false;
        for (std::size_t i = 0, j = v.size()-1; i < v.size(); j = i++) {
            const auto [ri,ti] = v[i];
            const auto [rj,tj] = v[j];
            if ((ti > t) != (tj > t) && r < ri + (t-ti)*(rj-ri)/(tj-ti)) in = !in;
        }
        return in;
    };
    const int m = int(shells.size());
    std::vector<int> depth(m,0), parent(m,-1);
    for (int a = 0; a < m; ++a)
        for (int b = 0; b < m; ++b)
            if (a != b && inner(shells[b].polygon,shells[a].mr,shells[a].mt)) {
                ++depth[a];
                if (parent[a] < 0 || inner(shells[parent[a]].polygon,shells[b].mr,shells[b].mt)) parent[a] = b;
            }
    // ISO 10303-42: the shell under ORIENTED_CLOSED_SHELL(.F.) is the cavity as an ordinary solid (normals out
    // of the cavity); .F. reverses them. So a cavity writes its faces reversed: loop and sense both.
    std::vector<std::string> ids(m);
    for (int a = 0; a < m; ++a) {
        const bool cavity = depth[a] % 2;
        std::string list = "(";
        for (auto& [el,surface,same] : shells[a].faces) {
            auto fb = set("FACE_OUTER_BOUND(''," + el + (cavity ? ",.F.)" : ",.T.)"));
            auto v = set("ADVANCED_FACE('',(" + fb + ")," + surface + "," + (same != cavity ? ".T." : ".F.") + ")");
            if (list.size() > 1) list += ",";
            list += v;
        }
        list += ")";
        ids[a] = set("CLOSED_SHELL(''," + list + ")");
    }
    std::string items;
    for (int a = 0; a < m; ++a) {
        if (depth[a] % 2) continue;
        std::string cavities;
        for (int b = 0; b < m; ++b)
            if (depth[b] % 2 && parent[b] == a) {
                if (!cavities.empty()) cavities += ",";
                cavities += set("ORIENTED_CLOSED_SHELL('',*," + ids[b] + ",.F.)");
            }
        const std::string fixed = cavities.empty() ? set("MANIFOLD_SOLID_BREP(''," + ids[a] + ")")
                                                : set("BREP_WITH_VOIDS(''," + ids[a] + ",(" + cavities + "))");
        items += "," + fixed;
    }
    auto b0 = base(0,0,0,0,0,1,1,0,0);
    auto rep = set("ADVANCED_BREP_SHAPE_REPRESENTATION('',(" + b0 + items + "),#9)");
    set("SHAPE_DEFINITION_REPRESENTATION(#13," + rep + ")");
    std::ofstream out(std::filesystem::u8path(path),std::ios::binary);
    out << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('B-rep'),'2;1');\n"
           "FILE_NAME('" KERNEL_NAME "','',(''),(''),'" KERNEL_NAME "','" KERNEL_NAME "','');\n"
           "FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n" << data << "ENDSEC;\nEND-ISO-10303-21;\n";
    out.close();
    if (!out) throw std::runtime_error("STEP file not written");
}


// =========================================================================== quadrics Solids of revolution
// about the z axis whose r² is, piecewise per height, a quadratic function of z: cylinder, cone, sphere,
// ellipsoid of revolution, paraboloid and hyperboloids, united or intersected. At height z the section is the
// disk r² <= F(z), F = max (add) or subtract (intersect) of the parts. Volume, centroid and inertia are polynomial
// integrals; the lateral is 2π∫√(F + F'²/4) dz in closed form. A closed ellipsoid of revolution may then grow
// or be hollowed (Steiner's formula).
struct Quadric {
    struct Part { Q a, b, c, z0, z1; };                     // r² <= a z² + b z + c on [z0, z1]
    std::vector<Part> parts;
    std::vector<int> feat;                                   // 0 base, 1 add, 3 intersect
    std::vector<Conic> pieces;
    int steiner = 0;                                        // +1 grow, -1 hollow (closed wall)
    double t = 0;
    double A2 = 0, C = 0, zc = 0;                           // ellipsoid: A² equatorial, C polar semi-axis
};

namespace {
double kw_value(double a, double b, double c, double z) { return (a*z + b)*z + c; }
// ∫ z^k from u to v
double power(int k, double u, double v) { return (dmath::pow(v,k+1) - dmath::pow(u,k+1))/(k+1); }
// ∫ √(p z² + q z + s) dz from u to v
double root_integral(double p, double q, double s, double u, double v) {
    auto Pz = [&](double z) { return std::max(0.,(p*z + q)*z + s); };
    const double scale = std::abs(p)*std::max(u*u,v*v) + std::abs(q)*std::max(std::abs(u),std::abs(v)) + std::abs(s);
    if (std::abs(p) <= 1e-15*std::max(1.,scale)) {
        if (std::abs(q) <= 1e-15*std::max(1.,scale)) return std::sqrt(std::max(0.,s))*(v - u);
        return 2/(3*q)*(dmath::pow(Pz(v),1.5) - dmath::pow(Pz(u),1.5));
    }
    const double D = 4*p*s - q*q;
    auto F = [&](double z) {
        const double w = 2*p*z + q, r = std::sqrt(Pz(z));
        double inv;
        if (p > 0) inv = dmath::log(std::abs(w + 2*std::sqrt(p)*r))/std::sqrt(p);
        else {
            const double k = std::sqrt(q*q - 4*p*s);
            inv = -dmath::asin(std::clamp(w/k,-1.,1.))/std::sqrt(-p);
        }
        return w*r/(4*p) + D/(8*p)*inv;
    };
    if (p > 0 && std::abs(D) <= 1e-14*std::max(1.,q*q)) {
        // perfect square (cone): √p |z + q/2p|
        const double z0 = -q/(2*p);
        auto G = [&](double z) { return (z - z0)*std::abs(z - z0)/2; };
        return std::sqrt(p)*(G(v) - G(u));
    }
    return F(v) - F(u);
}
} // namespace

std::shared_ptr<const Quadric> quadric(const Command& command) {
    const Json& ops = command.ops;
    if (ops.kind != Json::list || ops.a.empty()) return nullptr;
    auto k = std::make_shared<Quadric>();
    bool own = false;
    const Json* after = nullptr;
    for (const auto& op : ops.a) {
        if (op.kind != Json::list || op.a.empty()) return nullptr;
        const auto& name = op.a[0].s;
        if (name == "offset" || name == "shell") { if (after) return nullptr; after = &op; continue; }
        if (after) return nullptr;
        const int b = name == "base" ? 0 : name == "add" ? 1 : name == "intersect" ? 3 : -1;
        if (b < 0) return nullptr;
        if ((b == 0) != k->parts.empty()) return nullptr;
        const auto& p = op.a.at(1);
        if (p.kind != Json::list || p.a.empty()) return nullptr;
        const auto& kind = p.a[0].s;
        auto opas = [&](const Json& c) {
            if (c.kind != Json::list || c.a.size() != 3 || number(c.a[0]).sign() || number(c.a[1]).sign()) throw NotApplicable{};
            return number(c.a[2]);
        };
        Quadric::Part d;
        try {
            if (kind == "quadric") {
                // ["quadric", [k, a, b, c], z0, z1]: k (x² + y²) + a z² + b z + c <= 0 (k > 0), z0 <= z <= z1
                const auto& k4 = p.a.at(1);
                if (k4.a.size() != 4) return nullptr;
                const Q kr = number(k4.a[0]);
                if (kr.sign() <= 0) return nullptr;
                d = {Q(0) - number(k4.a[1])/kr,Q(0) - number(k4.a[2])/kr,Q(0) - number(k4.a[3])/kr,number(p.a.at(2)),number(p.a.at(3))};
                own = true;
            } else if (kind == "ruled_surface") {
                // ["ruled_surface", radius, z0, z1, degrees]: the lines from (r, θ, z0) to (r, θ + degrees, z1)
                const Q r = number(p.a.at(1)), z0 = number(p.a.at(2)), z1 = number(p.a.at(3)), g = number(p.a.at(4));
                Q cs;
                if (!g.sign()) cs = Q(1);
                else if (!compare(g,Q(60)) || !compare(g,Q(-60))) cs = Q(1)/Q(2);
                else if (!compare(g,Q(90)) || !compare(g,Q(-90))) cs = Q(0);
                else if (!compare(g,Q(120)) || !compare(g,Q(-120))) cs = Q(-1)/Q(2);
                else return nullptr;
                // r²(t) = r²(1 + 2(cs - 1)t + 2(1 - cs)t²), t = (z - z0)/h
                const Q h = z1 - z0, r2 = r*r, e = Q(2)*(Q(1) - cs);
                const Q A = r2*e/(h*h), B1 = Q(0) - r2*e/h;   // in t: r2(1 - e t + e t²)
                // t = (z - z0)/h: e t² - e t = e(z² - 2 z z0 + z0²)/h² - e(z - z0)/h
                d.a = A;
                d.b = Q(0) - Q(2)*A*z0 + B1;
                d.c = r2 + A*z0*z0 - B1*z0;
                d.z0 = z0; d.z1 = z1;
                own = true;
            } else if (kind == "cyl") {
                if (p.a.size() != 5 || p.a[4].s != "z") return nullptr;
                const Q z0 = opas(p.a[1]), r = number(p.a[2]), h = number(p.a[3]);
                d = {Q(0),Q(0),r*r,z0,z0 + h};
            } else if (kind == "cone") {
                if (p.a.size() != 6 || p.a[5].s != "z") return nullptr;
                const Q z0 = opas(p.a[1]), r0 = number(p.a[2]), r1 = number(p.a[3]), h = number(p.a[4]);
                const Q al = (r1 - r0)/h, be = r0 - al*z0;
                d = {al*al,Q(2)*al*be,be*be,z0,z0 + h};
            } else if (kind == "sphere") {
                if (p.a.size() != 3) return nullptr;
                const Q zc = opas(p.a[1]), R = number(p.a[2]);
                d = {Q(-1),Q(2)*zc,R*R - zc*zc,zc - R,zc + R};
            } else return nullptr;
        } catch (NotApplicable&) { return nullptr; }
        if (compare(d.z1,d.z0) <= 0) return nullptr;
        k->parts.push_back(d);
        k->feat.push_back(b);
    }
    if (!own) return nullptr;
    // breakpoints
    std::vector<double> z;
    auto roots = [&](double a, double b, double c, double lo, double hi) {
        if (std::abs(a) < 1e-300) { if (std::abs(b) > 1e-300) z.push_back(-c/b); }
        else {
            const double D = b*b - 4*a*c;
            if (D >= 0) {
                const double s = std::sqrt(D), q = -(b + (b >= 0 ? s : -s))/2;
                if (q != 0) z.push_back(c/q);
                z.push_back(q/a);
            }
        }
        (void)lo; (void)hi;
    };
    double zmin = 1e300, zmax = -1e300;
    for (const auto& d : k->parts) {
        z.push_back(d.z0.value()); z.push_back(d.z1.value());
        zmin = std::min(zmin,d.z0.value()); zmax = std::max(zmax,d.z1.value());
        roots(d.a.value(),d.b.value(),d.c.value(),0,0);
    }
    for (std::size_t i = 0; i < k->parts.size(); ++i) for (std::size_t j = i+1; j < k->parts.size(); ++j) {
        const auto& x = k->parts[i]; const auto& y = k->parts[j];
        roots((x.a - y.a).value(),(x.b - y.b).value(),(x.c - y.c).value(),0,0);
    }
    std::stable_sort(z.begin(),z.end());
    std::vector<double> zz;
    for (double x : z) if (x >= zmin && x <= zmax && (zz.empty() || x - zz.back() > 1e-12*std::max(1.,std::abs(x)))) zz.push_back(x);
    for (std::size_t i = 0; i + 1 < zz.size(); ++i) {
        const double u = zz[i], v = zz[i+1], m = (u + v)/2;
        double F = 0; int active = -1;
        for (std::size_t j = 0; j < k->parts.size(); ++j) {
            const auto& d = k->parts[j];
            double w = -1;
            if (m >= d.z0.value() && m <= d.z1.value()) w = kw_value(d.a.value(),d.b.value(),d.c.value(),m);
            if (j == 0) { F = w; active = 0; continue; }
            if (k->feat[j] == 1 ? w > F : w < F) { F = w; active = int(j); }
        }
        if (F <= 0 || active < 0) continue;
        const auto& d = k->parts[std::size_t(active)];
        const double a = d.a.value(), b = d.b.value(), c = d.c.value();
        if (!k->pieces.empty() && k->pieces.back().v == u && k->pieces.back().a == a && k->pieces.back().b == b && k->pieces.back().c == c)
            k->pieces.back().v = v;
        else k->pieces.push_back({u,v,a,b,c});
    }
    if (k->pieces.empty()) refuse("empty solid");
    if (after) {
        // only a closed ellipsoid of revolution (convex and smooth)
        if (k->parts.size() != 1) refuse("grow or hollow: only a single ellipsoid");
        const auto& d = k->parts[0];
        if (d.a.sign() >= 0) refuse("grow or hollow: only an ellipsoid");
        const Q zc = Q(0) - d.b/(Q(2)*d.a);
        const Q A2 = (d.a*zc + d.b)*zc + d.c, C2 = Q(0) - A2/d.a;
        if (A2.sign() <= 0) refuse("ellipsoid without size");
        // the poles must be the ends: Q(z0) = Q(z1) = 0
        auto Qz = [&](const Q& x) { return (d.a*x + d.b)*x + d.c; };
        if (Qz(d.z0).sign() || Qz(d.z1).sign()) refuse("grow or hollow: ellipsoid not closed");
        k->A2 = A2.value(); k->C = std::sqrt(C2.value()); k->zc = zc.value();
        const auto& o = *after;
        if (o.a[0].s == "offset") {
            const Q t = number(o.a.at(1));
            if (t.sign() <= 0) refuse("shrinking an ellipsoid not yet");
            if (o.a.size() > 2 && o.a[2].kind == Json::object && o.a[2].field("join") && o.a[2].field("join")->s != "arc")
                refuse("offset without arc connection");
            k->steiner = 1; k->t = t.value();
        } else {
            const auto* pt = o.a.at(1).field("points");
            if (!pt || !pt->a.empty()) refuse("hollow with an opening not yet");
            const Q t = number(o.a.at(2));
            if (t.sign() <= 0) refuse("wall thickness not positive");
            if (o.a.size() > 3 && o.a[3].kind == Json::object && o.a[3].field("side") && o.a[3].field("side")->s != "inside")
                refuse("hollow outward not yet");
            // the inner wall is smooth as long as t is smaller than the smallest radius of curvature min(C²/A,
            // A²/C)
            const double A = std::sqrt(k->A2), Cc = k->C, rho = std::min(Cc*Cc/A,A*A/Cc);
            if (!(t.value() < rho*(1 - 1e-9))) refuse("wall thicker than the smallest radius of curvature");
            k->steiner = -1; k->t = t.value();
        }
    }
    return k;
}

std::vector<Conic> profile_quadric(std::string_view operations) {
    try {
        const auto k = quadric(Command{Reader{operations}.value()});
        if (k && !k->steiner) return k->pieces;
    } catch (NotApplicable&) {}
    refuse("no meridian of quadric pieces for this sequence of operations");
}

Measurement measure(const Quadric& k) {
    Measurement m{};
    double V = 0, Mz = 0, I2 = 0, Iz2 = 0, S = 0;
    double previous_F = 0, previous_v = -1e300;
    for (const auto& s : k.pieces) {
        const double a = s.a, b = s.b, c = s.c, u = s.u, v = s.v;
        V += a*power(2,u,v) + b*power(1,u,v) + c*power(0,u,v);
        Mz += a*power(3,u,v) + b*power(2,u,v) + c*power(1,u,v);
        I2 += a*a*power(4,u,v) + 2*a*b*power(3,u,v) + (b*b + 2*a*c)*power(2,u,v) + 2*b*c*power(1,u,v) + c*c*power(0,u,v);
        Iz2 += a*power(4,u,v) + b*power(3,u,v) + c*power(2,u,v);
        S += 2*pi_d*root_integral(a*(1 + a),b*(1 + a),c + b*b/4,u,v);
        const double Fu = std::max(0.,kw_value(a,b,c,u));
        S += pi_d*std::abs((u == previous_v ? previous_F : 0.) - Fu);
        if (u != previous_v) S += pi_d*previous_F;
        previous_F = std::max(0.,kw_value(a,b,c,v)); previous_v = v;
    }
    S += pi_d*previous_F;
    V *= pi_d; Mz *= pi_d;
    if (k.steiner) {
        // Steiner: V(t) = V + S t + M t² + 4π t³/3 and S(t) = S + 2 M t + 4π t², M = ∫ H dA
        const double A2 = k.A2, A = std::sqrt(A2), C = k.C;
        double J;
        if (std::abs(A - C) <= 1e-15*A) J = 2/(C*C);
        else if (A > C) { const double q = std::sqrt(A2 - C*C); J = 2/(C*q)*dmath::atan(q/C); }
        else { const double q = std::sqrt(C*C - A2); J = dmath::log((C + q)/(C - q))/(C*q); }
        const double M = pi_d*(2*C + A2*C*J), t = k.t;
        if (k.steiner > 0) {
            m.volume = V + S*t + M*t*t + 4*pi_d*t*t*t/3;
            m.total_area = S + 2*M*t + 4*pi_d*t*t;
        } else {
            const double Vb = V - S*t + M*t*t - 4*pi_d*t*t*t/3, Sb = S - 2*M*t + 4*pi_d*t*t;
            m.volume = V - Vb;
            m.total_area = S + Sb;
        }
        m.volume_error = 1e-12*m.volume; m.area_error = 1e-12*m.total_area;
        m.without_shape = true;
        m.faces_sphere = 1;
        return m;
    }
    m.volume = V; m.total_area = S;
    m.volume_error = 1e-13*V; m.area_error = 1e-12*S;
    const double z = Mz/V;
    const double Izz = pi_d/2*I2, Ixx = pi_d/4*I2 + pi_d*Iz2 - V*z*z;
    m.centroid = {0.,0.,z};
    m.inertia = {{{Ixx,0.,0.},{0.,Ixx,0.},{0.,0.,Izz}}};
    m.error_centroid = {0.,0.,1e-12*std::max(1.,std::abs(z))};
    m.error_inertia = {{{1e-12*Ixx,0.,0.},{0.,1e-12*Ixx,0.},{0.,0.,1e-12*Izz}}};
    m.faces_face = 2;
    return m;
}

void write_stl(const Quadric& k, const std::string& path, double volume) {
    // meridian chains from axis to axis; each point a ring of N points
    std::vector<std::vector<std::pair<double,double>>> chains;
    if (k.steiner) {
        const double A = std::sqrt(k.A2), C = k.C;
        const int n = 400;
        auto chain = [&](double t, bool reversed) {
            std::vector<std::pair<double,double>> v;
            for (int i = 0; i <= n; ++i) {
                const double th = -pi_d/2 + pi_d*i/n;
                const double r = A*dmath::cos(th), zz = C*dmath::sin(th);
                // outward normal: (r/A², z/C²) normalized
                double nr = dmath::cos(th)/A, nz = dmath::sin(th)/C;
                const double l = dmath::hypot(nr,nz); nr /= l; nz /= l;
                v.push_back({std::max(0.,r + t*nr),k.zc + zz + t*nz});
            }
            v.front().first = 0; v.back().first = 0;
            if (reversed) std::reverse(v.begin(),v.end());
            return v;
        };
        chains.push_back(chain(k.steiner > 0 ? k.t : 0.,false));
        if (k.steiner < 0) chains.push_back(chain(-k.t,true));
    } else {
        std::vector<std::pair<double,double>> v;
        double previous_v = -1e300;
        auto close = [&]() {
            if (v.empty()) return;
            if (v.back().first > 0) v.push_back({0.,v.back().second});
            chains.push_back(v); v.clear();
        };
        for (const auto& s : k.pieces) {
            if (s.u != previous_v) { close(); v.push_back({0.,s.u}); }
            const int n = 256;
            for (int i = 0; i <= n; ++i) {
                // denser near the ends (square-root behavior at r = 0)
                const double x = 0.5 - 0.5*dmath::cos(pi_d*i/n), zz = s.u + (s.v - s.u)*x;
                const double r = std::sqrt(std::max(0.,kw_value(s.a,s.b,s.c,zz)));
                if (r <= 0 && !v.empty() && v.back().first <= 0) { if (i == 0) continue; }
                if (r <= 0 && i > 0) { v.push_back({0.,zz}); chains.push_back(v); v.clear(); v.push_back({0.,zz}); continue; }
                v.push_back({r,zz});
            }
            previous_v = s.v;
        }
        close();
        // remove chains of a single axis point
        std::vector<std::vector<std::pair<double,double>>> good;
        for (auto& kt : chains) if (kt.size() >= 3) good.push_back(kt);
        chains = good;
    }
    double rmax = 0;
    for (auto& kt : chains) for (auto& p : kt) rmax = std::max(rmax,p.first);
    const int N = 8*int(std::clamp(std::ceil(pi_d*std::sqrt(rmax/1.6)/8),6.,32.));
    Mesh mesh;
    for (auto& kt : chains) {
        // kt runs from axis to axis with the material on the left in (r, z): upward along the outside
        std::vector<std::pair<int,bool>> rings;
        for (auto& [r,z] : kt) {
            const int begin = int(mesh.samples.size());
            if (r <= 0) { mesh.samples.push_back({0.,0.,z*1000}); rings.push_back({begin,true}); continue; }
            for (int i = 0; i < N; ++i) {
                const double a = 2*pi_d*i/N;
                mesh.samples.push_back({r*dmath::cos(a)*1000,r*dmath::sin(a)*1000,z*1000});
            }
            rings.push_back({begin,false});
        }
        for (std::size_t i = 0; i + 1 < rings.size(); ++i) {
            auto [a,pa] = rings[i];
            auto [b,pb] = rings[i+1];
            if (pa && pb) continue;
            for (int j = 0; j < N; ++j) {
                const int j1 = (j+1)%N;
                const Id A0 = Id(pa ? a : a+j), A1 = Id(pa ? a : a+j1), B0 = Id(pb ? b : b+j), B1 = Id(pb ? b : b+j1);
                // same sense as the revolutions above (material left of the chain)
                if (!pa) mesh.triangles.push_back({A0,A1,B1});
                if (!pb) mesh.triangles.push_back({A0,B1,B0});
            }
        }
    }
    ::wkern::write_stl(mesh,path,volume);
}


// =========================================================================== curved prism A planar region
// (ellipses, rectangles, paths with parabolas) extruded per layer along an axis, each loop at height z shifted
// by w(z) perpendicular to itself: fillets, chamfers and offsets of elliptical edges. Per loop Steiner holds:
// the region loses L w - T w²/2 and the loop has length L - T w (T = ∫κ ds = ±2π), as long as the loop does not
// shift toward its centers of curvature past its smallest radius of curvature. Volume and area are then
// one-dimensional integrals over the profile (w(t), z(t)), with Gauss-Legendre down to rounding. An ellipse
// that shrinks further (swallowtail) is clipped where the parallel curve intersects itself on the major axis.
struct CurvedPrism {
    struct Piece { int kind; double p[8]; };                // 0 line, 1 ellipse arc, 2 quadratic Bézier
    struct Loop {
        int kind = 0;                                      // 0 ellipse, 1 rectangle, 2 path
        double cx = 0, cy = 0, a = 0, b = 0;                // ellipse
        double x0 = 0, y0 = 0, x1 = 0, y1 = 0;              // rectangle
        std::vector<std::array<double,2>> path;              // path as polygon (finely sampled), counterclockwise
        double pathL = 0, pathA = 0;
        bool hole = false;
        std::vector<Piece> w;
        bool clip = false; double clip_phi = 0;             // clipped ellipse (constant w)
    };
    struct Layer { double z0, z1; std::vector<Loop> loops; };
    std::vector<Layer> layers;
    int axis = 2;
};

namespace {
const std::vector<std::pair<double,double>>& gl20() {
    static const auto knots = [] {
        std::vector<std::pair<double,double>> k;
        const int n = 20;
        for (int i = 1; i <= n; ++i) {
            double x = dmath::cos(pi_d*(i - 0.25)/(n + 0.5)), dp = 0;
            for (int it = 0; it < 100; ++it) {
                double p0 = 1, p1 = x;
                for (int j = 2; j <= n; ++j) { const double p2 = ((2*j - 1)*x*p1 - (j - 1)*p0)/j; p0 = p1; p1 = p2; }
                dp = n*(x*p1 - p0)/(x*x - 1);
                const double dx = p1/dp;
                x -= dx;
                if (std::abs(dx) < 1e-17) break;
            }
            k.push_back({x,2/((1 - x*x)*dp*dp)});
        }
        return k;
    }();
    return knots;
}
// ∫_0^1 f(t) dt, composite Gauss-Legendre
template <class F> double integrate(F f, int parts = 16) {
    double s = 0;
    for (int d = 0; d < parts; ++d) {
        const double a = double(d)/parts, h = 1.0/parts;
        for (auto [x,w] : gl20()) s += w*h/2*f(a + h*(x + 1)/2);
    }
    return s;
}
double ellipse_perimeter(double a, double b) {
    if (a < b) std::swap(a,b);
    double x = 1, y = b/a;
    const double m = 1 - y*y;
    double s = m/2, f = 0.5;
    for (int i = 0; i < 60; ++i) {
        const double c = (x - y)/2, xn = (x + y)/2;
        y = std::sqrt(x*y); x = xn; f *= 2; s += f*c*c;
        if (c < 1e-18) break;
    }
    return 4*a*(pi_d/(2*x))*(1 - s);
}
// profile point (w, z) and derivative at t in [0, 1]
void profile(const CurvedPrism::Piece& s, double t, double& w, double& z, double& dw, double& dz) {
    const double* p = s.p;
    if (s.kind == 0) { w = p[0] + t*(p[2] - p[0]); z = p[1] + t*(p[3] - p[1]); dw = p[2] - p[0]; dz = p[3] - p[1]; }
    else if (s.kind == 1) {
        const double th = p[4] + t*(p[5] - p[4]), d = p[5] - p[4];
        w = p[0] + p[2]*dmath::cos(th); z = p[1] + p[3]*dmath::sin(th);
        dw = -p[2]*dmath::sin(th)*d; dz = p[3]*dmath::cos(th)*d;
    } else {
        const double u = 1 - t;
        w = u*u*p[0] + 2*u*t*p[2] + t*t*p[4]; z = u*u*p[1] + 2*u*t*p[3] + t*t*p[5];
        dw = 2*(u*(p[2] - p[0]) + t*(p[4] - p[2])); dz = 2*(u*(p[3] - p[1]) + t*(p[5] - p[3]));
    }
}
// length, total curvature (outward), area (+ or − for hole)
struct LoopSize { double L, T, A; };
// clipped innermost parallel curve of an ellipse: point and speed at φ
std::array<double,4> ellipse_parallel(double a, double b, double d, double phi) {
    const double c = dmath::cos(phi), s = dmath::sin(phi), N = std::sqrt(b*b*c*c + a*a*s*s);
    const double x = c*(a - d*b/N), y = s*(b - d*a/N);
    // derivatives
    const double dN = (a*a - b*b)*s*c/N;
    const double dx = -s*(a - d*b/N) + c*(d*b*dN/(N*N));
    const double dy = c*(b - d*a/N) + s*(d*a*dN/(N*N));
    return {x,y,dx,dy};
}
} // namespace

std::shared_ptr<const CurvedPrism> curved_prism(const Command& command) {
    const Json& ops = command.ops;
    if (ops.kind != Json::list || ops.a.size() != 1) return nullptr;
    const auto& op = ops.a[0];
    if (op.kind != Json::list || op.a.size() != 2 || op.a[0].s != "curve_prism") return nullptr;
    const Json& o = op.a[1];
    auto k = std::make_shared<CurvedPrism>();
    auto d = [&](const Json& j) { return number(j).value(); };
    if (const auto* axis = o.field("axis")) k->axis = axis->s == "x" ? 0 : axis->s == "y" ? 1 : 2;
    const auto* layers = o.field("layers");
    if (!layers || layers->a.empty()) refuse("curved prism without layers");
    for (const auto& lj : layers->a) {
        CurvedPrism::Layer low;
        const auto* zj = lj.field("z");
        low.z0 = d(zj->a.at(0)); low.z1 = d(zj->a.at(1));
        if (!(low.z1 > low.z0)) refuse("layer without height");
        if (!k->layers.empty() && low.z0 != k->layers.back().z1) refuse("layers do not connect");
        for (const auto& uj : lj.field("loops")->a) {
            CurvedPrism::Loop loop;
            if (const auto* e = uj.field("ellipse")) {
                loop.kind = 0; loop.cx = d(e->a.at(0)); loop.cy = d(e->a.at(1)); loop.a = d(e->a.at(2)); loop.b = d(e->a.at(3));
                if (!(loop.a > 0 && loop.b > 0)) refuse("ellipse without semi-axes");
            } else if (const auto* r = uj.field("rectangle")) {
                loop.kind = 1; loop.x0 = d(r->a.at(0)); loop.y0 = d(r->a.at(1)); loop.x1 = d(r->a.at(2)); loop.y1 = d(r->a.at(3));
                if (!(loop.x1 > loop.x0 && loop.y1 > loop.y0)) refuse("rectangle without area");
            } else if (const auto* pj = uj.field("path")) {
                loop.kind = 2;
                std::array<double,2> prior{};
                bool first = true;
                for (const auto& q : pj->a) {
                    if (q.kind == Json::list && !q.a.empty() && q.a[0].kind == Json::text && q.a[0].s == "bezier") {
                        if (first) refuse("path starts with a Bézier");
                        const std::array<double,2> c{d(q.a.at(1).a.at(0)),d(q.a.at(1).a.at(1))}, eb{d(q.a.at(2).a.at(0)),d(q.a.at(2).a.at(1))};
                        const int n = 256;
                        for (int i = 1; i <= n; ++i) {
                            const double t = double(i)/n, u = 1 - t;
                            loop.path.push_back({u*u*prior[0] + 2*u*t*c[0] + t*t*eb[0],u*u*prior[1] + 2*u*t*c[1] + t*t*eb[1]});
                        }
                        // exact contributions: area (Green) and length of the Bézier
                        loop.pathA += integrate([&](double t) {
                            const double u = 1 - t;
                            const double x = u*u*prior[0] + 2*u*t*c[0] + t*t*eb[0], y = u*u*prior[1] + 2*u*t*c[1] + t*t*eb[1];
                            const double dx = 2*(u*(c[0] - prior[0]) + t*(eb[0] - c[0])), dy = 2*(u*(c[1] - prior[1]) + t*(eb[1] - c[1]));
                            return (x*dy - y*dx)/2; },1);
                        loop.pathL += integrate([&](double t) {
                            const double u = 1 - t;
                            const double dx = 2*(u*(c[0] - prior[0]) + t*(eb[0] - c[0])), dy = 2*(u*(c[1] - prior[1]) + t*(eb[1] - c[1]));
                            return dmath::hypot(dx,dy); });
                        prior = eb;
                    } else {
                        const std::array<double,2> p{d(q.a.at(0)),d(q.a.at(1))};
                        if (!first) { loop.pathA += (prior[0]*p[1] - prior[1]*p[0])/2; loop.pathL += dmath::hypot(p[0] - prior[0],p[1] - prior[1]); }
                        loop.path.push_back(p); prior = p; first = false;
                    }
                }
                // close
                const auto& p = loop.path.front();
                if (dmath::hypot(p[0] - prior[0],p[1] - prior[1]) > 1e-12) {
                    loop.pathA += (prior[0]*p[1] - prior[1]*p[0])/2; loop.pathL += dmath::hypot(p[0] - prior[0],p[1] - prior[1]);
                } else loop.path.pop_back();
                if (loop.pathA < 0) { std::reverse(loop.path.begin(),loop.path.end()); loop.pathA = -loop.pathA; }
                // only convex paths (the fan of the cap)
                for (std::size_t i = 0; i < loop.path.size(); ++i) {
                    const auto& A = loop.path[i]; const auto& B = loop.path[(i+1)%loop.path.size()]; const auto& C = loop.path[(i+2)%loop.path.size()];
                    if ((B[0] - A[0])*(C[1] - A[1]) - (B[1] - A[1])*(C[0] - A[0]) < -1e-12) refuse("path not convex");
                }
            } else refuse("unknown loop");
            if (const auto* g = uj.field("hole")) loop.hole = g->s == "yes";
            if (const auto* wj = uj.field("w")) {
                for (const auto& s : wj->a) {
                    CurvedPrism::Piece st{};
                    const auto& nm = s.a.at(0).s;
                    if (nm == "line") {
                        st.kind = 0;
                        st.p[0] = d(s.a.at(1).a.at(0)); st.p[1] = d(s.a.at(1).a.at(1)); st.p[2] = d(s.a.at(2).a.at(0)); st.p[3] = d(s.a.at(2).a.at(1));
                    } else if (nm == "ellipse") {
                        st.kind = 1;
                        st.p[0] = d(s.a.at(1).a.at(0)); st.p[1] = d(s.a.at(1).a.at(1)); st.p[2] = d(s.a.at(2)); st.p[3] = d(s.a.at(3));
                        st.p[4] = d(s.a.at(4))*pi_d/180; st.p[5] = d(s.a.at(5))*pi_d/180;
                    } else if (nm == "bezier") {
                        st.kind = 2;
                        for (int i = 0; i < 3; ++i) { st.p[2*i] = d(s.a.at(1+i).a.at(0)); st.p[2*i+1] = d(s.a.at(1+i).a.at(1)); }
                    } else refuse("unknown profile piece");
                    loop.w.push_back(st);
                }
            } else loop.w.push_back({0,{0,low.z0,0,low.z1}});
            // profile: covers [z0, z1] contiguously with rising z
            double w_, z_, dw_, dz_, vw = 0, vz = low.z0;
            for (std::size_t i = 0; i < loop.w.size(); ++i) {
                profile(loop.w[i],0,w_,z_,dw_,dz_);
                if (std::abs(z_ - vz) > 1e-9 || (i && std::abs(w_ - vw) > 1e-9)) refuse("profile does not connect");
                for (int j = 0; j <= 64; ++j) {
                    profile(loop.w[i],j/64.0,w_,z_,dw_,dz_);
                    if (dz_ < -1e-12) refuse("profile descends");
                }
                vw = w_; vz = z_;
            }
            if (std::abs(vz - low.z1) > 1e-9) refuse("profile does not reach the layer");
            if (loop.kind != 0) {
                for (const auto& st : loop.w) for (int j = 0; j <= 64; ++j) {
                    profile(st,j/64.0,w_,z_,dw_,dz_);
                    if (std::abs(w_) > 1e-15) refuse("only ellipses may shift");
                }
            } else {
                // shift along the own outward normal of the ellipse: e = -w (outside) or w (hole)
                double emin = 1e300, emax = -1e300;
                for (const auto& st : loop.w) for (int j = 0; j <= 256; ++j) {
                    profile(st,j/256.0,w_,z_,dw_,dz_);
                    const double e = loop.hole ? w_ : -w_;
                    emin = std::min(emin,e); emax = std::max(emax,e);
                }
                const double rho = std::min(loop.a,loop.b)*std::min(loop.a,loop.b)/std::max(loop.a,loop.b);
                if (-emin >= rho*(1 - 1e-9)) {
                    // swallowtail: only an outer ellipse with constant w, smaller than the semi-minor axis
                    const double dd = -emin;
                    if (loop.hole || emax - emin > 1e-12 || !(dd < std::min(loop.a,loop.b)*(1 - 1e-9)))
                        refuse("parallel curve past the curvature");
                    const double A = std::max(loop.a,loop.b), B = std::min(loop.a,loop.b);
                    const double s2 = (dd*dd*A*A/(B*B) - B*B)/(A*A - B*B);
                    if (!(s2 > 0 && s2 < 1)) refuse("swallowtail out of range");
                    loop.clip = true; loop.clip_phi = dmath::asin(std::sqrt(s2));
                }
                // the loop must not reach another loop: bounding box with the largest shift
                loop.x0 = loop.cx - loop.a - std::max(0.,emax); loop.x1 = loop.cx + loop.a + std::max(0.,emax);
                loop.y0 = loop.cy - loop.b - std::max(0.,emax); loop.y1 = loop.cy + loop.b + std::max(0.,emax);
            }
            if (loop.kind == 2) {
                loop.x0 = loop.y0 = 1e300; loop.x1 = loop.y1 = -1e300;
                for (auto& p : loop.path) { loop.x0 = std::min(loop.x0,p[0]); loop.x1 = std::max(loop.x1,p[0]); loop.y0 = std::min(loop.y0,p[1]); loop.y1 = std::max(loop.y1,p[1]); }
            }
            low.loops.push_back(std::move(loop));
        }
        // exactly one outer loop; holes are ellipses, well inside the outer loop and apart from each other
        int outer = 0;
        for (auto& l : low.loops) outer += !l.hole;
        if (outer != 1) refuse("curved prism: exactly one outer loop per layer");
        const CurvedPrism::Loop* B = nullptr;
        for (auto& l : low.loops) if (!l.hole) B = &l;
        for (auto& l : low.loops) {
            if (!l.hole) continue;
            if (l.kind != 0 || B->kind != 1) refuse("curved prism: holes only as an ellipse in a rectangle");
            if (!(l.x0 > B->x0 + 1e-9 && l.x1 < B->x1 - 1e-9 && l.y0 > B->y0 + 1e-9 && l.y1 < B->y1 - 1e-9)) refuse("hole touches the edge");
            for (auto& m : low.loops) if (&m != &l && m.hole && !(l.x1 < m.x0 || m.x1 < l.x0 || l.y1 < m.y0 || m.y1 < l.y0)) refuse("holes touch each other");
            if (low.loops.size() > 2) refuse("curved prism: one hole per layer");
        }
        k->layers.push_back(std::move(low));
    }
    // between two layers one region must lie inside the other (the planar ring between them)
    for (std::size_t i = 0; i + 1 < k->layers.size(); ++i) {
        const auto& O = k->layers[i]; const auto& Pl = k->layers[i+1];
        // bounding box of the outer loop on the boundary plane (top of O, bottom of Pl)
        auto box = [](const CurvedPrism::Layer& l, bool upper) {
            const CurvedPrism::Loop* u = nullptr;
            for (auto& x : l.loops) if (!x.hole) u = &x;
            std::array<double,4> r{u->x0,u->y0,u->x1,u->y1};
            if (u->kind == 0) {
                double w, z, dw, dz;
                if (upper) profile(u->w.back(),1,w,z,dw,dz); else profile(u->w.front(),0,w,z,dw,dz);
                r = {u->cx - u->a + w,u->cy - u->b + w,u->cx + u->a - w,u->cy + u->b - w};
            }
            return std::pair{r,u->kind};
        };
        const auto [a,sa] = box(O,true);
        const auto [b,sb] = box(Pl,false);
        auto inner = [](const std::array<double,4>& x, const std::array<double,4>& y) {
            return x[0] > y[0] + 1e-9 && x[1] > y[1] + 1e-9 && x[2] < y[2] - 1e-9 && x[3] < y[3] - 1e-9; };
        // the larger region is a rectangle (then the box suffices), the smaller one has no hole
        const bool p_in_o = sa == 1 && inner(b,a) && Pl.loops.size() == 1;
        const bool o_in_p = sb == 1 && inner(a,b) && O.loops.size() == 1;
        if (!p_in_o && !o_in_p) refuse("curved prism: layers not nested");
        const auto& G = p_in_o ? O : Pl; const auto& s = p_in_o ? b : a;
        for (auto& u : G.loops) if (u.hole && !(s[2] < u.x0 || u.x1 < s[0] || s[3] < u.y0 || u.y1 < s[1])) refuse("curved prism: layer above a hole");
    }
    return k;
}

namespace {
LoopSize loop_size(const CurvedPrism::Loop& l, double w) {
    // size of the loop after shift w (only ellipses shift)
    if (l.kind == 1) { const double A = (l.x1 - l.x0)*(l.y1 - l.y0), L = 2*((l.x1 - l.x0) + (l.y1 - l.y0)); return {L,2*pi_d,l.hole ? -A : A}; }
    if (l.kind == 2) return {l.pathL,2*pi_d,l.hole ? -l.pathA : l.pathA};
    const double L = ellipse_perimeter(l.a,l.b), T = l.hole ? -2*pi_d : 2*pi_d;
    if (l.clip) {
        // clipped swallowtail: area and length of the two arcs between φ* and π - φ*
        const double A = std::max(l.a,l.b), B = std::min(l.a,l.b), f0 = l.clip_phi, f1 = pi_d - l.clip_phi;
        const double area = 2*integrate([&](double t) { auto q = ellipse_parallel(A,B,w,f0 + (f1 - f0)*t); return (q[0]*q[3] - q[1]*q[2])/2*(f1 - f0); },64);
        const double len = 2*integrate([&](double t) { auto q = ellipse_parallel(A,B,w,f0 + (f1 - f0)*t); return dmath::hypot(q[2],q[3])*(f1 - f0); },64);
        return {len,0,area};
    }
    const double A = pi_d*l.a*l.b;
    return {L - T*w,T,(l.hole ? -A : A) - L*w + T*w*w/2};
}
} // namespace

Measurement measure(const CurvedPrism& k) {
    Measurement m{};
    double V = 0, S = 0;
    std::vector<double> lower, upper;                         // region below and above each layer
    for (const auto& low : k.layers) {
        double A0 = 0, A1 = 0;
        for (const auto& l : low.loops) {
            double w, z, dw, dz;
            profile(l.w.front(),0,w,z,dw,dz); A0 += loop_size(l,w).A;
            profile(l.w.back(),1,w,z,dw,dz); A1 += loop_size(l,w).A;
            if (l.clip) {
                const auto M = loop_size(l,w);
                V += M.A*(low.z1 - low.z0);
                S += M.L*(low.z1 - low.z0);
                continue;
            }
            const auto M0 = loop_size(l,0);
            const double L = M0.L, T = M0.T;
            // region: A(z) = Σ A_loop(w(z)); volume = ∫ A dz; lateral = ∫ (L - T w) ds
            V += (M0.A)*(low.z1 - low.z0);
            for (const auto& st : l.w) {
                V += integrate([&](double t) { double w_, z_, dw_, dz_; profile(st,t,w_,z_,dw_,dz_); return (-L*w_ + T*w_*w_/2)*dz_; });
                S += integrate([&](double t) { double w_, z_, dw_, dz_; profile(st,t,w_,z_,dw_,dz_); return (L - T*w_)*dmath::hypot(dw_,dz_); });
            }
        }
        lower.push_back(A0); upper.push_back(A1);
    }
    // planar faces: the floor, the top and the ring between nested layers
    S += lower.front() + upper.back();
    for (std::size_t i = 0; i + 1 < k.layers.size(); ++i) S += std::abs(upper[i] - lower[i+1]);
    m.volume = V; m.total_area = S;
    m.volume_error = 1e-12*V; m.area_error = 1e-12*S;
    m.without_shape = true;
    m.faces_face = 2;
    return m;
}

void write_stl(const CurvedPrism& k, const std::string& path, double volume) {
    Mesh mesh;
    auto point = [&](double u, double v, double h) -> Id {
        std::array<double,3> p;
        if (k.axis == 2) p = {u,v,h}; else if (k.axis == 0) p = {h,u,v}; else p = {v,h,u};
        mesh.samples.push_back({p[0]*1000,p[1]*1000,p[2]*1000});
        return Id(mesh.samples.size() - 1);
    };
    const int N = 512;
    // ring of a loop at shift w: counterclockwise for the outer loop, clockwise for a hole
    auto ring = [&](const CurvedPrism::Loop& l, double w, double h, std::vector<std::array<double,2>>* xy) {
        std::vector<std::array<double,2>> q;
        if (l.kind == 1) {
            // sides finely divided: the cap sews a hole to the rectangle by angle
            const std::array<std::array<double,2>,4> hk{{{l.x0,l.y0},{l.x1,l.y0},{l.x1,l.y1},{l.x0,l.y1}}};
            for (int z = 0; z < 4; ++z) for (int i = 0; i < 128; ++i) {
                const double t = i/128.0;
                q.push_back({hk[z][0] + t*(hk[(z+1)%4][0] - hk[z][0]),hk[z][1] + t*(hk[(z+1)%4][1] - hk[z][1])});
            }
        }
        else if (l.kind == 2) q = l.path;
        else if (l.clip) {
            const double A = std::max(l.a,l.b), B = std::min(l.a,l.b), f0 = l.clip_phi, f1 = pi_d - l.clip_phi;
            const int n = N/2;
            for (int i = 0; i < n; ++i) { auto e = ellipse_parallel(A,B,w,f0 + (f1 - f0)*i/n); q.push_back({e[0],e[1]}); }
            for (int i = 0; i < n; ++i) { auto e = ellipse_parallel(A,B,w,pi_d + f0 + (f1 - f0)*i/n); q.push_back({e[0],e[1]}); }
            if (l.a < l.b) for (auto& p : q) p = {-p[1],p[0]};
            for (auto& p : q) { p[0] += l.cx; p[1] += l.cy; }
        } else {
            // shift along the outward normal of the solid: outside = normal of the ellipse, hole = reversed
            const double e = l.hole ? w : -w;
            for (int i = 0; i < N; ++i) {
                const double f = 2*pi_d*i/N, c = dmath::cos(f), s = dmath::sin(f);
                double nx = l.b*c, ny = l.a*s;
                const double n = dmath::hypot(nx,ny); nx /= n; ny /= n;
                q.push_back({l.cx + l.a*c + e*nx,l.cy + l.b*s + e*ny});
            }
        }
        if (l.hole) std::reverse(q.begin(),q.end());
        if (xy) *xy = q;
        std::vector<Id> ids;
        for (auto& p : q) ids.push_back(point(p[0],p[1],h));
        return ids;
    };
    auto triangle = [&](Id a, Id b, Id c) { mesh.triangles.push_back({a,b,c}); };
    // cap: fan for a convex loop, angular seam for a ring with a hole; top = normal +h
    auto cap = [&](const std::vector<std::vector<Id>>& rings, const std::vector<std::vector<std::array<double,2>>>& xy,
                   const std::vector<bool>& hole, double h, bool upper) {
        auto set = [&](Id a, Id b, Id c) { if (upper) triangle(a,b,c); else triangle(a,c,b); };
        if (rings.size() == 1) {
            double cx = 0, cy = 0;
            for (auto& p : xy[0]) { cx += p[0]; cy += p[1]; }
            cx /= double(xy[0].size()); cy /= double(xy[0].size());
            const Id c = point(cx,cy,h);
            const auto& r = rings[0];
            for (std::size_t i = 0; i < r.size(); ++i) set(c,r[i],r[(i+1)%r.size()]);
            return;
        }
        // sew outer ring (counterclockwise) and hole (clockwise) by angle around the center of the hole
        const std::size_t bi = hole[0] ? 1 : 0, gi = 1 - bi;
        const auto& B = xy[bi]; const auto& G = xy[gi];
        double cx = 0, cy = 0;
        for (auto& p : G) { cx += p[0]; cy += p[1]; }
        cx /= double(G.size()); cy /= double(G.size());
        auto angles = [&](const std::vector<std::array<double,2>>& Pt, const std::vector<Id>& I, bool flip_over) {
            std::vector<std::pair<double,Id>> v;
            for (std::size_t i = 0; i < Pt.size(); ++i) v.push_back({dmath::atan2(Pt[i][1] - cy,Pt[i][0] - cx),I[i]});
            if (flip_over) std::reverse(v.begin(),v.end());
            std::size_t s = 0;
            for (std::size_t i = 1; i < v.size(); ++i) if (v[i].first < v[s].first) s = i;
            std::rotate(v.begin(),v.begin() + std::ptrdiff_t(s),v.end());
            for (std::size_t i = 1; i < v.size(); ++i) while (v[i].first < v[i-1].first) v[i].first += 2*pi_d;
            v.push_back({v[0].first + 2*pi_d,v[0].second});
            return v;
        };
        const auto O = angles(B,rings[bi],false), I = angles(G,rings[gi],true);
        std::size_t i = 0, j = 0;
        while (i + 1 < O.size() || j + 1 < I.size()) {
            const bool outer = j + 1 >= I.size() || (i + 1 < O.size() && O[i+1].first <= I[j+1].first);
            if (outer) { set(O[i].second,O[i+1].second,I[j].second); ++i; }
            else { set(O[i].second,I[j+1].second,I[j].second); ++j; }
        }
    };
    for (std::size_t li = 0; li < k.layers.size(); ++li) {
        const auto& low = k.layers[li];
        std::vector<std::vector<Id>> lower, upper;
        std::vector<std::vector<std::array<double,2>>> xy_o, xy_b;
        std::vector<bool> hole;
        for (const auto& l : low.loops) {
            // levels of the profile
            std::vector<std::pair<double,double>> wz;
            for (const auto& st : l.w) {
                const int n = st.kind == 0 ? 1 : 32;
                for (int j = wz.empty() ? 0 : 1; j <= n; ++j) { double w, z, dw, dz; profile(st,double(j)/n,w,z,dw,dz); wz.push_back({w,z}); }
            }
            std::vector<std::vector<Id>> rings;
            std::vector<std::array<double,2>> xy0, xy1;
            for (std::size_t j = 0; j < wz.size(); ++j)
                rings.push_back(ring(l,wz[j].first,wz[j].second,j == 0 ? &xy0 : j + 1 == wz.size() ? &xy1 : nullptr));
            for (std::size_t j = 0; j + 1 < rings.size(); ++j) {
                const auto& a = rings[j]; const auto& b = rings[j+1];
                for (std::size_t i = 0; i < a.size(); ++i) {
                    const std::size_t i1 = (i+1)%a.size();
                    triangle(a[i],a[i1],b[i1]); triangle(a[i],b[i1],b[i]);
                }
            }
            lower.push_back(rings.front()); upper.push_back(rings.back());
            xy_o.push_back(xy0); xy_b.push_back(xy1); hole.push_back(l.hole);
        }
        cap(lower,xy_o,hole,low.z0,false);
        cap(upper,xy_b,hole,low.z1,true);
    }
    ::wkern::write_stl(mesh,path,volume);
}


// =========================================================================== ellipsoid and box with cavity
// Triaxial ellipsoid (whole or the upper half) and a box with a cavity in the shape of an ellipsoid of
// revolution, grown or shrunk. Volume, area and moments in closed form: the area of the ellipsoid via Carlson's
// integrals (RF, RD), the offsets via Steiner.
struct Ellipsoid {
    double a = 0, b = 0, c = 0;                             // semi-axes along x, y, z, center (cx, cy, cz)
    double cx = 0, cy = 0, cz = 0;
    bool half = false;                                      // only z >= cz
};
struct BoxCavity {
    double x0, y0, z0, dx, dy, dz;                          // box
    double A2, C, zc, hx, hy;                               // cavity: ellipsoid of revolution about (hx, hy, ·)
    double t;                                               // > 0 grow, < 0 shrink
};

namespace {
double carlson_rf(double x, double y, double z) {
    for (int i = 0; i < 100; ++i) {
        const double l = std::sqrt(x*y) + std::sqrt(y*z) + std::sqrt(z*x);
        x = (x + l)/4; y = (y + l)/4; z = (z + l)/4;
        const double m = (x + y + z)/3;
        if (std::max({std::abs(x - m),std::abs(y - m),std::abs(z - m)}) < 1e-9*m) break;
    }
    const double m = (x + y + z)/3, X = 1 - x/m, Y = 1 - y/m, Z = -(X + Y);
    const double E2 = X*Y - Z*Z, E3 = X*Y*Z;
    return (1 - E2/10 + E3/14 + E2*E2/24 - 3*E2*E3/44)/std::sqrt(m);
}
double carlson_rd(double x, double y, double z) {
    double s = 0, f = 1;
    for (int i = 0; i < 100; ++i) {
        const double l = std::sqrt(x*y) + std::sqrt(y*z) + std::sqrt(z*x);
        s += f/(std::sqrt(z)*(z + l));
        f /= 4;
        x = (x + l)/4; y = (y + l)/4; z = (z + l)/4;
        const double m = (x + y + 3*z)/5;
        if (std::max({std::abs(x - m),std::abs(y - m),std::abs(z - m)}) < 1e-9*m) break;
    }
    const double m = (x + y + 3*z)/5, X = 1 - x/m, Y = 1 - y/m, Z = -(X + Y)/3;
    const double E2 = X*Y - 6*Z*Z, E3 = (3*X*Y - 8*Z*Z)*Z, E4 = 3*(X*Y - Z*Z)*Z*Z, E5 = X*Y*Z*Z*Z;
    return 3*s + f*(1 - 3*E2/14 + E3/6 + 9*E2*E2/88 - 3*E4/22 - 9*E2*E3/52 + 3*E5/26)/(m*std::sqrt(m));
}
double ellipsoid_area(double a, double b, double c) {
    double s[3] = {a,b,c};
    std::stable_sort(s,s+3,std::greater<double>());
    a = s[0]; b = s[1]; c = s[2];
    if (a - c <= 1e-15*a) return 4*pi_d*a*a;
    const double cf = c/a, sf = std::sqrt(1 - cf*cf);
    const double k2 = a*a*(b*b - c*c)/(b*b*(a*a - c*c));
    const double y = 1 - k2*sf*sf;
    const double F = sf*carlson_rf(cf*cf,y,1);
    const double E = F - k2*sf*sf*sf*carlson_rd(cf*cf,y,1)/3;
    return 2*pi_d*c*c + 2*pi_d*a*b/sf*(E*sf*sf + F*cf*cf);
}
// ellipsoid of revolution (equator A, pole C): area and ∫H dA
double spheroid_area(double A, double C) {
    if (std::abs(A - C) <= 1e-15*A) return 4*pi_d*A*A;
    if (A > C) { const double e = std::sqrt(1 - C*C/(A*A)); return 2*pi_d*A*A*(1 + (1 - e*e)/e*dmath::atanh(e)); }
    const double e = std::sqrt(1 - A*A/(C*C));
    return 2*pi_d*A*A*(1 + C/(A*e)*dmath::asin(e));
}
double spheroid_M(double A, double C) {
    const double A2 = A*A;
    double J;
    if (std::abs(A - C) <= 1e-15*A) J = 2/(C*C);
    else if (A > C) { const double q = std::sqrt(A2 - C*C); J = 2/(C*q)*dmath::atan(q/C); }
    else { const double q = std::sqrt(C*C - A2); J = dmath::log((C + q)/(C - q))/(C*q); }
    return pi_d*(2*C + A2*C*J);
}
} // namespace

std::shared_ptr<const Ellipsoid> ellipsoid(const Command& command) {
    const Json& ops = command.ops;
    if (ops.kind != Json::list || ops.a.empty() || ops.a.size() > 2) return nullptr;
    const auto& b = ops.a[0];
    if (b.kind != Json::list || b.a.size() != 2 || b.a[0].s != "base") return nullptr;
    const auto& p = b.a[1];
    if (p.kind != Json::list || p.a.empty() || p.a[0].s != "ellipsoid") return nullptr;
    auto e = std::make_shared<Ellipsoid>();
    const auto& m = p.a.at(1); const auto& h = p.a.at(2);
    e->cx = number(m.a.at(0)).value(); e->cy = number(m.a.at(1)).value(); e->cz = number(m.a.at(2)).value();
    e->a = number(h.a.at(0)).value(); e->b = number(h.a.at(1)).value(); e->c = number(h.a.at(2)).value();
    if (!(e->a > 0 && e->b > 0 && e->c > 0)) refuse("ellipsoid without semi-axes");
    if (ops.a.size() == 2) {
        // ["intersect", ["top", z]]: only z >= z, through the center
        const auto& s = ops.a[1];
        if (s.a.size() != 2 || s.a[0].s != "intersect" || s.a[1].a.empty() || s.a[1].a[0].s != "top") return nullptr;
        if (number(s.a[1].a.at(1)).value() != e->cz) refuse("halve an ellipsoid only through its center");
        e->half = true;
    }
    return e;
}

Measurement measure(const Ellipsoid& e) {
    Measurement m{};
    const double a = e.a, b = e.b, c = e.c, V = 4*pi_d*a*b*c/3, S = ellipsoid_area(a,b,c);
    if (!e.half) {
        m.volume = V; m.total_area = S;
        m.centroid = {e.cx,e.cy,e.cz};
        m.inertia = {{{V*(b*b + c*c)/5,0.,0.},{0.,V*(a*a + c*c)/5,0.},{0.,0.,V*(a*a + b*b)/5}}};
        m.faces_sphere = 1;
    } else {
        const double Vh = V/2, z = 3*c/8;
        m.volume = Vh; m.total_area = S/2 + pi_d*a*b;
        m.centroid = {e.cx,e.cy,e.cz + z};
        m.inertia = {{{Vh*(b*b + c*c)/5 - Vh*z*z,0.,0.},{0.,Vh*(a*a + c*c)/5 - Vh*z*z,0.},{0.,0.,Vh*(a*a + b*b)/5}}};
        m.faces_sphere = 1; m.faces_face = 1;
    }
    m.volume_error = 1e-14*m.volume; m.area_error = 1e-13*m.total_area;
    const double s = std::max({a,b,c});
    m.error_centroid = {1e-13*s,1e-13*s,1e-13*s};
    for (int i = 0; i < 3; ++i) m.error_inertia[i][i] = 1e-13*m.inertia[i][i];
    return m;
}

void write_stl(const Ellipsoid& e, const std::string& path, double volume) {
    Mesh mesh;
    const int N = 256, M = e.half ? 64 : 128;
    auto point = [&](double x, double y, double z) { mesh.samples.push_back({x*1000,y*1000,z*1000}); return Id(mesh.samples.size() - 1); };
    // rings from bottom to top; θ from -π/2 (or 0) to π/2
    const double t0 = e.half ? 0 : -pi_d/2;
    std::vector<std::vector<Id>> rings;
    Id south = 0;
    if (!e.half) south = point(e.cx,e.cy,e.cz - e.c);
    for (int i = e.half ? 0 : 1; i < M; ++i) {
        const double th = t0 + (pi_d/2 - t0)*i/M;
        std::vector<Id> r;
        for (int j = 0; j < N; ++j) {
            const double f = 2*pi_d*j/N;
            r.push_back(point(e.cx + e.a*dmath::cos(th)*dmath::cos(f),e.cy + e.b*dmath::cos(th)*dmath::sin(f),e.cz + e.c*dmath::sin(th)));
        }
        rings.push_back(r);
    }
    const Id north = point(e.cx,e.cy,e.cz + e.c);
    auto D = [&](Id x, Id y, Id z) { mesh.triangles.push_back({x,y,z}); };
    for (std::size_t i = 0; i + 1 < rings.size(); ++i)
        for (int j = 0; j < N; ++j) {
            const int j1 = (j + 1)%N;
            D(rings[i][j],rings[i][j1],rings[i+1][j1]); D(rings[i][j],rings[i+1][j1],rings[i+1][j]);
        }
    for (int j = 0; j < N; ++j) D(rings.back()[j],rings.back()[(j+1)%N],north);
    if (!e.half) for (int j = 0; j < N; ++j) D(south,rings.front()[(j+1)%N],rings.front()[j]);
    else {
        const Id m = point(e.cx,e.cy,e.cz);
        for (int j = 0; j < N; ++j) D(m,rings.front()[(j+1)%N],rings.front()[j]);
    }
    ::wkern::write_stl(mesh,path,volume);
}

std::shared_ptr<const BoxCavity> box_cavity(const Command& command) {
    const Json& ops = command.ops;
    if (ops.kind != Json::list || ops.a.size() != 3) return nullptr;
    const auto& b = ops.a[0]; const auto& h = ops.a[1]; const auto& o = ops.a[2];
    if (b.a.size() != 2 || b.a[0].s != "base" || b.a[1].a.empty() || b.a[1].a[0].s != "box") return nullptr;
    if (h.a.size() != 2 || h.a[0].s != "subtract" || h.a[1].a.empty() || h.a[1].a[0].s != "quadric") return nullptr;
    if (o.a.size() < 2 || o.a[0].s != "offset") return nullptr;
    auto d = std::make_shared<BoxCavity>();
    auto g = [](const Json& j) { return number(j); };
    const auto& bp = b.a[1];
    d->x0 = g(bp.a.at(1).a.at(0)).value(); d->y0 = g(bp.a.at(1).a.at(1)).value(); d->z0 = g(bp.a.at(1).a.at(2)).value();
    d->dx = g(bp.a.at(2).a.at(0)).value(); d->dy = g(bp.a.at(2).a.at(1)).value(); d->dz = g(bp.a.at(2).a.at(2)).value();
    // cavity: k (x² + y²) + a z² + b z + c <= 0 between the poles, about the z axis
    const auto& kp = h.a[1];
    const auto& k4 = kp.a.at(1);
    const Q kr = g(k4.a.at(0)), qa = Q(0) - g(k4.a.at(1))/kr, qb = Q(0) - g(k4.a.at(2))/kr, qc = Q(0) - g(k4.a.at(3))/kr;
    if (kr.sign() <= 0 || qa.sign() >= 0) refuse("cavity: only an ellipsoid of revolution");
    const Q zc = Q(0) - qb/(Q(2)*qa), A2 = (qa*zc + qb)*zc + qc, C2 = Q(0) - A2/qa;
    auto Qz = [&](const Q& x) { return (qa*x + qb)*x + qc; };
    if (A2.sign() <= 0 || Qz(g(kp.a.at(2))).sign() || Qz(g(kp.a.at(3))).sign()) refuse("cavity: ellipsoid not closed");
    d->A2 = A2.value(); d->C = std::sqrt(C2.value()); d->zc = zc.value(); d->hx = 0; d->hy = 0;
    d->t = g(o.a[1]).value();
    if (o.a.size() > 2 && o.a[2].kind == Json::object && o.a[2].field("join") && o.a[2].field("join")->s != "arc")
        refuse("offset without arc connection");
    if (!(d->dx > 0 && d->dy > 0 && d->dz > 0) || d->t == 0) refuse("box without size or offset zero");
    const double A = std::sqrt(d->A2), C = d->C, t = std::abs(d->t);
    // the cavity must lie well inside the (shrunk) box, before and after the offset
    const double edge = d->t > 0 ? 0 : t, grow = d->t > 0 ? 0 : t;
    if (!(-A - grow > d->x0 + edge && A + grow < d->x0 + d->dx - edge && -A - grow > d->y0 + edge && A + grow < d->y0 + d->dy - edge &&
          d->zc - C - grow > d->z0 + edge && d->zc + C + grow < d->z0 + d->dz - edge)) refuse("cavity touches the box");
    if (d->t < 0 && !(2*t < std::min({d->dx,d->dy,d->dz}))) refuse("box shrinks to nothing");
    // the cavity shrinks when growing: only within the smallest radius of curvature
    if (d->t > 0 && !(t < std::min(C*C/A,A*A/C)*(1 - 1e-9))) refuse("cavity shrinks past its curvature");
    return d;
}

Measurement measure(const BoxCavity& d) {
    Measurement m{};
    const double A = std::sqrt(d.A2), C = d.C, t = std::abs(d.t);
    const double Vs = 4*pi_d*d.A2*C/3, Ss = spheroid_area(A,C), Ms = spheroid_M(A,C);
    const double Vb = d.dx*d.dy*d.dz, Sb = 2*(d.dx*d.dy + d.dy*d.dz + d.dz*d.dx), Mb = pi_d*(d.dx + d.dy + d.dz);
    double Vo, So, Vh, Sh;
    if (d.t > 0) {
        Vo = Vb + Sb*t + Mb*t*t + 4*pi_d*t*t*t/3; So = Sb + 2*Mb*t + 4*pi_d*t*t;
        Vh = Vs - Ss*t + Ms*t*t - 4*pi_d*t*t*t/3; Sh = Ss - 2*Ms*t + 4*pi_d*t*t;
    } else {
        Vo = (d.dx - 2*t)*(d.dy - 2*t)*(d.dz - 2*t);
        So = 2*((d.dx - 2*t)*(d.dy - 2*t) + (d.dy - 2*t)*(d.dz - 2*t) + (d.dz - 2*t)*(d.dx - 2*t));
        Vh = Vs + Ss*t + Ms*t*t + 4*pi_d*t*t*t/3; Sh = Ss + 2*Ms*t + 4*pi_d*t*t;
    }
    m.volume = Vo - Vh; m.total_area = So + Sh;
    m.volume_error = 1e-13*m.volume; m.area_error = 1e-13*m.total_area;
    m.without_shape = true;
    m.faces_face = 6;
    return m;
}

void write_stl(const BoxCavity& d, const std::string& path, double volume) {
    Mesh mesh;
    auto point = [&](double x, double y, double z) { mesh.samples.push_back({x*1000,y*1000,z*1000}); return Id(mesh.samples.size() - 1); };
    auto D = [&](Id x, Id y, Id z) { mesh.triangles.push_back({x,y,z}); };
    const double t = std::abs(d.t), g = d.t > 0 ? t : 0, k = d.t > 0 ? 0 : t;
    // outside: grid on the box [lo - g, hi + g], mapped onto the rounded box (nearest point + g · direction)
    const double lo[3] = {d.x0 + k,d.y0 + k,d.z0 + k}, hi[3] = {d.x0 + d.dx - k,d.y0 + d.dy - k,d.z0 + d.dz - k};
    std::array<std::vector<double>,3> grid;
    const int nb = 24;
    for (int axis = 0; axis < 3; ++axis) {
        auto& r = grid[std::size_t(axis)];
        if (g > 0) for (int i = 0; i < nb; ++i) r.push_back(lo[axis] - g*dmath::tan(pi_d/4*(nb - i)/nb));
        for (int i = 0; i <= 8; ++i) r.push_back(lo[axis] + (hi[axis] - lo[axis])*i/8);
        if (g > 0) for (int i = 1; i <= nb; ++i) r.push_back(hi[axis] + g*dmath::tan(pi_d/4*i/nb));
    }
    std::map<std::array<long long,3>,Id> chart;
    auto node = [&](int ix, int iy, int iz) {
        const std::array<long long,3> key{ix,iy,iz};
        auto it = chart.find(key);
        if (it != chart.end()) return it->second;
        const double q[3] = {grid[0][std::size_t(ix)],grid[1][std::size_t(iy)],grid[2][std::size_t(iz)]};
        double p[3], v[3], n = 0;
        for (int a = 0; a < 3; ++a) { const double c = std::clamp(q[a],lo[a],hi[a]); v[a] = q[a] - c; n += v[a]*v[a]; p[a] = c; }
        n = std::sqrt(n);
        if (g > 0) for (int a = 0; a < 3; ++a) p[a] += g*v[a]/n;
        const Id id = point(p[0],p[1],p[2]);
        chart[key] = id;
        return id;
    };
    for (int axis = 0; axis < 3; ++axis) for (int side_ix = 0; side_ix < 2; ++side_ix) {
        const int u = (axis + 1)%3, v = (axis + 2)%3;
        const int fixed = side_ix ? int(grid[std::size_t(axis)].size()) - 1 : 0;
        const int t_now = int(grid[std::size_t(u)].size()), nv = int(grid[std::size_t(v)].size());
        for (int i = 0; i + 1 < t_now; ++i) for (int j = 0; j + 1 < nv; ++j) {
            auto K = [&](int a, int b) { int ix[3]; ix[axis] = fixed; ix[u] = a; ix[v] = b; return node(ix[0],ix[1],ix[2]); };
            const Id p00 = K(i,j), p10 = K(i+1,j), p11 = K(i+1,j+1), p01 = K(i,j+1);
            // (u, v, axis) is right-handed: normal +axis at side 1
            if (side_ix) { D(p00,p10,p11); D(p00,p11,p01); } else { D(p00,p11,p10); D(p00,p01,p11); }
        }
    }
    // cavity: meridian of the parallel ellipse (inward when growing), reversed orientation
    const double A = std::sqrt(d.A2), C = d.C, e = d.t > 0 ? -t : t;
    const int n = 256, N = 256;
    std::vector<std::vector<Id>> rings;
    Id south = 0, north = 0;
    for (int i = 0; i <= n; ++i) {
        const double th = -pi_d/2 + pi_d*i/n;
        double nr = dmath::cos(th)/A, nz = dmath::sin(th)/C;
        const double l = dmath::hypot(nr,nz); nr /= l; nz /= l;
        const double r = A*dmath::cos(th) + e*nr, z = d.zc + C*dmath::sin(th) + e*nz;
        if (i == 0) { south = point(d.hx,d.hy,z); continue; }
        if (i == n) { north = point(d.hx,d.hy,z); continue; }
        std::vector<Id> ring;
        for (int j = 0; j < N; ++j) { const double f = 2*pi_d*j/N; ring.push_back(point(d.hx + r*dmath::cos(f),d.hy + r*dmath::sin(f),z)); }
        rings.push_back(ring);
    }
    for (std::size_t i = 0; i + 1 < rings.size(); ++i) for (int j = 0; j < N; ++j) {
        const int j1 = (j + 1)%N;
        D(rings[i][j],rings[i+1][j1],rings[i][j1]); D(rings[i][j],rings[i+1][j],rings[i+1][j1]);
    }
    for (int j = 0; j < N; ++j) { D(south,rings.front()[j],rings.front()[(j+1)%N]); D(rings.back()[j],north,rings.back()[(j+1)%N]); }
    ::wkern::write_stl(mesh,path,volume);
}

// Drum with a saddle roof: { r ≤ ρ ≤ R, z0 ≤ z ≤ f(x, y) } around (cx, cy), f the bilinear patch (degree 1 in
// both directions, four vertices of a rectangle in xy) = c0 + c1·X + c2·Y + c3·X·Y in X = x − cx, Y = y − cy.
// Optionally cut flat at z = zc through the saddle point. Everything in closed form.
struct SaddleDrum {
    double cx = 0, cy = 0, R = 0, r = 0, z0 = 0;
    double c0 = 0, c3 = 0;
    bool slice = false;                                    // z ≤ c0 (plane through the saddle point)
};

std::shared_ptr<const SaddleDrum> saddle_drum(const Command& command) {
    const Json& ops = command.ops;
    if (ops.kind != Json::list || ops.a.empty() || ops.a.size() > 2) return nullptr;
    const auto& b = ops.a[0];
    if (b.kind != Json::list || b.a.size() != 2 || b.a[0].s != "base") return nullptr;
    const auto& p = b.a[1];
    if (p.kind != Json::list || p.a.size() != 6 || p.a[0].s != "saddle_drum") return nullptr;
    auto g = [](const Json& j) { return number(j).value(); };
    auto t = std::make_shared<SaddleDrum>();
    t->cx = g(p.a[1].a.at(0)); t->cy = g(p.a[1].a.at(1));
    t->R = g(p.a[2]); t->r = g(p.a[3]); t->z0 = g(p.a[4]);
    if (!(t->R > 0 && t->r >= 0 && t->r < t->R)) refuse("drum: radii");
    const auto& hk = p.a[5];
    if (hk.a.size() != 4) refuse("saddle: four control points expected");
    double hp[4][3];
    for (int i = 0; i < 4; ++i) for (int k = 0; k < 3; ++k) hp[i][k] = g(hk.a[i].a.at(k));
    const double x0 = std::min({hp[0][0],hp[1][0],hp[2][0],hp[3][0]}), x1 = std::max({hp[0][0],hp[1][0],hp[2][0],hp[3][0]});
    const double y0 = std::min({hp[0][1],hp[1][1],hp[2][1],hp[3][1]}), y1 = std::max({hp[0][1],hp[1][1],hp[2][1],hp[3][1]});
    if (!(x1 > x0 && y1 > y0)) refuse("saddle: patch without area");
    double z[2][2]; bool seen[2][2] = {};
    for (int i = 0; i < 4; ++i) {
        const int ix = hp[i][0] == x0 ? 0 : hp[i][0] == x1 ? 1 : -1, iy = hp[i][1] == y0 ? 0 : hp[i][1] == y1 ? 1 : -1;
        if (ix < 0 || iy < 0 || seen[ix][iy]) refuse("saddle: control points not on the corners of a rectangle");
        seen[ix][iy] = true; z[ix][iy] = hp[i][2];
    }
    // the bilinear patch over the rectangle is the degree-1 B-spline with these control points
    if (t->cx - t->R < x0 || t->cx + t->R > x1 || t->cy - t->R < y0 || t->cy + t->R > y1)
        refuse("saddle: drum extends beyond the patch");
    const double w = x1 - x0, h = y1 - y0, u = (t->cx - x0)/w, v = (t->cy - y0)/h;
    t->c0 = z[0][0]*(1-u)*(1-v) + z[1][0]*u*(1-v) + z[0][1]*(1-u)*v + z[1][1]*u*v;
    const double d = z[0][0] - z[1][0] - z[0][1] + z[1][1];
    const double c1 = ((z[1][0] - z[0][0])*(1-v) + (z[1][1] - z[0][1])*v)/w;
    const double c2 = ((z[0][1] - z[0][0])*(1-u) + (z[1][1] - z[1][0])*u)/h;
    t->c3 = d/(w*h);
    const double scale = std::max({std::abs(z[0][0]),std::abs(z[1][0]),std::abs(z[0][1]),std::abs(z[1][1]),1.0});
    if (std::abs(c1)*t->R > 1e-15*scale || std::abs(c2)*t->R > 1e-15*scale)
        refuse("saddle: saddle point not on the axis of the drum");
    // the roof must lie above the floor everywhere (otherwise no drum)
    if (!(t->c0 - std::abs(t->c3)*t->R*t->R/2 > t->z0)) refuse("saddle touches or intersects the floor");
    if (ops.a.size() == 2) {
        const auto& s = ops.a[1];
        if (s.a.size() != 2 || s.a[0].s != "intersect" || s.a[1].a.size() != 2 || s.a[1].a[0].s != "bottom") return nullptr;
        const double zc = g(s.a[1].a[1]);
        if (zc >= t->c0 + std::abs(t->c3)*t->R*t->R/2) {}            // does not touch the roof
        else if (zc == t->c0 && t->c3 != 0) t->slice = true;
        else refuse("saddle: planar cut only through the saddle point");
    }
    return t;
}

Measurement measure(const SaddleDrum& t) {
    Measurement m{};
    const double R = t.R, r = t.r, H = t.c0 - t.z0, A = pi_d*(R*R - r*r), k = t.c3*t.c3;
    // ∫∫ X, Y, X·Y over a ring around the origin = 0: volume (c0 − z0)·A, side walls 2πρ(c0 − z0)
    const double a = std::sqrt(1 + k*R*R), b = std::sqrt(1 + k*r*r);
    const double roof = 2*pi_d/3*(R*R - r*r)*(a*a + a*b + b*b)/(a + b);   // ∫∫√(1 + c3²ρ²) dA without subtraction
    if (!t.slice) {
        m.volume = H*A;
        m.total_area = A + 2*pi_d*R*H + 2*pi_d*r*H + roof;
    } else {
        // above the plane: |c3|·X·Y over the two quadrants where the roof rises, ∫ = |c3|(R⁴ − r⁴)/4; the walls
        // lose |c3|ρ³, the roof is half plane, half saddle
        const double c = std::abs(t.c3);
        m.volume = H*A - c*(R*R*R*R - r*r*r*r)/4;
        m.total_area = A + 2*pi_d*R*H - c*R*R*R + (r > 0 ? 2*pi_d*r*H - c*r*r*r : 0) + A/2 + roof/2;
    }
    m.volume_error = 1e-14*m.volume; m.area_error = 1e-14*m.total_area;
    m.without_shape = true;
    m.faces_face = t.slice ? 3 : 1; m.faces_cylinder = r > 0 ? 2 : 1;
    return m;
}

void write_stl(const SaddleDrum& t, const std::string& path, double volume) {
    Mesh mesh;
    const int N = 512, M = 96;
    auto point = [&](double x, double y, double z) { mesh.samples.push_back({x*1000,y*1000,z*1000}); return Id(mesh.samples.size() - 1); };
    auto roof = [&](double X, double Y) { const double f = t.c0 + t.c3*X*Y; return t.slice ? std::min(f,t.c0) : f; };
    auto D = [&](Id x, Id y, Id z) { mesh.triangles.push_back({x,y,z}); };
    std::vector<double> co(N), si(N);
    for (int j = 0; j < N; ++j) { const double f = 2*pi_d*j/N; co[j] = dmath::cos(f); si[j] = dmath::sin(f); }
    // roof rings from inside to outside (at r = 0 a center point)
    std::vector<std::vector<Id>> upper;
    const int i0 = t.r > 0 ? 0 : 1;
    for (int i = i0; i <= M; ++i) {
        const double q = t.r + (t.R - t.r)*i/M;
        std::vector<Id> ring;
        for (int j = 0; j < N; ++j) ring.push_back(point(t.cx + q*co[j],t.cy + q*si[j],roof(q*co[j],q*si[j])));
        upper.push_back(ring);
    }
    std::vector<Id> lower_outer, lower_inner;
    for (int j = 0; j < N; ++j) lower_outer.push_back(point(t.cx + t.R*co[j],t.cy + t.R*si[j],t.z0));
    for (std::size_t i = 0; i + 1 < upper.size(); ++i)
        for (int j = 0; j < N; ++j) {
            const int j1 = (j + 1)%N;
            D(upper[i][j],upper[i+1][j],upper[i+1][j1]); D(upper[i][j],upper[i+1][j1],upper[i][j1]);
        }
    for (int j = 0; j < N; ++j) {
        const int j1 = (j + 1)%N;
        D(lower_outer[j],lower_outer[j1],upper.back()[j1]); D(lower_outer[j],upper.back()[j1],upper.back()[j]);
    }
    if (t.r > 0) {
        for (int j = 0; j < N; ++j) lower_inner.push_back(point(t.cx + t.r*co[j],t.cy + t.r*si[j],t.z0));
        for (int j = 0; j < N; ++j) {
            const int j1 = (j + 1)%N;
            D(lower_inner[j],upper.front()[j1],lower_inner[j1]); D(lower_inner[j],upper.front()[j],upper.front()[j1]);
            D(lower_inner[j],lower_outer[j1],lower_outer[j]); D(lower_inner[j],lower_inner[j1],lower_outer[j1]);
        }
    } else {
        const Id mb = point(t.cx,t.cy,roof(0,0)), mo = point(t.cx,t.cy,t.z0);
        for (int j = 0; j < N; ++j) {
            const int j1 = (j + 1)%N;
            D(mb,upper.front()[j],upper.front()[j1]); D(mo,lower_outer[j1],lower_outer[j]);
        }
    }
    ::wkern::write_stl(mesh,path,volume);
}

// Full torus about the z axis, cut through its center by a bitangent plane (sin α = r/R): Villarceau. Point
// reflection through the center keeps the torus and the plane and swaps the sides: volume π²Rr² and half the
// torus area 2π²Rr; the section = two disks of radius R, centers 2r apart, minus two lenses.
struct Villarceau {
    double cx = 0, cy = 0, cz = 0, R = 0, r = 0;
    double a = 0, b = 0, c = 0;                             // outward normal: kept n·(p − m) ≤ 0
};

std::shared_ptr<const Villarceau> villarceau(const Command& command) {
    const Json& ops = command.ops;
    if (ops.kind != Json::list || ops.a.size() != 2) return nullptr;
    const auto& b = ops.a[0]; const auto& s = ops.a[1];
    if (b.kind != Json::list || b.a.size() != 2 || b.a[0].s != "base") return nullptr;
    const auto& t = b.a[1];
    if (t.kind != Json::list || t.a.size() < 4 || t.a[0].s != "torus") return nullptr;
    if (s.kind != Json::list || s.a.size() != 2 || s.a[0].s != "intersect") return nullptr;
    const auto& h = s.a[1];
    if (h.kind != Json::list || h.a.size() != 3 || h.a[0].s != "half_space") return nullptr;
    auto g = [](const Json& j) { return number(j).value(); };
    auto v = std::make_shared<Villarceau>();
    v->cx = g(t.a[1].a.at(0)); v->cy = g(t.a[1].a.at(1)); v->cz = g(t.a[1].a.at(2));
    v->R = g(t.a[2]); v->r = g(t.a[3]);
    if (!(v->R > v->r && v->r > 0)) refuse("Villarceau: only a ring torus");
    v->a = g(h.a[1].a.at(0)); v->b = g(h.a[1].a.at(1)); v->c = g(h.a[1].a.at(2));
    const double d = g(h.a[2]);
    if (v->a*v->cx + v->b*v->cy + v->c*v->cz != d) refuse("half-space not through the center of the torus");
    const double hh = v->a*v->a + v->b*v->b, nn = hh + v->c*v->c;
    if (!(nn > 0) || hh*v->R*v->R != v->r*v->r*nn) refuse("plane through the center but not bitangent");
    return v;
}

Measurement measure(const Villarceau& v) {
    Measurement m{};
    const double R = v.R, r = v.r, pi2 = pi_d*pi_d;
    const double L = 2*R*R*dmath::acos(r/R) - 2*r*std::sqrt((R - r)*(R + r));
    m.volume = pi2*R*r*r;
    m.total_area = 2*pi2*R*r + 2*(pi_d*R*R - L);
    m.volume_error = 1e-14*m.volume; m.area_error = 1e-14*m.total_area;
    m.without_shape = true;
    m.faces_torus = 1; m.faces_face = 2;
    return m;
}

void write_stl(const Villarceau& v, const std::string& path, double volume) {
    // Per meridian half-plane (angle θ from the direction of (a, b)) the kept part is the tube disk below the
    // line h·ρ·cos θ + c·z ≤ 0: an arc of the tube circle plus a chord. Loops of 2K points per θ, with
    // coincident points merged into one vertex (touch point, pinch point) and without degenerate triangles.
    Mesh mesh;
    const int N = 360, K = 64;
    const double hh = std::sqrt(v.a*v.a + v.b*v.b), t0 = dmath::atan2(v.b,v.a);
    std::map<std::array<double,3>,Id> ids;
    auto point = [&](double x, double y, double z) {
        const std::array<double,3> k{x,y,z};
        auto it = ids.find(k);
        if (it != ids.end()) return it->second;
        mesh.samples.push_back({(v.cx + x)*1000,(v.cy + y)*1000,(v.cz + z)*1000});
        return ids[k] = Id(mesh.samples.size() - 1);
    };
    std::vector<std::vector<Id>> loops;
    std::vector<bool> pinch;
    for (int j = 0; j < N; ++j) {
        const double th = 2*pi_d*j/N, ct = j == 0 ? 1.0 : 2*j == N ? -1.0 : dmath::cos(th);
        const double hc = hh*ct, Q = std::sqrt(hc*hc + v.c*v.c), ga = dmath::atan2(hc,v.c);
        const double sv = std::clamp(-hc*v.R/(v.r*Q),-1.0,1.0), axis = dmath::asin(sv);
        const double f0 = pi_d - axis - ga, length = pi_d + 2*axis;
        const double cr = dmath::cos(t0 + th), sr = dmath::sin(t0 + th);
        std::vector<std::array<double,2>> mer;              // (ρ, z) along the loop
        for (int i = 0; i <= K; ++i) {
            const double f = f0 + length*i/K;
            mer.push_back({v.R + v.r*dmath::cos(f),v.r*dmath::sin(f)});
        }
        if (sv == 1.0) mer.back() = mer.front();            // full circle: a touch point closes the arc
        if (sv == -1.0) for (auto& q : mer) q = mer.front(); // arc without length: pinch point
        const auto A = mer.front(), E = mer.back();
        for (int i = 1; i < K; ++i) mer.push_back({E[0] + (A[0] - E[0])*i/K,E[1] + (A[1] - E[1])*i/K});
        std::vector<Id> loop;
        for (const auto& q : mer) loop.push_back(point(q[0]*cr,q[0]*sr,q[1]));
        loops.push_back(loop);
        pinch.push_back(sv == -1.0);
    }
    // Two fans meet in a pinch point: the incoming side gets its own copy of the vertex, so every vertex of the
    // mesh has one closed fan (the STL file keeps the single point).
    std::vector<std::vector<Id>> incoming = loops;
    for (int j = 0; j < N; ++j) if (pinch[j]) {
        mesh.samples.push_back(mesh.samples[loops[j][0]]);
        for (auto& x : incoming[j]) x = Id(mesh.samples.size() - 1);
    }
    for (int j = 0; j < N; ++j) {
        const auto& p = loops[j]; const auto& q = incoming[(j + 1)%N];
        const std::size_t n = p.size();
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t i1 = (i + 1)%n;
            const Id d1[3] = {p[i],p[i1],q[i1]}, d2[3] = {p[i],q[i1],q[i]};
            for (const auto* d : {d1,d2})
                if (d[0] != d[1] && d[1] != d[2] && d[0] != d[2]) mesh.triangles.push_back({d[0],d[1],d[2]});
        }
    }
    double full = 0;
    for (const auto& d : mesh.triangles) {
        const auto& x = mesh.samples[d[0]]; const auto& y = mesh.samples[d[1]]; const auto& z = mesh.samples[d[2]];
        full += x[0]*(y[1]*z[2] - y[2]*z[1]) - x[1]*(y[0]*z[2] - y[2]*z[0]) + x[2]*(y[0]*z[1] - y[1]*z[0]);
    }
    if (full < 0) for (auto& d : mesh.triangles) std::swap(d[1],d[2]);
    ::wkern::write_stl(mesh,path,volume);
}

// ---- Arc outline: closed G1 loop of circular arcs and straight pieces, the touch points computed here ----
// Recipe per piece: ["circle", [cx, cy], r, ±1] (+1 counterclockwise, −1 clockwise) or ["line", [px, py], [dx,
// dy]] (the line through p, traversed in direction d). Consecutive pieces touch each other.
struct ArcPiece {
    bool arc = true;
    double cx = 0, cy = 0, r = 0; int sense = 1;              // arc
    double px = 0, py = 0, dx = 0, dy = 0;                  // line (d normalized)
    double sx = 0, sy = 0, ex = 0, ey = 0;                  // start and end point
    double a0 = 0, da = 0;                                  // arc: start angle and turn (sign = sense)
};
struct ArcLoop {
    std::vector<ArcPiece> pieces;
    std::vector<bool> touch;                                 // line = common tangent of the neighbors
    double scale = 1;
    double area = 0, length = 0;
    // samples per piece: start up to and including end (the end = the start of the next piece)
    std::vector<std::vector<std::array<double,2>>> samples;
};

namespace {
void touch_point(const ArcPiece& a, const ArcPiece& b, double scale, double& x, double& y) {
    const double eps = 1e-12*scale;
    if (a.arc && b.arc) {
        const double ux = b.cx - a.cx, uy = b.cy - a.cy, d = dmath::hypot(ux,uy);
        if (!(d > 0)) refuse("arc outline: two arcs with the same center");
        if (std::abs(d - (a.r + b.r)) <= eps) { x = a.cx + a.r*ux/d; y = a.cy + a.r*uy/d; }
        else if (std::abs(d - std::abs(a.r - b.r)) <= eps) {
            const double t = a.r > b.r ? a.r : -a.r;
            x = a.cx + t*ux/d; y = a.cy + t*uy/d;
        } else refuse("arc outline: consecutive arcs do not touch");
    } else if (a.arc != b.arc) {
        const ArcPiece& c = a.arc ? a : b; const ArcPiece& l = a.arc ? b : a;
        const double t = (c.cx - l.px)*l.dx + (c.cy - l.py)*l.dy;
        x = l.px + t*l.dx; y = l.py + t*l.dy;
        if (std::abs(dmath::hypot(c.cx - x,c.cy - y) - c.r) > eps) refuse("arc outline: line does not touch the arc");
    } else refuse("arc outline: two straight pieces in a row (corner) not supported");
}
} // namespace

namespace {
// Do two sides of the closed polygon v that are not neighbors cross? Sides in a row go together in blocks; blocks whose boxes lie
// apart have no crossing.
bool crosses_itself(const std::vector<std::array<double,2>>& v) {
    using Q = std::array<double,2>;
    constexpr std::size_t size = 16;
    const std::size_t N = v.size();
    struct Block { Q lo, hi; };
    std::vector<Block> blocks;
    for (std::size_t from = 0; from < N; from += size) {
        Block b{v[from],v[from]};
        for (std::size_t i = from; i <= std::min(from + size,N); ++i) for (int k : {0,1}) {
            b.lo[k] = std::min(b.lo[k],v[i%N][k]); b.hi[k] = std::max(b.hi[k],v[i%N][k]);
        }
        blocks.push_back(b);
    }
    auto apart = [](const Block& a, const Block& b) { return a.hi[0] < b.lo[0] || b.hi[0] < a.lo[0] || a.hi[1] < b.lo[1] || b.hi[1] < a.lo[1]; };
    auto left_of = [](const Q& o, const Q& a, const Q& b) { return (a[0] - o[0])*(b[1] - o[1]) - (a[1] - o[1])*(b[0] - o[0]) > 0; };
    auto cross = [&](std::size_t i, std::size_t j) {
        const auto &a = v[i], &b = v[(i+1)%N], &c = v[j], &d = v[(j+1)%N];
        return left_of(a,b,c) != left_of(a,b,d) && left_of(c,d,a) != left_of(c,d,b);
    };
    for (std::size_t x = 0; x < blocks.size(); ++x) for (std::size_t y = x; y < blocks.size(); ++y) if (!apart(blocks[x],blocks[y]))
        for (std::size_t i = x*size; i < std::min((x+1)*size,N); ++i)
            for (std::size_t j = std::max(i + 2,y*size); j < std::min((y+1)*size,N); ++j)
                if (!(i == 0 && j == N - 1) && cross(i,j)) return true;
    return false;
}
} // namespace

ArcLoop close_loop(ArcLoop l);
ArcLoop arc_loop(const Json& list) {
    ArcLoop l;
    double scale = 1;
    for (const auto& j : list.a) {
        if (j.kind != Json::list || j.a.empty()) refuse("arc outline: piece expected");
        ArcPiece s;
        if (j.a[0].s == "tangent" && j.a.size() == 1) { s.arc = false; l.pieces.push_back(s); l.touch.push_back(true); continue; }
        auto g = [](const Json& x) { return number(x).value(); };
        if (j.a[0].s == "circle" && j.a.size() == 4) {
            s.cx = g(j.a[1].a.at(0)); s.cy = g(j.a[1].a.at(1)); s.r = g(j.a[2]);
            const double z = g(j.a[3]);
            if (!(s.r > 0) || (z != 1 && z != -1)) refuse("arc outline: circle with radius > 0 and sense ±1");
            s.sense = int(z);
            scale = std::max({scale,std::abs(s.cx) + s.r,std::abs(s.cy) + s.r});
        } else if (j.a[0].s == "line" && j.a.size() == 3) {
            s.arc = false;
            s.px = g(j.a[1].a.at(0)); s.py = g(j.a[1].a.at(1));
            const double dx = g(j.a[2].a.at(0)), dy = g(j.a[2].a.at(1)), n = dmath::hypot(dx,dy);
            if (!(n > 0)) refuse("arc outline: line without direction");
            s.dx = dx/n; s.dy = dy/n;
            scale = std::max({scale,std::abs(s.px),std::abs(s.py)});
        } else refuse("arc outline: unknown piece");
        l.pieces.push_back(s);
        l.touch.push_back(false);
    }
    l.scale = scale;
    return close_loop(std::move(l));
}

// Fill in the tangents, touch points, Green, samples and the check for simplicity.
ArcLoop close_loop(ArcLoop l) {
    const double scale = l.scale;
    const std::size_t n = l.pieces.size();
    if (n < 2) refuse("arc outline: too few pieces");
    l.area = 0; l.length = 0; l.samples.clear();
    for (std::size_t i = 0; i < n; ++i) if (l.touch[i]) {
        // common tangent of the previous and the next circle, in the direction of travel: center k at distance
        // s·r left of the line (s = sense), so D·n = s2·r2 − s1·r1 with D = c2 − c1
        const auto& c1 = l.pieces[(i + n - 1)%n]; const auto& c2 = l.pieces[(i + 1)%n];
        if (!c1.arc || !c2.arc) refuse("arc outline: tangent between two circles expected");
        const double Dx = c2.cx - c1.cx, Dy = c2.cy - c1.cy, D = dmath::hypot(Dx,Dy);
        const double k = c2.sense*c2.r - c1.sense*c1.r;
        if (!(std::abs(k) < D)) refuse("arc outline: no tangent between these circles");
        const double g = dmath::atan2(Dy,Dx) - dmath::asin(k/D);
        auto& s = l.pieces[i];
        s.dx = dmath::cos(g); s.dy = dmath::sin(g);
        s.px = c1.cx + c1.sense*c1.r*s.dy; s.py = c1.cy - c1.sense*c1.r*s.dx;   // touch point on circle 1: k − s·r·n
    }
    for (std::size_t i = 0; i < n; ++i) {
        auto& a = l.pieces[i]; auto& b = l.pieces[(i + 1)%n];
        double x, y; touch_point(a,b,scale,x,y);
        a.ex = x; a.ey = y; b.sx = x; b.sy = y;
    }
    for (auto& s : l.pieces) {
        if (s.arc) {
            s.a0 = dmath::atan2(s.sy - s.cy,s.sx - s.cx);
            double a1 = dmath::atan2(s.ey - s.cy,s.ex - s.cx), d = a1 - s.a0;
            if (s.sense > 0) { while (d <= 0) d += 2*pi_d; while (d > 2*pi_d) d -= 2*pi_d; }
            else { while (d >= 0) d -= 2*pi_d; while (d < -2*pi_d) d += 2*pi_d; }
            s.da = d;
            // Green: ½∮(x dy − y dx) over the arc
            const double a1e = s.a0 + d;
            l.area += 0.5*(s.r*s.r*d + s.r*(s.cx*(dmath::sin(a1e) - dmath::sin(s.a0)) - s.cy*(dmath::cos(a1e) - dmath::cos(s.a0))));
            l.length += s.r*std::abs(d);
        } else {
            const double t = (s.ex - s.sx)*s.dx + (s.ey - s.sy)*s.dy;
            if (!(t > 0)) refuse("arc outline: segment against its direction");
            l.area += 0.5*(s.sx*s.ey - s.ex*s.sy);
            l.length += t;
        }
    }
    if (!(l.area > 0)) refuse("arc outline not counterclockwise");
    // samples: arcs per at most 0.5°, lines in one piece
    for (const auto& s : l.pieces) {
        std::vector<std::array<double,2>> m;
        if (s.arc) {
            const int k = std::max(4,int(std::ceil(std::abs(s.da)/(pi_d/360))));
            for (int i = 0; i < k; ++i) {
                const double a = s.a0 + s.da*i/k;
                m.push_back(i == 0 ? std::array<double,2>{s.sx,s.sy} : std::array<double,2>{s.cx + s.r*dmath::cos(a),s.cy + s.r*dmath::sin(a)});
            }
        } else m.push_back({s.sx,s.sy});
        l.samples.push_back(m);
    }
    std::vector<std::array<double,2>> v;
    for (const auto& m : l.samples) v.insert(v.end(),m.begin(),m.end());
    if (crosses_itself(v)) refuse("arc outline intersects itself");
    return l;
}

// The outline shifted inward by w: convex arcs r − w, concave r + w, lines parallel; tangents again.
ArcLoop translate(const ArcLoop& o, double w) {
    ArcLoop l;
    l.pieces = o.pieces; l.touch = o.touch; l.scale = o.scale;
    for (std::size_t i = 0; i < l.pieces.size(); ++i) {
        auto& s = l.pieces[i];
        if (s.arc) { s.r -= s.sense*w; if (!(s.r > 0)) refuse("outline: arc disappears in the shift"); }
        else if (!l.touch[i]) { s.px += -s.dy*w; s.py += s.dx*w; }
    }
    return close_loop(std::move(l));
}

namespace {
// ear clipping of a simple counterclockwise polygon; triangles as indices
std::vector<std::array<std::size_t,3>> ear_clip(const std::vector<std::array<double,2>>& v) {
    std::vector<std::array<std::size_t,3>> out;
    std::vector<std::size_t> rest(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) rest[i] = i;
    auto cross = [&](std::size_t o, std::size_t a, std::size_t b) {
        return (v[a][0] - v[o][0])*(v[b][1] - v[o][1]) - (v[a][1] - v[o][1])*(v[b][0] - v[o][0]);
    };
    std::size_t i = 0, without = 0;
    while (rest.size() > 3) {
        const std::size_t n = rest.size(), a = rest[(i + n - 1)%n], b = rest[i%n], c = rest[(i + 1)%n];
        bool ear = cross(a,b,c) > 0;
        if (ear)
            for (std::size_t k : rest) {
                if (k == a || k == b || k == c) continue;
                if (cross(a,b,k) >= 0 && cross(b,c,k) >= 0 && cross(c,a,k) >= 0) { ear = false; break; }
            }
        if (ear) { out.push_back({a,b,c}); rest.erase(rest.begin() + std::ptrdiff_t(i%n)); without = 0; if (i >= rest.size()) i = 0; }
        else { i = (i + 1)%n; if (++without > n) refuse("ear clipping: no ear found"); }
    }
    out.push_back({rest[0],rest[1],rest[2]});
    return out;
}
} // namespace

// Prism on an arc outline, optionally with a cylinder on it that stands on an arc of the outline (same circle)
// or lies inside it: [["base", ["arc_prism", [pieces], z0, z1]], ["add", ["cyl", [cx, cy, zb], r, h, "z"]]].
struct ArcPrism {
    ArcLoop loop;
    double z0 = 0, z1 = 0;
    bool crown = false; double kx = 0, ky = 0, kr = 0, kz1 = 0;
    int on_piece = -1;                                        // piece of the outline that lies on the crown
    double slope = 0;                                      // tan of the draft: the outline at height h is h·tan inward
    // 'y': outline in the xz plane (first number x, second z), extruded along y
    char axis = 'z';
    ArcLoop upper;                                           // outline at the top (with draft)
};

std::shared_ptr<const ArcPrism> arc_prism(const Command& command) {
    const Json& ops = command.ops;
    if (ops.kind != Json::list || ops.a.empty() || ops.a.size() > 2) return nullptr;
    const auto& b = ops.a[0];
    if (b.kind != Json::list || b.a.size() != 2 || b.a[0].s != "base") return nullptr;
    const auto& p = b.a[1];
    if (p.kind != Json::list || (p.a.size() != 4 && p.a.size() != 5) || p.a[0].s != "arc_prism") return nullptr;
    auto g = [](const Json& x) { return number(x).value(); };
    auto bp = std::make_shared<ArcPrism>();
    bp->loop = arc_loop(p.a[1]);
    bp->z0 = g(p.a[2]); bp->z1 = g(p.a[3]);
    if (!(bp->z1 > bp->z0)) refuse("arc prism without height");
    if (p.a.size() == 5) {
        const auto& o = p.a[4];
        if (o.kind != Json::object) refuse("arc prism: options expected");
        if (const Json* h = o.field("draft")) {
            const double gr = g(*h);
            if (!(gr >= 0 && gr < 45)) refuse("arc prism: draft between 0 and 45 degrees");
            bp->slope = gr == 0 ? 0 : dmath::tan(gr*pi_d/180);
        }
        if (const Json* a = o.field("axis")) {
            if (a->s != "y" && a->s != "z") refuse("arc_prism: as y of z");
            bp->axis = a->s[0];
        }
    }
    bp->upper = bp->slope > 0 ? translate(bp->loop,(bp->z1 - bp->z0)*bp->slope) : bp->loop;
    if (ops.a.size() == 2) {
        const auto& k = ops.a[1];
        if (k.a.size() != 2 || k.a[0].s != "add" || k.a[1].a.size() != 5 || k.a[1].a[0].s != "cyl" || k.a[1].a[4].s != "z")
            return nullptr;
        const auto& c = k.a[1];
        bp->kx = g(c.a[1].a.at(0)); bp->ky = g(c.a[1].a.at(1));
        const double zb = g(c.a[1].a.at(2));
        bp->kr = g(c.a[2]); bp->kz1 = zb + g(c.a[3]);
        if (!(zb >= bp->z0 && zb <= bp->z1 && bp->kz1 > bp->z1 && bp->kr > 0))
            refuse("crown: cylinder must start on or in the prism and extend above it");
        bp->crown = true;
        if (bp->slope > 0 || bp->axis != 'z') refuse("crown only on a straight prism along z");
        for (std::size_t i = 0; i < bp->loop.pieces.size(); ++i) {
            const auto& s = bp->loop.pieces[i];
            if (s.arc && s.sense > 0 && s.cx == bp->kx && s.cy == bp->ky && s.r == bp->kr) bp->on_piece = int(i);
        }
        if (bp->on_piece < 0) refuse("crown: only a cylinder on a convex arc of the outline");
        // the rest of the circle must lie inside the outline: no other piece comes closer than the edge
        const auto& s = bp->loop.pieces[std::size_t(bp->on_piece)];
        const int k2 = 720;
        std::vector<std::array<double,2>> v;
        for (const auto& m : bp->loop.samples) v.insert(v.end(),m.begin(),m.end());
        for (int i = 1; i < k2; ++i) {
            const double a = s.a0 + s.da + (2*pi_d - std::abs(s.da))*i/k2;
            const double x = bp->kx + bp->kr*dmath::cos(a), y = bp->ky + bp->kr*dmath::sin(a);
            bool in = false;
            for (std::size_t q = 0, r = v.size() - 1; q < v.size(); r = q++)
                if (((v[q][1] > y) != (v[r][1] > y)) && (x < (v[r][0] - v[q][0])*(y - v[q][1])/(v[r][1] - v[q][1]) + v[q][0])) in = !in;
            if (!in) refuse("crown: cylinder extends beyond the outline");
        }
    }
    return bp;
}

ArcPrismShape shape(const ArcPrism& b) {
    auto pieces = [](const ArcLoop& l) {
        std::vector<PerimeterPiece> out;
        for (const auto& s : l.pieces) out.push_back({s.arc,s.cx,s.cy,s.r,s.a0,s.da,s.sx,s.sy,s.ex,s.ey});
        return out;
    };
    return {pieces(b.loop),pieces(b.upper),b.z0,b.z1,b.axis,b.crown};
}

Measurement measure(const ArcPrism& b) {
    Measurement m{};
    const double A = b.loop.area, L = b.loop.length, h = b.z1 - b.z0;
    m.volume = A*h; m.total_area = 2*A + L*h;
    if (b.slope > 0) {
        // A(w) = A − L·w + π·w² is quadratic in w = h·tan: Simpson is exact; L(w) linear; walls slanted (sec)
        const ArcLoop mid = translate(b.loop,h*b.slope/2);
        m.volume = h/6*(A + 4*mid.area + b.upper.area);
        m.total_area = A + b.upper.area + std::sqrt(1 + b.slope*b.slope)*h*(L + b.upper.length)/2;
    }
    if (b.crown) {
        const double hk = b.kz1 - b.z1;
        m.volume += pi_d*b.kr*b.kr*hk;
        m.total_area += 2*pi_d*b.kr*hk;
    }
    m.volume_error = 1e-14*m.volume; m.area_error = 1e-14*m.total_area;
    m.without_shape = true;
    m.faces_face = b.crown ? 3 : 2;
    return m;
}

void write_stl(const ArcPrism& b, const std::string& path, double volume) {
    Mesh mesh;
    auto point = [&](double x, double y, double z) { mesh.samples.push_back({x*1000,y*1000,z*1000}); return Id(mesh.samples.size() - 1); };
    auto D = [&](Id x, Id y, Id z) { mesh.triangles.push_back({x,y,z}); };
    std::vector<std::array<double,2>> v;                     // outline
    std::vector<int> piece_of;
    for (std::size_t i = 0; i < b.loop.samples.size(); ++i)
        for (const auto& q : b.loop.samples[i]) { v.push_back(q); piece_of.push_back(int(i)); }
    const std::size_t N = v.size();
    std::vector<std::array<double,2>> vb;                    // outline at the top (same samples, shifted)
    for (const auto& m : b.upper.samples) vb.insert(vb.end(),m.begin(),m.end());
    if (vb.size() != N) refuse("arc prism: samples at top and bottom differ");
    std::vector<Id> lower(N), upper(N);
    for (std::size_t i = 0; i < N; ++i) { lower[i] = point(v[i][0],v[i][1],b.z0); upper[i] = point(vb[i][0],vb[i][1],b.z1); }
    for (const auto& t : ear_clip(v)) D(lower[t[0]],lower[t[2]],lower[t[1]]);
    for (std::size_t i = 0; i < N; ++i) {
        const std::size_t j = (i + 1)%N;
        D(lower[i],lower[j],upper[j]); D(lower[i],upper[j],upper[i]);
    }
    if (!b.crown) {
        for (const auto& t : ear_clip(vb)) D(upper[t[0]],upper[t[1]],upper[t[2]]);
        if (b.axis == 'y') {
            // local (u, v, t) → (x, y, z) = (u, t, v): a reflection, so reverse the triangles
            for (auto& q : mesh.samples) std::swap(q[1],q[2]);
            for (auto& d : mesh.triangles) std::swap(d[1],d[2]);
        }
    } else {
        // top face = outline with the arc under the crown replaced by the rest of the circle (clockwise); the
        // crown wall runs over the arc and the rest of the circle
        const auto& s = b.loop.pieces[std::size_t(b.on_piece)];
        std::size_t i0 = 0; while (piece_of[i0] != b.on_piece) ++i0;
        // samples on the arc: i0 .. i0+k−1, end = i0+k
        const std::size_t k = b.loop.samples[std::size_t(b.on_piece)].size();
        const std::size_t ie = (i0 + k)%N;
        const double rest = 2*pi_d - std::abs(s.da);
        const int kr = std::max(8,int(std::ceil(rest/(pi_d/360))));
        // end → start counterclockwise, without the end points
        std::vector<Id> inner; std::vector<std::array<double,2>> bin_xy;
        for (int i = 1; i < kr; ++i) {
            const double a = s.a0 + s.da + rest*i/kr;
            bin_xy.push_back({b.kx + b.kr*dmath::cos(a),b.ky + b.kr*dmath::sin(a)});
            inner.push_back(point(bin_xy.back()[0],bin_xy.back()[1],b.z1));
        }
        // top face: from ie around the outline to i0, then back along the inner arc (clockwise) to ie
        std::vector<std::array<double,2>> w; std::vector<Id> wid;
        for (std::size_t q = ie;; q = (q + 1)%N) { w.push_back(v[q]); wid.push_back(upper[q]); if (q == i0) break; }
        for (std::size_t q = inner.size(); q-- > 0;) { w.push_back(bin_xy[q]); wid.push_back(inner[q]); }
        for (const auto& t : ear_clip(w)) D(wid[t[0]],wid[t[1]],wid[t[2]]);
        // crown: circle counterclockwise = arc (i0 .. ie) + inner arc
        std::vector<Id> ring_o; std::vector<std::array<double,2>> ring_xy;
        for (std::size_t q = i0;; q = (q + 1)%N) { ring_o.push_back(upper[q]); ring_xy.push_back(v[q]); if (q == ie) break; }
        for (std::size_t q = 0; q < inner.size(); ++q) { ring_o.push_back(inner[q]); ring_xy.push_back(bin_xy[q]); }
        const std::size_t M = ring_o.size();
        std::vector<Id> ring_b(M);
        for (std::size_t q = 0; q < M; ++q) ring_b[q] = point(ring_xy[q][0],ring_xy[q][1],b.kz1);
        for (std::size_t q = 0; q < M; ++q) {
            const std::size_t r = (q + 1)%M;
            D(ring_o[q],ring_o[r],ring_b[r]); D(ring_o[q],ring_b[r],ring_b[q]);
        }
        const Id mid = point(b.kx,b.ky,b.kz1);
        for (std::size_t q = 0; q < M; ++q) D(mid,ring_b[q],ring_b[(q + 1)%M]);
    }
    ::wkern::write_stl(mesh,path,volume);
}

} // namespace wkern::revolved
