// Exact comparisons of roots and directions with an interval filter.
#include "telprofiel.h"
#include "topology/round.h"
#include "filtercontrole.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace wkern {
namespace {

double down(double x) { return std::nextafter(x, -std::numeric_limits<double>::infinity()); }
double op(double x) { return std::nextafter(x, std::numeric_limits<double>::infinity()); }

struct Interval {
    double l, h;
    Interval(double low, double high) : l(low), h(high) {}
    explicit Interval(double x) : l(down(x)), h(op(x)) {}
    explicit Interval(const BigInt& a) : Interval(a.approximation()) {
        if (!a.sign()) l = h = 0;
    }
    int sign() const { return l > 0 ? 1 : h < 0 ? -1 : 0; }
};

Interval operator+(Interval a, Interval b) { return {down(a.l + b.l), op(a.h + b.h)}; }
Interval operator-(Interval a, Interval b) { return {down(a.l - b.h), op(a.h - b.l)}; }
Interval operator*(Interval a, Interval b) {
    auto t = std::minmax({a.l*b.l, a.l*b.h, a.h*b.l, a.h*b.h});
    return {down(t.first), op(t.second)};
}

// Square only when the signs are opposite.
int sign(const BigInt& a, const BigInt& b, const BigInt& c) {
    const int s = a.sign(), t = b.sign() * c.sign();
    if (!t || s == t) return s;
    if (!s) return t;
    return s * (a*a - b*b*c).sign();
}

int sign(const BigInt& a, const BigInt& b, const BigInt& c, const BigInt& e, const BigInt& f) {
    if (!e.sign() || !f.sign()) return sign(a,b,c);
    if (!b.sign() || !c.sign()) return sign(a,e,f);
    if (!(c-f).sign()) return sign(a,b+e,c);
    int s = sign(a,b,c);
    if (!s) return e.sign();
    if (s == e.sign()) return s;
    return s * sign(a*a + b*b*c - e*e*f, 2*a*b, c);
}

} // namespace

Surd::Surd(Coord n) : a(n), d(1), low(double(n)), high(low) {
    constexpr Coord bound = Coord(1) << 53;
    if (n < -bound || n > bound) { low = down(low); high = op(high); }
}

Surd::Surd(BigInt u, BigInt v, BigInt w, BigInt t)
    : a(std::move(u)), b(std::move(v)), c(std::move(w)), d(std::move(t)) {
    if (c.sign() < 0 || d.sign() <= 0) throw std::invalid_argument("invalid root");
    const Interval rad(c), divisor(d);
    const auto sum = Interval(a) + Interval(b) *
        Interval(down(std::sqrt(rad.l)), op(std::sqrt(rad.h)));
    const auto q = sum * Interval(down(1 / divisor.h), op(1 / divisor.l));
    low = q.l;
    high = q.h;
}

int compare(const Surd& a, const Surd& b) {
    if (a.low > b.high) return 1;
    if (a.high < b.low) return -1;
    if (a.low == a.high && b.low == b.high) return 0;
    return sign(a.a*b.d - b.a*a.d, a.b*b.d, a.c, -b.b*a.d, b.c);
}

bool operator<(const SurdPoint& a, const SurdPoint& b) {
    if (int s = compare(a.x,b.x)) return s < 0;
    if (a.y != b.y) return a.y < b.y;
    return compare(a.z,b.z) < 0;
}

bool operator==(const SurdPoint& a, const SurdPoint& b) {
    return a.y == b.y && !compare(a.x,b.x) && !compare(a.z,b.z);
}

namespace detail {

int compare(const Surd& a, Coord b) {
    const double n = double(b);
    const bool exact = b >= -(Coord(1)<<53) && b <= (Coord(1)<<53);
    if (a.low > n && (exact || a.low > op(n))) return 1;
    if (a.high < n && (exact || a.high < down(n))) return -1;
    if (exact && a.low == a.high && n == a.low) return 0;
    return sign(a.a - b*a.d, a.b, a.c);
}

// Distance² minus (r1 ± r2)².
int distance(const Circle& a, const Circle& b, int sense) {
    auto exact=[&] {
        const auto dx=BigInt(a.x)-b.x, dz=BigInt(a.z)-b.z, dr=BigInt(a.r)+sense*b.r;
        return (dx*dx + dz*dz - dr*dr).sign();
    };
    auto fast=frans::kernel::distance(double(a.x),double(a.z),double(a.r),
                                    double(b.x),double(b.z),sense*double(b.r),true);
    if (fast.sign!=2) {
        WK_EXACT(fast.sign,exact());
        if (fast.integer) WK_COUNT(circle,integer_double); else WK_COUNT(circle,semi);
        return fast.sign;
    }
    const auto x = Interval(double(a.x)) - Interval(double(b.x));
    const auto z = Interval(double(a.z)) - Interval(double(b.z));
    const auto r = Interval(double(a.r)) + Interval(double(sense*b.r));
    if (int s = (x*x + z*z - r*r).sign()) { WK_COUNT(circle,interval); return s; }
    WK_COUNT(circle,integer);
    return exact();
}

bool on_circle(const SurdPoint& p, const Circle& c) {
    const auto& x = p.x;
    const auto& z = p.z;
    auto u = x.a - c.x*x.d, v = z.a - c.z*z.d;
    auto d = x.d*x.d, e = z.d*z.d;
    return !sign((u*u + x.b*x.b*x.c)*e + (v*v + z.b*z.b*z.c)*d - BigInt(c.r)*c.r*d*e,
                  2*u*x.b*e,x.c,2*v*z.b*d,z.c);
}

// Direction in eight sectors, starting on the positive x axis.
int sector(const SurdPoint& p, const Direction& t) {
    if (t.axis == 0) return t.sense > 0 ? 0 : 4;
    if (t.axis == 2) return t.sense > 0 ? 2 : 6;
    int x = -t.sense * compare(p.z, t.circle.z);
    int z = t.sense * compare(p.x, t.circle.x);
    if (!z) return x > 0 ? 0 : 4;
    return z > 0 ? 2 - x : 6 + x;
}

// Determinant of two rays in the same intersection point.
int rotate(const SurdPoint& p, Circle a, Circle b) {
    auto exact=[&] {
        const auto u=(BigInt(b.x)-a.x)*p.x.d, v=(BigInt(a.z)-b.z)*p.z.d;
        return sign(u*(p.z.a - a.z*p.z.d) + v*(p.x.a - a.x*p.x.d),
                     u*p.z.b, p.z.c, v*p.x.b, p.x.c);
    };
    const auto integer=[](const Surd& t){return t.low==t.high && t.low==std::trunc(t.low);};
    const auto width=[](const Surd& t){return t.low==t.high ? 0.:op(t.high-t.low);};
    auto fast=frans::kernel::rotate(double(a.x),double(a.z),double(b.x),double(b.z),
                                  p.x.low,p.z.low,width(p.x),width(p.z),
                                  integer(p.x) && integer(p.z));
    if (fast.sign!=2) {
        WK_EXACT(fast.sign,exact());
        if (fast.integer) WK_COUNT(circle,integer_double); else WK_COUNT(circle,semi);
        return fast.sign;
    }
    const auto dx = Interval(double(b.x)) - Interval(double(a.x));
    const auto dz = Interval(double(b.z)) - Interval(double(a.z));
    const auto x = Interval(p.x.low,p.x.high) - Interval(double(a.x));
    const auto z = Interval(p.z.low,p.z.high) - Interval(double(a.z));
    if (int s = (dx*z - dz*x).sign()) { WK_COUNT(circle,interval); return s; }
    WK_COUNT(circle,integer);
    return exact();
}

bool earlier(const SurdPoint& p, const Direction& a, const Direction& b) {
    const int sa = sector(p,a), sb = sector(p,b);
    if (sa != sb) return sa < sb;
    if (sa & 1) {
        const int s = rotate(p,a.circle,b.circle) * a.sense * b.sense;
        if (s) return s > 0;
    }
    // Same tangent: the signed curvature decides.
    int ka = a.axis == 3 ? a.sense : 0, kb = b.axis == 3 ? b.sense : 0;
    if (ka != kb) return ka < kb;
    return ka > 0 ? a.circle.r > b.circle.r : ka < 0 && a.circle.r < b.circle.r;
}

} // namespace detail
} // namespace wkern
