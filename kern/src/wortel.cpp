// Exacte vergelijkingen van wortels en richtingen met een intervalfilter.
#include "telprofiel.h"
#include "rond.h"
#include "../../frans/src/filtercontrole.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace wkern {
namespace {

double neer(double x) { return std::nextafter(x, -std::numeric_limits<double>::infinity()); }
double op(double x) { return std::nextafter(x, std::numeric_limits<double>::infinity()); }

struct Interval {
    double l, h;
    Interval(double laag, double hoog) : l(laag), h(hoog) {}
    explicit Interval(double x) : l(neer(x)), h(op(x)) {}
    explicit Interval(const Geheel& a) : Interval(a.benadering()) {
        if (!a.teken()) l = h = 0;
    }
    int teken() const { return l > 0 ? 1 : h < 0 ? -1 : 0; }
};

Interval operator+(Interval a, Interval b) { return {neer(a.l + b.l), op(a.h + b.h)}; }
Interval operator-(Interval a, Interval b) { return {neer(a.l - b.h), op(a.h - b.l)}; }
Interval operator*(Interval a, Interval b) {
    auto t = std::minmax({a.l*b.l, a.l*b.h, a.h*b.l, a.h*b.h});
    return {neer(t.first), op(t.second)};
}

// Kwadrateer alleen bij tegengestelde tekens.
int teken(const Geheel& a, const Geheel& b, const Geheel& c) {
    const int s = a.teken(), t = b.teken() * c.teken();
    if (!t || s == t) return s;
    if (!s) return t;
    return s * (a*a - b*b*c).teken();
}

int teken(const Geheel& a, const Geheel& b, const Geheel& c, const Geheel& e, const Geheel& f) {
    if (!e.teken() || !f.teken()) return teken(a,b,c);
    if (!b.teken() || !c.teken()) return teken(a,e,f);
    if (!(c-f).teken()) return teken(a,b+e,c);
    int s = teken(a,b,c);
    if (!s) return e.teken();
    if (s == e.teken()) return s;
    return s * teken(a*a + b*b*c - e*e*f, 2*a*b, c);
}

} // namespace

Wortel::Wortel(Maat n) : a(n), d(1), laag(double(n)), hoog(laag) {
    constexpr Maat grens = Maat(1) << 53;
    if (n < -grens || n > grens) { laag = neer(laag); hoog = op(hoog); }
}

Wortel::Wortel(Geheel u, Geheel v, Geheel w, Geheel t)
    : a(std::move(u)), b(std::move(v)), c(std::move(w)), d(std::move(t)) {
    if (c.teken() < 0 || d.teken() <= 0) throw std::invalid_argument("ongeldige wortel");
    const Interval rad(c), deler(d);
    const auto som = Interval(a) + Interval(b) *
        Interval(neer(std::sqrt(rad.l)), op(std::sqrt(rad.h)));
    const auto q = som * Interval(neer(1 / deler.h), op(1 / deler.l));
    laag = q.l;
    hoog = q.h;
}

int vergelijk(const Wortel& a, const Wortel& b) {
    if (a.laag > b.hoog) return 1;
    if (a.hoog < b.laag) return -1;
    if (a.laag == a.hoog && b.laag == b.hoog) return 0;
    return teken(a.a*b.d - b.a*a.d, a.b*b.d, a.c, -b.b*a.d, b.c);
}

bool operator<(const Knooppunt& a, const Knooppunt& b) {
    if (int s = vergelijk(a.x,b.x)) return s < 0;
    if (a.y != b.y) return a.y < b.y;
    return vergelijk(a.z,b.z) < 0;
}

bool operator==(const Knooppunt& a, const Knooppunt& b) {
    return a.y == b.y && !vergelijk(a.x,b.x) && !vergelijk(a.z,b.z);
}

namespace detail {

int vergelijk(const Wortel& a, Maat b) {
    const double n = double(b);
    const bool exact = b >= -(Maat(1)<<53) && b <= (Maat(1)<<53);
    if (a.laag > n && (exact || a.laag > op(n))) return 1;
    if (a.hoog < n && (exact || a.hoog < neer(n))) return -1;
    if (exact && a.laag == a.hoog && n == a.laag) return 0;
    return teken(a.a - b*a.d, a.b, a.c);
}

// Afstand² min (r1 ± r2)².
int afstand(const Cirkel& a, const Cirkel& b, int zin) {
    auto exact=[&] {
        const auto dx=Geheel(a.x)-b.x, dz=Geheel(a.z)-b.z, dr=Geheel(a.r)+zin*b.r;
        return (dx*dx + dz*dz - dr*dr).teken();
    };
    auto snel=frans::kern::afstand(double(a.x),double(a.z),double(a.r),
                                    double(b.x),double(b.z),zin*double(b.r),true);
    if (snel.teken!=2) {
        WK_EXACT(snel.teken,exact());
        if (snel.geheel) WK_TEL(cirkel,geheeldouble); else WK_TEL(cirkel,semi);
        return snel.teken;
    }
    const auto x = Interval(double(a.x)) - Interval(double(b.x));
    const auto z = Interval(double(a.z)) - Interval(double(b.z));
    const auto r = Interval(double(a.r)) + Interval(double(zin*b.r));
    if (int s = (x*x + z*z - r*r).teken()) { WK_TEL(cirkel,interval); return s; }
    WK_TEL(cirkel,geheel);
    return exact();
}

bool op_cirkel(const Knooppunt& p, const Cirkel& c) {
    const auto& x = p.x;
    const auto& z = p.z;
    auto u = x.a - c.x*x.d, v = z.a - c.z*z.d;
    auto d = x.d*x.d, e = z.d*z.d;
    return !teken((u*u + x.b*x.b*x.c)*e + (v*v + z.b*z.b*z.c)*d - Geheel(c.r)*c.r*d*e,
                  2*u*x.b*e,x.c,2*v*z.b*d,z.c);
}

// Richting in acht sectoren, beginnend op de positieve x-as.
int sector(const Knooppunt& p, const Richting& t) {
    if (t.as == 0) return t.zin > 0 ? 0 : 4;
    if (t.as == 2) return t.zin > 0 ? 2 : 6;
    int x = -t.zin * vergelijk(p.z, t.cirkel.z);
    int z = t.zin * vergelijk(p.x, t.cirkel.x);
    if (!z) return x > 0 ? 0 : 4;
    return z > 0 ? 2 - x : 6 + x;
}

// Determinant van twee stralen in hetzelfde snijpunt.
int draai(const Knooppunt& p, Cirkel a, Cirkel b) {
    auto exact=[&] {
        const auto u=(Geheel(b.x)-a.x)*p.x.d, v=(Geheel(a.z)-b.z)*p.z.d;
        return teken(u*(p.z.a - a.z*p.z.d) + v*(p.x.a - a.x*p.x.d),
                     u*p.z.b, p.z.c, v*p.x.b, p.x.c);
    };
    const auto geheel=[](const Wortel& t){return t.laag==t.hoog && t.laag==std::trunc(t.laag);};
    const auto breedte=[](const Wortel& t){return t.laag==t.hoog ? 0.:op(t.hoog-t.laag);};
    auto snel=frans::kern::draai(double(a.x),double(a.z),double(b.x),double(b.z),
                                  p.x.laag,p.z.laag,breedte(p.x),breedte(p.z),
                                  geheel(p.x) && geheel(p.z));
    if (snel.teken!=2) {
        WK_EXACT(snel.teken,exact());
        if (snel.geheel) WK_TEL(cirkel,geheeldouble); else WK_TEL(cirkel,semi);
        return snel.teken;
    }
    const auto dx = Interval(double(b.x)) - Interval(double(a.x));
    const auto dz = Interval(double(b.z)) - Interval(double(a.z));
    const auto x = Interval(p.x.laag,p.x.hoog) - Interval(double(a.x));
    const auto z = Interval(p.z.laag,p.z.hoog) - Interval(double(a.z));
    if (int s = (dx*z - dz*x).teken()) { WK_TEL(cirkel,interval); return s; }
    WK_TEL(cirkel,geheel);
    return exact();
}

bool eerder(const Knooppunt& p, const Richting& a, const Richting& b) {
    const int sa = sector(p,a), sb = sector(p,b);
    if (sa != sb) return sa < sb;
    if (sa & 1) {
        const int s = draai(p,a.cirkel,b.cirkel) * a.zin * b.zin;
        if (s) return s > 0;
    }
    // Zelfde raaklijn: de getekende kromming beslist.
    int ka = a.as == 3 ? a.zin : 0, kb = b.as == 3 ? b.zin : 0;
    if (ka != kb) return ka < kb;
    return ka > 0 ? a.cirkel.r > b.cirkel.r : ka < 0 && a.cirkel.r < b.cirkel.r;
}

} // namespace detail
} // namespace wkern
