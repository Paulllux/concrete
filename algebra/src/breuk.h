#pragma once
// Breuk: exact rationaal getal met gehele teller en positieve noemer, canoniek.
#include "geheel.h"
#include <stdexcept>
#include <utility>

namespace algebra {

// Canonieke representatie met positieve noemer.
struct Breuk {
    Geheel t, n;
    Breuk(std::int64_t a = 0) : t(a), n(1) {}
    Breuk(Geheel a) : t(std::move(a)), n(1) {}
    Breuk(Geheel a, Geheel b) : t(std::move(a)), n(std::move(b)) {
        if (!n.teken()) throw std::domain_error("noemer nul");
        if (!t.teken()) { n = 1; return; }
        if (n.teken() < 0) { n = -n; t = -t; }
        if (n.bits() > 1) {
            const auto g = ggd(t,n);
            if (g.bits() > 1) { t = t/g; n = n/g; }
        }
    }
    int teken() const noexcept { return t.teken(); }
    double waarde() const { return rond_af(t,n); }
};

inline int vergelijk(const Breuk& a, const Breuk& b) {
    if (!vergelijk(a.n,b.n)) return vergelijk(a.t,b.t);
    return vergelijk(a.t*b.n,b.t*a.n);
}
inline Breuk operator-(Breuk a) { a.t = -a.t; return a; }
inline Breuk operator+(const Breuk& a, const Breuk& b) {
    if (!a.teken()) return b;
    if (!b.teken()) return a;
    if (!vergelijk(a.n,b.n)) return {a.t+b.t,a.n};
    return {a.t*b.n+b.t*a.n,a.n*b.n};
}
inline Breuk operator-(const Breuk& a, const Breuk& b) {
    if (!vergelijk(a.n,b.n)) return {a.t-b.t,a.n};
    return {a.t*b.n-b.t*a.n,a.n*b.n};
}
inline Breuk operator*(const Breuk& a, const Breuk& b) {
    return {a.t*b.t,a.n*b.n};
}
inline Breuk operator/(const Breuk& a, const Breuk& b) {
    return {a.t*b.n,a.n*b.t};
}

} // namespace algebra
