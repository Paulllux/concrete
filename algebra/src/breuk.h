#pragma once
// Fraction: exact rational number with integer numerator and positive denominator, canonical.
#include "geheel.h"
#include <stdexcept>
#include <utility>

namespace algebra {

struct Fraction {
    BigInt t, n;
    Fraction(std::int64_t a = 0) : t(a), n(1) {}
    Fraction(BigInt a) : t(std::move(a)), n(1) {}
    Fraction(BigInt a, BigInt b) : t(std::move(a)), n(std::move(b)) {
        if (!n.sign()) throw std::domain_error("zero denominator");
        if (!t.sign()) { n = 1; return; }
        if (n.sign() < 0) { n = -n; t = -t; }
        if (n.bits() > 1) {
            const auto g = gcd(t,n);
            if (g.bits() > 1) { t = t/g; n = n/g; }
        }
    }
    int sign() const noexcept { return t.sign(); }
    double value() const { return round_off(t,n); }
};

inline int compare(const Fraction& a, const Fraction& b) {
    if (!compare(a.n,b.n)) return compare(a.t,b.t);
    return compare(a.t*b.n,b.t*a.n);
}
inline Fraction operator-(Fraction a) { a.t = -a.t; return a; }
inline Fraction operator+(const Fraction& a, const Fraction& b) {
    if (!a.sign()) return b;
    if (!b.sign()) return a;
    if (!compare(a.n,b.n)) return {a.t+b.t,a.n};
    return {a.t*b.n+b.t*a.n,a.n*b.n};
}
inline Fraction operator-(const Fraction& a, const Fraction& b) {
    if (!compare(a.n,b.n)) return {a.t-b.t,a.n};
    return {a.t*b.n-b.t*a.n,a.n*b.n};
}
inline Fraction operator*(const Fraction& a, const Fraction& b) {
    return {a.t*b.t,a.n*b.n};
}
inline Fraction operator/(const Fraction& a, const Fraction& b) {
    return {a.t*b.n,a.n*b.t};
}

} // namespace algebra
