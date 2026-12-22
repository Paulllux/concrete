// Volume of the intersection of two surfaces (sphere, cylinder) with proven bounds.
#include "solids/disk_integrals.h"

#include <algorithm>
#include <stdexcept>

namespace wkern::freeform {
namespace {

namespace i = algebra::volume;
using algebra::BigInt;
using i::Bounds;
// One coefficient gives the outward rounded interval operations of the arithmetic layer.
using Band = i::Series;

BigInt kw(const BigInt& x) { return x*x; }
Bounds range(const Band& x) {
    return {x.c[0].l,x.c[0].h,BigInt(1).shift(x.bits)};
}

} // namespace

std::array<Bounds,3> disk_integrals(const BigInt& r, const algebra::Real& x0,
                                       const algebra::Real& x1, std::size_t bits) {
    const algebra::Real bound{algebra::Fraction(r)};
    if (r.sign() <= 0 || compare(x0,-bound) < 0 || compare(x0,bound) > 0 ||
        compare(x1,-bound) < 0 || compare(x1,bound) > 0)
        throw std::invalid_argument("invalid disk bounds");
    if (!compare(x0,x1)) return {};
    const auto q = bits+32;
    const Band t{q,{{}}};
    auto primitive = [&](const algebra::Real& x) {
        auto g = i::bounds(x,q);
        auto z = t.constant(g), y2 = kw(r)-z*z;
        // Proven above: the exact value is not negative.
        if (y2.c[0].l.sign() < 0) y2.c[0].l = 0;
        auto y = root(y2);
        // The half angle is regular at the two poles too.
        auto arc = z*y/2+kw(r)*atan(z/(r+y));
        auto quadratic = range(z*(y2+2*kw(r)))/3;
        if (x.exact_rational()) {
            const auto& a = x.low();
            quadratic = i::bounds(a*(algebra::Fraction(3*kw(r))-a*a)/3);
        }
        return std::array<Bounds,3>{g,range(arc),quadratic};
    };
    auto a = primitive(x0), b = primitive(x1);
    return {b[0]-a[0],b[1]-a[1],b[2]-a[2]};
}

} // namespace wkern::freeform
